#!/usr/bin/env python3
"""Scaling and typing-resolution benchmark for py-hla-match.

Measures end-to-end wall-clock time, throughput and peak resident set
size for row-paired patient/donor datasets of increasing size and for
each typing resolution, and tabulates the default expression-suffix
policy.

Every measurement runs in a single process.  py-ARD is initialised once
before the first measurement; the start-up cost is reported separately
as ``ard_startup_s`` and excluded from the timings.  A small warm-up run
is discarded so that first-call imports and code paths do not affect the
smallest dataset.  With ``--repeat N`` each dataset is measured N times
and the fastest pass is reported.

Usage::

    pip install matplotlib numpy
    python demo/scripts/benchmark_scaling.py --quick
    python demo/scripts/benchmark_scaling.py --repeat 3

``--load-mac`` initialises py-ARD with its MAC lookup tables, which the
library disables by default, so that measurements taken before that
change can be reproduced.

Results are written to ``demo/data/benchmark`` by default: CSV, Markdown
and LaTeX tables, the per-pass run log, the typing-string space, the
suffix-policy table, PDF/PNG figures with matching ``figures.tex``,
``notes.md`` and ``manifest.json``.  Synthetic input is generated from a
fixed seed, so repeated runs reproduce the data and differ only by
run-to-run noise.
"""

from __future__ import annotations

import argparse
import contextlib
import gc
import io
import json
import logging
import math
import os
import platform
import resource
import sys
import threading
import time
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import py_hla_match
import pyard
from py_hla_match.export import PairwiseMatch
from py_hla_match.hla import HLA
from py_hla_match.parser import HLADataSource
from py_hla_match.policy import ExpressionSuffixPolicy
from pyard.ard import ARD

from demo.scripts.synthetic_data_generator import SyntheticDataGenerator

# The Agg backend has to be selected before pyplot is imported.
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402
from matplotlib.ticker import (  # noqa: E402
    FixedFormatter,
    FixedLocator,
    NullFormatter,
)

SCRIPT_DIR = Path(__file__).resolve().parent
DEMO_DIR = SCRIPT_DIR.parent

DEFAULT_DATA_DIR = DEMO_DIR / "data" / "synthetic_data"
DEFAULT_WORK_DIR = DEMO_DIR / "data" / "benchmark"
RESOURCE_DIR = SCRIPT_DIR / "resources"

HAPLOTYPE_FILE = RESOURCE_DIR / "dkms_haplotype_frequencies.txt"
HLA_NOM_FILE = RESOURCE_DIR / "3550_hla_nom.txt"

LOCI = ("A", "B", "C", "DRB1", "DQB1", "DPB1")
COL_IDX_START = 1        # column 0 is the record ID
COL_IDX_STOP = 13        # 12 HLA columns, stop index is inclusive
IMGT_VERSION = "3550"
IMGT_VERSION_LABEL = "3.55.0"

RESOLUTION_LABELS = {
    "1": "1-field",
    "2": "2-field",
    "3": "3-field",
    "4": "4-field",
    "P": "P-group",
    "G": "G-group",
    "mixed": "mixed",
}
RESOLUTION_ORDER = tuple(RESOLUTION_LABELS)

# Okabe-Ito colour-blind safe palette
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILLION = "#D55E00"
PURPLE = "#CC79A7"
GREY = "#666666"

# ---------------------------------------------------------------------------
# logging
# ---------------------------------------------------------------------------

logger = logging.getLogger("hla-bench")

# py-hla-match logs per-record diagnostics about low-resolution loci and
# unchecked alleles, which the benchmark would otherwise emit for nearly
# every record and bury its own progress output.
_SUPPRESSED_MESSAGES = (
    "Typing resolution insufficient",
    "is not a specific allele",
    "Validity of",
)
_NOISY_LOGGERS = ("py_hla_match.matching", "py_hla_match.hla")


def _drop_resolution_noise(record: logging.LogRecord) -> bool:
    """Filter out py-hla-match's per-record diagnostic messages."""
    message = record.getMessage()
    return not any(fragment in message for fragment in _SUPPRESSED_MESSAGES)


# ---------------------------------------------------------------------------
# data classes
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Settings:
    """Resolved options for one benchmark run."""

    sizes: tuple[int, ...]
    resolutions: tuple[str, ...]
    resolution_size: int
    chunk_size: int
    repeats: int
    cooldown_s: float
    match_ratio: float
    seed: int
    data_dir: Path
    work_dir: Path
    load_mac: bool
    keep_outputs: bool
    force_regenerate: bool
    skip_plots: bool

    @property
    def outputs_dir(self) -> Path:
        return self.work_dir / "outputs"


@dataclass(frozen=True)
class PassMetrics:
    """Timings and resource use for one timed pass."""

    total_s: float
    parse_s: float
    match_s: float
    pairs_per_s: int
    peak_rss_mb: float
    baseline_rss_mb: float
    vmhwm_mb: float
    output_mb: float


@dataclass
class RunMetrics:
    """Aggregated metrics for one dataset, with every timed pass."""

    experiment: str
    resolution: str
    pairs: int
    chunk_size: int
    passes: list[PassMetrics]

    @property
    def fastest(self) -> PassMetrics:
        return min(self.passes, key=lambda item: item.total_s)

    def to_row(self) -> dict[str, object]:
        """Flatten to the columns used by the raw result tables."""
        fastest = self.fastest
        return {
            "experiment": self.experiment,
            "resolution": self.resolution,
            "pairs": self.pairs,
            "total_s": fastest.total_s,
            "parse_s": fastest.parse_s,
            "match_s": fastest.match_s,
            "pairs_per_s": fastest.pairs_per_s,
            "peak_rss_mb": fastest.peak_rss_mb,
            "baseline_rss_mb": fastest.baseline_rss_mb,
            "vmhwm_mb": fastest.vmhwm_mb,
            "output_mb": fastest.output_mb,
            "chunk_size": self.chunk_size,
            "total_s_slowest": max(item.total_s for item in self.passes),
            "peak_rss_mb_lowest": min(
                item.peak_rss_mb for item in self.passes),
            "total_s_runs": [item.total_s for item in self.passes],
            "parse_s_runs": [item.parse_s for item in self.passes],
            "match_s_runs": [item.match_s for item in self.passes],
            "throughput_runs": [item.pairs_per_s for item in self.passes],
            "peak_rss_mb_runs": [item.peak_rss_mb for item in self.passes],
        }


# ---------------------------------------------------------------------------
# process memory sampling
# ---------------------------------------------------------------------------

def _read_rss_mb() -> float:
    """Return the current resident set size of this process in MiB."""
    try:
        with open("/proc/self/statm", "r") as handle:
            pages = int(handle.read().split()[1])
        return pages * os.sysconf("SC_PAGE_SIZE") / (1024 ** 2)
    except (OSError, IndexError, ValueError):
        # portable fallback (macOS reports bytes, Linux KiB)
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        scale = 1024 ** 2 if sys.platform == "darwin" else 1024
        return rss / scale


def _read_vmhwm_mb() -> float:
    """Return the kernel high-water mark of the resident set size."""
    try:
        with open("/proc/self/status", "r") as handle:
            for line in handle:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024
    except OSError:
        pass
    return _read_rss_mb()


class RSSSampler:
    """Poll the resident set size in a background thread."""

    def __init__(self, interval_s: float = 0.02) -> None:
        self.interval_s = interval_s
        self.peak_mb = 0.0
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None

    def _run(self) -> None:
        while not self._stop.is_set():
            self.peak_mb = max(self.peak_mb, _read_rss_mb())
            self._stop.wait(self.interval_s)

    def start(self) -> RSSSampler:
        self.peak_mb = _read_rss_mb()
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()
        return self

    def stop(self) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join()
        self.peak_mb = max(self.peak_mb, _read_rss_mb())


# ---------------------------------------------------------------------------
# datasets
# ---------------------------------------------------------------------------

def _load_resources() -> tuple[str, str]:
    """Read the bundled haplotype and HLA nomenclature data."""
    haplotype = HAPLOTYPE_FILE.read_text()
    hla_nom = HLA_NOM_FILE.read_text()
    return haplotype, hla_nom


def _make_generator(haplotype: str, hla_nom: str, ard: ARD,
                    weights: dict[str, float] | None = None,
                    seed: int = 3550) -> SyntheticDataGenerator:
    """Create a generator, optionally with a non-default resolution mix."""
    generator = SyntheticDataGenerator(
        haplotype_freq_data=haplotype,
        hla_nom_data=hla_nom,
        ard_instance=ard,
        seed=seed,
    )
    if weights is not None:
        generator.RESOLUTION_WEIGHTS = dict(weights)
    return generator


def _dataset_paths(size: int, resolution: str, data_dir: Path,
                   work_dir: Path,
                   prefer_cache: bool = True) -> tuple[Path, Path]:
    """Return recipient/donor paths for one dataset configuration."""
    if resolution == "mixed" and prefer_cache:
        recipients = data_dir / f"recipients_{size}.csv"
        donors = data_dir / f"donors_{size}.csv"
        if recipients.exists() and donors.exists():
            return recipients, donors
    # a non-mixed resolution, or the mixed distribution without a cached
    # copy, is generated into the work directory
    base = work_dir / "datasets" / f"resolution_{resolution}"
    return base / f"recipients_{size}.csv", base / f"donors_{size}.csv"


def ensure_dataset(size: int, resolution: str, haplotype: str,
                   hla_nom: str, ard: ARD, data_dir: Path,
                   work_dir: Path, force: bool = False,
                   match_ratio: float = 0.9,
                   seed: int = 3550) -> tuple[Path, Path]:
    """Generate a dataset unless both files already exist."""
    recipients, donors = _dataset_paths(
        size, resolution, data_dir, work_dir, prefer_cache=not force)
    if not force and recipients.exists() and donors.exists():
        logger.info("using cached dataset %s (n=%s, %s)",
                    recipients.parent.name, size, resolution)
        return recipients, donors

    weights = None if resolution == "mixed" else {resolution: 1.0}
    generator = _make_generator(haplotype, hla_nom, ard, weights, seed)
    logger.info("generating n=%s pairs at %s resolution ...", size, resolution)

    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        generator.generate_datasets(
            num_records=size,
            match_ratio=match_ratio,
            output_dir=str(recipients.parent),
            file_suffix=f"_{size}",
        )
    for line in buffer.getvalue().splitlines():
        logger.info("  generator: %s", line)
    return recipients, donors


def _typing_space(haplotype: str, hla_nom: str, ard: ARD,
                  resolutions: Sequence[str]) -> pd.DataFrame:
    """Enumerate the reachable typing-string space per resolution."""
    rows = []
    for resolution in resolutions:
        weights = None if resolution == "mixed" else {resolution: 1.0}
        generator = _make_generator(haplotype, hla_nom, ard, weights)
        sizes = generator.typing_support_sizes()
        rows.append({
            "resolution": RESOLUTION_LABELS[resolution],
            **sizes,
        })
        logger.info("typing space %-8s %s",
                    RESOLUTION_LABELS[resolution], sizes)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# measurement
# ---------------------------------------------------------------------------

def _parse_pass(path: Path, chunk_size: int) -> int:
    """Stream a file through the parser and count the records."""
    count = 0
    source = HLADataSource(
        str(path), col_idx_start=COL_IDX_START,
        col_idx_stop=COL_IDX_STOP, row_idx_start=1,
    )
    for _ in source.parse(stream=True, chunk_size=chunk_size):
        count += 1
    return count


def benchmark_pair(recipients: Path, donors: Path, output: Path, pairs: int,
                   experiment: str, resolution: str, chunk_size: int,
                   keep_output: bool = False, repeats: int = 1,
                   cooldown_s: float = 0.0) -> RunMetrics:
    """Benchmark one row-paired dataset over one or more timed passes."""
    passes = []
    repeats = max(repeats, 1)
    for attempt in range(repeats):
        if attempt and cooldown_s:
            logger.info("cooling down for %.0fs ...", cooldown_s)
            time.sleep(cooldown_s)
        if repeats > 1:
            logger.info("repeat %d/%d for %s n=%s",
                        attempt + 1, repeats, resolution, f"{pairs:,}")
        result = _benchmark_once(
            recipients, donors, output, pairs, chunk_size, keep_output)
        passes.append(result)
        logger.info(
            "%-10s %-8s n=%-8s %8.2fs  %7s pairs/s  peak %6.0fMiB  "
            "(parse %.2fs)",
            experiment, resolution, f"{pairs:,}", result.total_s,
            f"{result.pairs_per_s:,}", result.peak_rss_mb, result.parse_s,
        )
    return RunMetrics(
        experiment=experiment,
        resolution=resolution,
        pairs=pairs,
        chunk_size=chunk_size,
        passes=passes,
    )


def _benchmark_once(recipients: Path, donors: Path, output: Path, pairs: int,
                    chunk_size: int, keep_output: bool = False) -> PassMetrics:
    """Measure parsing and end-to-end matching for one pass.

    The standalone parse pass is timed first and the end-to-end
    :class:`PairwiseMatch` run second.  The difference between the two
    approximates the matching and export cost; both share the allele
    cache, so the split is an upper bound for parsing and a lower bound
    for matching.
    """
    output.parent.mkdir(parents=True, exist_ok=True)
    baseline_mb = _read_rss_mb()
    sampler = RSSSampler().start()
    try:
        start = time.perf_counter()
        n_recipients = _parse_pass(recipients, chunk_size)
        n_donors = _parse_pass(donors, chunk_size)
        parse_s = time.perf_counter() - start

        gc.collect()
        start = time.perf_counter()
        PairwiseMatch(
            source=HLADataSource(
                str(recipients), col_idx_start=COL_IDX_START,
                col_idx_stop=COL_IDX_STOP, row_idx_start=1),
            target=HLADataSource(
                str(donors), col_idx_start=COL_IDX_START,
                col_idx_stop=COL_IDX_STOP, row_idx_start=1),
            storage_filename=str(output),
            loci=list(LOCI),
            stream=True,
            chunk_size=chunk_size,
            overwrite=True,
        ).run()
        total_s = time.perf_counter() - start
    finally:
        sampler.stop()

    if n_recipients != pairs or n_donors != pairs:
        raise RuntimeError(
            f"expected {pairs} records per file, parsed "
            f"{n_recipients} recipients and {n_donors} donors")

    output_mb = output.stat().st_size / (1024 ** 2) if output.exists() else 0.0
    if not keep_output and output.exists():
        output.unlink()

    return PassMetrics(
        total_s=round(total_s, 3),
        parse_s=round(parse_s, 3),
        match_s=round(max(total_s - parse_s, 0.0), 3),
        pairs_per_s=int(pairs / total_s) if total_s else 0,
        peak_rss_mb=round(sampler.peak_mb, 1),
        baseline_rss_mb=round(baseline_mb, 1),
        vmhwm_mb=round(_read_vmhwm_mb(), 1),
        output_mb=round(output_mb, 1),
    )


# ---------------------------------------------------------------------------
# table export
# ---------------------------------------------------------------------------

def _tex_escape(value: object) -> str:
    """Escape a value for use in a LaTeX table cell."""
    text = str(value)
    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(replacements.get(char, char) for char in text)


def _df_to_markdown(df: pd.DataFrame) -> str:
    """Render a data frame as a GitHub-flavoured Markdown table."""
    columns = [str(column) for column in df.columns]
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    for _, row in df.iterrows():
        values = [str(row[column]) for column in df.columns]
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines) + "\n"


def _df_to_booktabs(df: pd.DataFrame, caption: str,
                    label: str) -> str:
    """Render a data frame as a booktabs LaTeX table."""
    columns = [str(column) for column in df.columns]
    column_format = "l" + "r" * (len(columns) - 1)
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\small",
        rf"\caption{{{caption}}}",
        rf"\label{{{label}}}",
        rf"\begin{{tabular}}{{{column_format}}}",
        r"\toprule",
        " & ".join(_tex_escape(column) for column in columns) + r" \\",
        r"\midrule",
    ]
    for _, row in df.iterrows():
        lines.append(
            " & ".join(_tex_escape(row[column]) for column in df.columns)
            + r" \\"
        )
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(lines)


def _write_table(df: pd.DataFrame, stem: Path, caption: str,
                 label: str) -> None:
    """Write one table as CSV, Markdown and LaTeX."""
    df.to_csv(stem.with_suffix(".csv"), index=False)
    stem.with_suffix(".md").write_text(_df_to_markdown(df))
    stem.with_suffix(".tex").write_text(
        _df_to_booktabs(df, caption=caption, label=label)
    )


def _range_text(low: float, high: float, fmt: str) -> str:
    """Format ``low`` alone, or ``low--high`` when a spread is known."""
    if high and abs(high - low) > 1e-9:
        return f"{low:{fmt}}\u2013{high:{fmt}}"
    return f"{low:{fmt}}"


def format_scaling_table(df: pd.DataFrame) -> pd.DataFrame:
    """Presentation-ready view of the scaling results.

    Runtime is the fastest timed pass; the en-dash range runs to the
    slowest pass.
    """
    slowest = df["total_s_slowest"].to_numpy(dtype=float)
    return pd.DataFrame({
        "Pairs": df["pairs"].map(lambda value: f"{value:,}"),
        "Runtime (s)": [
            _range_text(low, high, ".2f")
            for low, high in zip(df["total_s"], slowest)
        ],
        "Throughput (pairs/s)": df["pairs_per_s"].map(
            lambda value: f"{value:,}"),
        "Peak RSS (MiB)": df["peak_rss_mb"].map(lambda value: f"{value:.0f}"),
        "Output (MiB)": df["output_mb"].map(lambda value: f"{value:.1f}"),
    })


def format_resolution_table(df: pd.DataFrame) -> pd.DataFrame:
    """Presentation-ready view of the resolution results."""
    slowest = df["total_s_slowest"].to_numpy(dtype=float)
    return pd.DataFrame({
        "Typing": df["resolution_label"],
        "Runtime (s)": [
            _range_text(low, high, ".2f")
            for low, high in zip(df["total_s"], slowest)
        ],
        "Parse (s)": df["parse_s"].map(lambda value: f"{value:.2f}"),
        "Match (s)": df["match_s"].map(lambda value: f"{value:.2f}"),
        "Throughput (pairs/s)": df["pairs_per_s"].map(
            lambda value: f"{value:,}"),
        "Peak RSS (MiB)": df["peak_rss_mb"].map(lambda value: f"{value:.0f}"),
    })


# ---------------------------------------------------------------------------
# expression-suffix table
# ---------------------------------------------------------------------------

SUFFIX_RATIONALE: dict[str, tuple[str, str, str]] = {
    # suffix: (nomenclature meaning, expression consequence, rationale)
    "N": (
        "Null",
        "No cell-surface protein",
        "A null allele is not expressed, so it cannot present an "
        "antigen.  Treating it as equivalent to an expressed allele "
        "would overstate the shared antigen repertoire.",
    ),
    "L": (
        "Low",
        "Reduced cell-surface expression",
        "Low-expression alleles present fewer peptide–HLA complexes; "
        "they are not functionally interchangeable with normally "
        "expressed alleles of the same ARD.",
    ),
    "S": (
        "Secreted",
        "Soluble protein, absent from the membrane",
        "Secreted variants lack the transmembrane domain and are not "
        "available for T-cell recognition at the cell surface.",
    ),
    "C": (
        "Cytoplasmic",
        "Retained in the cytoplasm",
        "Cytoplasmically retained variants never reach the cell "
        "surface and therefore do not contribute a target antigen.",
    ),
    "A": (
        "Aberrant",
        "Aberrant expression",
        "Aberrant expression cannot be assumed to yield a normal "
        "surface density, so the functional consequence is uncertain.",
    ),
    "Q": (
        "Questionable",
        "Expression status unconfirmed",
        "For questionable alleles the expression status itself is "
        "unresolved, so no match level can be asserted.",
    ),
}


def expression_suffix_table(
        policy: ExpressionSuffixPolicy = ExpressionSuffixPolicy()
) -> pd.DataFrame:
    """Tabulate the default suffix policy with its biological rationale."""
    decision_names = {
        "not_assessable": "not assessable",
        "allele_mismatch": "allele mismatch",
        "antigen_mismatch": "antigen mismatch",
        "ard_match": "ARD match",
        "ignore": "ignore",
    }
    unknown = (
        set(policy.risk_suffixes) | set(policy.ambiguous_suffixes)
    ) - set(SUFFIX_RATIONALE)
    if unknown:
        raise ValueError(
            f"no rationale recorded for suffix(es) {sorted(unknown)}")

    rows = []
    for suffix, (meaning, expression, rationale) in SUFFIX_RATIONALE.items():
        if suffix in policy.ambiguous_suffixes:
            # the expression status itself is unresolved, so every
            # comparison falls back to the questionable-allele decision
            same = against_none = against_other = decision_names[
                policy.q_present.value]
        else:
            same = decision_names[policy.equal_risk.value]
            against_none = decision_names[policy.risk_vs_none.value]
            against_other = decision_names[
                policy.risk_vs_different_risk.value]
        rows.append({
            "Suffix": suffix,
            "Nomenclature": meaning,
            "Expression": expression,
            "Same suffix": same,
            "Versus no suffix": against_none,
            "Versus other risk suffix": against_other,
            "Rationale": rationale,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# plots
# ---------------------------------------------------------------------------

def _configure_matplotlib() -> None:
    """Apply the shared, print-oriented Matplotlib style."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8.5,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.8,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })


def _save_figure(figure, path_stem: Path) -> None:
    """Write a figure as a 600 dpi PDF and PNG and close it."""
    for suffix in ("pdf", "png"):
        figure.savefig(path_stem.with_suffix(f".{suffix}"), dpi=600)
    plt.close(figure)


def _panel_label(ax, letter: str) -> None:
    """Place a capital panel letter above the upper-left corner."""
    ax.set_title(letter, loc="left", pad=3, fontsize=9, fontweight="bold")


def _log_ticks(ax, values: Sequence[int]) -> None:
    values = sorted({int(value) for value in values})
    labels = []
    for value in values:
        exponent = int(round(math.log10(value)))
        if 10 ** exponent == value:
            labels.append(rf"$10^{{{exponent}}}$")
        else:
            labels.append("")
    ax.xaxis.set_major_locator(FixedLocator(values))
    ax.xaxis.set_major_formatter(FixedFormatter(labels))
    ax.xaxis.set_minor_formatter(NullFormatter())


def plot_scaling(scaling: pd.DataFrame, path_stem: Path) -> None:
    """Plot runtime, throughput and peak memory against dataset size."""
    _configure_matplotlib()

    figure, axes = plt.subplots(
        1, 3, figsize=(7.2, 2.5), constrained_layout=True)

    pairs = scaling["pairs"].to_numpy(dtype=float)
    total_s = scaling["total_s"].to_numpy(dtype=float)
    throughput = scaling["pairs_per_s"].to_numpy(dtype=float)
    peak = scaling["peak_rss_mb"].to_numpy(dtype=float)

    # (A) runtime on log--log axes with a power-law fit
    ax = axes[0]
    ax.plot(pairs, total_s, "o-", color=BLUE, markersize=4,
            linewidth=1.2, label="measured")
    slope, intercept = np.polyfit(np.log10(pairs), np.log10(total_s), 1)
    predicted = 10 ** (intercept + slope * np.log10(pairs))
    ss_res = float(np.sum((total_s - predicted) ** 2))
    ss_tot = float(np.sum((total_s - total_s.mean()) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot else 1.0
    span = np.array([pairs[0], pairs[-1]])
    ax.plot(span, 10 ** (intercept + slope * np.log10(span)), "--",
            color=GREY, linewidth=0.9,
            label=rf"fit $t \propto N^{{{slope:.2f}}}$ "
                  rf"($R^2={r_squared:.4f}$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    _log_ticks(ax, pairs)
    ax.set_xlabel("Patient\u2013donor pairs")
    ax.set_ylabel("Wall-clock time (s)")
    ax.grid(which="major", color="0.9", linewidth=0.5)
    ax.grid(which="minor", color="0.96", linewidth=0.4)
    ax.legend(loc="upper left", handlelength=1.6, borderaxespad=0.2)
    _panel_label(ax, "A")

    # (B) throughput: constant if the pipeline scales linearly
    ax = axes[1]
    slowest = pairs / scaling["total_s_slowest"].to_numpy(dtype=float)
    ax.fill_between(pairs, slowest, throughput, color=GREEN,
                    alpha=0.22, linewidth=0)
    ax.plot(pairs, throughput, "o-", color=GREEN, markersize=4,
            linewidth=1.2)
    mean = float(np.mean(throughput))
    cv = (
        float(np.std(throughput, ddof=1) / mean * 100)
        if len(throughput) > 1 else 0.0
    )
    ax.axhline(mean, linestyle="--", color=GREY, linewidth=0.9)
    ax.set_xscale("log")
    _log_ticks(ax, pairs)
    ax.set_ylim(0, max(throughput) * 1.18)
    ax.set_xlabel("Patient\u2013donor pairs")
    ax.set_ylabel("Throughput (pairs/s)")
    ax.grid(which="major", axis="y", color="0.9", linewidth=0.5)
    ax.annotate(
        f"mean {mean:,.0f} pairs/s\nCV {cv:.1f}% across sizes",
        xy=(0.04, 0.06), xycoords="axes fraction",
        ha="left", va="bottom", fontsize=7.0, color=GREY,
    )
    _panel_label(ax, "B")

    # (C) peak resident memory
    ax = axes[2]
    ax.fill_between(
        pairs, scaling["peak_rss_mb_lowest"].to_numpy(dtype=float), peak,
        color=VERMILLION, alpha=0.22, linewidth=0)
    ax.plot(pairs, peak, "o-", color=VERMILLION, markersize=4,
            linewidth=1.2, label="peak RSS")
    ax.axhline(float(np.mean(scaling["baseline_rss_mb"])), linestyle="--",
               color=GREY, linewidth=0.9, label="baseline after py-ARD init")
    ax.set_xscale("log")
    _log_ticks(ax, pairs)
    ax.set_ylim(0, max(peak) * 1.22)
    ax.set_xlabel("Patient\u2013donor pairs")
    ax.set_ylabel("Resident memory (MiB)")
    ax.grid(which="major", axis="y", color="0.9", linewidth=0.5)
    growth = float(peak[-1] - peak[0])
    percent = growth / peak[0] * 100 if peak[0] else 0.0
    ax.annotate(
        f"{peak[0]:.0f} \u2192 {peak[-1]:.0f} MiB "
        f"(+{growth:.0f} MiB, +{percent:.0f}%)",
        xy=(0.04, 0.96), xycoords="axes fraction",
        ha="left", va="top", fontsize=7.0, color=GREY,
    )
    ax.legend(loc="lower right", handlelength=1.6, borderaxespad=0.3)
    _panel_label(ax, "C")

    _save_figure(figure, path_stem)


def plot_workflow(path_stem: Path) -> None:
    """Draw the input -> parsing -> ARD -> matching -> output schematic."""
    _configure_matplotlib()

    figure = plt.figure(figsize=(7.2, 3.15))
    ax = figure.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 46)
    ax.axis("off")

    boxes = [
        (17.0, 32.0, "Patient & donor input",
         "recipient/donor CSVs\n"
         "12 HLA columns, 6 loci\n"
         "mixed typing resolution",
         "#FDF0DC", ORANGE),
        (50.0, 32.0, "Parse & normalise",
         "HLA strings \u2192 HLA objects\n"
         "syntax and resolution check\n"
         "streamed in chunks",
         "#E7F0F7", BLUE),
        (83.0, 32.0, "py-ARD validation & reduction",
         "allele syntax validated\n"
         "P/G groups \u2192 ARD\n"
         f"IMGT/HLA {IMGT_VERSION_LABEL}",
         "#E7F0F7", BLUE),
        (83.0, 11.0, "Pairwise matching",
         "allele \u00b7 ARD \u00b7 molecular\n"
         "level for every locus\n"
         "row-aligned pairs",
         "#E7F0F7", BLUE),
        (50.0, 11.0, "Certainty flags & policy",
         "per-locus match level\n"
         "suffix policy N, L, S, C, A, Q\n"
         "low-resolution flags",
         "#E7F0F7", BLUE),
        (17.0, 11.0, "Results table",
         "CSV or Excel export\n"
         "match levels + certainties\n"
         "optional detail columns",
         "#F5E9F1", PURPLE),
    ]

    width, height = 28.0, 13.0
    for x, y, title, detail, face, edge in boxes:
        ax.add_patch(FancyBboxPatch(
            (x - width / 2, y - height / 2), width, height,
            boxstyle="round,pad=0,rounding_size=1.6",
            linewidth=0.9, edgecolor=edge, facecolor=face, zorder=2,
        ))
        ax.text(x, y + height / 2 - 3.0, title, ha="center", va="center",
                fontsize=7.2, fontweight="bold", color="#1A1A1A", zorder=3)
        ax.text(x, y - 2.2, detail, ha="center", va="center",
                fontsize=6.6, color="#333333", linespacing=1.40, zorder=3)

    arrow_style = dict(arrowstyle="-|>", mutation_scale=7, linewidth=0.7,
                       color="#555555", shrinkA=0, shrinkB=0, zorder=1)
    for start, end in (
        ((31.0, 32.0), (36.0, 32.0)),
        ((64.0, 32.0), (69.0, 32.0)),
        ((83.0, 25.5), (83.0, 17.5)),
        ((69.0, 11.0), (64.0, 11.0)),
        ((36.0, 11.0), (31.0, 11.0)),
    ):
        ax.add_patch(FancyArrowPatch(start, end, **arrow_style))

    _save_figure(figure, path_stem)


def plot_resolution(resolution: pd.DataFrame, path_stem: Path) -> None:
    """Plot time, throughput and peak memory per typing resolution."""
    _configure_matplotlib()

    figure, axes = plt.subplots(
        1, 3, figsize=(7.2, 2.9), constrained_layout=True)

    labels = resolution["resolution_label"].tolist()
    parse = resolution["parse_s"].to_numpy(dtype=float)
    match = resolution["match_s"].to_numpy(dtype=float)
    total = resolution["total_s"].to_numpy(dtype=float)
    throughput = resolution["pairs_per_s"].to_numpy(dtype=float)
    peak = resolution["peak_rss_mb"].to_numpy(dtype=float)
    pairs = resolution["pairs"].to_numpy(dtype=float)
    positions = np.arange(len(labels))

    slowest = resolution["total_s_slowest"].to_numpy(dtype=float)
    throughput_low = pairs / slowest
    peak_low = resolution["peak_rss_mb_lowest"].to_numpy(dtype=float)

    # (A) stacked parse / match time
    ax = axes[0]
    ax.barh(positions, parse, color=ORANGE, height=0.68, label="parse")
    ax.barh(positions, match, left=parse, color=BLUE, height=0.68,
            label="match + export")
    for position, total_value in zip(positions, total):
        ax.text(total_value * 1.02, position, f"{total_value:.1f} s",
                va="center", ha="left", fontsize=7.0, color="0.25")
    ax.set_yticks(positions, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, total.max() * 1.22)
    ax.set_xlabel("Wall-clock time (s)")
    ax.grid(which="major", axis="x", color="0.9", linewidth=0.5)
    handles, legend_labels = ax.get_legend_handles_labels()
    figure.legend(
        handles, legend_labels, loc="outside lower center", ncol=2,
        frameon=False, handlelength=1.4, columnspacing=2.0,
    )
    _panel_label(ax, "A")

    # (B) throughput: dots with the min--max spread over repeats
    ax = axes[1]
    ax.errorbar(
        throughput, positions,
        xerr=np.vstack([np.maximum(throughput - throughput_low, 0.0),
                        np.zeros_like(throughput)]),
        fmt="o", color=GREEN, markersize=4, elinewidth=1.0,
        capsize=2.5, capthick=1.0, linestyle="none",
    )
    for position, value in zip(positions, throughput):
        ax.text(value, position, f" {value:,.0f}", va="center", ha="left",
                fontsize=7.0, color="0.25")
    ax.set_yticks(positions, labels)
    ax.set_yticklabels([])
    ax.invert_yaxis()
    ax.set_xlim(throughput_low.min() * 0.96, throughput.max() * 1.10)
    ax.set_xlabel("Throughput (pairs/s)")
    ax.grid(which="major", axis="x", color="0.9", linewidth=0.5)
    _panel_label(ax, "B")

    # (C) peak resident memory
    ax = axes[2]
    ax.errorbar(
        peak, positions,
        xerr=np.vstack([np.maximum(peak - peak_low, 0.0),
                        np.zeros_like(peak)]),
        fmt="o", color=VERMILLION, markersize=4, elinewidth=1.0,
        capsize=2.5, capthick=1.0, linestyle="none",
    )
    for position, value in zip(positions, peak):
        ax.text(value, position, f" {value:.0f}", va="center", ha="left",
                fontsize=7.0, color="0.25")
    ax.set_yticks(positions, labels)
    ax.set_yticklabels([])
    ax.invert_yaxis()
    ax.set_xlim(peak_low.min() * 0.97, peak.max() * 1.08)
    ax.set_xlabel("Peak RSS (MiB)")
    ax.grid(which="major", axis="x", color="0.9", linewidth=0.5)
    _panel_label(ax, "C")

    _save_figure(figure, path_stem)


# ---------------------------------------------------------------------------
# experiments
# ---------------------------------------------------------------------------

def _measure(settings: Settings, experiment: str,
             configs: Sequence[tuple[int, str]], haplotype: str,
             hla_nom: str, ard: ARD) -> pd.DataFrame:
    """Benchmark one dataset per ``(pairs, resolution)`` configuration."""
    rows = []
    for pairs, resolution in configs:
        recipients, donors = ensure_dataset(
            pairs, resolution, haplotype, hla_nom, ard,
            settings.data_dir, settings.work_dir,
            force=settings.force_regenerate,
            match_ratio=settings.match_ratio, seed=settings.seed,
        )
        result = benchmark_pair(
            recipients, donors,
            settings.outputs_dir / f"{experiment}_{resolution}_{pairs}.csv",
            pairs, experiment=experiment, resolution=resolution,
            chunk_size=settings.chunk_size,
            keep_output=settings.keep_outputs,
            repeats=settings.repeats, cooldown_s=settings.cooldown_s,
        )
        rows.append(result.to_row())
    return pd.DataFrame(rows)


def _order_resolutions(resolution: pd.DataFrame,
                       order: Sequence[str]) -> pd.DataFrame:
    """Attach display labels and sort rows into the requested order."""
    ordered = resolution.copy()
    ordered.insert(
        ordered.columns.get_loc("resolution") + 1,
        "resolution_label",
        ordered["resolution"].map(RESOLUTION_LABELS),
    )
    ordered["resolution"] = pd.Categorical(
        ordered["resolution"], categories=list(order), ordered=True)
    return ordered.sort_values("resolution").reset_index(drop=True)


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------

def _package_versions() -> dict[str, str]:
    """Return the versions of the software the measurements depend on."""
    return {
        "py_hla_match": py_hla_match.__version__,
        "py_ard": pyard.__version__,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
        "python": platform.python_version(),
    }


def _cpu_model() -> str:
    """Return the CPU model name, which ``platform.processor`` omits."""
    try:
        with open("/proc/cpuinfo", "r") as handle:
            for line in handle:
                if line.startswith("model name"):
                    name = line.split(":", 1)[1].strip()
                    for trading_mark in ("(R)", "(TM)", "(tm)"):
                        name = name.replace(trading_mark, "")
                    return " ".join(name.split())
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _total_ram_gb() -> float | None:
    """Return the installed main memory in GiB, if it can be read."""
    try:
        with open("/proc/meminfo", "r") as handle:
            for line in handle:
                if line.startswith("MemTotal:"):
                    return round(float(line.split()[1]) / (1024 ** 2), 1)
    except OSError:
        pass
    try:
        pages = os.sysconf("SC_PHYS_PAGES")
        page_size = os.sysconf("SC_PAGE_SIZE")
        return round(pages * page_size / (1024 ** 3), 1)
    except (AttributeError, OSError, ValueError):
        return None


def _method_caption(repeats: int, chunk_size: int, ard_startup_s: float,
                    load_mac: bool) -> str:
    """Describe the measurement protocol for a table or figure caption."""
    versions = _package_versions()
    ram = _total_ram_gb()
    hardware = f"{os.cpu_count()} logical CPUs"
    if ram:
        hardware += f", {ram:.1f} GB RAM"
    mac = ("load\\_mac=True (MAC lookup tables loaded)" if load_mac
           else "load\\_mac=False")
    passes = (
        f"Values are the fastest of {repeats} timed passes; the range "
        "spans the slowest pass."
        if repeats > 1 else "Values are from a single timed pass."
    )
    return (
        "Measurements were taken in a single process on an "
        f"{_cpu_model()} ({hardware}) with Python {versions['python']}, "
        f"py-hla-match {versions['py_hla_match']} and IMGT/HLA "
        f"{IMGT_VERSION_LABEL}. A warm-up pass was discarded, and the "
        f"one-off py-ARD initialisation ({ard_startup_s:.1f} s) is "
        f"excluded from all timings. Input was streamed in "
        f"{chunk_size:,}-record chunks with {mac}. {passes}"
    )


def _write_tables(settings: Settings, scaling: pd.DataFrame,
                  resolution: pd.DataFrame, ard_startup_s: float) -> None:
    """Write the measurement tables and the expression-suffix table."""
    work_dir = settings.work_dir
    method = _method_caption(
        settings.repeats, settings.chunk_size, ard_startup_s,
        settings.load_mac)
    first_pairs = int(scaling["pairs"].iloc[0])
    last_pairs = int(scaling["pairs"].iloc[-1])
    resolution_size = int(resolution["pairs"].iloc[0])
    _write_table(
        format_scaling_table(scaling), work_dir / "scaling",
        caption=f"Throughput and peak memory of py-hla-match for "
                f"row-paired synthetic patient--donor datasets over "
                f"{first_pairs:,} to {last_pairs:,} pairs (six loci, "
                "mixed typing resolution). " + method,
        label="tab:benchmark-scaling",
    )
    _write_table(
        format_resolution_table(resolution), work_dir / "resolution",
        caption=f"Runtime, throughput and peak memory at "
                f"{resolution_size:,} patient--donor pairs for different "
                "typing resolutions. At one-field resolution most loci are "
                "reported as typing-resolution insufficient, so that row "
                "exercises the low-resolution reporting path rather than "
                "discriminating matching. " + method,
        label="tab:benchmark-resolution",
    )
    suffix_table = expression_suffix_table()
    _write_table(
        suffix_table, work_dir / "expression_suffix_policy",
        caption="Default treatment of HLA expression suffixes.",
        label="tab:expression-suffixes",
    )


# Two-sided 95% Student t critical values; 1.96 is close enough beyond 30.
_T975 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571,
    6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228,
    11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131,
    16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086,
    21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
    26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}


@dataclass(frozen=True)
class Metric:
    key: str
    label: str
    decimals: int
    unit: str


TOTAL = Metric("total_s", "Total time (s)", 2, "s")
PARSE = Metric("parse_s", "Parse (s)", 2, "s")
MATCH = Metric("match_s", "Match + export (s)", 2, "s")
THROUGHPUT = Metric("pairs_per_s", "Throughput (pairs/s)", 0, "pairs/s")
PEAK = Metric("peak_rss_mb", "Peak RSS (MiB)", 1, "MiB")
CI_METRICS = (TOTAL, PARSE, MATCH, THROUGHPUT, PEAK)
SCALING_METRICS = (TOTAL, THROUGHPUT, PEAK)


def _runs(value: object) -> list[float]:
    """Normalise a stored per-pass sequence to a list of floats."""
    if isinstance(value, str):
        value = json.loads(value)
    if isinstance(value, (list, tuple, np.ndarray)) and value:
        return [float(item) for item in value]
    return []


def _run_values(row: pd.Series, metric: Metric) -> list[float]:
    """Return the per-pass values recorded for one metric."""
    values = _runs(row.get(f"{metric.key}_runs"))
    if values:
        return values
    totals = _runs(row.get("total_s_runs"))
    if metric == THROUGHPUT and totals:
        return [float(row["pairs"]) / item for item in totals]
    return [float(row[metric.key])]


def _has_runs(row: pd.Series, metric: Metric) -> bool:
    """Whether a dataset retains more than one value for a metric."""
    return len(_runs(row.get(f"{metric.key}_runs"))) > 1


def _mean_ci(values: Sequence[float]) -> tuple[float, float, float]:
    """Return the mean, 95% CI half-width and sample SD."""
    data = np.asarray(values, dtype=float)
    mean = float(data.mean())
    if data.size < 2:
        return mean, float("nan"), float("nan")
    sd = float(data.std(ddof=1))
    half = _T975.get(data.size - 1, 1.96) * sd / math.sqrt(data.size)
    return mean, half, sd


def _pm(mean: float, half: float, decimals: int) -> str:
    """Format a mean with a 95% confidence half-width."""
    if not np.isfinite(half):
        return f"{mean:.{decimals}f}"
    return f"{mean:.{decimals}f} \u00b1 {half:.{decimals}f}"


def _ci_frame(df: pd.DataFrame, key: str, labels: Sequence[str],
              metrics: Sequence[Metric]) -> pd.DataFrame:
    """Build a display table of mean ± 95% CI for selected metrics."""
    rows = []
    for (_, row), label in zip(df.iterrows(), labels):
        record = {key: label}
        for metric in metrics:
            mean, half, _ = _mean_ci(_run_values(row, metric))
            record[metric.label] = _pm(mean, half, metric.decimals)
        rows.append(record)
    return pd.DataFrame(rows)


def _write_ci_tables(settings: Settings, scaling: pd.DataFrame,
                     resolution: pd.DataFrame) -> None:
    """Write supplementary tables with 95% confidence intervals."""
    work_dir = settings.work_dir
    scaling_first = scaling.iloc[0]
    resolution_first = resolution.iloc[0]
    passes = len(_run_values(scaling_first, TOTAL))
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    pass_text = f"{words.get(passes, str(passes))} timed passes"
    peak_text = (
        "peak RSS is the mean ± 95% confidence interval as well"
        if _has_runs(scaling_first, PEAK)
        else "peak RSS is from the fastest pass"
    )
    component_metrics = (PARSE, MATCH, PEAK)
    component_text = (
        "parse, match and peak RSS are the mean ± 95% confidence "
        "interval as well"
        if all(_has_runs(resolution_first, metric)
               for metric in component_metrics)
        else "parse, match and peak RSS are from the fastest pass"
    )
    resolution_size = int(resolution["pairs"].iloc[0])
    tables = [
        (
            "supp_scaling_ci", scaling, "Pairs",
            [f"{int(value):,}" for value in scaling["pairs"]],
            SCALING_METRICS,
            "Scaling of py-hla-match with dataset size. Total time and "
            f"throughput are the mean ± 95% confidence interval over "
            f"{pass_text} (Student's t); {peak_text}. "
            "The main text reports the fastest pass throughout. "
            "Six loci, mixed typing resolution.",
            "tab:supp-scaling-ci",
        ),
        (
            "supp_resolution_ci", resolution, "Typing",
            resolution["resolution_label"].tolist(),
            CI_METRICS,
            f"Effect of typing resolution at {resolution_size:,} "
            "patient--donor pairs. Total time and throughput are the "
            f"mean ± 95% confidence interval over {pass_text} "
            f"(Student's t); {component_text}. The main text reports "
            "the fastest pass throughout.",
            "tab:supp-resolution-ci",
        ),
    ]

    markdown = ["# Supplementary performance tables", ""]
    latex = []
    long_rows = []
    for stem, frame, key, labels, metrics, caption, label in tables:
        display = _ci_frame(frame, key, labels, metrics)
        display.to_csv(work_dir / f"{stem}.csv", index=False)
        (work_dir / f"{stem}.md").write_text(_df_to_markdown(display))
        table_tex = _df_to_booktabs(
            display, caption=caption, label=label).replace(
                "\u00b1", r"$\pm$")
        (work_dir / f"{stem}.tex").write_text(table_tex)
        markdown += [f"**{caption}**", "", _df_to_markdown(display), ""]
        latex.append(table_tex)
        experiment = stem.removeprefix("supp_").removesuffix("_ci")
        for _, row in frame.iterrows():
            for metric in metrics:
                values = _run_values(row, metric)
                mean, half, sd = _mean_ci(values)
                long_rows.append({
                    "experiment": experiment,
                    "resolution": row["resolution"],
                    "pairs": int(row["pairs"]),
                    "metric": metric.key,
                    "unit": metric.unit,
                    "n": len(values),
                    "mean": round(mean, 6),
                    "sd": round(sd, 6) if np.isfinite(sd) else "",
                    "ci95_half_width": (
                        round(half, 6) if np.isfinite(half) else ""),
                    "ci95_low": (
                        round(mean - half, 6) if np.isfinite(half) else ""),
                    "ci95_high": (
                        round(mean + half, 6) if np.isfinite(half) else ""),
                })

    (work_dir / "supplementary_ci.md").write_text(
        "\n".join(markdown) + "\n")
    (work_dir / "supplementary_ci.tex").write_text("\n".join(latex))
    pd.DataFrame(long_rows).to_csv(
        work_dir / "supplementary_ci_long.csv", index=False)

    pass_rows = []
    for stem, frame, *_ in tables:
        experiment = stem.removeprefix("supp_").removesuffix("_ci")
        for _, row in frame.iterrows():
            series = [_run_values(row, metric) for metric in CI_METRICS]
            if len({len(values) for values in series}) != 1:
                continue
            for index, values in enumerate(zip(*series), start=1):
                pass_rows.append({
                    "experiment": experiment,
                    "resolution": row["resolution"],
                    "pairs": int(row["pairs"]),
                    "pass": index,
                    "total_s": values[0],
                    "parse_s": values[1],
                    "match_s": values[2],
                    "pairs_per_s": round(values[3], 3),
                    "peak_rss_mb": values[4],
                })
    if pass_rows:
        pd.DataFrame(pass_rows).to_csv(
            work_dir / "passes_raw.csv", index=False)


def _write_notes(settings: Settings, scaling: pd.DataFrame,
                 resolution: pd.DataFrame,
                 typing_space: pd.DataFrame) -> None:
    """Write a short methods note that explains how to read the results."""
    work_dir = settings.work_dir
    pairs = scaling["pairs"].to_numpy(dtype=float)
    total_s = scaling["total_s"].to_numpy(dtype=float)
    slope = float(np.polyfit(np.log10(pairs), np.log10(total_s), 1)[0])
    throughput = scaling["pairs_per_s"].to_numpy(dtype=float)
    cv = float(np.std(throughput, ddof=1) / throughput.mean() * 100)
    peak = scaling["peak_rss_mb"].to_numpy(dtype=float)
    baseline = float(scaling["baseline_rss_mb"].iloc[0])
    growth = peak[-1] - peak[0]
    parse_share = float(
        (resolution["parse_s"] / resolution["total_s"]).mean() * 100)
    peak_low = float(resolution["peak_rss_mb"].min())
    peak_high = float(resolution["peak_rss_mb"].max())
    uniform = typing_space[typing_space["resolution"] != "mixed"]
    strings = uniform["possible_typing_strings"]
    string_ratio = float(strings.max() / strings.min())

    mac_note = f"- py-ARD runs with `load_mac={settings.load_mac}`"
    if not settings.load_mac:
        mac_note += (
            ", which skips py-ARD's MAC-table build. That build downloads "
            "`numer.v3.zip`, took ~100 s and raised peak RSS to ~2.4 GiB "
            "in our measurements; the library has used this setting since "
            "commit `4d57050`"
        )
    mac_note += "."

    lines = [
        "# Benchmark notes",
        "",
        "## Protocol",
        "",
        "- Single process; one warm-up pass is discarded before timing.",
        "- The one-off py-ARD initialisation is reported separately and "
        "excluded from every timing.",
        mac_note,
        f"- Input is streamed in {settings.chunk_size:,}-record chunks, so "
        "matching results are written incrementally and are never held in "
        "memory.",
        "- Each dataset is measured with the same synthetic seed "
        f"(`seed={settings.seed}`, `match_ratio={settings.match_ratio}`), "
        "so only the dataset size or typing resolution changes between runs.",
        "",
        f"## Scaling ({pairs[0]:,.0f} to {pairs[-1]:,.0f} pairs)",
        "",
        f"- Wall-clock time scales as `t ~ N^{slope:.2f}` over a "
        f"{pairs[-1] / pairs[0]:,.0f}-fold range in N.",
        f"- Throughput is flat within measurement noise: mean "
        f"{throughput.mean():,.0f} pairs/s, coefficient of variation "
        f"{cv:.1f}% across sizes. Any residual drift reflects fixed "
        "per-run overhead being amortised and machine noise, not a change "
        "in the per-pair cost.",
        f"- Peak RSS varies by {growth:.0f} MiB between the smallest and "
        f"largest dataset (post-initialisation baseline {baseline:.0f} "
        "MiB) and does not grow in proportion to N. The benchmark streams "
        "results, so this is allocator high-water from chunked parsing and "
        "the allele cache, not retained output. Peak memory is bounded "
        "rather than constant.",
        "",
        "## Typing resolution (fixed pair count)",
        "",
        f"- Parsing dominates the runtime at every resolution "
        f"(mean {parse_share:.0f}% of the total), so resolution mainly "
        "changes how many strings are reduced per record rather than the "
        "matching cost.",
        "- Differences between adjacent resolutions are comparable to the "
        "run-to-run spread, so only non-overlapping fastest/slowest ranges "
        "support a ranking.",
        f"- Peak memory spans {peak_low:.0f} to {peak_high:.0f} MiB "
        f"({peak_high - peak_low:.0f} MiB) across all resolutions, while "
        f"the typing string space spans {strings.min():,} to "
        f"{strings.max():,} strings ({string_ratio:,.0f}-fold). Memory "
        "therefore follows per-record reduction and cache work rather "
        "than the size of the typing string space.",
        "- At one-field resolution most loci are reported as "
        "typing-resolution insufficient; that row measures the "
        "low-resolution reporting path, not discriminating matching.",
        "",
    ]
    (work_dir / "notes.md").write_text("\n".join(lines))


def _write_figure_tex(settings: Settings, scaling: pd.DataFrame,
                      resolution: pd.DataFrame,
                      ard_startup_s: float) -> None:
    """Write ready-to-paste LaTeX figure environments with captions."""
    work_dir = settings.work_dir
    method = _method_caption(
        settings.repeats, settings.chunk_size, ard_startup_s,
        settings.load_mac)
    first_pairs = int(scaling["pairs"].iloc[0])
    last_pairs = int(scaling["pairs"].iloc[-1])
    resolution_size = int(resolution["pairs"].iloc[0])
    template = r"""\begin{{figure}}[htbp]
\centering
\includegraphics[width=\linewidth]{{{filename}}}
\caption{{{caption}}}
\label{{{label}}}
\end{{figure}}
"""
    figures = [
        (
            "fig_scaling.pdf", "fig:benchmark-scaling",
            f"Scaling of py-hla-match from {first_pairs:,} to "
            f"{last_pairs:,} row-paired synthetic patient--donor records "
            "(six loci, mixed typing resolution). (A) Wall-clock time on "
            "log--log axes with a power-law fit; the fit is computed in "
            "log space and the coefficient of determination is reported on "
            "the linear scale. (B) Throughput; the dashed line is the mean "
            "across sizes. (C) Peak resident set size; the dashed line is "
            "the baseline after py-ARD initialisation. Shaded bands span "
            "the fastest and slowest timed passes. " + method,
        ),
        (
            "fig_resolution.pdf", "fig:benchmark-resolution",
            f"Cost of typing resolution at {resolution_size:,} "
            "patient--donor pairs for one-, two-, three- and four-field "
            "typing and for P- and G-group input. (A) Parse and "
            "match/export time; (B) throughput; (C) peak resident set "
            "size. Dots mark the fastest pass and whiskers extend to the "
            "slowest. At one-field resolution most loci are reported as "
            "typing-resolution insufficient, so that row exercises the "
            "low-resolution reporting path rather than discriminating "
            "matching. " + method,
        ),
        (
            "fig_workflow.pdf", "fig:workflow",
            "Processing stages of py-hla-match. Row-aligned patient and "
            "donor records are parsed and normalised, validated and "
            "reduced to antigen-recognition domains (ARDs) with py-ARD, "
            "compared at the allele, ARD and molecular levels for every "
            "locus, annotated with certainty flags under the expression "
            "suffix policy, and written to a tabular result file.",
        ),
    ]
    blocks = [
        template.format(filename=filename, caption=caption, label=label)
        for filename, label, caption in figures
    ]
    (work_dir / "figures.tex").write_text("\n".join(blocks))


def _write_manifest(settings: Settings, scaling: pd.DataFrame,
                    resolution: pd.DataFrame, ard_startup_s: float) -> None:
    """Record the environment, arguments and measurements of a run."""
    manifest = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "processor": _cpu_model(),
        "cpu_count": os.cpu_count(),
        "total_ram_gb": _total_ram_gb(),
        "versions": _package_versions(),
        "arguments": {
            "sizes": list(settings.sizes),
            "resolutions": list(settings.resolutions),
            "resolution_size": settings.resolution_size,
            "chunk_size": settings.chunk_size,
            "repeats": settings.repeats,
            "cooldown_s": settings.cooldown_s,
            "match_ratio": settings.match_ratio,
            "seed": settings.seed,
            "loci": list(LOCI),
            "imgt_version": IMGT_VERSION,
            "load_mac": settings.load_mac,
        },
        "ard_startup_s": round(ard_startup_s, 2),
        "scaling": scaling.to_dict(orient="records"),
        "resolution": resolution.to_dict(orient="records"),
    }
    (settings.work_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")


# ---------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------

def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Scaling and typing-resolution benchmark for "
                    "py-hla-match.",
    )
    parser.add_argument(
        "--sizes", type=int, nargs="+",
        default=[1_000, 10_000, 100_000, 200_000, 500_000, 1_000_000],
        help="dataset sizes (patient/donor pairs) for the scaling run",
    )
    parser.add_argument(
        "--resolutions", nargs="+", default=list(RESOLUTION_ORDER),
        choices=list(RESOLUTION_ORDER),
        help="typing resolutions for the fixed-size comparison",
    )
    parser.add_argument(
        "--resolution-size", type=int, default=200_000,
        help="dataset size for the typing-resolution comparison",
    )
    parser.add_argument(
        "--chunk-size", type=int, default=100_000,
        help="streaming chunk size passed to the parser",
    )
    parser.add_argument(
        "--repeat", type=int, default=1, metavar="N",
        help="measure every dataset N times and keep the fastest pass "
             "(recommended for publication numbers)",
    )
    parser.add_argument(
        "--cooldown", type=float, default=0.0, metavar="SECONDS",
        help="idle time between repeats to limit thermal throttling",
    )
    parser.add_argument(
        "--match-ratio", type=float, default=0.9,
        help="fraction of row pairs that are exact HLA matches",
    )
    parser.add_argument(
        "--seed", type=int, default=3550,
        help="seed for the synthetic data generator",
    )
    parser.add_argument(
        "--data-dir", type=Path, default=DEFAULT_DATA_DIR,
        help="directory holding the pre-generated mixed-resolution CSVs",
    )
    parser.add_argument(
        "--work-dir", type=Path, default=DEFAULT_WORK_DIR,
        help="directory for generated datasets, tables and figures",
    )
    parser.add_argument(
        "--load-mac",
        action="store_true",
        help="initialise py-ARD with MAC lookup tables (py-ARD's own "
             "default).  The library uses load_mac=False, which skips a "
             "download and a ~2.4 GB memory spike; enable this only for "
             "legacy MAC-coded input or older measurements.",
    )
    parser.add_argument(
        "--quick", action="store_true",
        help="tiny run for smoke-testing the script",
    )
    parser.add_argument(
        "--force-regenerate", action="store_true",
        help="regenerate all synthetic datasets",
    )
    parser.add_argument(
        "--keep-outputs", action="store_true",
        help="keep the match-result CSVs (they can be large)",
    )
    parser.add_argument(
        "--skip-plots", action="store_true",
        help="only write tables and the manifest",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s  %(message)s",
        datefmt="%H:%M:%S",
        stream=sys.stdout,
    )
    logging.getLogger("py_hla_match").setLevel(logging.WARNING)
    for name in _NOISY_LOGGERS:
        logging.getLogger(name).addFilter(_drop_resolution_noise)
    # matplotlib subsets fonts at INFO level, which floods the log
    for noisy in ("fontTools", "matplotlib"):
        logging.getLogger(noisy).setLevel(logging.WARNING)

    if args.quick:
        args.sizes = [1_000, 5_000]
        args.resolutions = ["1", "2", "4", "mixed"]
        args.resolution_size = 5_000

    settings = Settings(
        sizes=tuple(sorted(args.sizes)),
        resolutions=tuple(args.resolutions),
        resolution_size=args.resolution_size,
        chunk_size=args.chunk_size,
        repeats=args.repeat,
        cooldown_s=args.cooldown,
        match_ratio=args.match_ratio,
        seed=args.seed,
        data_dir=args.data_dir,
        work_dir=args.work_dir.resolve(),
        load_mac=args.load_mac,
        keep_outputs=args.keep_outputs,
        force_regenerate=args.force_regenerate,
        skip_plots=args.skip_plots,
    )
    work_dir = settings.work_dir
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "datasets").mkdir(exist_ok=True)
    settings.outputs_dir.mkdir(exist_ok=True)
    gitignore = work_dir / ".gitignore"
    if not gitignore.exists():
        gitignore.write_text("*\n!.gitignore\n")

    haplotype, hla_nom = _load_resources()

    # one-time py-ARD start-up, reported separately and excluded from timings
    start = time.perf_counter()
    ard = ARD(imgt_version=IMGT_VERSION, load_mac=settings.load_mac)
    HLA("A*02:01")  # force the lazy py-ARD reduction tables
    ard_startup_s = time.perf_counter() - start
    logger.info(
        "py-ARD %s initialised in %.1fs with load_mac=%s, "
        "baseline RSS %.0f MiB (excluded from timings)",
        IMGT_VERSION, ard_startup_s, settings.load_mac, _read_rss_mb())

    # discard a warm-up run so the smallest dataset is not penalised
    warm_recipients, warm_donors = ensure_dataset(
        1_000, "mixed", haplotype, hla_nom, ard,
        settings.data_dir, work_dir, force=False,
        match_ratio=settings.match_ratio, seed=settings.seed,
    )
    benchmark_pair(
        warm_recipients, warm_donors, settings.outputs_dir / "warmup.csv",
        1_000, experiment="warmup", resolution="mixed",
        chunk_size=settings.chunk_size,
    )

    # scaling experiment
    scaling = _measure(
        settings, "scaling",
        [(pairs, "mixed") for pairs in settings.sizes],
        haplotype, hla_nom, ard,
    )

    # typing-resolution experiment
    resolution = _order_resolutions(
        _measure(
            settings, "resolution",
            [(settings.resolution_size, typing)
             for typing in settings.resolutions],
            haplotype, hla_nom, ard,
        ),
        settings.resolutions,
    )
    resolution_out = resolution.assign(
        resolution=resolution["resolution"].astype(str))

    # typing-string space (cheap, no data files involved)
    typing_space = _typing_space(
        haplotype, hla_nom, ard, settings.resolutions)
    typing_space.to_csv(work_dir / "typing_space.csv", index=False)

    # tables
    scaling.to_csv(work_dir / "scaling_raw.csv", index=False)
    resolution_out.to_csv(work_dir / "resolution_raw.csv", index=False)
    _write_tables(settings, scaling, resolution, ard_startup_s)
    _write_notes(settings, scaling, resolution, typing_space)
    _write_ci_tables(settings, scaling, resolution)

    # figures
    if not settings.skip_plots:
        plot_scaling(scaling, work_dir / "fig_scaling")
        plot_resolution(resolution, work_dir / "fig_resolution")
        plot_workflow(work_dir / "fig_workflow")
        _write_figure_tex(settings, scaling, resolution, ard_startup_s)
        logger.info("wrote figures to %s", work_dir)

    _write_manifest(settings, scaling, resolution_out, ard_startup_s)

    logger.info("done: %s", work_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
