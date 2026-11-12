import csv
import io
import os
import random
from collections import Counter
from typing import Dict, List, Optional


class SyntheticDataGenerator:
    """
    Generate synthetic HLA typing datasets from haplotype frequencies.

    An individual's full HLA type is assembled by drawing two haplotypes
    from the provided frequency distribution (one per chromosome),
    yielding realistic heterozygous and occasionally homozygous typings
    across six loci.


    :param haplotype_freq_data: Raw text content of a haplotype
        frequency file. Expected CSV format with columns for haplotype
        string (index 1) and frequency float (index 3).
    :type haplotype_freq_data: str
    :param hla_nom_data: Optional raw text content of an IPD-IMGT/HLA
        nomenclature file (`hla_nom.txt` format) used to extend the
        two-field haplotype alleles to their deepest available (up to
        four-field) typings. If omitted, typings are generated at
        two-field resolution.
    :type hla_nom_data: str, optional
    :param ard_instance: Optional py-ard ``ARD`` instance used for
        P- and G-group reduction. Must be pinned to the same
        IPD-IMGT/HLA version as *hla_nom_data* (e.g. 3550). If
        omitted, no P/G group typings are generated.
    :type ard_instance: pyard.ard.ARD, optional
    :param seed: Seed of the dedicated random number generator.
        Defaults to 3550, matching the IPD-IMGT/HLA version the
        nomenclature resource is pinned to, so one number carries
        the provenance of both the data source and the randomness.
        For a given Python version, the same seed (plus record count
        and match ratio) reproduces the emitted files bit-for-bit.
    :type seed: int, optional

    :raises ValueError: If no valid frequency data can be parsed from
        *haplotype_freq_data*, or if *hla_nom_data* is given but no
        valid nomenclature entries can be parsed from it.
    """

    # relative weights for the typing resolution
    # Note: those are choosen somewhat arbitrarily
    RESOLUTION_WEIGHTS: Dict[str, float] = {
        "1": 0.02,  # allele group only (e.g. A*02)
        "2": 0.35,  # two-field typing (e.g. A*02:01)
        "3": 0.15,  # three-field typing (e.g. A*02:01:01)
        "P": 0.25,  # P-group typing (e.g. A*02:01P)
        "G": 0.15,  # G-group typing (e.g. A*02:01:01G)
        "4": 0.08,  # four-field typing (e.g. A*02:01:01:01)
    }

    def __init__(self, haplotype_freq_data: str,
                 hla_nom_data: Optional[str] = None,
                 ard_instance=None,
                 seed: int = 3550):
        self.haplotypes: List[str] = []
        self.frequencies: List[float] = []
        self._parse_haplotype_data(haplotype_freq_data)

        # optional lookup extending two-field haplotype alleles to
        # their deepest (up to four-field) nomenclature typings
        self.allele_extensions: Dict[str, List[str]] = {}
        if hla_nom_data is not None:
            self._parse_nomenclature_data(hla_nom_data)

        # optional py-ard instance for P/G group reduction and a
        # per-allele cache of its reduction results
        self.ard = ard_instance
        self._pg_cache: Dict[str, Dict[str, Optional[str]]] = {}

        # freeze randomness for reproducibility
        self.seed = seed
        self.seeded_rng: random.Random = random.Random(seed)

        # define loci in the order they appear in haplotype string
        self.loci = ["A", "B", "C", "DRB1", "DQB1", "DPB1"]

    def _parse_haplotype_data(self, data: str):
        """
        Parse raw haplotype frequency text into internal lists.

        Reads a CSV-formatted string, extracts haplotype identifiers and
        their associated frequencies, filters entries outside the
        ``[0.0, 1.0]`` range, and normalises the remaining frequencies
        to sum to 1.0.

        :param data: Raw CSV text with header row. Column at index 1
            contains the hyphen-delimited haplotype string, column at
            index 3 contains the frequency as a float.
        :type data: str

        :raises ValueError: If no rows with valid frequencies remain
            after filtering.
        """
        # use io.StringIO to treat the string data as a file
        data_file = io.StringIO(data)
        reader = csv.reader(data_file)

        # skip header
        next(reader, None)

        haplotypes_raw = []
        frequencies_raw = []

        for row in reader:
            if not row:
                continue
            try:
                haplotype_str = row[1]
                # some frequencies in the sample are > 1.0, which is not
                # possible. We will collect all valid floats and then
                # normalize them.
                frequency = float(row[3])
                if 0.0 <= frequency <= 1.0:  # Simple validation
                    haplotypes_raw.append(haplotype_str)
                    frequencies_raw.append(frequency)
            except (IndexError, ValueError):
                # skip malformed rows
                pass

        # normalize frequencies so they sum to 1, making them a valid
        # probability distribution
        total_freq = sum(frequencies_raw)
        if total_freq > 0:
            self.haplotypes = haplotypes_raw
            self.frequencies = [f / total_freq for f in frequencies_raw]
        else:
            raise ValueError("No valid frequency data could be parsed.")

    def _parse_nomenclature_data(self, data: str):
        """
        Parse raw IPD-IMGT/HLA nomenclature text into an allele
        extension lookup.

        :param data: Raw nomenclature file content, including leading
            ``#`` comment lines.
        :type data: str

        :raises ValueError: If no extendable (deeper than two-field)
            typings can be parsed from *data*.
        """
        for line in data.splitlines():
            if not line.strip() or line.startswith('#'):
                continue

            # expected format:
            # locus;typing;date;date_deleted;replaced_with;comment
            parts = line.split(';')
            if len(parts) < 4:
                continue
            locus = parts[0].rstrip('*')
            typing = parts[1]

            # extensions are three- and four-field typings; deleted
            # alleles and expression-suffix typings (N, L, S, ...)
            # are not used as extensions
            depth = typing.count(':') + 1
            if (depth not in (3, 4) or parts[3]
                    or not typing.replace(':', '').isdigit()):
                continue

            key = f"{locus}*{':'.join(typing.split(':')[:2])}"
            extended = f"{locus}*{typing}"

            self.allele_extensions.setdefault(key, []).append(extended)

        # prune each two-field family to its extended typings: a
        # three-field name with an eligible four-field descendant is
        # still reported via truncation of that descendant, so only
        # names without such a descendant stay as candidates
        for key, candidates in self.allele_extensions.items():
            names = set(candidates)

            three_field_parents = {
                name.rsplit(":", 1)[0]
                for name in names
                if name.count(":") == 3
            }

            self.allele_extensions[key] = sorted(
                names - three_field_parents
            )

        if not self.allele_extensions:
            raise ValueError("No valid nomenclature data could be parsed.")

    def _pg_typing(self, allele: str, redux_type: str) -> Optional[str]:
        """
        P- or G-group typing for *allele* via py-ard reduction.

        Reductions are cached per allele. A result is accepted as a
        genuine group typing only if it carries the group suffix
        with the field count enforced by HLA nomenclature (P groups
        have two fields, G groups three). Py-ard returns the unchanged
        allele when the allele is covered by no group.

        :param allele: Allele string to reduce (e.g.
            ``A*02:01:01:01``).
        :type allele: str
        :param redux_type: Either ``"P"`` or ``"G"``.
        :type redux_type: str

        :returns: The P/G group typing (e.g. ``A*02:01P``), or
            None if no py-ard instance was provided or the allele is
            covered by no group of the requested type.
        :rtype: str, optional
        """
        if self.ard is None:
            return None

        cache = self._pg_cache.setdefault(allele, {})
        if redux_type not in cache:
            typing = None
            try:
                redux = self.ard.redux(allele, redux_type)
            except Exception:
                redux = None

            # plain (numeric) alleles never end in 'P' or 'G'
            expected_fields = 1 if redux_type == "P" else 2
            if (redux and redux != allele
                    and redux.endswith(redux_type)
                    and redux.count(":") == expected_fields):
                typing = redux

            cache[redux_type] = typing

        return cache[redux_type]

    def _resolve_allele(self, allele: str) -> str:
        """
        Resolve a drawn two-field haplotype allele to a typing of
        randomly chosen resolution.

        :param allele: Two-field allele string drawn from a haplotype.
        :type allele: str

        :returns: The typing string, e.g. ``A*02``, ``A*02:01``,
            ``A*02:01:01``, ``A*02:01P``, ``A*02:01:01G`` or
            ``A*02:01:01:01``.
        :rtype: str
        """
        candidates = self.allele_extensions.get(allele)
        extended = self.seeded_rng.choice(candidates) if candidates else allele
        depth = extended.count(":") + 1

        category = self.seeded_rng.choices(
            list(self.RESOLUTION_WEIGHTS),
            weights=list(self.RESOLUTION_WEIGHTS.values())
        )[0]

        if category in ("P", "G"):
            group = self._pg_typing(extended, category)
            if group is not None:
                return group
            category = "4"

        # degrade deeper requests to the deepest available typing
        target_depth = int(category)
        if target_depth >= depth:
            return extended

        fields = extended.split(":")
        return ":".join(fields[:target_depth])

    def typing_support_sizes(self) -> Dict[str, int]:
        """
        Enumerate the exact space of typing strings the generator
        can emit.

        :returns: Counts of reachable source alleles, extension
            candidates and possible typing strings (collisions
            between reported strings included).
        :rtype: Dict[str, int]
        """
        # only alleles belonging to positive-probability haplotypes
        # are reachable
        source_alleles = {
            allele
            for haplotype, frequency in zip(
                self.haplotypes, self.frequencies
            )
            if frequency > 0
            for allele in haplotype.split('-')
        }

        candidates = {
            extended
            for allele in source_alleles
            for extended in self.allele_extensions.get(allele, [allele])
        }

        reported = set()

        for extended in candidates:
            for category, weight in self.RESOLUTION_WEIGHTS.items():
                if weight <= 0:
                    continue

                if category in ("P", "G"):
                    group = self._pg_typing(extended, category)
                    if group is not None:
                        reported.add(group)
                        continue

                    # same fallback as _resolve_allele()
                    category = "4"

                reported.add(
                    ":".join(extended.split(":")[:int(category)])
                )

        return {
            "reachable_source_alleles": len(source_alleles),
            "reachable_candidates": len(candidates),
            "possible_typing_strings": len(reported),
        }

    def _generate_individual(self) -> Dict[str, str]:
        """
        Generate a full HLA type for a single individual.

        Draws two haplotypes from the frequency distribution (with
        replacement) and assigns alleles to each locus for both
        chromosomes.

        :returns: HLA type keyed by ``"{locus}*1"`` and ``"{locus}*2"``
            for each of the six loci (e.g. ``{"A*1": "02:01", ...}``).
        :rtype: Dict[str, str]
        """
        # select two haplotypes based on the provided frequencies. `k=2`
        # means two draws, which can be the same (homozygous) or different
        chosen_haplotypes = self.seeded_rng.choices(
            self.haplotypes, weights=self.frequencies, k=2
        )

        alleles1 = chosen_haplotypes[0].split('-')
        alleles2 = chosen_haplotypes[1].split('-')

        hla_type = {}
        for i, locus in enumerate(self.loci):
            hla_type[f"{locus}*1"] = self._resolve_allele(alleles1[i])
            hla_type[f"{locus}*2"] = self._resolve_allele(alleles2[i])

        return hla_type

    def generate_datasets(
            self,
            num_records: int = 100,
            match_ratio: float = 0.2,
            output_dir: str = '.',
            file_suffix: str = ''
    ) -> Dict[int, bool]:
        """
        Generate and write recipient and donor row-paired CSV files to
        disk.

        Creates *num_records* recipients and *num_records* donors.
        py-hla-match pairs the files by row position (record *i* of
        the recipient file is matched against record *i* of the donor
        file), so donor *i* is generated against recipient *i* and the
        row order of both files must stay aligned. A fraction of the
        rows (controlled by *match_ratio*) holds HLA matches.

        :param num_records: Number of records to generate for each of
            the recipient and donor files.
        :type num_records: int
        :param match_ratio: Fraction of rows with an HLA match
            between the recipient and its paired donor, in the range
            ``[0.0, 1.0]``.
        :type match_ratio: float
        :param output_dir: Directory in which to write the output CSV
            files. Will be created if it does not exist.
        :type output_dir: str
        :param file_suffix: Suffix appended to output filenames before
            the ``.csv`` extension (e.g. ``"_1000"`` yields
            ``recipients_1000.csv``).
        :type file_suffix: str

        :returns: Ground-truth per row, key uses by zero-based row number
            (matching the ``pair_index`` column of the match results):
            True for a HLA match between the row's
            recipient and donor, False for an independently drawn
            donor differing in at least one typing.
        :rtype: Dict[int, bool]
        """
        recipient_path = os.path.join(
            output_dir, f"recipients{file_suffix}.csv"
        )
        donor_path = os.path.join(
            output_dir, f"donors{file_suffix}.csv"
        )

        # create the output directory if it does not exist yet
        os.makedirs(output_dir, exist_ok=True)

        if not 0.0 <= match_ratio <= 1.0:
            raise ValueError("match_ratio must be in the range [0.0, 1.0].")

        # freeze randomness
        self.seeded_rng = random.Random(self.seed)

        recipients = []
        donors = []
        match_ground_truth = {}

        # 1) generate all recipients
        for i in range(num_records):
            rec_id = f"REC-{i+1:04d}"
            hla_data = self._generate_individual()
            recipients.append({"ID": rec_id, **hla_data})

        # 2) generate one donor per recipient row. The row position is
        # the pairing, so the donors are written against their
        # recipients and must NOT be shuffled.
        num_matches = int(num_records * match_ratio)

        # randomly select the row numbers holding matches, so matches
        # are not all clustered at the start of the files
        match_rows = set(
            self.seeded_rng.sample(range(num_records), num_matches)
        )

        for i, recipient in enumerate(recipients):
            if i in match_rows:
                donor_id = f"DON-M-{i+1:04d}"

                # create a donor with the exact same HLA data as the
                # row's recipient
                # Note: py-hla-match has no shortcut for equal alleles,
                # i.e., it will still perform the full matching logic
                donor_hla = {
                    key: val for key, val in recipient.items()
                    if key != "ID"
                }

                # store the ground truth
                match_ground_truth[i] = True
            else:
                donor_id = f"DON-MM-{i+1:04d}"

                # create an independent donor, redrawing in the
                # unlikely event that all twelve typings coincide with
                # the row's recipient
                donor_hla = self._generate_individual()
                while all(donor_hla[f"{locus}*{j}"]
                          == recipient[f"{locus}*{j}"]
                          for locus in self.loci for j in [1, 2]):
                    donor_hla = self._generate_individual()

                # store the ground truth
                match_ground_truth[i] = False

            donors.append({"ID": donor_id, **donor_hla})

        # 3) summarize the emitted typings while they are in memory.
        # Every unique typing string (across all emitted resolutions)
        # is resolved -- and thereby cached -- once by the matching
        # step
        rec_typings = [val for rec in recipients
                       for key, val in rec.items() if key != "ID"]
        don_typings = [val for don in donors
                       for key, val in don.items() if key != "ID"]

        tally = Counter(
            f"{typing[-1]}-group" if typing[-1:] in ("P", "G")
            else f"{typing.count(':') + 1}-field"
            for typing in rec_typings
        )

        # 4) write recipient csv
        rec_headers = ['ID'] + [
            f"patient-{locus}*{j}" for locus in self.loci for j in [1, 2]
        ]
        with open(recipient_path, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(rec_headers)
            for rec in recipients:
                row = [rec['ID']] + [
                    rec[f"{locus}*{j}"] for locus in self.loci
                    for j in [1, 2]
                ]
                writer.writerow(row)

        # 5) write donor csv
        don_headers = ['ID'] + [
            f"donor-{locus}*{j}" for locus in self.loci for j in [1, 2]
        ]
        with open(donor_path, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(don_headers)
            for don in donors:
                row = [don['ID']] + [
                    don[f"{locus}*{j}"] for locus in self.loci
                    for j in [1, 2]
                ]
                writer.writerow(row)

        print(f"Successfully generated '{recipient_path}' and '{donor_path}'.")
        print(f"Total Records: {num_records} per file, paired by row.")
        print(f"Guaranteed Matches: {num_matches} ({match_ratio*100:.0f}%) "
              "of the rows.")
        print(f"Typing resolutions (recipients): "
              f"{dict(sorted(tally.items()))}")
        print(f"Unique alleles (recipients, over all resolutions): "
              f"{len(set(rec_typings))}")
        print(f"Unique alleles (donors, over all resolutions): "
              f"{len(set(don_typings))}")

        return match_ground_truth


if __name__ == "__main__":

    # anchor paths at this script's location so the generator works
    # regardless of the current working directory
    SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

    # haplotype frequency data
    haplotype_file_path = os.path.join(
        SCRIPT_DIR, "resources", "dkms_haplotype_frequencies.txt"
    )
    with open(haplotype_file_path, 'r') as f:
        haplotype_data_string = f.read()

    # IPD-IMGT/HLA nomenclature (hla_nom.txt) used to extend the
    # two-field haplotype alleles to typings covering all four fields
    hla_nom_file_path = os.path.join(
        SCRIPT_DIR, "resources", "3550_hla_nom.txt"
    )
    with open(hla_nom_file_path, 'r') as f:
        hla_nom_data_string = f.read()

    # py-ard for P/G group reduction, pinned to the same IPD-IMGT/HLA
    # version as the nomenclature resources (3.55.0 == "3550")
    from pyard import ard as pyard_ard

    ard_instance = pyard_ard.ARD(imgt_version="3550", load_mac=False)

    generator = SyntheticDataGenerator(
        haplotype_freq_data=haplotype_data_string,
        hla_nom_data=hla_nom_data_string,
        ard_instance=ard_instance
    )

    print(f"Mixing typing resolutions with weights: "
          f"{generator.RESOLUTION_WEIGHTS}")
    print(f"Frozen randomness: seed {generator.seed} "
          f"(== IPD-IMGT/HLA version of the resource files)")
    print(f"Extending {len(generator.allele_extensions)} two-field "
          "alleles to their extended nomenclature typings.")
    print("Possible typing strings (reachable source alleles only): "
          f"{generator.typing_support_sizes()}")

    dataset_sizes = [1000, 10000, 100000, 200000, 500000, 1000000]

    for num_records in dataset_sizes:
        generator.generate_datasets(
            num_records=num_records,
            match_ratio=0.9,
            output_dir=os.path.join(
                SCRIPT_DIR, "..", "data", "synthetic_data"
            ),
            file_suffix=f"_{num_records}"
        )
