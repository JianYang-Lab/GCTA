#!/usr/bin/env python3

"""Subpopulation-standardized GRM regression test.

The typed `grm build --subpopulation-file` command (and its dosage spelling)
runs the GenotypeData-backed construction; the oracle formulas are
independent of GCTA. When the pinned legacy reference is configured, the
retired raw spellings (`--make-grm-v1 --sub-popu`, `--make-grm
--sub-popu` on dosage data) run on that binary as the historical oracle and
are compared byte for byte against the typed artifacts.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import assert_floats_close, read_floats, run_gcta
from plink import write_plink

SCENARIOS = ("subpop_grm",)
GROUPS = ["A", "A", "A", "A", "B", "B", "B", "B"]
MARKERS = [
    [0, 1, 2, 0, 1, 2, None, 2],
    [2, 2, 0, 1, 2, 0, 1, 0],
    [0, 0, 0, 0, 2, 2, 2, 2],
    [None, 1, 2, None, 0, 2, 1, None],
    [1, 1, 1, 1, 1, 1, 1, 1],
    [0, 2, 1, 0, 2, 1, 0, 2],
]
DOSAGE_GROUPS = ["A", "A", "B", "B"]
DOSAGE_MARKERS = [
    [0.0, 1.0, 1.0, 2.0],
    [0.0, 0.0, 0.0, 2.0],
    [2.0, 2.0, 0.0, 0.0],
]


def expected_subpopulation_grm():
    sample_count = len(MARKERS[0])
    standardized = [[0.0] * sample_count for _ in MARKERS]
    for marker_index, marker in enumerate(MARKERS):
        for group in ("A", "B"):
            indices = [index for index, value in enumerate(GROUPS) if value == group and marker[index] is not None]
            mean = sum(marker[index] for index in indices) / len(indices)
            variance = mean * (1.0 - 0.5 * mean)
            scale = 0.0 if variance < 1e-50 else 1.0 / (variance**0.5)
            for index in indices:
                standardized[marker_index][index] = (marker[index] - mean) * scale
    values = []
    counts = []
    for row in range(sample_count):
        for column in range(row + 1):
            indices = [
                index for index, marker in enumerate(MARKERS) if marker[row] is not None and marker[column] is not None
            ]
            counts.append(float(len(indices)))
            if indices:
                values.append(
                    sum(standardized[index][row] * standardized[index][column] for index in indices) / len(indices)
                )
            else:
                values.append(0.0)
    return values, counts


def expected_subpopulation_dosage_grm():
    sample_count = len(DOSAGE_MARKERS[0])
    standardized = [[0.0] * sample_count for _ in DOSAGE_MARKERS]
    for marker_index, marker in enumerate(DOSAGE_MARKERS):
        for group in ("A", "B"):
            indices = [index for index, value in enumerate(DOSAGE_GROUPS) if value == group]
            mean = sum(marker[index] for index in indices) / len(indices)
            variance = sum((marker[index] - mean) ** 2 for index in indices) / (len(indices) - 1.0)
            scale = 0.0 if variance < 1e-50 else 1.0 / (variance**0.5)
            for index in indices:
                standardized[marker_index][index] = (marker[index] - mean) * scale
    values = []
    counts = []
    for row in range(sample_count):
        for column in range(row + 1):
            counts.append(float(len(DOSAGE_MARKERS)))
            values.append(
                sum(
                    standardized[marker_index][row] * standardized[marker_index][column]
                    for marker_index in range(len(DOSAGE_MARKERS))
                )
                / len(DOSAGE_MARKERS)
            )
    return values, counts


def write_mach_dosage(prefix):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    dose = prefix.with_suffix(".dose")
    info = prefix.with_suffix(".info")
    groups = prefix.with_suffix(".groups")
    sample_count = len(DOSAGE_MARKERS[0])
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE " + " ".join(str(marker[sample]) for marker in DOSAGE_MARKERS) + "\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(len(DOSAGE_MARKERS))),
        encoding="utf-8",
    )
    # The colon form exposes the sample token as both family and individual ID.
    groups.write_text(
        "".join(f"F1:I{index}\tF1:I{index}\t{group}\n" for index, group in enumerate(DOSAGE_GROUPS)),
        encoding="utf-8",
    )
    return dose, info, groups


def assert_subpopulation_log(output, expected_count):
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert f"Sub-population information for {expected_count} individuals matched" in log, (
        "The GenotypeData-backed subpopulation construction was not selected"
    )


def run_reference_grm(reference, work, name, arguments, threads):
    """The retired raw spelling on the pinned reference binary, or None."""
    if not reference:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
        return None
    output = run_gcta(reference, work, name, arguments, threads=threads)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" in console, "The legacy GRM path was not selected on the reference"
    return output


def check(gcta, work, threads, reference=None):
    prefix = Path(work) / "input" / "population"
    write_plink(prefix, MARKERS)
    groups = Path(work) / "groups.txt"
    groups.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["grm", "build", "--bfile", prefix, "--subpopulation-file", groups],
        threads=threads,
    )
    assert_subpopulation_log(output, len(GROUPS))
    expected_values, expected_counts = expected_subpopulation_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts

    legacy_output = run_reference_grm(
        reference,
        work,
        "grm_legacy",
        ["--bfile", prefix, "--make-grm-v1", "--sub-popu", groups],
        threads,
    )
    if legacy_output is not None:
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
            assert output.with_suffix(suffix).read_bytes() == legacy_output.with_suffix(suffix).read_bytes(), suffix
    return output


def check_dosage(gcta, work, threads, reference=None):
    dose, info, groups = write_mach_dosage(Path(work) / "input" / "dosage")
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["grm", "build", "--dosage-mach", dose, info, "--subpopulation-file", groups],
        threads=threads,
    )
    assert_subpopulation_log(output, len(DOSAGE_GROUPS))
    expected_values, expected_counts = expected_subpopulation_dosage_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    ids = output.with_suffix(".grm.id").read_text(encoding="utf-8").splitlines()
    assert ids == [f"F1:I{index}\tF1:I{index}" for index in range(len(DOSAGE_GROUPS))]

    legacy_output = run_reference_grm(
        reference,
        work,
        "grm_dosage_legacy",
        ["--dosage-mach", dose, info, "--make-grm", "--sub-popu", groups],
        threads,
    )
    if legacy_output is not None:
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
            assert output.with_suffix(suffix).read_bytes() == legacy_output.with_suffix(suffix).read_bytes(), suffix
    return output


def main():
    parser = argparse.ArgumentParser(description="GCTA subpopulation GRM regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "when omitted, that comparison is skipped with an explicit notice",
    )
    args = parser.parse_args()
    single = check(args.gcta, Path(args.work) / "single", 1, args.reference)
    multi = check(args.gcta, Path(args.work) / "multi", 4, args.reference)
    assert single.with_suffix(".grm.bin").read_bytes() == multi.with_suffix(".grm.bin").read_bytes()
    assert single.with_suffix(".grm.N.bin").read_bytes() == multi.with_suffix(".grm.N.bin").read_bytes()
    dosage_single = check_dosage(args.gcta, Path(args.work) / "dosage_single", 1, args.reference)
    dosage_multi = check_dosage(args.gcta, Path(args.work) / "dosage_multi", 4, args.reference)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert dosage_single.with_suffix(suffix).read_bytes() == dosage_multi.with_suffix(suffix).read_bytes()
    print("Passed subpopulation GRM regression scenarios")


if __name__ == "__main__":
    main()
