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
import math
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
PARTIAL_GROUPS = ["B", "A", "A", "B"]
PARTIAL_MARKERS = [[0, 1, 2, 1, 2]]
PARTIAL_DOSAGE_MARKERS = [[0.0, 1.0, 2.0, 1.0, 2.0]]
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


def expected_partial_subpopulation_grm():
    marker = PARTIAL_MARKERS[0]
    standardized = [0.0] * len(PARTIAL_GROUPS)
    for group in ("A", "B"):
        indices = [index for index, value in enumerate(PARTIAL_GROUPS) if value == group]
        mean = sum(marker[index] for index in indices) / len(indices)
        variance = mean * (1.0 - 0.5 * mean)
        scale = 0.0 if variance < 1e-50 else 1.0 / (variance**0.5)
        for index in indices:
            standardized[index] = (marker[index] - mean) * scale
    values = [
        standardized[row] * standardized[column] for row in range(len(PARTIAL_GROUPS)) for column in range(row + 1)
    ]
    return values, [1.0] * len(values)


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


def expected_partial_dosage_f3_grm():
    marker = PARTIAL_DOSAGE_MARKERS[0]
    sample_count = len(PARTIAL_GROUPS)
    standardized = [0.0] * sample_count
    for group in ("A", "B"):
        indices = [index for index, value in enumerate(PARTIAL_GROUPS) if value == group]
        mean = sum(marker[index] for index in indices) / len(indices)
        variance = sum((marker[index] - mean) ** 2 for index in indices) / (len(indices) - 1.0)
        scale = 0.0 if variance < 1e-50 else 1.0 / (variance**0.5)
        for index in indices:
            standardized[index] = (marker[index] - mean) * scale

    # Allele frequencies are calculated before matching. Only the retained
    # prefix contributes to the global dosage variance used by the F3 diagonal.
    mu = sum(marker) / len(marker)
    variance = sum((marker[index] - mu) ** 2 for index in range(sample_count)) / (sample_count - 1.0)
    scale = 1.0 / (variance**0.5)
    values = []
    for row in range(sample_count):
        for column in range(row + 1):
            if row == column:
                values.append(standardized[row] * (standardized[row] + (mu - 1.0) * scale))
            else:
                values.append(standardized[row] * standardized[column])
    return values, [1.0] * len(values)


def write_mach_dosage(prefix, markers=DOSAGE_MARKERS, group_labels=DOSAGE_GROUPS):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    dose = prefix.with_suffix(".dose")
    info = prefix.with_suffix(".info")
    groups = prefix.with_suffix(".groups")
    sample_count = len(markers[0])
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE " + " ".join(str(marker[sample]) for marker in markers) + "\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    # The colon form exposes the sample token as both family and individual ID.
    groups.write_text(
        "".join(f"F1:I{index}\tF1:I{index}\t{group}\n" for index, group in enumerate(group_labels)),
        encoding="utf-8",
    )
    return dose, info, groups


def assert_subpopulation_log(output, expected_count):
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert f"Sub-population information for {expected_count} individuals matched" in log, (
        "The GenotypeData-backed subpopulation construction was not selected"
    )


def assert_diagonal_summary(output, expected_mean, expected_variance):
    log = Path(f"{output}.log").read_text(encoding="utf-8")

    def read_summary_value(label):
        prefix = f"{label} = "
        line = next(line for line in log.splitlines() if line.startswith(prefix))
        return float(line[len(prefix) :])

    observed_mean = read_summary_value("Mean of diagonals")
    observed_variance = read_summary_value("Variance of diagonals")
    assert math.isclose(observed_mean, expected_mean, rel_tol=2e-6, abs_tol=2e-6), (
        f"Diagonal mean mismatch for {output}: {observed_mean} != {expected_mean}"
    )
    assert math.isclose(observed_variance, expected_variance, rel_tol=2e-6, abs_tol=2e-6), (
        f"Diagonal variance mismatch for {output}: {observed_variance} != {expected_variance}"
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


def check_partial(gcta, work, threads, reference=None):
    """Only matched samples contribute to subpopulation means and the output GRM."""
    prefix = Path(work) / "input" / "partial"
    write_plink(prefix, PARTIAL_MARKERS)
    groups = Path(work) / "partial.txt"
    groups.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(PARTIAL_GROUPS)),
        encoding="utf-8",
    )
    # With row zero in B, the old extra-row read of design column zero aliases
    # design(0, 1) == 1, so the unmatched fifth sample always contaminates group A.
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["grm", "build", "--bfile", prefix, "--subpopulation-file", groups],
        threads=threads,
    )
    assert_subpopulation_log(output, len(PARTIAL_GROUPS))
    assert_diagonal_summary(output, 2.0 / 3.0, 0.0)
    expected_values, expected_counts = expected_partial_subpopulation_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    expected_ids = [f"F1\tI{index}" for index in range(len(PARTIAL_GROUPS))]
    assert output.with_suffix(".grm.id").read_text(encoding="utf-8").splitlines() == expected_ids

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


def check_partial_dosage(gcta, work, threads):
    dose, info, groups = write_mach_dosage(
        Path(work) / "input" / "partial_dosage", PARTIAL_DOSAGE_MARKERS, PARTIAL_GROUPS
    )
    # The F3 diagonal consumes the global dosage sd_snp, making an unmatched
    # row in its variance calculation visible in the primary GRM artifact.
    output = run_gcta(
        gcta,
        work,
        "grm",
        [
            "grm",
            "build",
            "--dosage-mach",
            dose,
            info,
            "--subpopulation-file",
            groups,
            "--f3-diagonal",
        ],
        threads=threads,
    )
    assert_subpopulation_log(output, len(PARTIAL_GROUPS))
    # Summary is written before the F3 diagonal replaces the product diagonal.
    assert_diagonal_summary(output, 0.5, 0.0)
    expected_values, expected_counts = expected_partial_dosage_f3_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    ids = output.with_suffix(".grm.id").read_text(encoding="utf-8").splitlines()
    assert ids == [f"F1:I{index}\tF1:I{index}" for index in range(len(PARTIAL_GROUPS))]
    return output


def check_zero_dosage(gcta, work):
    dose, info, _ = write_mach_dosage(Path(work) / "input" / "zero_dosage", PARTIAL_DOSAGE_MARKERS, PARTIAL_GROUPS)
    zero = Path(work) / "zero.txt"
    zero.write_text("F9:I0\tF9:I0\tA\nF9:I1\tF9:I1\tB\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["grm", "build", "--dosage-mach", dose, info, "--subpopulation-file", zero],
    )
    assert_subpopulation_log(output, 0)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert output.with_suffix(suffix).read_bytes() == b""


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
    partial_single = check_partial(args.gcta, Path(args.work) / "partial_single", 1, args.reference)
    partial_multi = check_partial(args.gcta, Path(args.work) / "partial_multi", 4, args.reference)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert partial_single.with_suffix(suffix).read_bytes() == partial_multi.with_suffix(suffix).read_bytes()
    partial_dosage_single = check_partial_dosage(args.gcta, Path(args.work) / "partial_dosage_single", 1)
    partial_dosage_multi = check_partial_dosage(args.gcta, Path(args.work) / "partial_dosage_multi", 4)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert (
            partial_dosage_single.with_suffix(suffix).read_bytes()
            == partial_dosage_multi.with_suffix(suffix).read_bytes()
        )
    check_zero_dosage(args.gcta, Path(args.work) / "zero_dosage")
    dosage_single = check_dosage(args.gcta, Path(args.work) / "dosage_single", 1, args.reference)
    dosage_multi = check_dosage(args.gcta, Path(args.work) / "dosage_multi", 4, args.reference)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert dosage_single.with_suffix(suffix).read_bytes() == dosage_multi.with_suffix(suffix).read_bytes()
    print("Passed subpopulation GRM regression scenarios")


if __name__ == "__main__":
    main()
