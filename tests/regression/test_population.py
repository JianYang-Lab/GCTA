#!/usr/bin/env python3

import argparse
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
            scale = 0.0 if variance < 1e-50 else 1.0 / (variance ** 0.5)
            for index in indices:
                standardized[marker_index][index] = (marker[index] - mean) * scale
    values = []
    counts = []
    for row in range(sample_count):
        for column in range(row + 1):
            indices = [
                index for index, marker in enumerate(MARKERS)
                if marker[row] is not None and marker[column] is not None
            ]
            counts.append(float(len(indices)))
            if indices:
                values.append(sum(standardized[index][row] * standardized[index][column] for index in indices) / len(indices))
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
            scale = 0.0 if variance < 1e-50 else 1.0 / (variance ** 0.5)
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
            f"F1:I{sample} DOSE "
            + " ".join(str(marker[sample]) for marker in DOSAGE_MARKERS)
            + "\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n"
        + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(len(DOSAGE_MARKERS))),
        encoding="utf-8",
    )
    # The colon form exposes the sample token as both family and individual ID.
    groups.write_text(
        "".join(
            f"F1:I{index}\tF1:I{index}\t{group}\n"
            for index, group in enumerate(DOSAGE_GROUPS)
        ),
        encoding="utf-8",
    )
    return dose, info, groups


def check(gcta, work, threads):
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
        ["--bfile", prefix, "--make-grm-v1", "--sub-popu", groups],
        threads=threads,
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" in console, "The legacy GRM path was not selected"
    expected_values, expected_counts = expected_subpopulation_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    return output


def check_dosage(gcta, work, threads):
    dose, info, groups = write_mach_dosage(Path(work) / "input" / "dosage")
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["--dosage-mach", dose, info, "--make-grm", "--sub-popu", groups],
        threads=threads,
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" in console, "The legacy GRM path was not selected"
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Sub-population information for 4 individuals matched" in log, (
        "The legacy subpopulation dosage path was not selected"
    )
    expected_values, expected_counts = expected_subpopulation_dosage_grm()
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    ids = output.with_suffix(".grm.id").read_text(encoding="utf-8").splitlines()
    assert ids == [f"F1:I{index}\tF1:I{index}" for index in range(len(DOSAGE_GROUPS))]
    return output


def main():
    parser = argparse.ArgumentParser(description="GCTA subpopulation GRM regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    single = check(args.gcta, Path(args.work) / "single", 1)
    multi = check(args.gcta, Path(args.work) / "multi", 4)
    assert single.with_suffix(".grm.bin").read_bytes() == multi.with_suffix(".grm.bin").read_bytes()
    assert single.with_suffix(".grm.N.bin").read_bytes() == multi.with_suffix(".grm.N.bin").read_bytes()
    dosage_single = check_dosage(args.gcta, Path(args.work) / "dosage_single", 1)
    dosage_multi = check_dosage(args.gcta, Path(args.work) / "dosage_multi", 4)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert dosage_single.with_suffix(suffix).read_bytes() == dosage_multi.with_suffix(suffix).read_bytes()
    print("Passed subpopulation GRM regression scenarios")


if __name__ == "__main__":
    main()
