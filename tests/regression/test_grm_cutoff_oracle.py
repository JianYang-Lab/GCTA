#!/usr/bin/env python3

"""Oracle for the GRM correlated-sample pruning cutoff.

The legacy pruning decision is fully specified by the GRM values: every pair
above the cutoff contributes its two sample indices, and for each correlated
pair the sample with the higher correlation degree is removed.  The scenario
rebuilds that decision and checks the retained IDs and the subset matrix. The
run goes through the typed `grm write --grm-cutoff` entry (the workflow cutoff
owner); with a pinned legacy reference the retired `--grm-cutoff-v1` spelling
runs beside it and its artifacts must match byte for byte.
"""

import argparse
import os
import struct
from pathlib import Path

from gcta_runner import read_floats, run_gcta

SCENARIOS = ("cutoff",)
SAMPLE_COUNT = 8
CUTOFF = 0.5


def build_fixture(work):
    work = Path(work)
    matrix = [
        [1.0, 0.9, 0.8, 0.2, 0.0, 0.0, 0.0, 0.0],
        [0.2, 1.1, 0.1, 0.3, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.9, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.2, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.6, 1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.9, 0.0, 0.0, 0.0, 1.1, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.65, 0.9],
    ]
    for row in range(SAMPLE_COUNT):
        for column in range(row):
            matrix[column][row] = matrix[row][column]
    prefix = work / "input" / "grm"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with Path(f"{prefix}.grm.bin").open("wb") as stream:
        for row in range(SAMPLE_COUNT):
            for column in range(row + 1):
                stream.write(struct.pack("<f", matrix[row][column]))
    with Path(f"{prefix}.grm.N.bin").open("wb") as stream:
        for row in range(SAMPLE_COUNT):
            for _ in range(row + 1):
                stream.write(struct.pack("<f", 1000.0))
    Path(f"{prefix}.grm.id").write_text("".join(f"F1\tI{index}\n" for index in range(SAMPLE_COUNT)), encoding="utf-8")
    return prefix, matrix


def prune(matrix):
    first = []
    second = []
    for row in range(SAMPLE_COUNT):
        for column in range(row):
            if matrix[row][column] > CUTOFF:
                first.append(row)
                second.append(column)
    unique = sorted(set(first + second))
    degree = {index: first.count(index) + second.count(index) for index in unique}
    for index in range(len(first)):
        if degree[first[index]] < degree[second[index]]:
            first[index], second[index] = second[index], first[index]
    removed = set(first)
    return [index for index in range(SAMPLE_COUNT) if index not in removed]


def assert_matrix(actual, expected, path):
    assert len(actual) == len(expected), f"Value count mismatch for {path}"
    for index, (observed, reference) in enumerate(zip(actual, expected, strict=False)):
        assert abs(observed - reference) <= 1e-6 * max(1.0, abs(reference)), (
            f"Value mismatch at {path}[{index}]: {observed} != {reference}"
        )


def scenario_cutoff(gcta, work, reference=None):
    prefix, matrix = build_fixture(work)
    reference = reference or os.environ.get("GCTA_LEGACY_REFERENCE")
    if reference:
        legacy = run_gcta(
            reference,
            work,
            "pruned_legacy",
            ["--grm", prefix, "--make-grm", "--grm-cutoff-v1", CUTOFF],
        )
    else:
        print("SKIP: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    output = run_gcta(
        gcta,
        work,
        "pruned",
        ["grm", "write", "--grm", prefix, "--grm-cutoff", CUTOFF],
        thread_flag="--threads",
    )
    if reference:
        for suffix in ("grm.id", "grm.bin", "grm.N.bin"):
            assert Path(f"{legacy}.{suffix}").read_bytes() == Path(f"{output}.{suffix}").read_bytes(), (
                f"Cutoff artifact mismatch for {suffix}: {legacy} vs {output}"
            )
    kept = prune(matrix)
    expected_ids = "".join(f"F1\tI{index}\n" for index in kept)
    assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == expected_ids
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert f"there are {len(kept)} individuals ({SAMPLE_COUNT - len(kept)} individuals removed)" in log

    expected_values = [matrix[kept[row]][kept[column]] for row in range(len(kept)) for column in range(row + 1)]
    assert_matrix(read_floats(f"{output}.grm.bin"), expected_values, f"{output}.grm.bin")


def main():
    parser = argparse.ArgumentParser(description="GCTA GRM cutoff numerical oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "enables the legacy-side artifact comparison, skipped with a notice otherwise",
    )
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    scenario_cutoff(args.gcta, work, args.reference)
    print("Passed GRM cutoff numerical oracle")


if __name__ == "__main__":
    main()
