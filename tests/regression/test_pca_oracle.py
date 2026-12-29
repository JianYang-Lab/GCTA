#!/usr/bin/env python3

"""PCA oracle: eigenvectors and eigenvalues of the GRM read back from disk.

GCTA writes the GRM as float32 lower-triangle values; the scenario rebuilds the
symmetric matrix from those files and runs a Jacobi eigendecomposition in plain
Python.  Eigenvalues must match in descending order and eigenvectors up to sign.
The GRM comes from the typed `grm build` entry and the decomposition from
`grm pca`; the retired raw spellings run on the pinned legacy reference binary
when one is configured via --reference or GCTA_LEGACY_REFERENCE and their
artifacts must match byte for byte, skipped with a notice otherwise.
"""

import argparse
import math
import os
import random
from pathlib import Path

import numerical_oracles
from gcta_runner import read_table, run_gcta
from plink import write_plink

SCENARIOS = ("pca", "mgrm_pca")

_REFERENCE = None
SAMPLE_COUNT = 16
MARKER_COUNT = 40
PC_COUNT = 6
SEED = 20261205


def make_markers():
    rng = random.Random(SEED)
    markers = []
    for marker in range(MARKER_COUNT):
        frequency = 0.2 + 0.6 * ((marker * 3) % 7) / 6.0
        markers.append([sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(SAMPLE_COUNT)])
    return markers


def make_fixture(work):
    work = Path(work)
    markers = make_markers()
    prefix = work / "input" / "pca"
    write_plink(prefix, markers)
    return prefix


def check_pca_output(output, expected_ids, matrix, pc_count):
    sample_count = len(expected_ids)
    eigenvalues, eigenvectors = numerical_oracles.jacobi_eigh(matrix)
    descending = eigenvalues[::-1]

    observed_values = [float(row[0]) for row in read_table(output.with_suffix(".eigenval"))]
    assert len(observed_values) == sample_count
    for index in range(pc_count):
        assert math.isclose(observed_values[index], descending[index], rel_tol=2e-5, abs_tol=2e-6), (
            f"Eigenvalue {index} mismatch: {observed_values[index]} != {descending[index]}"
        )

    rows = read_table(output.with_suffix(".eigenvec"))
    assert len(rows) == sample_count
    for sample, row in enumerate(rows):
        assert row[:2] == [expected_ids[sample][0], expected_ids[sample][1]]
    for pc in range(pc_count):
        oracle_column = [eigenvectors[sample][sample_count - 1 - pc] for sample in range(sample_count)]
        observed_column = [float(row[2 + pc]) for row in rows]
        alignment = sum(observed * expected for observed, expected in zip(observed_column, oracle_column, strict=False))
        if alignment < 0.0:
            oracle_column = [-value for value in oracle_column]
        for sample, (observed, expected) in enumerate(zip(observed_column, oracle_column, strict=False)):
            assert math.isclose(observed, expected, rel_tol=5e-5, abs_tol=5e-6), (
                f"Eigenvector {pc + 1} sample {sample} mismatch: {observed} != {expected}"
            )


def scenario_pca(gcta, work):
    prefix = make_fixture(work)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix], thread_flag="--threads")
    if _REFERENCE:
        legacy_grm = run_gcta(_REFERENCE, work, "grm_legacy", ["--bfile", prefix, "--make-grm-bin"])
        for suffix in ("grm.id", "grm.bin", "grm.N.bin"):
            assert Path(f"{legacy_grm}.{suffix}").read_bytes() == Path(f"{grm}.{suffix}").read_bytes(), (
                f"GRM artifact mismatch against the pinned reference for {suffix}"
            )
    else:
        print("SKIP: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    output = run_gcta(gcta, work, "pca", ["grm", "pca", PC_COUNT, "--grm", grm], thread_flag="--threads")
    if _REFERENCE:
        legacy_pca = run_gcta(_REFERENCE, work, "pca_legacy", ["--grm", grm, "--pca", PC_COUNT])
        for suffix in ("eigenval", "eigenvec"):
            assert Path(f"{legacy_pca}.{suffix}").read_bytes() == Path(f"{output}.{suffix}").read_bytes(), (
                f"PCA artifact mismatch against the pinned reference for {suffix}"
            )

    _, matrix = numerical_oracles.read_dense_grm(grm)
    check_pca_output(output, [("F1", f"I{sample}") for sample in range(SAMPLE_COUNT)], matrix, PC_COUNT)


def make_mgrm_fixture(work):
    """Two GRMs over overlapping but non-identical samples: the second input
    covers I3..I15 of the first, with some missing calls so the count-weighted
    merge differs between inputs."""
    work = Path(work)
    markers = make_markers()
    first = work / "input" / "first"
    write_plink(first, markers)
    second_markers = []
    for marker_index, marker in enumerate(markers):
        row = marker[3:]
        second_markers.append(
            [
                None if (marker_index * 5 + sample_index * 7) % 29 == 0 else value
                for sample_index, value in enumerate(row)
            ]
        )
    second = work / "input" / "second"
    write_plink(second, second_markers)
    second.with_suffix(".fam").write_text(
        "".join(f"F1 I{index + 3} 0 0 0 -9\n" for index in range(len(second_markers[0]))), encoding="utf-8"
    )
    return first, second


def merged_grm_oracle(prefixes):
    """Recompute the count-weighted GRM over the common samples from the
    per-input binary files, preserving the first input's common-sample order."""
    tables = []
    for prefix in prefixes:
        ids = numerical_oracles.read_grm_ids(prefix)
        _, matrix = numerical_oracles.read_dense_grm(prefix)
        counts = numerical_oracles.read_grm_counts(prefix, len(ids))
        tables.append((ids, {sample: index for index, sample in enumerate(ids)}, matrix, counts))
    common_ids = [sample for sample in tables[0][0] if all(sample in index for _, index, _, _ in tables[1:])]
    merged = []
    for row_id in common_ids:
        row_values = []
        for column_id in common_ids:
            weighted = 0.0
            count_sum = 0.0
            for _, index, matrix, counts in tables:
                row = index[row_id]
                column = index[column_id]
                weighted += matrix[row][column] * counts[row][column]
                count_sum += counts[row][column]
            assert count_sum > 0.0, f"No marker counts for {row_id} and {column_id}"
            row_values.append(weighted / count_sum)
        merged.append(row_values)
    return common_ids, merged


def scenario_mgrm_pca(gcta, work):
    work = Path(work)
    first, second = make_mgrm_fixture(work)
    first_grm = run_gcta(gcta, work, "grm_first", ["grm", "build", "--bfile", first], thread_flag="--threads")
    second_grm = run_gcta(gcta, work, "grm_second", ["grm", "build", "--bfile", second], thread_flag="--threads")
    mgrm_list = work / "mgrm.txt"
    mgrm_list.write_text(f"{first_grm}\n{second_grm}\n", encoding="utf-8")

    common_ids, merged = merged_grm_oracle([first_grm, second_grm])
    positions = {sample: index for index, sample in enumerate(common_ids)}
    keep_ids = [("F1", f"I{index}") for index in (4, 7, 10, 12, 14)]
    remove_ids = [("F1", f"I{index}") for index in (3, 5, 8, 13)]
    keep_file = work / "keep.txt"
    keep_file.write_text("".join(f"{fid} {iid}\n" for fid, iid in keep_ids), encoding="utf-8")
    remove_file = work / "remove.txt"
    remove_file.write_text("".join(f"{fid} {iid}\n" for fid, iid in remove_ids), encoding="utf-8")
    keep_set = set(keep_ids)
    remove_set = set(remove_ids)
    cases = (
        ("keep", ["--keep", keep_file], [sample for sample in common_ids if sample in keep_set]),
        ("remove", ["--remove", remove_file], [sample for sample in common_ids if sample not in remove_set]),
    )
    pc_count = 4
    for name, filters, expected_ids in cases:
        output = run_gcta(
            gcta,
            work,
            f"pca_mgrm_{name}",
            ["grm", "pca", pc_count, "--mgrm", mgrm_list, *filters],
            thread_flag="--threads",
        )
        submatrix = [[merged[positions[row]][positions[column]] for column in expected_ids] for row in expected_ids]
        check_pca_output(output, expected_ids, submatrix, pc_count)


def main():
    parser = argparse.ArgumentParser(description="GCTA PCA numerical oracle")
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
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    if args.scenario == "pca":
        scenario_pca(args.gcta, work)
    else:
        scenario_mgrm_pca(args.gcta, work)
    print(f"Passed PCA numerical oracle: {args.scenario}")


if __name__ == "__main__":
    main()
