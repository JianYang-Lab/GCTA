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

SCENARIOS = ("pca",)

_REFERENCE = None
SAMPLE_COUNT = 16
MARKER_COUNT = 40
PC_COUNT = 6
SEED = 20261205


def make_fixture(work):
    work = Path(work)
    rng = random.Random(SEED)
    markers = []
    for marker in range(MARKER_COUNT):
        frequency = 0.2 + 0.6 * ((marker * 3) % 7) / 6.0
        markers.append([sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(SAMPLE_COUNT)])
    prefix = work / "input" / "pca"
    write_plink(prefix, markers)
    return prefix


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
    eigenvalues, eigenvectors = numerical_oracles.jacobi_eigh(matrix)
    descending = eigenvalues[::-1]

    observed_values = [float(row[0]) for row in read_table(output.with_suffix(".eigenval"))]
    assert len(observed_values) == SAMPLE_COUNT
    for index in range(PC_COUNT):
        assert math.isclose(observed_values[index], descending[index], rel_tol=2e-5, abs_tol=2e-6), (
            f"Eigenvalue {index} mismatch: {observed_values[index]} != {descending[index]}"
        )

    rows = read_table(output.with_suffix(".eigenvec"))
    assert len(rows) == SAMPLE_COUNT
    for sample, row in enumerate(rows):
        assert row[:2] == ["F1", f"I{sample}"]
    for pc in range(PC_COUNT):
        oracle_column = [eigenvectors[sample][SAMPLE_COUNT - 1 - pc] for sample in range(SAMPLE_COUNT)]
        observed_column = [float(row[2 + pc]) for row in rows]
        alignment = sum(observed * expected for observed, expected in zip(observed_column, oracle_column, strict=False))
        if alignment < 0.0:
            oracle_column = [-value for value in oracle_column]
        for sample, (observed, expected) in enumerate(zip(observed_column, oracle_column, strict=False)):
            assert math.isclose(observed, expected, rel_tol=5e-5, abs_tol=5e-6), (
                f"Eigenvector {pc + 1} sample {sample} mismatch: {observed} != {expected}"
            )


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
    scenario_pca(args.gcta, work)
    print("Passed PCA numerical oracle")


if __name__ == "__main__":
    main()
