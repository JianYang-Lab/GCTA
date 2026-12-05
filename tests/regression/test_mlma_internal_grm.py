#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink

SCENARIOS = ("internal_grm",)

SAMPLE_COUNT = 12
GENETIC_VARIANCE = 0.5
RESIDUAL_VARIANCE = 1.0

# Marker-major hard calls (A1 dosage) for three polymorphic markers.
GENOTYPES = [
    [0, 1, 2, 1, 0, 2, 1, 0, 2, 1, 2, 0],
    [2, 2, 1, 0, 0, 1, 2, 1, 0, 2, 0, 1],
    [0, 2, 0, 2, 1, 0, 1, 2, 2, 0, 1, 2],
]
PHENOTYPES = [0.2, -0.5, 1.1, 0.4, -1.2, 0.8, 1.7, -0.3, 0.0, 1.9, -0.9, 0.6]


def cholesky_lower(matrix):
    size = len(matrix)
    lower = [[0.0] * size for _ in range(size)]
    for row in range(size):
        for column in range(row + 1):
            value = matrix[row][column] - sum(lower[row][index] * lower[column][index] for index in range(column))
            if row == column:
                assert value > 0.0, "The variance matrix is not positive definite."
                lower[row][column] = math.sqrt(value)
            else:
                lower[row][column] = value / lower[column][column]
    return lower


def invert_spd(matrix):
    size = len(matrix)
    lower = cholesky_lower(matrix)
    inverse = [[0.0] * size for _ in range(size)]
    for column in range(size):
        rhs = [1.0 if row == column else 0.0 for row in range(size)]
        forward = [0.0] * size
        for row in range(size):
            forward[row] = (rhs[row] - sum(lower[row][index] * forward[index] for index in range(row))) / lower[row][
                row
            ]
        solution = [0.0] * size
        for row in range(size - 1, -1, -1):
            solution[row] = (
                forward[row] - sum(lower[index][row] * solution[index] for index in range(row + 1, size))
            ) / lower[row][row]
        for row in range(size):
            inverse[row][column] = solution[row]
    return inverse


def expected_internal_mlma(genotypes, phenotypes):
    sample_count = len(phenotypes)
    marker_count = len(genotypes)
    assert sample_count >= 12 and marker_count >= 3

    means = [sum(marker) / sample_count for marker in genotypes]
    scales = [mean * (1.0 - 0.5 * mean) for mean in means]
    assert all(scale > 0.0 for scale in scales), "Every marker must be polymorphic."
    standardized = [
        [(value - mean) / math.sqrt(scale) for value in marker]
        for marker, mean, scale in zip(genotypes, means, scales, strict=False)
    ]

    # A = WW'/m for complete hard calls.
    relationship = [
        [
            sum(standardized[marker][row] * standardized[marker][column] for marker in range(marker_count))
            / marker_count
            for column in range(sample_count)
        ]
        for row in range(sample_count)
    ]
    variance = [
        [
            GENETIC_VARIANCE * relationship[row][column] + (RESIDUAL_VARIANCE if row == column else 0.0)
            for column in range(sample_count)
        ]
        for row in range(sample_count)
    ]
    inverse_variance = invert_spd(variance)

    expected = []
    for marker, mean in zip(genotypes, means, strict=False):
        centered = [value - mean for value in marker]
        inverse_variance_genotypes = [
            sum(inverse_variance[row][column] * centered[column] for column in range(sample_count))
            for row in range(sample_count)
        ]
        precision = sum(genotype * value for genotype, value in zip(centered, inverse_variance_genotypes, strict=False))
        beta = (
            sum(phenotype * value for phenotype, value in zip(phenotypes, inverse_variance_genotypes, strict=False))
            / precision
        )
        se = math.sqrt(1.0 / precision)
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        expected.append((mean / 2.0, beta, se, p_value))
    return expected


def assert_close(observed, expected, context, rel_tol=2e-5, abs_tol=1e-7):
    assert math.isfinite(observed), f"Non-finite value for {context}: {observed}"
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), (
        f"Value mismatch for {context}: {observed} != {expected}"
    )


def run_scenario(gcta, work, scenario, threads):
    assert scenario == "internal_grm"
    prefix = Path(work) / "input" / "internal"
    sample_ids = write_plink(prefix, GENOTYPES)
    assert len(sample_ids) == SAMPLE_COUNT
    pheno = Path(work) / "internal.phen"
    pheno.write_text(
        "".join(
            f"{fid}\t{iid}\t{phenotype:.17g}\n" for (fid, iid), phenotype in zip(sample_ids, PHENOTYPES, strict=False)
        ),
        encoding="utf-8",
    )

    expected = expected_internal_mlma(GENOTYPES, PHENOTYPES)
    outputs = {}
    for thread_count in (1, threads):
        output = run_gcta(
            gcta,
            Path(work) / f"threads_{thread_count}",
            "internal",
            [
                "mlma",
                "model",
                "--bfile",
                prefix,
                "--pheno",
                pheno,
                "--fixed-var",
                GENETIC_VARIANCE,
                RESIDUAL_VARIANCE,
            ],
            threads=thread_count,
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "\nCalculating the genetic relationship matrix (GRM) ... \n" in log
        rows = read_table(output.with_suffix(".mlma"))
        assert rows[0] == ["Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"]
        assert [row[1] for row in rows[1:]] == [f"rs{index}" for index in range(len(GENOTYPES))]
        for row, marker_index in zip(rows[1:], range(len(GENOTYPES)), strict=False):
            assert row[:5] == ["1", f"rs{marker_index}", str(1000 + marker_index), "A", "G"]
            frequency, beta, se, p_value = expected[marker_index]
            assert_close(float(row[5]), frequency, f"MLMA Freq rs{marker_index}")
            assert_close(float(row[6]), beta, f"MLMA beta rs{marker_index}")
            assert_close(float(row[7]), se, f"MLMA se rs{marker_index}")
            assert_close(float(row[8]), p_value, f"MLMA p rs{marker_index}")
        outputs[thread_count] = output.with_suffix(".mlma")

    if 1 in outputs and threads != 1:
        assert_tables_close(outputs[1], outputs[threads])
    return outputs[threads]


def main():
    parser = argparse.ArgumentParser(description="GCTA internal-GRM MLMA numerical regression")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    run_scenario(args.gcta, work, args.scenario, 4)
    print(f"Passed internal-GRM MLMA regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
