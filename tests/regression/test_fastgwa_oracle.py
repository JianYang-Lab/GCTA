#!/usr/bin/env python3

"""fastGWA association oracles against the typed command tree.

* `fastgwa lr` (legacy --fastGWA-lr): ordinary least squares with an intercept;
  GCTA centers the phenotype and genotypes, so beta = x'y / x'x and se follows
  from the residual sum of squares.
* `fastgwa mlm` (legacy --fastGWA-mlm): GRAMMAR-Gamma score with V = Vg A + Ve I.
  The fitted gamma is a nuisance parameter read from the .fastGWA.gamma file;
  beta and the chi-square statistic are reconstructed from V and the genotype
  matrix.
* `fastgwa exact` (legacy --fastGWA-mlm-exact): the same V, but the exact
  mixed-model statistic beta = x'V^-1 y / x'V^-1 x and se = 1/sqrt(x'V^-1 x).

`fastgwa binary` (legacy --fastGWA-mlm-binary) fits a generalized linear mixed
model with SPA; an independent oracle would have to re-implement that fit, so it
is substituted by --grm-cutoff-v1 in test_grm_cutoff_oracle.py.
"""

import argparse
import math
import random
from pathlib import Path

import numerical_oracles
from gcta_runner import read_table, run_gcta
from plink import write_plink

SCENARIOS = ("lr", "mlm", "exact")
SAMPLE_COUNT = 32
MARKER_COUNT = 2049
GENETIC_VARIANCE = 0.5
RESIDUAL_VARIANCE = 1.0
SEED = 20261209


def make_fixture(work):
    work = Path(work)
    rng = random.Random(SEED)
    markers = [[rng.randrange(3) for _ in range(SAMPLE_COUNT)] for _ in range(MARKER_COUNT)]
    prefix = work / "input" / "data"
    write_plink(prefix, markers)
    phenotypes = [rng.gauss(0.0, 1.0) for _ in range(SAMPLE_COUNT)]
    phenotype = work / "pheno.txt"
    phenotype.write_text(
        "".join(f"F1\tI{index}\t{phenotypes[index]:.17g}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    return prefix, phenotype, markers, phenotypes


def make_sparse(gcta, work, prefix):
    return run_gcta(gcta, work, "sparse", ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05])


def sparse_covariance(sparse):
    ids, relationship = numerical_oracles.read_sparse_grm(sparse)
    assert ids == [("F1", f"I{index}") for index in range(SAMPLE_COUNT)], "Sparse GRM sample order changed"
    return [
        [
            GENETIC_VARIANCE * relationship[row][column] + (RESIDUAL_VARIANCE if row == column else 0.0)
            for column in range(SAMPLE_COUNT)
        ]
        for row in range(SAMPLE_COUNT)
    ]


def assert_close(observed, expected, context):
    assert math.isclose(observed, expected, rel_tol=2e-5, abs_tol=1e-6), f"{context}: {observed} != {expected}"


def association_rows(output):
    rows = read_table(output.with_suffix(".fastGWA"))
    assert rows[0] == ["CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA", "SE", "P"]
    assert len(rows) - 1 == MARKER_COUNT
    return {row[1]: row for row in rows[1:]}


def check_rows(rows, expected):
    for marker, (beta, se, p_value) in enumerate(expected):
        row = rows[f"rs{marker}"]
        assert row[5] == str(SAMPLE_COUNT)
        assert_close(float(row[7]), beta, f"rs{marker} beta")
        assert_close(float(row[8]), se, f"rs{marker} se")
        assert_close(float(row[9]), p_value, f"rs{marker} p")


def scenario_lr(gcta, work):
    prefix, phenotype, markers, phenotypes = make_fixture(work)
    output = run_gcta(gcta, work, "lr", ["fastgwa", "lr", "--bfile", prefix, "--pheno", phenotype])
    mean = sum(phenotypes) / SAMPLE_COUNT
    centered_phenotype = [value - mean for value in phenotypes]
    total = numerical_oracles.dot(centered_phenotype, centered_phenotype)
    residual_degrees = SAMPLE_COUNT - 2
    expected = []
    for marker in markers:
        marker_mean = sum(marker) / SAMPLE_COUNT
        centered = [value - marker_mean for value in marker]
        sum_squares = numerical_oracles.dot(centered, centered)
        cross = numerical_oracles.dot(centered, centered_phenotype)
        beta = cross / sum_squares
        residual = (total - beta * cross) / residual_degrees
        se = math.sqrt(residual / sum_squares)
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        expected.append((beta, se, p_value))
    check_rows(association_rows(output), expected)


def scenario_mlm(gcta, work):
    prefix, phenotype, markers, phenotypes = make_fixture(work)
    sparse = make_sparse(gcta, work, prefix)
    output = run_gcta(
        gcta,
        work,
        "mlm",
        [
            "fastgwa",
            "mlm",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--ge",
            GENETIC_VARIANCE,
            RESIDUAL_VARIANCE,
            "--pheno",
            phenotype,
            "--save-residual",
        ],
    )
    gamma = float(Path(f"{output}.fastGWA.fastGWA.gamma").read_text(encoding="utf-8").split()[0])
    inverse_variance = numerical_oracles.invert_spd(sparse_covariance(sparse))
    mean = sum(phenotypes) / SAMPLE_COUNT
    centered_phenotype = [value - mean for value in phenotypes]
    inverse_phenotype = [
        sum(inverse_variance[row][column] * centered_phenotype[column] for column in range(SAMPLE_COUNT))
        for row in range(SAMPLE_COUNT)
    ]
    expected = []
    for marker in markers:
        marker_mean = sum(marker) / SAMPLE_COUNT
        centered = [value - marker_mean for value in marker]
        sum_squares = numerical_oracles.dot(centered, centered)
        score = numerical_oracles.dot(centered, inverse_phenotype)
        beta = score / (gamma * sum_squares)
        chi_square = beta * score
        se = math.sqrt(beta * beta / chi_square)
        p_value = math.erfc(math.sqrt(abs(chi_square)) / math.sqrt(2.0))
        expected.append((beta, se, p_value))
    check_rows(association_rows(output), expected)


def scenario_exact(gcta, work):
    prefix, phenotype, markers, phenotypes = make_fixture(work)
    sparse = make_sparse(gcta, work, prefix)
    output = run_gcta(
        gcta,
        work,
        "exact",
        [
            "fastgwa",
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--ge",
            GENETIC_VARIANCE,
            RESIDUAL_VARIANCE,
            "--pheno",
            phenotype,
        ],
    )
    inverse_variance = numerical_oracles.invert_spd(sparse_covariance(sparse))
    mean = sum(phenotypes) / SAMPLE_COUNT
    centered_phenotype = [value - mean for value in phenotypes]
    inverse_phenotype = [
        sum(inverse_variance[row][column] * centered_phenotype[column] for column in range(SAMPLE_COUNT))
        for row in range(SAMPLE_COUNT)
    ]
    expected = []
    for marker in markers:
        marker_mean = sum(marker) / SAMPLE_COUNT
        centered = [value - marker_mean for value in marker]
        numerator = numerical_oracles.dot(centered, inverse_phenotype)
        precision = numerical_oracles.quadratic(inverse_variance, centered, centered)
        beta = numerator / precision
        se = math.sqrt(1.0 / precision)
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        expected.append((beta, se, p_value))
    check_rows(association_rows(output), expected)


def main():
    parser = argparse.ArgumentParser(description="GCTA fastGWA numerical oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    checks = {"lr": scenario_lr, "mlm": scenario_mlm, "exact": scenario_exact}
    checks[args.scenario](args.gcta, work)
    print(f"Passed fastGWA numerical oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
