#!/usr/bin/env python3

"""MLMA association oracle.

The association statistic is reconstructed directly from the genotype matrix:

  * mlma model: V = Vg * GRM + Ve * I, the intercept is estimated by GLS, the
    phenotype is pre-adjusted, and beta = (x'V^-1 y_adj) / (x'V^-1 x).
  * --no-adjust-covariates (the typed merge of the legacy
    --mlma-no-adj-covar / --mlma-no-preadj-covar pair): the SNP is fitted
    jointly with the intercept and covariates, so beta and se are the last
    entries of (X'V^-1 X)^-1 X'V^-1 y.
  * --subtract-grm: the GRM of the remaining markers replaces the full
    GRM; the oracle builds that GRM from the genotypes, not from GCTA output.

The leave-one-chromosome-out branch is covered by analysis.mlma_loco_oracle.
"""

import argparse
import math
import random
from pathlib import Path

import numerical_oracles
from gcta_runner import read_table, run_gcta
from plink import write_plink

SCENARIOS = ("mlma", "subtract", "no_adjust", "no_preadj", "mlma_batch", "no_adjust_batch")
SAMPLE_COUNT = 20
MARKER_COUNT = 12
BATCH_MARKER_COUNT = 130
GENETIC_VARIANCE = 0.5
RESIDUAL_VARIANCE = 1.0
SEED = 20261207
CHROMOSOMES = [1 + index * 3 // MARKER_COUNT for index in range(MARKER_COUNT)]
BATCH_CHROMOSOMES = [1 + index * 3 // BATCH_MARKER_COUNT for index in range(BATCH_MARKER_COUNT)]


def make_fixture(work, marker_count=MARKER_COUNT, chromosomes=None):
    if chromosomes is None:
        chromosomes = [1 + index * 3 // marker_count for index in range(marker_count)]
    work = Path(work)
    rng = random.Random(SEED)
    markers = []
    for marker in range(marker_count):
        frequency = 0.2 + 0.6 * ((marker * 5) % 9) / 8.0
        calls = [sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(SAMPLE_COUNT)]
        assert len(set(calls)) > 1, "Every fixture marker must be polymorphic."
        markers.append(calls)
    prefix = work / "input" / "data"
    write_plink(prefix, markers, chromosomes)

    phenotypes = [rng.gauss(0.0, 1.0) for _ in range(SAMPLE_COUNT)]
    phenotype = work / "pheno.txt"
    phenotype.write_text(
        "".join(f"F1\tI{index}\t{phenotypes[index]:.17g}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    first = [math.sin(0.3 * index) for index in range(SAMPLE_COUNT)]
    second = [math.cos(0.2 * index) for index in range(SAMPLE_COUNT)]
    qcovar = work / "qcovar.txt"
    qcovar.write_text(
        "".join(f"F1\tI{index}\t{first[index]:.17g}\t{second[index]:.17g}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    return prefix, phenotype, qcovar, markers


def genotype_relationship(markers):
    standardized = numerical_oracles.standardize_genotypes(markers)
    return [
        [
            sum(standardized[marker][row] * standardized[marker][column] for marker in range(len(markers)))
            / len(markers)
            for column in range(SAMPLE_COUNT)
        ]
        for row in range(SAMPLE_COUNT)
    ]


def covariance(relationship):
    return [
        [
            GENETIC_VARIANCE * relationship[row][column] + (RESIDUAL_VARIANCE if row == column else 0.0)
            for column in range(SAMPLE_COUNT)
        ]
        for row in range(SAMPLE_COUNT)
    ]


def invert_spd(matrix):
    return numerical_oracles.invert_spd(matrix)


def expected_unadjusted(markers, phenotypes, relationship):
    inverse_variance = invert_spd(covariance(relationship))
    ones = [1.0] * SAMPLE_COUNT
    intercept = numerical_oracles.quadratic(inverse_variance, ones, phenotypes) / numerical_oracles.quadratic(
        inverse_variance, ones, ones
    )
    adjusted = [value - intercept for value in phenotypes]
    means = [sum(marker) / SAMPLE_COUNT for marker in markers]
    expected = []
    for marker, mean in zip(markers, means, strict=False):
        centered = [value - mean for value in marker]
        precision = numerical_oracles.quadratic(inverse_variance, centered, centered)
        beta = numerical_oracles.quadratic(inverse_variance, centered, adjusted) / precision
        se = math.sqrt(1.0 / precision)
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        expected.append((mean / 2.0, beta, se, p_value))
    return expected


def expected_joint(markers, phenotypes, relationship, covariates):
    inverse_variance = invert_spd(covariance(relationship))
    expected = []
    for marker in markers:
        mean = sum(marker) / SAMPLE_COUNT
        design = [
            [1.0, covariates[index][0], covariates[index][1], marker[index] - mean] for index in range(SAMPLE_COUNT)
        ]
        inverse_design = [
            [
                sum(inverse_variance[row][other] * design[other][column] for other in range(SAMPLE_COUNT))
                for column in range(4)
            ]
            for row in range(SAMPLE_COUNT)
        ]
        information = [
            [sum(design[row][left] * inverse_design[row][right] for row in range(SAMPLE_COUNT)) for right in range(4)]
            for left in range(4)
        ]
        inverse_information = invert_spd(information)
        score = [
            sum(
                design[row][column]
                * sum(inverse_variance[row][other] * phenotypes[other] for other in range(SAMPLE_COUNT))
                for row in range(SAMPLE_COUNT)
            )
            for column in range(4)
        ]
        coefficients = [
            sum(inverse_information[row][column] * score[column] for column in range(4)) for row in range(4)
        ]
        beta = coefficients[3]
        se = math.sqrt(inverse_information[3][3])
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        expected.append((mean / 2.0, beta, se, p_value))
    return expected


def assert_close(observed, expected, context, rel_tol=5e-5, abs_tol=1e-6):
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), f"{context}: {observed} != {expected}"


def assert_association(output, expected):
    rows = read_table(output.with_suffix(".mlma"))
    assert rows[0] == ["Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"]
    assert len(rows) - 1 == len(expected)
    for index, (row, (frequency, beta, se, p_value)) in enumerate(zip(rows[1:], expected, strict=False)):
        assert row[1] == f"rs{index}"
        assert_close(float(row[5]), frequency, f"{row[1]} frequency")
        assert_close(float(row[6]), beta, f"{row[1]} beta")
        assert_close(float(row[7]), se, f"{row[1]} se")
        assert_close(float(row[8]), p_value, f"{row[1]} p")


def run_mlma(gcta, work, prefix, phenotype, grm, extra):
    return run_gcta(
        gcta,
        work,
        "mlma",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--grm",
            grm,
            "--pheno",
            phenotype,
            *extra,
            "--fixed-var",
            GENETIC_VARIANCE,
            RESIDUAL_VARIANCE,
        ],
    )


def scenario_mlma(gcta, work, marker_count=MARKER_COUNT, chromosomes=CHROMOSOMES):
    prefix, phenotype, _, markers = make_fixture(work, marker_count, chromosomes)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix])
    output = run_mlma(gcta, work, prefix, phenotype, grm, [])
    expected = expected_unadjusted(
        markers, [float(row[2]) for row in read_phenotypes(phenotype)], genotype_relationship(markers)
    )
    assert_association(output, expected)


def scenario_mlma_batch(gcta, work):
    scenario_mlma(gcta, work, BATCH_MARKER_COUNT, BATCH_CHROMOSOMES)


def read_phenotypes(path):
    return [line.split() for line in Path(path).read_text(encoding="utf-8").splitlines()]


def scenario_covariates(gcta, work, flag, marker_count=MARKER_COUNT, chromosomes=CHROMOSOMES):
    prefix, phenotype, qcovar, markers = make_fixture(work, marker_count, chromosomes)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix])
    output = run_mlma(gcta, work, prefix, phenotype, grm, ["--qcovar", qcovar, flag])
    covariate_rows = read_phenotypes(qcovar)
    covariates = [[float(row[2]), float(row[3])] for row in covariate_rows]
    phenotypes = [float(row[2]) for row in read_phenotypes(phenotype)]
    expected = expected_joint(markers, phenotypes, genotype_relationship(markers), covariates)
    assert_association(output, expected)
    return output.with_suffix(".mlma")


def scenario_no_adjust(gcta, work):
    # The legacy --mlma-no-adj-covar and --mlma-no-preadj-covar spellings set
    # one workflow field, so both scenarios pin the same typed option.
    scenario_covariates(gcta, work, "--no-adjust-covariates")


def scenario_no_preadj(gcta, work):
    return scenario_covariates(gcta, work, "--no-adjust-covariates")


def scenario_no_adjust_batch(gcta, work):
    scenario_covariates(gcta, work, "--no-adjust-covariates", BATCH_MARKER_COUNT, BATCH_CHROMOSOMES)


def scenario_subtract(gcta, work):
    prefix, phenotype, _, markers = make_fixture(work)
    full = run_gcta(gcta, work, "full", ["grm", "build", "--bfile", prefix])
    subset = Path(work) / "chr2.snplist"
    subset.write_text(
        "".join(f"rs{index}\n" for index in range(MARKER_COUNT) if CHROMOSOMES[index] == 2),
        encoding="utf-8",
    )
    removed = run_gcta(
        gcta,
        work,
        "removed",
        ["grm", "build", "--bfile", prefix, "--extract", subset],
    )
    output = run_mlma(gcta, work, prefix, phenotype, full, ["--subtract-grm", removed])

    remaining = [index for index in range(MARKER_COUNT) if CHROMOSOMES[index] != 2]
    relationship = genotype_relationship([markers[index] for index in remaining])
    phenotypes = [float(row[2]) for row in read_phenotypes(phenotype)]
    expected = expected_unadjusted(markers, phenotypes, relationship)
    assert_association(output, expected)


def main():
    parser = argparse.ArgumentParser(description="GCTA MLMA numerical oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    checks = {
        "mlma": scenario_mlma,
        "subtract": scenario_subtract,
        "no_adjust": scenario_no_adjust,
        "no_preadj": scenario_no_preadj,
        "mlma_batch": scenario_mlma_batch,
        "no_adjust_batch": scenario_no_adjust_batch,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed MLMA numerical oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
