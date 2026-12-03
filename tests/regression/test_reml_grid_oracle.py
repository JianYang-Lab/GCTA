#!/usr/bin/env python3

"""REML maximum-likelihood oracle.

The restricted log likelihood is evaluated independently from the GRM and the
phenotype:

    logL = -0.5 * (log|V| + log|X'V^-1 X| + y'V^-1 y
                   - (X'V^-1 y)' (X'V^-1 X)^-1 (X'V^-1 y))

with V = sum(v_i A_i) and X the fixed-effect design (one intercept per trait
for the bivariate model).  GCTA's reported estimate must be at least as good as
a grid of +-5% and +-10% perturbations of every variance component.  The
bivariate component layout is V(G)_tr1, V(G)_tr2, C(G)_tr12, V(e)_tr1,
V(e)_tr2, C(e)_tr12.
"""

import argparse
import math
import random
from pathlib import Path

import numerical_oracles
from gcta_runner import run_gcta
from plink import write_plink

SCENARIOS = ("univariate", "no_constrain", "allow_no_converge", "bivariate")
SEED = 20261208


def make_fixture(work, sample_count, marker_count, seed):
    work = Path(work)
    rng = random.Random(seed)
    markers = []
    for marker in range(marker_count):
        frequency = 0.15 + 0.7 * ((marker * 5) % 9) / 8.0
        markers.append([sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(sample_count)])
    prefix = work / "input" / "data"
    write_plink(prefix, markers)
    return prefix, markers, rng


def relationship_from_genotypes(markers):
    standardized = numerical_oracles.standardize_genotypes(markers)
    sample_count = len(markers[0])
    marker_count = len(markers)
    return [
        [
            sum(standardized[marker][row] * standardized[marker][column] for marker in range(marker_count))
            / marker_count
            for column in range(sample_count)
        ]
        for row in range(sample_count)
    ]


def write_phenotypes(work, names, rows):
    path = Path(work) / names
    path.write_text(
        "".join(
            f"F1\tI{index}\t" + "\t".join(f"{value:.17g}" for value in row) + "\n" for index, row in enumerate(rows)
        ),
        encoding="utf-8",
    )
    return path


def univariate_fixture(gcta, work):
    prefix, markers, rng = make_fixture(work, 40, 30, SEED)
    standardized = numerical_oracles.standardize_genotypes(markers)
    effects = [0.25 * (1 if marker % 3 else -1) for marker in range(12)]
    phenotypes = []
    for sample in range(40):
        genetic = sum(effects[marker] * standardized[marker][sample] for marker in range(12))
        phenotypes.append(genetic + rng.gauss(0.0, 1.0))
    phenotype = write_phenotypes(work, "pheno.txt", [[value] for value in phenotypes])
    grm = run_gcta(gcta, work, "grm", ["--bfile", prefix, "--make-grm-bin"])
    return phenotype, grm, phenotypes, markers


def univariate_loglik(relationship, phenotypes, genetic_variance, residual_variance):
    sample_count = len(phenotypes)
    covariance = [
        [
            genetic_variance * relationship[row][column] + (residual_variance if row == column else 0.0)
            for column in range(sample_count)
        ]
        for row in range(sample_count)
    ]
    inverse_variance = numerical_oracles.invert_spd(covariance)
    ones = [1.0] * sample_count
    inverse_ones = [sum(inverse_variance[row][column] for column in range(sample_count)) for row in range(sample_count)]
    information = numerical_oracles.dot(ones, inverse_ones)
    inverse_phenotype = [
        sum(inverse_variance[row][column] * phenotypes[column] for column in range(sample_count))
        for row in range(sample_count)
    ]
    projected = numerical_oracles.dot(phenotypes, inverse_phenotype) - (
        numerical_oracles.dot(ones, inverse_phenotype) ** 2 / information
    )
    return -0.5 * (numerical_oracles.logdet_spd(covariance) + math.log(information) + projected)


def assert_grid_maximum(center_loglik, grid, context):
    best = max(grid)
    assert center_loglik >= best - 1e-6, f"{context}: GCTA estimate is not the grid maximum: {center_loglik} < {best}"
    assert center_loglik > best + 1e-5, f"{context}: grid is not discriminative: {center_loglik} vs {best}"


def scenario_univariate(gcta, work, flags=()):
    phenotype, grm, phenotypes, markers = univariate_fixture(gcta, work)
    output = run_gcta(
        gcta,
        work,
        "reml",
        ["--grm", grm, "--pheno", phenotype, "--reml", "--reml-no-lrt", "--reml-maxit", 100, *flags],
    )
    assert "Log-likelihood ratio converged." in output.with_suffix(".log").read_text(encoding="utf-8")
    values = numerical_oracles.read_hsq(output.with_suffix(".hsq"))
    relationship = relationship_from_genotypes(markers)
    center = univariate_loglik(relationship, phenotypes, values["V(G)"], values["V(e)"])
    assert abs(center - values["logL"]) < 0.01, f"Reported logL {values['logL']} != oracle {center}"
    grid = []
    for factor in (0.9, 0.95, 1.05, 1.1):
        grid.append(univariate_loglik(relationship, phenotypes, values["V(G)"] * factor, values["V(e)"]))
        grid.append(univariate_loglik(relationship, phenotypes, values["V(G)"], values["V(e)"] * factor))
    assert_grid_maximum(center, grid, "univariate REML")
    return values


def bivariate_fixture(gcta, work):
    prefix, markers, rng = make_fixture(work, 32, 40, 1)
    standardized = numerical_oracles.standardize_genotypes(markers)
    first_effects = [rng.gauss(0.0, 0.2) for _ in range(20)]
    second_effects = [0.4 * effect + rng.gauss(0.0, 0.2) for effect in first_effects]
    first = []
    second = []
    for sample in range(32):
        first.append(
            sum(first_effects[marker] * standardized[marker][sample] for marker in range(20)) + rng.gauss(0.0, 1.2)
        )
        second.append(
            sum(second_effects[marker] * standardized[marker][sample] for marker in range(20)) + rng.gauss(0.0, 1.4)
        )
    phenotype = write_phenotypes(work, "two.phen", [[first[index], second[index]] for index in range(32)])
    grm = run_gcta(gcta, work, "grm", ["--bfile", prefix, "--make-grm-bin"])
    return phenotype, grm, first, second, markers


def bivariate_loglik(relationship, first, second, components):
    sample_count = len(first)
    genetic_first, genetic_second, genetic_covariance, residual_first, residual_second, residual_covariance = components
    size = 2 * sample_count
    covariance = [[0.0] * size for _ in range(size)]
    for row in range(sample_count):
        for column in range(sample_count):
            covariance[row][column] = genetic_first * relationship[row][column] + (
                residual_first if row == column else 0.0
            )
            covariance[sample_count + row][sample_count + column] = genetic_second * relationship[row][column] + (
                residual_second if row == column else 0.0
            )
            covariance[row][sample_count + column] = covariance[sample_count + row][column] = (
                genetic_covariance * relationship[row][column] + (residual_covariance if row == column else 0.0)
            )
    inverse_variance = numerical_oracles.invert_spd(covariance)
    phenotype = first + second
    design = [[0.0, 0.0] for _ in range(size)]
    for index in range(sample_count):
        design[index][0] = 1.0
        design[sample_count + index][1] = 1.0
    inverse_design = [
        [sum(inverse_variance[row][other] * design[other][column] for other in range(size)) for column in range(2)]
        for row in range(size)
    ]
    information = [
        [sum(design[row][left] * inverse_design[row][right] for row in range(size)) for right in range(2)]
        for left in range(2)
    ]
    inverse_information = numerical_oracles.invert_spd(information)
    inverse_phenotype = [
        sum(inverse_variance[row][column] * phenotype[column] for column in range(size)) for row in range(size)
    ]
    score = [sum(design[row][column] * inverse_phenotype[row] for row in range(size)) for column in range(2)]
    projected = numerical_oracles.dot(phenotype, inverse_phenotype) - sum(
        score[left] * inverse_information[left][right] * score[right] for left in range(2) for right in range(2)
    )
    return -0.5 * (numerical_oracles.logdet_spd(covariance) + numerical_oracles.logdet_spd(information) + projected)


def scenario_bivariate(gcta, work):
    phenotype, grm, first, second, markers = bivariate_fixture(gcta, work)
    output = run_gcta(
        gcta,
        work,
        "bivar",
        ["--grm", grm, "--pheno", phenotype, "--reml-bivar", "--reml-no-lrt", "--reml-maxit", 100],
    )
    values = numerical_oracles.read_hsq(output.with_suffix(".hsq"))
    names = ("V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1", "V(e)_tr2", "C(e)_tr12")
    components = [values[name] for name in names]
    relationship = relationship_from_genotypes(markers)
    center = bivariate_loglik(relationship, first, second, components)
    assert abs(center - values["logL"]) < 0.01, f"Reported logL {values['logL']} != oracle {center}"
    grid = []
    for index in range(len(components)):
        for factor in (0.9, 0.95, 1.05, 1.1):
            perturbed = components.copy()
            perturbed[index] *= factor
            grid.append(bivariate_loglik(relationship, first, second, perturbed))
    assert_grid_maximum(center, grid, "bivariate REML")


def main():
    parser = argparse.ArgumentParser(description="GCTA REML grid-maximum numerical oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    if args.scenario == "univariate":
        scenario_univariate(args.gcta, work)
    elif args.scenario == "no_constrain":
        scenario_univariate(args.gcta, work, ["--reml-no-constrain"])
    elif args.scenario == "allow_no_converge":
        scenario_univariate(args.gcta, work, ["--reml-allow-no-converge"])
        short = run_gcta(
            args.gcta,
            work,
            "short",
            [
                "--grm",
                work / "grm",
                "--pheno",
                work / "pheno.txt",
                "--reml",
                "--reml-no-lrt",
                "--reml-allow-no-converge",
                "--reml-maxit",
                2,
            ],
        )
        assert "Log-likelihood not converged" in short.with_suffix(".log").read_text(encoding="utf-8")
        assert numerical_oracles.read_hsq(short.with_suffix(".hsq"))["n"] == 40
    else:
        scenario_bivariate(args.gcta, work)
    print(f"Passed REML grid-maximum oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
