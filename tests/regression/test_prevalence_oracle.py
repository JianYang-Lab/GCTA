#!/usr/bin/env python3

"""Liability-scale oracle for `reml univariate --prevalence` and
`reml bivariate --prevalence <v1> <v2>`.

The documented transformation is independent of GCTA's implementation:

    h2_liability = h2_observed * (K(1-K) / phi(t)^2) * (K(1-K) / (P(1-P)))

with t the standard-normal threshold at population prevalence K and P the
observed case proportion.  GCTA uses a legacy normal approximation, so the
assertion allows a small relative difference from statistics.NormalDist.
"""

import argparse
import math
import random
from pathlib import Path
from statistics import NormalDist

import numerical_oracles
from gcta_runner import run_gcta
from plink import write_plink

SCENARIOS = ("univariate", "bivariate")
SEED = 20261206


def liability_factor(prevalence, case_proportion):
    threshold = NormalDist().inv_cdf(1.0 - prevalence)
    density = NormalDist().pdf(threshold)
    return (prevalence * (1.0 - prevalence) / (density * density)) * (
        prevalence * (1.0 - prevalence) / (case_proportion * (1.0 - case_proportion))
    )


def make_fixture(work, sample_count, marker_count):
    work = Path(work)
    rng = random.Random(SEED)
    markers = []
    for marker in range(marker_count):
        frequency = 0.3 + 0.4 * ((marker * 3) % 7) / 6.0
        markers.append([sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(sample_count)])
    prefix = work / "input" / "data"
    write_plink(prefix, markers)
    return prefix


def binary_trait(sample_count, modulus, cutoff):
    return [1 if (index * 7) % modulus < cutoff else 0 for index in range(sample_count)]


def assert_close(observed, expected, context, rel_tol=1e-4, abs_tol=1e-6):
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), f"{context}: {observed} != {expected}"


def scenario_univariate(gcta, work):
    sample_count = 60
    prefix = make_fixture(work, sample_count, 30)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix])
    trait = binary_trait(sample_count, 5, 2)
    case_proportion = sum(trait) / sample_count
    phenotype = Path(work) / "binary.phen"
    phenotype.write_text("".join(f"F1\tI{index}\t{trait[index]}\n" for index in range(sample_count)), encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "prevalence",
        [
            "reml",
            "univariate",
            "--grm",
            grm,
            "--pheno",
            phenotype,
            "--no-lrt",
            "--fixed-var",
            0.5,
            0.5,
            "--prevalence",
            0.2,
            "--force-converge",
        ],
    )
    values = numerical_oracles.read_hsq(output.with_suffix(".hsq"))
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "24 cases and 36 controls" in log
    assert "(Proportion of cases in the sample = 0.400000; User-specified disease prevalence = 0.200000)" in log

    assert_close(values["V(G)"], 0.5, "fixed genetic variance")
    assert_close(values["V(e)"], 0.5, "fixed residual variance")
    assert_close(values["V(G)/Vp"], 0.5, "observed-scale heritability")
    factor = liability_factor(0.2, case_proportion)
    assert_close(values["V(G)/Vp_L"], values["V(G)/Vp"] * factor, "liability-scale heritability")


def scenario_bivariate(gcta, work):
    sample_count = 40
    prefix = make_fixture(work, sample_count, 30)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix])
    first = binary_trait(sample_count, 5, 2)
    second = [1 if (index * 11) % 7 < 3 else 0 for index in range(sample_count)]
    phenotype = Path(work) / "two.phen"
    phenotype.write_text(
        "".join(f"F1\tI{index}\t{first[index]}\t{second[index]}\n" for index in range(sample_count)),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "bivariate",
        [
            "reml",
            "bivariate",
            "--grm",
            grm,
            "--pheno",
            phenotype,
            "--fixed-var",
            0.5,
            0.5,
            0.2,
            0.5,
            0.5,
            0.1,
            "--prevalence",
            0.2,
            0.1,
            "--force-converge",
        ],
    )
    values = numerical_oracles.read_hsq(output.with_suffix(".hsq"))
    assert values["n"] == 2 * sample_count
    for trait_index, (prevalence, trait) in enumerate(((0.2, first), (0.1, second)), start=1):
        case_proportion = sum(trait) / sample_count
        factor = liability_factor(prevalence, case_proportion)
        assert_close(values[f"V(G)/Vp_tr{trait_index}"], 0.5, f"trait {trait_index} observed heritability")
        assert_close(
            values[f"V(G)/Vp_tr{trait_index}_L"],
            values[f"V(G)/Vp_tr{trait_index}"] * factor,
            f"trait {trait_index} liability heritability",
        )


def main():
    parser = argparse.ArgumentParser(description="GCTA prevalence liability-scale oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    checks = {"univariate": scenario_univariate, "bivariate": scenario_bivariate}
    checks[args.scenario](args.gcta, work)
    print(f"Passed prevalence liability-scale oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
