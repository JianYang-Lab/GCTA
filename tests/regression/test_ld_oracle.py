#!/usr/bin/env python3

"""LD oracles for --ld-score, --ld-rsq-cutoff, --ld-score-adj, --ld-pruning-wind
and --ld-i.

Squared correlations are computed directly from the genotype matrix (exact
Pearson r^2 for the score paths).  The pruning path restates GCTA's legacy
standardisation (x - mu) / sqrt(mu (1 - mu/2)) and the degree-based removal
rule.  The --ld-i path checks that including the target SNP adds exactly one
r^2 = 1 entry.
"""

import argparse
import math
import random
import statistics
from pathlib import Path

import numerical_oracles
from gcta_runner import read_table, run_gcta
from plink import write_plink

SCENARIOS = ("score", "score_cutoff", "score_adjusted", "pruning", "ld_i")
SEED = 20261210


def make_correlated_fixture(work, sample_count, marker_count, noise, prefix_name):
    work = Path(work)
    rng = random.Random(SEED)
    latent = [rng.gauss(0.0, 1.0) for _ in range(sample_count)]
    markers = [
        [max(0, min(2, round(latent[sample] + rng.gauss(0.0, noise)))) for sample in range(sample_count)]
        for _ in range(marker_count)
    ]
    prefix = work / "input" / prefix_name
    write_plink(prefix, markers, [1] * marker_count)
    return prefix, markers


def assert_close(observed, expected, context, rel_tol=2e-5, abs_tol=1e-6):
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), f"{context}: {observed} != {expected}"


def score_rows(output):
    rows = [row for row in read_table(output.with_suffix(".score.ld")) if row]
    assert rows[0] == ["SNP", "chr", "bp", "MAF", "mean_rsq", "snp_num", "max_rsq", "ldscore"]
    return rows[1:]


def check_score(rows, rsq, sample_count, cutoff, adjusted):
    for marker in range(len(rsq)):
        raw = [rsq[marker][other] for other in range(len(rsq)) if other != marker]
        selected = [value for value in raw if value >= cutoff]
        values = [value - (1.0 - value) / (sample_count - 2.0) for value in selected] if adjusted else selected
        mean = sum(values) / len(values) if values else 0.0
        row = rows[marker]
        assert row[0] == f"rs{marker}"
        assert_close(float(row[4]), mean, f"rs{marker} mean_rsq")
        assert_close(float(row[5]), float(len(selected)), f"rs{marker} snp_num")
        assert_close(float(row[6]), max(raw), f"rs{marker} max_rsq")
        assert_close(float(row[7]), 1.0 + mean * len(selected), f"rs{marker} ldscore")


def scenario_score(gcta, work):
    prefix, markers = make_correlated_fixture(work, 40, 12, 0.8, "score")
    output = run_gcta(gcta, work, "score", ["--bfile", prefix, "--ld-score", "--ld-wind", 1000])
    check_score(score_rows(output), numerical_oracles.pairwise_rsq(markers), 40, 0.0, False)


def scenario_score_cutoff(gcta, work):
    prefix, markers = make_correlated_fixture(work, 40, 12, 0.8, "cutoff")
    output = run_gcta(
        gcta,
        work,
        "cutoff",
        ["--bfile", prefix, "--ld-score", "--ld-wind", 1000, "--ld-rsq-cutoff", 0.2],
    )
    check_score(score_rows(output), numerical_oracles.pairwise_rsq(markers), 40, 0.2, False)


def scenario_score_adjusted(gcta, work):
    prefix, markers = make_correlated_fixture(work, 40, 12, 0.8, "adjusted")
    output = run_gcta(
        gcta,
        work,
        "adjusted",
        ["--bfile", prefix, "--ld-score", "--ld-score-adj", "--ld-wind", 1000],
    )
    check_score(score_rows(output), numerical_oracles.pairwise_rsq(markers), 40, 0.0, True)


def legacy_standardized(markers):
    return numerical_oracles.standardize_genotypes(markers)


def pruning_kept(markers, cutoff):
    sample_count = len(markers[0])
    standardized = legacy_standardized(markers)
    marker_count = len(markers)
    rsq = [[0.0] * marker_count for _ in range(marker_count)]
    for row in range(marker_count):
        for column in range(row):
            value = (
                sum(standardized[row][sample] * standardized[column][sample] for sample in range(sample_count))
                / sample_count
            )
            rsq[row][column] = rsq[column][row] = value * value
    first = []
    second = []
    for row in range(marker_count):
        for column in range(row):
            if rsq[row][column] > cutoff:
                first.append(row)
                second.append(column)
    degree = {index: first.count(index) + second.count(index) for index in set(first + second)}
    for index in range(len(first)):
        if degree[first[index]] < degree[second[index]]:
            first[index], second[index] = second[index], first[index]
    removed = set(first)
    return [index for index in range(marker_count) if index not in removed]


def scenario_pruning(gcta, work):
    prefix, markers = make_correlated_fixture(work, 40, 12, 0.9, "pruning")
    cutoff = 0.3
    output = run_gcta(
        gcta,
        work,
        "pruning",
        ["--bfile", prefix, "--ld-pruning", cutoff, "--ld-pruning-wind", 1000],
    )
    kept = pruning_kept(markers, cutoff)
    observed = Path(f"{output}.prune.in").read_text(encoding="utf-8").split()
    assert observed == [f"rs{index}" for index in kept]
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert f"After LD-pruning, {len(kept)} SNPs remain." in log


def ld_search_rows(output):
    rows = [row for row in read_table(output.with_suffix(".rsq.ld")) if row]
    assert rows[0][0] == "target_SNP"
    return rows[1]


def ld_search_members(output):
    snp_rows = [line.split() for line in Path(f"{output}.snp.ld").read_text(encoding="utf-8").splitlines()]
    correlation_rows = [line.split() for line in Path(f"{output}.r.ld").read_text(encoding="utf-8").splitlines()]
    assert len(snp_rows) == len(correlation_rows) == 1
    assert len(snp_rows[0]) == len(correlation_rows[0])
    return list(zip(snp_rows[0], [float(value) for value in correlation_rows[0]], strict=True))


def check_ld_search(output, markers, target, include_self):
    rsq = numerical_oracles.pairwise_rsq(markers)
    members = ld_search_members(output)
    expected_names = [f"rs{index}" for index in range(len(markers)) if include_self or index != target]
    assert [name for name, _ in members] == expected_names
    for name, correlation in members:
        index = int(name[2:])
        expected_r2 = 1.0 if index == target else rsq[target][index]
        assert_close(correlation * correlation, expected_r2, f"{name} r^2")
        if index != target:
            t_statistic = math.sqrt(expected_r2 * (len(markers[0]) - 2) / (1.0 - expected_r2))
            assert t_statistic > 5.0, f"{name} is not unambiguously associated with the target"
    selected = [1.0] if include_self else []
    selected += [rsq[target][index] for index in range(len(markers)) if index != target]
    row = ld_search_rows(output)
    assert row[0] == f"rs{target}"
    assert_close(float(row[6]), float(len(selected)), "nSNPs")
    assert_close(float(row[7]), sum(selected) / len(selected), "mean_rsq")
    assert_close(float(row[8]), statistics.median(selected), "median_rsq")
    assert_close(float(row[9]), max(selected), "max_rsq")


def scenario_ld_i(gcta, work):
    prefix, markers = make_correlated_fixture(work, 60, 8, 0.5, "search")
    target = work / "target.txt"
    target.write_text("rs3\n", encoding="utf-8")
    plain = run_gcta(
        gcta,
        work,
        "plain",
        ["--bfile", prefix, "--ld", target, "--ld-wind", 1000],
    )
    check_ld_search(plain, markers, 3, include_self=False)
    included = run_gcta(
        gcta,
        work,
        "included",
        ["--bfile", prefix, "--ld", target, "--ld-wind", 1000, "--ld-i"],
    )
    check_ld_search(included, markers, 3, include_self=True)


def main():
    parser = argparse.ArgumentParser(description="GCTA LD numerical oracle")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    checks = {
        "score": scenario_score,
        "score_cutoff": scenario_score_cutoff,
        "score_adjusted": scenario_score_adjusted,
        "pruning": scenario_pruning,
        "ld_i": scenario_ld_i,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed LD numerical oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
