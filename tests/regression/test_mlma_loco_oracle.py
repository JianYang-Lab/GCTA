#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink

SCENARIOS = ("loco",)

SAMPLE_COUNT = 14
GENETIC_VARIANCE = 0.5
RESIDUAL_VARIANCE = 1.0
AUTOSOME_COUNT = 22
EXCLUDED_MARKER = "snp_excluded"
NONAUTOSOMAL_MARKER = "snp_xchr"

# File order deliberately interleaves chromosomes and does not sort names or positions.
MARKER_METADATA = [
    (2, "snp_q", 5000),
    (1, "snp_z", 2200),
    (3, "snp_a", 3400),
    (1, "snp_m", 700),
    (2, "snp_b", 1200),
    (3, "snp_y", 6100),
    (1, "snp_d", 4800),
    (2, EXCLUDED_MARKER, 900),
    (1, "snp_c", 300),
    (23, NONAUTOSOMAL_MARKER, 1500),
    (3, "snp_e", 2700),
    (1, "snp_mono", 1900),
]
PHENOTYPES = [0.31, -0.72, 1.13, 0.48, -1.24, 0.86, 1.71, -0.35, 0.05, 1.92, -0.91, 0.63, 1.34, -0.68]


def genotypes():
    markers = []
    for index in range(len(MARKER_METADATA)):
        if MARKER_METADATA[index][1] == "snp_mono":
            markers.append([0] * SAMPLE_COUNT)
        else:
            markers.append(
                [
                    (sample * 7 + index * 5 + (sample * index) % 7 + (index * index) % 5) % 3
                    for sample in range(SAMPLE_COUNT)
                ]
            )
    # Pairwise GRM counts only see the twelve other samples for this marker.
    markers[8][6] = None
    return markers


def write_dataset(prefix):
    calls = genotypes()
    chromosome_list = [chromosome for chromosome, _, _ in MARKER_METADATA]
    sample_ids = write_plink(prefix, calls, chromosome_list)
    prefix = Path(prefix)
    prefix.with_suffix(".bim").write_text(
        "".join(
            f"{chromosome} {name} 0 {position} A G\n"
            for chromosome, name, position in MARKER_METADATA
        ),
        encoding="utf-8",
    )
    prefix.with_suffix(".map").write_text(
        "".join(
            f"{chromosome} {name} 0 {position}\n"
            for chromosome, name, position in MARKER_METADATA
        ),
        encoding="utf-8",
    )
    return sample_ids, calls


def cholesky_lower(matrix):
    size = len(matrix)
    lower = [[0.0] * size for _ in range(size)]
    for row in range(size):
        for column in range(row + 1):
            value = matrix[row][column] - sum(
                lower[row][index] * lower[column][index] for index in range(column)
            )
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
            forward[row] = (
                rhs[row] - sum(lower[row][index] * forward[index] for index in range(row))
            ) / lower[row][row]
        solution = [0.0] * size
        for row in range(size - 1, -1, -1):
            solution[row] = (
                forward[row]
                - sum(lower[index][row] * solution[index] for index in range(row + 1, size))
            ) / lower[row][row]
        for row in range(size):
            inverse[row][column] = solution[row]
    return inverse


def kept_markers():
    return [
        index
        for index, (chromosome, name, _) in enumerate(MARKER_METADATA)
        if chromosome <= AUTOSOME_COUNT and name != EXCLUDED_MARKER
    ]


def expected_loco_output(calls):
    sample_count = len(PHENOTYPES)
    kept = kept_markers()
    autosomes = sorted({MARKER_METADATA[index][0] for index in kept})
    assert len(autosomes) >= 3
    kept_by_chromosome = {
        chromosome: [index for index in kept if MARKER_METADATA[index][0] == chromosome]
        for chromosome in autosomes
    }
    marker_counts = {
        chromosome: len(chromosome_markers)
        for chromosome, chromosome_markers in kept_by_chromosome.items()
    }
    assert sorted(marker_counts.values()) == [2, 3, 5]

    means = {}
    scales = {}
    standardized = {}
    centered = {}
    for index in kept:
        observed = [value for value in calls[index] if value is not None]
        mean = sum(observed) / len(observed)
        variance = mean * (1.0 - 0.5 * mean)
        means[index] = mean
        scales[index] = 0.0 if abs(variance) < 1.0e-50 else 1.0 / math.sqrt(variance)
        standardized[index] = [
            (value - mean) * scales[index] if value is not None else 0.0
            for value in calls[index]
        ]
        centered[index] = [
            value - mean if value is not None else 0.0 for value in calls[index]
        ]

    relationships = {}
    for chromosome in autosomes:
        chromosome_markers = kept_by_chromosome[chromosome]
        relationship = [[0.0] * sample_count for _ in range(sample_count)]
        for row in range(sample_count):
            for column in range(sample_count):
                total = 0.0
                count = 0
                for index in chromosome_markers:
                    if calls[index][row] is None or calls[index][column] is None:
                        continue
                    count += 1
                    total += standardized[index][row] * standardized[index][column]
                relationship[row][column] = total / count if count > 0 else 0.0
        relationships[chromosome] = relationship

    rows = []
    for chromosome in autosomes:
        others = [other for other in autosomes if other != chromosome]
        other_count = sum(marker_counts[other] for other in others)
        loco = [[0.0] * sample_count for _ in range(sample_count)]
        for row in range(sample_count):
            for column in range(sample_count):
                loco[row][column] = (
                    sum(
                        relationships[other][row][column] * marker_counts[other]
                        for other in others
                    )
                    / other_count
                )
        variance = [
            [
                GENETIC_VARIANCE * loco[row][column]
                + (RESIDUAL_VARIANCE if row == column else 0.0)
                for column in range(sample_count)
            ]
            for row in range(sample_count)
        ]
        inverse_variance = invert_spd(variance)

        def quadratic(left, right):
            return sum(
                left[row] * inverse_variance[row][column] * right[column]
                for row in range(sample_count)
                for column in range(sample_count)
            )

        ones = [1.0] * sample_count
        # The no-covariate REML design still contains an intercept. It cancels for
        # complete calls but not when pairwise GRM counts vary across samples.
        intercept = quadratic(ones, PHENOTYPES) / quadratic(ones, ones)
        for index in kept:
            if MARKER_METADATA[index][0] != chromosome:
                continue
            precision = quadratic(centered[index], centered[index])
            if precision <= 0.0:
                beta = float("nan")
                se = float("inf")
                p = float("nan")
            else:
                beta = (
                    quadratic(centered[index], PHENOTYPES)
                    - intercept * quadratic(centered[index], ones)
                ) / precision
                se = math.sqrt(1.0 / precision)
                p = math.erfc(abs(beta / se) / math.sqrt(2.0))
            rows.append(
                (
                    str(chromosome),
                    MARKER_METADATA[index][1],
                    str(MARKER_METADATA[index][2]),
                    "A",
                    "G",
                    0.5 * means[index],
                    beta,
                    se,
                    p,
                )
            )
    return rows


def assert_close(observed, expected, context, rel_tol=5e-5, abs_tol=1e-7):
    if expected is None:
        raise AssertionError(f"Unexpected value for {context}")
    if math.isnan(expected):
        assert math.isnan(observed), f"Expected NaN for {context}: {observed}"
        return
    if math.isinf(expected):
        assert math.isinf(observed) and (observed > 0) == (expected > 0), (
            f"Expected infinity for {context}: {observed}"
        )
        return
    assert math.isfinite(observed), f"Non-finite value for {context}: {observed}"
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), (
        f"Value mismatch for {context}: {observed} != {expected}"
    )


def run_scenario(gcta, work, scenario, threads):
    assert scenario == "loco"
    prefix = Path(work) / "input" / "loco"
    sample_ids, calls = write_dataset(prefix)
    assert len(sample_ids) == SAMPLE_COUNT
    pheno = Path(work) / "loco.phen"
    pheno.write_text(
        "".join(
            f"{fid}\t{iid}\t{phenotype:.17g}\n"
            for (fid, iid), phenotype in zip(sample_ids, PHENOTYPES)
        ),
        encoding="utf-8",
    )
    exclude = Path(work) / "loco.exclude"
    exclude.write_text(f"{EXCLUDED_MARKER}\n", encoding="utf-8")

    expected = expected_loco_output(calls)
    retained = [row[1] for row in expected]
    assert EXCLUDED_MARKER not in retained
    assert NONAUTOSOMAL_MARKER not in retained

    outputs = {}
    for thread_count in (1, threads):
        output = run_gcta(
            gcta,
            Path(work) / f"threads_{thread_count}",
            "loco",
            [
                "--bfile", prefix,
                "--mlma-loco",
                "--pheno", pheno,
                "--autosome",
                "--exclude", exclude,
                "--reml-fixed-var", GENETIC_VARIANCE, RESIDUAL_VARIANCE,
            ],
            threads=thread_count,
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert f"Genotype data for {SAMPLE_COUNT} individuals and {len(expected)} SNPs to be included" in log
        assert "Calculating the genetic relationship matrix for each of the 3 chromosomes" in log
        for chromosome in sorted({row[0] for row in expected}):
            assert f"#Chr {chromosome}:" in log
        rows = read_table(output.with_suffix(".loco.mlma"))
        assert rows[0] == ["Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"]
        assert len(rows) - 1 == len(expected)
        for row, (chromosome, name, position, allele1, allele2, frequency, beta, se, p) in zip(
            rows[1:], expected
        ):
            assert row[:5] == [chromosome, name, position, allele1, allele2]
            assert_close(float(row[5]), frequency, f"LOCO Freq {name}")
            assert_close(float(row[6]), beta, f"LOCO beta {name}")
            assert_close(float(row[7]), se, f"LOCO se {name}")
            assert_close(float(row[8]), p, f"LOCO p {name}")
        outputs[thread_count] = output.with_suffix(".loco.mlma")

    if threads != 1:
        assert_tables_close(outputs[1], outputs[threads])
    return outputs[threads]


def main():
    parser = argparse.ArgumentParser(description="GCTA leave-one-chromosome-out MLMA numerical regression")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    run_scenario(args.gcta, work, args.scenario, 4)
    print(f"Passed leave-one-chromosome-out MLMA regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
