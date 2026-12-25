#!/usr/bin/env python3

"""COJO branch-coverage matrix on the typed `cojo` command tree.

Every analysis runs the typed entry of the current binary with its scenario,
log-text and artifact assertions unchanged; the retired raw spellings run on
the pinned legacy reference binary when one is configured via --reference or
GCTA_LEGACY_REFERENCE, and their primary artifacts must match the typed run
byte for byte. Without a reference the legacy side is skipped with an
explicit notice and only the typed side runs.
"""

import argparse
import math
import os
import random
from decimal import Decimal, localcontext
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

_REFERENCE = None

SELECT_ARTIFACTS = (".jma.cojo", ".cma.cojo", ".ldr.cojo")
JOINT_ARTIFACTS = (".jma.cojo", ".ldr.cojo")
COND_ARTIFACTS = (".given.cojo", ".cma.cojo")


def set_reference(reference):
    global _REFERENCE
    _REFERENCE = reference


def pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, close_suffixes=()):
    """Runs the raw spelling on the pinned reference (if configured) and the
    typed command on the current binary, comparing the primary artifacts byte
    for byte; returns the typed output prefix.

    A suffix in close_suffixes may differ from the reference only in decoded
    numeric values at round-off scale: the LD matrix's zero correlations can
    pick up a few 1e-17 from a different vector reduction order."""
    old_prefix = None
    if _REFERENCE:
        old_prefix = run_gcta(_REFERENCE, work, f"{name}_legacy", old_arguments, threads=threads)
    else:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    output = run_gcta(gcta, work, name, ["cojo", *new_arguments], threads=threads, thread_flag="--threads")
    if old_prefix:
        for suffix in suffixes:
            old_path = Path(f"{old_prefix}{suffix}")
            new_path = Path(f"{output}{suffix}")
            assert old_path.exists() == new_path.exists(), (
                f"Artifact existence mismatch for {suffix}: {old_prefix} vs {output}"
            )
            if old_path.exists():
                old_bytes = old_path.read_bytes()
                new_bytes = new_path.read_bytes()
                if old_bytes != new_bytes:
                    assert suffix in close_suffixes, f"Artifact mismatch for {suffix}: {old_prefix} vs {output}"
                    assert_tables_close(old_path, new_path, abs_tol=1e-12)
    return output


SCENARIOS = (
    "select",
    "backward",
    "forward",
    "joint_only",
    "top_snps",
    "no_signal",
    "conditional",
    "genomic_control",
    "sblup",
    "errors",
    "output_errors",
)

SAMPLE_COUNT = 300
MARKER_COUNT = 40
CAUSAL = (5, 11, 17, 23, 29, 35)
EFFECT = 0.55
SEED = 20261203


def simulate(
    work,
    name,
    causal=CAUSAL,
    sample_count=SAMPLE_COUNT,
    marker_count=MARKER_COUNT,
    duplicate=None,
    monomorphic=None,
):
    rng = random.Random(SEED)
    markers = []
    for marker in range(marker_count):
        frequency = 0.25 + 0.5 * ((marker * 7) % 11) / 10.0
        genotype = []
        for _ in range(sample_count):
            draws = sum(1 for _ in range(2) if rng.random() < frequency)
            genotype.append(draws)
        markers.append(genotype)
    if duplicate is not None:
        source, target = duplicate
        markers[target] = list(markers[source])
    if monomorphic is not None:
        markers[monomorphic] = [0] * sample_count

    phenotype = [rng.gauss(0.0, 1.0) for _ in range(sample_count)]
    for marker in causal:
        values = markers[marker]
        mean = sum(values) / sample_count
        variance = sum((value - mean) ** 2 for value in values) / sample_count
        if variance <= 0.0:
            continue
        scale = EFFECT / math.sqrt(variance)
        phenotype = [value + scale * (genotype - mean) for value, genotype in zip(phenotype, values, strict=False)]

    prefix = Path(work) / "input" / name
    write_plink(prefix, markers, [1] * marker_count)
    statistics = []
    for values in markers:
        mean = sum(values) / sample_count
        centered = [value - mean for value in values]
        variance = sum(value * value for value in centered) / sample_count
        if variance == 0.0:
            statistics.append((0.0, 0.0, 1.0, 1.0))
            continue
        response_mean = sum(phenotype) / sample_count
        covariance = (
            sum(centered[index] * (phenotype[index] - response_mean) for index in range(sample_count)) / sample_count
        )
        beta = covariance / variance
        residual = [phenotype[index] - response_mean - beta * centered[index] for index in range(sample_count)]
        rss = sum(value * value for value in residual)
        se = math.sqrt(rss / (sample_count - 2) / (variance * sample_count))
        p_value = math.erfc(abs(beta / se) / math.sqrt(2.0))
        statistics.append((mean / 2.0, beta, se, p_value))

    meta = Path(work) / "input" / f"{name}.ma"
    meta.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{marker} A G {frequency:.17g} {beta:.17g} {se:.17g} {p_value:.17g} {sample_count}\n"
            for marker, (frequency, beta, se, p_value) in enumerate(statistics)
        ),
        encoding="utf-8",
    )
    return prefix, meta


def write_zero_p_fixture(work, name, order, scale):
    """Write the five-SNP panel from issue #18 and retain its exact MA fields."""
    sample_count = 400
    summary_sample_size = 500000
    rng = random.Random(1)

    def haplotypes(frequency):
        return [int(rng.random() < frequency) for _ in range(2 * sample_count)]

    rs_y = haplotypes(0.3)
    rs_x = [allele ^ int(rng.random() < 0.015) for allele in rs_y]
    haplotypes_by_name = {
        "rsX": rs_x,
        "rsY": rs_y,
        "rsS": haplotypes(0.4),
        "rsN1": haplotypes(0.25),
        "rsN2": haplotypes(0.35),
    }
    genotypes = {
        snp: [haplotypes[2 * index] + haplotypes[2 * index + 1] for index in range(sample_count)]
        for snp, haplotypes in haplotypes_by_name.items()
    }
    marginal_z = {"rsX": 57.0, "rsY": 60.0, "rsS": 100.0, "rsN1": 0.5, "rsN2": -0.3}

    prefix = Path(work) / "input" / name
    write_plink(prefix, [genotypes[snp] for snp in order])
    bim = "".join(f"1 {snp} 0 {1000 * (index + 1)} A G\n" for index, snp in enumerate(order))
    prefix.with_suffix(".bim").write_text(bim, encoding="utf-8")
    prefix.with_suffix(".map").write_text(
        "".join(f"1 {snp} 0 {1000 * (index + 1)}\n" for index, snp in enumerate(order)), encoding="utf-8"
    )

    summary = {}
    lines = []
    for snp in order:
        frequency = sum(genotypes[snp]) / (2 * sample_count)
        standard_error = (2 * frequency * (1 - frequency) * summary_sample_size) ** -0.5
        scaled_z = marginal_z[snp] * scale
        beta = scaled_z * standard_error
        p_value = math.erfc(abs(scaled_z) / math.sqrt(2.0))
        frequency_text = f"{frequency:.4f}"
        beta_text = f"{beta:.6f}"
        se_text = f"{standard_error:.6f}"
        summary[snp] = (frequency_text, beta_text, se_text)
        lines.append(f"{snp} A G {frequency_text} {beta_text} {se_text} {p_value:.4g} {summary_sample_size}\n")
    meta = Path(work) / "input" / f"{name}.ma"
    meta.write_text("SNP A1 A2 freq b se p N\n" + "".join(lines), encoding="utf-8")
    return prefix, meta, genotypes, summary


def conditional_on_rs_s_oracle(genotypes, summary):
    """Evaluate the one-covariate summary regression using Decimal arithmetic.

    The MA values determine the phenotype variance and effective sample sizes;
    centered panel genotypes determine B and Z. The conditional effect is
    bC_j = b_j - Z_N[s,j] * b_s / D_j and its squared standard error is
    Vp / D_j, where D_j = 2 * f_j * (1 - f_j) * nd_j. No GCTA output is read.
    """
    with localcontext() as context:
        context.prec = 80
        sample_count = Decimal(len(next(iter(genotypes.values()))))
        summary_sample_size = Decimal(500000)
        parsed = {snp: tuple(Decimal(value) for value in values) for snp, values in summary.items()}
        heterozygosity = {
            snp: Decimal(2) * frequency * (Decimal(1) - frequency) for snp, (frequency, _, _) in parsed.items()
        }
        phenotypic_variances = []
        for snp, (_, beta, standard_error) in parsed.items():
            variance = heterozygosity[snp]
            phenotypic_variances.append(
                variance * summary_sample_size * standard_error**2
                + variance * beta**2 * summary_sample_size / (summary_sample_size - Decimal(1))
            )
        phenotypic_variance = sorted(phenotypic_variances)[len(phenotypic_variances) // 2]
        effective_sample_size = {
            snp: (phenotypic_variance - heterozygosity[snp] * beta**2) / (heterozygosity[snp] * standard_error**2)
            + Decimal(1)
            for snp, (_, beta, standard_error) in parsed.items()
        }

        means = {snp: Decimal(sum(values)) / sample_count for snp, values in genotypes.items()}
        centered = {snp: [Decimal(value) - means[snp] for value in values] for snp, values in genotypes.items()}
        reference_variance = {
            snp: sum(value * value for value in values) / sample_count for snp, values in centered.items()
        }
        diagonal = {snp: heterozygosity[snp] * effective_sample_size[snp] for snp in parsed}
        selected = "rsS"
        selected_size = effective_sample_size[selected]
        result = {}
        for snp, (_, beta, _) in parsed.items():
            if snp == selected:
                continue
            covariance = (
                sum(
                    selected_value * candidate_value
                    for selected_value, candidate_value in zip(centered[selected], centered[snp], strict=True)
                )
                / sample_count
            )
            weighted_cross_product = (
                covariance
                * min(selected_size, effective_sample_size[snp])
                * (
                    heterozygosity[selected]
                    * heterozygosity[snp]
                    / (reference_variance[selected] * reference_variance[snp])
                ).sqrt()
            )
            conditional_beta = beta - weighted_cross_product * Decimal(summary[selected][1]) / diagonal[snp]
            conditional_se = (phenotypic_variance / diagonal[snp]).sqrt()
            result[snp] = (conditional_beta, conditional_se, conditional_beta / conditional_se)
        return result


def write_two_covariate_fixture(work):
    """Write the nine-SNP rsA/rsB/rsC panel from issues #19 and #20."""
    sample_count = 400
    summary_sample_size = 100000
    rng = random.Random(1)

    def haplotypes(frequency):
        return [int(rng.random() < frequency) for _ in range(2 * sample_count)]

    rs_a = haplotypes(0.08)
    rs_b = [0 if allele else int(rng.random() < 0.45) for allele in rs_a]
    rs_c = [(a | b) ^ int(rng.random() < 0.015) for a, b in zip(rs_a, rs_b, strict=True)]
    haplotypes_by_name = dict(
        zip(
            ("rsA", "rsB", "rsC", "rsN1", "rsN2", "rsN3", "rsN4", "rsN5", "rsN6"),
            [rs_a, rs_b, rs_c] + [haplotypes(0.2 + 0.05 * index) for index in range(6)],
            strict=True,
        )
    )
    names = tuple(haplotypes_by_name)
    genotypes = {
        snp: [haplotypes[2 * index] + haplotypes[2 * index + 1] for index in range(sample_count)]
        for snp, haplotypes in haplotypes_by_name.items()
    }
    prefix = Path(work) / "input" / "issue19_20"
    write_plink(prefix, [genotypes[snp] for snp in names])
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 {snp} 0 {1000 * (index + 1)} A G\n" for index, snp in enumerate(names)), encoding="utf-8"
    )
    prefix.with_suffix(".map").write_text(
        "".join(f"1 {snp} 0 {1000 * (index + 1)}\n" for index, snp in enumerate(names)), encoding="utf-8"
    )

    beta_by_name = {"rsA": 0.05, "rsB": -0.10, "rsC": 0.12}
    summary = {}
    lines = []
    for index, snp in enumerate(names):
        frequency = sum(genotypes[snp]) / (2 * sample_count)
        standard_error = (2 * frequency * (1 - frequency) * summary_sample_size) ** -0.5
        beta = beta_by_name.get(snp, 0.001 * (index - 5))
        p_value = math.erfc(abs(beta / standard_error) / math.sqrt(2.0))
        frequency_text = f"{frequency:.4f}"
        beta_text = f"{beta:.5f}"
        se_text = f"{standard_error:.5f}"
        summary[snp] = (frequency_text, beta_text, se_text)
        lines.append(f"{snp} A G {frequency_text} {beta_text} {se_text} {p_value:.4g} {summary_sample_size}\n")
    meta = Path(work) / "input" / "issue19_20.ma"
    meta.write_text("SNP A1 A2 freq b se p N\n" + "".join(lines), encoding="utf-8")
    return prefix, meta, genotypes, summary


def conditional_two_covariate_oracle(genotypes, summary, selected):
    """Independently evaluate summary conditional statistics for two covariates."""
    assert len(selected) == 2
    with localcontext() as context:
        context.prec = 80
        sample_count = Decimal(len(next(iter(genotypes.values()))))
        summary_sample_size = Decimal(100000)
        parsed = {snp: tuple(Decimal(value) for value in values) for snp, values in summary.items()}
        heterozygosity = {
            snp: Decimal(2) * frequency * (Decimal(1) - frequency) for snp, (frequency, _, _) in parsed.items()
        }
        phenotypic_variances = []
        for snp, (_, beta, standard_error) in parsed.items():
            variance = heterozygosity[snp]
            phenotypic_variances.append(
                variance * summary_sample_size * standard_error**2
                + variance * beta**2 * summary_sample_size / (summary_sample_size - Decimal(1))
            )
        phenotypic_variance = sorted(phenotypic_variances)[len(phenotypic_variances) // 2]
        effective_sample_size = {
            snp: (phenotypic_variance - heterozygosity[snp] * beta**2) / (heterozygosity[snp] * standard_error**2)
            + Decimal(1)
            for snp, (_, beta, standard_error) in parsed.items()
        }
        means = {snp: Decimal(sum(values)) / sample_count for snp, values in genotypes.items()}
        centered = {snp: [Decimal(value) - means[snp] for value in values] for snp, values in genotypes.items()}

        def covariance(first, second):
            return (
                sum(
                    first_value * second_value
                    for first_value, second_value in zip(centered[first], centered[second], strict=True)
                )
                / sample_count
            )

        def weighted_covariance(first, second):
            return (
                covariance(first, second)
                * min(effective_sample_size[first], effective_sample_size[second])
                * (
                    heterozygosity[first]
                    * heterozygosity[second]
                    / (covariance(first, first) * covariance(second, second))
                ).sqrt()
            )

        def inverse_2x2(matrix):
            determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
            return (
                (matrix[1][1] / determinant, -matrix[0][1] / determinant),
                (-matrix[1][0] / determinant, matrix[0][0] / determinant),
            )

        def matrix_vector(matrix, vector):
            return tuple(sum(row[index] * vector[index] for index in range(2)) for row in matrix)

        reference_ld = tuple(tuple(covariance(first, second) for second in selected) for first in selected)
        weighted_ld = tuple(tuple(weighted_covariance(first, second) for second in selected) for first in selected)
        inverse_reference_ld = inverse_2x2(reference_ld)
        inverse_weighted_ld = inverse_2x2(weighted_ld)
        diagonal = {snp: heterozygosity[snp] * effective_sample_size[snp] for snp in parsed}
        selected_beta = tuple(Decimal(summary[snp][1]) for snp in selected)
        result = {}
        for snp, (_, beta, _) in parsed.items():
            if snp in selected:
                continue
            reference_cross = tuple(covariance(first, snp) for first in selected)
            collinearity = sum(
                reference_cross[index] * value
                for index, value in enumerate(matrix_vector(inverse_reference_ld, reference_cross))
            ) / covariance(snp, snp)
            assert collinearity < Decimal("0.9"), (snp, collinearity)
            weighted_cross = tuple(weighted_covariance(first, snp) for first in selected)
            inverse_product = matrix_vector(inverse_weighted_ld, weighted_cross)
            conditional_beta = (
                beta
                - sum(inverse_product[index] * diagonal[selected[index]] * selected_beta[index] for index in range(2))
                / diagonal[snp]
            )
            conditional_se = (phenotypic_variance / diagonal[snp]).sqrt()
            result[snp] = (conditional_beta, conditional_se, conditional_beta / conditional_se)
        return result


def selected_names(output):
    path = Path(f"{output}.jma.cojo")
    rows = read_table(path)
    return [row[1] for row in rows[1:]], rows


def assert_select_artifacts_byte_identical(first, second):
    for suffix in SELECT_ARTIFACTS:
        first_path = Path(f"{first}{suffix}")
        second_path = Path(f"{second}{suffix}")
        assert first_path.read_bytes() == second_path.read_bytes(), (first, second, suffix)


def assert_cma_matches_conditional(output, conditional, context):
    actual_rows = read_table(Path(f"{output}.cma.cojo"))[1:]
    expected_by_name = {row[1]: row for row in read_table(Path(f"{conditional}.cma.cojo"))[1:]}
    assert actual_rows, context
    for row in actual_rows:
        expected = expected_by_name[row[1]]
        for column in (10, 11, 12):
            if row[column] == "NA" or expected[column] == "NA":
                assert row[column] == expected[column], (context, row[1], column, row[column], expected[column])
                continue
            assert math.isclose(float(row[column]), float(expected[column]), rel_tol=2e-5, abs_tol=1e-12), (
                context,
                row[1],
                column,
                row[column],
                expected[column],
            )


def assert_cma_matches_oracle(rows, oracle, context):
    for row in rows[1:]:
        expected_beta, expected_se, expected_z = oracle[row[1]]
        expected_p = math.erfc(abs(float(expected_z)) / math.sqrt(2.0))
        for column, expected, tolerance in (
            (10, float(expected_beta), 2e-5),
            (11, float(expected_se), 2e-5),
            (12, expected_p, 2e-4),
        ):
            assert math.isclose(float(row[column]), expected, rel_tol=tolerance, abs_tol=1e-12), (
                context,
                row[1],
                column,
                row[column],
                expected,
            )


def check_conditional_recalculation(gcta, work):
    prefix, meta, genotypes, summary = write_two_covariate_fixture(work)
    given = Path(work) / "input" / "issue19_20_given.txt"
    given.write_text("rsB\nrsC\n", encoding="utf-8")
    top = run_gcta(
        gcta,
        work,
        "issue19_two_covariate_top",
        ["cojo", "select", "--top-snps", 2, "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    top_names, _ = selected_names(top)
    assert top_names == ["rsB", "rsC"], top_names
    selected = run_gcta(
        gcta,
        work,
        "issue20_last_rejection",
        ["cojo", "select", "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    selected_threads4 = run_gcta(
        gcta,
        work,
        "issue20_last_rejection_threads4",
        ["cojo", "select", "--bfile", prefix, "--summary-file", meta],
        threads=4,
        thread_flag="--threads",
    )
    assert_select_artifacts_byte_identical(selected, selected_threads4)
    selected_names_actual, _ = selected_names(selected)
    assert selected_names_actual == top_names, selected_names_actual
    assert Path(f"{selected}.jma.cojo").read_bytes() == Path(f"{top}.jma.cojo").read_bytes()
    assert Path(f"{selected}.ldr.cojo").read_bytes() == Path(f"{top}.ldr.cojo").read_bytes()
    log = selected.with_suffix(".log").read_text(encoding="utf-8")
    assert "1 SNPs filtered by collinearity test" in log
    selected_rows = read_table(Path(f"{selected}.cma.cojo"))
    assert "rsA" not in {row[1] for row in selected_rows[1:]}

    conditional = run_gcta(
        gcta,
        work,
        "issue19_20_conditional",
        ["cojo", "cond", given, "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    assert_cma_matches_conditional(top, conditional, "issue #19 top-SNPs")
    assert_cma_matches_conditional(selected, conditional, "issue #20 last-round rejection")
    oracle = conditional_two_covariate_oracle(genotypes, summary, ("rsB", "rsC"))
    conditional_rows = read_table(Path(f"{conditional}.cma.cojo"))
    assert_cma_matches_oracle(conditional_rows, oracle, "issue #19/#20 conditional")
    assert_cma_matches_oracle(selected_rows, oracle, "issue #20 select")


def check_equal_remaining_conditional(gcta, work):
    prefix, meta = simulate(work, "issue19_equal", causal=(0, 1), marker_count=4)
    top = run_gcta(
        gcta,
        work,
        "issue19_equal_top",
        ["cojo", "select", "--top-snps", 2, "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    top_threads4 = run_gcta(
        gcta,
        work,
        "issue19_equal_top_threads4",
        ["cojo", "select", "--top-snps", 2, "--bfile", prefix, "--summary-file", meta],
        threads=4,
        thread_flag="--threads",
    )
    assert_select_artifacts_byte_identical(top, top_threads4)
    loose = run_gcta(
        gcta,
        work,
        "issue19_equal_loose",
        ["cojo", "select", "--p-cutoff", 0.002, "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    top_names, _ = selected_names(top)
    loose_names, _ = selected_names(loose)
    assert top_names == loose_names and len(top_names) == 2, (top_names, loose_names)
    top_cma = read_table(Path(f"{top}.cma.cojo"))
    loose_cma = read_table(Path(f"{loose}.cma.cojo"))
    assert len(top_cma) == len(loose_cma) == len(top_names) + 1
    assert {row[1] for row in top_cma[1:]} == {f"rs{index}" for index in range(4)} - set(top_names)
    assert "Performing backward elimination..." in loose.with_suffix(".log").read_text(encoding="utf-8")
    assert Path(f"{top}.jma.cojo").read_bytes() == Path(f"{loose}.jma.cojo").read_bytes()
    assert Path(f"{top}.ldr.cojo").read_bytes() == Path(f"{loose}.ldr.cojo").read_bytes()

    given = Path(work) / "input" / "issue19_equal_given.txt"
    given.write_text("".join(f"{snp}\n" for snp in top_names), encoding="utf-8")
    conditional = run_gcta(
        gcta,
        work,
        "issue19_equal_conditional",
        ["cojo", "cond", given, "--bfile", prefix, "--summary-file", meta],
        thread_flag="--threads",
    )
    assert_cma_matches_conditional(top, conditional, "issue #19 equal-size top-SNPs")
    assert_cma_matches_conditional(loose, conditional, "issue #19 equal-size backward output")


def check_zero_p_selection(gcta, work):
    given = Path(work) / "input" / "issue18_given.txt"
    given.parent.mkdir(parents=True, exist_ok=True)
    given.write_text("rsS\n", encoding="utf-8")
    cases = (
        ("xy", ("rsX", "rsY", "rsS", "rsN1", "rsN2"), 1.0, True),
        ("yx", ("rsY", "rsX", "rsS", "rsN1", "rsN2"), 1.0, True),
        ("weak", ("rsX", "rsY", "rsS", "rsN1", "rsN2"), 0.6, False),
    )
    for case, order, scale, underflows in cases:
        prefix, meta, genotypes, summary = write_zero_p_fixture(work, f"issue18_{case}", order, scale)
        oracle = conditional_on_rs_s_oracle(genotypes, summary)
        assert oracle["rsY"][2] > oracle["rsX"][2] > 0, case
        oracle_pvalues = {snp: math.erfc(abs(float(oracle[snp][2])) / math.sqrt(2.0)) for snp in ("rsX", "rsY")}
        if underflows:
            assert oracle_pvalues == {"rsX": 0.0, "rsY": 0.0}, (case, oracle_pvalues)
        else:
            assert 0.0 < oracle_pvalues["rsY"] < oracle_pvalues["rsX"], (case, oracle_pvalues)

        # The pinned reference has issue #18: these reproductions are typed-only.
        output = run_gcta(
            gcta,
            work,
            f"issue18_{case}",
            ["cojo", "select", "--bfile", prefix, "--summary-file", meta],
            thread_flag="--threads",
        )
        names, _ = selected_names(output)
        assert names == ["rsY", "rsS"], (case, names)
        if case == "xy":
            output_threads4 = run_gcta(
                gcta,
                work,
                "issue18_xy_threads4",
                ["cojo", "select", "--bfile", prefix, "--summary-file", meta],
                threads=4,
                thread_flag="--threads",
            )
            assert_select_artifacts_byte_identical(output, output_threads4)

        conditional = run_gcta(
            gcta,
            work,
            f"issue18_{case}_conditional",
            ["cojo", "cond", given, "--bfile", prefix, "--summary-file", meta],
            thread_flag="--threads",
        )
        conditional_rows = read_table(Path(f"{conditional}.cma.cojo"))
        by_name = {row[1]: row for row in conditional_rows[1:]}
        for snp in ("rsX", "rsY"):
            expected_beta, expected_se, expected_z = oracle[snp]
            actual_beta = float(by_name[snp][10])
            actual_se = float(by_name[snp][11])
            actual_p = float(by_name[snp][12])
            assert math.isclose(actual_beta, float(expected_beta), rel_tol=2e-5, abs_tol=1e-12), (case, snp)
            assert math.isclose(actual_se, float(expected_se), rel_tol=2e-5, abs_tol=1e-12), (case, snp)
            assert math.isclose(abs(actual_beta / actual_se), float(expected_z), rel_tol=2e-5), (case, snp)
            assert (actual_p == 0.0) == underflows, (case, snp, actual_p)


def check_select(gcta, work):
    prefix, meta = simulate(work, "family")

    stepwise = pair(
        gcta,
        work,
        "stepwise",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-slct", "--cojo-p", 0.002],
        ["select", "--bfile", prefix, "--summary-file", meta, "--p-cutoff", 0.002],
        SELECT_ARTIFACTS,
    )
    names, rows = selected_names(stepwise)
    assert len(names) >= len(CAUSAL), names
    assert set(names) <= {f"rs{marker}" for marker in CAUSAL}, names
    log = stepwise.with_suffix(".log").read_text(encoding="utf-8")
    assert "Switched to perform a forward model selection because the significance level is too low..." in log
    assert "Performing backward elimination..." in log
    assert f"Finally, {len(names)} associated SNPs are selected." in log
    assert all(float(row[12]) < 0.002 for row in rows[1:])
    assert rows[-1][13] == "0"
    assert Path(f"{stepwise}.cma.cojo").exists()
    assert Path(f"{stepwise}.ldr.cojo").exists()

    strict = pair(
        gcta,
        work,
        "stepwise_strict",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-slct", "--cojo-p", 1e-4],
        ["select", "--bfile", prefix, "--summary-file", meta, "--p-cutoff", 1e-4],
        SELECT_ARTIFACTS,
    )
    strict_names, strict_rows = selected_names(strict)
    assert set(strict_names) <= {f"rs{marker}" for marker in CAUSAL}
    assert len(strict_names) >= 3
    strict_log = strict.with_suffix(".log").read_text(encoding="utf-8")
    assert "Switched to perform a forward model selection" not in strict_log
    assert "Performing backward elimination..." not in strict_log
    assert f"Finally, {len(strict_names)} associated SNPs are selected." in strict_log
    assert all(float(row[12]) < 1e-4 for row in strict_rows[1:])

    check_conditional_recalculation(gcta, work)
    check_zero_p_selection(gcta, work)


def check_backward(gcta, work):
    prefix, meta = simulate(work, "family")
    output = pair(
        gcta,
        work,
        "backward",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-backward", "--cojo-p", 0.002],
        ["select", "--method", "backward", "--bfile", prefix, "--summary-file", meta, "--p-cutoff", 0.002],
        JOINT_ARTIFACTS,
    )
    names, rows = selected_names(output)
    assert set(names) <= {f"rs{marker}" for marker in CAUSAL}, names
    assert len(names) >= 4
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Performing backward selection on 40 SNPs at threshold p-value = 0.002" in log
    assert "SNPs eliminated by backward selection and 0 SNPs filtered by collinearity test" not in log
    assert Path(f"{output}.cma.cojo").exists() is False


def check_forward(gcta, work):
    prefix, meta = simulate(work, "family")
    output = pair(
        gcta,
        work,
        "forward",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-forward", "--cojo-p", 0.002],
        ["select", "--method", "forward", "--bfile", prefix, "--summary-file", meta, "--p-cutoff", 0.002],
        SELECT_ARTIFACTS,
    )
    names, _ = selected_names(output)
    assert set(names) <= {f"rs{marker}" for marker in CAUSAL}
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Performing forward model selection on 40 SNPs" in log
    assert "Performing backward elimination..." in log


def check_joint_only(gcta, work):
    prefix, meta = simulate(work, "family")
    output = pair(
        gcta,
        work,
        "joint",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-joint"],
        ["joint", "--bfile", prefix, "--summary-file", meta],
        JOINT_ARTIFACTS,
        close_suffixes=(".ldr.cojo",),
    )
    names, rows = selected_names(output)
    assert len(names) == MARKER_COUNT
    assert len(rows) == MARKER_COUNT + 1
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Performing joint analysis on all the 40 SNPs ..." in log
    assert "Saving the joint analysis result of 40 SNPs" in log
    assert "Residual variance =" not in log
    assert not Path(f"{output}.cma.cojo").exists()
    ld = read_table(Path(f"{output}.ldr.cojo"))
    assert ld[0][0] == "SNP"
    assert len(ld) == MARKER_COUNT + 1
    for index in range(1, MARKER_COUNT + 1):
        assert math.isclose(float(ld[index][index]), 1.0, rel_tol=1e-6)


def check_top_snps(gcta, work):
    prefix, meta = simulate(work, "family")
    output = pair(
        gcta,
        work,
        "top",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-slct", "--cojo-top-SNPs", 2],
        ["select", "--top-snps", 2, "--bfile", prefix, "--summary-file", meta],
        SELECT_ARTIFACTS,
    )
    names, rows = selected_names(output)
    assert len(names) == 2, names
    assert set(names) <= {f"rs{marker}" for marker in CAUSAL}
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "The threshold p-value has been set to 0.5 because of the --top-snps option." in log
    assert "Finally, 2 associated SNPs are selected." in log
    assert all(float(row[12]) < 0.05 for row in rows[1:])

    check_equal_remaining_conditional(gcta, work)


def check_no_signal(gcta, work):
    prefix, meta = simulate(work, "null", causal=())
    output = pair(
        gcta,
        work,
        "null",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-slct", "--cojo-p", 1e-5],
        ["select", "--bfile", prefix, "--summary-file", meta, "--p-cutoff", 1e-5],
        SELECT_ARTIFACTS,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "No SNPs have been selected." in log
    assert not Path(f"{output}.jma.cojo").exists()
    assert not Path(f"{output}.cma.cojo").exists()


def check_conditional(gcta, work):
    prefix, meta = simulate(work, "family")
    given = Path(work) / "input" / "given.txt"
    given.write_text(f"rs{CAUSAL[0]}\nrs{CAUSAL[1]}\n", encoding="utf-8")
    output = pair(
        gcta,
        work,
        "conditional",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-cond", given],
        ["cond", given, "--bfile", prefix, "--summary-file", meta],
        COND_ARTIFACTS,
    )
    given_rows = read_table(Path(f"{output}.given.cojo"))
    assert given_rows[0] == ["Chr", "SNP", "bp", "refA", "freq", "b", "se", "p"]
    assert [row[1] for row in given_rows[1:]] == [f"rs{CAUSAL[0]}", f"rs{CAUSAL[1]}"]
    conditional_rows = read_table(Path(f"{output}.cma.cojo"))
    assert len(conditional_rows) == MARKER_COUNT - 2 + 1
    by_name = {row[1]: row for row in conditional_rows[1:]}
    assert float(by_name[f"rs{CAUSAL[2]}"][12]) < 0.01
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "(collinearity cutoff = 0.9)" in log

    all_given = Path(work) / "input" / "all_given.txt"
    all_given.write_text("".join(f"rs{marker}\n" for marker in range(MARKER_COUNT)), encoding="utf-8")
    empty_output = pair(
        gcta,
        work,
        "conditional_all",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-cond", all_given],
        ["cond", all_given, "--bfile", prefix, "--summary-file", meta],
        COND_ARTIFACTS,
    )
    assert len(read_table(Path(f"{empty_output}.cma.cojo"))) == 1
    assert len(read_table(Path(f"{empty_output}.given.cojo"))) == MARKER_COUNT + 1

    restricted = pair(
        gcta,
        work,
        "conditional_restricted",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-cond", given, "--restrict-output-pC", 0.001],
        ["cond", given, "--conditional-output-p", 0.001, "--bfile", prefix, "--summary-file", meta],
        COND_ARTIFACTS,
    )
    restricted_rows = read_table(Path(f"{restricted}.cma.cojo"))
    assert len(restricted_rows) >= 2
    for row in restricted_rows[1:]:
        assert float(row[12]) < 0.001
    restricted_log = restricted.with_suffix(".log").read_text(encoding="utf-8")
    assert "Restricting output threshold to 0.001." in restricted_log

    duplicate_prefix, duplicate_meta = simulate(work, "duplicate", duplicate=(0, 1))
    duplicate_given = Path(work) / "input" / "duplicate_given.txt"
    duplicate_given.write_text("rs0\n", encoding="utf-8")
    duplicate_output = pair(
        gcta,
        work,
        "conditional_collinear",
        ["--bfile", duplicate_prefix, "--cojo-file", duplicate_meta, "--cojo-cond", duplicate_given],
        ["cond", duplicate_given, "--bfile", duplicate_prefix, "--summary-file", duplicate_meta],
        COND_ARTIFACTS,
    )
    duplicate_rows = read_table(Path(f"{duplicate_output}.cma.cojo"))
    duplicate_by_name = {row[1]: row for row in duplicate_rows[1:]}
    # The perfectly correlated remaining SNP is skipped by the collinearity test.
    assert duplicate_by_name["rs1"][10:] == ["NA", "NA", "NA"]


def check_genomic_control(gcta, work):
    prefix, meta = simulate(work, "family")
    fixed = pair(
        gcta,
        work,
        "gc_fixed",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-joint", "--cojo-gc", 2.0],
        ["joint", "--genomic-control", 2.0, "--bfile", prefix, "--summary-file", meta],
        JOINT_ARTIFACTS,
        close_suffixes=(".ldr.cojo",),
    )
    rows = read_table(Path(f"{fixed}.jma.cojo"))
    assert "p_GC" in rows[0] and "pJ_GC" in rows[0]
    for row in rows[1:6]:
        z = float(row[5]) / float(row[6])
        expected = math.erfc(math.sqrt(z * z / 2.0 / 2.0))
        assert math.isclose(float(row[7]), expected, rel_tol=2e-4, abs_tol=1e-12)

    automatic = pair(
        gcta,
        work,
        "gc_auto",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-joint", "--cojo-gc"],
        ["joint", "--genomic-control", "auto", "--bfile", prefix, "--summary-file", meta],
        JOINT_ARTIFACTS,
        close_suffixes=(".ldr.cojo",),
    )
    auto_rows = read_table(Path(f"{automatic}.jma.cojo"))
    assert "p_GC" in auto_rows[0]
    assert all(math.isfinite(float(row[7])) for row in auto_rows[1:])
    log = automatic.with_suffix(".log").read_text(encoding="utf-8")
    assert "Genomic inflation factor calculated from" in log
    assert "p-values will be adjusted by the genomic control approach." in log


def check_sblup(gcta, work):
    prefix, meta = simulate(work, "family")
    output = pair(
        gcta,
        work,
        "sblup",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-sblup", 0.05],
        ["sblup", 0.05, "--bfile", prefix, "--summary-file", meta],
        (".sblup.cojo",),
    )
    rows = read_table(Path(f"{output}.sblup.cojo"))
    assert len(rows) == MARKER_COUNT
    assert all(len(row) == 4 for row in rows)
    assert all(math.isfinite(float(row[3])) for row in rows)

    monomorphic_prefix, monomorphic_meta = simulate(work, "monomorphic", monomorphic=0)
    expect_error(
        gcta,
        work,
        "sblup_monomorphic",
        [
            "cojo",
            "sblup",
            0.05,
            "--bfile",
            monomorphic_prefix,
            "--summary-file",
            monomorphic_meta,
            "--out",
            work / "sblup_monomorphic",
        ],
    )
    console = (work / "sblup_monomorphic.console").read_text(encoding="utf-8")
    assert "SNPs with MAF=0." in console


def check_errors(gcta, work):
    small_prefix, small_meta = simulate(work, "small", causal=(2, 5, 8), sample_count=12, marker_count=20)
    expect_error(
        gcta,
        work,
        "too_many_snps",
        ["cojo", "joint", "--bfile", small_prefix, "--summary-file", small_meta, "--out", work / "too_many_snps"],
    )
    console = (work / "too_many_snps.console").read_text(encoding="utf-8")
    assert "too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size." in console

    prefix, meta = simulate(work, "family")
    empty = Path(work) / "input" / "empty.txt"
    empty.write_text("", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "empty_given",
        ["cojo", "cond", empty, "--bfile", prefix, "--summary-file", meta, "--out", work / "empty_given"],
    )
    console = (work / "empty_given.console").read_text(encoding="utf-8")
    assert "failed to read any SNP from the file" in console

    unknown = Path(work) / "input" / "unknown.txt"
    unknown.write_text("rs_not_present\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "unknown_given",
        ["cojo", "cond", unknown, "--bfile", prefix, "--summary-file", meta, "--out", work / "unknown_given"],
    )
    console = (work / "unknown_given.console").read_text(encoding="utf-8")
    assert "none of the given SNPs can be matched to the genotype and summary data." in console


def check_output_errors(gcta, work):
    prefix, meta = simulate(work, "family")
    given = Path(work) / "input" / "given.txt"
    given.write_text(f"rs{CAUSAL[0]}\n", encoding="utf-8")
    cases = (
        ("jma_blocked", ["select"], "jma.cojo"),
        ("ldr_blocked", ["select"], "ldr.cojo"),
        ("given_blocked", ["cond", given], "given.cojo"),
        ("cma_blocked", ["cond", given], "cma.cojo"),
        ("sblup_blocked", ["sblup", 0.05], "sblup.cojo"),
    )
    for name, extra, suffix in cases:
        output = work / name / "result"
        output.parent.mkdir(parents=True, exist_ok=True)
        blocked = Path(f"{output}.{suffix}")
        blocked.mkdir(exist_ok=True)
        expect_error(
            gcta,
            work,
            name,
            ["cojo", *extra, "--bfile", prefix, "--summary-file", meta, "--out", output],
        )
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "cannot open the file" in console, console
        assert str(blocked) in console


def main():
    parser = argparse.ArgumentParser(description="GCTA COJO branch-coverage matrix")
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
    set_reference(args.reference)
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "select": check_select,
        "backward": check_backward,
        "forward": check_forward,
        "joint_only": check_joint_only,
        "top_snps": check_top_snps,
        "no_signal": check_no_signal,
        "conditional": check_conditional,
        "genomic_control": check_genomic_control,
        "sblup": check_sblup,
        "errors": check_errors,
        "output_errors": check_output_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed COJO branch matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
