#!/usr/bin/env python3

"""mtCOJO regression on the typed `mtcojo` command.

`gcta64 mtcojo <trait-list>` carries the external and internal bxy, beta
HEIDI, clumping, QC and compressed-LD-score surface; the conditional tables,
intercept/genetic-correlation matrices and bad-SNP side effects keep their
independent formulas. Missing LD directories and missing bxy files fail the
typed option validation (exit 2, no log); malformed file contents keep the
workflow diagnostics at runtime.
"""

import argparse
import gzip
import math
import os
import platform
import subprocess
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink

SAMPLE_COUNT = 16
MARKER_COUNT = 12
LD_SCORES = (1, 2, 4, 7, 11, 16)
BXY = 0.4


def orthogonal_markers(sample_count=SAMPLE_COUNT, marker_count=MARKER_COUNT):
    matrix = [[1]]
    while len(matrix) < sample_count:
        size = len(matrix)
        matrix = [matrix[row] + matrix[row] for row in range(size)] + [
            matrix[row] + [-value for value in matrix[row]] for row in range(size)
        ]
    return [
        [0 if matrix[sample][marker] < 0 else 2 for sample in range(sample_count)]
        for marker in range(1, marker_count + 1)
    ]


def summary_statistics(trait):
    statistics = []
    for index in range(MARKER_COUNT):
        pair = index // 2
        ld_score = LD_SCORES[pair]
        z_magnitude = 6.0 if pair == 0 else math.sqrt(1.0 + (0.08 if trait == "Y" else 0.1) * ld_score)
        z_value = z_magnitude if trait == "Y" or index % 2 == 0 else -z_magnitude
        se = 0.04 + 0.001 * index if trait == "Y" else 0.05 + 0.002 * index
        beta = z_value * se
        p_value = math.erfc(abs(z_value) / math.sqrt(2.0))
        statistics.append({"b": beta, "se": se, "p": p_value, "z": z_value})
    return statistics


def write_statistics(path, statistics):
    Path(path).write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G 0.5 {stat['b']} {stat['se']} {stat['p']} 1000\n" for index, stat in enumerate(statistics)
        ),
        encoding="utf-8",
    )


def write_summary(path, trait):
    write_statistics(path, summary_statistics(trait))


def write_ld_scores(work_dir, scores=LD_SCORES, marker_count=MARKER_COUNT):
    reference = Path(work_dir) / "reference_ld"
    weights = Path(work_dir) / "regression_weights"
    for directory in (reference, weights):
        directory.mkdir(parents=True, exist_ok=True)
        for chromosome in range(1, 23):
            (directory / f"{chromosome}.l2.M_5_50").write_text("100\n", encoding="utf-8")
            weighted = directory == weights
            lines = ["CHR SNP BP CM MAF L2" if weighted else "CHR SNP BP L2"]
            if chromosome == 1:
                for index in range(marker_count):
                    ld_score = scores[index // 2]
                    if weighted:
                        lines.append(f"1 rs{index} {1000 + index} 0 0.5 {1.0 + 0.1 * ld_score}")
                    else:
                        lines.append(f"1 rs{index} {1000 + index} {ld_score}")
            (directory / f"{chromosome}.l2.ldscore").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return reference, weights


def make_fixture(work_dir):
    work_dir = Path(work_dir)
    prefix = work_dir / "input" / "reference"
    write_plink(prefix, orthogonal_markers())
    target = work_dir / "target.ma"
    covariate = work_dir / "covariate.ma"
    write_summary(target, "Y")
    write_summary(covariate, "X")
    trait_list = work_dir / "traits.txt"
    trait_list.write_text(f"Y {target}\nX {covariate}\n", encoding="utf-8")
    bxy = work_dir / "bxy.txt"
    bxy.write_text(f"X {BXY}\n", encoding="utf-8")
    reference, weights = write_ld_scores(work_dir)
    return prefix, trait_list, bxy, reference, weights


def mtcojo_arguments(prefix, trait_list, bxy, reference, weights):
    arguments = [
        "mtcojo",
        trait_list,
        "--bfile",
        prefix,
        "--ref-ld-chr",
        reference,
        "--w-ld-chr",
        weights,
    ]
    if bxy is not None:
        arguments.extend(("--bxy-file", bxy))
    return arguments


def read_log_matrix(output, label, size):
    lines = Path(f"{output}.log").read_text(encoding="utf-8").splitlines()
    start = lines.index(label)
    values = [[float(value) for value in line.split()] for line in lines[start + 1 : start + size + 1]]
    assert len(values) == size and all(len(row) == size for row in values)
    return values


def check_zero_cross_intercept(output):
    values = read_log_matrix(output, "Intercept:", 2)
    assert values[0][0] == 1.0 and values[1][1] == 1.0
    if platform.system() == "Darwin":
        # Accelerate's accumulation order can leave round-off in the
        # cross-covariate intercepts that are exactly zero with MKL.
        assert abs(values[0][1]) <= 1e-12 and abs(values[1][0]) <= 1e-12
    else:
        assert values[0][1] == 0.0 and values[1][0] == 0.0


def assert_matrix_close(actual, expected):
    assert len(actual) == len(expected)
    for actual_row, expected_row in zip(actual, expected, strict=False):
        assert len(actual_row) == len(expected_row)
        for observed, reference in zip(actual_row, expected_row, strict=False):
            assert math.isclose(observed, reference, rel_tol=2e-5, abs_tol=1e-6)


def compress_summary(source, destination, flip_index=None):
    lines = Path(source).read_text(encoding="utf-8").splitlines()
    if flip_index is not None:
        fields = lines[flip_index + 1].split()
        fields[1], fields[2] = fields[2], fields[1]
        fields[3] = str(1.0 - float(fields[3]))
        fields[4] = str(-float(fields[4]))
        lines[flip_index + 1] = " ".join(fields)
    with gzip.open(destination, "wt", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")


def run_output(gcta, work_dir, threads, compressed_flip=False, compressed_ld=False):
    prefix, trait_list, bxy, reference, weights = make_fixture(work_dir)
    if compressed_flip:
        target = Path(trait_list.read_text(encoding="utf-8").splitlines()[0].split()[1])
        covariate = Path(trait_list.read_text(encoding="utf-8").splitlines()[1].split()[1])
        target_gz = target.with_suffix(".ma.gz")
        covariate_gz = covariate.with_suffix(".ma.gz")
        compress_summary(target, target_gz)
        compress_summary(covariate, covariate_gz, flip_index=4)
        trait_list.write_text(f"Y {target_gz}\nX {covariate_gz}\n", encoding="utf-8")
    if compressed_ld:
        for directory in (reference, weights):
            for source in directory.glob("*.l2.ldscore"):
                compress_summary(source, Path(f"{source}.gz"))
                source.unlink()
    output = run_gcta(
        gcta,
        work_dir,
        "mtcojo",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        threads=threads,
    )
    check_zero_cross_intercept(output)
    result = Path(f"{output}.mtcojo.cma")
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    rows = read_table(result)
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bC_se", "bC_pval"]
    assert len(rows) == MARKER_COUNT + 1
    target = summary_statistics("Y")
    covariate = summary_statistics("X")
    for index, row in enumerate(rows[1:]):
        assert row[:2] == [f"rs{index}", "A"]
        assert row[2:4] == ["G", "0.5"]
        assert math.isclose(float(row[4]), target[index]["b"], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[5]), target[index]["se"], rel_tol=2e-5, abs_tol=1e-6)
        expected_b = target[index]["b"] - BXY * covariate[index]["b"]
        expected_se = math.sqrt(target[index]["se"] ** 2 + BXY**2 * covariate[index]["se"] ** 2)
        expected_p = math.erfc(abs(expected_b / expected_se) / math.sqrt(2.0))
        assert math.isclose(float(row[8]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[9]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[10]), expected_p, rel_tol=2e-5, abs_tol=1e-100)
    return result


INTERNAL_COUNT = 40
INTERNAL_LD_SCORES = tuple(1 + (index * 7 % 20) for index in range(INTERNAL_COUNT // 2))


def internal_statistics(trait):
    statistics = []
    for index in range(INTERNAL_COUNT):
        ld_score = INTERNAL_LD_SCORES[index // 2]
        z_magnitude = 5.5 if index < 10 else math.sqrt(1.0 + (0.08 if trait == "Y" else 0.1) * ld_score)
        z_value = z_magnitude if trait == "Y" or index % 2 == 0 else -z_magnitude
        se = 0.04 + 0.001 * (index % 12) if trait == "Y" else 0.05 + 0.002 * (index % 12)
        beta = z_value * se
        statistics.append({"b": beta, "se": se, "p": math.erfc(abs(z_value) / math.sqrt(2.0)), "z": z_value})
    return statistics


def write_internal_summary(path, trait):
    write_statistics(path, internal_statistics(trait))


def expected_gsmr(outcome, exposure, indices):
    indices = list(indices)
    ratios = [outcome[index]["b"] / exposure[index]["b"] for index in indices]
    ordered = sorted(ratios)
    middle = len(ordered) // 2
    median = ordered[middle] if len(ordered) % 2 else (ordered[middle - 1] + ordered[middle]) / 2.0
    variances = [
        (outcome[index]["se"] / exposure[index]["b"]) ** 2
        + median**2 * (exposure[index]["se"] / exposure[index]["b"]) ** 2
        + 1e-6
        for index in indices
    ]
    precision = sum(1.0 / variance for variance in variances)
    estimate = sum(ratio / variance for ratio, variance in zip(ratios, variances, strict=False)) / precision
    return estimate, math.sqrt(1.0 / precision)


def expected_internal_bxy():
    return expected_gsmr(internal_statistics("Y"), internal_statistics("X"), range(10))[0]


def make_internal_fixture(work_dir, target_statistics=None, covariate_statistics=None, markers=None):
    work_dir = Path(work_dir)
    prefix = work_dir / "input" / "reference"
    write_plink(prefix, orthogonal_markers(64, INTERNAL_COUNT) if markers is None else markers)
    target = work_dir / "target.ma"
    covariate = work_dir / "covariate.ma"
    if target_statistics is None:
        write_internal_summary(target, "Y")
    else:
        write_statistics(target, target_statistics)
    if covariate_statistics is None:
        write_internal_summary(covariate, "X")
    else:
        write_statistics(covariate, covariate_statistics)
    trait_list = work_dir / "traits.txt"
    trait_list.write_text(f"Y {target}\nX {covariate}\n", encoding="utf-8")
    reference, weights = write_ld_scores(work_dir, INTERNAL_LD_SCORES, INTERNAL_COUNT)
    return prefix, trait_list, reference, weights


def internal_mtcojo_arguments(prefix, trait_list, reference, weights):
    return [
        "mtcojo",
        trait_list,
        "--bfile",
        prefix,
        "--ref-ld-chr",
        reference,
        "--w-ld-chr",
        weights,
    ]


def run_internal_bxy(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    prefix, trait_list, reference, weights = make_internal_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "internal",
        internal_mtcojo_arguments(prefix, trait_list, reference, weights) + ["--heidi-thresh", 0],
        threads=threads,
    )
    check_zero_cross_intercept(output)
    result = Path(f"{output}.mtcojo.cma")
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    rows = read_table(result)
    assert len(rows) == INTERNAL_COUNT + 1
    expected_bxy = expected_internal_bxy()
    target_stats = internal_statistics("Y")
    covariate_stats = internal_statistics("X")
    for index, row in enumerate(rows[1:]):
        expected_b = target_stats[index]["b"] - expected_bxy * covariate_stats[index]["b"]
        expected_se = math.sqrt(target_stats[index]["se"] ** 2 + expected_bxy**2 * covariate_stats[index]["se"] ** 2)
        expected_p = math.erfc(abs(expected_b / expected_se) / math.sqrt(2.0))
        assert math.isclose(float(row[8]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[9]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[10]), expected_p, rel_tol=2e-5, abs_tol=1e-100)
    return result


def internal_ld_statistics(ld_coefficient, se_start, se_step, se_period):
    statistics = []
    for index in range(INTERNAL_COUNT):
        z_value = math.sqrt(1.0 + ld_coefficient * INTERNAL_LD_SCORES[index // 2])
        se = se_start + se_step * (index % se_period)
        statistics.append(
            {
                "b": z_value * se,
                "se": se,
                "p": math.erfc(abs(z_value) / math.sqrt(2.0)),
                "z": z_value,
            }
        )
    return statistics


def assert_single_covar_output(result, target, covariate, bxy, indices=None, cross_intercept=0.0):
    if indices is None:
        indices = range(len(target))
    indices = list(indices)
    rows = read_table(result)
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bC_se", "bC_pval"]
    assert len(rows) == len(indices) + 1
    for row, index in zip(rows[1:], indices, strict=False):
        assert len(row) == 11
        assert row[:4] == [f"rs{index}", "A", "G", "0.5"]
        assert math.isclose(float(row[4]), target[index]["b"], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[5]), target[index]["se"], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[6]), target[index]["p"], rel_tol=2e-5, abs_tol=1e-100)
        assert row[7] == "1000"
        expected_b = target[index]["b"] - bxy * covariate[index]["b"]
        expected_se = math.sqrt(
            target[index]["se"] ** 2
            + bxy**2 * covariate[index]["se"] ** 2
            - 2.0 * bxy * cross_intercept * covariate[index]["se"] * target[index]["se"]
        )
        expected_p = math.erfc(abs(expected_b / expected_se) / math.sqrt(2.0))
        assert math.isclose(float(row[8]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[9]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[10]), expected_p, rel_tol=2e-5, abs_tol=1e-100)


def read_finite_bxy(output):
    lines = Path(f"{output}.log").read_text(encoding="utf-8").splitlines()
    for line in lines:
        fields = line.split()
        if len(fields) == 3 and fields[0] == "bxy":
            values = [float(fields[1]), float(fields[2])]
            if all(math.isfinite(value) for value in values):
                return values
    raise AssertionError(f"No finite bxy estimate in {output}.log")


def run_beta_heidi_global(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    target = internal_ld_statistics(0.01, 0.04, 0.001, 12)
    covariate = internal_statistics("X")
    prefix, trait_list, reference, weights = make_internal_fixture(work_dir, target_statistics=target)
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + [
        "--gsmr2-beta",
        "--snp-min",
        "5",
        "--heidi-thresh",
        "0",
        "0.3",
    ]
    output = run_gcta(gcta, work_dir, "mtcojo", arguments, threads=threads)
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    for message in (
        "10 of 10 SNPs remain eligible for focal-SNP selection",
        "8 of 10 focal-SNP candidates remain after restricting bxy",
        "1 pleiotropic SNPs are filtered by HEIDI-outlier analysis.",
        "9 index SNPs are retained after HEIDI-outlier analysis.",
    ):
        assert message in log
    assert Path(f"{output}.pleio_snps").read_text(encoding="utf-8") == "X Y rs4\n"
    check_zero_cross_intercept(output)
    retained = [index for index in range(10) if index != 4]
    expected_bxy, expected_se = expected_gsmr(target, covariate, retained)
    observed_bxy, observed_se = read_finite_bxy(output)
    assert math.isclose(observed_bxy, expected_bxy, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(observed_se, expected_se, rel_tol=2e-5, abs_tol=1e-6)
    result = Path(f"{output}.mtcojo.cma")
    assert_single_covar_output(result, target, covariate, expected_bxy)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def read_fallback_bxy(output):
    """The rg-based estimate logged right after the GSMR shortfall warning."""
    lines = Path(f"{output}.log").read_text(encoding="utf-8").splitlines()
    line = lines[lines.index("bxy is estimated from rg.") + 1]
    fields = line.split()
    assert len(fields) == 3 and fields[0] == "bxy", line
    value = float(fields[1])
    assert math.isfinite(value), line
    return value


def run_beta_heidi_shortfall(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    prefix, trait_list, reference, weights = make_internal_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "mtcojo",
        internal_mtcojo_arguments(prefix, trait_list, reference, weights) + ["--gsmr2-beta"],
        threads=threads,
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Not enough SNPs to perform GSMR analysis. At least 10 SNPs are required." in log
    assert "bxy is estimated from rg." in log
    assert "bxy nan nan" not in log
    # The rg-based estimate used to be overwritten by the NaN GSMR result, so
    # every conditional column came out NaN.
    observed_bxy = read_fallback_bxy(output)
    result = Path(f"{output}.mtcojo.cma")
    assert_single_covar_output(result, internal_statistics("Y"), internal_statistics("X"), observed_bxy)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def run_multi_covar_external_bxy(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    target = internal_ld_statistics(0.02, 0.04, 0.001, 12)
    covariate1 = internal_statistics("X")
    covariate2 = internal_ld_statistics(0.01, 0.045, 0.0015, 10)
    prefix, trait_list, reference, weights = make_internal_fixture(work_dir, target_statistics=target)
    covariate2_path = work_dir / "covariate2.ma"
    write_statistics(covariate2_path, covariate2)
    target_path = work_dir / "target.ma"
    covariate1_path = work_dir / "covariate.ma"
    trait_list.write_text(
        f"Y {target_path}\nX1 {covariate1_path}\nX2 {covariate2_path}\n",
        encoding="utf-8",
    )
    bxy = work_dir / "bxy.txt"
    bxy.write_text("X1 0.4\nX2 -0.2\n", encoding="utf-8")
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + ["--bxy-file", bxy]
    output = run_gcta(gcta, work_dir, "mtcojo", arguments, threads=threads)
    intercept = read_log_matrix(output, "Intercept:", 3)
    genetic_correlation = read_log_matrix(output, "rg:", 3)
    assert_matrix_close(intercept, [[1.0, 0.0, 1.00052], [0.0, 1.0, 0.0], [1.00052, 0.0, 1.0]])
    assert_matrix_close(
        genetic_correlation,
        [[0.044, 0.0, 1.04736], [0.0, 3.29529, 0.0], [1.04736, 0.0, 0.022]],
    )
    result = Path(f"{output}.mtcojo.cma")
    rows = read_table(result)
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bC_se", "bC_pval"]
    assert len(rows) == INTERNAL_COUNT + 1
    for index, row in enumerate(rows[1:]):
        assert len(row) == 11
        assert row[:4] == [f"rs{index}", "A", "G", "0.5"]
        assert math.isclose(float(row[4]), target[index]["b"], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[5]), target[index]["se"], rel_tol=2e-5, abs_tol=1e-6)
        expected_b = target[index]["b"] - 0.4 * covariate1[index]["b"] + 0.2 * covariate2[index]["b"]
        covariance = -0.2 * intercept[0][2] * covariate2[index]["se"] * target[index]["se"]
        expected_se = math.sqrt(
            target[index]["se"] ** 2
            + 0.4**2 * covariate1[index]["se"] ** 2
            + 0.2**2 * covariate2[index]["se"] ** 2
            - 2.0 * covariance
        )
        expected_p = math.erfc(abs(expected_b / expected_se) / math.sqrt(2.0))
        assert math.isclose(float(row[8]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[9]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[10]), expected_p, rel_tol=2e-5, abs_tol=1e-100)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def run_qc_badsnps(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    prefix, trait_list, bxy, reference, weights = make_fixture(work_dir)
    target_path = work_dir / "target.ma"
    covariate_path = work_dir / "covariate.ma"
    target_lines = target_path.read_text(encoding="utf-8").splitlines()
    fields = target_lines[10].split()
    fields[4] = "NA"
    target_lines[10] = " ".join(fields)
    fields = target_lines[12].split()
    fields[1], fields[2] = "C", "T"
    target_lines[12] = " ".join(fields)
    target_path.write_text("\n".join(target_lines) + "\n", encoding="utf-8")
    covariate_lines = covariate_path.read_text(encoding="utf-8").splitlines()
    fields = covariate_lines[11].split()
    fields[5] = "1e-9"
    covariate_lines[11] = " ".join(fields)
    covariate_path.write_text("\n".join(covariate_lines) + "\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work_dir,
        "mtcojo",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        threads=threads,
    )
    assert Path(f"{output}.badsnps").read_text(encoding="utf-8") == "rs9\nrs10\nrs11\n"
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "3 SNPs have missing value or mismatched alleles." in log
    cross_intercept = read_log_matrix(output, "Intercept:", 2)[0][1]
    result = Path(f"{output}.mtcojo.cma")
    assert_single_covar_output(
        result,
        summary_statistics("Y"),
        summary_statistics("X"),
        BXY,
        indices=range(9),
        cross_intercept=cross_intercept,
    )
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def run_reference_index_zero(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    prefix, trait_list, bxy, reference, weights = make_fixture(work_dir)
    bim_path = Path(f"{prefix}.bim")
    bim_lines = bim_path.read_text(encoding="utf-8").splitlines()
    fields = bim_lines[0].split()
    fields[4], fields[5] = fields[5], fields[4]
    bim_lines[0] = " ".join(fields)
    bim_path.write_text("\n".join(bim_lines) + "\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work_dir,
        "mtcojo",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        threads=threads,
    )
    check_zero_cross_intercept(output)
    assert not Path(f"{output}.badsnps").exists()
    result = Path(f"{output}.mtcojo.cma")
    rows = read_table(result)
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bC_se", "bC_pval"]
    assert len(rows) == MARKER_COUNT + 1
    target = summary_statistics("Y")
    covariate = summary_statistics("X")
    row = rows[1]
    assert row[:2] == ["rs0", "G"]
    assert row[2:4] == ["A", "0.5"]
    assert math.isclose(float(row[4]), -target[0]["b"], rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(row[5]), target[0]["se"], rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(row[6]), target[0]["p"], rel_tol=2e-5, abs_tol=1e-100)
    expected_b = -(target[0]["b"] - BXY * covariate[0]["b"])
    expected_se = math.sqrt(target[0]["se"] ** 2 + BXY**2 * covariate[0]["se"] ** 2)
    expected_p = math.erfc(abs(expected_b / expected_se) / math.sqrt(2.0))
    assert math.isclose(float(row[8]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(row[9]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(row[10]), expected_p, rel_tol=2e-5, abs_tol=1e-100)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def run_clump_ld_prune(gcta, work_dir, threads):
    work_dir = Path(work_dir)
    markers = orthogonal_markers(64, INTERNAL_COUNT)
    markers[4] = markers[3].copy()
    prefix, trait_list, reference, weights = make_internal_fixture(work_dir, markers=markers)
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + [
        "--clump-kb",
        "0",
        "--snp-min",
        "9",
        "--heidi-thresh",
        "0",
    ]
    output = run_gcta(gcta, work_dir, "mtcojo", arguments, threads=threads)
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "9 index SNPs are obtained from the clumping analysis" in log
    assert "9 index SNPs are retained after HEIDI-outlier analysis." in log
    check_zero_cross_intercept(output)
    target = internal_statistics("Y")
    covariate = internal_statistics("X")
    retained = [index for index in range(10) if index != 3]
    expected_bxy, expected_se = expected_gsmr(target, covariate, retained)
    observed_bxy, observed_se = read_finite_bxy(output)
    assert math.isclose(observed_bxy, expected_bxy, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(observed_se, expected_se, rel_tol=2e-5, abs_tol=1e-6)
    result = Path(f"{output}.mtcojo.cma")
    assert_single_covar_output(result, target, covariate, expected_bxy)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    return result


def run_gcta_failure(gcta, work_dir, name, arguments):
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    output = work_dir / name
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [
        str(Path(gcta).resolve()),
        *(str(argument.resolve() if isinstance(argument, Path) else argument) for argument in arguments),
        "--out",
        str(output),
        "--threads",
        "1",
    ]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode != 0, f"GCTA unexpectedly succeeded: {' '.join(command)}\n{result.stdout}"
    return output, result.stdout


def expect_missing_ld(gcta, work_dir):
    work_dir = Path(work_dir)
    prefix, trait_list, bxy, _, _ = make_fixture(work_dir)
    # Missing LD directories fail the typed ExistingDirectory validation
    # before the log opens: exit 2 without a log.
    arguments = mtcojo_arguments(
        prefix,
        trait_list,
        bxy,
        work_dir / "absent_reference",
        work_dir / "absent_weights",
    )
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [str(Path(gcta).resolve()), *map(str, arguments), "--out", str(work_dir / "missing_ld")]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work_dir / "missing_ld.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"missing_ld: expected usage rejection exit 2, got {result.returncode}"
    assert not (work_dir / "missing_ld.log").exists(), "missing_ld: usage rejection created a log file"
    assert "Accepted options:" not in result.stdout


def expect_freq_overflow(gcta, work_dir):
    work_dir = Path(work_dir)
    prefix, trait_list, bxy, reference, weights = make_fixture(work_dir)
    for path in (work_dir / "target.ma", work_dir / "covariate.ma"):
        lines = path.read_text(encoding="utf-8").splitlines()
        fields = lines[1].split()
        fields[3] = "0.9"
        lines[1] = " ".join(fields)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    output, console = run_gcta_failure(
        gcta,
        work_dir,
        "mtcojo",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
    )
    assert "1 SNP(s) have large difference of allele frequency" in console
    assert "there are too many SNPs that have large difference in allele frequency" in console
    assert Path(f"{output}.freq.badsnps").read_text(encoding="utf-8") == "rs0\n"
    assert not Path(f"{output}.mtcojo.cma").exists()


def main():
    parser = argparse.ArgumentParser(description="GCTA mtCOJO regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument(
        "--scenario",
        required=True,
        choices=(
            "output",
            "compressed_flip",
            "internal_bxy",
            "missing_ld",
            "beta_heidi_global",
            "beta_heidi_shortfall",
            "multi_covar_external_bxy",
            "compressed_ld",
            "qc_badsnps",
            "reference_index_zero",
            "freq_overflow_error",
            "clump_ld_prune",
        ),
    )
    args = parser.parse_args()
    if args.scenario == "missing_ld":
        expect_missing_ld(args.gcta, args.work)
    elif args.scenario == "freq_overflow_error":
        expect_freq_overflow(args.gcta, args.work)
    elif args.scenario == "compressed_ld":
        plain = run_output(args.gcta, Path(args.work) / "plain", 1)
        single = run_output(args.gcta, Path(args.work) / "single", 1, compressed_ld=True)
        multi = run_output(args.gcta, Path(args.work) / "multi", 4, compressed_ld=True)
        assert_tables_close(plain, single)
        assert_tables_close(single, multi)
        for result in (single, multi):
            assert not (result.parent / "mtcojo.freq.badsnps").exists()
            assert not (result.parent / "mtcojo.mono.badsnps").exists()
    elif args.scenario in ("output", "compressed_flip"):
        single = run_output(args.gcta, Path(args.work) / "single", 1, args.scenario == "compressed_flip")
        multi = run_output(args.gcta, Path(args.work) / "multi", 4, args.scenario == "compressed_flip")
        assert_tables_close(single, multi)
    else:
        runners = {
            "internal_bxy": run_internal_bxy,
            "beta_heidi_global": run_beta_heidi_global,
            "beta_heidi_shortfall": run_beta_heidi_shortfall,
            "multi_covar_external_bxy": run_multi_covar_external_bxy,
            "qc_badsnps": run_qc_badsnps,
            "reference_index_zero": run_reference_index_zero,
            "clump_ld_prune": run_clump_ld_prune,
        }
        single = runners[args.scenario](args.gcta, Path(args.work) / "single", 1)
        multi = runners[args.scenario](args.gcta, Path(args.work) / "multi", 4)
        assert_tables_close(single, multi)
    print(f"Passed mtCOJO regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
