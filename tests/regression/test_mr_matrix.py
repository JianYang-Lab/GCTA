#!/usr/bin/env python3

"""GSMR/mtCOJO option, direction and QC matrix.

Adds reverse-direction GSMR, GSMR quality-control removals, mtCOJO monomorphic
and restored-trait SNPs, malformed external LD-score files and short LD-score
regression inputs.  The focused MR suites cover the standard forward runs.
"""

import argparse
import gzip
import math
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error
from test_gsmr import expected_result
from test_gsmr import make_fixture as make_gsmr_fixture
from test_mtcojo import internal_mtcojo_arguments, make_internal_fixture, mtcojo_arguments, orthogonal_markers
from test_mtcojo import make_fixture as make_mtcojo_fixture

SCENARIOS = (
    "gsmr_options_errors",
    "gsmr_reverse",
    "gsmr_qc",
    "gsmr_effect_multi",
    "gsmr_short_instruments",
    "gsmr_reverse_heidi",
    "mtcojo_qc",
    "mtcojo_ld_errors",
    "mtcojo_short_ldsc",
    "mtcojo_gsmr_short",
    "mtcojo_freq_qc",
)


def expect_failure(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, name, [*arguments, "--out", work / name])
    console = (work / f"{name}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"


def scenario_gsmr_options_errors(gcta, work):
    work = Path(work)
    prefix, exposures, outcomes = make_gsmr_fixture(work)
    base = ["--bfile", prefix, "--gsmr-file", exposures, outcomes, "--gsmr-snp-min", "5"]
    cases = (
        (
            "missing_ref",
            ["--w-ld-chr", work / "weights"],
            "--w-ld-chr, please specify the directory of the LD scores for the regression weights.",
        ),
        (
            "missing_w",
            ["--ref-ld-chr", work / "reference"],
            "--ref-ld-chr, please specify the directory of the LD score files.",
        ),
        (
            "bad_freq",
            ["--diff-freq", "1.5"],
            "--diff-freq, Invalid threshold used to check allele frequency difference.",
        ),
        ("bad_gwas", ["--gwas-thresh", "-0.5"], "--gwas-thresh, Invalid GWAS p-value threshold."),
        ("many_heidi", ["--heidi-thresh", "0.1", "0.2", "0.3"], "--heidi-thresh, please specify p-value threshold(s)"),
        (
            "bad_heidi",
            ["--heidi-thresh", "-0.1"],
            "--heidi-thresh, Invalid p-value threshold for single-SNP-based HEIDI-outlier test.",
        ),
        (
            "bad_heidi_global",
            ["--heidi-thresh", "0.1", "2"],
            "--heidi-thresh, Invalid p-value threshold for multi-SNP-based HEIDI-outlier test.",
        ),
        ("bad_fdr", ["--gsmr-ld-fdr", "2"], "--gsmr-ld-fdr, Invalid FDR threshold for LD correlation matrix."),
        ("bad_clump_kb", ["--clump-kb", "-1"], "--clump-kb, Invalid window size for the clumping analysis."),
        ("bad_clump_r2", ["--clump-r2", "2"], "--clump-r2, Invalid LD r2 threshold for the clumping analysis."),
        (
            "bad_direction",
            ["--gsmr-direction", "3"],
            "--gsmr-direction should be 0 (forward-GSMR), 1 (reverse-GSMR) or 2 (bi-GSMR).",
        ),
        (
            "bad_so",
            ["--gsmr-so", "2"],
            "--gsmr-so should be 0 (LD score regression) or 1 (correlation of SNP effects).",
        ),
        ("obsolete_alg", ["--gsmr-alg", "1"], "--gsmr-alg has been superseded by --gsmr-direction."),
        ("obsolete_heidi", ["--heidi-snp", "1"], "--heidi-snp is discontinued. Please use --gsmr-snp-min"),
        ("obsolete_clump", ["--clump-p1", "0.01"], "--clump-p1 is discontinued. Please use --gwas-thresh"),
    )
    for name, extra, diagnostic in cases:
        expect_failure(gcta, work, name, [*base, *extra], diagnostic)

    expect_failure(
        gcta,
        work,
        "one_file",
        ["--bfile", prefix, "--gsmr-file", exposures],
        "--gsmr-file, please specify the GWAS summary data for the exposure(s) and the outcome(s).",
    )


def scenario_gsmr_reverse(gcta, work):
    work = Path(work)
    prefix, exposures, outcomes = make_gsmr_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "reverse",
        [
            "--bfile",
            prefix,
            "--gsmr-file",
            exposures,
            outcomes,
            "--gsmr-direction",
            1,
            "--gsmr-snp-min",
            5,
            "--heidi-thresh",
            0,
        ],
    )
    rows = read_table(f"{output}.gsmr")
    assert rows[0] == ["Exposure", "Outcome", "bxy", "se", "p", "nsnp"]
    assert len(rows) == 2
    assert rows[1][:2] == ["OUT", "EXP"]
    expected_b, expected_se, expected_p = expected_result(reverse=True)
    assert math.isclose(float(rows[1][2]), expected_b, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(rows[1][3]), expected_se, rel_tol=2e-5, abs_tol=1e-6)
    assert math.isclose(float(rows[1][4]), expected_p, rel_tol=2e-5, abs_tol=1e-100)


def qc_fixture(work):
    work = Path(work)
    sample_count = 64
    marker_count = 40
    markers = orthogonal_markers(sample_count, marker_count)
    markers[7] = [0] * sample_count
    prefix = work / "input" / "reference"
    write_plink(prefix, markers)
    exposure = work / "exposure.ma"
    outcome = work / "outcome.ma"
    exposure_rows = []
    outcome_rows = []
    for index in range(marker_count):
        exposure_b = 0.2 + 0.005 * index
        exposure_se = 0.02
        outcome_b = 1.5 * exposure_b
        outcome_se = 0.03
        exposure_p = math.erfc(abs(exposure_b / exposure_se) / math.sqrt(2.0))
        outcome_p = math.erfc(abs(outcome_b / outcome_se) / math.sqrt(2.0))
        observed = [value for value in markers[index] if value is not None]
        frequency = sum(observed) / (2.0 * len(observed))
        exposure_rows.append((index, frequency, exposure_b, exposure_se, exposure_p))
        outcome_rows.append((index, frequency, outcome_b, outcome_se, outcome_p))
    # Allele mismatch, a frequency discrepancy and a monomorphic reference SNP.
    exposure_rows[3] = (3, exposure_rows[3][1], 0.2, 0.02, 1e-8)
    exposure_lines = ["SNP A1 A2 freq b se p N"]
    for index, frequency, beta, se, p_value in exposure_rows:
        allele1, allele2 = ("C", "T") if index == 3 else ("A", "G")
        if index == 11:
            frequency = 1.0
        exposure_lines.append(f"rs{index} {allele1} {allele2} {frequency} {beta} {se} {p_value} 1000")
    exposure.write_text("\n".join(exposure_lines) + "\n", encoding="utf-8")
    outcome.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {frequency} {beta} {se} {p_value} 1000\n"
            for index, frequency, beta, se, p_value in outcome_rows
        ),
        encoding="utf-8",
    )
    exposures = work / "exposures.txt"
    outcomes = work / "outcomes.txt"
    exposures.write_text(f"EXP {exposure}\n", encoding="utf-8")
    outcomes.write_text(f"OUT {outcome}\n", encoding="utf-8")
    return prefix, exposures, outcomes, markers


def scenario_gsmr_qc(gcta, work):
    work = Path(work)
    prefix, exposures, outcomes, markers = qc_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "qc",
        [
            "--bfile",
            prefix,
            "--gsmr-file",
            exposures,
            outcomes,
            "--gsmr-snp-min",
            5,
            "--heidi-thresh",
            0,
        ],
        timeout=300,
    )
    rows = read_table(f"{output}.gsmr")
    assert len(rows) == 2
    assert rows[1][5] == str(len(markers) - 3)
    assert Path(f"{output}.badsnps").read_text(encoding="utf-8") == "rs3\n"
    assert Path(f"{output}.freq.badsnps").read_text(encoding="utf-8") == "rs11\n"
    assert Path(f"{output}.mono.badsnps").read_text(encoding="utf-8") == "rs7\n"
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "SNP(s) have large difference of allele frequency" in console
    assert "monomorphic SNP(s) have been saved" in console


def scenario_mtcojo_qc(gcta, work):
    work = Path(work)
    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work)
    markers = [
        [0, 1, 2, 0, 1, 2, 1, 0],
        [2, 1, 0, 2, 1, 0, 2, 1],
        [1, 0, 2, 1, 0, 2, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 0],
        [0, 2, 1, 0, 2, 1, 0, 2],
        [1, 1, 1, 1, 1, 1, 1, 1],
        [0, 1, 2, 0, 1, 2, 1, 0],
        [2, 1, 0, 2, 1, 0, 2, 1],
        [1, 0, 2, 1, 0, 2, 1, 0],
        [0, 2, 1, 0, 2, 1, 0, 2],
        [1, 1, 1, 1, 1, 1, 1, 1],
        [0, 1, 2, 0, 1, 2, 1, 0],
    ]
    write_plink(prefix, markers, [1] * len(markers))
    target = Path(trait_list.read_text(encoding="utf-8").splitlines()[0].split()[1])
    lines = target.read_text(encoding="utf-8").splitlines()
    fields = lines[6].split()
    fields[4] = "NA"
    lines[6] = " ".join(fields)
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "mtcojo",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        timeout=300,
    )
    assert Path(f"{output}.badsnps").read_text(encoding="utf-8") == "rs5\n"
    rows = read_table(f"{output}.mtcojo.cma")
    retained = [row[0] for row in rows[1:]]
    assert "rs5" not in retained
    assert len(retained) == len(markers) - 1


def write_malformed_chromosome(directory, chromosome, gz=False):
    directory = Path(directory)
    for suffix in (".l2.ldscore", ".l2.ldscore.gz"):
        candidate = directory / f"{chromosome}{suffix}"
        if candidate.exists():
            candidate.unlink()
    lines = ["CHR SNP BP L2", "1 rs0 1000 0.1 0.2"]
    text = "\n".join(lines) + "\n"
    if gz:
        with gzip.open(directory / f"{chromosome}.l2.ldscore.gz", "wt", encoding="utf-8") as stream:
            stream.write(text)
    else:
        (directory / f"{chromosome}.l2.ldscore").write_text(text, encoding="utf-8")


def scenario_mtcojo_ld_errors(gcta, work):
    work = Path(work)
    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work)
    write_malformed_chromosome(reference, 1)
    expect_failure(
        gcta,
        work,
        "malformed_txt",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        "is incorrect, line 2.",
    )

    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work / "gzip")
    write_malformed_chromosome(reference, 1, gz=True)
    expect_failure(
        gcta,
        work / "gzip",
        "malformed_gz",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        "is not correct, line 2.",
    )

    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work / "no_common")
    for chromosome in range(1, 23):
        path = reference / f"{chromosome}.l2.ldscore"
        path.write_text("CHR SNP BP L2\n1 otherSnp 1000 0.1\n", encoding="utf-8")
    expect_failure(
        gcta,
        work / "no_common",
        "no_common",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        "no SNP in common between the summary data and the LD score files.",
    )

    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work / "missing_ldscore")
    (reference / "1.l2.ldscore").unlink()
    expect_failure(
        gcta,
        work / "missing_ldscore",
        "missing_ldscore",
        mtcojo_arguments(prefix, trait_list, bxy, reference, weights),
        "cannot open the file",
    )

    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work / "missing_bxy")
    absent = work / "missing_bxy" / "absent_bxy.txt"
    arguments = mtcojo_arguments(prefix, trait_list, absent, reference, weights)
    expect_failure(gcta, work / "missing_bxy", "missing_bxy", arguments, "cannot open the file")


def truncate_summary(path, count):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    Path(path).write_text("\n".join(lines[: count + 1]) + "\n", encoding="utf-8")


def scenario_mtcojo_short_ldsc(gcta, work):
    work = Path(work)
    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work)
    target, covariate = [Path(line.split()[1]) for line in trait_list.read_text(encoding="utf-8").splitlines()[:2]]
    truncate_summary(target, 5)
    truncate_summary(covariate, 5)
    arguments = mtcojo_arguments(prefix, trait_list, bxy, reference, weights)
    arguments = [argument for argument in arguments if argument != "--mtcojo-bxy" and str(argument) != str(bxy)]
    expect_failure(
        gcta,
        work,
        "short_univariate",
        arguments,
        "not enough SNPs to perform the univariate LD score regression analysis.",
    )

    work2 = work / "bivariate"
    prefix, trait_list, bxy, reference, weights = make_mtcojo_fixture(work2)
    target, covariate = [Path(line.split()[1]) for line in trait_list.read_text(encoding="utf-8").splitlines()[:2]]
    truncate_summary(target, 5)
    truncate_summary(covariate, 5)
    second = work2 / "covariate2.ma"
    second.write_text(covariate.read_text(encoding="utf-8"), encoding="utf-8")
    trait_list.write_text(f"Y {target}\nX {covariate}\nZ {second}\n", encoding="utf-8")
    arguments = mtcojo_arguments(prefix, trait_list, bxy, reference, weights)
    arguments = [argument for argument in arguments if argument != "--mtcojo-bxy" and str(argument) != str(bxy)]
    expect_failure(
        gcta,
        work2,
        "short_bivariate",
        arguments,
        "not enough SNPs to perform the univariate and bivariate LD score regression analyses.",
    )


def scenario_gsmr_effect_multi(gcta, work):
    work = Path(work)
    sample_count = 64
    marker_count = 40
    markers = orthogonal_markers(sample_count, marker_count)
    prefix = work / "input" / "reference"
    write_plink(prefix, markers)
    traits = {}
    for name, beta_scale in (("E1", 0.2), ("E2", 0.25), ("O1", 0.3), ("O2", -0.2)):
        rows = []
        for index in range(marker_count):
            beta = beta_scale + 0.004 * index
            se = 0.02
            rows.append((index, beta, se, math.erfc(abs(beta / se) / math.sqrt(2.0))))
        traits[name] = rows
    # A missing exposure effect must be written as nan in the effect plot.
    traits["E2"][5] = (5, float("nan"), 0.02, 0.5)
    paths = {}
    for name, rows in traits.items():
        path = work / f"{name}.ma"
        path.write_text(
            "SNP A1 A2 freq b se p N\n"
            + "".join(
                f"rs{index} A G 0.5 {'NA' if math.isnan(beta) else beta} {se} {p_value} 1000\n"
                for index, beta, se, p_value in rows
            ),
            encoding="utf-8",
        )
        paths[name] = path
    exposures = work / "exposures.txt"
    outcomes = work / "outcomes.txt"
    exposures.write_text(f"E1 {paths['E1']}\nE2 {paths['E2']}\n", encoding="utf-8")
    outcomes.write_text(f"O1 {paths['O1']}\nO2 {paths['O2']}\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "multi_effect",
        [
            "--bfile",
            prefix,
            "--gsmr-file",
            exposures,
            outcomes,
            "--gsmr-snp-min",
            5,
            "--heidi-thresh",
            0,
            "--effect-plot",
        ],
        timeout=300,
    )
    rows = read_table(f"{output}.gsmr")
    assert len(rows) == 5
    assert {tuple(row[:2]) for row in rows[1:]} == {
        ("E1", "O1"),
        ("E1", "O2"),
        ("E2", "O1"),
        ("E2", "O2"),
    }
    with gzip.open(f"{output}.eff_plot.gz", "rt", encoding="utf-8") as stream:
        effect_plot = stream.read().splitlines()
    assert effect_plot[:3] == ["#trait_begin", "E1 E2", "O1 O2"]
    assert "#trait_end" in effect_plot
    assert any(line.startswith("rs") for line in effect_plot)


def scenario_gsmr_short_instruments(gcta, work):
    work = Path(work)
    prefix, exposures, outcomes = make_gsmr_fixture(work)
    outcome = Path(outcomes.read_text(encoding="utf-8").split()[1])
    lines = outcome.read_text(encoding="utf-8").splitlines()
    for index in (3, 7):
        fields = lines[index + 1].split()
        fields[4] = f"{10.0 * float(fields[4]):.17g}"
        fields[5] = "0.0001"
        fields[6] = "0"
        lines[index + 1] = " ".join(fields)
    outcome.write_text("\n".join(lines) + "\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "short",
        [
            "--bfile",
            prefix,
            "--gsmr-file",
            exposures,
            outcomes,
            "--gsmr-snp-min",
            11,
            "--effect-plot",
        ],
        timeout=300,
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Not enough SNP instruments to be saved in the compressed text file." in console
    assert not Path(f"{output}.eff_plot.gz").exists()


def scenario_mtcojo_gsmr_short(gcta, work):
    work = Path(work)
    prefix, trait_list, reference, weights = make_internal_fixture(work)
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + [
        "--gsmr-snp-min",
        "20",
        "--gwas-thresh",
        "0.001",
        "--heidi-thresh",
        "0",
    ]
    output = run_gcta(gcta, work, "mtcojo_short_gsmr", arguments, timeout=300)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Not enough SNPs to perform the GSMR analysis. At least 20 SNPs are required." in console

    work2 = work / "clump_short"
    prefix, trait_list, reference, weights = make_internal_fixture(work2)
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + [
        "--clump-kb",
        "0",
        "--gsmr-snp-min",
        "12",
        "--heidi-thresh",
        "0",
    ]
    output = run_gcta(gcta, work2, "mtcojo_clump_short", arguments, timeout=300)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Not enough SNPs to perform the GSMR analysis" in console


def scenario_gsmr_reverse_heidi(gcta, work):
    work = Path(work)
    prefix, exposures, outcomes = make_gsmr_fixture(work)
    outcome = Path(outcomes.read_text(encoding="utf-8").split()[1])
    exposure = Path(exposures.read_text(encoding="utf-8").split()[1])
    exposure_stats = [{"b": 0.2 + 0.01 * index, "se": 0.02 + 0.001 * index} for index in range(12)]
    outcome_lines = outcome.read_text(encoding="utf-8").splitlines()
    exposure_lines = exposure.read_text(encoding="utf-8").splitlines()
    outlier = 5
    fields = outcome_lines[outlier + 1].split()
    fields[4] = f"{10.0 * float(exposure_stats[outlier]['b']):.17g}"
    fields[5] = "0.0001"
    fields[6] = "0"
    outcome_lines[outlier + 1] = " ".join(fields)
    outcome.write_text("\n".join(outcome_lines) + "\n", encoding="utf-8")
    del exposure_lines
    output = run_gcta(
        gcta,
        work,
        "reverse_heidi",
        [
            "--bfile",
            prefix,
            "--gsmr-file",
            exposures,
            outcomes,
            "--gsmr-direction",
            2,
            "--gsmr-snp-min",
            5,
            "--heidi-thresh",
            "0.01",
        ],
        timeout=300,
    )
    pleio = Path(f"{output}.pleio_snps").read_text(encoding="utf-8").splitlines()
    assert f"EXP OUT rs{outlier}" in pleio
    assert f"OUT EXP rs{outlier}" in pleio


def scenario_mtcojo_freq_qc(gcta, work):
    work = Path(work)
    prefix, trait_list, reference, weights = make_internal_fixture(work)
    markers = orthogonal_markers(64, 40)
    markers[7] = [0] * 64
    write_plink(prefix, markers)
    paths = [Path(line.split()[1]) for line in trait_list.read_text(encoding="utf-8").splitlines()[:2]]
    for path in paths:
        lines = path.read_text(encoding="utf-8").splitlines()
        fields = lines[1].split()
        fields[3] = "0.9"
        lines[1] = " ".join(fields)
        fields = lines[8].split()
        fields[3] = "0"
        lines[8] = " ".join(fields)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    bxy = work / "bxy.txt"
    bxy.write_text("X 0.4\n", encoding="utf-8")
    arguments = internal_mtcojo_arguments(prefix, trait_list, reference, weights) + ["--mtcojo-bxy", bxy]
    output = run_gcta(gcta, work, "mtcojo_freq", arguments, timeout=300)
    assert Path(f"{output}.freq.badsnps").read_text(encoding="utf-8") == "rs0\n"
    assert Path(f"{output}.mono.badsnps").read_text(encoding="utf-8") == "rs7\n"
    rows = read_table(f"{output}.mtcojo.cma")
    assert len(rows) == 39
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "1 SNP(s) have large difference of allele frequency" in console
    assert "1 monomorphic SNP(s) have been saved" in console


def main():
    parser = argparse.ArgumentParser(description="GCTA MR matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {
        "gsmr_options_errors": scenario_gsmr_options_errors,
        "gsmr_reverse": scenario_gsmr_reverse,
        "gsmr_qc": scenario_gsmr_qc,
        "gsmr_effect_multi": scenario_gsmr_effect_multi,
        "gsmr_short_instruments": scenario_gsmr_short_instruments,
        "gsmr_reverse_heidi": scenario_gsmr_reverse_heidi,
        "mtcojo_qc": scenario_mtcojo_qc,
        "mtcojo_ld_errors": scenario_mtcojo_ld_errors,
        "mtcojo_short_ldsc": scenario_mtcojo_short_ldsc,
        "mtcojo_gsmr_short": scenario_mtcojo_gsmr_short,
        "mtcojo_freq_qc": scenario_mtcojo_freq_qc,
    }[args.scenario](args.gcta, work)
    print(f"Passed MR matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
