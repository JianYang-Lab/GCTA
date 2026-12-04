#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error
from test_fastgwa_2df import write_envir

SCENARIOS = ("vg_estimators", "grammar_features", "error_paths", "binary_features", "burden_features")


def make_family(work, marker_count=2049, case_fraction=0.5):
    markers, chromosomes = family_markers(sample_count=64, marker_count=marker_count)
    prefix = Path(work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers, case_fraction=case_fraction)
    return prefix, pheno, qcovar, markers


def make_sparse(gcta, work, prefix):
    return run_gcta(gcta, work, "sparse", ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.05])


def expect_v2_error(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    try:
        expect_error(gcta, work, name, arguments)
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def check_vg_estimators(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, markers = make_family(work)
    sparse = make_sparse(gcta, work, prefix)
    envir = write_envir(prefix, len(markers[0]))

    reml = run_gcta(
        gcta,
        work,
        "reml",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--est-vg", "REML"],
    )
    log = Path(f"{reml}.log").read_text(encoding="utf-8")
    assert "fastGWA-REML converged." in log
    assert "Heritability =" in log
    assert "Source\tVariance\tSE" in log
    rows = read_table(f"{reml}.fastGWA")
    assert rows[0][:5] == ["CHR", "SNP", "POS", "A1", "A2"]
    assert len(rows) > 2
    assert all(math.isfinite(float(row[9])) for row in rows[1:])

    detail = run_gcta(
        gcta,
        work,
        "reml_detail",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--est-vg",
            "REML",
            "--reml-detail",
            "--h2-limit",
            0.999,
        ],
    )
    log = Path(f"{detail}.log").read_text(encoding="utf-8")
    assert "Upper boundary detail:" in log
    reml_rows = read_table(f"{detail}.fastGWA.reml")
    assert reml_rows[0] == ["index", "logL", "Vg", "Ve"]
    assert any(row == ["----------------------------"] for row in reml_rows)
    numeric = [float(row[1]) for row in reml_rows[1:] if row and row[0] != "----------------------------"]
    assert numeric and all(math.isfinite(value) for value in numeric)

    fixed = run_gcta(
        gcta,
        work,
        "fixed",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--ge", 0.4, 0.6],
    )
    log = Path(f"{fixed}.log").read_text(encoding="utf-8")
    assert "Performing fastGWA mixed model association analysis..." in log
    assert Path(f"{fixed}.fastGWA").exists()

    mcreml = run_gcta(
        gcta,
        work,
        "mcreml",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--est-vg", "MCREML"],
    )
    log = Path(f"{mcreml}.log").read_text(encoding="utf-8")
    assert "Fitting MCREML" in log
    assert "Vg = " in log
    rows = read_table(f"{mcreml}.fastGWA")
    assert rows[0][:5] == ["CHR", "SNP", "POS", "A1", "A2"]
    assert len(rows) > 2
    assert all(math.isfinite(float(row[8])) and math.isfinite(float(row[9])) for row in rows[1:])

    rel_only = run_gcta(
        gcta,
        work,
        "rel_only",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--rel-only", "--est-vg", "HE"],
    )
    assert "Using related pairs only." in Path(f"{rel_only}.log").read_text(encoding="utf-8")

    grid = run_gcta(
        gcta,
        work,
        "grid",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--rel-only",
            "--est-vg",
            "HE",
            "--grid-size",
            3,
            "--optimal-rho",
            "--seed",
            12345,
        ],
    )
    log = Path(f"{grid}.log").read_text(encoding="utf-8")
    assert "The optimal hyperparameter is" in log
    rho = float(Path(f"{grid}.fastGWA.optimalrho").read_text(encoding="utf-8"))
    assert 0.0 <= rho <= 1.0
    header = read_table(f"{grid}.fastGWA")[0]
    assert "BETA_G_by_E" in header and "P_2df" in header


def check_grammar_features(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, markers = make_family(work)
    sparse = make_sparse(gcta, work, prefix)

    output = run_gcta(
        gcta,
        work,
        "cinf",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--c-inf",
            "--c-inf-no-filter",
            "--save-fastGWA-mlm-residual",
            "--seed",
            12345,
        ],
    )
    confidence = read_table(f"{output}.fastGWA.cinf")
    assert confidence[0] == ["CHR", "SNP", "POS", "A1", "A2", "cinf", "chisq"]
    assert len(confidence) > 100
    residual = read_table(f"{output}.fastGWA.fastGWA.residual")
    assert len(residual) == 64
    gamma = float(Path(f"{output}.fastGWA.fastGWA.gamma").read_text(encoding="utf-8"))
    assert gamma > 0.0
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Mean GRAMMAR-Gamma value" in log
    assert "Saved GRAMMAR-Gamma residual" in log

    unfiltered = run_gcta(
        gcta,
        work,
        "nofilter",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--nofilter"],
    )
    rows = read_table(f"{unfiltered}.fastGWA")
    assert len(rows) == len(markers) + 1
    assert any("NA" in row for row in rows[1:])

    joint = run_gcta(
        gcta,
        work,
        "joint",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--seed",
            12345,
        ],
    )
    log = Path(f"{joint}.log").read_text(encoding="utf-8")
    assert "Fitting covariates jointly" in log
    assert len(read_table(f"{joint}.fastGWA")) > 2


def check_error_paths(gcta, work):
    work = Path(work)
    small, small_pheno, _, _ = make_family(work / "small", marker_count=257)
    expect_v2_error(
        gcta,
        work / "errors",
        "too_few_markers",
        [
            "--bfile",
            small,
            "--grm-sparse",
            make_sparse(gcta, work / "small", small),
            "--fastGWA-mlm",
            "--pheno",
            small_pheno,
        ],
        "can't read 2000 SNPs from autosomes",
    )

    prefix, pheno, qcovar, _ = make_family(work / "main")
    sparse = make_sparse(gcta, work / "main", prefix)
    expect_v2_error(
        gcta,
        work / "errors",
        "unknown_inverse",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm-exact", "--pheno", pheno, "--ge", 0.4, 0.6, "--cg"],
        "unknown matrix inverse method.",
    )
    expect_v2_error(
        gcta,
        work / "errors",
        "reml_upper_limit",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--est-vg",
            "REML",
            "--h2-limit",
            0,
        ],
        "hit the upper limit",
    )

    envir = write_envir(prefix, 64)
    expect_v2_error(
        gcta,
        work / "errors",
        "reml_envir_upper_limit",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--envir",
            envir,
            "--est-vg",
            "REML",
            "--h2-limit",
            0,
        ],
        "hit upper limit",
    )

    blocked = work / "blocked"
    blocked.mkdir(parents=True, exist_ok=True)
    for name, suffix, options, diagnostic in (
        ("reml", ".fastGWA.reml", ["--reml-detail", "--est-vg", "REML"], "failed to open the"),
        (
            "residual",
            ".fastGWA.fastGWA.residual",
            ["--save-fastGWA-mlm-residual"],
            "can't write fastGWA-MLM parameters",
        ),
    ):
        output_prefix = blocked / name
        (blocked / f"{name}{suffix}").mkdir(parents=True, exist_ok=True)
        expect_v2_error(
            gcta,
            work / "errors",
            name,
            [
                "--bfile",
                prefix,
                "--grm-sparse",
                sparse,
                "--fastGWA-mlm",
                "--pheno",
                pheno,
                *options,
                "--out",
                output_prefix,
            ],
            diagnostic,
        )

    # Blocked text, snpinfo, cphen, model and inverse outputs report failures.
    blocked_out = work / "blocked_out"
    blocked_out.mkdir(parents=True, exist_ok=True)
    blocked_cases = (
        (
            "text",
            "case_text",
            "case_text.fastGWA",
            lambda out: ["--fastGWA-lr", "--pheno", pheno],
            "can't open",
        ),
        (
            "snpinfo",
            "case_snpinfo",
            "case_snpinfo.fastGWA.snpinfo",
            lambda out: ["--fastGWA-lr", "--pheno", pheno, "--save-bin"],
            "can't open",
        ),
        (
            "cinf",
            "case_cinf",
            "case_cinf.fastGWA.cinf",
            lambda out: [
                "--fastGWA-mlm",
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--c-inf",
                "--c-inf-no-filter",
            ],
            "can't open",
        ),
        (
            "cphen",
            "case_cphen",
            "case_cphen.fastGWA.cphen",
            lambda out: ["--fastGWA-lr", "--pheno", pheno, "--qcovar", qcovar, "--save-pheno"],
            "failed to write",
        ),
        (
            "model_id",
            "case_model",
            "case_model.fastGWA.mdl.id",
            lambda out: ["--fastGWA-lr", "--pheno", pheno, "--model-only"],
            "failed to write",
        ),
        (
            "inverse_id",
            "case_inverse",
            "case_inverse.fastGWA.grm.id",
            lambda out: [
                "--fastGWA-mlm-exact",
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--ge",
                0.4,
                0.6,
                "--save-inv",
            ],
            "failed to write",
        ),
        (
            "inverse_values",
            "case_values",
            "case_values.fastGWA.grm.inv",
            lambda out: [
                "--fastGWA-mlm-exact",
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--ge",
                0.4,
                0.6,
                "--save-inv",
            ],
            "failed to write",
        ),
    )
    blocked_out.mkdir(parents=True, exist_ok=True)
    for name, prefix_name, blocked_name, arguments, diagnostic in blocked_cases:
        (blocked_out / blocked_name).mkdir(parents=True, exist_ok=True)
        output_prefix = blocked_out / prefix_name
        expect_v2_error(
            gcta,
            work / "errors",
            f"blocked_{name}",
            ["--bfile", prefix, *arguments(output_prefix), "--out", output_prefix],
            diagnostic,
        )

    # A saved inverse is loaded back and reproduces the direct exact analysis.
    saved = run_gcta(
        gcta,
        work,
        "saved_inverse",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-exact",
            "--pheno",
            pheno,
            "--est-vg",
            "HE",
            "--force-gwa",
            "--save-inv",
            "--seed",
            12345,
        ],
    )
    inverse_prefix = Path(f"{saved}.fastGWA")
    direct = run_gcta(
        gcta,
        work,
        "direct_exact",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-exact",
            "--pheno",
            pheno,
            "--est-vg",
            "HE",
            "--force-gwa",
            "--seed",
            12345,
        ],
    )
    loaded_inverse = run_gcta(
        gcta,
        work,
        "loaded_inverse",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-exact",
            "--pheno",
            pheno,
            "--load-inv",
            inverse_prefix,
            "--seed",
            12345,
        ],
    )
    log = Path(f"{loaded_inverse}.log").read_text(encoding="utf-8")
    assert "samples are confirmed to be identical in V inverse" in log
    assert "Inverse of V matrix loaded" in log
    from gcta_runner import assert_tables_close

    assert_tables_close(f"{direct}.fastGWA", f"{loaded_inverse}.fastGWA")

    sentinel = work / "sentinel"
    sentinel.with_suffix(".grm.id").write_text("--fastGWA\n", encoding="utf-8")
    loaded = run_gcta(
        gcta,
        work,
        "sentinel_load",
        ["--bfile", prefix, "--grm-sparse", sparse, "--fastGWA-mlm", "--pheno", pheno, "--load-inv", sentinel],
    )
    log = Path(f"{loaded}.log").read_text(encoding="utf-8")
    assert "Performing simple regression via removing --grm-sparse" in log
    assert len(read_table(f"{loaded}.fastGWA")) > 2


def check_binary_features(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, markers = make_family(work, case_fraction=0.4)
    sparse = make_sparse(gcta, work, prefix)
    output = run_gcta(
        gcta,
        work,
        "binary_joint",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-binary",
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--mpheno",
            2,
            "--nofilter",
            "--save-bin",
            "--c-inf",
            "--c-inf-no-filter",
            "--seed",
            12345,
        ],
    )
    snpinfo = read_table(f"{output}.fastGWA.snpinfo")
    assert snpinfo[0] == ["CHR", "SNP", "POS", "A1", "A2"]
    assert len(snpinfo) < len(markers) + 1
    binary_size = Path(f"{output}.fastGWA.bin").stat().st_size
    assert binary_size == (len(snpinfo) - 1) * (3 * 4 + 2 * 8 + 4)
    assert Path(f"{output}.fastGWA.cinf").exists()

    exact = run_gcta(
        gcta,
        work,
        "exact_nofilter",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-exact",
            "--pheno",
            pheno,
            "--nofilter",
            "--seed",
            12345,
        ],
    )
    rows = read_table(f"{exact}.fastGWA")
    assert len(rows) == len(markers) + 1
    assert any("NA" in row for row in rows[1:])

    binary_envir = write_envir(prefix, 64)
    interaction = run_gcta(
        gcta,
        work,
        "binary_envir",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm",
            "--pheno",
            pheno,
            "--envir",
            binary_envir,
            "--qcovar",
            qcovar,
            "--noSandwich",
            "--seed",
            12345,
        ],
    )
    header = read_table(f"{interaction}.fastGWA")[0]
    assert "BETA_G_by_E" in header


def check_burden_features(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, markers = make_family(work)
    sparse = make_sparse(gcta, work, prefix)
    binary_model = run_gcta(
        gcta,
        work,
        "binary_model",
        [
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--fastGWA-mlm-binary",
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--mpheno",
            2,
            "--model-only",
            "--seed",
            12345,
        ],
    )
    model = Path(f"{binary_model}.fastGWA")
    genes = work / "genes.txt"
    genes.write_text(
        "gene chr start end strand\nG0 1 1001 1003 +\nGEMPTY 1 5001 5003 -\nGFLIP 1 1007 1020 +\nGLAST 1 3001 3050 +\n",
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "burden",
        ["--bfile", prefix, "--load-model", model, "--set-list", genes, "--burden"],
    )
    rows = read_table(f"{output}.fastGWA")
    assert rows[0][0] == "GENE"
    assert rows[0][-1] == "CONVERGE"
    names = [row[0] for row in rows[1:]]
    assert "G0" in names and "GEMPTY" not in names and "GFLIP" in names

    empty_genes = work / "empty_genes.txt"
    empty_genes.write_text("gene chr start end strand\nGONE 9 1 2 +\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "empty_gene_set",
        ["--bfile", prefix, "--load-model", model, "--set-list", empty_genes, "--burden"],
        "can't find a valid gene",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA additional fastGWA branch regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "vg_estimators":
        check_vg_estimators(args.gcta, work)
    elif args.scenario == "grammar_features":
        check_grammar_features(args.gcta, work)
    elif args.scenario == "error_paths":
        check_error_paths(args.gcta, work)
    elif args.scenario == "binary_features":
        check_binary_features(args.gcta, work)
    else:
        check_burden_features(args.gcta, work)
    print(f"Passed fastGWA matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
