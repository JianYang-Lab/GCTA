#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from bgen import write_bgen
from gcta_runner import assert_tables_close, read_table, run_gcta
from test_fastgwa_2df import write_envir
from test_fastgwa_coverage import make_family_fixture, make_sparse

SCENARIOS = ("bgen_info", "reml_detail", "empty_grm")


def check_bgen_info(gcta, work, threads):
    prefix, pheno, qcovar, markers, chromosomes = make_family_fixture(work)
    bgen_prefix = Path(work) / "input" / "family_bgen"
    write_bgen(bgen_prefix, markers, chromosomes)
    arguments = [
        "--bgen",
        bgen_prefix.with_suffix(".bgen"),
        "--sample",
        bgen_prefix.with_suffix(".sample"),
        "--pheno",
        pheno,
        "--qcovar",
        qcovar,
        "--nofilter",
    ]
    linear = run_gcta(
        gcta,
        work,
        "linear",
        ["fastgwa", "lr", *arguments],
        threads=threads,
    )
    linear_binary = run_gcta(
        gcta,
        work,
        "linear_binary",
        ["fastgwa", "lr", "--save-bin", *arguments],
        threads=threads,
    )
    rows = read_table(f"{linear}.fastGWA")
    assert rows[0] == ["CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA", "SE", "P", "INFO"]
    assert len(rows) == len(markers) + 1
    assert all(len(row) == 11 for row in rows)
    for index in (0, len(markers) - 1):
        row = rows[index + 1]
        assert row[1] == f"rs{index}"
        assert row[6] in ("0", "1")
        assert row[7:10] == ["NA", "NA", "NA"]
        assert math.isfinite(float(row[10]))
    assert len(Path(f"{linear_binary}.fastGWA.bin").read_bytes()) == (len(markers) - 2) * 28

    interaction = run_gcta(
        gcta,
        work,
        "interaction",
        ["fastgwa", "lr", "--envir", write_envir(prefix, len(markers[0])), *arguments],
        threads=threads,
    )
    interaction_binary = run_gcta(
        gcta,
        work,
        "interaction_binary",
        ["fastgwa", "lr", "--envir", write_envir(prefix, len(markers[0])), "--save-bin", *arguments],
        threads=threads,
    )
    interaction_rows = read_table(f"{interaction}.fastGWA")
    assert interaction_rows[0][-1] == "INFO"
    assert len(interaction_rows) == len(markers) + 1
    assert all(len(row) == 19 for row in interaction_rows)
    for index in (0, len(markers) - 1):
        row = interaction_rows[index + 1]
        assert row[7:18] == ["NA"] * 11
        assert math.isfinite(float(row[18]))
    assert len(Path(f"{interaction_binary}.fastGWA.bin").read_bytes()) == (len(markers) - 2) * 68
    return linear, interaction


def check_reml_detail(gcta, work, threads):
    prefix, pheno, qcovar, markers, _ = make_family_fixture(work)
    envir = write_envir(prefix, len(markers[0]))
    sparse = make_sparse(gcta, work, prefix, threads)
    output = run_gcta(
        gcta,
        work,
        "detail",
        [
            "fastgwa",
            "mlm",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--grm-sparse",
            sparse,
            "--reml-detail",
            "--h2-limit",
            1.2,
        ],
        threads=threads,
    )
    rows = read_table(f"{output}.fastGWA.reml")
    assert rows[0] == ["index", "logL", "Vg", "Ve"]
    numeric = [row for row in rows[1:] if row and row[0] != "----------------------------"]
    assert len(numeric) > 1
    assert all(len(row) == 4 for row in numeric)
    assert all(math.isfinite(float(row[2])) and math.isfinite(float(row[3])) for row in numeric)
    assert any(math.isfinite(float(row[1])) for row in numeric)
    assert any(row == ["----------------------------"] for row in rows)
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Up boundary detail:" in log
    assert "fastGWA-REML converged." in log
    return output


def check_empty_grm(gcta, work, threads):
    prefix, pheno, _, _, _ = make_family_fixture(work)
    empty = Path(work) / "empty"
    empty.with_suffix(".grm.sp").write_text("", encoding="utf-8")
    fam_rows = read_table(prefix.with_suffix(".fam"))
    empty.with_suffix(".grm.id").write_text("".join(f"{row[0]}\t{row[1]}\n" for row in fam_rows), encoding="utf-8")
    arguments = ["--bfile", prefix, "--pheno", pheno, "--seed", 12345]
    fallback = run_gcta(
        gcta,
        work,
        "fallback",
        ["fastgwa", "mlm", *arguments, "--grm-sparse", empty, "--est-vg", "HE"],
        threads=threads,
    )
    log = Path(f"{fallback}.log").read_text(encoding="utf-8")
    assert "XtX matrix is not invertible" in log
    assert "the estimate of Vg is not statistically significant" in log
    assert "linear regression for association test" in log
    reference = run_gcta(
        gcta,
        work,
        "reference",
        ["fastgwa", "lr", *arguments],
        threads=threads,
    )
    assert_tables_close(fallback.with_suffix(".fastGWA"), reference.with_suffix(".fastGWA"))
    return fallback, reference


def main():
    parser = argparse.ArgumentParser(description="GCTA remaining FastGWA regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    if args.scenario == "bgen_info":
        single = check_bgen_info(args.gcta, Path(args.work) / "single", 1)
        multi = check_bgen_info(args.gcta, Path(args.work) / "multi", 4)
        for first, second in zip(single, multi, strict=False):
            assert_tables_close(first.with_suffix(".fastGWA"), second.with_suffix(".fastGWA"))
    elif args.scenario == "reml_detail":
        single = check_reml_detail(args.gcta, Path(args.work) / "single", 1)
        multi = check_reml_detail(args.gcta, Path(args.work) / "multi", 4)
        assert_tables_close(single.with_suffix(".fastGWA"), multi.with_suffix(".fastGWA"))
    else:
        single = check_empty_grm(args.gcta, Path(args.work) / "single", 1)
        multi = check_empty_grm(args.gcta, Path(args.work) / "multi", 4)
        assert_tables_close(single[0].with_suffix(".fastGWA"), multi[0].with_suffix(".fastGWA"))
    print(f"Passed remaining FastGWA regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
