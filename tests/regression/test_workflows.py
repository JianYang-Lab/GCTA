#!/usr/bin/env python3

"""Official workflows against the typed command tree.

Every scenario drives the typed family of its retired raw trigger:
`reml univariate` (--reml), `grm pca` (--pca), `fastgwa lr/mlm/exact/binary`
(--fastGWA-*), `mlma model/loco` (--mlma/--mlma-loco), `grm build`
(--make-grm, including the --sparse-cutoff v2 builder feeding --grm-sparse).
The runtime log lines and primary artifacts are shared with the legacy
workflows; the pinned baselines stay the historical oracle.
"""

import argparse
import math
import os
import sys
from pathlib import Path

from gcta_runner import assert_tables_close, baseline_path, read_table, remind_baseline_checksums, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes

SCENARIOS = (
    "greml",
    "pca",
    "fastgwa_lr",
    "fastgwa_lr_nofilter",
    "mlma",
    "fastgwa_exact",
    "fastgwa_mlm",
    "fastgwa_glmm",
    "mlma_loco",
)
FAMILY_SCENARIOS = {"fastgwa_exact", "fastgwa_mlm", "fastgwa_glmm", "mlma_loco", "fastgwa_lr_nofilter"}


def write_keep_file(data_dir, work_dir):
    source = Path(data_dir) / "gcta_legacy" / "test.fam"
    keep = Path(work_dir) / "keep64.txt"
    keep.parent.mkdir(parents=True, exist_ok=True)
    with source.open(encoding="utf-8") as stream:
        ids = [next(stream).split()[:2] for _ in range(64)]
    keep.write_text("".join(f"{fid}\t{iid}\n" for fid, iid in ids), encoding="utf-8")
    return keep


def make_grm(gcta, prefix, keep, work_dir, threads):
    return run_gcta(
        gcta,
        work_dir,
        "grm",
        ["grm", "build", "--bfile", prefix, "--keep", keep],
        threads=threads,
    )


def write_binary_covariates(prefix, pheno):
    rows = [line.split() for line in pheno.read_text(encoding="utf-8").splitlines()]
    covar = prefix.with_suffix(".binary.covar")
    qcovar = prefix.with_suffix(".binary.qcovar")
    covar.write_text(
        "".join(f"{fid}\t{iid}\t{'A' if binary == '0' else 'B'}\n" for fid, iid, _, binary in rows),
        encoding="utf-8",
    )
    qcovar.write_text(
        "".join(f"{fid}\t{iid}\t{binary}\n" for fid, iid, _, binary in rows),
        encoding="utf-8",
    )
    return covar, qcovar


def run_mlma_loco(gcta, work_dir, name, prefix, pheno, covariate_flag, covariate, marker_count, threads):
    output = run_gcta(
        gcta,
        work_dir,
        name,
        [
            "mlma",
            "loco",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            covariate_flag,
            covariate,
            "--priors",
            0.5,
            "--maxit",
            100,
        ],
        threads=threads,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Genotype data for 128 individuals and 2049 SNPs to be included" in log
    assert log.count("Log-likelihood ratio converged.") == 3
    rows = read_table(output.with_suffix(".loco.mlma"))
    assert len(rows) == marker_count + 1
    assert [row[1] for row in rows[1:]] == [f"rs{index}" for index in range(marker_count)]
    return output


def run_family_workflow(gcta, work_dir, scenario, threads):
    markers, chromosomes = family_markers()
    prefix = Path(work_dir) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers)
    if scenario == "fastgwa_lr_nofilter":
        output = run_gcta(
            gcta,
            work_dir,
            "fastgwa",
            [
                "fastgwa",
                "lr",
                "--bfile",
                prefix,
                "--pheno",
                pheno,
                "--qcovar",
                qcovar,
                "--seed",
                12345,
                "--nofilter",
            ],
            threads=threads,
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Performing fastGWA linear regression analysis..." in log
        return {f"{scenario}.fastGWA": output.with_suffix(".fastGWA")}
    if scenario == "mlma_loco":
        covar, binary_qcovar = write_binary_covariates(prefix, pheno)
        output = run_mlma_loco(gcta, work_dir, "loco", prefix, pheno, "--qcovar", qcovar, len(markers), threads)
        covar_output = run_mlma_loco(
            gcta, work_dir, "loco_covar", prefix, pheno, "--covar", covar, len(markers), threads
        )
        covar_log = covar_output.with_suffix(".log").read_text(encoding="utf-8")
        assert "1 discrete variable(s) included as covariate(s)." in covar_log
        binary_qcovar_output = run_mlma_loco(
            gcta,
            work_dir,
            "loco_qcovar",
            prefix,
            pheno,
            "--qcovar",
            binary_qcovar,
            len(markers),
            threads,
        )
        binary_qcovar_log = binary_qcovar_output.with_suffix(".log").read_text(encoding="utf-8")
        assert "1 quantitative variable(s) included as covariate(s)." in binary_qcovar_log
        assert (
            covar_output.with_suffix(".loco.mlma").read_bytes()
            == binary_qcovar_output.with_suffix(".loco.mlma").read_bytes()
        )
        return {"mlma_loco.loco.mlma": output.with_suffix(".loco.mlma")}

    sparse = run_gcta(
        gcta,
        work_dir,
        "sparse",
        ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05],
        threads=threads,
    )
    action_by_scenario = {
        "fastgwa_exact": "exact",
        "fastgwa_mlm": "mlm",
        "fastgwa_glmm": "binary",
    }
    arguments = [
        "fastgwa",
        action_by_scenario[scenario],
        "--bfile",
        prefix,
        "--grm-sparse",
        sparse,
        "--pheno",
        pheno,
        "--qcovar",
        qcovar,
        "--seed",
        12345,
    ]
    if scenario == "fastgwa_glmm":
        arguments.extend(("--mpheno", 2))
    output = run_gcta(gcta, work_dir, scenario, arguments, threads=threads)
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    if scenario == "fastgwa_glmm":
        assert log.count("reading 200 SNP...") == 1
        assert "Mean GRAMMAR-Gamma value = " in log
        assert "Performing fastGWA generalized linear mixed model association analysis..." in log
        assert "fastGWA-BB-REML converged." in log
        rows = read_table(output.with_suffix(".fastGWA"))
        converge_column = rows[0].index("CONVERGE")
        assert all(row[converge_column] == "1" for row in rows[1:])
    else:
        assert "fastGWA-REML converged." in log
        if scenario == "fastgwa_exact":
            assert "Performing fastGWA mixed model association analysis (exact test)..." in log
        else:
            assert "Performing fastGWA mixed model association analysis..." in log
    return {f"{scenario}.fastGWA": output.with_suffix(".fastGWA")}


def run_workflow(gcta, data_dir, work_dir, scenario, threads):
    if scenario in FAMILY_SCENARIOS:
        return run_family_workflow(gcta, work_dir, scenario, threads)
    legacy = Path(data_dir) / "gcta_legacy" / "test"
    pheno = legacy.with_suffix(".phen")
    keep = write_keep_file(data_dir, work_dir)
    if scenario == "greml":
        grm = make_grm(gcta, legacy, keep, work_dir, threads)
        output = run_gcta(
            gcta,
            work_dir,
            "greml",
            [
                "reml",
                "univariate",
                "--grm",
                grm,
                "--pheno",
                pheno,
                "--priors",
                0.5,
                "--maxit",
                100,
                "--no-lrt",
                "--est-fix",
            ],
            threads=threads,
        )
        assert "Log-likelihood ratio converged." in output.with_suffix(".log").read_text(encoding="utf-8")
        return {"greml.hsq": output.with_suffix(".hsq")}
    if scenario == "pca":
        grm = make_grm(gcta, legacy, keep, work_dir, threads)
        output = run_gcta(gcta, work_dir, "pca", ["grm", "pca", 10, "--grm", grm], threads=threads)
        return {
            "pca.eigenval": output.with_suffix(".eigenval"),
            "pca.eigenvec": output.with_suffix(".eigenvec"),
        }
    if scenario == "fastgwa_lr":
        output = run_gcta(
            gcta,
            work_dir,
            "fastgwa",
            ["fastgwa", "lr", "--bfile", legacy, "--keep", keep, "--pheno", pheno, "--seed", 12345],
            threads=threads,
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Performing fastGWA linear regression analysis..." in log
        return {"fastgwa_lr.fastGWA": output.with_suffix(".fastGWA")}

    output = run_gcta(
        gcta,
        work_dir,
        "mlma",
        [
            "mlma",
            "model",
            "--bfile",
            legacy,
            "--keep",
            keep,
            "--pheno",
            pheno,
            "--priors",
            0.5,
            "--maxit",
            100,
        ],
        threads=threads,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Genotype data for 64 individuals and 1000 SNPs to be included" in log
    assert "Log-likelihood ratio converged." in log
    rows = read_table(output.with_suffix(".mlma"))
    assert len(rows) == 1001
    assert all(len(row) == 9 for row in rows)
    return {"mlma.mlma": output.with_suffix(".mlma")}


def normalized_eigenvectors(path):
    rows = read_table(path)
    if len(rows) < 2:
        return rows
    column_count = len(rows[0])
    for column in range(2, column_count):
        pivot = max(range(len(rows)), key=lambda row: abs(float(rows[row][column])))
        if float(rows[pivot][column]) < 0:
            for row in rows:
                row[column] = str(-float(row[column]))
    return rows


def assert_eigenvectors_close(actual, expected):
    actual_path = Path(actual)
    actual_normalized = normalized_eigenvectors(actual)
    expected_normalized = normalized_eigenvectors(expected)
    actual_temporary = actual_path.parent / f"{actual_path.name}.normalized"
    actual_temporary.write_text("".join("\t".join(row) + "\n" for row in actual_normalized), encoding="utf-8")
    expected_temporary = actual_path.parent / f"{actual_path.name}.expected.normalized"
    expected_temporary.write_text("".join("\t".join(row) + "\n" for row in expected_normalized), encoding="utf-8")
    assert_tables_close(actual_temporary, expected_temporary)


def assert_nofilter_close(actual, expected):
    actual_path = Path(actual)
    actual_rows = read_table(actual_path)
    expected_rows = read_table(expected)
    assert len(actual_rows) == len(expected_rows) == 2050
    invalid_rows = {row[1]: row for row in actual_rows[1:] if row[7] == "NA"}
    expected_metadata = {"rs0": ("128", 0.0), "rs2048": ("128", 1.0)}
    assert set(invalid_rows) == set(expected_metadata)
    for snp, (count, frequency) in expected_metadata.items():
        row = invalid_rows[snp]
        assert row[5] == count
        assert math.isclose(float(row[6]), frequency, rel_tol=0.0, abs_tol=1e-6)
        assert row[7:10] == ["NA", "NA", "NA"]
    for rows in (actual_rows, expected_rows):
        invalid_count = 0
        for row in rows[1:]:
            if row[7] == "NA":
                invalid_count += 1
                assert row[8] == row[9] == "NA"
                row[5] = row[6] = "0"
        assert invalid_count == 2
    actual_temporary = actual_path.parent / f"{actual_path.name}.normalized"
    expected_temporary = actual_path.parent / f"{actual_path.name}.expected.normalized"
    actual_temporary.write_text("".join("\t".join(row) + "\n" for row in actual_rows), encoding="utf-8")
    expected_temporary.write_text("".join("\t".join(row) + "\n" for row in expected_rows), encoding="utf-8")
    assert_tables_close(actual_temporary, expected_temporary)


def compare_outputs(actual, data_dir, scenario):
    for name, actual_path in actual.items():
        expected = baseline_path(data_dir, name)
        assert expected.exists(), f"Missing baseline: {expected}"
        if scenario == "pca" and name.endswith(".eigenvec"):
            assert_eigenvectors_close(actual_path, expected)
        elif scenario == "pca" and name.endswith(".eigenval"):
            # The GRM input is float32 (largest eigenvalue ~2.31), so a near-zero
            # eigenvalue shifts by ~1e-6 across Accelerate versions on macOS 15 vs 26+.
            assert_tables_close(actual_path, expected, rel_tol=2e-5, abs_tol=5e-6)
        elif scenario == "fastgwa_lr_nofilter":
            assert_nofilter_close(actual_path, expected)
        else:
            assert_tables_close(actual_path, expected)


def assert_mlma_loco_covar_parity(work_dir):
    single = Path(work_dir) / "single" / "loco_covar.loco.mlma"
    multi = Path(work_dir) / "multi" / "loco_covar.loco.mlma"
    if sys.platform == "darwin":
        # Accelerate's float32 BLAS (cblas_sgemm/sgemv/sdot) reorders accumulation
        # across thread counts on macOS 15, so 1-vs-4 thread parity is numeric.
        assert_tables_close(single, multi)
        return
    assert single.read_bytes() == multi.read_bytes(), (
        f"MLMA LOCO discrete-covariate output differs between 1 and 4 threads: {single}, {multi}"
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA official workflow regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument("--update-baselines", action="store_true")
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the baselines stay the historical oracle",
    )
    args = parser.parse_args()
    baseline = Path(args.data).parent / "baselines"
    if args.update_baselines:
        baseline.mkdir(parents=True, exist_ok=True)

    single = run_workflow(args.gcta, args.data, Path(args.work) / "single", args.scenario, 1)
    if args.update_baselines:
        for name, path in single.items():
            baseline_path(args.data, name, write=True).write_bytes(path.read_bytes())
        remind_baseline_checksums()
    multi = run_workflow(args.gcta, args.data, Path(args.work) / "multi", args.scenario, 4)
    if args.scenario == "mlma_loco":
        assert_mlma_loco_covar_parity(args.work)
    compare_outputs(single, args.data, args.scenario)
    compare_outputs(multi, args.data, args.scenario)
    print(f"Passed workflow regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
