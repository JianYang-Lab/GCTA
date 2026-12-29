#!/usr/bin/env python3

"""Differential tests for the typed `mlma` command tree.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta mlma <action> ...` invocation of the same analysis, comparing
the association artifact byte for byte (.mlma, or .loco.mlma for the loco
action). Logs and console output are not compared: the new entry point does
not reproduce the legacy banner or option echo. The errors scenario pins the
parse contract: help exits 0, usage errors exit 2 without creating a log
file, and runtime analysis failures keep exit 1 with a log. The constructed
scenarios inherit the internal-GRM construction of MLMAWorkflow unchanged:
both entry points run the same workflow.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import assert_compute_device_from_arguments, read_table, run_gcta
from plink import write_plink
from test_dosage import write_fixture as write_dosage_fixture
from test_mlma_matrix import CHROMOSOMES, MARKER_COUNT, make_grm, write_fixture, write_mgrm
from test_new_cojo_cli import run_next
from test_reml_matrix import write_subset_lists, write_two_trait

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)


def check_pair(
    gcta,
    work,
    name,
    old_arguments,
    new_arguments,
    suffix=".mlma",
    threads=1,
    action="model",
    timeout=120,
    reference=None,
):
    reference = _REFERENCE if reference is None else reference
    old_prefix = (
        run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads, timeout=timeout)
        if reference
        else None
    )
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["mlma", action, *new_arguments],
        threads=threads,
        timeout=timeout,
        thread_flag="--threads",
    )
    if old_prefix:
        old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
    assert_compute_device_from_arguments(f"{new_prefix}.log", new_arguments)
    print(f"Passed typed mlma {action} equivalence: {name}")


def check_artifacts(gcta, work):
    prefix, pheno, qcovar, covar = write_fixture(work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    full = make_grm(gcta, work, prefix, "grm_full")
    keep, remove = write_subset_lists(work, full)
    second = make_grm(gcta, work, prefix, "grm_second", range(0, MARKER_COUNT // 2))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [full, second])
    chromosome_one = [index for index, chromosome in enumerate(CHROMOSOMES) if chromosome == 1]
    removed = make_grm(gcta, work, prefix, "grm_chr1", chromosome_one)
    gz_prefix = run_gcta(
        gcta, work, "grm_gz", ["grm", "build", "--bfile", prefix, "--output-format", "gz"], thread_flag="--threads"
    )

    # The single-GRM model run: the default and the explicit threads.
    check_pair(
        gcta,
        work,
        "model_grm",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--mlma"],
        ["--bfile", prefix, "--grm", full, "--pheno", pheno],
    )
    check_pair(
        gcta,
        work,
        "model_grm_threads",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--mlma"],
        ["--bfile", prefix, "--grm", full, "--pheno", pheno],
        threads=4,
    )

    # The constructed-GRM runs: without --grm/--mgrm the workflow builds the
    # GRM from the PLINK genotypes. (--make-grm-inbred has no legacy MLMA
    # equivalent: the legacy dispatch always ran the GRM construction for it
    # instead of MLMA, so --inbred is pinned by a next-side smoke only.)
    check_pair(
        gcta,
        work,
        "model_constructed",
        ["--bfile", prefix, "--pheno", pheno, "--mlma"],
        ["--bfile", prefix, "--pheno", pheno],
    )
    inbred_prefix = run_gcta(
        gcta,
        work,
        "model_constructed_inbred_next",
        ["mlma", "model", "--bfile", prefix, "--pheno", pheno, "--inbred"],
        thread_flag="--threads",
    )
    inbred_rows = read_table(Path(f"{inbred_prefix}.mlma"))
    assert len(inbred_rows) == MARKER_COUNT + 1, "the inbred constructed run must analyse every marker"
    print("Passed typed mlma model constructed-inbred smoke: model")

    # The genotype list spelling: --mbfile behaves like the single --bfile.
    mbfile = Path(work) / "input" / "mbfiles.txt"
    mbfile.write_text(f"{prefix}\n", encoding="utf-8")
    check_pair(
        gcta,
        work,
        "model_mbfile",
        ["--mbfile", mbfile, "--pheno", pheno, "--mlma"],
        ["--mbfile", mbfile, "--pheno", pheno],
    )

    # The multi-GRM list with the covariate columns.
    check_pair(
        gcta,
        work,
        "model_mgrm_covariates",
        ["--bfile", prefix, "--mgrm", mgrm, "--pheno", pheno, "--qcovar", qcovar, "--covar", covar, "--mlma"],
        ["--bfile", prefix, "--mgrm", mgrm, "--pheno", pheno, "--qcovar", qcovar, "--covar", covar],
        threads=4,
    )

    # The gz GRM spelling maps onto --grm with --input-format gz.
    check_pair(
        gcta,
        work,
        "model_grm_gz",
        ["--bfile", prefix, "--grm-gz", gz_prefix, "--pheno", pheno, "--mlma"],
        ["--bfile", prefix, "--grm", gz_prefix, "--input-format", "gz", "--pheno", pheno],
    )

    # The subtraction pair: --grm minus --subtract-grm.
    check_pair(
        gcta,
        work,
        "model_subtract",
        ["--bfile", prefix, "--grm", full, "--mlma-subtract-grm", removed, "--pheno", pheno, "--mlma"],
        ["--bfile", prefix, "--grm", full, "--subtract-grm", removed, "--pheno", pheno],
        threads=4,
    )

    # The solver surface: algorithm, iterations, priors, fixed variances and
    # the inversion policy.
    check_pair(
        gcta,
        work,
        "model_solver",
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--mlma",
            "--reml-alg",
            1,
            "--reml-maxit",
            50,
            "--reml-priors",
            0.3,
            "--reml-fixed-var",
            0.25,
            0.75,
            "--reml-inv-mtd",
            1,
        ],
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--algorithm",
            1,
            "--maxit",
            50,
            "--priors",
            0.3,
            "--fixed-var",
            0.25,
            0.75,
            "--inversion",
            1,
        ],
    )
    check_pair(
        gcta,
        work,
        "model_solver_flags",
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--mlma",
            "--reml-alg",
            2,
            "--reml-no-constrain",
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-wfam",
        ],
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--algorithm",
            2,
            "--no-constrain",
            "--force-converge",
            "--allow-no-converge",
            "--within-family",
        ],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "model_diagonal",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--mlma", "--reml-diagV-adj", 1, "--reml-diag-mul", 0.02],
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--diag-adj", 1, "--diag-mul", 0.02],
    )

    # The covariate pre-adjustment switch: both legacy spellings set the same
    # workflow field, so both must equal the new --no-adjust-covariates run.
    new_prefix = run_gcta(
        gcta,
        work,
        "no_adjust_next",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--no-adjust-covariates",
        ],
        thread_flag="--threads",
    )
    for name, legacy_flag in (
        ("no_adjust_preadj_legacy", "--mlma-no-preadj-covar"),
        ("no_adjust_adj_legacy", "--mlma-no-adj-covar"),
    ):
        old_prefix = (
            run_gcta(
                _REFERENCE,
                work,
                name,
                ["--bfile", prefix, "--pheno", pheno, "--qcovar", qcovar, legacy_flag, "--mlma"],
            )
            if _REFERENCE
            else None
        )
        if old_prefix:
            assert Path(f"{old_prefix}.mlma").read_bytes() == Path(f"{new_prefix}.mlma").read_bytes(), name
        else:
            print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    print("Passed typed mlma model equivalence: no_adjust")

    # The sample filters and the trait column over the two-trait phenotype.
    check_pair(
        gcta,
        work,
        "model_filters_mpheno",
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            two_trait,
            "--mpheno",
            2,
            "--keep",
            keep,
            "--remove",
            remove,
            "--mlma",
        ],
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            two_trait,
            "--mpheno",
            2,
            "--keep",
            keep,
            "--remove",
            remove,
        ],
    )

    # The shared region and single-SNP filters run through the same marker
    # selection on both entries; the association artifact is byte-compared.
    check_pair(
        gcta,
        work,
        "model_extract_snp",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--extract-snp", "rs1", "--mlma"],
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--extract-snp", "rs1"],
    )
    check_pair(
        gcta,
        work,
        "model_exclude_region_bp",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--exclude-region-bp", 1, 1000, 10, "--mlma"],
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--exclude-region-bp", 1, 1000, 10],
    )

    # The loco action: the leave-one-chromosome-out artifacts.
    check_pair(
        gcta,
        work,
        "loco_default",
        ["--bfile", prefix, "--pheno", pheno, "--mlma-loco"],
        ["--bfile", prefix, "--pheno", pheno],
        suffix=".loco.mlma",
        threads=4,
        action="loco",
        timeout=300,
    )
    check_pair(
        gcta,
        work,
        "loco_region",
        ["--bfile", prefix, "--pheno", pheno, "--exclude-snp", "rs1", "--mlma-loco"],
        ["--bfile", prefix, "--pheno", pheno, "--exclude-snp", "rs1"],
        suffix=".loco.mlma",
        action="loco",
        threads=4,
        timeout=300,
    )
    check_pair(
        gcta,
        work,
        "loco_grm_covariates",
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--mlma-no-preadj-covar",
            "--mlma-loco",
        ],
        [
            "--bfile",
            prefix,
            "--grm",
            full,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--no-adjust-covariates",
        ],
        suffix=".loco.mlma",
        action="loco",
        timeout=300,
    )


def check_errors(gcta, work):
    prefix, pheno, _, _ = write_fixture(work)
    full = make_grm(gcta, work, prefix, "grm_errors")

    for action in ("model", "loco"):
        help_code = run_next(gcta, work, f"help_{action}", ["mlma", action, "--help"])
        assert help_code == 0, f"{action} --help: expected exit 0, got {help_code}"
        assert not (work / f"{action}.log").exists(), f"{action} --help must not create a log"
        console = (work / f"help_{action}.console").read_text(encoding="utf-8")
        assert console, f"{action} --help printed nothing"
        assert "--subtract-grm" in console and "--no-adjust-covariates" in console
    help_code = run_next(gcta, work, "help_root", ["mlma", "--help"])
    assert help_code == 0, f"mlma --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["mlma", *arguments])
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    base = ["model", "--bfile", prefix, "--pheno", pheno]
    # The dosage (MACH/BEAGLE) MLMA path segfaults inside the pinned
    # reference; typed rejects it explicitly at runtime with a log instead of
    # reproducing that crash.
    dose, info = write_dosage_fixture(work / "input" / "dosage_errors", "mach")
    dosage_out = work / "dosage_rejected"
    dosage_code = run_next(
        gcta,
        work,
        "dosage_rejected",
        ["mlma", "model", "--dosage-mach", dose, info, "--pheno", pheno, "--out", dosage_out],
    )
    assert dosage_code == 1, f"dosage MLMA should be an explicit runtime error, got {dosage_code}"
    assert Path(f"{dosage_out}.log").exists(), "dosage MLMA runtime error did not create a log"
    dosage_console = (work / "dosage_rejected.console").read_text(encoding="utf-8")
    assert "hard-call genotypes" in dosage_console, dosage_console
    # The region windows belong to the PLINK marker table; the dosage branch
    # keeps only the single-SNP pair, so the region spellings exit 2 pre-log.
    expect_error(
        "region_dosage_snp",
        [
            "model",
            "--dosage-mach",
            dose,
            info,
            "--pheno",
            pheno,
            "--out",
            "region_dosage_snp",
            "--extract-region-snp",
            "rs0",
            10,
        ],
    )
    expect_error(
        "region_dosage_bp",
        [
            "model",
            "--dosage-mach",
            dose,
            info,
            "--pheno",
            pheno,
            "--out",
            "region_dosage_bp",
            "--exclude-region-bp",
            1,
            100,
            10,
        ],
    )
    # The shared dosage rules: quality options require a dosage source, and
    # the chromosome filters are usage errors with one (exit 2, no log).
    expect_error(
        "imput_rsq_without_dosage",
        ["model", "--bfile", prefix, "--pheno", pheno, "--out", "imput_rsq_without_dosage", "--imput-rsq", 0.8],
    )
    expect_error(
        "dosage_with_chr",
        ["model", "--dosage-mach", dose, info, "--pheno", pheno, "--out", "dosage_with_chr", "--chr", 1],
    )
    expect_error(
        "region_extract_conflict",
        [
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--out",
            "region_extract_conflict",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            2,
        ],
    )
    expect_error(
        "region_window_high",
        [
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--out",
            "region_window_high",
            "--extract-region-snp",
            "rs1",
            100001,
        ],
    )
    expect_error("missing_out", ["model", "--bfile", prefix, "--pheno", pheno])
    expect_error("missing_pheno", ["model", "--bfile", prefix, "--out", "missing_pheno"])
    expect_error("missing_bfile", ["model", "--pheno", pheno, "--out", "missing_bfile"])
    expect_error(
        "both_genotype_inputs",
        ["model", "--bfile", prefix, "--mbfile", prefix, "--pheno", pheno, "--out", "both_genotype_inputs"],
    )
    expect_error("no_action", [])
    expect_error("unknown_action", ["joint", "--bfile", prefix, "--pheno", pheno, "--out", "unknown_action"])
    expect_error("unknown_option", [*base, "--out", "unknown_option", "--nope"])
    expect_error("legacy_trigger_rejected", [*base, "--out", "legacy_trigger_rejected", "--mlma"])
    expect_error("legacy_loco_trigger_rejected", [*base, "--out", "legacy_loco_trigger_rejected", "--mlma-loco"])
    expect_error("legacy_reml_rejected", [*base, "--out", "legacy_reml_rejected", "--reml"])
    expect_error("legacy_no_adj_rejected", [*base, "--out", "legacy_no_adj_rejected", "--mlma-no-adj-covar"])
    expect_error("legacy_no_preadj_rejected", [*base, "--out", "legacy_no_preadj_rejected", "--mlma-no-preadj-covar"])
    # The disabled legacy surface: the spellings the legacy MLMA dispatch
    # warned about are not offered, so they cannot silently apply.
    expect_error("update_sex_rejected", [*base, "--out", "update_sex_rejected", "--update-sex", "sex.txt"])
    expect_error("grm_adj_rejected", [*base, "--out", "grm_adj_rejected", "--grm-adj", 0.5])
    expect_error("grm_cutoff_rejected", [*base, "--out", "grm_cutoff_rejected", "--grm-cutoff", 0.5])
    expect_error("dc_rejected", [*base, "--out", "dc_rejected", "--dc", 1])
    expect_error("gxe_rejected", [*base, "--out", "gxe_rejected", "--gxe", "g.txt"])
    # The REML-only solver fields have no MLMA workflow fields.
    expect_error("no_lrt_rejected", [*base, "--out", "no_lrt_rejected", "--no-lrt"])
    expect_error("lrt_rejected", [*base, "--out", "lrt_rejected", "--lrt", 1])
    expect_error("bending_rejected", [*base, "--out", "bending_rejected", "--bending"])
    expect_error("diag_one_rejected", [*base, "--out", "diag_one_rejected", "--diag-one"])
    expect_error("pred_rand_rejected", [*base, "--out", "pred_rand_rejected", "--pred-rand"])
    expect_error("est_fix_rejected", [*base, "--out", "est_fix_rejected", "--est-fix"])
    expect_error("cvblup_rejected", [*base, "--out", "cvblup_rejected", "--cvblup"])
    expect_error("prevalence_rejected", [*base, "--out", "prevalence_rejected", "--prevalence", 0.5])
    # The subtraction pair rules.
    expect_error(
        "subtract_with_mgrm",
        [
            "model",
            "--bfile",
            prefix,
            "--mgrm",
            "mgrm.txt",
            "--subtract-grm",
            full,
            "--pheno",
            pheno,
            "--out",
            "subtract_with_mgrm",
        ],
    )
    expect_error(
        "subtract_without_grm",
        ["model", "--bfile", prefix, "--subtract-grm", full, "--pheno", pheno, "--out", "subtract_without_grm"],
    )
    # The raw legacy spellings reach the same parse-time rejection as the typed
    # command, replacing the legacy runtime exit-1 diagnostic with exit 2 and
    # no log. Cover the --mlma-subtract-grm trigger and the --subtract-grm /
    # --mgrm-bin pass-through variants the translator accepts.
    subset = make_grm(gcta, work, prefix, "grm_subset", range(0, 8))
    subtract_mgrm = Path(work) / "input" / "subtract_mgrm.txt"
    write_mgrm(subtract_mgrm, [full, subset])
    for name, mgrm_flag, subtract_flag in (
        ("legacy_mlma_subtract_with_mgrm", "--mgrm", "--mlma-subtract-grm"),
        ("legacy_subtract_with_mgrm", "--mgrm-bin", "--subtract-grm"),
    ):
        output = Path(work) / name
        legacy_code = run_next(
            gcta,
            work,
            name,
            [
                "--bfile",
                str(prefix),
                mgrm_flag,
                str(subtract_mgrm),
                "--pheno",
                str(pheno),
                "--mlma",
                subtract_flag,
                str(subset),
                "--out",
                str(output),
            ],
        )
        assert legacy_code == 2, f"{name}: expected usage error exit 2, got {legacy_code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"
        assert not Path(f"{output}.mlma").exists(), f"{name}: usage error wrote an association table"
        legacy_console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "--subtract-grm cannot be used in combination with --mgrm" in legacy_console, legacy_console
    # The format spelling is only meaningful with a GRM input.
    expect_error(
        "input_format_without_grm",
        ["model", "--bfile", prefix, "--input-format", "gz", "--pheno", pheno, "--out", "input_format_without_grm"],
    )
    # The inbred diagonal is the construction mode of the built GRM.
    expect_error(
        "inbred_with_grm",
        [
            "model",
            "--bfile",
            prefix,
            "--grm",
            full,
            "--inbred",
            "--pheno",
            pheno,
            "--out",
            "inbred_with_grm",
        ],
    )
    # The shared loader MAF filters must be finite like in the COJO/GRM commands.
    expect_error("maf_nan", [*base, "--out", "maf_nan", "--maf", "nan"])
    expect_error("max_maf_inf", [*base, "--out", "max_maf_inf", "--max-maf", "inf"])
    # The solver value rules.
    expect_error(
        "priors_var_fixed_var_conflict",
        [
            "model",
            "--bfile",
            prefix,
            "--grm",
            full,
            "--priors-var",
            0.3,
            "--fixed-var",
            0.3,
            "--pheno",
            pheno,
            "--out",
            "priors_var_fixed_var_conflict",
        ],
    )
    expect_error("priors_nan", [*base, "--grm", full, "--out", "priors_nan", "--priors", "nan"])
    expect_error("priors_inf", [*base, "--grm", full, "--out", "priors_inf", "--priors", "inf"])
    expect_error("priors_above_one", [*base, "--grm", full, "--out", "priors_above_one", "--priors", 1.5])
    expect_error("priors_var_nan", [*base, "--grm", full, "--out", "priors_var_nan", "--priors-var", "nan"])
    expect_error("fixed_var_nan", [*base, "--grm", full, "--out", "fixed_var_nan", "--fixed-var", "-inf"])
    expect_error("diag_mul_nan", [*base, "--grm", full, "--out", "diag_mul_nan", "--diag-mul", "nan"])
    expect_error("maxit_zero", [*base, "--grm", full, "--out", "maxit_zero", "--maxit", 0])
    expect_error("maxit_above_ceiling", [*base, "--grm", full, "--out", "maxit_above_ceiling", "--maxit", 10001])
    expect_error("algorithm_invalid", [*base, "--grm", full, "--out", "algorithm_invalid", "--algorithm", 3])
    expect_error("inversion_invalid", [*base, "--grm", full, "--out", "inversion_invalid", "--inversion", 6])
    expect_error("diag_adj_invalid", [*base, "--grm", full, "--out", "diag_adj_invalid", "--diag-adj", 3])
    expect_error("mpheno_zero", [*base, "--out", "mpheno_zero", "--mpheno", 0])
    expect_error("mpheno_negative", [*base, "--out", "mpheno_negative", "--mpheno", -1])
    expect_error("threads_zero", [*base, "--out", "threads_zero", "--threads", 0])
    expect_error("threads_above_ceiling", [*base, "--out", "threads_above_ceiling", "--threads", 1001])
    expect_error("maf_above_half", [*base, "--out", "maf_above_half", "--maf", 0.6])
    expect_error("missing_keep_file", [*base, "--out", "missing_keep_file", "--keep", "missing.txt"])
    expect_error(
        "loco_input_format_without_grm",
        ["loco", "--bfile", prefix, "--input-format", "gz", "--pheno", pheno, "--out", "loco_input_format_without_grm"],
    )
    expect_error(
        "loco_unknown_option",
        ["loco", "--bfile", prefix, "--pheno", pheno, "--out", "loco_unknown_option", "--nope"],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    def expect_runtime_error(name, arguments, diagnostic, action="model"):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["mlma", action, *arguments])
        assert code == 1, f"{name}: expected runtime error exit 1, got {code}"
        assert Path(f"{output}.log").exists(), f"{name}: runtime error did not create the log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console

    expect_runtime_error(
        "runtime_missing_grm",
        [
            "--bfile",
            prefix,
            "--grm",
            Path(work) / "input" / "does_not_exist",
            "--pheno",
            pheno,
            "--out",
            "runtime_missing_grm",
        ],
        "cannot open the file",
    )
    disjoint = Path(work) / "input" / "disjoint.phen"
    disjoint.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\n" for index in range(40)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "runtime_disjoint_samples",
        ["--bfile", prefix, "--grm", full, "--pheno", disjoint, "--out", "runtime_disjoint_samples"],
        "no individual is in common among the input files.",
    )
    expect_runtime_error(
        "runtime_unknown_snp",
        ["--bfile", prefix, "--grm", full, "--pheno", pheno, "--extract-snp", "rs9999", "--out", "runtime_unknown_snp"],
        "cannot find the SNP",
    )

    single_prefix = Path(work) / "input" / "single_chrom"
    single_markers = [
        [sum(1 for _ in range(2) if (index * 7 + marker * 3) % 5 < 2) for index in range(40)] for marker in range(6)
    ]
    write_plink(single_prefix, single_markers, [1] * 6)
    single_pheno = Path(work) / "input" / "single.phen"
    single_pheno.write_text(
        "".join(f"F1\tI{index}\t{(index % 7) - 3.0}\n" for index in range(40)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "loco_runtime_single_chromosome",
        ["--bfile", single_prefix, "--pheno", single_pheno, "--out", "loco_runtime_single_chromosome"],
        "There is only one chromosome.",
        action="loco",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI MLMA differential matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "when omitted the legacy-side comparisons are skipped with an explicit notice",
    )
    args = parser.parse_args()
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "artifacts": check_artifacts,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI MLMA scenario: {args.scenario}")


if __name__ == "__main__":
    main()
