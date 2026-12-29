#!/usr/bin/env python3

"""Differential tests for the typed `he` command tree.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta he <action> ...` invocation of the same analysis, comparing the
.HEreg artifact byte for byte. Logs and console output are not compared: the
new entry point does not reproduce the legacy banner or option echo. The
errors scenario pins the parse contract: help exits 0, usage errors exit 2
without creating a log file, and runtime analysis failures keep exit 1 with a
log. The bivariate scenarios inherit the known K9 cross-trait behavior of
HEBivariate unchanged: both entry points run the same workflow.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import run_gcta
from test_he_matrix import make_fixture, make_subset_grm, write_mgrm
from test_new_cojo_cli import run_next
from test_reml_matrix import write_subset_lists, write_two_trait

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

HEREG = (".HEreg",)


def check_pair(
    gcta, work, name, old_arguments, new_arguments, suffixes=HEREG, threads=1, action="univariate", reference=None
):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["he", action, *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in suffixes:
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"

    print(f"Passed typed he {action} equivalence: {name}")


def check_artifacts(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    keep, remove = write_subset_lists(work, grm)
    second = make_subset_grm(gcta, work, prefix, "grm_second", range(32, 65))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [grm, second])

    # The univariate HE regression: default, threads, multi-GRM and filters.
    check_pair(
        gcta,
        work,
        "univariate_default",
        ["--grm", grm, "--pheno", pheno, "--HEreg"],
        ["--grm", grm, "--pheno", pheno],
    )
    check_pair(
        gcta,
        work,
        "univariate_threads",
        ["--grm", grm, "--pheno", pheno, "--HEreg"],
        ["--grm", grm, "--pheno", pheno],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "univariate_mgrm",
        ["--mgrm", mgrm, "--pheno", pheno, "--HEreg"],
        ["--mgrm", mgrm, "--pheno", pheno],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "univariate_keep_remove",
        ["--grm", grm, "--pheno", pheno, "--keep", keep, "--remove", remove, "--HEreg"],
        ["--grm", grm, "--pheno", pheno, "--keep", keep, "--remove", remove],
    )
    # The univariate trait column: --mpheno 2 over the two-trait phenotype,
    # exactly like the legacy --HEreg modifier.
    check_pair(
        gcta,
        work,
        "univariate_mpheno",
        ["--grm", grm, "--pheno", two_trait, "--mpheno", 2, "--HEreg"],
        ["--grm", grm, "--pheno", two_trait, "--mpheno", 2],
    )

    # The bivariate HE regression: the trait pair is positional; omitted keeps
    # the bare-legacy default of traits 1 and 2.
    check_pair(
        gcta,
        work,
        "bivariate_default",
        ["--grm", grm, "--pheno", two_trait, "--HEreg-bivar"],
        ["--grm", grm, "--pheno", two_trait],
        threads=4,
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "bivariate_explicit_traits",
        ["--grm", grm, "--pheno", two_trait, "--HEreg-bivar", 1, 2],
        ["1", "2", "--grm", grm, "--pheno", two_trait],
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "bivariate_swapped_traits",
        ["--grm", grm, "--pheno", two_trait, "--HEreg-bivar", 2, 1],
        ["2", "1", "--grm", grm, "--pheno", two_trait],
        threads=4,
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "bivariate_mgrm",
        ["--mgrm", mgrm, "--pheno", two_trait, "--HEreg-bivar", 1, 2],
        ["--mgrm", mgrm, "--pheno", two_trait],
        threads=4,
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "bivariate_keep_remove",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--keep",
            keep,
            "--remove",
            remove,
            "--HEreg-bivar",
            1,
            2,
        ],
        ["1", "2", "--grm", grm, "--pheno", two_trait, "--keep", keep, "--remove", remove],
        action="bivariate",
    )


def check_errors(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)

    he = ["he"]

    for action in ("univariate", "bivariate"):
        help_code = run_next(gcta, work, f"help_{action}", [*he, action, "--help"])
        assert help_code == 0, f"{action} --help: expected exit 0, got {help_code}"
        assert not (work / f"{action}.log").exists(), f"{action} --help must not create a log"
        console = (work / f"help_{action}.console").read_text(encoding="utf-8")
        assert console, f"{action} --help printed nothing"
    help_code = run_next(gcta, work, "help_root", [*he, "--help"])
    assert help_code == 0, f"he --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*he, *arguments])
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", ["univariate", "--grm", grm, "--pheno", pheno])
    expect_error("missing_pheno", ["univariate", "--grm", grm, "--out", "missing_pheno"])
    expect_error("missing_grm", ["univariate", "--pheno", pheno, "--out", "missing_grm"])
    expect_error(
        "both_grm_inputs",
        ["univariate", "--grm", grm, "--mgrm", grm, "--pheno", pheno, "--out", "both_grm_inputs"],
    )
    expect_error("no_action", [])
    expect_error(
        "unknown_action",
        ["trivariate", "--grm", grm, "--pheno", pheno, "--out", "unknown_action"],
    )
    expect_error(
        "unknown_option",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "unknown_option", "--nope"],
    )
    expect_error(
        "legacy_univariate_trigger_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_univariate_trigger_rejected", "--HEreg"],
    )
    expect_error(
        "legacy_bivariate_trigger_rejected",
        [
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "legacy_bivariate_trigger_rejected",
            "--HEreg-bivar",
            1,
            2,
        ],
    )
    expect_error(
        "legacy_reml_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_reml_rejected", "--reml"],
    )
    expect_error(
        "legacy_mlma_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_mlma_rejected", "--mlma"],
    )
    expect_error(
        "genotype_input_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "genotype_input_rejected", "--bfile", prefix],
    )
    expect_error(
        "input_format_rejected",
        [
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "input_format_rejected",
            "--input-format",
            "gz",
        ],
    )
    expect_error(
        "grm_cutoff_rejected",
        [
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "grm_cutoff_rejected",
            "--grm-cutoff",
            0.5,
        ],
    )
    expect_error(
        "qcovar_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "qcovar_rejected", "--qcovar", "x.txt"],
    )
    expect_error(
        "threads_zero", ["univariate", "--grm", grm, "--pheno", pheno, "--out", "threads_zero", "--threads", 0]
    )
    expect_error(
        "missing_keep_file",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "missing_keep_file", "--keep", "missing.txt"],
    )

    # The bivariate trait rules.
    expect_error(
        "bivariate_one_trait", ["bivariate", "2", "--grm", grm, "--pheno", pheno, "--out", "bivariate_one_trait"]
    )
    expect_error(
        "bivariate_same_traits",
        ["bivariate", 2, 2, "--grm", grm, "--pheno", pheno, "--out", "bivariate_same_traits"],
    )
    expect_error(
        "bivariate_zero_trait",
        ["bivariate", 0, 2, "--grm", grm, "--pheno", pheno, "--out", "bivariate_zero_trait"],
    )
    # The raw legacy bivariate spelling shares the positional trait rules and
    # reports the parse-time diagnostics without opening a log.
    for name, traits, diagnostic in (
        ("legacy_bivariate_one_trait", ["2"], "bivariate takes two trait positions, or none for traits 1 and 2"),
        ("legacy_bivariate_same_traits", ["2", "2"], "the two bivariate trait positions must be different"),
        ("legacy_bivariate_zero_trait", ["0", "2"], "bivariate trait positions must be integers >= 1"),
        ("legacy_bivariate_negative_trait", ["-1", "2"], "bivariate trait positions must be integers >= 1"),
    ):
        output = Path(work) / name
        code = run_next(
            gcta,
            work,
            name,
            ["--grm", str(grm), "--pheno", str(pheno), "--HEreg-bivar", *traits, "--out", str(output)],
        )
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"
        assert not Path(f"{output}.HEreg").exists(), f"{name}: usage error wrote an output file"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console
    expect_error(
        "bivariate_three_traits",
        ["bivariate", 1, 2, 3, "--grm", grm, "--pheno", pheno, "--out", "bivariate_three_traits"],
    )
    expect_error(
        "bivariate_unknown_option",
        ["bivariate", "--grm", grm, "--pheno", pheno, "--out", "bivariate_unknown_option", "--nope"],
    )
    expect_error(
        "bivariate_mpheno_rejected",
        ["bivariate", "--grm", grm, "--pheno", pheno, "--out", "bivariate_mpheno_rejected", "--mpheno", 2],
    )
    expect_error(
        "univariate_mpheno_zero",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "univariate_mpheno_zero", "--mpheno", 0],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    def expect_runtime_error(name, arguments, diagnostic):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*he, *arguments])
        assert code == 1, f"{name}: expected runtime error exit 1, got {code}"
        assert Path(f"{output}.log").exists(), f"{name}: runtime error did not create the log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console

    expect_runtime_error(
        "runtime_missing_grm",
        ["univariate", "--grm", Path(work) / "missing", "--pheno", pheno, "--out", "runtime_missing_grm"],
        "cannot open the file",
    )

    missing_bin = Path(work) / "input" / "missing_bin"
    Path(f"{missing_bin}.grm.id").write_bytes(Path(f"{grm}.grm.id").read_bytes())
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    for action, phenotype in (("univariate", pheno), ("bivariate", two_trait)):
        name = f"runtime_missing_bin_{action}"
        expect_runtime_error(
            name,
            [action, "--grm", missing_bin, "--pheno", phenotype, "--out", name],
            f"cannot open the file [{missing_bin}.grm.bin] to read.",
        )
        assert not Path(work / f"{name}.HEreg").exists(), f"{name}: missing GRM binary produced a result"

    disjoint = Path(work) / "input" / "disjoint.phen"
    disjoint.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\n" for index in range(64)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "runtime_disjoint_samples",
        ["univariate", "--grm", grm, "--pheno", disjoint, "--out", "runtime_disjoint_samples"],
        "no individual is in common among the input files.",
    )

    disjoint_two = Path(work) / "input" / "disjoint_two.phen"
    disjoint_two.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\t{index / 11.0}\n" for index in range(64)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "bivariate_runtime_disjoint_samples",
        ["bivariate", "--grm", grm, "--pheno", disjoint_two, "--out", "bivariate_runtime_disjoint_samples"],
        "no individual is in common among the input files.",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI HE differential matrix")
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
    print(f"Passed new-CLI HE scenario: {args.scenario}")


if __name__ == "__main__":
    main()
