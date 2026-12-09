#!/usr/bin/env python3

"""Differential tests for the typed `gcta64 gsmr`/`gcta64 mtcojo` trees.

Every artifacts scenario runs the legacy raw-flag invocation (through the
existing GSMR/mtCOJO scenario runners, which also keep pinning the numeric
oracles) and the `gcta64 gsmr ...`/`gcta64 mtcojo ...` invocation of the same
analysis in the same fixture directory, comparing the primary artifacts byte
for byte. Logs and console output are not compared: the new entry point does
not reproduce the legacy banner or option echo. The errors scenario pins the
parse contract: help exits 0, usage errors exit 2 without creating a log
file, and runtime analysis failures keep the legacy diagnostics with exit 1
and a log.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import run_gcta
from test_gsmr import make_fixture as make_gsmr_fixture
from test_gsmr import run_correlated, run_heidi
from test_gsmr import run_output as run_gsmr_output
from test_mtcojo import make_fixture as make_mtcojo_fixture
from test_mtcojo import run_beta_heidi_global, run_clump_ld_prune, run_qc_badsnps, run_reference_index_zero
from test_mtcojo import run_output as run_mtcojo_output
from test_new_cojo_cli import run_next

_REFERENCE = None

SCENARIOS = ("artifacts", "errors")

# (name, legacy runner, legacy runner options, new-CLI extra flags, compared
# artifact suffixes). The legacy runners write their outputs under fixed
# prefixes inside the scenario directory ("gsmr", "heidi", "correlated",
# "mtcojo"); the typed runs write under "next", so both stay readable for the
# byte comparison.
GSMR_SCENARIOS = (
    (
        "default",
        run_gsmr_output,
        {},
        "gsmr",
        ("--direction", "2", "--snp-min", "5", "--heidi-thresh", "0", "--effect-plot"),
        (".gsmr", ".eff_plot.gz"),
    ),
    (
        "compressed",
        run_gsmr_output,
        {"compressed_flip": True},
        "gsmr",
        ("--direction", "2", "--snp-min", "5", "--heidi-thresh", "0", "--effect-plot"),
        (".gsmr", ".eff_plot.gz"),
    ),
    ("heidi", run_heidi, {}, "heidi", ("--snp-min", "10"), (".gsmr", ".pleio_snps")),
    ("correlated", run_correlated, {}, "correlated", ("--snp-min", "5", "--heidi-thresh", "0"), (".gsmr",)),
)
MTCOJO_SCENARIOS = (
    ("default", run_mtcojo_output, {}, "mtcojo", (), (".mtcojo.cma",)),
    ("compressed", run_mtcojo_output, {"compressed_flip": True}, "mtcojo", (), (".mtcojo.cma",)),
    (
        "beta_heidi",
        run_beta_heidi_global,
        {},
        "mtcojo",
        ("--gsmr2-beta", "--snp-min", "5", "--heidi-thresh", "0", "0.3"),
        (".mtcojo.cma", ".pleio_snps"),
    ),
    (
        "clump",
        run_clump_ld_prune,
        {},
        "mtcojo",
        ("--clump-kb", "0", "--snp-min", "9", "--heidi-thresh", "0"),
        (".mtcojo.cma",),
    ),
    ("reference_zero", run_reference_index_zero, {}, "mtcojo", (), (".mtcojo.cma",)),
    ("qc", run_qc_badsnps, {}, "mtcojo", (), (".mtcojo.cma", ".badsnps")),
)
# The scenarios whose legacy fixture provides the external bxy file; the typed
# runs must reference the same file through --bxy-file.
MTCOJO_BXY = ("default", "compressed", "reference_zero", "qc")
FOUR_THREADS = ("default", "heidi")


def fixture_paths(work, mtcojo):
    prefix = work / "input" / "reference"
    paths = [prefix]
    if mtcojo:
        paths += [work / "traits.txt", work / "reference_ld", work / "regression_weights", work / "bxy.txt"]
    else:
        paths += [work / "exposures.txt", work / "outcomes.txt"]
    return paths


def run_next_gsmr(gcta, work, extra, threads):
    prefix, exposures, outcomes = fixture_paths(work, mtcojo=False)
    return run_gcta(
        gcta,
        work,
        "next",
        ["gsmr", exposures, outcomes, "--bfile", prefix, *extra],
        threads=threads,
        thread_flag="--threads",
    )


def run_next_mtcojo(gcta, work, extra, threads, with_bxy):
    prefix, traits, reference, weights, bxy = fixture_paths(work, mtcojo=True)
    arguments = ["mtcojo", traits, "--bfile", prefix, "--ref-ld-chr", reference, "--w-ld-chr", weights]
    if with_bxy:
        arguments += ["--bxy-file", bxy]
    return run_gcta(
        gcta,
        work,
        "next",
        [*arguments, *extra],
        threads=threads,
        thread_flag="--threads",
    )


def compare_artifacts(work, legacy_name, suffixes):
    for suffix in suffixes:
        old_path = Path(f"{work / legacy_name}{suffix}")
        new_path = Path(f"{work / 'next'}{suffix}")
        assert old_path.is_file(), f"missing legacy artifact {old_path}"
        assert new_path.is_file(), f"missing typed artifact {new_path}"
        assert old_path.read_bytes() == new_path.read_bytes(), f"{old_path} != {new_path}"


def check_artifacts(gcta, work):
    for threads in (1, 4):
        root = work / f"threads_{threads}"
        for name, runner, legacy_options, legacy_name, extra, suffixes in GSMR_SCENARIOS:
            if threads == 4 and name not in FOUR_THREADS:
                continue
            scenario = root / name
            runner(gcta, scenario, threads, **legacy_options)
            run_next_gsmr(gcta, scenario, extra, threads)
            compare_artifacts(scenario, legacy_name, suffixes)
            print(f"Passed typed gsmr equivalence: {name} at {threads} thread(s)")
        for name, runner, legacy_options, legacy_name, extra, suffixes in MTCOJO_SCENARIOS:
            if threads == 4 and name not in FOUR_THREADS:
                continue
            scenario = root / name
            with_bxy = name in MTCOJO_BXY
            runner(gcta, scenario, threads, **legacy_options)
            run_next_mtcojo(gcta, scenario, extra, threads, with_bxy)
            compare_artifacts(scenario, legacy_name, suffixes)
            print(f"Passed typed mtcojo equivalence: {name} at {threads} thread(s)")


def check_errors(gcta, work):
    for command in ("gsmr", "mtcojo"):
        code = run_next(gcta, work, f"help_{command}", [command, "--help"])
        assert code == 0, f"{command} --help: expected exit 0, got {code}"
        assert not (work / f"{command}.log").exists(), f"{command} --help must not create a log"
        console = (work / f"help_{command}.console").read_text(encoding="utf-8")
        assert console, f"{command} --help printed nothing"
        assert "Analysis started" not in console, f"{command} --help printed the analysis banner"
        assert "--ref-ld-chr" in console and "--heidi-thresh" in console
    assert "--direction" in (work / "help_gsmr.console").read_text(encoding="utf-8")
    assert "--direction" not in (work / "help_mtcojo.console").read_text(encoding="utf-8")

    exposure = work / "exposure.txt"
    outcome = work / "outcome.txt"
    traits = work / "traits.txt"
    for path in (exposure, outcome, traits):
        path.write_text("EXP x.ma\n", encoding="utf-8")
    ld_dir = work / "ld"
    ld_dir.mkdir(parents=True, exist_ok=True)

    def usage(name, arguments):
        code = run_next(gcta, work, name, arguments)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{work / name}.log").exists(), f"{name}: usage error created a log file"

    base = ["gsmr", exposure, outcome, "--bfile", "data"]
    mtcojo_base = ["mtcojo", traits, "--bfile", "data", "--ref-ld-chr", ld_dir, "--w-ld-chr", ld_dir]
    usage("missing_out", [*base, "--snp-min", "5"])
    usage("mtcojo_missing_out", ["mtcojo", traits, "--bfile", "data"])
    usage("missing_positionals", ["gsmr", exposure, "--bfile", "data", "--out", "missing_positionals"])
    usage("missing_bfile", ["gsmr", exposure, outcome, "--out", "missing_bfile"])
    usage("mtcojo_missing_ld", ["mtcojo", traits, "--bfile", "data", "--out", "mtcojo_missing_ld"])
    usage("unknown_option", [*base, "--out", "unknown_option", "--nope"])
    usage("extra_positional", [*base, "--out", "extra_positional", "junk"])
    # The legacy triggers and spellings are not offered.
    usage("legacy_gsmr_trigger", [*base, "--out", "legacy_gsmr_trigger", "--gsmr-file", exposure, outcome])
    usage("legacy_mtcojo_trigger", [*mtcojo_base, "--out", "legacy_mtcojo_trigger", "--mtcojo-file", traits])
    usage("legacy_direction", [*base, "--out", "legacy_direction", "--gsmr-direction", "2"])
    usage("legacy_sample_overlap", [*base, "--out", "legacy_sample_overlap", "--gsmr-so", "0"])
    usage("legacy_snp_alias", [*base, "--out", "legacy_snp_alias", "--gsmr-snp", "5"])
    usage("legacy_bxy", [*mtcojo_base, "--out", "legacy_bxy", "--mtcojo-bxy", "bxy.txt"])
    # The discontinued legacy spellings.
    usage("obsolete_gsmr_alg", [*base, "--out", "obsolete_gsmr_alg", "--gsmr-alg", "0"])
    usage("obsolete_heidi_snp", [*base, "--out", "obsolete_heidi_snp", "--heidi-snp", "5"])
    usage("obsolete_clump_p1", [*base, "--out", "obsolete_clump_p1", "--clump-p1", "1e-5"])
    # The mtCOJO command never reads the GSMR-only knobs.
    usage("mtcojo_direction_noop", [*mtcojo_base, "--out", "mtcojo_direction_noop", "--direction", "1"])
    # NaN and infinity on the real thresholds.
    usage("diff_freq_nan", [*base, "--out", "diff_freq_nan", "--diff-freq", "nan"])
    usage("gwas_thresh_inf", [*base, "--out", "gwas_thresh_inf", "--gwas-thresh", "inf"])
    usage("heidi_nan", [*base, "--out", "heidi_nan", "--heidi-thresh", "nan"])
    usage("mtcojo_heidi_inf", [*mtcojo_base, "--out", "mtcojo_heidi_inf", "--heidi-thresh", "inf"])
    # Ranges and the sample-overlap interactions.
    usage("snp_min_negative", [*base, "--out", "snp_min_negative", "--snp-min", "-1"])
    usage("clump_kb_above_ceiling", [*base, "--out", "clump_kb_above_ceiling", "--clump-kb", "1000001"])
    usage("direction_out_of_range", [*base, "--out", "direction_out_of_range", "--direction", "3"])
    usage("threads_zero", [*base, "--out", "threads_zero", "--threads", "0"])
    usage("ldsc_without_ld", [*base, "--out", "ldsc_without_ld", "--sample-overlap", "0"])
    usage("ld_without_ldsc", [*base, "--out", "ld_without_ldsc", "--ref-ld-chr", ld_dir, "--w-ld-chr", ld_dir])
    usage("one_ld_directory", [*base, "--out", "one_ld_directory", "--ref-ld-chr", ld_dir])

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    prefix, exposures, outcomes = make_gsmr_fixture(work / "runtime")
    code = run_next(
        gcta,
        work,
        "runtime_snp_shortfall",
        [
            "gsmr",
            exposures,
            outcomes,
            "--bfile",
            prefix,
            "--snp-min",
            "100",
            "--out",
            work / "runtime_snp_shortfall",
            "--threads",
            "1",
        ],
    )
    assert code == 1, f"runtime shortfall: expected exit 1, got {code}"
    assert Path(f"{work / 'runtime_snp_shortfall'}.log").is_file()
    console = (work / "runtime_snp_shortfall.console").read_text(encoding="utf-8")
    assert "not enough SNPs to perform the GSMR analysis" in console, console

    code = run_next(
        gcta,
        work,
        "runtime_missing_reference",
        [
            "gsmr",
            exposures,
            outcomes,
            "--bfile",
            work / "input" / "absent_reference",
            "--out",
            work / "runtime_missing_reference",
            "--threads",
            "1",
        ],
    )
    assert code == 1, f"runtime missing reference: expected exit 1, got {code}"
    assert Path(f"{work / 'runtime_missing_reference'}.log").is_file()

    prefix, traits, bxy, _, _ = make_mtcojo_fixture(work / "runtime_mtcojo")
    empty_reference = work / "runtime_mtcojo" / "empty_reference"
    empty_weights = work / "runtime_mtcojo" / "empty_weights"
    empty_reference.mkdir(exist_ok=True)
    empty_weights.mkdir(exist_ok=True)
    code = run_next(
        gcta,
        work,
        "runtime_mtcojo_missing_ld",
        [
            "mtcojo",
            traits,
            "--bfile",
            prefix,
            "--bxy-file",
            bxy,
            "--ref-ld-chr",
            empty_reference,
            "--w-ld-chr",
            empty_weights,
            "--out",
            work / "runtime_mtcojo_missing_ld",
            "--threads",
            "1",
        ],
    )
    assert code == 1, f"mtCOJO runtime missing LD: expected exit 1, got {code}"
    assert Path(f"{work / 'runtime_mtcojo_missing_ld'}.log").is_file()
    console = (work / "runtime_mtcojo_missing_ld.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console, console

    print("Passed new-CLI MR error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI GSMR/mtCOJO differential matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the mr/eqtl scenarios are typed-only",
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
    print(f"Passed new-CLI MR scenario: {args.scenario}")


if __name__ == "__main__":
    main()
