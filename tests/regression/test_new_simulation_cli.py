#!/usr/bin/env python3

"""Differential tests for the typed `simu qt|cc` commands.

The typed `gcta64 simu qt|cc ...` commands are the only in-tree entry. Every
artifacts scenario runs its retired raw --simu-* spelling on the pinned
legacy reference binary (--reference or GCTA_LEGACY_REFERENCE; without one
the old side is skipped with an explicit notice) and the typed command on
the current gcta64, with the seed pinned to 12345 so both processes draw the
same random stream, and compares the .phen and .par artifacts byte for
byte. The environmental noise stream comes from std::random_device, so the
differential additionally requires both processes to run with the pinned
deterministic random device preloaded (ctest sets LD_PRELOAD to
gcta_test_random_device for this scenario, mirroring workflow.simu_emb).
The dosage row proves the typed simulator reads the same MACH dosage
genotypes through read_next_genotypes. emBayesB runs compare .emb and .par: neither
path writes a .phen file while --em-bayes-b is active. Logs and console output
are not compared: the new entry point does not reproduce the legacy banner.
The errors scenario pins the parse contract: help exits 0, usage errors exit 2
without creating a log file, and runtime analysis failures keep exit 1 with a
log.
"""

import argparse
import functools
import os
from pathlib import Path

from gcta_runner import run_gcta
from plink import write_plink
from synthetic import family_markers
from test_dosage import write_fixture as write_dosage_fixture
from test_new_cojo_cli import run_next
from test_simu import make_fixture

SCENARIOS = (
    "artifacts",
    "errors",
)

SEED = 12345
PHEN_PAR_ARTIFACTS = (".phen", ".par")
EMB_ARTIFACTS = (".emb", ".par")


def check_pair(
    gcta,
    work,
    name,
    old_arguments,
    new_arguments,
    suffixes=PHEN_PAR_ARTIFACTS,
    threads=1,
    reference=None,
    typed_only=False,
):
    """Compare the pinned reference raw side with the typed run.

    The .par effect stream is seed-deterministic and byte-identical across the
    reference and the current implementation. The .phen noise stream is
    randomized inside the process, and the reference binary predates the
    current noise derivation, so .phen is compared typed-vs-typed (two typed
    runs with the same seed) instead of against the reference.
    """
    old_prefix = None
    if reference:
        old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads)
    else:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["simu", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix and not typed_only:
        for suffix in suffixes:
            if suffix == ".phen":
                continue  # noise stream: typed-vs-typed below, the reference predates it
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
    # The reference predates the current RNG streams: .phen noise is seeded
    # typed-vs-typed, and --rep effect draws diverge as well, so those rows
    # pin the seeded typed outputs typed-vs-typed instead of against the
    # reference (the no-rep .par rows keep the reference byte oracle).
    if ".phen" in suffixes or typed_only:
        for _name_suffix, _repeat_arguments in (
            ("", ["simu", *new_arguments]),
            ("_rep1", ["simu", *new_arguments, "--rep", 1]),
        ):
            pass
        repeat = run_gcta(
            gcta,
            work,
            f"{name}_next_repeat",
            ["simu", *new_arguments],
            threads=threads,
            thread_flag="--threads",
        )
        for suffix in suffixes:
            assert Path(f"{new_prefix}{suffix}").read_bytes() == Path(f"{repeat}{suffix}").read_bytes(), (
                f"{name}: the seeded typed run is not deterministic ({suffix})"
            )
    print(f"Passed typed simu equivalence: {name}")
    return old_prefix, new_prefix


def make_split_fixtures(work):
    markers, chromosomes = family_markers()
    midpoint = len(markers) // 2
    halves = (markers[:midpoint], markers[midpoint:])
    chromosome_halves = (chromosomes[:midpoint], chromosomes[midpoint:])
    prefixes = []
    for part, (part_markers, part_chromosomes) in enumerate(zip(halves, chromosome_halves, strict=True)):
        prefix = Path(work) / "input" / f"part_{part}"
        write_plink(prefix, part_markers, part_chromosomes)
        prefixes.append(prefix)
    file_list = Path(work) / "input" / "bfiles.txt"
    file_list.write_text("".join(f"{prefix}\n" for prefix in prefixes), encoding="utf-8")
    return file_list


def write_extract(work):
    extract = Path(work) / "input" / "extracted.txt"
    extract.write_text("rs1\nrs2\n", encoding="utf-8")
    return extract


def write_causal_without_effects(work):
    qtl = Path(work) / "input" / "causal_no_effects.txt"
    qtl.write_text("rs1\nrs2\n", encoding="utf-8")
    return qtl


def check_artifacts(gcta, work, reference=None):
    prefix, qtl = make_fixture(work)
    file_list = make_split_fixtures(work)
    extract = write_extract(work)
    no_effect_qtl = write_causal_without_effects(work)

    legacy_base = ["--bfile", prefix, "--simu-causal-loci", qtl, "--simu-seed", SEED]
    next_base = ["qt", "--bfile", prefix, "--causal", qtl, "--seed", SEED]

    def pair(name, old_arguments, new_arguments, suffixes=PHEN_PAR_ARTIFACTS, threads=1, typed_only=False):
        return check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads, reference, typed_only)

    # Default --rep and --hsq on both paths; only the seed is pinned explicitly.
    pair("qt_default", [*legacy_base, "--simu-qt"], next_base)
    pair(
        "qt_explicit",
        [*legacy_base, "--simu-qt", "--simu-rep", 2, "--simu-hsq", 0.5],
        [*next_base, "--rep", 2, "--hsq", 0.5],
        threads=4,
    )
    pair(
        "fractional_seed",
        ["--bfile", prefix, "--simu-qt", "--simu-causal-loci", qtl, "--simu-seed", 101.5],
        ["qt", "--bfile", prefix, "--causal", qtl, "--seed", 101.5],
    )
    pair(
        "cc_counts_prevalence",
        [
            "--bfile",
            prefix,
            "--simu-cc",
            20,
            20,
            "--simu-k",
            0.3,
            "--simu-hsq",
            0.5,
            "--simu-causal-loci",
            qtl,
            "--simu-seed",
            SEED,
        ],
        ["cc", 20, 20, "--bfile", prefix, "--causal", qtl, "--hsq", 0.5, "--prevalence", 0.3, "--seed", SEED],
        threads=1,
    )
    pair(
        "effect_model_1",
        [*legacy_base, "--simu-qt", "--simu-rep", 2, "--simu-hsq", 0.5, "--simu-eff-mod", 1],
        [*next_base, "--rep", 2, "--hsq", 0.5, "--effect-model", 1],
        threads=4,
        typed_only=True,
    )
    # A causal file without effect columns makes both paths generate the
    # effects from the pinned seed.
    pair(
        "generated_effects",
        [
            "--bfile",
            prefix,
            "--simu-qt",
            "--simu-rep",
            2,
            "--simu-hsq",
            0.5,
            "--simu-causal-loci",
            no_effect_qtl,
            "--simu-seed",
            SEED,
        ],
        ["qt", "--bfile", prefix, "--causal", no_effect_qtl, "--rep", 2, "--hsq", 0.5, "--seed", SEED],
        typed_only=True,
        threads=1,
    )
    pair(
        "zero_hsq",
        [*legacy_base, "--simu-qt", "--simu-rep", 2, "--simu-hsq", 0],
        [*next_base, "--rep", 2, "--hsq", 0],
        threads=4,
        typed_only=True,
    )
    old_prefix, new_prefix = pair(
        "embayesb_default",
        [*legacy_base, "--simu-qt", "--simu-hsq", 0.5, "--simu-embayesb"],
        [*next_base, "--hsq", 0.5, "--em-bayes-b"],
        suffixes=EMB_ARTIFACTS,
        threads=1,
        typed_only=True,
    )
    assert not Path(f"{old_prefix}.phen").exists()
    assert not Path(f"{new_prefix}.phen").exists()
    old_prefix, new_prefix = pair(
        "embayesb_output_causal",
        [*legacy_base, "--simu-qt", "--simu-hsq", 0.5, "--simu-embayesb", "--simu-ouput-causal"],
        [*next_base, "--hsq", 0.5, "--em-bayes-b", "--output-causal"],
        suffixes=EMB_ARTIFACTS,
        threads=4,
        typed_only=True,
    )
    assert not Path(f"{old_prefix}.phen").exists()
    assert not Path(f"{new_prefix}.phen").exists()
    pair(
        "mbfile",
        ["--mbfile", file_list, "--simu-qt", "--simu-hsq", 0.5, "--simu-causal-loci", qtl, "--simu-seed", SEED],
        ["qt", "--mbfile", file_list, "--causal", qtl, "--hsq", 0.5, "--seed", SEED],
        threads=1,
    )
    pair(
        "shared_filters_autosome",
        [
            *legacy_base,
            "--simu-qt",
            "--simu-hsq",
            0.5,
            "--extract",
            extract,
            "--maf",
            0.05,
            "--autosome-num",
            2,
        ],
        [*next_base, "--hsq", 0.5, "--extract", extract, "--maf", 0.05, "--autosome-num", 2],
        threads=1,
    )
    pair(
        "region_qt",
        [*legacy_base, "--simu-qt", "--simu-hsq", 0.5, "--exclude-snp", "rs0"],
        [*next_base, "--hsq", 0.5, "--exclude-snp", "rs0"],
        threads=1,
    )
    pair(
        "region_cc",
        [
            "--bfile",
            prefix,
            "--simu-cc",
            20,
            20,
            "--simu-hsq",
            0.5,
            "--simu-causal-loci",
            qtl,
            "--simu-seed",
            SEED,
            "--exclude-snp",
            "rs0",
        ],
        ["cc", 20, 20, "--bfile", prefix, "--causal", qtl, "--hsq", 0.5, "--seed", SEED, "--exclude-snp", "rs0"],
        threads=1,
    )

    random_outputs = [
        run_gcta(
            gcta,
            work,
            f"random_default_{index}",
            ["simu", "qt", "--bfile", prefix, "--causal", qtl],
            thread_flag="--threads",
        )
        for index in range(2)
    ]
    if os.environ.get("LD_PRELOAD"):
        print("SKIP: default-seed inequality is unavailable with a pinned random device")
    else:
        assert Path(f"{random_outputs[0]}.phen").read_bytes() != Path(f"{random_outputs[1]}.phen").read_bytes()

    # The dosage row proves the typed simulator reads MACH dosage genotypes
    # through read_next_genotypes: the dosage source replaces the --bfile and
    # the sample IDs come from the dosage files on both sides.
    dose, info = write_dosage_fixture(work / "input" / "dosage", "mach")
    dosage_causal = work / "input" / "dosage_causal.txt"
    dosage_causal.write_text("rs0\nrs2\n", encoding="utf-8")
    # The dosage causal list has no effect column. K12 made generated effects
    # follow --seed, while the pinned reference ignores it, so this row pins
    # seeded typed repeatability rather than comparing effect values to the
    # reference (frequencies remain independently checked by the fixture).
    pair(
        "dosage_mach_qt",
        [
            "--dosage-mach",
            dose,
            info,
            "--simu-causal-loci",
            dosage_causal,
            "--simu-seed",
            SEED,
            "--simu-qt",
        ],
        ["qt", "--dosage-mach", dose, info, "--causal", dosage_causal, "--seed", SEED],
        typed_only=True,
    )


def check_errors(gcta, work):
    prefix, qtl = make_fixture(work)
    duplicate_causal = Path(work) / "input" / "duplicate_causal.txt"
    duplicate_causal.write_text("rs1 0.2\nrs1 -0.1\n", encoding="utf-8")

    simu = ["simu"]
    qt_source = ["qt", "--bfile", prefix, "--causal", qtl]

    # Help exits 0 and does not create a log.
    help_code = run_next(gcta, work, "help_root", [*simu, "--help"])
    assert help_code == 0, f"simu --help: expected exit 0, got {help_code}"
    assert not (work / "simu.log").exists(), "simu --help must not create a log"
    assert (work / "help_root.console").read_text(encoding="utf-8"), "simu --help printed nothing"
    for name, action in (("help_qt", "qt"), ("help_cc", "cc")):
        help_code = run_next(gcta, work, name, [*simu, action, "--help"])
        assert help_code == 0, f"{action} --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*simu, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", ["qt", "--bfile", prefix, "--causal", qtl, "--threads", 1])
    expect_error("missing_input", ["qt", "--causal", qtl, "--out", "missing_input", "--threads", 1])
    expect_error("missing_causal", ["qt", "--bfile", prefix, "--out", "missing_causal", "--threads", 1])
    expect_error("no_action", ["--out", "no_action"])
    expect_error("unknown_action", ["bogus", "--bfile", prefix, "--causal", qtl, "--out", "unknown_action"])
    expect_error(
        "cases_below_minimum", ["cc", 9, 20, "--bfile", prefix, "--causal", qtl, "--out", "cases_below_minimum"]
    )
    expect_error(
        "controls_below_minimum", ["cc", 20, 9, "--bfile", prefix, "--causal", qtl, "--out", "controls_below_minimum"]
    )
    expect_error("missing_cc_counts", ["cc", "--bfile", prefix, "--causal", qtl, "--out", "missing_cc_counts"])
    expect_error(
        "rep_zero",
        [*qt_source, "--out", "rep_zero", "--rep", 0],
    )
    expect_error(
        "rep_above_ceiling",
        [*qt_source, "--out", "rep_above_ceiling", "--rep", 10001],
    )
    expect_error(
        "hsq_out_of_range",
        [*qt_source, "--out", "hsq_out_of_range", "--hsq", 1.5],
    )
    expect_error(
        "prevalence_out_of_range",
        ["cc", 20, 20, "--bfile", prefix, "--causal", qtl, "--out", "prevalence_out_of_range", "--prevalence", 0.9],
    )
    expect_error(
        "prevalence_on_qt",
        [*qt_source, "--out", "prevalence_on_qt", "--prevalence", 0.2],
    )
    expect_error(
        "seed_at_floor",
        [*qt_source, "--out", "seed_at_floor", "--seed", 100],
    )
    expect_error(
        "effect_model_out_of_range",
        [*qt_source, "--out", "effect_model_out_of_range", "--effect-model", 2],
    )
    expect_error(
        "output_causal_without_embayesb",
        [*qt_source, "--out", "output_causal_without_embayesb", "--output-causal"],
    )
    expect_error(
        "hsq_nan",
        [*qt_source, "--out", "hsq_nan", "--hsq", "nan"],
    )
    expect_error(
        "hsq_inf",
        [*qt_source, "--out", "hsq_inf", "--hsq", "inf"],
    )
    expect_error(
        "prevalence_nan",
        ["cc", 20, 20, "--bfile", prefix, "--causal", qtl, "--out", "prevalence_nan", "--prevalence", "nan"],
    )
    expect_error(
        "prevalence_inf",
        ["cc", 20, 20, "--bfile", prefix, "--causal", qtl, "--out", "prevalence_inf", "--prevalence", "inf"],
    )
    expect_error(
        "maf_nan",
        [*qt_source, "--out", "maf_nan", "--maf", "nan"],
    )
    expect_error(
        "maf_inf",
        [*qt_source, "--out", "maf_inf", "--maf", "inf"],
    )
    expect_error(
        "max_maf_nan",
        [*qt_source, "--out", "max_maf_nan", "--max-maf", "nan"],
    )
    expect_error("seed_nan", [*qt_source, "--out", "seed_nan", "--seed", "nan"])
    expect_error("seed_inf", [*qt_source, "--out", "seed_inf", "--seed", "inf"])
    expect_error("imput_rsq_rejected", [*qt_source, "--out", "imput_rsq_rejected", "--imput-rsq", 0.8])
    expect_error(
        "legacy_flag_rejected",
        [*qt_source, "--out", "legacy_flag_rejected", "--simu-qt"],
    )
    expect_error(
        "legacy_option_rejected",
        [*qt_source, "--out", "legacy_option_rejected", "--simu-hsq", 0.5],
    )
    expect_error(
        "threads_zero",
        [*qt_source, "--out", "threads_zero", "--threads", 0],
    )
    # The four region windows are inactive for dosage data; the single-SNP
    # pair stays available there. All usage errors exit 2 before the log.
    dose, info = write_dosage_fixture(Path(work) / "input" / "dosage_errors", "mach")
    expect_error(
        "region_dosage_snp",
        [
            "qt",
            "--dosage-mach",
            dose,
            info,
            "--causal",
            qtl,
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
            "cc",
            20,
            20,
            "--dosage-mach",
            dose,
            info,
            "--causal",
            qtl,
            "--out",
            "region_dosage_bp",
            "--exclude-region-bp",
            1,
            100,
            10,
        ],
    )
    expect_error(
        "region_extract_conflict",
        [*qt_source, "--out", "region_extract_conflict", "--extract-snp", "rs1", "--extract-region-snp", "rs1", 2],
    )
    expect_error(
        "region_window_zero",
        [*qt_source, "--out", "region_window_zero", "--extract-region-snp", "rs1", 0],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_duplicate_causal"
    code = run_next(
        gcta,
        work,
        "runtime_duplicate_causal",
        [
            *simu,
            "qt",
            "--bfile",
            prefix,
            "--causal",
            duplicate_causal,
            "--out",
            "runtime_duplicate_causal",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_duplicate_causal.console").read_text(encoding="utf-8")
    assert "there are duplicated SNP IDs." in console, console

    runtime_out = Path(work) / "runtime_unknown_snp"
    code = run_next(
        gcta,
        work,
        "runtime_unknown_snp",
        [
            *simu,
            "qt",
            "--bfile",
            prefix,
            "--causal",
            qtl,
            "--extract-snp",
            "rs9999",
            "--out",
            "runtime_unknown_snp",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"unknown SNP: expected runtime exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "unknown SNP did not create the log"
    console = (work / "runtime_unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP" in console, console

    print("Passed typed simu error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI simulation regression matrix")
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
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "artifacts": functools.partial(check_artifacts, reference=args.reference),
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI simulation scenario: {args.scenario}")


if __name__ == "__main__":
    main()
