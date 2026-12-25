#!/usr/bin/env python3

"""Differential tests for the typed `ld` command tree.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta ld ...` invocation of the same analysis and compares the
primary artifacts byte for byte. A numeric `.ld` table that differs after the
exact compare falls back to a whole-table numeric compare at written precision;
binary artifacts keep the exact requirement. Logs and console output are not
compared: the new entry point does not reproduce the legacy banner or footer.
The errors scenario pins the parse contract: help exits 0, usage errors exit 2
without creating a log file, and runtime analysis failures keep exit 1.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import assert_compute_device_line, assert_tables_close, run_gcta
from legacy_fixtures import LD_MARKERS
from plink import synthetic_markers, write_plink
from synthetic import family_markers
from test_new_cojo_cli import run_next

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

BLOCK_ARTIFACTS = (".rsq.ld", ".r.ld", ".snp.ld")
PRUNE_ARTIFACTS = (".prune.in",)
SCORE_ARTIFACTS = (".score.ld",)
DOMINANCE_SCORE_ARTIFACTS = (".d.score.ld",)
MULTI_ARTIFACTS = (".multi_score.ld",)
DOMINANCE_MULTI_ARTIFACTS = (".d.multi_score.ld",)
MAX_ARTIFACTS = (".max_rsq.ld",)
DOMINANCE_MAX_ARTIFACTS = (".d.max_rsq.ld",)
MATRIX_ARTIFACTS = (".zld",)


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, reference=None):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["ld", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in suffixes:
            old_path = Path(f"{old_prefix}{suffix}")
            new_path = Path(f"{new_prefix}{suffix}")
            old_bytes = old_path.read_bytes()
            new_bytes = new_path.read_bytes()
            if old_bytes == new_bytes:
                continue
            # Vector-ISA rounding can move the last printed digit of a derived
            # LD statistic; compare the whole text table at written precision.
            # Binary artifacts still require exact identity.
            assert suffix.endswith(".ld"), f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
            assert_tables_close(new_path, old_path, rel_tol=5e-6, abs_tol=1e-6)

    if new_arguments[0] in ("prune", "score", "matrix"):
        device = new_arguments[new_arguments.index("--device") + 1] if "--device" in new_arguments else "cpu"
        gpu_id = int(new_arguments[new_arguments.index("--gpu-id") + 1]) if "--gpu-id" in new_arguments else None
        assert_compute_device_line(f"{new_prefix}.log", device=device, gpu_id=gpu_id)
    else:
        # blocks, score-multi, score-region and max-rsq do not accept --device.
        assert_compute_device_line(f"{new_prefix}.log", device=None)

    print(f"Passed typed ld equivalence: {name}")


def write_ld_fixture(work):
    prefix = Path(work) / "input" / "ld"
    write_plink(prefix, LD_MARKERS)
    return prefix


def write_target(work):
    target = Path(work) / "input" / "target.txt"
    target.write_text("rs1\n", encoding="utf-8")
    return target


def write_sets(work):
    filenames = []
    for set_index, group in enumerate(((0, 1), (2, 3))):
        filename = Path(work) / "input" / f"set{set_index}.txt"
        filename.write_text("".join(f"rs{index}\n" for index in group), encoding="utf-8")
        filenames.append(filename)
    sets = Path(work) / "input" / "sets.txt"
    sets.write_text("".join(f"{filename.resolve()}\n" for filename in filenames), encoding="utf-8")
    return sets


def write_extract(work):
    extract = Path(work) / "input" / "extracted.txt"
    extract.write_text("rs0\nrs2\n", encoding="utf-8")
    return extract


def write_mbfile(work, prefix):
    # Single-entry multi-file list; the legacy --mbfile reader accepts it and
    # the LD matrix must not care where the prefixes come from.
    mbfile = Path(work) / "input" / "mbfile.txt"
    mbfile.write_text(f"{prefix.resolve()}\n", encoding="utf-8")
    return mbfile


def write_region_fixture(work):
    # Several chromosomes with enough SNPs per region; a single small
    # chromosome would fail with "no region contains at least 3 SNPs".
    markers, chromosomes = family_markers(32, 99)
    prefix = Path(work) / "input" / "region"
    write_plink(prefix, markers, chromosomes)
    return prefix


def write_score_file(gcta, work, region_prefix):
    score = run_gcta(
        gcta,
        work,
        "score_input",
        ["ld", "score", "--bfile", region_prefix, "--window-kb", 1000],
        thread_flag="--threads",
    )
    return Path(f"{score}.score.ld")


def write_max_fixture(work):
    # max-rsq needs more SNPs and samples than the tiny LD fixture: the block
    # cap is 0.3 * sample count and the 4-SNP 8-sample fixture is below the
    # working minimum of the legacy oracle.
    prefix = Path(work) / "input" / "max"
    write_plink(prefix, synthetic_markers(40, 9))
    return prefix


def write_tiny_fixture(work):
    prefix = Path(work) / "input" / "tiny"
    write_plink(prefix, LD_MARKERS[:2])
    return prefix


def write_dosage_fixture(work):
    # MACH dosage fixture over the LD markers; the LD-pruning oracle runs on
    # it because the legacy dosage score reader is not exercised anywhere.
    directory = Path(work) / "input" / "dosage"
    directory.mkdir(parents=True, exist_ok=True)
    dose = directory / "mach.dose"
    info = directory / "mach.info"
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE " + " ".join(str(marker[sample]) for marker in LD_MARKERS) + "\n"
            for sample in range(len(LD_MARKERS[0]))
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(len(LD_MARKERS))),
        encoding="utf-8",
    )
    return dose, info


def check_artifacts(gcta, work):
    prefix = write_ld_fixture(work)
    target = write_target(work)
    sets = write_sets(work)
    extract = write_extract(work)
    region_prefix = write_region_fixture(work)
    score_file = write_score_file(gcta, work, region_prefix)
    dose, info = write_dosage_fixture(work)
    max_prefix = write_max_fixture(work)

    bfile = ("--bfile", prefix)
    region_bfile = ("--bfile", region_prefix)
    legacy_window = ("--ld-wind", 1000)
    new_window = ("--window-kb", 1000)
    mbfile = write_mbfile(work, prefix)

    check_pair(
        gcta,
        work,
        "blocks_default",
        [*bfile, "--ld", target, *legacy_window],
        ["blocks", target, *bfile, *new_window],
        BLOCK_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "blocks_alpha",
        [*bfile, "--ld", target, *legacy_window, "--ld-sig", 1.0],
        ["blocks", target, *bfile, *new_window, "--alpha", 1.0],
        BLOCK_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "blocks_include_q",
        [*bfile, "--ld", target, *legacy_window, "--ld-i"],
        ["blocks", target, *bfile, *new_window, "--include-q"],
        BLOCK_ARTIFACTS,
    )
    # The shared region filters: every six-action LD workflow row accepts
    # them, and the primary artifact stays byte-identical to the legacy run.
    check_pair(
        gcta,
        work,
        "blocks_region",
        [*bfile, "--ld", target, *legacy_window, "--exclude-snp", "rs0"],
        ["blocks", target, *bfile, *new_window, "--exclude-snp", "rs0"],
        BLOCK_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "prune_region",
        [*bfile, "--ld-pruning", 0.5, *legacy_window, "--exclude-snp", "rs0"],
        ["prune", 0.5, *bfile, *new_window, "--exclude-snp", "rs0"],
        PRUNE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "score_region",
        [*bfile, "--ld-score", *legacy_window, "--exclude-snp", "rs0"],
        ["score", *bfile, *new_window, "--exclude-snp", "rs0"],
        SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "multi_region",
        [*bfile, "--ld-score-multi", sets, *legacy_window, "--exclude-snp", "rs0"],
        ["score-multi", sets, *bfile, *new_window, "--exclude-snp", "rs0"],
        MULTI_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "region_region",
        [*region_bfile, "--ld-score-region", *legacy_window, "--exclude-snp", "rs0"],
        ["score-region", *region_bfile, *new_window, "--exclude-snp", "rs0"],
        SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "max_rsq_region",
        ("--bfile", max_prefix, "--ld-max-rsq", *legacy_window, "--exclude-snp", "rs0"),
        ["max-rsq", "--bfile", max_prefix, *new_window, "--exclude-snp", "rs0"],
        MAX_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "prune_default",
        [*bfile, "--ld-pruning", 0.5, *legacy_window],
        ["prune", 0.5, *bfile, *new_window],
        PRUNE_ARTIFACTS,
    )
    # The legacy pruning window has its own flag spelling; the shared sample
    # and marker filters are spelled identically on both sides.
    check_pair(
        gcta,
        work,
        "prune_filters",
        [*bfile, "--ld-pruning", 0.5, "--ld-pruning-wind", 1000, "--extract", extract, "--maf", 0.1],
        ["prune", 0.5, *bfile, *new_window, "--extract", extract, "--maf", 0.1],
        PRUNE_ARTIFACTS,
        threads=4,
    )
    # Neither side passes a window flag: the legacy default (10 Mb) and the
    # new --window-kb default (10000 kb) must produce identical scores.
    check_pair(gcta, work, "score_default", [*bfile, "--ld-score"], ["score", *bfile], SCORE_ARTIFACTS)
    # --make-grm-wt-wind is the third legacy alias of --window-kb.
    check_pair(
        gcta,
        work,
        "score_rsq_cutoff",
        [*bfile, "--ld-score", "--ld-rsq-cutoff", 0.2, "--make-grm-wt-wind", 1000],
        ["score", *bfile, "--rsq-cutoff", 0.2, *new_window],
        SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "score_adjust",
        [*bfile, "--ld-score", "--ld-score-adj", *legacy_window],
        ["score", *bfile, "--adjust", *new_window],
        SCORE_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "score_dominance",
        [*bfile, "--ld-score", "--dominance", *legacy_window],
        ["score", *bfile, "--dominance", *new_window],
        DOMINANCE_SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "multi_default",
        [*bfile, "--ld-score-multi", sets, *legacy_window],
        ["score-multi", sets, *bfile, *new_window],
        MULTI_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "multi_dominance",
        [*bfile, "--ld-score-multi", sets, "--dominance", *legacy_window],
        ["score-multi", sets, *bfile, "--dominance", *new_window],
        DOMINANCE_MULTI_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "region_default_size",
        [*region_bfile, "--ld-score-region", *legacy_window],
        ["score-region", *region_bfile, *new_window],
        SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "region_explicit_size",
        [*region_bfile, "--ld-score-region", 10, *legacy_window],
        ["score-region", 10, *region_bfile, *new_window],
        SCORE_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "region_dominance",
        [*region_bfile, "--ld-score-region", 10, *legacy_window, "--dominance"],
        ["score-region", 10, *region_bfile, "--dominance", *new_window],
        DOMINANCE_SCORE_ARTIFACTS,
    )
    # The legacy --ld-file branch reads per-SNP scores without any genotype
    # input; --score-file is its rename on score-region.
    check_pair(
        gcta,
        work,
        "region_score_file",
        ["--ld-file", score_file, "--ld-score-region", 10],
        ["score-region", 10, "--score-file", score_file],
        SCORE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "max_rsq_default",
        ("--bfile", max_prefix, "--ld-max-rsq", *legacy_window),
        ["max-rsq", "--bfile", max_prefix, *new_window],
        MAX_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "max_rsq_dominance",
        ("--bfile", max_prefix, "--ld-max-rsq", "--dominance", *legacy_window),
        ["max-rsq", "--bfile", max_prefix, "--dominance", *new_window],
        DOMINANCE_MAX_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "dosage_prune",
        ["--dosage-mach", dose, info, "--ld-pruning", 0.5, *legacy_window],
        ["prune", 0.5, "--dosage-mach", dose, info, *new_window],
        PRUNE_ARTIFACTS,
        threads=4,
    )
    # --autosome-num drives the --autosome span; on the multi-chromosome
    # fixture both paths must retain the same chromosome-1 SNPs.
    check_pair(
        gcta,
        work,
        "autosome_num",
        [*region_bfile, "--autosome", "--autosome-num", 1, "--ld-score", *legacy_window],
        ["score", *region_bfile, "--autosome", "--autosome-num", 1, *new_window],
        SCORE_ARTIFACTS,
    )

    # `ld matrix` runs the parameterized v2 LD::process_main; the raw
    # --ld-matrix path and the new action must write the same .zld bytes.
    # The legacy default (1000 kb, r) and the new defaults must also agree.
    check_pair(
        gcta,
        work,
        "matrix_default",
        [*bfile, "--ld-matrix"],
        ["matrix", *bfile],
        MATRIX_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "matrix_r",
        [*bfile, "--ld-matrix", "--r", "--maf", 0, *legacy_window],
        ["matrix", *bfile, "--r", "--maf", 0, *new_window],
        MATRIX_ARTIFACTS,
    )
    # --r2 output equals --r output in the v2 module: the selector is stored
    # but never consumed, and both sides must keep that quirk.
    check_pair(
        gcta,
        work,
        "matrix_r2",
        [*bfile, "--ld-matrix", "--r2", *legacy_window],
        ["matrix", *bfile, "--r2", *new_window],
        MATRIX_ARTIFACTS,
    )
    # --window-kb 0 (legacy --ld-wind 0) selects the whole chromosome window.
    check_pair(
        gcta,
        work,
        "matrix_window_zero",
        [*bfile, "--ld-matrix", "--ld-wind", 0],
        ["matrix", *bfile, "--window-kb", 0],
        MATRIX_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "matrix_filters",
        [*bfile, "--ld-matrix", "--extract", extract, "--maf", 0.1, *legacy_window],
        ["matrix", *bfile, "--extract", extract, "--maf", 0.1, *new_window],
        MATRIX_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "matrix_chr_autosome",
        [*region_bfile, "--ld-matrix", "--chr", 1, "--autosome", *legacy_window],
        ["matrix", *region_bfile, "--chr", 1, "--autosome", *new_window],
        MATRIX_ARTIFACTS,
        threads=4,
    )
    for side in ("legacy", "next") if _REFERENCE else ("next",):
        console = (work / f"matrix_chr_autosome_{side}.console").read_text(encoding="utf-8")
        assert "overridden by --chr" in console, console
    check_pair(
        gcta,
        work,
        "matrix_mbfile",
        ["--mbfile", mbfile, "--ld-matrix", *legacy_window],
        ["matrix", "--mbfile", mbfile, *new_window],
        MATRIX_ARTIFACTS,
    )

    # The same typed configuration must write identical .zld bytes at 1 and 4
    # threads, and the typed log reports the matrix work without the legacy
    # accepted-options banner.
    next_prefix_one = run_gcta(
        gcta,
        work,
        "matrix_threads_1",
        ["ld", "matrix", *bfile, "--window-kb", 1000],
        threads=1,
        thread_flag="--threads",
    )
    next_prefix_four = run_gcta(
        gcta,
        work,
        "matrix_threads_4",
        ["ld", "matrix", *bfile, "--window-kb", 1000],
        threads=4,
        thread_flag="--threads",
    )
    assert Path(f"{next_prefix_one}.zld").read_bytes() == Path(f"{next_prefix_four}.zld").read_bytes(), (
        "matrix: .zld differs between 1 and 4 threads"
    )
    log = Path(f"{next_prefix_one}.log").read_text(encoding="utf-8")
    assert "Generating LD matrix" in log, log
    assert "Accepted options:" not in log, log


def check_errors(gcta, work):
    prefix = write_ld_fixture(work)
    target = write_target(work)
    region_prefix = write_region_fixture(work)
    score_file = write_score_file(gcta, work, region_prefix)
    tiny_prefix = write_tiny_fixture(work)
    extract = write_extract(work)
    missing_snp = Path(work) / "input" / "missing_snp.txt"
    missing_snp.write_text("rs9999\n", encoding="utf-8")
    dose, info = write_dosage_fixture(work)

    ld = ["ld"]

    help_code = run_next(gcta, work, "help_root", [*ld, "--help"])
    assert help_code == 0, f"ld --help: expected exit 0, got {help_code}"
    assert not (work / "ld.log").exists(), "ld --help must not create a log"
    help_code = run_next(gcta, work, "help_score", [*ld, "score", "--help"])
    assert help_code == 0, f"score --help: expected exit 0, got {help_code}"
    assert not (work / "score.log").exists(), "score --help must not create a log"
    assert (work / "help_score.console").read_text(encoding="utf-8"), "score --help printed nothing"
    help_code = run_next(gcta, work, "help_matrix", [*ld, "matrix", "--help"])
    assert help_code == 0, f"matrix --help: expected exit 0, got {help_code}"
    assert not (work / "matrix.log").exists(), "matrix --help must not create a log"
    assert (work / "help_matrix.console").read_text(encoding="utf-8"), "matrix --help printed nothing"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*ld, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("no_action", [])
    expect_error("unknown_action", ["explode", "--bfile", prefix, "--out", "unknown_action"])
    expect_error("missing_out", ["score", "--bfile", prefix, "--threads", 1])
    expect_error("missing_input", ["score", "--out", "missing_input", "--threads", 1])
    expect_error(
        "both_inputs", ["score", "--bfile", prefix, "--mbfile", prefix, "--out", "both_inputs", "--threads", 1]
    )
    expect_error(
        "blocks_missing_snp_list", ["blocks", "--bfile", prefix, "--out", "blocks_missing_snp_list", "--threads", 1]
    )
    # The pinned reference's BGEN/PGEN LD-matrix products are wrong, so the
    # typed ld actions keep their PLINK/dosage inputs and reject the
    # probability sources as usage errors.
    expect_error(
        "matrix_bgen_rejected",
        ["matrix", "--bgen", prefix.with_suffix(".bgen"), "--out", "matrix_bgen_rejected", "--threads", 1],
    )
    expect_error(
        "matrix_pfile_rejected",
        ["matrix", "--pfile", prefix, "--out", "matrix_pfile_rejected", "--threads", 1],
    )
    expect_error(
        "blocks_two_snp_lists",
        ["blocks", target, target, "--bfile", prefix, "--out", "blocks_two_snp_lists", "--threads", 1],
    )
    expect_error(
        "blocks_dosage", ["blocks", target, "--dosage-mach", dose, info, "--out", "blocks_dosage", "--threads", 1]
    )
    expect_error("prune_missing_rsq", ["prune", "--bfile", prefix, "--out", "prune_missing_rsq", "--threads", 1])
    expect_error("prune_not_numeric", ["prune", "abc", "--bfile", prefix, "--out", "prune_not_numeric", "--threads", 1])
    expect_error(
        "prune_above_ceiling", ["prune", 1.5, "--bfile", prefix, "--out", "prune_above_ceiling", "--threads", 1]
    )
    expect_error(
        "prune_below_floor", ["prune", 0.00005, "--bfile", prefix, "--out", "prune_below_floor", "--threads", 1]
    )
    expect_error(
        "multi_missing_set_list",
        ["score-multi", "--bfile", prefix, "--out", "multi_missing_set_list", "--threads", 1],
    )
    expect_error(
        "region_size_below_floor",
        ["score-region", 5, "--bfile", region_prefix, "--out", "region_size_below_floor", "--threads", 1],
    )
    expect_error(
        "region_dosage",
        ["score-region", 10, "--dosage-mach", dose, info, "--out", "region_dosage", "--threads", 1],
    )
    expect_error(
        "window_above_ceiling",
        ["score", "--bfile", prefix, "--out", "window_above_ceiling", "--window-kb", 20001, "--threads", 1],
    )
    expect_error(
        "window_nan", ["score", "--bfile", prefix, "--out", "window_nan", "--window-kb", "nan", "--threads", 1]
    )
    expect_error(
        "rsq_cutoff_inf",
        ["score", "--bfile", prefix, "--out", "rsq_cutoff_inf", "--rsq-cutoff", "inf", "--threads", 1],
    )
    expect_error(
        "alpha_nan", ["blocks", target, "--bfile", prefix, "--out", "alpha_nan", "--alpha", "nan", "--threads", 1]
    )
    expect_error("maf_nan", ["score", "--bfile", prefix, "--out", "maf_nan", "--maf", "nan", "--threads", 1])
    expect_error(
        "max_maf_inf", ["score", "--bfile", prefix, "--out", "max_maf_inf", "--max-maf", "inf", "--threads", 1]
    )
    expect_error(
        "imput_rsq_nan",
        ["score", "--dosage-mach", dose, info, "--out", "imput_rsq_nan", "--imput-rsq", "nan", "--threads", 1],
    )
    expect_error(
        "autosome_num_out_of_range",
        ["score", "--bfile", prefix, "--out", "autosome_num_out_of_range", "--autosome-num", 101, "--threads", 1],
    )
    expect_error("threads_zero", ["score", "--bfile", prefix, "--out", "threads_zero", "--threads", 0])
    expect_error(
        "unknown_flag_rejected",
        ["score", "--bfile", prefix, "--out", "unknown_flag_rejected", "--output-format", "gz", "--threads", 1],
    )
    expect_error(
        "legacy_flag_rejected",
        ["score", "--bfile", prefix, "--out", "legacy_flag_rejected", "--ld-score", "--threads", 1],
    )
    expect_error(
        "legacy_option_rejected",
        ["score", "--bfile", prefix, "--out", "legacy_option_rejected", "--ld-wind", 1000, "--threads", 1],
    )
    expect_error(
        "legacy_step_rejected",
        ["score", "--bfile", prefix, "--out", "legacy_step_rejected", "--ld-step", 10, "--threads", 1],
    )
    expect_error(
        "legacy_ld_file_rejected",
        [
            "score-region",
            10,
            "--score-file",
            score_file,
            "--out",
            "legacy_ld_file_rejected",
            "--ld-file",
            score_file,
            "--threads",
            1,
        ],
    )
    expect_error(
        "dosage_dominance",
        ["score", "--dosage-mach", dose, info, "--dominance", "--out", "dosage_dominance", "--threads", 1],
    )
    expect_error(
        "dosage_chr", ["score", "--dosage-mach", dose, info, "--chr", 1, "--out", "dosage_chr", "--threads", 1]
    )
    expect_error(
        "dosage_autosome",
        ["score", "--dosage-mach", dose, info, "--autosome", "--out", "dosage_autosome", "--threads", 1],
    )
    # The four region windows are inactive for dosage data; the single-SNP
    # pair stays available there. matrix never registers the slice, and
    # --score-file reads no genotypes.
    expect_error(
        "region_dosage_snp",
        [
            "score",
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_snp",
            "--extract-region-snp",
            "rs1",
            10,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_dosage_bp",
        [
            "prune",
            0.5,
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_bp",
            "--exclude-region-bp",
            1,
            100,
            10,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_extract_conflict",
        [
            "score",
            "--bfile",
            prefix,
            "--out",
            "region_extract_conflict",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            2,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_window_high",
        [
            "score",
            "--bfile",
            prefix,
            "--out",
            "region_window_high",
            "--extract-region-snp",
            "rs1",
            100001,
            "--threads",
            1,
        ],
    )
    expect_error(
        "matrix_region_rejected",
        ["matrix", "--bfile", prefix, "--out", "matrix_region_rejected", "--extract-snp", "rs1", "--threads", 1],
    )
    expect_error(
        "score_file_region_rejected",
        [
            "score-region",
            "--score-file",
            score_file,
            "--out",
            "score_file_region_rejected",
            "--exclude-snp",
            "rs1",
            "--threads",
            1,
        ],
    )
    expect_error(
        "score_file_with_bfile",
        [
            "score-region",
            "--score-file",
            score_file,
            "--bfile",
            prefix,
            "--out",
            "score_file_with_bfile",
            "--threads",
            1,
        ],
    )
    expect_error(
        "score_file_with_window",
        [
            "score-region",
            "--score-file",
            score_file,
            "--window-kb",
            1000,
            "--out",
            "score_file_with_window",
            "--threads",
            1,
        ],
    )
    expect_error(
        "score_file_with_rsq_cutoff",
        [
            "score-region",
            "--score-file",
            score_file,
            "--rsq-cutoff",
            0.2,
            "--out",
            "score_file_with_rsq_cutoff",
            "--threads",
            1,
        ],
    )
    expect_error(
        "score_file_with_adjust",
        ["score-region", "--score-file", score_file, "--adjust", "--out", "score_file_with_adjust", "--threads", 1],
    )
    expect_error(
        "score_file_with_extract",
        [
            "score-region",
            "--score-file",
            score_file,
            "--extract",
            extract,
            "--out",
            "score_file_with_extract",
            "--threads",
            1,
        ],
    )

    # `ld matrix` usage errors: r and r2 are mutually exclusive, the integer
    # window rejects out-of-range and noninteger values, the shared real
    # filters stay finite-validated, and neither dosage inputs nor the legacy
    # trigger and window spellings nor six-action options are registered.
    expect_error(
        "matrix_r_and_r2", ["matrix", "--bfile", prefix, "--r", "--r2", "--out", "matrix_r_and_r2", "--threads", 1]
    )
    expect_error(
        "matrix_maf_nan", ["matrix", "--bfile", prefix, "--maf", "nan", "--out", "matrix_maf_nan", "--threads", 1]
    )
    expect_error(
        "matrix_max_maf_inf",
        ["matrix", "--bfile", prefix, "--max-maf", "inf", "--out", "matrix_max_maf_inf", "--threads", 1],
    )
    expect_error("matrix_no_input", ["matrix", "--out", "matrix_no_input", "--threads", 1])
    expect_error(
        "matrix_both_inputs",
        ["matrix", "--bfile", prefix, "--mbfile", prefix, "--out", "matrix_both_inputs", "--threads", 1],
    )
    expect_error(
        "matrix_window_above_ceiling",
        ["matrix", "--bfile", prefix, "--window-kb", 2147484, "--out", "matrix_window_above_ceiling", "--threads", 1],
    )
    expect_error(
        "matrix_window_not_integer",
        ["matrix", "--bfile", prefix, "--window-kb", "1.5", "--out", "matrix_window_not_integer", "--threads", 1],
    )
    expect_error("matrix_dosage", ["matrix", "--dosage-mach", dose, info, "--out", "matrix_dosage", "--threads", 1])
    expect_error(
        "matrix_legacy_trigger",
        ["matrix", "--bfile", prefix, "--ld-matrix", "--out", "matrix_legacy_trigger", "--threads", 1],
    )
    expect_error(
        "matrix_legacy_window",
        ["matrix", "--bfile", prefix, "--ld-wind", 1000, "--out", "matrix_legacy_window", "--threads", 1],
    )
    expect_error(
        "matrix_six_action_option",
        ["matrix", "--bfile", prefix, "--alpha", 0.1, "--out", "matrix_six_action_option", "--threads", 1],
    )
    expect_error("matrix_missing_out", ["matrix", "--bfile", prefix, "--threads", 1])

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_no_snp"
    code = run_next(
        gcta,
        work,
        "runtime_no_snp",
        [*ld, "score", "--bfile", prefix, "--extract", missing_snp, "--out", "runtime_no_snp", "--threads", 1],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_no_snp.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis" in console, console

    runtime_out = Path(work) / "runtime_unknown_snp"
    code = run_next(
        gcta,
        work,
        "runtime_unknown_snp",
        [*ld, "score", "--bfile", prefix, "--extract-snp", "rs9999", "--out", "runtime_unknown_snp", "--threads", 1],
    )
    assert code == 1, f"unknown SNP: expected runtime exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "unknown SNP did not create the log"
    console = (work / "runtime_unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP" in console, console

    # An artifact that cannot be created ends the run instead of leaving no
    # file behind: a directory sits at each artifact path.
    sets = write_sets(work)
    max_prefix = write_max_fixture(work)
    for name, arguments, artifact in (
        ("prune", ["prune", 0.5, "--bfile", prefix], ".prune.in"),
        ("score", ["score", "--bfile", prefix], ".score.ld"),
        ("score_multi", ["score-multi", sets, "--bfile", prefix], ".multi_score.ld"),
        ("score_region", ["score-region", 10, "--bfile", region_prefix], ".score.ld"),
        ("max_rsq", ["max-rsq", "--bfile", max_prefix], ".max_rsq.ld"),
    ):
        output = Path(work) / f"unwritable_{name}"
        Path(f"{output}{artifact}").mkdir(parents=True, exist_ok=True)
        code = run_next(
            gcta, work, f"unwritable_{name}", [*ld, *arguments, "--out", f"unwritable_{name}", "--threads", 1]
        )
        assert code == 1, f"unwritable_{name}: expected exit 1, got {code}"
        console = (work / f"unwritable_{name}.console").read_text(encoding="utf-8")
        assert "cannot open the file [" in console, console

    # ld matrix writes through a FILE*: a failing final flush is reported
    # when the file is closed instead of leaving a truncated matrix behind.
    full_matrix = Path(work).joinpath("unwritable_matrix.zld")
    if full_matrix.is_symlink():
        full_matrix.unlink()
    if not Path("/dev/full").exists():
        print("SKIP: unwritable_matrix: /dev/full is unavailable")
    else:
        full_matrix.symlink_to("/dev/full")
        code = run_next(
            gcta,
            work,
            "unwritable_matrix",
            [*ld, "matrix", "--bfile", prefix, "--out", "unwritable_matrix", "--threads", 1],
        )
        assert code == 1, f"unwritable_matrix: expected exit 1, got {code}"
        console = (work / "unwritable_matrix.console").read_text(encoding="utf-8")
        assert "cannot write to the file [" in console, console

    runtime_out = Path(work) / "runtime_small_region"
    code = run_next(
        gcta,
        work,
        "runtime_small_region",
        [
            *ld,
            "score-region",
            10,
            "--bfile",
            tiny_prefix,
            "--window-kb",
            1000,
            "--out",
            "runtime_small_region",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_small_region.console").read_text(encoding="utf-8")
    assert "no region contains at least 3 SNPs" in console, console

    # A device that cannot run is rejected before any output is created: the
    # failed run leaves the log and no artifact. On a build with a usable CUDA
    # device the run succeeds and writes the artifact.
    for name, arguments, artifact in (
        ("runtime_device_cuda", ["matrix", "--bfile", prefix], ".zld"),
        ("runtime_score_device_cuda", ["score", "--bfile", prefix], ".score.ld"),
        ("runtime_prune_device_cuda", ["prune", 0.5, "--bfile", prefix], ".prune.in"),
    ):
        device_out = Path(work) / name
        code = run_next(
            gcta,
            work,
            name,
            [*ld, *arguments, "--out", name, "--threads", 1, "--device", "cuda"],
        )
        if code != 0:
            assert code == 1, f"{name}: expected exit 1, got {code}"
            assert Path(f"{device_out}.log").exists(), f"{name}: the rejected device did not create the log"
            assert_compute_device_line(f"{device_out}.log", device=None)
            assert not Path(f"{device_out}{artifact}").exists(), f"{name}: the rejected device left a {artifact} behind"

    # A directory named <out>.zld blocks the matrix output while <out>.log
    # still opens: a runtime failure keeps exit 1 and the log beside the
    # output prefix.
    blocked = Path(work) / "runtime_blocked_dir"
    blocked.mkdir(exist_ok=True)
    (blocked / "runtime_unwritable.zld").mkdir(exist_ok=True)
    code = run_next(
        gcta,
        work,
        "runtime_unwritable",
        [
            *ld,
            "matrix",
            "--bfile",
            prefix,
            "--window-kb",
            1000,
            "--out",
            blocked / "runtime_unwritable",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"unwritable .zld: expected exit 1, got {code}"
    assert (blocked / "runtime_unwritable.log").exists(), "unwritable .zld did not create the log"
    console = (work / "runtime_unwritable.console").read_text(encoding="utf-8")
    assert "can't open" in console and ".zld" in console, console

    runtime_out = Path(work) / "runtime_matrix_no_snp"
    code = run_next(
        gcta,
        work,
        "runtime_matrix_no_snp",
        [
            *ld,
            "matrix",
            "--bfile",
            prefix,
            "--extract",
            missing_snp,
            "--out",
            "runtime_matrix_no_snp",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_matrix_no_snp.console").read_text(encoding="utf-8")
    assert "no SNP remains" in console, console

    print("Passed typed ld error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI LD regression matrix")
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
    print(f"Passed new-CLI LD scenario: {args.scenario}")


if __name__ == "__main__":
    main()
