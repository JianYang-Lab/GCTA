#!/usr/bin/env python3

"""Differential tests for the typed `grm` command tree.

The typed command tree is the only in-tree entry. Every differential row runs
its legacy raw spelling on the pinned legacy reference binary (configured via
--reference or GCTA_LEGACY_REFERENCE) and the typed command on the current
gcta; without a reference the old side is skipped with an explicit notice
and only the typed side runs. Build rows compare the legacy construction
workflow, input-operation rows the matching legacy workflow or v2 module, and
the v2 scenarios the raw v2 trigger spellings. Every primary artifact is
compared byte for byte; logs and console output are not compared. PCA adds
only the documented cross-thread eigenvector-sign check. Help exits 0, usage
errors exit 2 before log/data, and runtime analysis failures keep exit 1.
"""

import argparse
import functools
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path

from bgen import write_bgen
from gcta_runner import (
    assert_compute_device_from_arguments,
    assert_compute_device_line,
    assert_floats_close,
    assert_grm_equal,
    read_floats,
    run_gcta,
)
from pgen import write_pgen
from plink import synthetic_markers, write_plink
from test_bgen_coverage import (
    P3_MARKERS,
    P3_REVERSED,
    P4_MARKERS,
    P4_SUPPLIED,
    RECODE_MARKERS,
    SOFT_MARKERS,
    write_probability_bgen,
)
from test_bgen_coverage import write_x_fixture as write_bgen_x_fixture
from test_dosage import write_fixture as write_dosage_fixture
from test_grm_x import MARKERS as X_PGEN_MARKERS
from test_grm_x import SEXES
from test_grm_x import SEXES as X_PGEN_SEXES
from test_grm_x import expected_grm as expected_x_pgen_grm
from test_grm_x import make_fixture as make_x_fixture
from test_new_cojo_cli import run_next
from test_population import GROUPS, MARKERS

SCENARIOS = (
    "artifacts",
    "errors",
    "operations",
    "operation_errors",
    "v2_artifacts",
    "v2_errors",
)

BINARY_ARTIFACTS = (".grm.bin", ".grm.N.bin", ".grm.id")
GZ_ARTIFACTS = (".grm.gz", ".grm.id")
DOMINANCE_ARTIFACTS = (".d.grm.bin", ".d.grm.N.bin", ".d.grm.id")
DOMINANCE_GZ_ARTIFACTS = (".d.grm.gz", ".d.grm.id")


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, reference=None):
    old_prefix = None
    if reference:
        old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads)
    else:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["grm", "build", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in suffixes:
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
    assert_compute_device_from_arguments(f"{new_prefix}.log", new_arguments)
    print(f"Passed typed grm build equivalence: {name}")


def check_metal_device_report(gcta, work, prefix):
    """Run `grm build --device metal` on macOS and compare its GRM with CPU."""
    if sys.platform != "darwin":
        return
    work = Path(work)
    cpu_prefix = run_gcta(gcta, work, "device_cpu", ["grm", "build", "--bfile", prefix, "--device", "cpu"])
    output = work / "device_metal"
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [
        str(Path(gcta).resolve()),
        "grm",
        "build",
        "--bfile",
        str(prefix),
        "--device",
        "metal",
        "--out",
        str(output),
        "--threads",
        "1",
    ]
    result = subprocess.run(
        command,
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    (work / "device_metal.console").write_text(result.stdout, encoding="utf-8")
    if result.returncode != 0:
        output_lines = result.stdout.splitlines()
        unavailable_diagnostics = (
            "Error: --device metal: Metal backend requested, but GCTA was built without GCTA_ENABLE_METAL",
            "Error: --device metal: no Metal device is available",
        )
        # Requiring the logger's complete final pair keeps leaks-wrapper
        # failures, which append their own diagnostic, from becoming skips.
        metal_unavailable = (
            result.returncode == 1
            and len(output_lines) >= 2
            and output_lines[-2] in unavailable_diagnostics
            and output_lines[-1] == "An error occurs, please check the options or data"
        )
        if metal_unavailable:
            print(f"SKIP: grm build --device metal is unavailable on this host ({output_lines[-2]})")
            return
    assert result.returncode == 0, (
        f"GCTA failed with exit code {result.returncode}: {' '.join(command)}\n{result.stdout}"
    )
    log_text = Path(f"{output}.log").read_text(encoding="utf-8")
    pattern = r"^Compute device: metal \(gpu-id 0: .+\)$"
    assert re.search(pattern, log_text, re.MULTILINE), f"Metal device line missing from log:\n{log_text}"
    assert re.search(pattern, result.stdout, re.MULTILINE), f"Metal device line missing from terminal:\n{result.stdout}"
    assert_compute_device_line(f"{output}.log", device="metal", gpu_id=0)
    assert_grm_equal(cpu_prefix, output)


def make_fixture(work):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers())
    return prefix


def make_split_fixtures(work):
    markers = synthetic_markers()
    halves = (markers[: len(markers) // 2], markers[len(markers) // 2 :])
    prefixes = []
    for part, part_markers in enumerate(halves):
        prefix = Path(work) / "input" / f"part_{part}"
        write_plink(prefix, part_markers)
        prefixes.append(prefix)
    file_list = Path(work) / "input" / "bfiles.txt"
    file_list.write_text("".join(f"{prefix}\n" for prefix in prefixes), encoding="utf-8")
    return file_list


def write_groups(work):
    groups = Path(work) / "input" / "groups.txt"
    groups.write_text("".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)), encoding="utf-8")
    return groups


def write_sex_file(work):
    sex_file = Path(work) / "input" / "sex.txt"
    sex_file.write_text(
        "".join(f"F1 I{index} {2 if sex == 0 else sex}\n" for index, sex in enumerate(SEXES)),
        encoding="utf-8",
    )
    return sex_file


def write_extract(work, marker_count):
    extract = Path(work) / "input" / "extracted.txt"
    extract.write_text("".join(f"rs{index}\n" for index in range(0, marker_count, 2)), encoding="utf-8")
    return extract


def spread_marker_positions(prefix, step=10000):
    """Space the synthetic BIM positions so a region window really selects markers."""
    prefix = Path(prefix)
    bim = prefix.with_suffix(".bim")
    rows = []
    for index, line in enumerate(bim.read_text(encoding="utf-8").splitlines()):
        fields = line.split()
        fields[3] = str(1000 + index * step)
        rows.append("\t".join(fields))
    bim.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return prefix


def part_artifacts(total, index, dominance=False):
    """Primary artifact suffixes of one v2 partition run, with the zero-padded suffix stem."""
    stem = f".part_{total}_{index:0{len(str(total))}d}" + (".d" if dominance else "")
    return (f"{stem}.grm.bin", f"{stem}.grm.N.bin", f"{stem}.grm.id")


def check_v2_pair(
    gcta, work, name, action, old_arguments, new_arguments, suffixes, threads=1, reference=None, old_suffixes=None
):
    """One v2 differential row: raw trigger flags against the typed command.

    The old side runs the raw trigger spelling on the pinned reference, and the
    new side runs the typed command on the current binary. Without a reference
    the legacy comparison is skipped explicitly rather than pretending the raw
    current entry still exists. `old_suffixes` names the raw side's primary
    artifacts when they differ from the typed side's `suffixes`: the bare v2
    triggers write unsuffixed artifacts while the typed `--part 1 1` rows
    append the partition stem, so each side compares through its own real
    suffix, positionally paired.
    """
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["grm", action, *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if not reference:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
        return None, new_prefix
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads)
    for old_suffix, new_suffix in zip(old_suffixes or suffixes, suffixes, strict=True):
        old_bytes = Path(f"{old_prefix}{old_suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}{new_suffix}").read_bytes()
        assert old_bytes == new_bytes, (
            f"Artifact mismatch for {action}{new_suffix}: {old_prefix}{old_suffix} vs {new_prefix}{new_suffix}"
        )
    print(f"Passed typed grm {action} v2 equivalence: {name}")
    return old_prefix, new_prefix


def check_artifacts(gcta, work, reference=None):
    prefix = make_fixture(work)
    file_list = make_split_fixtures(work)
    groups = write_groups(work)
    extract = write_extract(work, len(synthetic_markers()))

    standard = (".grm.bin", ".grm.N.bin", ".grm.id")

    def pair(name, old_arguments, new_arguments, suffixes, threads=1):
        return check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads, reference)

    pair("default", ["--bfile", prefix, "--make-grm-v1"], ["--bfile", prefix], standard, threads=4)
    check_metal_device_report(gcta, work, prefix)
    pair("bin_alias", ["--bfile", prefix, "--make-grm-bin"], ["--bfile", prefix], standard)
    pair(
        "algorithm_1",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-alg", 1],
        ["--bfile", prefix, "--algorithm", 1],
        standard,
    )
    pair(
        "algorithm_0_explicit",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-alg", 0],
        ["--bfile", prefix, "--algorithm", 0],
        standard,
        threads=4,
    )
    pair(
        "gz",
        ["--bfile", prefix, "--make-grm-gz"],
        ["--bfile", prefix, "--output-format", "gz"],
        GZ_ARTIFACTS,
    )
    pair(
        "dominance",
        ["--bfile", prefix, "--make-grm-d-bin"],
        ["--bfile", prefix, "--dominance"],
        DOMINANCE_ARTIFACTS,
    )
    pair(
        "dominance_flag_alias",
        ["--bfile", prefix, "--make-grm-v1", "--dominance"],
        ["--bfile", prefix, "--dominance"],
        DOMINANCE_ARTIFACTS,
        threads=4,
    )
    pair(
        "dominance_gz",
        ["--bfile", prefix, "--make-grm-d-gz"],
        ["--bfile", prefix, "--dominance", "--output-format", "gz"],
        DOMINANCE_GZ_ARTIFACTS,
    )
    pair(
        "inbred",
        ["--bfile", prefix, "--make-grm-inbred-bin", "--autosome"],
        ["--bfile", prefix, "--inbred", "--autosome"],
        standard,
    )
    pair(
        "inbred_gz",
        ["--bfile", prefix, "--make-grm-inbred-gz"],
        ["--bfile", prefix, "--inbred", "--output-format", "gz"],
        GZ_ARTIFACTS,
        threads=4,
    )
    pair(
        "f3",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-f3"],
        ["--bfile", prefix, "--f3-diagonal"],
        standard,
    )
    # Both legacy f3+gz orders are valid capabilities, covered by two explicit
    # new commands: the gz-then-f3 order ends on the binary writer (direct
    # oracle of plain --f3-diagonal), and the f3-then-gz order ends on the
    # gzip writer (direct oracle of --f3-diagonal --output-format gz).
    pair(
        "f3_gz_direct",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-gz", "--make-grm-f3"],
        ["--bfile", prefix, "--f3-diagonal"],
        standard,
        threads=4,
    )
    pair(
        "f3_gz_gzip",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-f3", "--make-grm-gz"],
        ["--bfile", prefix, "--f3-diagonal", "--output-format", "gz"],
        GZ_ARTIFACTS,
        threads=4,
    )
    pair(
        "shared_filters",
        ["--bfile", prefix, "--make-grm-v1", "--extract", extract, "--maf", 0.1],
        ["--bfile", prefix, "--extract", extract, "--maf", 0.1],
        standard,
    )
    pair(
        "mbfile",
        ["--mbfile", file_list, "--make-grm-v1"],
        ["--mbfile", file_list],
        standard,
        threads=4,
    )
    pair(
        "subpopulation",
        ["--bfile", prefix, "--make-grm-v1", "--sub-popu", groups],
        ["--bfile", prefix, "--subpopulation-file", groups],
        standard,
        threads=4,
    )
    pair(
        "rm_high_ld",
        ["--bfile", prefix, "--make-grm-v1", "--rm-high-ld", 0.8],
        ["--bfile", prefix, "--rm-high-ld", 0.8],
        standard,
    )

    # The shared region and single-SNP filters: the spaced fixture makes the
    # windows select a real marker subset, and every primary GRM artifact is
    # compared byte for byte with the legacy raw invocation.
    region_prefix = Path(work) / "input" / "region_positions"
    write_plink(region_prefix, synthetic_markers())
    spread_marker_positions(region_prefix)
    for name, flag, values in (
        ("region_extract_snp", "--extract-snp", ["rs1"]),
        ("region_exclude_snp", "--exclude-snp", ["rs5"]),
        ("region_extract_region_snp", "--extract-region-snp", ["rs5", 10]),
        ("region_exclude_region_snp", "--exclude-region-snp", ["rs5", 10]),
        ("region_extract_region_bp", "--extract-region-bp", [1, 41000, 10]),
        ("region_exclude_region_bp", "--exclude-region-bp", [1, 41000, 10]),
    ):
        pair(
            name,
            ["--bfile", region_prefix, "--make-grm-v1", flag, *values],
            ["--bfile", region_prefix, flag, *values],
            standard,
        )

    # The X-chromosome fixture needs complete sex information; both paths take
    # it from --update-sex before the bed data is read.
    x_work = Path(work) / "xchr"
    x_prefix = make_x_fixture(x_work, 23)
    sex_file = write_sex_file(x_work)
    check_pair(
        gcta,
        x_work,
        "xchr",
        ["--bfile", x_prefix, "--make-grm-xchr-bin", "--update-sex", sex_file],
        ["--bfile", x_prefix, "--xchr", "--update-sex", sex_file],
        standard,
    )

    # The separate-marker fixture set exercises the subpopulation and missing
    # data paths against a second independent oracle below.
    pop_prefix = Path(work) / "input" / "population"
    write_plink(pop_prefix, MARKERS)
    pop_groups = write_groups(work)
    pair(
        "subpopulation_missing_data",
        ["--bfile", pop_prefix, "--make-grm-v1", "--sub-popu", pop_groups],
        ["--bfile", pop_prefix, "--subpopulation-file", pop_groups],
        standard,
    )


def check_errors(gcta, work):
    prefix = make_fixture(work)
    missing_snp = Path(work) / "input" / "missing_snp.txt"
    missing_snp.write_text("rs9999\n", encoding="utf-8")

    grm = ["grm"]

    help_code = run_next(gcta, work, "help_build", [*grm, "build", "--help"])
    assert help_code == 0, f"build --help: expected exit 0, got {help_code}"
    assert not (work / "build.log").exists(), "build --help must not create a log"
    assert (work / "help_build.console").read_text(encoding="utf-8"), "build --help printed nothing"
    help_code = run_next(gcta, work, "help_root", [*grm, "--help"])
    assert help_code == 0, f"grm --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*grm, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", ["build", "--bfile", prefix, "--threads", 1])
    expect_error("missing_input", ["build", "--out", "missing_input", "--threads", 1])
    expect_error(
        "both_inputs",
        ["build", "--bfile", prefix, "--mbfile", prefix, "--out", "both_inputs", "--threads", 1],
    )
    expect_error("no_action", [])
    expect_error("unknown_action", ["unknown", "--bfile", prefix, "--out", "unknown_action"])
    expect_error(
        "algorithm_out_of_range",
        ["build", "--bfile", prefix, "--out", "algorithm_out_of_range", "--algorithm", 2, "--threads", 1],
    )
    expect_error(
        "rm_high_ld_out_of_range",
        ["build", "--bfile", prefix, "--out", "rm_high_ld_out_of_range", "--rm-high-ld", 1.5, "--threads", 1],
    )
    expect_error(
        "rm_high_ld_nan",
        ["build", "--bfile", prefix, "--out", "rm_high_ld_nan", "--rm-high-ld", "nan", "--threads", 1],
    )
    # The legacy --make-grm-v1 spelling shares the (0, 1) exclusive range of
    # the legacy source, now reported as a parse-time usage error without log.
    for tag, value in (("zero", "0"), ("one", "1"), ("negative", "-0.5"), ("above_one", "1.5")):
        name = f"legacy_rm_high_ld_{tag}"
        legacy_output = work / name
        legacy_code = run_next(
            gcta,
            work,
            name,
            [
                "--bfile",
                str(prefix),
                "--make-grm-v1",
                "--rm-high-ld",
                value,
                "--out",
                str(legacy_output),
            ],
        )
        assert legacy_code == 2, f"{name}: expected usage error exit 2, got {legacy_code}"
        assert not Path(f"{legacy_output}.log").exists(), f"{name}: usage error created a log file"
        assert not Path(f"{legacy_output}.grm.bin").exists(), f"{name}: usage error wrote output"
        legacy_console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "--rm-high-ld must be a finite value in (0, 1)" in legacy_console, legacy_console
    expect_error(
        "output_format_unknown",
        ["build", "--bfile", prefix, "--out", "output_format_unknown", "--output-format", "text", "--threads", 1],
    )
    expect_error(
        "xchr_with_dominance",
        ["build", "--bfile", prefix, "--out", "xchr_with_dominance", "--xchr", "--dominance", "--threads", 1],
    )
    expect_error(
        "maf_above_half", ["build", "--bfile", prefix, "--out", "maf_above_half", "--maf", 0.8, "--threads", 1]
    )
    expect_error("threads_zero", ["build", "--bfile", prefix, "--out", "threads_zero", "--threads", 0])
    expect_error(
        "legacy_flag_rejected",
        ["build", "--bfile", prefix, "--out", "legacy_flag_rejected", "--make-grm-v1", "--threads", 1],
    )
    expect_error(
        "legacy_option_rejected",
        ["build", "--bfile", prefix, "--out", "legacy_option_rejected", "--sub-popu", "x.txt", "--threads", 1],
    )

    # The shared region filters are usage errors around their own rules and in
    # the v2 mode/dosage branch that never read them, all before any log.
    expect_error(
        "region_extract_conflict",
        [
            "build",
            "--bfile",
            prefix,
            "--out",
            "region_extract_conflict",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            "2",
        ],
    )
    expect_error(
        "region_window_zero",
        ["build", "--bfile", prefix, "--out", "region_window_zero", "--extract-region-snp", "rs1", 0],
    )
    expect_error(
        "region_chromosome_high",
        ["build", "--bfile", prefix, "--out", "region_chromosome_high", "--exclude-region-bp", 101, 100, 2],
    )
    expect_error(
        "region_v2_part",
        ["build", "--bfile", prefix, "--out", "region_v2_part", "--part", 2, 1, "--extract-snp", "rs1"],
    )
    expect_error(
        "region_v2_sparse",
        ["build", "--bfile", prefix, "--out", "region_v2_sparse", "--sparse-cutoff", "--exclude-region-bp", 1, 100, 2],
    )
    dose, info = write_dosage_fixture(Path(work) / "input" / "dosage_errors", "mach")
    expect_error(
        "region_dosage_snp",
        ["build", "--dosage-mach", dose, info, "--out", "region_dosage_snp", "--extract-region-snp", "rs0", 10],
    )
    expect_error(
        "region_dosage_bp",
        ["build", "--dosage-mach", dose, info, "--out", "region_dosage_bp", "--exclude-region-bp", 1, 100, 10],
    )
    # A valid --rm-high-ld used to reset the error of the build branch, so
    # these lines ran with the conflicting filter applied or dropped.
    expect_error(
        "region_extract_conflict_with_rm_high_ld",
        [
            "build",
            "--bfile",
            prefix,
            "--out",
            "region_extract_conflict_with_rm_high_ld",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            "2",
            "--rm-high-ld",
            0.8,
        ],
    )
    console = (work / "region_extract_conflict_with_rm_high_ld.console").read_text(encoding="utf-8")
    assert "--extract-snp and --extract-region-snp are mutually exclusive" in console, console
    expect_error(
        "region_dosage_bp_with_rm_high_ld",
        [
            "build",
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_bp_with_rm_high_ld",
            "--exclude-region-bp",
            1,
            100,
            10,
            "--rm-high-ld",
            0.8,
        ],
    )
    # The dosage branch builds one complete GRM: --part only stamped the
    # output prefix, and --sparse-cutoff was dropped.
    expect_error(
        "part_with_dosage",
        ["build", "--dosage-mach", dose, info, "--out", "part_with_dosage", "--part", 2, 1],
    )
    expect_error(
        "sparse_with_dosage",
        ["build", "--dosage-mach", dose, info, "--out", "sparse_with_dosage", "--sparse-cutoff"],
    )
    # ADR 0003 requires the dosage-quality options to have a dosage source,
    # for the typed action and the legacy --make-grm translation.
    rsq_file = Path(work) / "input" / "rsq.txt"
    rsq_file.write_text("rs0 0.9\nrs1 0.9\n", encoding="utf-8")
    expect_error(
        "imput_rsq_without_dosage",
        ["build", "--bfile", prefix, "--out", "imput_rsq_without_dosage", "--imput-rsq", 0.3],
    )
    expect_error(
        "update_imput_rsq_without_dosage",
        [
            "build",
            "--bfile",
            prefix,
            "--out",
            "update_imput_rsq_without_dosage",
            "--update-imput-rsq",
            rsq_file,
        ],
    )
    expect_error(
        "both_imput_rsq_without_dosage",
        [
            "build",
            "--bfile",
            prefix,
            "--out",
            "both_imput_rsq_without_dosage",
            "--imput-rsq",
            0.3,
            "--update-imput-rsq",
            rsq_file,
        ],
    )
    for name in ("imput_rsq_without_dosage", "update_imput_rsq_without_dosage", "both_imput_rsq_without_dosage"):
        output = Path(work) / name
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"
        assert not Path(f"{output}.grm.bin").exists(), f"{name}: usage error wrote output"
    for name, options in (
        ("imput_rsq_without_dosage_part", ["--imput-rsq", 0.3]),
        ("update_imput_rsq_without_dosage_part", ["--update-imput-rsq", rsq_file]),
        ("both_imput_rsq_without_dosage_part", ["--imput-rsq", 0.3, "--update-imput-rsq", rsq_file]),
    ):
        expect_error(name, ["build", "--bfile", prefix, "--out", name, "--part", 1, 1, *options])
        output = Path(work) / f"{name}.part_1_1"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a part log file"
        assert not Path(f"{output}.grm.bin").exists(), f"{name}: usage error wrote part output"
    legacy_output = Path(work) / "legacy_imput_rsq_without_dosage"
    legacy_arguments = [
        "--bfile",
        prefix,
        "--make-grm",
        "--imput-rsq",
        0.3,
        "--out",
        str(legacy_output),
    ]
    legacy_code = run_next(gcta, work, "legacy_imput_rsq_without_dosage", legacy_arguments)
    assert legacy_code == 2, f"legacy --make-grm --imput-rsq: expected exit 2, got {legacy_code}"
    assert not Path(f"{legacy_output}.log").exists(), "legacy usage error created a log file"
    assert not Path(f"{legacy_output}.grm.bin").exists(), "legacy usage error wrote a GRM"

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_no_snp"
    code = run_next(
        gcta,
        work,
        "runtime_no_snp",
        [
            *grm,
            "build",
            "--bfile",
            prefix,
            "--extract",
            missing_snp,
            "--out",
            "runtime_no_snp",
            "--threads",
            1,
        ],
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
        [
            *grm,
            "build",
            "--bfile",
            prefix,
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


def check_v2_artifacts(gcta, work, reference=None):
    """Differentials of the typed v2 builder and pruner against the raw v2 flags.

    The old side is the raw v2 trigger spelling (`--make-grm-part`,
    `--make-grm-d-part`, `--make-grm-xchr-part`, the bare `--make-grm`,
    `--make-grm-d` and `--make-grm-xchr` dense triggers, `--make-grm` with
    `--sparse-cutoff`, `--make-bK-sparse`, the two-value `--make-bK`), the new
    side is `next grm build --part/--sparse-cutoff` and
    `gcta grm prune-big-k --sparse/--set-value`. Both sides run the same v2
    module, so every primary artifact is byte-identical, including the
    partition suffix the new parser appends to the output prefix before the
    log opens; the bare-trigger rows compare each side's own real suffix
    through `old_suffixes`. The `bare_additive` row also carries `--verbose`
    and pins the shared peak-memory report; the `bare_dominance` row pins the
    default-off behavior. With `reference`, the raw side additionally runs on
    the pinned legacy reference binary and must reproduce the typed artifacts
    exactly.
    """
    prefix = make_fixture(work)
    file_list = make_split_fixtures(work)
    extract = write_extract(work, len(synthetic_markers()))
    remove = Path(work) / "input" / "v2_remove.txt"
    remove.write_text("F1 I6\n", encoding="utf-8")

    def pair(work_dir, name, action, old_arguments, new_arguments, suffixes, threads=1, old_suffixes=None):
        return check_v2_pair(
            gcta, work_dir, name, action, old_arguments, new_arguments, suffixes, threads, reference, old_suffixes
        )

    def current_pair(work_dir, name, raw_arguments, typed_arguments, raw_suffixes, typed_suffixes, threads=4):
        raw = run_gcta(gcta, work_dir, f"{name}_raw_current", raw_arguments, threads=threads)
        typed = run_gcta(
            gcta,
            work_dir,
            f"{name}_typed_current",
            ["grm", "build", *typed_arguments],
            threads=threads,
            thread_flag="--threads",
        )
        for raw_suffix, typed_suffix in zip(raw_suffixes, typed_suffixes, strict=True):
            assert Path(f"{raw}{raw_suffix}").read_bytes() == Path(f"{typed}{typed_suffix}").read_bytes(), (
                f"current Raw/typed mismatch for {name}: {raw_suffix} vs {typed_suffix}"
            )
        return raw, typed

    pair(
        work,
        "part_first",
        "build",
        ["--bfile", prefix, "--make-grm-part", 3, 1],
        ["--bfile", prefix, "--part", 3, 1],
        part_artifacts(3, 1),
        threads=4,
    )
    pair(
        work,
        "part_last",
        "build",
        ["--bfile", prefix, "--make-grm-part", 3, 3],
        ["--bfile", prefix, "--part", 3, 3],
        part_artifacts(3, 3),
    )
    # The suffix pads the index to the decimal width of the total: 12/1 lands
    # on .part_12_01 on both sides, log included.
    pair(
        work,
        "part_zero_padded",
        "build",
        ["--bfile", prefix, "--make-grm-part", 12, 1],
        ["--bfile", prefix, "--part", 12, 1],
        part_artifacts(12, 1),
    )
    # The bare v2 triggers are the dense full-sample rows of the same builder:
    # the raw side writes unsuffixed artifacts while `--part 1 1` appends the
    # partition stem, so each side compares through its own real suffix. The
    # additive row carries --verbose and pins the shared peak-memory report;
    # the dominance row keeps the flag off and pins the default behavior.
    pair(
        work,
        "bare_additive",
        "build",
        ["--bfile", prefix, "--make-grm"],
        ["--bfile", prefix, "--part", 1, 1, "--verbose"],
        part_artifacts(1, 1),
        old_suffixes=(".grm.bin", ".grm.N.bin", ".grm.id"),
    )
    console = (work / "bare_additive_next.console").read_text(encoding="utf-8")
    assert "Peak memory:" in console and "; Virtual memory: " in console, console
    pair(
        work,
        "bare_dominance",
        "build",
        ["--bfile", prefix, "--make-grm-d"],
        ["--bfile", prefix, "--part", 1, 1, "--dominance"],
        part_artifacts(1, 1, dominance=True),
        old_suffixes=(".d.grm.bin", ".d.grm.N.bin", ".d.grm.id"),
    )
    console = (work / "bare_dominance_next.console").read_text(encoding="utf-8")
    assert "Peak memory" not in console, "--verbose must stay off by default"
    pair(
        work,
        "dominance_part",
        "build",
        ["--bfile", prefix, "--make-grm-d-part", 2, 1],
        ["--bfile", prefix, "--part", 2, 1, "--dominance"],
        part_artifacts(2, 1, dominance=True),
    )
    pair(
        work,
        "algorithm_part",
        "build",
        ["--bfile", prefix, "--make-grm-part", 2, 2, "--make-grm-alg", 1],
        ["--bfile", prefix, "--part", 2, 2, "--algorithm", 1],
        part_artifacts(2, 2),
        threads=4,
    )
    pair(
        work,
        "shared_filters_part",
        "build",
        ["--bfile", prefix, "--make-grm-part", 3, 3, "--extract", extract, "--maf", 0.1, "--remove", remove],
        ["--bfile", prefix, "--part", 3, 3, "--extract", extract, "--maf", 0.1, "--remove", remove],
        part_artifacts(3, 3),
    )
    pair(
        work,
        "geno_part",
        "build",
        ["--bfile", prefix, "--geno", 0.8, "--make-grm-part", 2, 1],
        ["--bfile", prefix, "--geno", 0.8, "--part", 2, 1],
        part_artifacts(2, 1),
    )
    # The remaining shared slice entries feed the construction values, not
    # only the sample/marker selection: --update-freq replaces the allele
    # frequencies used for centering and --update-ref-allele flips the
    # reference alleles the dominance coding reads.
    markers = synthetic_markers()
    frequency = Path(work) / "input" / "v2_frequencies.txt"
    frequency.write_text(
        "".join(f"rs{index} A {0.2 + 0.05 * (index % 12):.6g}\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    pair(
        work,
        "freq_update_part",
        "build",
        ["--bfile", prefix, "--update-freq", frequency, "--make-grm-part", 2, 2],
        ["--bfile", prefix, "--update-freq", frequency, "--part", 2, 2],
        part_artifacts(2, 2),
        threads=4,
    )
    ref_allele = Path(work) / "input" / "v2_reference.txt"
    ref_allele.write_text("rs0 G\nrs1 A\nrs2 A\nrs3 G\n", encoding="utf-8")
    pair(
        work,
        "ref_allele_dominance_part",
        "build",
        ["--bfile", prefix, "--update-ref-allele", ref_allele, "--make-grm-d-part", 3, 2],
        ["--bfile", prefix, "--update-ref-allele", ref_allele, "--part", 3, 2, "--dominance"],
        part_artifacts(3, 2, dominance=True),
    )
    autos_prefix = Path(work) / "input" / "autos"
    autos_markers = synthetic_markers()
    write_plink(autos_prefix, autos_markers, chromosomes=[1 + index % 4 for index in range(len(autos_markers))])
    pair(
        work,
        "autosome_num_part",
        "build",
        ["--bfile", autos_prefix, "--autosome-num", 2, "--autosome", "--make-grm-part", 2, 1],
        ["--bfile", autos_prefix, "--autosome-num", 2, "--autosome", "--part", 2, 1],
        part_artifacts(2, 1),
        threads=4,
    )

    # The X-chromosome fixture needs complete sex information; the v2 dosage
    # compensation level rides on the shared sex input, expressed by --dc on
    # the raw path and by the distinct --xchr-dc spelling on the typed path.
    x_work = Path(work) / "xchr"
    x_prefix = make_x_fixture(x_work, 23)
    sex_file = write_sex_file(x_work)
    pair(
        x_work,
        "xchr_part",
        "build",
        ["--bfile", x_prefix, "--make-grm-xchr-part", 2, 1, "--update-sex", sex_file, "--dc", 0],
        ["--bfile", x_prefix, "--part", 2, 1, "--xchr", "--update-sex", sex_file, "--xchr-dc", 0],
        part_artifacts(2, 1),
        threads=4,
    )
    # The bare X trigger with the same sex and dosage-compensation input.
    pair(
        x_work,
        "bare_xchr",
        "build",
        ["--bfile", x_prefix, "--make-grm-xchr", "--update-sex", sex_file, "--dc", 0],
        ["--bfile", x_prefix, "--part", 1, 1, "--xchr", "--update-sex", sex_file, "--xchr-dc", 0],
        part_artifacts(1, 1),
        old_suffixes=(".grm.bin", ".grm.N.bin", ".grm.id"),
        threads=4,
    )

    # Current Raw must select the same full-sample v2 builder while keeping
    # its unsuffixed output names; typed --part 1 1 keeps its own suffix.
    bare_raw, _ = current_pair(
        work,
        "bare_additive_current",
        ["--bfile", prefix, "--make-grm"],
        ["--bfile", prefix, "--part", 1, 1],
        BINARY_ARTIFACTS,
        part_artifacts(1, 1),
    )
    assert not Path(f"{bare_raw}.part_1_1.grm.bin").exists(), "Raw full-sample output gained a part suffix"
    dominance_raw, _ = current_pair(
        work,
        "bare_dominance_current",
        ["--bfile", prefix, "--make-grm-d"],
        ["--bfile", prefix, "--part", 1, 1, "--dominance"],
        DOMINANCE_ARTIFACTS,
        part_artifacts(1, 1, dominance=True),
    )
    assert not Path(f"{dominance_raw}.part_1_1.d.grm.bin").exists(), "Raw dominance output gained a part suffix"
    x_raw, _ = current_pair(
        x_work,
        "bare_xchr_current",
        ["--bfile", x_prefix, "--make-grm-xchr", "--update-sex", sex_file, "--dc", 0],
        ["--bfile", x_prefix, "--part", 1, 1, "--xchr", "--update-sex", sex_file, "--xchr-dc", 0],
        BINARY_ARTIFACTS,
        part_artifacts(1, 1),
    )
    assert not Path(f"{x_raw}.part_1_1.grm.bin").exists(), "Raw X output gained a part suffix"

    # Generic filters stay on the v2 path; the options that select the older
    # construction workflow keep their existing behavior and file names.
    current_pair(
        work,
        "bare_maf_current",
        ["--bfile", prefix, "--make-grm", "--maf", 0.1],
        ["--bfile", prefix, "--part", 1, 1, "--maf", 0.1],
        BINARY_ARTIFACTS,
        part_artifacts(1, 1),
    )
    current_pair(
        work,
        "bare_gzip_stays_v1_current",
        ["--bfile", prefix, "--make-grm", "--make-grm-gz"],
        ["--bfile", prefix, "--output-format", "gz"],
        GZ_ARTIFACTS,
        GZ_ARTIFACTS,
    )
    current_pair(
        work,
        "bare_region_stays_v1_current",
        ["--bfile", prefix, "--make-grm", "--extract-snp", "rs0"],
        ["--bfile", prefix, "--extract-snp", "rs0"],
        BINARY_ARTIFACTS,
        BINARY_ARTIFACTS,
    )

    # The reference's bare --make-grm trigger selected the v2 builder, while
    # the legacy-only --make-grm-v1 trigger stayed on the construction
    # workflow. The typed --part 1 1 run is the pinned v2-builder role
    # (bare_additive); compare it against the current legacy-only raw trigger
    # on a polymorphic fixture. Both write the same IDs and counts, and their
    # GRM values agree within single-precision rounding rather than byte for
    # byte.
    polymorphic_markers = [row for row in synthetic_markers() if len(set(row)) > 1]
    polymorphic_prefix = Path(work) / "input" / "v2_polymorphic"
    write_plink(polymorphic_prefix, polymorphic_markers)
    v2_builder = run_gcta(
        gcta,
        work,
        "bare_vs_legacy_only_v2",
        ["grm", "build", "--bfile", polymorphic_prefix, "--part", "1", "1"],
        threads=4,
        thread_flag="--threads",
    )
    legacy_only = run_gcta(
        gcta,
        work,
        "bare_vs_legacy_only_legacy",
        ["--bfile", polymorphic_prefix, "--make-grm-v1"],
        threads=4,
    )
    assert Path(f"{v2_builder}.part_1_1.grm.id").read_bytes() == Path(f"{legacy_only}.grm.id").read_bytes()
    assert Path(f"{v2_builder}.part_1_1.grm.N.bin").read_bytes() == Path(f"{legacy_only}.grm.N.bin").read_bytes()
    assert_grm_equal(f"{v2_builder}.part_1_1", legacy_only)
    print("Passed typed grm build v2/legacy-workflow equivalence: bare_vs_legacy_only")

    sparse = (".grm.sp", ".grm.id")
    pair(
        work,
        "sparse_default",
        "build",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff"],
        ["--bfile", prefix, "--sparse-cutoff"],
        sparse,
    )
    _, sparse_next = pair(
        work,
        "sparse_explicit",
        "build",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.2],
        ["--bfile", prefix, "--sparse-cutoff", 0.2],
        sparse,
        threads=4,
    )
    assert not Path(f"{sparse_next}.grm.bin").exists(), "sparse v2 build wrote dense artifacts"
    pair(
        work,
        "part_sparse",
        "build",
        ["--bfile", prefix, "--make-grm-part", 2, 2, "--sparse-cutoff"],
        ["--bfile", prefix, "--part", 2, 2, "--sparse-cutoff"],
        (".part_2_2.grm.sp", ".part_2_2.grm.id"),
    )
    pair(
        work,
        "dominance_sparse_part",
        "build",
        ["--bfile", prefix, "--make-grm-d-part", 3, 1, "--sparse-cutoff", 0.1],
        ["--bfile", prefix, "--part", 3, 1, "--dominance", "--sparse-cutoff", 0.1],
        (".part_3_1.d.grm.sp", ".part_3_1.d.grm.id"),
    )
    pair(
        work,
        "mbfile_sparse",
        "build",
        ["--mbfile", file_list, "--make-grm", "--sparse-cutoff"],
        ["--mbfile", file_list, "--sparse-cutoff"],
        sparse,
    )

    big_work = Path(work) / "big_k"
    big_ids = [0, 1, 2, 3, 4]
    big_matrix = [[1.0 + 0.05 * row if row == column else 0.05 for column in big_ids] for row in big_ids]
    for row, column, value in ((1, 0, 0.8), (3, 2, 0.7), (4, 0, 0.6)):
        big_matrix[row][column] = big_matrix[column][row] = value
    source = big_work / "input" / "source"
    write_manual_grm(source, big_ids, big_matrix)
    keep = big_work / "input" / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in big_ids), encoding="utf-8")
    big_remove = big_work / "input" / "remove.txt"
    big_remove.write_text("F1 I4\n", encoding="utf-8")

    pair(
        big_work,
        "big_k_sparse",
        "prune-big-k",
        ["--grm", source, "--make-bK-sparse", 0.25],
        ["--grm", source, "--threshold", 0.25, "--sparse"],
        sparse,
    )
    _, valued_sparse_next = pair(
        big_work,
        "big_k_sparse_custom",
        "prune-big-k",
        ["--grm", source, "--make-bK-sparse", 0.25, 0.9],
        ["--grm", source, "--threshold", 0.25, "--sparse", "--set-value", 0.9],
        sparse,
        threads=4,
    )
    assert not Path(f"{valued_sparse_next}.grm.N.bin").exists(), "sparse big-K wrote a count matrix"
    pair(
        big_work,
        "big_k_dense_custom",
        "prune-big-k",
        ["--grm", source, "--make-bK", 0.25, 0.5, "--keep", keep, "--remove", big_remove],
        ["--grm", source, "--threshold", 0.25, "--set-value", 0.5, "--keep", keep, "--remove", big_remove],
        (".grm.bin", ".grm.N.bin", ".grm.id"),
    )

    # BGEN and PGEN sources build through the same v2 modules: the typed
    # builder auto-selects the v2 path, and without --part it writes
    # unsuffixed artifacts exactly like the bare raw triggers on the pinned
    # reference. The rows carry the representative thread counts.
    standard = (".grm.bin", ".grm.N.bin", ".grm.id")
    bgen_dir = work / "input" / "bgen_pgen"
    soft_prefix = bgen_dir / "soft"
    write_probability_bgen(soft_prefix, SOFT_MARKERS)
    soft_bgen = soft_prefix.with_suffix(".bgen")
    soft_sample = soft_prefix.with_suffix(".sample")
    mbgen_parts = []
    for part, part_markers in enumerate((SOFT_MARKERS[:2], SOFT_MARKERS[2:])):
        part_prefix = bgen_dir / f"mbgen_part_{part}"
        write_probability_bgen(part_prefix, part_markers)
        mbgen_parts.append(part_prefix.with_suffix(".bgen"))
    mbgen_list = bgen_dir / "mbgen.txt"
    mbgen_list.write_text("".join(f"{path}\n" for path in mbgen_parts), encoding="utf-8")
    pgen_prefix = bgen_dir / "pgen_src"
    write_pgen(pgen_prefix, synthetic_markers())
    mbpfile_parts = []
    for part in range(2):
        part_prefix = bgen_dir / f"mbpfile_part_{part}"
        write_pgen(part_prefix, synthetic_markers(8, 6))
        mbpfile_parts.append(part_prefix)
    mbpfile_list = bgen_dir / "mbpfile.txt"
    mbpfile_list.write_text("".join(f"{path}\n" for path in mbpfile_parts), encoding="utf-8")
    x_pgen_prefix = bgen_dir / "pgen_x"
    write_pgen(x_pgen_prefix, X_PGEN_MARKERS, chromosomes=[23] * len(X_PGEN_MARKERS), sexes=X_PGEN_SEXES)

    pair(
        work,
        "bgen_build_additive",
        "build",
        ["--bgen", soft_bgen, "--sample", soft_sample, "--make-grm"],
        ["--bgen", soft_bgen, "--sample", soft_sample],
        standard,
        threads=4,
    )
    pair(
        work,
        "bgen_build_mbgen",
        "build",
        ["--mbgen", mbgen_list, "--sample", soft_sample, "--make-grm"],
        ["--mbgen", mbgen_list, "--sample", soft_sample],
        standard,
    )
    pair(
        work,
        "pgen_build_additive",
        "build",
        ["--pfile", pgen_prefix, "--make-grm"],
        ["--pfile", pgen_prefix],
        standard,
    )
    pair(
        work,
        "pgen_build_mbpfile",
        "build",
        ["--mbpfile", mbpfile_list, "--make-grm"],
        ["--mbpfile", mbpfile_list],
        standard,
        threads=4,
    )
    # PGEN X-chromosome construction has a documented scientific drift
    # between HEAD and the pinned reference (docs/development/known_issues.md):
    # the typed builder matches HEAD raw, so this row is pinned against the
    # independent numerical oracle instead of a pinned byte comparison.
    x_output = run_gcta(
        gcta,
        work,
        "pgen_build_xchr_oracle",
        ["grm", "build", "--pfile", x_pgen_prefix, "--xchr"],
        threads=4,
        thread_flag="--threads",
    )
    expected_values, expected_counts = expected_x_pgen_grm(True, False)
    assert_floats_close(read_floats(Path(f"{x_output}.grm.bin")), expected_values, x_output)
    assert_floats_close(read_floats(Path(f"{x_output}.grm.N.bin")), expected_counts, x_output)

    # The dominance row rides the update-ref-allele flip of the BGEN coverage
    # fixture; the X row reads sex from the BGEN sample file.
    dominance_prefix = bgen_dir / "dominance"
    write_bgen(dominance_prefix, P3_MARKERS)
    dominance_refs = bgen_dir / "dominance_refs.txt"
    dominance_refs.write_text(
        "".join(f"rs{index} {'G' if index in P3_REVERSED else 'A'}\n" for index in range(len(P3_MARKERS))),
        encoding="utf-8",
    )
    pair(
        work,
        "bgen_build_dominance",
        "build",
        [
            "--bgen",
            dominance_prefix.with_suffix(".bgen"),
            "--sample",
            dominance_prefix.with_suffix(".sample"),
            "--update-ref-allele",
            dominance_refs,
            "--make-grm-d",
        ],
        [
            "--bgen",
            dominance_prefix.with_suffix(".bgen"),
            "--sample",
            dominance_prefix.with_suffix(".sample"),
            "--update-ref-allele",
            dominance_refs,
            "--dominance",
        ],
        DOMINANCE_ARTIFACTS,
    )

    x_bgen_prefix = write_bgen_x_fixture(bgen_dir / "x")
    pair(
        work,
        "bgen_build_xchr",
        "build",
        [
            "--bgen",
            x_bgen_prefix.with_suffix(".bgen"),
            "--sample",
            x_bgen_prefix.with_suffix(".sample"),
            "--make-grm-xchr",
        ],
        ["--bgen", x_bgen_prefix.with_suffix(".bgen"), "--sample", x_bgen_prefix.with_suffix(".sample"), "--xchr"],
        standard,
        threads=4,
    )

    # Raw --dc and typed --xchr-dc select the same X dosage compensation.
    # Check current Raw as well as the reference so a dropped option cannot
    # hide behind matching reference/typed default outputs.
    for dc in (0, 1):
        bgen_input = [
            "--bgen",
            x_bgen_prefix.with_suffix(".bgen"),
            "--sample",
            x_bgen_prefix.with_suffix(".sample"),
        ]
        typed = run_gcta(
            gcta,
            work,
            f"bgen_x_dc{dc}_typed",
            ["grm", "build", *bgen_input, "--xchr", "--dc", dc],
            threads=4,
            thread_flag="--threads",
        )
        alias = run_gcta(
            gcta,
            work,
            f"bgen_x_dc{dc}_alias",
            ["grm", "build", *bgen_input, "--xchr", "--xchr-dc", dc],
            threads=4,
            thread_flag="--threads",
        )
        raw = run_gcta(
            gcta,
            work,
            f"bgen_x_dc{dc}_raw",
            [*bgen_input, "--make-grm-xchr", "--dc", dc],
            threads=4,
        )
        reference_output = None
        if reference:
            reference_output = run_gcta(
                reference, work, f"bgen_x_dc{dc}_reference", [*bgen_input, "--make-grm-xchr", "--dc", dc], threads=4
            )
        for suffix in standard:
            expected = Path(f"{alias}{suffix}").read_bytes()
            assert Path(f"{typed}{suffix}").read_bytes() == expected, f"typed BGEN X --dc {dc} differs on {suffix}"
            assert Path(f"{raw}{suffix}").read_bytes() == expected, f"raw BGEN X --dc {dc} differs on {suffix}"
            if reference_output:
                assert Path(f"{reference_output}{suffix}").read_bytes() == expected, (
                    f"reference BGEN X --dc {dc} differs on {suffix}"
                )
        mode = "no" if dc == 0 else "full"
        assert f"Switch to the {mode} dosage compensation mode." in Path(f"{typed}.log").read_text(encoding="utf-8")

        pgen_typed = run_gcta(
            gcta,
            work,
            f"pgen_x_dc{dc}_typed",
            ["grm", "build", "--pfile", x_pgen_prefix, "--xchr", "--dc", dc],
            threads=4,
            thread_flag="--threads",
        )
        pgen_alias = run_gcta(
            gcta,
            work,
            f"pgen_x_dc{dc}_alias",
            ["grm", "build", "--pfile", x_pgen_prefix, "--xchr", "--xchr-dc", dc],
            threads=4,
            thread_flag="--threads",
        )
        pgen_raw = run_gcta(
            gcta,
            work,
            f"pgen_x_dc{dc}_raw",
            ["--pfile", x_pgen_prefix, "--make-grm-xchr", "--dc", dc],
            threads=4,
        )
        for suffix in standard:
            expected = Path(f"{pgen_alias}{suffix}").read_bytes()
            assert Path(f"{pgen_typed}{suffix}").read_bytes() == expected, f"typed PGEN X --dc {dc} differs on {suffix}"
            assert Path(f"{pgen_raw}{suffix}").read_bytes() == expected, f"raw PGEN X --dc {dc} differs on {suffix}"

    # The update-frequency representative keeps the MAF band of the BGEN
    # coverage fixture so the supplied frequencies visibly filter markers.
    update_prefix = bgen_dir / "update_freq"
    write_bgen(update_prefix, P4_MARKERS)
    update_frequencies = bgen_dir / "update_freqs.txt"
    update_frequencies.write_text(
        "".join(f"rs{index} {allele} {frequency}\n" for index, (allele, frequency) in enumerate(P4_SUPPLIED)),
        encoding="utf-8",
    )
    pair(
        work,
        "bgen_build_update_freq",
        "build",
        [
            "--bgen",
            update_prefix.with_suffix(".bgen"),
            "--sample",
            update_prefix.with_suffix(".sample"),
            "--update-freq",
            update_frequencies,
            "--maf",
            0.2,
            "--max-maf",
            0.45,
            "--make-grm",
        ],
        [
            "--bgen",
            update_prefix.with_suffix(".bgen"),
            "--sample",
            update_prefix.with_suffix(".sample"),
            "--update-freq",
            update_frequencies,
            "--maf",
            0.2,
            "--max-maf",
            0.45,
        ],
        standard,
        threads=4,
    )

    # The compression row proves the zlib-compressed BGEN stream decodes to
    # the same v2 builder output as the uncompressed one on the reference.
    compression_prefix = bgen_dir / "compression"
    write_bgen(compression_prefix, RECODE_MARKERS, compression="zlib")
    pair(
        work,
        "bgen_build_compression_zlib",
        "build",
        [
            "--bgen",
            compression_prefix.with_suffix(".bgen"),
            "--sample",
            compression_prefix.with_suffix(".sample"),
            "--make-grm",
        ],
        ["--bgen", compression_prefix.with_suffix(".bgen"), "--sample", compression_prefix.with_suffix(".sample")],
        standard,
    )
    check_multi_block_missing_grm(gcta, work)
    check_metal_block_width_grm(gcta, work)


def check_metal_block_width_grm(gcta, work):
    """Exercise the v2 marker-block accumulator (`GRM::process_make_grm` and
    `process_make_grmx`) on Metal across a 1,100-marker fixture whose 1024-wide
    device blocks and 128-wide CPU blocks both end in a partial tail, covering
    first-partition SYRK, cross-partition GEMM+SYRK and the X-chromosome path."""
    if sys.platform != "darwin":
        return
    work = Path(work)
    sample_count = 20
    marker_count = 1100
    genotypes = []
    for marker in range(marker_count):
        row = [(sample + marker) % 3 for sample in range(sample_count)]
        for sample in range(sample_count):
            if (marker * 37 + sample * 13) % 89 == 0:
                row[sample] = None
        genotypes.append(row)

    auto_prefix = Path(work) / "input" / "metal_block_auto"
    write_plink(auto_prefix, genotypes, chromosomes=[1 + marker % 4 for marker in range(marker_count)])
    x_prefix = Path(work) / "input" / "metal_block_xchr"
    write_plink(x_prefix, genotypes, chromosomes=[23] * marker_count)
    sex_file = Path(work) / "input" / "metal_block_sex.txt"
    sex_file.write_text(
        "".join(f"F1 I{sample} {1 if sample % 2 == 0 else 2}\n" for sample in range(sample_count)),
        encoding="utf-8",
    )

    # Independent Python pairwise non-missing counts over the autosome marker set.
    expected_auto_counts = [
        float(
            sum(genotypes[marker][i] is not None and genotypes[marker][j] is not None for marker in range(marker_count))
        )
        for i in range(sample_count)
        for j in range(i + 1)
    ]

    def run_metal(name, arguments):
        output = work / name
        environment = os.environ.copy()
        environment["OMP_NUM_THREADS"] = "1"
        environment["OMP_DYNAMIC"] = "FALSE"
        environment["VECLIB_MAXIMUM_THREADS"] = "1"
        command = [str(Path(gcta).resolve()), *[str(arg) for arg in arguments], "--out", str(output), "--threads", "1"]
        result = subprocess.run(
            command,
            cwd=work,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=120,
            check=False,
        )
        (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
        if result.returncode != 0:
            output_lines = result.stdout.splitlines()
            unavailable_diagnostics = (
                "Error: --device metal: Metal backend requested, but GCTA was built without GCTA_ENABLE_METAL",
                "Error: --device metal: no Metal device is available",
            )
            metal_unavailable = (
                result.returncode == 1
                and len(output_lines) >= 2
                and output_lines[-2] in unavailable_diagnostics
                and output_lines[-1] == "An error occurs, please check the options or data"
            )
            if metal_unavailable:
                print(f"SKIP: Metal block-width GRM is unavailable on this host ({output_lines[-2]})")
                return None
        assert result.returncode == 0, f"Metal GRM failed: {' '.join(command)}\n{result.stdout}"
        return output

    scenarios = [
        ("part_1_1", auto_prefix, ["--part", 1, 1], ".part_1_1", True),
        ("part_2_1", auto_prefix, ["--part", 2, 1], ".part_2_1", True),
        ("part_2_2", auto_prefix, ["--part", 2, 2], ".part_2_2", True),
        (
            "xchr_part_1_1",
            x_prefix,
            ["--part", 1, 1, "--xchr", "--update-sex", sex_file, "--xchr-dc", 0],
            ".part_1_1",
            False,
        ),
    ]
    for name, source_prefix, extra_args, part_suffix, check_counts_oracle in scenarios:
        cpu_base = run_gcta(
            gcta,
            work,
            f"{name}_metal_ref_cpu",
            ["grm", "build", "--bfile", source_prefix, *extra_args, "--device", "cpu"],
        )
        metal_base = run_metal(
            f"{name}_metal_device", ["grm", "build", "--bfile", source_prefix, *extra_args, "--device", "metal"]
        )
        if metal_base is None:
            return
        cpu_grm = Path(f"{cpu_base}{part_suffix}.grm.bin")
        metal_grm = Path(f"{metal_base}{part_suffix}.grm.bin")
        cpu_n = Path(f"{cpu_base}{part_suffix}.grm.N.bin")
        metal_n = Path(f"{metal_base}{part_suffix}.grm.N.bin")
        assert (
            Path(f"{metal_base}{part_suffix}.grm.id").read_bytes()
            == Path(f"{cpu_base}{part_suffix}.grm.id").read_bytes()
        ), f"{name}: Metal GRM IDs differ from CPU"
        assert metal_n.read_bytes() == cpu_n.read_bytes(), f"{name}: Metal count matrix differs from CPU"
        if check_counts_oracle:
            # v2 partition N files store consecutive lower-triangle rows pair1
            # with pair1 + 1 entries each; match their exact contiguous slice
            # of the full pairwise count oracle.
            row_offsets = [0]
            for row in range(1, sample_count + 1):
                row_offsets.append(row_offsets[-1] + row)
            values = list(read_floats(metal_n))
            matches_oracle = any(
                values == expected_auto_counts[row_offsets[first] : row_offsets[last + 1]]
                for first in range(sample_count)
                for last in range(first, sample_count)
                if row_offsets[last + 1] - row_offsets[first] == len(values)
            )
            assert matches_oracle, f"{name}: Metal pairwise counts differ from Python"
        assert_floats_close(
            read_floats(metal_grm),
            read_floats(cpu_grm),
            metal_grm,
            rel_tol=2e-5,
            abs_tol=2e-5,
        )
        assert_compute_device_line(Path(f"{cpu_base}{part_suffix}.log"), device="cpu")
        assert_compute_device_line(Path(f"{metal_base}{part_suffix}.log"), device="metal", gpu_id=0)
        print(f"Passed Metal block-width GRM comparison: {name}")


def check_multi_block_missing_grm(gcta, work):
    """GRM slots are reused across marker blocks (128 markers per block on
    CPU, 1024 on CUDA). The reference only OR-ed each BGEN/PGEN marker's
    missing bits into the slot without clearing them, so .grm.N.bin (and the
    GRM values divided by it) undercounted once missing calls met a second
    block. Compare the exact pairwise non-missing counts against Python."""
    sample_count = 6
    marker_count = 1100
    genotypes = []
    for marker in range(marker_count):
        # Two samples of every genotype per marker, so removing one missing
        # sample per marker never leaves a monomorphic marker behind.
        genotypes.append([(sample + marker) % 3 for sample in range(sample_count)])
    for sample in range(sample_count):
        for marker in (
            (sample * 131 + 7) % marker_count,
            (sample * 131 + 135) % marker_count,
            marker_count - 1 - sample,
        ):
            genotypes[marker][sample] = None

    expected_counts = [
        sum(
            1 for marker in range(marker_count) if genotypes[marker][i] is not None and genotypes[marker][j] is not None
        )
        for i in range(sample_count)
        for j in range(i + 1)
    ]

    bgen_dir = Path(work) / "input" / "multi_block_missing"
    hard_probs = ((255, 0), (0, 255), (0, 0))
    bgen_markers = [[None if value is None else hard_probs[value] for value in row] for row in genotypes]
    soft = bgen_dir / "soft"
    write_probability_bgen(soft, bgen_markers)
    part_prefixes = []
    for part, part_markers in enumerate((bgen_markers[:550], bgen_markers[550:])):
        part_prefix = bgen_dir / f"part_{part}"
        write_probability_bgen(part_prefix, part_markers)
        part_prefixes.append(part_prefix.with_suffix(".bgen"))
    mbgen_list = bgen_dir / "mbgen.txt"
    mbgen_list.write_text("".join(f"{path}\n" for path in part_prefixes), encoding="utf-8")

    pgen_prefix = bgen_dir / "pgen"
    write_pgen(pgen_prefix, genotypes)

    bgen_out = run_gcta(
        gcta,
        work,
        "bgen_missing",
        ["grm", "build", "--bgen", soft.with_suffix(".bgen"), "--sample", soft.with_suffix(".sample")],
        thread_flag="--threads",
    )
    assert list(read_floats(f"{bgen_out}.grm.N.bin")) == expected_counts, "BGEN GRM N undercounted missing calls"

    mbgen_out = run_gcta(
        gcta,
        work,
        "mbgen_missing",
        ["grm", "build", "--mbgen", mbgen_list, "--sample", soft.with_suffix(".sample")],
        thread_flag="--threads",
    )
    assert list(read_floats(f"{mbgen_out}.grm.N.bin")) == expected_counts, "multi-BGEN GRM N undercounted missing calls"

    pgen_out = run_gcta(
        gcta,
        work,
        "pgen_missing",
        ["grm", "build", "--pfile", pgen_prefix],
        thread_flag="--threads",
    )
    assert list(read_floats(f"{pgen_out}.grm.N.bin")) == expected_counts, "PGEN GRM N undercounted missing calls"

    converted = Path(work) / "converted_missing"
    run_gcta(
        gcta,
        work,
        "converted_missing",
        ["data", "make-bed", "--bgen", soft.with_suffix(".bgen"), "--sample", soft.with_suffix(".sample")],
        thread_flag="--threads",
    )
    bed_out = run_gcta(gcta, work, "bed_missing", ["grm", "build", "--bfile", converted], thread_flag="--threads")
    assert list(read_floats(f"{bed_out}.grm.N.bin")) == expected_counts, "converted BED GRM N differs"


def check_v2_errors(gcta, work):
    """Contract of the typed v2 modifiers: help 0, usage 2 pre-log, runtime 1 with a log."""
    prefix = make_fixture(work)
    groups = write_groups(work)

    grm = ["grm"]

    for action in ("build", "prune-big-k"):
        code = run_next(gcta, work, f"v2_help_{action}", [*grm, action, "--help"])
        assert code == 0, f"{action} --help: expected exit 0, got {code}"
        assert not (work / f"v2_help_{action}.log").exists(), f"{action} --help must not create a log"
        assert (work / f"v2_help_{action}.console").read_text(encoding="utf-8"), f"{action} --help printed nothing"

    def expect_usage(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*grm, *arguments])
        assert code == 2, f"{name}: expected usage exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log"

    build = ["build", "--bfile", prefix, "--out"]
    expect_usage("part_missing_index", [*build, "part_missing_index", "--part", 2])
    expect_usage("part_extra_value", [*build, "part_extra_value", "--part", 2, 1, 1])
    expect_usage("part_zero_total", [*build, "part_zero_total", "--part", 0, 1])
    expect_usage("part_zero_index", [*build, "part_zero_index", "--part", 2, 0])
    expect_usage("part_negative_total", [*build, "part_negative_total", "--part", -2, 1])
    expect_usage("part_non_integer", [*build, "part_non_integer", "--part", "2.5", 1])
    expect_usage("part_index_above_total", [*build, "part_index_above_total", "--part", 2, 3])
    for value in ("nan", "inf", "-inf"):
        expect_usage(f"sparse_cutoff_{value}", [*build, f"sparse_cutoff_{value}", "--sparse-cutoff", value])
    expect_usage("geno_nan", [*build, "geno_nan", "--part", 2, 1, "--geno", "nan"])
    expect_usage("geno_above_range", [*build, "geno_above_range", "--part", 2, 1, "--geno", 1.1])
    # The v2 builder has no legacy-workflow equivalent for these modifiers, so
    # combining them with the v2 dispatchers is a usage error, not a warning.
    expect_usage("v2_inbred", [*build, "v2_inbred", "--part", 2, 1, "--inbred"])
    expect_usage("v2_f3_diagonal", [*build, "v2_f3_diagonal", "--part", 2, 1, "--f3-diagonal"])
    expect_usage("v2_subpopulation", [*build, "v2_subpopulation", "--part", 2, 1, "--subpopulation-file", groups])
    expect_usage("v2_rm_high_ld", [*build, "v2_rm_high_ld", "--part", 2, 1, "--rm-high-ld", 0.5])
    expect_usage("v2_gz_output", [*build, "v2_gz_output", "--part", 2, 1, "--output-format", "gz"])
    # The v2-only modifiers are silently ignored by the legacy construction
    # workflow, so they are rejected unless --part or --sparse-cutoff is given.
    expect_usage("geno_without_v2", [*build, "geno_without_v2", "--geno", 0.8])
    expect_usage("autosome_num_without_v2", [*build, "autosome_num_without_v2", "--autosome-num", 22])
    expect_usage("xchr_dc_without_v2", [*build, "xchr_dc_without_v2", "--xchr", "--xchr-dc", 0])
    expect_usage("xchr_dc_without_xchr", [*build, "xchr_dc_without_xchr", "--part", 2, 1, "--xchr-dc", 0])
    expect_usage(
        "xchr_dc_conflict",
        [*build, "xchr_dc_conflict", "--part", 1, 1, "--xchr", "--dc", 0, "--xchr-dc", 1],
    )
    expect_usage(
        "xchr_autosome_outside",
        [*build, "xchr_autosome_outside", "--part", 2, 1, "--xchr", "--autosome", "--chr", 23],
    )

    prune = ["prune-big-k", "--grm", "missing", "--out"]
    expect_usage(
        "prune_sparse_binary",
        [*prune, "prune_sparse_binary", "--threshold", 0.05, "--sparse", "--output-format", "binary"],
    )
    expect_usage(
        "prune_sparse_gz", [*prune, "prune_sparse_gz", "--threshold", 0.05, "--sparse", "--output-format", "gz"]
    )
    expect_usage(
        "prune_sparse_gz_input",
        [*prune, "prune_sparse_gz_input", "--threshold", 0.05, "--sparse", "--input-format", "gz"],
    )
    expect_usage(
        "prune_custom_gz",
        [*prune, "prune_custom_gz", "--threshold", 0.05, "--set-value", 0.5, "--output-format", "gz"],
    )
    expect_usage(
        "prune_custom_gz_input",
        [*prune, "prune_custom_gz_input", "--threshold", 0.05, "--set-value", 0.5, "--input-format", "gz"],
    )
    expect_usage(
        "prune_same_in_out", ["prune-big-k", "--grm", "same", "--threshold", 0.05, "--set-value", 0.5, "--out", "same"]
    )
    expect_usage("threshold_nan", [*prune, "threshold_nan", "--threshold", "nan"])
    expect_usage("set_value_nan", [*prune, "set_value_nan", "--threshold", 0.05, "--set-value", "nan"])

    # Runtime failures keep exit 1 with the diagnostics; the partition suffix
    # is already part of the output prefix when the log opens.
    absent_bed = work / "input" / "absent_bed"
    code = run_next(
        gcta,
        work,
        "runtime_missing_bed",
        [*grm, "build", "--bfile", absent_bed, "--part", 2, 1, "--out", "runtime_missing_bed"],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(work / "runtime_missing_bed.part_2_1.log").exists(), "runtime error did not create the suffixed log"
    console = (work / "runtime_missing_bed.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console, console

    absent_grm = work / "input" / "absent_grm"
    code = run_next(
        gcta,
        work,
        "runtime_missing_grm",
        [*grm, "prune-big-k", "--grm", absent_grm, "--threshold", 0.5, "--sparse", "--out", "runtime_missing_grm"],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(work / "runtime_missing_grm.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_missing_grm.console").read_text(encoding="utf-8")
    assert "can't read" in console, console

    # A device that cannot run is rejected before the partition files are
    # created: the failed run leaves the log and no .grm.id. On a build with a
    # usable CUDA device the run succeeds and writes the partition.
    code = run_next(
        gcta,
        work,
        "runtime_device_cuda",
        [*grm, "build", "--bfile", prefix, "--part", 2, 1, "--out", "runtime_device_cuda", "--device", "cuda"],
    )
    if code != 0:
        assert code == 1, f"runtime error: expected exit 1, got {code}"
        assert (work / "runtime_device_cuda.part_2_1.log").exists(), "the rejected device did not create the log"
        assert_compute_device_line(work / "runtime_device_cuda.part_2_1.log", device=None)
        assert not (work / "runtime_device_cuda.part_2_1.grm.id").exists(), "the rejected device left a .grm.id behind"


def write_manual_grm(prefix, ids, matrix, counts=None):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{prefix}.grm.id").write_text("".join(f"F1\tI{index}\n" for index in ids), encoding="utf-8")
    if counts is None:
        counts = [[10.0 for _ in ids] for _ in ids]
    values = [matrix[row][column] for row in range(len(ids)) for column in range(row + 1)]
    count_values = [counts[row][column] for row in range(len(ids)) for column in range(row + 1)]
    Path(f"{prefix}.grm.bin").write_bytes(struct.pack(f"<{len(values)}f", *values))
    Path(f"{prefix}.grm.N.bin").write_bytes(struct.pack(f"<{len(count_values)}f", *count_values))


def make_operation_fixture(work):
    input_dir = Path(work) / "input"
    ids = [0, 1, 2, 3, 4]
    matrix = [[1.0 + 0.05 * row if row == column else 0.05 for column in ids] for row in ids]
    for row, column, value in ((1, 0, 0.8), (3, 2, 0.7), (4, 0, 0.6)):
        matrix[row][column] = matrix[column][row] = value
    source = input_dir / "source"
    counts = [[20.0 for _ in ids] for _ in ids]
    write_manual_grm(source, ids, matrix, counts)

    second_ids = [2, 3, 4, 5, 6]
    second_matrix = [
        [1.0 + 0.1 * row if row == column else (row + column + 1) / 20.0 for column in second_ids]
        for row in range(len(second_ids))
    ]
    second = input_dir / "second"
    write_manual_grm(second, second_ids, second_matrix)
    merge_list = input_dir / "merge.txt"
    merge_list.write_text(f"{source}\n{second}\n", encoding="utf-8")

    subtract = input_dir / "subtract"
    subtract_matrix = [[value * 0.5 for value in row] for row in matrix]
    write_manual_grm(subtract, ids, subtract_matrix)
    subtract_list = input_dir / "subtract.txt"
    subtract_list.write_text(f"{source}\n{subtract}\n", encoding="utf-8")

    keep = input_dir / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in ids), encoding="utf-8")
    remove = input_dir / "remove.txt"
    remove.write_text("F1 I4\n", encoding="utf-8")
    merge_keep = input_dir / "merge_keep.txt"
    merge_keep.write_text("F1 I2\nF1 I3\nF1 I4\n", encoding="utf-8")
    sex = input_dir / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {1 if index % 2 == 0 else 2}\n" for index in ids), encoding="utf-8")
    return source, second, merge_list, subtract_list, keep, remove, merge_keep, sex


def check_operation_pair(gcta, work, name, action, old_arguments, new_arguments, suffixes, threads=1, reference=None):
    old_prefix = None
    if reference:
        old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads)
    else:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["grm", action, *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in suffixes:
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {action}{suffix}: {old_prefix} vs {new_prefix}"
    print(f"Passed typed grm {action} equivalence: {name}")
    return old_prefix, new_prefix


def copy_grm(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".grm.id", ".grm.bin", ".grm.N.bin"):
        shutil.copyfile(f"{source}{suffix}", f"{destination}{suffix}")


def read_grm_table(prefix):
    """(value, count) of a binary GRM keyed by the pair of sample IDs."""
    ids = [tuple(line.split()) for line in Path(f"{prefix}.grm.id").read_text(encoding="utf-8").splitlines()]
    values = read_floats(f"{prefix}.grm.bin")
    count_file = Path(f"{prefix}.grm.N.bin")
    counts = read_floats(count_file) if count_file.exists() else [1.0] * len(values)
    table = {}
    index = 0
    for row in range(len(ids)):
        for column in range(row + 1):
            table[frozenset((ids[row], ids[column]))] = (values[index], counts[index])
            index += 1
    return table


def expected_merged_grm(prefixes, kept_ids):
    """The count-weighted GRM of several GRMs over the samples they share,
    restricted to kept_ids, as the lower triangle in that order."""
    tables = [read_grm_table(prefix) for prefix in prefixes]
    expected = []
    for row in range(len(kept_ids)):
        for column in range(row + 1):
            contributions = [table[frozenset((kept_ids[row], kept_ids[column]))] for table in tables]
            weight = sum(count for _, count in contributions)
            total = sum(value * count for value, count in contributions)
            expected.append((total / weight, weight))
    return expected


def check_align_pair(gcta, work, source, second, threads, reference=None):
    case = Path(work) / f"align_{threads}"
    outputs = []
    legacy_ran = bool(reference)
    if not legacy_ran:
        print("SKIP: align: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    for side in ("legacy", "next"):
        if side == "legacy" and not legacy_ran:
            continue
        side_dir = case / side
        first = side_dir / "source"
        other = side_dir / "second"
        copy_grm(source, first)
        copy_grm(second, other)
        file_list = side_dir / "grms.txt"
        file_list.write_text(f"{first}\n{other}\n", encoding="utf-8")
        if side == "legacy":
            run_gcta(reference, side_dir, "align", ["--mgrm-bin", file_list, "--grm-align"], threads=threads)
        else:
            run_gcta(
                gcta,
                side_dir,
                "align",
                ["grm", "align", "--mgrm", file_list],
                threads=threads,
                thread_flag="--threads",
            )
        outputs.append((first, other))
    if legacy_ran:
        for source_index in range(2):
            for suffix in (".aligned.grm.bin", ".aligned.grm.N.bin", ".aligned.grm.id"):
                old_bytes = Path(f"{outputs[0][source_index]}{suffix}").read_bytes()
                new_bytes = Path(f"{outputs[1][source_index]}{suffix}").read_bytes()
                assert old_bytes == new_bytes, f"Alignment artifact mismatch: {source_index}{suffix}"
    print(f"Passed typed grm align equivalence: {threads} threads")


def assert_pca_cross_thread(first, second):
    assert Path(f"{first}.eigenval").read_bytes() == Path(f"{second}.eigenval").read_bytes()
    old_rows = [line.split() for line in Path(f"{first}.eigenvec").read_text(encoding="utf-8").splitlines()]
    new_rows = [line.split() for line in Path(f"{second}.eigenvec").read_text(encoding="utf-8").splitlines()]
    assert len(old_rows) == len(new_rows)
    for old_row, new_row in zip(old_rows, new_rows, strict=True):
        assert len(old_row) == len(new_row) and old_row[:2] == new_row[:2]
    for column in range(2, len(old_rows[0])):
        flipped = None
        for old_row, new_row in zip(old_rows, new_rows, strict=True):
            old_value = old_row[column]
            new_value = new_row[column]
            assert old_value.removeprefix("-") == new_value.removeprefix("-")
            current = old_value.startswith("-") != new_value.startswith("-")
            if float(old_value) != 0.0:
                if flipped is None:
                    flipped = current
                assert flipped == current, f"Mixed sign changes in PCA column {column - 1}"


def check_operations(gcta, work, reference=None):
    source, second, merge_list, subtract_list, keep, remove, merge_keep, sex = make_operation_fixture(work)
    standard = (".grm.bin", ".grm.N.bin", ".grm.id")

    def op(name, action, old_arguments, new_arguments, suffixes, threads=1):
        return check_operation_pair(
            gcta, work, name, action, old_arguments, new_arguments, suffixes, threads, reference
        )

    op(
        "convert_binary",
        "convert",
        ["--grm", source, "--make-grm-v1"],
        ["--grm", source],
        standard,
        threads=4,
    )
    _, gzip_source = op(
        "convert_gz",
        "convert",
        ["--grm", source, "--make-grm-gz"],
        ["--grm", source, "--output-format", "gz"],
        (".grm.gz", ".grm.id"),
    )
    op(
        "convert_gz_input",
        "convert",
        ["--grm-gz", gzip_source, "--make-grm-v1"],
        ["--grm", gzip_source, "--input-format", "gz"],
        standard,
        threads=4,
    )
    op(
        "write_default",
        "write",
        ["--grm", source, "--make-grm-v1"],
        ["--grm", source],
        standard,
    )
    op(
        "write_gz",
        "write",
        ["--grm", source, "--make-grm-gz"],
        ["--grm", source, "--output-format", "gz"],
        (".grm.gz", ".grm.id"),
        threads=4,
    )
    _, combined_typed = op(
        "write_combined",
        "write",
        [
            "--grm",
            source,
            "--make-grm-v1",
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-cutoff-v1",
            0.5,
            "--grm-adj",
            0.05,
            "--update-sex",
            sex,
            "--dc",
            1,
        ],
        [
            "--grm",
            source,
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-cutoff",
            0.5,
            "--grm-adj",
            0.05,
            "--update-sex",
            sex,
            "--dc",
            1,
        ],
        standard,
        threads=4,
    )

    # Raw cutoff with write modifiers must reach the same full workflow even
    # without --make-grm. The typed baseline above is reference-differential;
    # the reference's no-make-grm form itself writes no artifacts (documented
    # in ADR 0003), so compare current Raw against that typed baseline.
    raw_combined = run_gcta(
        gcta,
        work,
        "raw_cutoff_combined",
        [
            "--grm",
            source,
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-cutoff",
            0.5,
            "--grm-adj",
            0.05,
            "--update-sex",
            sex,
            "--dc",
            1,
        ],
        threads=4,
    )
    for suffix in standard:
        assert Path(f"{raw_combined}{suffix}").read_bytes() == Path(f"{combined_typed}{suffix}").read_bytes(), (
            f"Raw cutoff/write modifiers differ on {suffix}"
        )

    # Pure cutoff keeps its streaming v2 route; a gzip input with adjustment
    # uses write rather than failing on cutoff's unsupported --input-format.
    raw_cutoff = run_gcta(gcta, work, "raw_cutoff_streaming", ["--grm", source, "--grm-cutoff", 0.5])
    typed_cutoff = run_gcta(
        gcta,
        work,
        "raw_cutoff_streaming_typed",
        ["grm", "cutoff", "--grm", source, "--grm-cutoff", 0.5],
        thread_flag="--threads",
    )
    for suffix in standard:
        assert Path(f"{raw_cutoff}{suffix}").read_bytes() == Path(f"{typed_cutoff}{suffix}").read_bytes(), (
            f"Raw streaming cutoff differs on {suffix}"
        )
    raw_gz = run_gcta(
        gcta,
        work,
        "raw_cutoff_gz_adjustment",
        ["--grm-gz", gzip_source, "--grm-cutoff", 0.5, "--grm-adj", 0.05],
    )
    typed_gz = run_gcta(
        gcta,
        work,
        "raw_cutoff_gz_adjustment_typed",
        ["grm", "write", "--grm", gzip_source, "--input-format", "gz", "--grm-cutoff", 0.5, "--grm-adj", 0.05],
        thread_flag="--threads",
    )
    for suffix in standard:
        assert Path(f"{raw_gz}{suffix}").read_bytes() == Path(f"{typed_gz}{suffix}").read_bytes(), (
            f"Raw gzip cutoff/adjustment differs on {suffix}"
        )

    # A multi-GRM write merges over the common samples, so the keep and remove
    # lists index the merged matrix. The pinned reference indexed it by the
    # position in the first GRM, so this row checks the typed output against
    # the count-weighted oracle of the inputs instead of the reference.
    write_multi = run_gcta(
        gcta,
        work,
        "write_multi",
        ["grm", "write", "--mgrm", merge_list, "--keep", merge_keep, "--remove", remove],
        thread_flag="--threads",
    )
    assert Path(f"{write_multi}.grm.id").read_text(encoding="utf-8") == "F1\tI2\nF1\tI3\n"
    merged_oracle = expected_merged_grm([source, second], [("F1", "I2"), ("F1", "I3")])
    assert_floats_close(read_floats(f"{write_multi}.grm.bin"), [value for value, _ in merged_oracle], "write_multi")
    assert_floats_close(
        read_floats(f"{write_multi}.grm.N.bin"), [count for _, count in merged_oracle], "write_multi counts"
    )
    print("Passed typed grm write equivalence: write_multi (oracle)")
    op(
        "merge",
        "merge",
        ["--mgrm-bin", merge_list, "--make-grm-v1"],
        ["--mgrm", merge_list],
        standard,
        threads=4,
    )
    for threads in (1, 4):
        check_align_pair(gcta, work, source, second, threads)

    op(
        "prune_big_k",
        "prune-big-k",
        ["--grm", source, "--make-bK", 0.5, "--save-ram"],
        ["--grm", source, "--threshold", 0.5],
        standard,
        threads=4,
    )
    op(
        "prune_big_k_filtered",
        "prune-big-k",
        ["--grm", source, "--make-bK", 0.5, "--save-ram", "--keep", keep, "--remove", remove],
        ["--grm", source, "--threshold", 0.5, "--keep", keep, "--remove", remove],
        standard,
    )

    pca_next = []
    for threads in (1, 4):
        _, new_prefix = op(
            f"pca_{threads}",
            "pca",
            ["--grm", source, "--pca", 3],
            ["--grm", source, "3"],
            (".eigenval", ".eigenvec"),
            threads=threads,
        )
        pca_next.append(new_prefix)
    assert_pca_cross_thread(*pca_next)
    op(
        "pca_filtered",
        "pca",
        ["--grm", source, "--pca", 2, "--keep", keep, "--remove", remove, "--grm-cutoff-v1", 0.5],
        ["--grm", source, "2", "--keep", keep, "--remove", remove, "--grm-cutoff", 0.5],
        (".eigenval", ".eigenvec"),
        threads=4,
    )
    op(
        "pca_multi",
        "pca",
        ["--mgrm-bin", merge_list, "--pca", 2],
        ["--mgrm", merge_list, "2"],
        (".eigenval", ".eigenvec"),
    )

    op(
        "cutoff_detail",
        "cutoff",
        ["--grm", source, "--make-grm", "--grm-cutoff", 0.5, "--cutoff-detail"],
        ["--grm", source, "--grm-cutoff", 0.5, "--cutoff-detail"],
        (*standard, ".family.txt", ".singleton.txt"),
        threads=4,
    )
    singleton_old, singleton_new = op(
        "singleton",
        "singleton",
        ["--grm", source, "--grm-singleton", 0.5],
        ["--grm", source, 0.5],
        (".family.txt", ".singleton.txt"),
    )
    for prefix in (singleton_old, singleton_new):
        assert not Path(f"{prefix}.grm.bin").exists()
        assert not Path(f"{prefix}.grm.id").exists()

    unified = []
    for side, arguments in (
        ("legacy", ["--mgrm", merge_list, "--unify-grm", "--keep", merge_keep, "--remove", remove]),
        ("next", ["--mgrm", merge_list, "--keep", merge_keep, "--remove", remove]),
    ):
        name = f"unify_{side}"
        if side == "legacy" and not reference:
            print("SKIP: unify: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
            unified.append(None)
            continue
        prefix = run_gcta(
            reference if side == "legacy" else gcta,
            work,
            name,
            arguments if side == "legacy" else ["grm", "unify", *arguments],
            threads=4,
            thread_flag="--threads" if side == "next" else "--thread-num",
        )
        unified.append(prefix)
    if all(unified):
        for basename in (source.name, second.name):
            for suffix in (".grm.id", ".grm.bin"):
                # The pinned reference writes unify artifacts by concatenating
                # the output directory and the source basename without '/';
                # typed preserves that artifact location while using the normal
                # path join on its own side.
                legacy_dir = unified[0].parent
                old_path = legacy_dir.parent / f"{legacy_dir.name}{basename}_{unified[0].name}{suffix}"
                new_path = Path(work) / f"{basename}_{unified[1].name}{suffix}"
                assert old_path.read_bytes() == new_path.read_bytes(), f"Unify mismatch: {old_path} vs {new_path}"
            for prefix in unified:
                assert not (Path(work) / f"{basename}_{prefix.name}.grm.N.bin").exists()
    print("Passed typed grm unify equivalence")

    op(
        "subtract",
        "subtract",
        ["--mgrm", subtract_list, "--subtract-grm"],
        ["--mgrm", subtract_list],
        standard,
        threads=4,
    )


def check_operation_errors(gcta, work):
    for action in (
        "convert",
        "write",
        "merge",
        "align",
        "prune-big-k",
        "pca",
        "cutoff",
        "singleton",
        "unify",
        "subtract",
    ):
        code = run_next(gcta, work, f"help_{action}", ["grm", action, "--help"])
        assert code == 0, f"{action} --help: expected 0, got {code}"
        assert (work / f"help_{action}.console").read_text(encoding="utf-8")

    def expect_usage(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["grm", *arguments])
        assert code == 2, f"{name}: expected usage exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log"

    expect_usage("missing_out", ["convert", "--grm", "missing"])
    expect_usage("missing_input", ["write", "--out", "missing_input"])
    expect_usage("both_inputs", ["write", "--grm", "a", "--mgrm", "b", "--out", "both_inputs"])
    expect_usage("missing_threshold", ["prune-big-k", "--grm", "missing", "--out", "missing_threshold"])
    expect_usage("missing_cutoff", ["cutoff", "--grm", "missing", "--out", "missing_cutoff"])
    expect_usage("dc_without_sex", ["write", "--grm", "missing", "--dc", 1, "--out", "dc_without_sex"])
    expect_usage("multi_cutoff", ["write", "--mgrm", "missing", "--grm-cutoff", 0.5, "--out", "multi_cutoff"])
    raw_multi_code = run_next(
        gcta,
        work,
        "raw_multi_cutoff",
        ["--mgrm-bin", "missing", "--grm-cutoff", 0.5, "--out", "raw_multi_cutoff"],
    )
    assert raw_multi_code == 2, f"Raw multi-GRM cutoff: expected usage exit 2, got {raw_multi_code}"
    assert not (work / "raw_multi_cutoff.log").exists(), "Raw multi-GRM cutoff created a log"
    expect_usage("pca_zero", ["pca", 0, "--grm", "missing", "--out", "pca_zero"])
    expect_usage("legacy_v2_flag", ["unify", "--mgrm", "missing", "--unify-grm", "--out", "legacy_v2_flag"])
    for value in ("nan", "inf"):
        expect_usage(
            f"write_nan_{value}", ["write", "--grm", "missing", "--grm-cutoff", value, "--out", f"write_nan_{value}"]
        )
        expect_usage(
            f"adjust_nan_{value}", ["write", "--grm", "missing", "--grm-adj", value, "--out", f"adjust_nan_{value}"]
        )
        expect_usage(
            f"threshold_nan_{value}",
            ["prune-big-k", "--grm", "missing", "--threshold", value, "--out", f"threshold_nan_{value}"],
        )
        expect_usage(
            f"singleton_nan_{value}", ["singleton", "--grm", "missing", value, "--out", f"singleton_nan_{value}"]
        )

    def expect_runtime(name, arguments, diagnostic):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["grm", *arguments])
        assert code == 1, f"{name}: expected runtime exit 1, got {code}"
        assert Path(f"{output}.log").exists(), f"{name}: runtime error did not create a log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, f"{name}: missing {diagnostic!r}:\n{console}"

    expect_runtime(
        "missing_list", ["merge", "--mgrm", work / "absent.txt", "--out", "missing_list"], "cannot open the file"
    )
    disjoint_a = work / "input" / "disjoint_a"
    disjoint_b = work / "input" / "disjoint_b"
    write_manual_grm(disjoint_a, [0, 1], [[1.0, 0.5], [0.5, 1.0]])
    write_manual_grm(disjoint_b, [2, 3], [[1.0, 0.5], [0.5, 1.0]])
    disjoint_list = work / "input" / "disjoint.txt"
    disjoint_list.write_text(f"{disjoint_a}\n{disjoint_b}\n", encoding="utf-8")
    expect_runtime("no_common", ["merge", "--mgrm", disjoint_list, "--out", "no_common"], "no individual is in common")

    mismatched = work / "input" / "mismatched"
    write_manual_grm(mismatched, [0, 9], [[1.0, 0.5], [0.5, 1.0]])
    mismatch_list = work / "input" / "mismatch.txt"
    mismatch_list.write_text(f"{disjoint_a}\n{mismatched}\n", encoding="utf-8")
    expect_runtime(
        "mismatched_subtract", ["subtract", "--mgrm", mismatch_list, "--out", "mismatched_subtract"], "not same"
    )

    # A device that cannot run is rejected before the PCA outputs exist: the
    # failed run leaves the log and no .eigenval or .eigenvec. On a build with
    # a usable CUDA device the run succeeds and writes them.
    device_grm = work / "input" / "device"
    write_manual_grm(device_grm, [0, 1, 2], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    device_out = work / "runtime_device_cuda"
    code = run_next(
        gcta,
        work,
        "runtime_device_cuda",
        ["grm", "pca", 1, "--grm", device_grm, "--out", device_out, "--device", "cuda", "--threads", 1],
    )
    if code != 0:
        assert code == 1, f"runtime error: expected exit 1, got {code}"
        assert Path(f"{device_out}.log").exists(), "the rejected device did not create the log"
        assert_compute_device_line(f"{device_out}.log", device=None)
        assert not Path(f"{device_out}.eigenval").exists(), "the rejected device left a .eigenval behind"
        assert not Path(f"{device_out}.eigenvec").exists(), "the rejected device left a .eigenvec behind"


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI GRM regression matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "every differential runs its old side there (defaults to "
        "GCTA_LEGACY_REFERENCE from the environment; when omitted the "
        "legacy-side comparisons are skipped with an explicit notice)",
    )
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "artifacts": functools.partial(check_artifacts, reference=args.reference),
        "errors": check_errors,
        "operations": functools.partial(check_operations, reference=args.reference),
        "operation_errors": check_operation_errors,
        "v2_artifacts": functools.partial(check_v2_artifacts, reference=args.reference),
        "v2_errors": check_v2_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI GRM scenario: {args.scenario}")


if __name__ == "__main__":
    main()
