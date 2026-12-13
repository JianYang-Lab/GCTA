#!/usr/bin/env python3

"""Differential tests for the typed `gcta64 cojo` command tree.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta64 cojo ...` invocation of the same analysis and compares the
primary artifacts byte for byte. Logs and console output are not compared:
the new entry point does not reproduce the legacy banner or footer. The
errors scenario pins the parse contract: help exits 0, usage errors exit 2
without creating a log file, and runtime analysis failures keep exit 1.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import assert_tables_close, run_gcta
from test_cojo_matrix import CAUSAL, MARKER_COUNT, simulate

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

SELECT_ARTIFACTS = (".jma.cojo", ".cma.cojo", ".ldr.cojo")
JOINT_ARTIFACTS = (".jma.cojo", ".ldr.cojo")


def run_next(gcta, work_dir, name, arguments, threads=1, timeout=120):
    """Runs a typed `gcta64 <family> ...` invocation and returns the exit code."""
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["MKL_DYNAMIC"] = "FALSE"
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    command = [
        str(Path(gcta).resolve()),
        *(str(argument.resolve() if isinstance(argument, Path) else argument) for argument in arguments),
    ]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
        check=False,
    )
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result.returncode


def assert_artifacts_equal(old_prefix, new_prefix, suffixes, close_suffixes=()):
    """Byte-compares artifacts, falling back to numeric tables only for the named suffixes.

    The joint LD matrix's zero correlations can differ by a few 1e-17 between
    vector reduction orders, so those values use the shared close tolerance
    while every other artifact and suffix stays byte-exact.
    """
    for suffix in suffixes:
        old_path = Path(f"{old_prefix}{suffix}")
        new_path = Path(f"{new_prefix}{suffix}")
        old_bytes = old_path.read_bytes()
        new_bytes = new_path.read_bytes()
        if old_bytes != new_bytes:
            assert suffix in close_suffixes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
            assert_tables_close(old_path, new_path, abs_tol=1e-12)


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, reference=None, close_suffixes=()):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["cojo", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        assert_artifacts_equal(old_prefix, new_prefix, suffixes, close_suffixes)

    print(f"Passed typed cojo equivalence: {name}")


def check_artifacts(gcta, work):
    prefix, meta = simulate(work, "family")
    null_prefix, null_meta = simulate(work, "null", causal=())
    given = Path(work) / "input" / "given.txt"
    given.write_text(f"rs{CAUSAL[0]}\nrs{CAUSAL[1]}\n", encoding="utf-8")
    extracted = Path(work) / "input" / "extracted.txt"
    extracted.write_text("".join(f"rs{marker}\n" for marker in range(1, MARKER_COUNT, 2)), encoding="utf-8")

    summary = ["--bfile", prefix, "--summary-file", meta]
    legacy = ["--bfile", prefix, "--cojo-file", meta]

    check_pair(
        gcta,
        work,
        "select_stepwise",
        [*legacy, "--cojo-slct", "--cojo-p", 0.002],
        ["select", *summary, "--p-cutoff", 0.002],
        SELECT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "select_forward",
        [*legacy, "--cojo-forward", "--cojo-p", 0.002],
        ["select", *summary, "--method", "forward", "--p-cutoff", 0.002],
        SELECT_ARTIFACTS,
    )
    # The legacy top-SNPs+backward combination forced the working p cutoff to
    # 0.5; the new CLI expresses the same analysis with --p-cutoff 0.5.
    check_pair(
        gcta,
        work,
        "backward_top_snps",
        [*legacy, "--cojo-backward", "--cojo-top-SNPs", 3],
        ["select", *summary, "--method", "backward", "--p-cutoff", 0.5],
        JOINT_ARTIFACTS,
        threads=4,
    )
    # Legacy joint+backward ran backward selection and wrote only the joint
    # artifacts; the new equivalent is `select --method backward`.
    check_pair(
        gcta,
        work,
        "joint_backward",
        [*legacy, "--cojo-joint", "--cojo-backward", "--cojo-p", 0.002],
        ["select", *summary, "--method", "backward", "--p-cutoff", 0.002],
        JOINT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "select_top_snps",
        [*legacy, "--cojo-slct", "--cojo-top-SNPs", 2],
        ["select", *summary, "--top-snps", 2],
        SELECT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "select_modifiers",
        [*legacy, "--cojo-slct", "--cojo-p", 0.002, "--cojo-collinear", 0.95, "--cojo-wind", 5000],
        ["select", *summary, "--p-cutoff", 0.002, "--collinearity", 0.95, "--window-kb", 5000],
        SELECT_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "select_filters",
        [*legacy, "--cojo-slct", "--cojo-p", 0.002, "--extract", extracted, "--maf", 0.1],
        ["select", *summary, "--p-cutoff", 0.002, "--extract", extracted, "--maf", 0.1],
        SELECT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "joint",
        [*legacy, "--cojo-joint"],
        ["joint", *summary],
        JOINT_ARTIFACTS,
        threads=4,
        close_suffixes=(".ldr.cojo",),
    )
    check_pair(
        gcta,
        work,
        "joint_genomic_control",
        [*legacy, "--cojo-joint", "--cojo-gc", 2.0],
        ["joint", *summary, "--genomic-control", 2.0],
        JOINT_ARTIFACTS,
        close_suffixes=(".ldr.cojo",),
    )
    check_pair(
        gcta,
        work,
        "joint_genomic_control_auto",
        [*legacy, "--cojo-joint", "--cojo-gc"],
        ["joint", *summary, "--genomic-control", "auto"],
        JOINT_ARTIFACTS,
        threads=4,
        close_suffixes=(".ldr.cojo",),
    )
    check_pair(
        gcta,
        work,
        "conditional_restricted",
        [*legacy, "--cojo-cond", given, "--restrict-output-pC", 0.001],
        ["cond", given, *summary, "--conditional-output-p", 0.001],
        (".given.cojo", ".cma.cojo"),
    )
    check_pair(
        gcta,
        work,
        "sblup",
        [*legacy, "--cojo-sblup", 0.05],
        ["sblup", 0.05, *summary],
        (".sblup.cojo",),
        threads=4,
    )

    # The no-signal run writes none of the primary artifacts on both paths.
    null_legacy = (
        run_gcta(
            _REFERENCE,
            work,
            "no_signal_legacy",
            ["--bfile", null_prefix, "--cojo-file", null_meta, "--cojo-slct", "--cojo-p", 1e-5],
        )
        if _REFERENCE
        else None
    )
    null_next = run_gcta(
        gcta,
        work,
        "no_signal_next",
        ["cojo", "select", "--bfile", null_prefix, "--summary-file", null_meta, "--p-cutoff", 1e-5],
        thread_flag="--threads",
    )
    for suffix in SELECT_ARTIFACTS:
        if null_legacy:
            assert not Path(f"{null_legacy}{suffix}").exists(), f"no-signal legacy wrote {suffix}"
        assert not Path(f"{null_next}{suffix}").exists(), f"no-signal next wrote {suffix}"
    print("Passed typed cojo equivalence: no_signal")

    check_diff_freq(gcta, work)
    check_region_filters(gcta, work)


def check_region_filters(gcta, work):
    """The six legacy region/single-SNP filters reach every COJO action through the shared loader."""
    prefix, meta = simulate(work, "region")
    given = Path(work) / "input" / "given_region.txt"
    given.write_text("rs0\nrs1\n", encoding="utf-8")
    summary = ["--bfile", prefix, "--summary-file", meta]
    legacy = ["--bfile", prefix, "--cojo-file", meta]

    check_pair(
        gcta,
        work,
        "region_select_exclude_snp",
        [*legacy, "--cojo-slct", "--cojo-p", 0.002, "--exclude-snp", "rs5"],
        ["select", *summary, "--p-cutoff", 0.002, "--exclude-snp", "rs5"],
        SELECT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "region_select_extract_region_snp",
        [*legacy, "--cojo-slct", "--cojo-p", 0.002, "--extract-region-snp", "rs5", 1],
        ["select", *summary, "--p-cutoff", 0.002, "--extract-region-snp", "rs5", 1],
        SELECT_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "region_joint_extract_snp",
        [*legacy, "--cojo-joint", "--extract-snp", "rs5"],
        ["joint", *summary, "--extract-snp", "rs5"],
        JOINT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "region_cond_exclude_snp",
        [*legacy, "--cojo-cond", given, "--exclude-snp", "rs5"],
        ["cond", given, *summary, "--exclude-snp", "rs5"],
        (".given.cojo", ".cma.cojo"),
    )
    check_pair(
        gcta,
        work,
        "region_sblup_extract_region_bp",
        [*legacy, "--cojo-sblup", 0.05, "--extract-region-bp", 1, 1020, 1],
        ["sblup", 0.05, *summary, "--extract-region-bp", 1, 1020, 1],
        (".sblup.cojo",),
    )
    # The filters select on both paths: rs5 is gone from the excluding runs
    # and is the only SNP of the single-SNP joint analysis.
    assert "rs5" not in listed_snps(f"{work}/region_select_exclude_snp_next.cma.cojo", 1)
    assert "rs5" not in listed_snps(f"{work}/region_cond_exclude_snp_next.cma.cojo", 1)
    assert listed_snps(f"{work}/region_joint_extract_snp_next.jma.cojo", 1) == {"rs5"}
    print("Passed typed cojo region filters")


def shifted_summary(meta, target, deltas):
    """Copy of a summary file with the frequency column of the named SNPs moved by a delta."""
    rows = [line.split() for line in Path(meta).read_text(encoding="utf-8").splitlines()]
    for row in rows[1:]:
        if row[0] in deltas:
            row[3] = f"{float(row[3]) + deltas[row[0]]:.17g}"
    Path(target).write_text("\n".join(" ".join(row) for row in rows) + "\n", encoding="utf-8")
    return target


def listed_snps(path, column=0, header=True):
    """Values of one column of a text table; most COJO tables name their SNPs in column 2."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    return {line.split()[column] for line in (lines[1:] if header else lines) if line.strip()}


def check_diff_freq(gcta, work):
    """--diff-freq owns the summary-versus-reference frequency check of every COJO action.

    The documented legacy flag is absent from the pinned reference, whose
    threshold is hard-wired to 0.2, so the non-default values have typed-only
    behavioral assertions: a SNP whose summary frequency differs from the
    reference sample by the threshold or more is dropped and listed in
    <out>.freq.badsnps, a difference strictly below the threshold passes,
    and --diff-freq 1 only rejects the extreme 0-versus-1 difference, so it
    is not a disable switch. The flag is the identity on a summary whose
    frequencies match the reference.
    """
    prefix, meta = simulate(work, "diff_freq")
    big = shifted_summary(meta, work / "shift_big.ma", {"rs2": 0.5, "rs7": -0.3})
    small = shifted_summary(meta, work / "shift_small.ma", {"rs3": 0.1})
    given = work / "given.txt"
    given.write_text("rs0\nrs1\n", encoding="utf-8")
    # action: arguments, the artifacts of the identity check, and the (file,
    # SNP column, header) of an artifact that names the retained SNPs. Stepwise
    # selection only reports the selected SNPs, so it has no such artifact.
    actions = {
        "select": (["select", "--p-cutoff", 0.002], SELECT_ARTIFACTS, None),
        "joint": (["joint"], JOINT_ARTIFACTS, (".jma.cojo", 1, True)),
        "cond": (["cond", given], (".given.cojo", ".cma.cojo"), (".cma.cojo", 1, True)),
        "sblup": (["sblup", 0.05], (".sblup.cojo",), (".sblup.cojo", 0, False)),
    }

    def run(name, action, summary, extra=()):
        return run_gcta(
            gcta,
            work,
            name,
            ["cojo", *actions[action][0], "--bfile", prefix, "--summary-file", summary, *extra],
            thread_flag="--threads",
        )

    for action, (_, identity_artifacts, retained) in actions.items():
        identity = run(f"diff_freq_identity_{action}", action, meta, ["--diff-freq", 1])
        plain = run(f"diff_freq_plain_{action}", action, meta)
        for suffix in identity_artifacts:
            assert Path(f"{identity}{suffix}").read_bytes() == Path(f"{plain}{suffix}").read_bytes(), (
                f"diff_freq_identity_{action}: --diff-freq 1 changed a matching summary: {suffix}"
            )

        default = run(f"diff_freq_default_{action}", action, big)
        assert listed_snps(f"{default}.freq.badsnps") == {"rs2", "rs7"}, action
        at_one = run(f"diff_freq_at_one_{action}", action, big, ["--diff-freq", 1])
        assert not Path(f"{at_one}.freq.badsnps").exists(), f"{action}: --diff-freq 1 still wrote .freq.badsnps"
        if retained is not None:
            suffix, column, header = retained
            assert not {"rs2", "rs7"} & listed_snps(f"{default}{suffix}", column, header), action
            assert {"rs2", "rs7"} <= listed_snps(f"{at_one}{suffix}", column, header), action

    # A shift inside the default threshold survives it and fails a tighter one.
    kept = run("diff_freq_small_default", "joint", small)
    assert not Path(f"{kept}.freq.badsnps").exists(), "a 0.1 shift must pass the default threshold"
    assert "rs3" in listed_snps(f"{kept}.jma.cojo", 1)
    strict = run("diff_freq_small_strict", "joint", small, ["--diff-freq", 0.05])
    assert listed_snps(f"{strict}.freq.badsnps") == {"rs3"}
    assert "rs3" not in listed_snps(f"{strict}.jma.cojo", 1)

    # The threshold is exclusive: rs7 has a reference frequency of exactly
    # 0.5, so a shift of 0.25 differs from it by exactly the 0.25 threshold
    # and is dropped, while half the threshold survives.
    boundary = shifted_summary(meta, work / "shift_boundary.ma", {"rs7": 0.25})
    at_threshold = run("diff_freq_boundary_equal", "joint", boundary, ["--diff-freq", 0.25])
    assert listed_snps(f"{at_threshold}.freq.badsnps") == {"rs7"}
    assert "rs7" not in listed_snps(f"{at_threshold}.jma.cojo", 1)
    below = shifted_summary(meta, work / "shift_boundary_below.ma", {"rs7": 0.125})
    under_threshold = run("diff_freq_boundary_below", "joint", below, ["--diff-freq", 0.25])
    assert not Path(f"{under_threshold}.freq.badsnps").exists()
    assert "rs7" in listed_snps(f"{under_threshold}.jma.cojo", 1)

    # --diff-freq 1 is not a disable switch: rs0 is monomorphic in the
    # reference sample (frequency 0), so a summary frequency of 1 differs by
    # exactly 1 and is still dropped.
    monomorphic_prefix, monomorphic_meta = simulate(work, "diff_freq_monomorphic", monomorphic=0)
    extreme = shifted_summary(monomorphic_meta, work / "shift_monomorphic.ma", {"rs0": 1.0})
    extreme_out = run_gcta(
        gcta,
        work,
        "diff_freq_zero_vs_one",
        ["cojo", "joint", "--bfile", monomorphic_prefix, "--summary-file", extreme, "--diff-freq", 1],
        thread_flag="--threads",
    )
    assert listed_snps(f"{extreme_out}.freq.badsnps") == {"rs0"}
    assert "rs0" not in listed_snps(f"{extreme_out}.jma.cojo", 1)
    print("Passed typed cojo --diff-freq behavior")


def check_errors(gcta, work):
    prefix, meta = simulate(work, "family")
    given_empty = Path(work) / "input" / "empty.txt"
    given_empty.write_text("", encoding="utf-8")

    cojo = ["cojo"]
    summary = ["--summary-file", meta]

    # Help exits 0 and does not create a log.
    help_code = run_next(gcta, work, "help_select", [*cojo, "select", "--help"])
    assert help_code == 0, f"select --help: expected exit 0, got {help_code}"
    assert not (work / "select.log").exists(), "select --help must not create a log"
    assert (work / "help_select.console").read_text(encoding="utf-8"), "select --help printed nothing"
    help_code = run_next(gcta, work, "help_root", [*cojo, "--help"])
    assert help_code == 0, f"cojo --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*cojo, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_summary", ["select", "--bfile", prefix, "--out", "missing_summary", "--threads", 1])
    expect_error("missing_out", ["select", "--bfile", prefix, *summary, "--threads", 1])
    expect_error(
        "both_inputs",
        ["select", "--bfile", prefix, "--mbfile", prefix, *summary, "--out", "both_inputs", "--threads", 1],
    )
    expect_error("no_input", ["select", *summary, "--out", "no_input", "--threads", 1])
    expect_error(
        "top_and_p",
        [
            "select",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "top_and_p",
            "--top-snps",
            2,
            "--p-cutoff",
            0.002,
            "--threads",
            1,
        ],
    )
    expect_error(
        "backward_top",
        [
            "select",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "backward_top",
            "--method",
            "backward",
            "--top-snps",
            3,
            "--threads",
            1,
        ],
    )
    expect_error(
        "backward_conditional_output",
        [
            "select",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "backward_conditional_output",
            "--method",
            "backward",
            "--conditional-output-p",
            0.01,
            "--threads",
            1,
        ],
    )
    expect_error(
        "p_above_ceiling",
        ["select", "--bfile", prefix, *summary, "--out", "p_above_ceiling", "--p-cutoff", 0.06, "--threads", 1],
    )
    expect_error(
        "window_below_floor",
        ["select", "--bfile", prefix, *summary, "--out", "window_below_floor", "--window-kb", 50, "--threads", 1],
    )
    expect_error(
        "maf_above_half",
        ["select", "--bfile", prefix, *summary, "--out", "maf_above_half", "--maf", 0.8, "--threads", 1],
    )
    expect_error(
        "max_maf_zero", ["select", "--bfile", prefix, *summary, "--out", "max_maf_zero", "--max-maf", 0, "--threads", 1]
    )
    expect_error(
        "genomic_control_out_of_range",
        [
            "joint",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "genomic_control_out_of_range",
            "--genomic-control",
            20,
            "--threads",
            1,
        ],
    )
    expect_error(
        "sblup_negative_lambda",
        ["sblup", -1, "--bfile", prefix, *summary, "--out", "sblup_negative_lambda", "--threads", 1],
    )
    expect_error(
        "joint_rejects_selection",
        ["joint", "--bfile", prefix, *summary, "--out", "joint_rejects_selection", "--p-cutoff", 0.001, "--threads", 1],
    )
    expect_error(
        "sblup_rejects_genomic_control",
        [
            "sblup",
            0.05,
            "--bfile",
            prefix,
            *summary,
            "--out",
            "sblup_rejects_genomic_control",
            "--genomic-control",
            2,
            "--threads",
            1,
        ],
    )
    expect_error(
        "legacy_flag_rejected",
        ["select", "--bfile", prefix, *summary, "--out", "legacy_flag_rejected", "--cojo-slct", "--threads", 1],
    )
    expect_error("threads_zero", ["select", "--bfile", prefix, *summary, "--out", "threads_zero", "--threads", 0])
    # --diff-freq is a finite value in [0, 1] on every action.
    expect_error(
        "diff_freq_above_one",
        ["select", "--bfile", prefix, *summary, "--out", "diff_freq_above_one", "--diff-freq", 1.5],
    )
    expect_error(
        "diff_freq_negative",
        ["joint", "--bfile", prefix, *summary, "--out", "diff_freq_negative", "--diff-freq", -0.1],
    )
    expect_error(
        "diff_freq_nan", ["sblup", 0.05, "--bfile", prefix, *summary, "--out", "diff_freq_nan", "--diff-freq", "nan"]
    )
    expect_error(
        "diff_freq_inf",
        ["cond", given_empty, "--bfile", prefix, *summary, "--out", "diff_freq_inf", "--diff-freq", "inf"],
    )
    expect_error("unknown_action", ["merge", "--bfile", prefix, *summary, "--out", "unknown_action"])

    # Typed entry root behavior: no command and the retired `next` prefix
    # both fail with exit 2 and no log.
    code = run_next(gcta, work, "no_command", [])
    assert code == 2, f"no command: expected exit 2, got {code}"
    assert not (work / "no_command.log").exists(), "no command created a log file"
    code = run_next(
        gcta,
        work,
        "retired_next_prefix",
        ["next", "cojo", "select", "--bfile", prefix, *summary, "--out", "retired_next_prefix", "--threads", 1],
    )
    assert code == 2, f"retired next prefix: expected exit 2, got {code}"
    assert not Path(f"{work}/retired_next_prefix.log").exists(), "retired prefix created a log file"

    # The region filters: a SNP name absent from the genotypes and a window
    # that removes every marker are runtime failures with the legacy
    # diagnostics, and the shared window rules are usage errors.
    runtime_out = Path(work) / "runtime_unknown_snp"
    code = run_next(
        gcta,
        work,
        "runtime_unknown_snp",
        [*cojo, "joint", "--bfile", prefix, *summary, "--out", runtime_out, "--extract-snp", "rsNOPE", "--threads", 1],
    )
    assert code == 1, f"runtime unknown SNP: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime unknown SNP did not create the log"
    console = (work / "runtime_unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP [rsNOPE]" in console, console
    runtime_out = Path(work) / "runtime_empty_region"
    code = run_next(
        gcta,
        work,
        "runtime_empty_region",
        [
            *cojo,
            "joint",
            "--bfile",
            prefix,
            *summary,
            "--out",
            runtime_out,
            "--exclude-region-bp",
            1,
            1010,
            1,
            "--threads",
            1,
        ],
    )
    assert code == 1, f"runtime empty region: expected exit 1, got {code}"
    console = (work / "runtime_empty_region.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis" in console, console
    expect_error(
        "extract_snp_with_region",
        [
            "select",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "extract_snp_with_region",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs2",
            50,
        ],
    )
    expect_error(
        "region_window_zero",
        ["joint", "--bfile", prefix, *summary, "--out", "region_window_zero", "--extract-region-bp", 1, 2000, 0],
    )
    expect_error(
        "region_window_above_ceiling",
        [
            "sblup",
            0.05,
            "--bfile",
            prefix,
            *summary,
            "--out",
            "region_window_above_ceiling",
            "--exclude-region-bp",
            1,
            2000,
            100001,
        ],
    )
    expect_error(
        "region_chromosome_above_ceiling",
        [
            "cond",
            given_empty,
            "--bfile",
            prefix,
            *summary,
            "--out",
            "region_chromosome_above_ceiling",
            "--exclude-region-bp",
            101,
            2000,
            50,
        ],
    )
    expect_error(
        "region_windows_differ",
        [
            "joint",
            "--bfile",
            prefix,
            *summary,
            "--out",
            "region_windows_differ",
            "--extract-region-snp",
            "rs1",
            50,
            "--exclude-region-bp",
            1,
            2000,
            60,
        ],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_empty_given"
    code = run_next(
        gcta,
        work,
        "runtime_empty_given",
        [*cojo, "cond", given_empty, "--bfile", prefix, *summary, "--out", "runtime_empty_given", "--threads", 1],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_empty_given.console").read_text(encoding="utf-8")
    assert "failed to read any SNP from the file" in console, console

    print("Passed typed cojo error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI COJO regression matrix")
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
    print(f"Passed new-CLI COJO scenario: {args.scenario}")


if __name__ == "__main__":
    main()
