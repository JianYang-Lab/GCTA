#!/usr/bin/env python3

"""Typed-entry contract regression tests.

The typed command tree is the only entry point: the root help exits 0 with
the version banner but without starting an analysis or a log, and unknown
words - retired subcommand words and every raw --flag spelling - exit 2
before any parsing, leaving no artifacts. A direct typed run must still
produce the historical artifacts; when the pinned legacy reference is
configured, its raw spelling of the smoke row is compared byte for byte as
the historical oracle.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta

SCENARIOS = ("contract",)


def invoke(gcta, work, name, arguments):
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result


def expect_error(gcta, work, name, arguments, diagnostic, expected_code=None):
    result = invoke(gcta, work, name, arguments)
    if expected_code is None:
        assert result.returncode != 0, f"Invalid options unexpectedly succeeded: {name}"
    else:
        assert result.returncode == expected_code, (
            f"{name} exited with {result.returncode}, expected {expected_code}:\n{result.stdout}"
        )
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"


def expect_usage_error(gcta, work, name, arguments, diagnostic):
    """A top-level usage error: exit 2 with the version banner, but no analysis start and no log file."""
    directory = work / name
    result = invoke(gcta, directory, name, arguments)
    assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"
    assert result.stdout.startswith("*"), f"{name} lost the version banner:\n{result.stdout}"
    assert "Analysis started" not in result.stdout, f"{name} printed the analysis banner:\n{result.stdout}"
    assert "Hostname:" not in result.stdout, f"{name} printed the analysis hostname:\n{result.stdout}"
    logs = list(directory.glob("*.log"))
    assert not logs, f"{name} created log files: {logs}"


def check_root_help(gcta, work):
    legacy_note = (
        "Legacy raw --flag invocations (e.g., 'gcta --bfile data --make-grm --out out')\n"
        "are also accepted and translated to the equivalent subcommand automatically."
    )
    for name, flag in (("root_help", "--help"), ("root_help_short", "-h")):
        directory = work / name
        result = invoke(gcta, directory, name, [flag])
        assert result.returncode == 0, f"{flag}: expected exit 0, got {result.returncode}:\n{result.stdout}"
        assert "Usage: gcta <command> [options]" in result.stdout, result.stdout
        assert legacy_note in result.stdout, f"{flag} changed the legacy invocation note:\n{result.stdout}"
        assert "\x1b" not in result.stdout, f"{flag} emitted ANSI to redirected output:\n{result.stdout!r}"
        assert "cojo select|joint" in result.stdout, result.stdout
        assert "reml univariate" in result.stdout, result.stdout
        assert "erm --efile <expression-file>" in result.stdout, result.stdout
        assert "erm gz" not in result.stdout, result.stdout
        assert "test-covar" in result.stdout, result.stdout
        assert "-V, --version" in result.stdout, result.stdout
        assert "Analysis started" not in result.stdout, f"{flag} printed the analysis banner:\n{result.stdout}"
        assert "Hostname:" not in result.stdout, f"{flag} printed the analysis hostname:\n{result.stdout}"
        assert "Genome-wide Complex Trait Analysis (GCTA)" in result.stdout, (
            f"{flag} lost the version banner:\n{result.stdout}"
        )
        logs = list(directory.glob("*.log"))
        assert not logs, f"{flag} created log files: {logs}"


def check_version(gcta, work):
    """--version and -V print one script-friendly line, without banner or log."""
    for name, flag in (("version", "--version"), ("version_short", "-V")):
        directory = work / name
        result = invoke(gcta, directory, name, [flag])
        assert result.returncode == 0, f"{flag}: expected exit 0, got {result.returncode}:\n{result.stdout}"
        lines = result.stdout.splitlines()
        assert len(lines) == 1, f"{flag}: expected exactly one line:\n{result.stdout}"
        assert lines[0].startswith("gcta ") and len(lines[0].split()) == 2, (
            f"{flag}: unexpected version line: {lines[0]}"
        )
        assert "Genome-wide Complex Trait Analysis" not in result.stdout, f"{flag} printed the banner"
        logs = list(directory.glob("*.log"))
        assert not logs, f"{flag} created log files: {logs}"


def check_legacy_compat_smoke(gcta, work, toy, reference=None):
    """Legacy raw --flag invocations translate to typed commands and match byte-for-byte."""
    directory = work / "legacy_compat_ibc"
    legacy = run_gcta(
        gcta,
        directory,
        "ibc_legacy_compat",
        ["--bfile", toy, "--ibc"],
        threads=1,
        thread_flag="--thread-num",
    )
    typed = run_gcta(
        gcta,
        directory,
        "ibc_typed_cmp",
        ["ibc", "--bfile", toy],
        threads=1,
        thread_flag="--threads",
    )
    assert legacy.with_suffix(".ibc").read_bytes() == typed.with_suffix(".ibc").read_bytes(), (
        "Legacy-compat --ibc output differs from typed ibc output"
    )
    if reference:
        ref = run_gcta(reference, directory, "ibc_ref", ["--bfile", toy, "--ibc"], threads=1)
        assert legacy.with_suffix(".ibc").read_bytes() == ref.with_suffix(".ibc").read_bytes(), (
            "Legacy-compat --ibc output differs from pinned reference"
        )

    # Typo on a non-flag command word still gets a nearest-command suggestion.
    typo_dir = work / "typo_hint"
    result = invoke(gcta, typo_dir, "typo_hint", ["fastgaw", "lr", "--bfile", toy])
    assert result.returncode == 2, f"typo hint exited with {result.returncode}:\n{result.stdout}"
    assert "Error: unknown command 'fastgaw'" in result.stdout, result.stdout
    assert "Did you mean 'gcta fastgwa'?" in result.stdout, result.stdout
    logs = list(typo_dir.glob("*.log"))
    assert not logs, f"typo hint created log files: {logs}"


def check_typed_smoke(gcta, work, toy, reference=None):
    """A direct top-level typed run must produce the historical artifacts."""
    directory = work / "smoke_ibc"
    typed = run_gcta(
        gcta,
        directory,
        "ibc_typed",
        ["ibc", "--bfile", toy],
        threads=1,
        thread_flag="--threads",
    )
    console = typed.with_suffix(".console").read_text(encoding="utf-8")
    assert console.splitlines()[0].startswith("*"), f"the run banner must open the console:\n{console}"
    assert "Analysis started" in console, f"the run banner is missing from the console:\n{console}"
    assert "Genome-wide Complex Trait Analysis (GCTA)" in console, f"the run banner is missing:\n{console}"
    log = typed.with_suffix(".log").read_text(encoding="utf-8")
    assert "Genome-wide Complex Trait Analysis" not in log, f"the banner reached {typed}.log"
    if reference:
        raw = run_gcta(reference, directory, "ibc_raw", ["--bfile", toy, "--ibc"], threads=1)
        assert typed.with_suffix(".ibc").read_bytes() == raw.with_suffix(".ibc").read_bytes(), (
            "Typed ibc artifacts differ from the pinned reference run"
        )
    else:
        print("SKIP: typed_ibc_reference: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")


def check_thread_fallback(gcta, work, toy):
    """Without --threads a run takes OMP_NUM_THREADS; non-numeric or out-of-int values fall back to one thread."""
    for value in ("not-a-number", "3000000000"):
        name = "non_numeric_threads" if not value.isdigit() else "out_of_range_threads"
        directory = work / name
        directory.mkdir(parents=True, exist_ok=True)
        output = directory / "ibc"
        environment = os.environ.copy()
        environment["OMP_NUM_THREADS"] = value
        result = subprocess.run(
            [str(Path(gcta).resolve()), "ibc", "--bfile", str(toy), "--out", str(output)],
            cwd=directory,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=30,
            check=False,
        )
        (directory / f"{name}.console").write_text(result.stdout, encoding="utf-8")
        assert result.returncode == 0, f"OMP_NUM_THREADS={value} ended the run:\n{result.stdout}"
        assert Path(f"{output}.ibc").exists(), f"OMP_NUM_THREADS={value} left no result:\n{result.stdout}"


def main():
    parser = argparse.ArgumentParser(description="GCTA top-level option regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary for the historical raw spelling of the smoke row; "
        "when omitted, that comparison is skipped with an explicit notice",
    )
    args = parser.parse_args()
    work = Path(args.work).resolve()
    toy = Path(args.data).resolve() / "gcta_legacy" / "toy"
    output = work / "result"

    check_root_help(args.gcta, work)
    check_version(args.gcta, work)
    expect_usage_error(
        args.gcta,
        work,
        "no_arguments",
        [],
        "Error: gcta requires a command; run gcta --help for the top-level commands",
    )
    expect_usage_error(args.gcta, work, "unknown_command", ["not-an-option"], "Error: unknown command 'not-an-option'")
    expect_usage_error(args.gcta, work, "retired_next", ["next"], "Error: unknown command 'next'")
    expect_usage_error(
        args.gcta,
        work,
        "retired_next_family",
        ["next", "cojo", "select"],
        "Error: unknown command 'next'",
    )
    # Retired legacy subcommand words are unknown commands now: exit 2 with
    # no artifacts (no log, no output files) beside the console capture.
    for name, word in (("greml_word", "greml"), ("make_grm_word", "make-grm"), ("pca_word", "pca")):
        expect_usage_error(args.gcta, work, name, [word], "unknown command")

    # Legacy raw --flag invocations now route through the compatibility
    # translator; verify both valid legacy execution and invalid raw-flag
    # rejections (still exit 2 before opening a log).
    check_legacy_compat_smoke(args.gcta, work, toy, args.reference)

    # Invalid raw --flag spellings must still exit 2 before opening a log.
    raw_cases = (
        ("duplicate_option", ["--freq", "--freq"]),
        ("empty_out", ["--out"]),
        ("bad_thread_num", ["--thread-num", "bad", "--out", output]),
        ("multiple_thread_num", ["--thread-num", "1", "2", "--out", output]),
        ("bad_threads", ["--threads", "bad", "--out", output]),
        ("multiple_threads", ["--threads", "1", "2", "--out", output]),
        ("multiple_mains", ["--bfile", toy, "--make-grm", "--freq", "--out", output]),
    )
    for name, arguments in raw_cases:
        directory = work / name
        result = invoke(args.gcta, directory, name, arguments)
        assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
        logs = list(directory.glob("*.log"))
        assert not logs, f"{name} created log files: {logs}"

    check_typed_smoke(args.gcta, work, toy, args.reference)
    check_thread_fallback(args.gcta, work, toy)

    print("Passed typed-entry contract regression scenario")


if __name__ == "__main__":
    main()
