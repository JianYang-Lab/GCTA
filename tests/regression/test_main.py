#!/usr/bin/env python3

"""Top-level entry and option regression tests.

Phase 1 of the entry switch: the typed command families are the top-level
entry, the root help exits 0 without a log, and unknown words (including the
retired `next` prefix) exit 2 before any parsing. The unmigrated legacy
subcommand words keep the legacy path, and raw --flag diagnostics are
unchanged.
"""

import argparse
import os
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import run_gcta

SCENARIOS = ("errors",)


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
    """A top-level usage error: exit 2 and no log file."""
    directory = work / name
    result = invoke(gcta, directory, name, arguments)
    assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"
    logs = list(directory.glob("*.log"))
    assert not logs, f"{name} created log files: {logs}"


def check_root_help(gcta, work):
    for name, flag in (("root_help", "--help"), ("root_help_short", "-h")):
        directory = work / name
        result = invoke(gcta, directory, name, [flag])
        assert result.returncode == 0, f"{flag}: expected exit 0, got {result.returncode}:\n{result.stdout}"
        assert "Usage: gcta64 <command> [options]" in result.stdout, result.stdout
        assert "cojo select|joint" in result.stdout, result.stdout
        assert "reml univariate" in result.stdout, result.stdout
        logs = list(directory.glob("*.log"))
        assert not logs, f"{flag} created log files: {logs}"


def check_typed_smoke(gcta, work, toy):
    """A direct top-level typed run must match the raw legacy artifacts."""
    directory = work / "smoke_ibc"
    typed = run_gcta(
        gcta,
        directory,
        "ibc_typed",
        ["ibc", "--bfile", toy],
        threads=1,
        thread_flag="--threads",
    )
    raw = run_gcta(gcta, directory, "ibc_raw", ["--bfile", toy, "--ibc"], threads=1)
    assert typed.with_suffix(".ibc").read_bytes() == raw.with_suffix(".ibc").read_bytes(), (
        "Typed ibc artifacts differ from the raw legacy run"
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA top-level option regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    toy = Path(args.data).resolve() / "gcta_legacy" / "toy"
    output = work / "result"

    check_root_help(args.gcta, work)
    expect_usage_error(
        args.gcta,
        work,
        "no_arguments",
        [],
        "Error: no analysis has been launched by the option(s)",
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
    # The unmigrated legacy words keep the legacy path and its diagnostics.
    result = invoke(args.gcta, work / "legacy_word", "greml_word", ["greml"])
    assert result.returncode == 1, f"greml word exited with {result.returncode}, expected 1:\n{result.stdout}"
    assert "unknown command" not in result.stdout, result.stdout

    check_typed_smoke(args.gcta, work, toy)

    cases = (
        ("duplicate_option", ["--freq", "--freq"], "invalid multiple options: --freq"),
        ("empty_out", ["--out"], 'no output file name is specified in the "--out" option'),
        (
            "bad_thread_num",
            ["--thread-num", "bad", "--out", output],
            "can't get the thread number from the --thread-num option.",
        ),
        ("multiple_thread_num", ["--thread-num", "1", "2", "--out", output], "can't set the number of threads."),
        (
            "bad_threads",
            ["--threads", "bad", "--out", output],
            "can't get the number of threads from --threads option.",
        ),
        ("multiple_threads", ["--threads", "1", "2", "--out", output], "can't set the number of threads."),
        (
            "multiple_mains",
            ["--bfile", toy, "--make-grm", "--freq", "--out", output],
            "multiple main functions are not supported currently.",
        ),
    )
    for name, arguments, diagnostic in cases:
        expect_error(args.gcta, work, name, arguments, diagnostic)

    bgen_prefix = work / "input" / "sample"
    write_bgen(bgen_prefix, [[0, 1, 2, 0, 1, 2, 0, 1]])
    expect_error(
        args.gcta,
        work,
        "missing_sample",
        ["--bgen", bgen_prefix.with_suffix(".bgen"), "--freq", "--out", output],
        "the --sample option is required",
    )

    print("Passed top-level entry and option regression scenarios")


if __name__ == "__main__":
    main()
