#!/usr/bin/env python3

import argparse
import os
import subprocess
from pathlib import Path

from bgen import write_bgen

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


def expect_error(gcta, work, name, arguments, diagnostic):
    result = invoke(gcta, work, name, arguments)
    assert result.returncode != 0, f"Invalid options unexpectedly succeeded: {name}"
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"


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
    cases = (
        ("no_arguments", [], "Error: no analysis has been launched by the option(s)"),
        ("positional_argument", ["not-an-option"], 'an option must start with "--": not-an-option'),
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

    print("Passed top-level option regression scenarios")


if __name__ == "__main__":
    main()
