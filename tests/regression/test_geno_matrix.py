#!/usr/bin/env python3

"""Additional `data freq`/`recode-transposed` option-error branches.

The value-range and spelling rejections of the shared loader options are
parse-time usage errors on the typed actions (exit 2, no log); the crossed
MAF band stays a runtime loader failure with the legacy diagnostic.
"""

import argparse
import os
import subprocess
from pathlib import Path

from plink import synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("option_errors",)


def make_fixture(work, sample_count=8, marker_count=12, chromosomes=None):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers(sample_count, marker_count), chromosomes=chromosomes)
    return prefix


def expect_rejection(gcta, work, name, arguments):
    """A typed parse rejection: exit 2, no log, no legacy fallback banner."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    command = [str(Path(gcta).resolve()), *map(str, arguments)]
    result = subprocess.run(
        command,
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"{name}: expected usage rejection exit 2, got {result.returncode}:\n{result.stdout}"
    assert not (work / f"{name}.log").exists(), f"{name}: usage rejection created a log file"
    assert "Accepted options:" not in result.stdout, f"{name}: unexpected legacy fallback"


def expect_runtime_error(gcta, work, name, arguments, diagnostic):
    """A runtime loader failure: nonzero exit with the legacy diagnostic."""
    work = Path(work)
    try:
        expect_error(gcta, work, name, [*arguments, "--out", work / name])
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def check_option_errors(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)
    usage_cases = (
        ("maf_non_numeric", ["--maf", "abc"]),
        ("maf_negative", ["--maf", -0.1]),
        ("maf_too_large", ["--maf", 0.6]),
        ("max_maf_zero", ["--max-maf", 0]),
        ("max_maf_too_large", ["--max-maf", 0.6]),
        ("maf_multiple", ["--maf", 0.1, 0.2]),
        ("max_maf_multiple", ["--max-maf", 0.1, 0.2]),
        ("hard_call_non_numeric", ["--hard-call-thresh", "abc"]),
    )
    for name, arguments in usage_cases:
        expect_rejection(
            gcta,
            work / "errors",
            name,
            ["data", "freq", "--bfile", prefix, *arguments, "--out", name],
        )
    expect_rejection(
        gcta,
        work / "errors",
        "recodet_unknown",
        ["data", "recode-transposed", "--bfile", prefix, "--method", "bogus", "--out", "recodet_unknown"],
    )
    # The crossed MAF band is not a parse rule of the data actions; the
    # shared loader keeps its runtime diagnostic.
    expect_runtime_error(
        gcta,
        work / "errors",
        "maf_crossed",
        ["data", "freq", "--bfile", prefix, "--maf", 0.4, "--max-maf", 0.2],
        "--max-maf can't be smaller than that for --min-maf",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA additional Geno engine branch tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    check_option_errors(args.gcta, work)
    print(f"Passed geno matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
