#!/usr/bin/env python3

import argparse
from pathlib import Path

from plink import synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("option_errors",)


def make_fixture(work, sample_count=8, marker_count=12, chromosomes=None):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers(sample_count, marker_count), chromosomes=chromosomes)
    return prefix


def expect_v2_error(gcta, work, name, arguments, diagnostic):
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
    cases = (
        ("maf_non_numeric", ["--maf", "abc"], "invalid value for --maf"),
        ("maf_negative", ["--maf", -0.1], "can't be smaller than 0 or larger than 0.5"),
        ("maf_too_large", ["--maf", 0.6], "can't be smaller than that for --min-maf"),
        ("max_maf_zero", ["--max-maf", 0], "can't be negative or larger than 0.5"),
        ("max_maf_too_large", ["--max-maf", 0.6], "can't be smaller than 0 or larger than 0.5"),
        (
            "maf_crossed",
            ["--maf", 0.4, "--max-maf", 0.2],
            "--max-maf can't be smaller than that for --min-maf",
        ),
        ("maf_multiple", ["--maf", 0.1, 0.2], "multiple values for --maf"),
        ("max_maf_multiple", ["--max-maf", 0.1, 0.2], "multiple values for --maf"),
        ("recodet_unknown", ["--recodet", "bogus"], "can't recognize recode method"),
        ("hard_call_non_numeric", ["--hard-call-thresh", "abc"], "invalid value in"),
    )
    for name, arguments, diagnostic in cases:
        expect_v2_error(
            gcta,
            work / "errors",
            name,
            ["--bfile", prefix, *arguments, "--freq"],
            diagnostic,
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
