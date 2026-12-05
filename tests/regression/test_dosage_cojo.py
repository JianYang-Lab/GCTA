#!/usr/bin/env python3

"""Dosage input cannot reach the typed `cojo` tree.

The retired raw interface rejected `--dosage-*` combined with `--cojo-*` only
after reading the dosage files. The typed input rule (`--bfile` xor `--mbfile`
only) makes that combination impossible to express, so the same attempt is now
a usage error before any data is read. The same fixtures still convert through
`data make-bed`, pinning the rejection at the command boundary rather than at
the dosage data.
"""

import argparse
from pathlib import Path

from gcta_runner import run_gcta
from test_dosage import write_fixture
from test_errors import expect_error

SUMMARY = "SNP A1 A2 freq b se p N\nrs1 A G 0.3 0.1 0.05 1e-4 500\n"


def check_conflict(gcta, work, scenario):
    work = Path(work) / scenario
    dose, info = write_fixture(work, scenario)
    converted = run_gcta(
        gcta,
        work,
        "data",
        ["data", "make-bed", f"--dosage-{scenario}", dose, info],
    )
    summary = work / "summary.ma"
    summary.write_text(SUMMARY, encoding="utf-8")
    output = work / "cojo_sblup"
    expect_error(
        gcta,
        work,
        "cojo_sblup",
        [
            "cojo",
            "sblup",
            0.1,
            "--bfile",
            converted,
            "--summary-file",
            summary,
            f"--dosage-{scenario}",
            dose,
            info,
            "--out",
            output,
        ],
    )
    console = (work / "cojo_sblup.console").read_text(encoding="utf-8")
    assert f"The following arguments were not expected: --dosage-{scenario}" in console
    assert "Reading" not in console, "The cojo attempt read data before the usage error"
    assert not Path(f"{output}.log").exists(), "The cojo attempt opened a log"
    assert not Path(f"{output}.sblup.cojo").exists(), "The cojo attempt wrote an artifact"


def main():
    parser = argparse.ArgumentParser(description="GCTA dosage and COJO conflict tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("conflict",))
    args = parser.parse_args()
    work = Path(args.work).resolve()
    for scenario in ("mach", "beagle"):
        check_conflict(args.gcta, work, scenario)
    print("Passed dosage and `cojo sblup` conflict checks")


if __name__ == "__main__":
    main()
