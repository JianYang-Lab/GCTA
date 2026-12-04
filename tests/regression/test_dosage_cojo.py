#!/usr/bin/env python3

import argparse
from pathlib import Path

from test_dosage import write_fixture
from test_errors import expect_error

CONFLICT = "the --dosage option can't be used in combination with the --cojo options."


def check_conflict(gcta, work, scenario):
    work = Path(work) / scenario
    dose, info = write_fixture(work, scenario)
    output = work / "cojo_sblup"
    expect_error(
        gcta,
        work,
        "cojo_sblup",
        [
            f"--dosage-{scenario}",
            dose,
            info,
            "--cojo-sblup",
            0.1,
            "--out",
            output,
        ],
    )
    console = (work / "cojo_sblup.console").read_text(encoding="utf-8")
    assert CONFLICT in console
    assert "Reading" not in console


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
    print("Passed dosage and --cojo-sblup conflict checks")


if __name__ == "__main__":
    main()
