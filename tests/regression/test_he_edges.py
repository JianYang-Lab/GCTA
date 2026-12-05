#!/usr/bin/env python3

import argparse
from pathlib import Path

from gcta_runner import run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error

SCENARIOS = ("empty_grm",)


def write_empty_grm(prefix):
    prefix = Path(prefix)
    prefix.with_suffix(".grm.id").write_text("", encoding="utf-8")
    prefix.with_suffix(".grm.bin").write_bytes(b"")


def check_empty_grm(gcta, work):
    work = Path(work)
    markers, chromosomes = family_markers(sample_count=32, marker_count=33)
    prefix = work / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)

    empty = work / "empty"
    empty.parent.mkdir(parents=True, exist_ok=True)
    write_empty_grm(empty)
    output = run_gcta(gcta, work, "empty_grm", ["he", "univariate", "--grm", empty, "--pheno", pheno])
    console = (work / "empty_grm.console").read_text(encoding="utf-8")
    assert "0 IDs are read from" in console, console
    assert "32 individuals are in common in these files." in console, console
    he = Path(f"{output}.HEreg").read_text(encoding="utf-8")
    assert "HE-CP" in he and "HE-SD" in he
    assert "V(G)/Vp" in he

    duplicate = work / "duplicate.phen"
    rows = Path(pheno).read_text(encoding="utf-8").splitlines()
    duplicate.write_text("".join(f"{line}\n" for line in [*rows, rows[3]]), encoding="utf-8")
    try:
        expect_error(
            gcta,
            work,
            "duplicate_ids",
            ["he", "univariate", "--grm", empty, "--pheno", duplicate, "--out", work / "duplicate_ids"],
        )
    finally:
        console = (work / "duplicate_ids.console").read_text(encoding="utf-8")
    assert "Duplicate individual ID found" in console, console
    return empty


def main():
    parser = argparse.ArgumentParser(description="GCTA Haseman-Elston edge regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    check_empty_grm(args.gcta, Path(args.work))
    print(f"Passed HE edge regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
