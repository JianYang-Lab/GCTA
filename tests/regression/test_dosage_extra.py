#!/usr/bin/env python3

"""MACH dosage conversion regression through the typed data commands.

`data make-bed` and `data recode` carry the MACH dosage sources (plain and
gzip); the converted PLINK fileset and the individual-major matrix are
checked against the dosage fixture at 1 and 4 threads.
"""

import argparse
import gzip
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_dosage import MARKERS, write_fixture

SCENARIOS = ("make_bed", "make_bed_gz", "recode")


def check_make_bed(gcta, work, threads, compress=False):
    dose, info = write_fixture(work, "mach")
    option = "--dosage-mach"
    if compress:
        compressed = Path(f"{dose}.gz")
        with gzip.open(compressed, "wt", encoding="utf-8") as stream:
            stream.write(Path(dose).read_text(encoding="utf-8"))
        dose = compressed
        option = "--dosage-mach-gz"
    output = run_gcta(
        gcta,
        work,
        "bed",
        ["data", "make-bed", option, dose, info],
        threads=threads,
    )
    expected = Path(work) / "expected" / "reference"
    write_plink(expected, MARKERS)
    assert output.with_suffix(".bed").read_bytes() == expected.with_suffix(".bed").read_bytes()
    bim = read_table(output.with_suffix(".bim"))
    assert bim == [["0", f"rs{index}", "0", "0", "A", "G"] for index in range(len(MARKERS))]
    fam = read_table(output.with_suffix(".fam"))
    assert len(fam) == len(MARKERS[0])
    assert all(row[:2] == [f"F1:I{index}", f"F1:I{index}"] for index, row in enumerate(fam))
    return output


def check_recode(gcta, work, threads):
    dose, info = write_fixture(work, "mach")
    output = run_gcta(
        gcta,
        work,
        "recode",
        ["data", "recode", "--dosage-mach", dose, info, "--method", "raw"],
        threads=threads,
    )
    with gzip.open(output.with_suffix(".xmat.gz"), "rt", encoding="utf-8") as stream:
        rows = [line.split() for line in stream]
    assert rows[0] == ["FID", "IID", *(f"rs{index}" for index in range(len(MARKERS)))]
    assert rows[1] == ["Reference", "Allele", *(["A"] * len(MARKERS))]
    for sample, row in enumerate(rows[2:]):
        assert row[:2] == [f"F1:I{sample}", f"F1:I{sample}"]
        assert [float(value) for value in row[2:]] == [float(marker[sample]) for marker in MARKERS]
    return output


def main():
    parser = argparse.ArgumentParser(description="GCTA legacy dosage conversion regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    if args.scenario == "recode":
        single = check_recode(args.gcta, Path(args.work) / "single", 1)
        multi = check_recode(args.gcta, Path(args.work) / "multi", 4)
        suffix = ".xmat.gz"
    else:
        compress = args.scenario == "make_bed_gz"
        single = check_make_bed(args.gcta, Path(args.work) / "single", 1, compress)
        multi = check_make_bed(args.gcta, Path(args.work) / "multi", 4, compress)
        suffix = ".bed"
    assert single.with_suffix(suffix).read_bytes() == multi.with_suffix(suffix).read_bytes()
    print(f"Passed legacy dosage conversion scenario: {args.scenario}")


if __name__ == "__main__":
    main()
