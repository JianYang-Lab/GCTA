#!/usr/bin/env python3

"""X-chromosome frequency regression through the typed data actions.

`data freq-x`, `data freq` and `data sum-geno-x` carry the X-chromosome
products; every row is checked against independent per-marker formulas at 1
and 4 threads. `sum-geno-x` stays PLINK-only, so the BGEN spelling is a typed
usage rejection, and the autosome-only `no_x` row keeps its runtime failure.
"""

import argparse
import math
import os
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

MARKERS = [
    [0, 1, 2, 0, 1, 2],
    [0, 0, 1, 1, 2, 2],
    [2, 2, 2, 0, 1, 0],
    [None, 1, None, 0, 2, 1],
]
SEXES = [1, 2, 1, 2, 0, 1]

FREQ_X_HEADER = ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]


def expect_rejection(gcta, work, name, arguments):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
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


def make_fixture(work_dir):
    prefix = Path(work_dir) / "input" / "x"
    write_plink(prefix, MARKERS, chromosomes=[23] * len(MARKERS))
    lines = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
    prefix.with_suffix(".fam").write_text(
        "".join(
            f"{line.split()[0]}\t{line.split()[1]}\t0\t0\t{sex}\t-9\n" for line, sex in zip(lines, SEXES, strict=False)
        ),
        encoding="utf-8",
    )
    return prefix


def expected_rows(include_unknown=False, minimum_maf=0.0, maximum_maf=0.5):
    expected = []
    for index, marker in enumerate(MARKERS):
        valid_n = 0
        male_valid_n = 0
        dosage = 0.0
        male_hom_alt_n = 0
        male_het_n = 0
        for value, sex in zip(marker, SEXES, strict=False):
            if value is None or (sex == 0 and not include_unknown):
                continue
            valid_n += 1
            dosage += value
            if sex == 1:
                male_valid_n += 1
                if value == 2:
                    male_hom_alt_n += 1
                elif value == 1:
                    male_het_n += 1
        valid_alleles = 2 * valid_n - male_valid_n
        frequency = (dosage - male_hom_alt_n - 0.5 * male_het_n) / valid_alleles
        maf = min(frequency, 1.0 - frequency)
        if minimum_maf <= maf <= maximum_maf:
            expected.append((index, frequency, valid_alleles))
    return expected


def check_output(
    gcta,
    work_dir,
    threads,
    action="freq-x",
    filter_arguments=(),
    include_unknown=False,
    minimum_maf=0.0,
    maximum_maf=0.5,
):
    prefix = make_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "freq",
        ["data", action, "--bfile", prefix, *filter_arguments],
        threads=threads,
    )
    rows = read_table(output.with_suffix(".frq"))
    assert rows[0] == FREQ_X_HEADER
    expected = expected_rows(include_unknown, minimum_maf, maximum_maf)
    assert len(rows) == len(expected) + 1
    for fields, (index, frequency, valid_alleles) in zip(rows[1:], expected, strict=False):
        assert fields[:5] == ["23", f"rs{index}", str(1000 + index), "A", "G"]
        assert math.isclose(float(fields[5]), frequency, rel_tol=1e-6, abs_tol=1e-6)
        assert fields[6] == str(valid_alleles)
    return output.with_suffix(".frq")


def check_sum_output(gcta, work_dir, threads):
    prefix = make_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "sum",
        ["data", "sum-geno-x", "--bfile", prefix],
        threads=threads,
    )
    rows = read_table(output.with_suffix(".sum"))
    assert rows[0] == [
        "CHR",
        "SNP",
        "POS",
        "A1",
        "A2",
        "AAm",
        "ABm",
        "BBm",
        "Mm",
        "AAf",
        "ABf",
        "BBf",
        "Mf",
    ]
    assert len(rows) == len(MARKERS) + 1
    for fields, (index, marker) in zip(rows[1:], enumerate(MARKERS), strict=False):
        counts = []
        for sex in (1, 2):
            values = [value for value, sample_sex in zip(marker, SEXES, strict=False) if sample_sex == sex]
            counts.extend(
                [
                    values.count(2),
                    values.count(1),
                    values.count(0),
                    values.count(None),
                ]
            )
        assert fields[:5] == ["23", f"rs{index}", str(1000 + index), "A", "G"]
        assert fields[5:] == [str(value) for value in counts]
    return output.with_suffix(".sum")


def main():
    parser = argparse.ArgumentParser(description="GCTA X-chromosome frequency regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument(
        "--scenario",
        required=True,
        choices=("output", "maf", "max_maf", "frequency_max_maf", "sum_geno", "no_x"),
    )
    args = parser.parse_args()
    work = Path(args.work)

    configurations = {
        "output": {},
        "maf": {"filter_arguments": ("--maf", 0.4), "minimum_maf": 0.4},
        "max_maf": {"filter_arguments": ("--max-maf", 0.3), "maximum_maf": 0.3},
        "frequency_max_maf": {
            "action": "freq",
            "filter_arguments": ("--max-maf", 0.45),
            "include_unknown": True,
            "maximum_maf": 0.45,
        },
    }
    if args.scenario == "sum_geno":
        # sum-geno-x keeps its PLINK-only input: the BGEN spelling is a
        # typed usage rejection (the reference's BGEN product is wrong).
        bgen_prefix = work / "input" / "sum_bgen"
        write_bgen(bgen_prefix, MARKERS)
        expect_rejection(
            args.gcta,
            work / "rejections",
            "sum_geno_x_bgen_rejected",
            [
                "data",
                "sum-geno-x",
                "--bgen",
                bgen_prefix.with_suffix(".bgen"),
                "--sample",
                bgen_prefix.with_suffix(".sample"),
                "--out",
                "sum_geno_x_bgen_rejected",
            ],
        )
        single = check_sum_output(args.gcta, work / "single", 1)
        multi = check_sum_output(args.gcta, work / "multi", 4)
        assert single.read_bytes() == multi.read_bytes()
    elif args.scenario != "no_x":
        single = check_output(args.gcta, work / "single", 1, **configurations[args.scenario])
        multi = check_output(args.gcta, work / "multi", 4, **configurations[args.scenario])
        assert single.read_bytes() == multi.read_bytes()
    else:
        prefix = Path(args.data).resolve() / "gcta_legacy" / "toy"
        expect_error(
            args.gcta,
            work,
            "no_x",
            ["data", "freq-x", "--bfile", prefix, "--out", work / "result"],
        )
    print(f"Passed X-chromosome frequency scenario: {args.scenario}")


if __name__ == "__main__":
    main()
