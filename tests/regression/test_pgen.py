#!/usr/bin/env python3

"""PGEN regression through the typed grm and data commands.

`grm build` builds additive and X-chromosome GRMs from `--pfile` and `data
freq`/`recode-transposed` carry the hard-call frequency and recode products;
every product is checked against independent fixture formulas. The X-chromosome
GRM row is pinned by its independent oracle only: PGEN X construction carries a
documented drift between HEAD and the pinned reference (known issue K22), so
there is no reference differential for it. The deliberate gaps stay rejections:
`data make-bed` and `data sum-geno-x` have no PGEN form.
"""

import argparse
import math
import os
import subprocess
from pathlib import Path

from gcta_runner import (
    assert_floats_close,
    assert_grm_equal,
    read_floats,
    read_table,
    run_gcta,
)
from pgen import write_pgen
from plink import expected_grm, synthetic_markers
from test_geno import MARKERS, assert_frequencies, assert_genotypes
from test_grm_x import MARKERS as X_MARKERS
from test_grm_x import SEXES as X_SEXES
from test_grm_x import expected_grm as expected_x_grm
from test_grm_x import marker_statistics as x_marker_statistics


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


def check_grm(gcta, prefix, work_dir, markers, threads):
    output = run_gcta(gcta, work_dir, "grm", ["grm", "build", "--pfile", prefix], threads=threads)
    expected_values, expected_counts = expected_grm(markers, 0)
    assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected_values, output)
    assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
    return output


def check_hardcall(gcta, work_dir, threads):
    prefix = Path(work_dir) / "input" / "synthetic"
    write_pgen(prefix, MARKERS)
    grm = check_grm(gcta, prefix, work_dir, MARKERS, threads)
    freq = run_gcta(gcta, work_dir, "freq", ["data", "freq", "--pfile", prefix], threads=threads)
    assert_frequencies(freq.with_suffix(".frq"))
    recode = run_gcta(
        gcta,
        work_dir,
        "recode",
        ["data", "recode-transposed", "--pfile", prefix, "--method", "raw"],
        threads=threads,
    )
    assert_genotypes(recode.with_suffix(".xmat"))
    return grm, freq.with_suffix(".frq"), recode.with_suffix(".xmat")


def check_x(gcta, work_dir, threads):
    prefix = Path(work_dir) / "input" / "x"
    write_pgen(prefix, X_MARKERS, chromosomes=[23] * len(X_MARKERS), sexes=X_SEXES)
    psam = read_table(prefix.with_suffix(".psam"))
    assert psam[0] == ["#FID", "IID", "PAT", "MAT", "SEX"]
    assert [int(fields[4]) for fields in psam[1:]] == X_SEXES

    expected_values, expected_counts = expected_x_grm(True, False)
    grm = run_gcta(gcta, work_dir, "grm", ["grm", "build", "--pfile", prefix, "--xchr"], threads=threads)
    assert_floats_close(read_floats(grm.with_suffix(".grm.bin")), expected_values, grm)
    assert_floats_close(read_floats(grm.with_suffix(".grm.N.bin")), expected_counts, grm)

    recodes = {}
    for name, extra in (("default", ()), ("dc0", ("--dc", 0))):
        recode = run_gcta(
            gcta,
            work_dir,
            f"recode_{name}",
            ["data", "recode-transposed", "--pfile", prefix, "--method", "raw", *extra],
            threads=threads,
        )
        rows = read_table(recode.with_suffix(".xmat"))
        assert rows[0][:7] == ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
        assert rows[0][7:] == [f"F1|I{index}" for index in range(len(X_SEXES))]
        assert len(rows) == len(X_MARKERS) + 1
        for index, (fields, marker) in enumerate(zip(rows[1:], X_MARKERS, strict=False)):
            assert len(fields) == 7 + len(X_SEXES)
            assert fields[:5] == ["23", f"rs{index}", str(1000 + index), "A", "G"]
            af, _, _ = x_marker_statistics(marker, True)
            assert math.isclose(float(fields[5]), af, rel_tol=2e-6, abs_tol=2e-6), (
                f"chrX AF mismatch for rs{index}: {fields[5]} != {af}"
            )
            valid_alleles = sum(
                1 if sex == 1 else 2 for value, sex in zip(marker, X_SEXES, strict=False) if value is not None
            )
            assert fields[6] == str(valid_alleles)
            for observed, value, sex in zip(fields[7:], marker, X_SEXES, strict=False):
                if value is None:
                    assert observed == "NA"
                    continue
                expected = value * (0.5 if name == "dc0" and sex == 1 else 1.0)
                assert math.isclose(float(observed), expected, rel_tol=2e-6, abs_tol=2e-6), (
                    f"chrX raw value mismatch for rs{index}: {observed} != {expected}"
                )
        recodes[name] = recode.with_suffix(".xmat")
    return grm, recodes


def main():
    parser = argparse.ArgumentParser(description="GCTA PGEN regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("hardcall", "dosage", "xchr"))
    args = parser.parse_args()

    if args.scenario == "hardcall":
        # make-bed and sum-geno-x have no PGEN form: both spellings stay
        # usage rejections on the typed data actions.
        reject_prefix = Path(args.work) / "input" / "reject"
        write_pgen(reject_prefix, MARKERS)
        for name, arguments in (
            ("make_bed_pfile_rejected", ["data", "make-bed", "--pfile", reject_prefix]),
            ("sum_geno_x_pfile_rejected", ["data", "sum-geno-x", "--pfile", reject_prefix]),
        ):
            expect_rejection(args.gcta, Path(args.work) / "rejections", name, [*arguments, "--out", name])
        single = check_hardcall(args.gcta, Path(args.work) / "single", 1)
        multi = check_hardcall(args.gcta, Path(args.work) / "multi", 4)
        assert_grm_equal(single[0], multi[0])
        assert single[1].read_bytes() == multi[1].read_bytes()
        assert single[2].read_bytes() == multi[2].read_bytes()
    elif args.scenario == "xchr":
        single = check_x(args.gcta, Path(args.work) / "single", 1)
        multi = check_x(args.gcta, Path(args.work) / "multi", 4)
        assert_grm_equal(single[0], multi[0])
        for name in ("default", "dc0"):
            assert single[1][name].read_bytes() == multi[1][name].read_bytes(), (
                f"chrX raw output differs between thread counts for {name} dosage compensation"
            )
    else:
        for name, markers in (("complete", synthetic_markers()), ("missing", MARKERS)):
            prefix = Path(args.work) / name / "input" / "synthetic"
            write_pgen(prefix, markers, dosage=True)
            single = check_grm(args.gcta, prefix, Path(args.work) / name / "single", markers, 1)
            multi = check_grm(args.gcta, prefix, Path(args.work) / name / "multi", markers, 4)
            assert_grm_equal(single, multi)
    print(f"Passed PGEN regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
