#!/usr/bin/env python3

"""PC-adjust (--gwas-adj-pc) quality-control matrix.

The focused gwas-adj-pc scenario exercises the overlapping fixture and the
5%-limit failures.  This matrix drives the non-fatal QC branches: one SNP
without any allele frequency, one SNP with a large reference-frequency
difference and one SNP with missing standard error, each below the legacy 5%
limit, plus negative phenotypic-variance diagnostics.
"""

import argparse
import math
from pathlib import Path

from gcta_runner import read_table
from plink import synthetic_markers, write_plink
from test_legacy_commands import (
    PC_ADJUST_FREQUENCY_ERROR,
    PC_ADJUST_MISSING_FREQUENCY_ERROR,
    run_pc_adjust,
    run_pc_adjust_error,
    write_eigen_files,
)

SCENARIOS = ("nonfatal_qc", "negative_variance", "missing_metafile", "repeatability")
SAMPLE_COUNT = 8
MARKER_COUNT = 30


def normal_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def write_summary(path, rows):
    Path(path).write_text(
        "SNP A1 A2 freq b se p N\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows),
        encoding="utf-8",
    )


def summary_rows(markers, frequency_scale=1.0):
    rows = []
    for index, marker in enumerate(markers):
        observed = [value for value in marker if value is not None]
        frequency = sum(observed) / (2.0 * len(observed))
        beta = 0.02 + 0.003 * index
        se = 0.05 + 0.001 * (index % 5)
        rows.append(
            (
                f"rs{index}",
                "A",
                "G",
                f"{frequency * frequency_scale:.17g}",
                f"{beta:.17g}",
                f"{se:.17g}",
                f"{normal_pvalue(beta / se):.17g}",
                48,
            )
        )
    return rows


def make_fixture(work):
    work = Path(work)
    markers = synthetic_markers(sample_count=SAMPLE_COUNT, marker_count=MARKER_COUNT)
    prefix = work / "input" / "reference"
    write_plink(prefix, markers)
    pcs = write_eigen_files(work, SAMPLE_COUNT)
    target = work / "target.ma"
    covariate = work / "covariate.ma"
    rows = summary_rows(markers)
    write_summary(target, rows)
    # The covariate has a different effect scale but the same allele frequencies.
    covariate_rows = []
    for index, row in enumerate(rows):
        beta = 0.35 * float(row[4]) + 0.01 * (index % 3)
        covariate_rows.append(
            (row[0], row[1], row[2], row[3], f"{beta:.17g}", row[5], normal_pvalue(beta / float(row[5])), row[7])
        )
    write_summary(covariate, covariate_rows)
    return prefix, pcs, target, covariate, rows, covariate_rows


def scenario_nonfatal_qc(gcta, work):
    work = Path(work)
    prefix, pcs, target, covariate, rows, covariate_rows = make_fixture(work)
    # Frequency discrepancy at rs0: 0.95 against the reference 0.5.
    rows[0] = ("rs0", "A", "G", "0.95", rows[0][4], rows[0][5], rows[0][6], rows[0][7])
    covariate_rows[0] = (
        "rs0",
        "A",
        "G",
        "0.95",
        covariate_rows[0][4],
        covariate_rows[0][5],
        covariate_rows[0][6],
        covariate_rows[0][7],
    )
    # Missing standard error at the last reference SNP.
    rows[-1] = (*rows[-1][:5], "NA", rows[-1][6], rows[-1][7])
    covariate_rows[-1] = (*covariate_rows[-1][:5], "NA", covariate_rows[-1][6], covariate_rows[-1][7])
    # A SNP absent from the reference sample, without any frequency anywhere.
    missing = ("rsMissingFreq", "A", "G", ".", "0.05", "0.1", normal_pvalue(0.5), 48)
    rows.append(missing)
    covariate_rows.append(missing)
    write_summary(target, rows)
    write_summary(covariate, covariate_rows)

    output = run_pc_adjust(gcta, work, "qc", prefix, pcs, target, covariate)
    assert Path(f"{output}.freq.badsnps").read_text(encoding="utf-8") == "rs0\n"
    assert Path(f"{output}.miss_freq.badsnps").read_text(encoding="utf-8") == "rsMissingFreq\n"
    bad_snp = f"rs{MARKER_COUNT - 1}"
    assert Path(f"{output}.badsnps").read_text(encoding="utf-8") == f"{bad_snp}\n"
    rows_out = read_table(f"{output}.pcadj.cma")
    assert rows_out[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bzx"]
    retained = [row[0] for row in rows_out[1:]]
    assert len(retained) == MARKER_COUNT - 2
    assert "rs0" not in retained
    assert "rsMissingFreq" not in retained
    assert bad_snp not in retained
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert (
        "1 SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample."
        in console
    )
    assert "1 SNP(s) do not have allele frequency information." in console
    assert "1 SNPs have missing value or mismatched alleles." in console
    assert PC_ADJUST_FREQUENCY_ERROR not in console
    assert PC_ADJUST_MISSING_FREQUENCY_ERROR not in console


def scenario_negative_variance(gcta, work):
    work = Path(work)
    prefix, pcs, target, covariate, rows, covariate_rows = make_fixture(work)
    bad_rows = [(row[0], row[1], row[2], "-0.1", row[4], row[5], row[6], row[7]) for row in rows]
    write_summary(target, bad_rows)
    write_summary(covariate, covariate_rows)
    output, console = run_pc_adjust_error(gcta, work, "target-negative", prefix, pcs, target, covariate)
    assert "negative phenotypic variance of the target trait." in console
    assert not Path(f"{output}.pcadj.cma").exists()

    write_summary(target, rows)
    write_summary(covariate, bad_rows)
    output, console = run_pc_adjust_error(gcta, work, "covariate-negative", prefix, pcs, target, covariate)
    assert "negative phenotypic variance of the covariate #2." in console
    assert not Path(f"{output}.pcadj.cma").exists()


def scenario_repeatability(gcta, work):
    work = Path(work)
    prefix, pcs, target, covariate, _, _ = make_fixture(work)
    first = run_pc_adjust(gcta, work, "first", prefix, pcs, target, covariate)
    second = run_pc_adjust(gcta, work, "second", prefix, pcs, target, covariate)
    for suffix in (".pcadj.cma", ".badsnps", ".freq.badsnps", ".miss_freq.badsnps"):
        first_path = Path(f"{first}{suffix}")
        second_path = Path(f"{second}{suffix}")
        assert first_path.exists() == second_path.exists(), f"Artifact set differs for {suffix}"
        if first_path.exists():
            assert first_path.read_bytes() == second_path.read_bytes(), f"Artifact differs for {suffix}"
    rows = read_table(f"{first}.pcadj.cma")
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bzx"]
    assert all(math.isfinite(float(row[column])) for row in rows[1:] for column in range(3, 10))


def scenario_missing_metafile(gcta, work):
    work = Path(work)
    prefix, pcs, target, covariate, _, _ = make_fixture(work)
    absent = work / "absent.ma"
    output, console = run_pc_adjust_error(gcta, work, "missing_target", prefix, pcs, absent, covariate)
    assert f"cannot open the file [{absent.resolve()}] to read." in console
    assert not Path(f"{output}.pcadj.cma").exists()
    output, console = run_pc_adjust_error(gcta, work, "missing_covariate", prefix, pcs, target, absent)
    assert f"cannot open the file [{absent.resolve()}] to read." in console
    assert not Path(f"{output}.pcadj.cma").exists()


def main():
    parser = argparse.ArgumentParser(description="GCTA PC-adjust QC regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {
        "nonfatal_qc": scenario_nonfatal_qc,
        "negative_variance": scenario_negative_variance,
        "missing_metafile": scenario_missing_metafile,
        "repeatability": scenario_repeatability,
    }[args.scenario](args.gcta, work)
    print(f"Passed PC-adjust matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
