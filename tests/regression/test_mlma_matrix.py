#!/usr/bin/env python3

import argparse
import math
import random
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

SCENARIOS = ("mgrm_covariates", "subtract", "no_adjust", "loco_covariates", "errors")

SAMPLE_COUNT = 40
MARKER_COUNT = 24
SEED = 20261204
CHROMOSOMES = [1 + index * 3 // MARKER_COUNT for index in range(MARKER_COUNT)]


def write_fixture(work):
    work = Path(work)
    rng = random.Random(SEED)
    markers = []
    for marker in range(MARKER_COUNT):
        frequency = 0.2 + 0.6 * ((marker * 5) % 9) / 8.0
        markers.append([sum(1 for _ in range(2) if rng.random() < frequency) for _ in range(SAMPLE_COUNT)])
    prefix = work / "input" / "family"
    write_plink(prefix, markers, CHROMOSOMES)

    phenotype = [rng.gauss(0.0, 1.0) for _ in range(SAMPLE_COUNT)]
    for marker in (2, 9, 15, 21):
        values = markers[marker]
        mean = sum(values) / SAMPLE_COUNT
        phenotype = [value + 0.4 * (genotype - mean) for value, genotype in zip(phenotype, values, strict=False)]
    pheno = work / "input" / "pheno.txt"
    pheno.write_text(
        "".join(f"F1\tI{index}\t{phenotype[index]:.17g}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    qcovar = work / "input" / "qcovar.txt"
    qcovar.write_text(
        "".join(
            f"F1\tI{index}\t{rng.gauss(0.0, 1.0):.17g}\t{rng.gauss(0.0, 1.0):.17g}\n" for index in range(SAMPLE_COUNT)
        ),
        encoding="utf-8",
    )
    covar = work / "input" / "covar.txt"
    covar.write_text(
        "".join(f"F1\tI{index}\t{index % 2}\t{index % 3}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    return prefix, pheno, qcovar, covar


def make_grm(gcta, work, prefix, name, extract=None):
    arguments = ["grm", "build", "--bfile", prefix]
    if extract is not None:
        snplist = Path(work) / "input" / f"{name}.snplist"
        snplist.write_text("".join(f"rs{index}\n" for index in extract), encoding="utf-8")
        arguments.extend(["--extract", snplist])
    return run_gcta(gcta, work, name, arguments)


def write_mgrm(path, grms):
    Path(path).write_text("".join(f"{grm}\n" for grm in grms), encoding="utf-8")


def parse_association(path):
    rows = read_table(path)
    assert rows[0][:2] == ["Chr", "SNP"]
    for row in rows[1:]:
        assert len(row) == 9, row
        assert math.isfinite(float(row[6]))  # beta
        assert float(row[7]) > 0.0  # se
        assert 0.0 <= float(row[8]) <= 1.0  # p
    return rows


def check_mgrm_covariates(gcta, work):
    prefix, pheno, qcovar, covar = write_fixture(work)
    first = make_grm(gcta, work, prefix, "grm_first", range(0, 12))
    second = make_grm(gcta, work, prefix, "grm_second", range(12, MARKER_COUNT))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [first, second])
    output = run_gcta(
        gcta,
        work,
        "mgrm",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--mgrm",
            mgrm,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
        ],
    )
    rows = parse_association(Path(f"{output}.mlma"))
    assert len(rows) == MARKER_COUNT + 1
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "There are 2 GRM file names specified in the file" in log
    assert "2 quantitative covariate(s) of" in log
    assert "2 discrete covariate(s) of" in log
    assert "Performing MLM association analyses (including the candidate SNP) ..." in log


def check_subtract(gcta, work):
    prefix, pheno, _, _ = write_fixture(work)
    full = make_grm(gcta, work, prefix, "grm_full")
    chromosome_one = [index for index, chromosome in enumerate(CHROMOSOMES) if chromosome == 1]
    removed = make_grm(gcta, work, prefix, "grm_chr1", chromosome_one)
    remaining = [index for index, chromosome in enumerate(CHROMOSOMES) if chromosome != 1]
    rest = make_grm(gcta, work, prefix, "grm_rest", remaining)

    output = run_gcta(
        gcta,
        work,
        "subtract",
        ["mlma", "model", "--bfile", prefix, "--grm", full, "--subtract-grm", removed, "--pheno", pheno],
    )
    expected = run_gcta(
        gcta,
        work,
        "rest",
        ["mlma", "model", "--bfile", prefix, "--grm", rest, "--pheno", pheno],
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert f"Reading the primary GRM from [{removed}]" in log
    assert f"Reading the secondary GRM from [{full}]" in log
    assert f"Subtracting [{removed}] from [{full}]" in log
    assert "Performing MLM association analyses ..." in log
    assert_tables_close(Path(f"{output}.mlma"), Path(f"{expected}.mlma"), rel_tol=2e-4, abs_tol=2e-5)


def check_no_adjust(gcta, work):
    prefix, pheno, qcovar, _ = write_fixture(work)
    plain = run_gcta(
        gcta,
        work,
        "plain",
        ["mlma", "model", "--bfile", prefix, "--pheno", pheno],
    )
    adjusted = run_gcta(
        gcta,
        work,
        "no_adjust",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--no-adjust-covariates",
        ],
    )
    plain_rows = parse_association(Path(f"{plain}.mlma"))
    adjusted_rows = parse_association(Path(f"{adjusted}.mlma"))
    assert len(plain_rows) == len(adjusted_rows) == MARKER_COUNT + 1
    # Covariate adjustment changes the association statistics.
    assert any(
        not math.isclose(float(left[6]), float(right[6]), rel_tol=1e-6, abs_tol=1e-9)
        for left, right in zip(plain_rows[1:], adjusted_rows[1:], strict=False)
    )
    log = adjusted.with_suffix(".log").read_text(encoding="utf-8")
    assert "2 quantitative covariate(s) of" in log


def check_loco_covariates(gcta, work):
    prefix, pheno, qcovar, covar = write_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "loco",
        [
            "mlma",
            "loco",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--no-adjust-covariates",
        ],
        timeout=300,
    )
    rows = parse_association(Path(f"{output}.loco.mlma"))
    assert len(rows) == MARKER_COUNT + 1
    chromosome_one = sorted(row[0] for row in rows[1:] if row[0] == "1")
    assert len(chromosome_one) == sum(1 for chromosome in CHROMOSOMES if chromosome == 1)
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "Calculating the genetic relationship matrix for each of the 3 chromosomes" in log
    assert "Performing MLM association analyses (leave-one-chromosome-out) ..." in log
    assert "#Chr 1:" in log and "#Chr 2:" in log and "#Chr 3:" in log
    assert "Saving the results of the mixed linear model association analyses of 24 SNPs" in log


def check_errors(gcta, work):
    prefix, pheno, _, _ = write_fixture(work)
    # The typed command requires --pheno: the legacy runtime diagnostic became
    # a parse-time usage error (exit 2, no log).
    expect_error(gcta, work, "missing_pheno", ["mlma", "model", "--bfile", prefix, "--out", work / "missing_pheno"])
    console = (work / "missing_pheno.console").read_text(encoding="utf-8")
    assert "--pheno is required" in console, console

    disjoint = Path(work) / "input" / "disjoint.phen"
    disjoint.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 10.0}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "disjoint",
        ["mlma", "model", "--bfile", prefix, "--pheno", disjoint, "--out", work / "disjoint"],
    )
    console = (work / "disjoint.console").read_text(encoding="utf-8")
    assert "no individual is in common among the input files." in console

    full = make_grm(gcta, work, prefix, "grm_full")
    subset = make_grm(gcta, work, prefix, "grm_subset", range(0, 8))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [full, subset])
    # The legacy runtime rejection of the subtraction pair moved to a
    # parse-time usage error.
    expect_error(
        gcta,
        work,
        "subtract_with_mgrm",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--subtract-grm",
            subset,
            "--mgrm",
            mgrm,
            "--out",
            work / "subtract_with_mgrm",
        ],
    )
    console = (work / "subtract_with_mgrm.console").read_text(encoding="utf-8")
    assert "--subtract-grm cannot be used in combination with --mgrm" in console

    single_prefix = Path(work) / "input" / "single_chrom"
    single_markers = [
        [sum(1 for _ in range(2) if (index * 7 + marker * 3) % 5 < 2) for index in range(SAMPLE_COUNT)]
        for marker in range(6)
    ]
    write_plink(single_prefix, single_markers, [1] * 6)
    single_pheno = Path(work) / "input" / "single.phen"
    single_pheno.write_text(
        "".join(f"F1\tI{index}\t{(index % 7) - 3.0}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "loco_single_chromosome",
        ["mlma", "loco", "--bfile", single_prefix, "--pheno", single_pheno, "--out", work / "loco_single_chromosome"],
    )
    console = (work / "loco_single_chromosome.console").read_text(encoding="utf-8")
    assert (
        "There is only one chromosome. The MLM leave-on-chromosome-out (LOCO) "
        "analysis requires at least two chromosomes." in console
    )

    blocked = work / "blocked"
    blocked.mkdir(exist_ok=True)
    (blocked / "result.mlma").mkdir(exist_ok=True)
    expect_error(
        gcta,
        work,
        "unwritable_output",
        [
            "mlma",
            "model",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--out",
            blocked / "result",
        ],
    )
    console = (work / "unwritable_output.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console


def main():
    parser = argparse.ArgumentParser(description="GCTA MLMA branch-coverage matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "mgrm_covariates": check_mgrm_covariates,
        "subtract": check_subtract,
        "no_adjust": check_no_adjust,
        "loco_covariates": check_loco_covariates,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed MLMA branch matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
