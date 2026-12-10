#!/usr/bin/env python3

"""Phenotype, sample-file and covariate parsing matrix on the typed tree.

PSAM layouts and phenotype/sex filters ride `data freq` (`--pfile` and the
metadata slice); the standalone `data test-covar <template>` carries the
diagnostic (the joint `fastgwa lr --test-covar` association diagnostics
remain in the typed fastGWA suite). File
-content failures keep the loader diagnostics at runtime, while option
-value rejections (mpheno without a phenotype, missing list files) are
parse-time usage errors of the typed actions.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import read_table, run_gcta
from pgen import write_pgen
from plink import write_plink
from test_errors import expect_error

SCENARIOS = (
    "psam_layouts",
    "pheno_errors",
    "sex_filter",
    "covar_errors",
    "covar_headers",
    "test_covar_without_data",
)

MARKERS = [
    [0, 1, 2, 0, 1, 2, 1, 0],
    [2, 1, 0, 2, 1, 0, 2, 1],
    [0, 0, 1, 2, 2, 1, 0, 2],
    [2, 0, 1, 2, 0, 1, 2, 0],
]
SAMPLE_COUNT = len(MARKERS[0])


def make_fixture(work):
    prefix = Path(work) / "input" / "data"
    write_plink(prefix, MARKERS)
    pgen_prefix = Path(work) / "input" / "pgen"
    write_pgen(pgen_prefix, MARKERS)
    return prefix, pgen_prefix


def expect_failure(gcta, work, name, arguments, diagnostic, timeout=30):
    work = Path(work)
    expect_error(gcta, work, name, [*arguments, "--out", work / name])
    console = (work / f"{name}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"


def expect_rejection(gcta, work, name, arguments):
    """A typed parse rejection: exit 2, no log, no legacy fallback banner."""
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


def write_phenotypes(path, rows):
    Path(path).write_text("\n".join(" ".join(map(str, row)) for row in rows) + "\n", encoding="utf-8")


def scenario_psam_layouts(gcta, work):
    work = Path(work)
    _, prefix = make_fixture(work)
    psam = prefix.with_suffix(".psam")
    original = psam.read_text(encoding="utf-8").splitlines()

    # Header without FID: the individual ID doubles as the family ID.
    psam.write_text(
        "#IID\tPAT\tMAT\tSEX\n"
        + "".join(f"{fields[1]}\t0\t0\t{fields[4]}\n" for fields in (line.split("\t") for line in original[1:])),
        encoding="utf-8",
    )
    output = run_gcta(gcta, work, "no_fid", ["data", "freq", "--pfile", prefix])
    assert len(read_table(output.with_suffix(".frq"))) == len(MARKERS) + 1
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "8 individuals to be included from the sample file." in log
    assert "0 males, 0 females, 8 unknown." in log

    # Header with PAT/MAT and numeric sex codes.
    psam.write_text(
        "#FID\tIID\tPAT\tMAT\tSEX\n"
        + "".join(f"F1\tI{index}\tP{index}\tM{index}\t{index % 3}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    output = run_gcta(gcta, work, "pat_mat", ["data", "freq", "--pfile", prefix])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "3 males, 2 females, 3 unknown." in log

    # Sex column is mandatory.
    psam.write_text(
        "#FID\tIID\tPAT\tMAT\n" + "".join(f"F1\tI{index}\t0\t0\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    expect_failure(
        gcta,
        work,
        "missing_sex",
        ["data", "freq", "--pfile", prefix],
        "the column for gender information is required in the PSAM file.",
    )

    # IID column is mandatory.
    psam.write_text(
        "#FID\tPAT\tMAT\tSEX\n" + "".join("F1\t0\t0\t1\n" for _ in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    expect_failure(
        gcta,
        work,
        "missing_iid",
        ["data", "freq", "--pfile", prefix],
        "can't find IID or #IID in the headers, which is invalid for a PSAM file.",
    )


def scenario_pheno_errors(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    pheno = Path(work) / "phenotypes.txt"
    write_phenotypes(pheno, [("F1", f"I{index}", index + 0.5) for index in range(SAMPLE_COUNT)])
    duplicate = Path(work) / "duplicate.txt"
    write_phenotypes(
        duplicate, [("F1", "I0" if index == 1 else f"I{index}", index + 1) for index in range(SAMPLE_COUNT)]
    )
    empty = Path(work) / "empty.txt"
    empty.write_text("", encoding="utf-8")
    two_columns = Path(work) / "two.txt"
    write_phenotypes(two_columns, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])
    short = Path(work) / "short.txt"
    write_phenotypes(short, [("F1", "I0", 1.0), *[("F1", f"I{index}") for index in range(1, SAMPLE_COUNT)]])
    sex_duplicate = Path(work) / "sex_duplicate.txt"
    write_phenotypes(sex_duplicate, [("F1", "I0" if index == 2 else f"I{index}", 1) for index in range(SAMPLE_COUNT)])

    expect_rejection(
        gcta,
        work,
        "mpheno_without_pheno",
        ["data", "freq", "--bfile", prefix, "--mpheno", "1", "--out", "mpheno_without_pheno"],
    )
    expect_rejection(
        gcta,
        work,
        "mpheno_zero",
        ["data", "freq", "--bfile", prefix, "--pheno", pheno, "--mpheno", "0", "--out", "mpheno_zero"],
    )
    expect_failure(
        gcta,
        work,
        "mpheno_high",
        ["data", "freq", "--bfile", prefix, "--pheno", pheno, "--mpheno", "9"],
        "can't be less than 0 or larger than the total number of columns",
    )
    expect_failure(
        gcta,
        work,
        "pheno_duplicate",
        ["data", "freq", "--bfile", prefix, "--pheno", duplicate],
        "duplicated IDs found in the phenotype data.",
    )
    expect_failure(
        gcta,
        work,
        "pheno_empty",
        ["data", "freq", "--bfile", prefix, "--pheno", empty],
        "is empty.",
    )
    expect_failure(
        gcta,
        work,
        "pheno_two_columns",
        ["data", "freq", "--bfile", prefix, "--pheno", two_columns],
        "has less than 3 columns",
    )
    expect_failure(
        gcta,
        work,
        "pheno_short_line",
        ["data", "freq", "--bfile", prefix, "--pheno", short],
        "has not enough elements",
    )
    expect_failure(
        gcta,
        work,
        "sex_duplicate",
        ["data", "freq", "--bfile", prefix, "--update-sex", sex_duplicate],
        "duplicated IDs in the gender information.",
    )

    # A FAM row with fewer than six columns is rejected.
    short_fam = Path(work) / "short.fam"
    rows = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
    rows[0] = " ".join(rows[0].split()[:5])
    short_fam.write_text("\n".join(rows) + "\n", encoding="utf-8")
    expect_failure(
        gcta,
        work,
        "short_fam",
        ["data", "freq", "--bfile", prefix, "--fam", short_fam],
        "has elements less than 6",
    )


def scenario_sex_filter(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    sex = Path(work) / "sex.txt"
    write_phenotypes(
        sex, [("F1", f"I{index}", (index % 3) + 1 if index % 3 != 2 else 0) for index in range(SAMPLE_COUNT)]
    )
    output = run_gcta(
        gcta,
        work,
        "updated",
        ["data", "freq", "--bfile", prefix, "--update-sex", sex],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "3 males, 3 females, 2 unknown." in log
    assert "8 individuals with valid sex information to be included from the phenotype file." in log


def write_covar(path, rows, header=None):
    text = "" if header is None else header + "\n"
    text += "\n".join(" ".join(map(str, row)) for row in rows) + "\n"
    Path(path).write_text(text, encoding="utf-8")


def scenario_covar_errors(gcta, work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    template = Path(work) / "template.txt"
    write_phenotypes(template, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])

    duplicate = Path(work) / "duplicate.txt"
    rows = [("F1", f"I{index}", index + 0.5) for index in range(SAMPLE_COUNT)]
    rows.append(("F1", "I0", 9.5))
    write_covar(duplicate, rows, "#FID IID Q")
    for flag, diagnostic in (
        ("qcovar", "duplicated FID+IID in the covariate file."),
        ("covar", "duplicated FID+IID in the covariate file."),
        ("rcovar", "duplicated FID+IID in the covariate file."),
        ("envir", "environment variable can't have duplicate FID+IID."),
    ):
        expect_failure(
            gcta,
            work,
            f"duplicate_{flag}",
            ["data", "test-covar", template, f"--{flag}", duplicate],
            diagnostic,
        )

    two_columns = Path(work) / "two_columns.txt"
    write_covar(two_columns, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])
    expect_failure(
        gcta,
        work,
        "two_columns",
        ["data", "test-covar", template, "--qcovar", two_columns],
        "less than 3 columns in",
    )

    short_line = Path(work) / "short_line.txt"
    short_line.write_text(
        "#FID IID Q\n" + "".join(f"F1 I{index} {index}\n" for index in range(4)) + "F1\n",
        encoding="utf-8",
    )
    expect_failure(
        gcta,
        work,
        "short_line",
        ["data", "test-covar", template, "--qcovar", short_line],
        "th column of line 6 from",
    )

    extra_columns = Path(work) / "extra_columns.txt"
    extra_columns.write_text(
        "#FID IID Q\n"
        + "".join(f"F1 I{index} {index} {'' if index != 2 else 99}\n".rstrip() + "\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "extra_columns",
        [
            "data",
            "test-covar",
            template,
            "--qcovar",
            extra_columns,
        ],
    )
    console = (work / "extra_columns.console").read_text(encoding="utf-8")
    assert "inconsistent column number in line 4" in console
    assert Path(f"{output}.log").exists()

    levels = Path(work) / "levels.txt"
    write_covar(levels, [("F1", f"I{index}", "ABC"[index % 3]) for index in range(SAMPLE_COUNT)], "#FID IID C")
    expect_failure(
        gcta,
        work,
        "too_many_levels",
        [
            "data",
            "test-covar",
            template,
            "--covar",
            levels,
            "--covar-maxlevel",
            "1",
        ],
        "too many levels in covariate #1.",
    )

    non_numeric = Path(work) / "non_numeric.txt"
    write_covar(non_numeric, [("F1", f"I{index}", "bad" if index == 2 else index) for index in range(SAMPLE_COUNT)])
    expect_failure(
        gcta,
        work,
        "non_numeric",
        ["data", "test-covar", template, "--qcovar", non_numeric],
        "contains non-numeric values in",
    )


def scenario_covar_headers(gcta, work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    template = Path(work) / "template.txt"
    write_phenotypes(template, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])
    values = [0.5 * index for index in range(SAMPLE_COUNT)]

    header_cases = (
        ("hash", "#FID IID Q"),
        ("fid", "FID IID Q"),
        ("plain", None),
    )
    for name, header in header_cases:
        qcovar = Path(work) / f"qcovar_{name}.txt"
        write_covar(qcovar, [("F1", f"I{index}", values[index]) for index in range(SAMPLE_COUNT)], header)
        output = run_gcta(
            gcta,
            work,
            f"header_{name}",
            [
                "data",
                "test-covar",
                template,
                "--qcovar",
                qcovar,
            ],
        )
        console = Path(f"{output}.console").read_text(encoding="utf-8")
        assert "template: 8" in console
        assert "samples 8" in console
        assert "X size: 8" in console
        assert "0 0.5 1 1.5 2 2.5 3 3.5" in console

    factor = Path(work) / "factor.txt"
    write_covar(factor, [("F1", f"I{index}", "ABC"[index % 3]) for index in range(SAMPLE_COUNT)], "#FID IID C")
    ranked = Path(work) / "ranked.txt"
    write_covar(ranked, [("F1", f"I{index}", "LMH"[index % 3]) for index in range(SAMPLE_COUNT)], "#FID IID R")
    output = run_gcta(
        gcta,
        work,
        "factory",
        [
            "data",
            "test-covar",
            template,
            "--covar",
            factor,
            "--rcovar",
            ranked,
        ],
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert console.count("samples 8") == 2
    assert "X size: 16" in console
    assert "X size: 32" in console


def scenario_test_covar_without_data(gcta, work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    template = Path(work) / "template.txt"
    write_phenotypes(template, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [
            str(Path(gcta).resolve()),
            "data",
            "test-covar",
            str(template),
            "--out",
            str(work / "no_data"),
            "--threads",
            "1",
        ],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    console = result.stdout
    assert "no covariate data is available for --test-covar." in console, console
    # The standalone diagnostic is warning-only and succeeds with a log.
    assert result.returncode == 0, f"no-data diagnostic exited with {result.returncode}:\n{console}"
    assert (work / "no_data.log").exists()


def main():
    parser = argparse.ArgumentParser(description="GCTA phenotype/covariate matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {
        "psam_layouts": scenario_psam_layouts,
        "pheno_errors": scenario_pheno_errors,
        "sex_filter": scenario_sex_filter,
        "covar_errors": scenario_covar_errors,
        "covar_headers": scenario_covar_headers,
        "test_covar_without_data": scenario_test_covar_without_data,
    }[args.scenario](args.gcta, work)
    print(f"Passed phenotype/covariate matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
