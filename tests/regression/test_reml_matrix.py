#!/usr/bin/env python3

import argparse
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error

SCENARIOS = (
    "univariate_filters",
    "univariate_mgrm",
    "bivariate_filters",
    "bivariate_mgrm",
    "bivariate_fixed_rg",
    "errors",
)

SAMPLE_COUNT = 64
MARKER_COUNT = 65


def make_fixture(gcta, work):
    work = Path(work)
    markers, chromosomes = family_markers(sample_count=SAMPLE_COUNT, marker_count=MARKER_COUNT)
    prefix = work / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)
    grm = run_gcta(gcta, work, "grm", ["grm", "build", "--bfile", prefix])
    return prefix, pheno, grm


def write_two_trait(pheno, path):
    rows = [line.split() for line in Path(pheno).read_text(encoding="utf-8").splitlines()]
    lines = []
    for index, fields in enumerate(rows):
        second = 0.4 * float(fields[2]) + 0.1 * (index % 7 - 3)
        lines.append(f"{fields[0]}\t{fields[1]}\t{fields[2]}\t{second:.17g}\n")
    Path(path).write_text("".join(lines), encoding="utf-8")
    return path


def write_sex(work, grm):
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    path = Path(work) / "input" / "sex.txt"
    path.write_text(
        "".join(f"{fid}\t{iid}\t{1 + index % 2}\n" for index, (fid, iid) in enumerate(ids)),
        encoding="utf-8",
    )
    return path


def write_subset_lists(work, grm):
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    keep = Path(work) / "input" / "keep.txt"
    keep.write_text(
        "".join(f"{fid}\t{iid}\n" for fid, iid in ids if int(iid[1:]) % 9 != 0),
        encoding="utf-8",
    )
    remove = Path(work) / "input" / "remove.txt"
    remove.write_text(f"{ids[5][0]}\t{ids[5][1]}\n", encoding="utf-8")
    return keep, remove


def make_subsets(gcta, work, prefix):
    first = run_gcta(
        gcta,
        work,
        "grm_first",
        ["grm", "build", "--bfile", prefix, "--extract", write_extract(work, "first", range(0, 32))],
    )
    second = run_gcta(
        gcta,
        work,
        "grm_second",
        ["grm", "build", "--bfile", prefix, "--extract", write_extract(work, "second", range(32, MARKER_COUNT))],
    )
    mgrm = Path(work) / "input" / "mgrm.txt"
    mgrm.write_text(f"{first}\n{second}\n", encoding="utf-8")
    return first, second, mgrm


def write_extract(work, name, indices):
    path = Path(work) / "input" / f"{name}.snplist"
    path.write_text("".join(f"rs{index}\n" for index in indices), encoding="utf-8")
    return path


def read_hsq(path):
    values = {}
    for row in read_table(path):
        if len(row) < 2:
            continue
        try:
            values[row[0]] = float(row[1])
        except ValueError:
            continue
    return values


def check_univariate_filters(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    keep, remove = write_subset_lists(work, grm)
    sex = write_sex(work, grm)
    output = run_gcta(
        gcta,
        work,
        "filters",
        [
            "reml",
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--grm-adj",
            0.5,
            "--dc",
            0,
            "--maxit",
            100,
        ],
        timeout=300,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "individuals are kept from" in log
    assert "individuals are removed from" in log
    assert "Pruning the GRM with a cutoff of 0.9" in log
    assert "After pruning the GRM, there are" in log
    assert "Sex information for" in log
    assert "Adjusting the GRM for sampling errors" in log
    assert "Parameterizing the GRM under the assumption of no dosage compensation" in log
    assert "Log-likelihood ratio converged." in log
    hsq = read_hsq(output.with_suffix(".hsq"))
    assert hsq["n"] < SAMPLE_COUNT
    assert hsq["V(G)"] + hsq["V(e)"] > 0.0


def check_univariate_mgrm(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    _, _, mgrm = make_subsets(gcta, work, prefix)
    sex = write_sex(work, grm)
    output = run_gcta(
        gcta,
        work,
        "mgrm",
        [
            "reml",
            "univariate",
            "--mgrm",
            mgrm,
            "--pheno",
            pheno,
            "--update-sex",
            sex,
            "--grm-adj",
            0.5,
            "--dc",
            1,
            "--pred-rand",
            "--est-fix",
            "--lrt",
            1,
            "--no-constrain",
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        timeout=300,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "There are 2 GRM file names specified" in log
    assert "Reading the GRM from the 1th file" in log
    assert "Reading the GRM from the 2th file" in log
    assert "full dosage compensation" in log
    assert "Adjusting the GRM for sampling errors" in log
    assert "Warning: Log-likelihood not converged. Results are not reliable." in log
    hsq = read_hsq(output.with_suffix(".hsq"))
    assert "V(G1)" in hsq and "V(G2)" in hsq
    assert "V(G1)/Vp" in hsq and "V(G2)/Vp" in hsq
    assert hsq["n"] == SAMPLE_COUNT
    blp = Path(f"{output}.indi.blp")
    assert blp.exists() and blp.stat().st_size > 0
    assert len(read_table(blp)) == SAMPLE_COUNT


def check_bivariate_filters(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    keep, remove = write_subset_lists(work, grm)
    sex = write_sex(work, grm)
    # The bivariate action has no likelihood-ratio spelling: the test is
    # always off there, exactly like the legacy entry point forced it.
    output = run_gcta(
        gcta,
        work,
        "bivar_filters",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--grm-adj",
            0.5,
            "--dc",
            0,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        timeout=600,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "individuals are kept from" in log
    assert "individuals are removed from" in log
    assert "Pruning the GRM with a cutoff of 0.9" in log
    assert "After pruning the GRM, there are" in log
    assert "Sex information for" in log
    assert "Adjusting the GRM for sampling errors" in log
    assert "no dosage compensation" in log
    hsq = read_hsq(output.with_suffix(".hsq"))
    assert "V(G)_tr1" in hsq and "V(G)_tr2" in hsq
    assert "rG" in hsq
    assert hsq["n"] == 110


def check_bivariate_mgrm(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    _, _, mgrm = make_subsets(gcta, work, prefix)
    sex = write_sex(work, grm)
    output = run_gcta(
        gcta,
        work,
        "bivar_mgrm",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--update-sex",
            sex,
            "--grm-adj",
            0.5,
            "--dc",
            1,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        timeout=600,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "There are 2 GRM file names specified" in log
    assert "Reading the GRM from the 1th file" in log
    assert "Reading the GRM from the 2th file" in log
    assert "full dosage compensation" in log
    hsq = read_hsq(output.with_suffix(".hsq"))
    assert "V(G1)_tr1" in hsq and "V(G2)_tr1" in hsq
    assert "V(G1)_tr2" in hsq and "V(G2)_tr2" in hsq
    assert "rG1" in hsq and "rG2" in hsq


def check_bivariate_fixed_rg(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    output = run_gcta(
        gcta,
        work,
        "bivar_fixed_rg",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--fixed-correlation",
            0.5,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        timeout=600,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "genetic correlation being fixed at 0.50000" in log
    hsq = read_hsq(output.with_suffix(".hsq"))
    assert "logL0" in hsq and "LRT" in hsq and "Pval" in hsq
    assert -1.0 <= hsq["rG"] <= 1.0
    assert hsq["LRT"] > 0.0


def check_errors(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    expect_error(
        gcta,
        work,
        "missing_grm",
        ["reml", "univariate", "--grm", Path(work) / "missing", "--pheno", pheno, "--out", work / "missing_grm"],
    )
    console = (work / "missing_grm.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console

    # The typed command validates the sex file at parse time: exit 2 without
    # a log instead of the legacy runtime failure.
    expect_error(
        gcta,
        work,
        "missing_sex",
        [
            "reml",
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--update-sex",
            Path(work) / "missing.sex",
            "--out",
            work / "missing_sex",
        ],
    )
    console = (work / "missing_sex.console").read_text(encoding="utf-8")
    assert "--update-sex: File does not exist" in console

    _, _, mgrm = make_subsets(gcta, work, prefix)
    expect_error(
        gcta,
        work,
        "prior_sum",
        [
            "reml",
            "univariate",
            "--mgrm",
            mgrm,
            "--pheno",
            pheno,
            "--priors",
            0.7,
            0.7,
            "--out",
            work / "prior_sum",
        ],
    )
    console = (work / "prior_sum.console").read_text(encoding="utf-8")
    assert "--reml-priors. The sum of all prior values should not exceed 1.0." in console

    expect_error(
        gcta,
        work,
        "prior_count",
        [
            "reml",
            "univariate",
            "--mgrm",
            mgrm,
            "--pheno",
            pheno,
            "--priors",
            0.5,
            "--out",
            work / "prior_count",
        ],
    )
    console = (work / "prior_count.console").read_text(encoding="utf-8")
    assert "At least 2 prior values should be specified" in console

    disjoint = Path(work) / "input" / "disjoint.phen"
    disjoint.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\t{index / 11.0}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "disjoint_samples",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--grm",
            grm,
            "--pheno",
            disjoint,
            "--out",
            work / "disjoint_samples",
        ],
    )
    console = (work / "disjoint_samples.console").read_text(encoding="utf-8")
    assert "no individuals are in common among the input files." in console

    subset_work = work / "subset_grm"
    keep = Path(work) / "input" / "bivar_subset.keep"
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    keep.write_text("".join(f"{fid}\t{iid}\n" for fid, iid in ids[::2]), encoding="utf-8")
    subset_grm = run_gcta(
        gcta,
        subset_work,
        "subset",
        ["grm", "build", "--bfile", prefix, "--keep", keep],
        timeout=300,
    )
    bivariate_mgrm = Path(work) / "input" / "bivariate_mgrm.txt"
    bivariate_mgrm.write_text(f"{grm}\n{subset_grm}\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "bivariate_mgrm_sizes",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--mgrm",
            bivariate_mgrm,
            "--pheno",
            write_two_trait(pheno, Path(work) / "input" / "two.phen"),
            "--out",
            work / "bivariate_mgrm_sizes",
        ],
    )
    console = (work / "bivariate_mgrm_sizes.console").read_text(encoding="utf-8")
    assert "bivariate REML can't handle multiple GRMs with different sample sizes." in console

    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    _, _, mgrm = make_subsets(gcta, work, prefix)
    expect_error(
        gcta,
        work,
        "bivariate_prior_trait1",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--priors",
            0.7,
            0.1,
            0.1,
            0.7,
            0.1,
            0.1,
            0.1,
            0.1,
            0.1,
            "--out",
            work / "bivariate_prior_trait1",
        ],
    )
    console = (work / "bivariate_prior_trait1.console").read_text(encoding="utf-8")
    assert "The sum of all prior values for trait 1 should not exceed 1.0." in console

    expect_error(
        gcta,
        work,
        "bivariate_prior_trait2",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--priors",
            0.1,
            0.7,
            0.1,
            0.1,
            0.7,
            0.1,
            0.1,
            0.1,
            0.1,
            "--out",
            work / "bivariate_prior_trait2",
        ],
    )
    console = (work / "bivariate_prior_trait2.console").read_text(encoding="utf-8")
    assert "The sum of all prior values for trait 2 should not exceed 1.0." in console

    infinite = Path(work) / "input" / "infinite.phen"
    rows = [line.split() for line in Path(two_trait).read_text(encoding="utf-8").splitlines()]
    infinite.write_text(
        "".join(
            f"{fields[0]}\t{fields[1]}\t{('1e308' if index % 2 else '-1e308')}\t{fields[3]}\n"
            for index, fields in enumerate(rows)
        ),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "infinite_trait1",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--grm",
            grm,
            "--pheno",
            infinite,
            "--out",
            work / "infinite_trait1",
        ],
    )
    console = (work / "infinite_trait1.console").read_text(encoding="utf-8")
    assert "the phenotypic variance for trait 1 is infinite." in console

    infinite_second = Path(work) / "input" / "infinite_second.phen"
    infinite_second.write_text(
        "".join(
            f"{fields[0]}\t{fields[1]}\t{fields[2]}\t{('1e308' if index % 2 else '-1e308')}\n"
            for index, fields in enumerate(rows)
        ),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "infinite_trait2",
        [
            "reml",
            "bivariate",
            1,
            2,
            "--grm",
            grm,
            "--pheno",
            infinite_second,
            "--out",
            work / "infinite_trait2",
        ],
    )
    console = (work / "infinite_trait2.console").read_text(encoding="utf-8")
    assert "the phenotypic variance for trait 2 is infinite." in console

    infinite_univariate = Path(work) / "input" / "infinite_univariate.phen"
    infinite_univariate.write_text(
        "".join(
            f"{fields[0]}\t{fields[1]}\t{('1e308' if index % 2 else '-1e308')}\n" for index, fields in enumerate(rows)
        ),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "infinite_univariate",
        [
            "reml",
            "univariate",
            "--grm",
            grm,
            "--pheno",
            infinite_univariate,
            "--out",
            work / "infinite_univariate",
        ],
    )
    console = (work / "infinite_univariate.console").read_text(encoding="utf-8")
    assert "the phenotypic variance is infinite." in console

    blocked = work / "blocked"
    blocked.mkdir(exist_ok=True)
    (blocked / "result.hsq").mkdir(exist_ok=True)
    expect_error(
        gcta,
        work,
        "blocked_output",
        [
            "reml",
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--maxit",
            20,
            "--force-converge",
            "--allow-no-converge",
            "--out",
            blocked / "result",
        ],
    )
    console = (work / "blocked_output.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console


def main():
    parser = argparse.ArgumentParser(description="GCTA REML branch-coverage matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "univariate_filters": check_univariate_filters,
        "univariate_mgrm": check_univariate_mgrm,
        "bivariate_filters": check_bivariate_filters,
        "bivariate_mgrm": check_bivariate_mgrm,
        "bivariate_fixed_rg": check_bivariate_fixed_rg,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed REML branch matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
