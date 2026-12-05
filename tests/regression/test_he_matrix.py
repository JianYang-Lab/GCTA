#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error

SCENARIOS = (
    "bivar_missing",
    "bivar_multigrm",
    "regression_multigrm",
    "grm_errors",
    "bivar_errors",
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


def read_phenotype_rows(path):
    return [line.split() for line in Path(path).read_text(encoding="utf-8").splitlines()]


def write_two_trait_phenotype(path, rows, first_missing, second_missing):
    lines = []
    for index, fields in enumerate(rows):
        first = "NA" if first_missing(index) else fields[2]
        second = "NA" if second_missing(index) else f"{0.3 * float(fields[2]) + (index % 5 - 2) * 0.05:.17g}"
        lines.append(f"{fields[0]}\t{fields[1]}\t{first}\t{second}\n")
    Path(path).write_text("".join(lines), encoding="utf-8")


def parse_hereg(path):
    sections = {}
    current = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped in ("HE-CP", "HE-SD"):
            current = stripped
            sections[current] = {}
            continue
        if current is None or not stripped:
            continue
        fields = stripped.split()
        first_number = None
        for index, field in enumerate(fields):
            try:
                float(field)
            except ValueError:
                continue
            first_number = index
            break
        if first_number is None or first_number == 0:
            continue
        name = " ".join(fields[:first_number])
        sections[current][name] = [float(value) for value in fields[first_number:]]
    return sections


def check_bivar(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    rows = read_phenotype_rows(pheno)

    def first_missing(index):
        return index % 3 == 0

    def second_missing(index):
        return index % 4 == 0

    two_trait = Path(work) / "input" / "two.phen"
    write_two_trait_phenotype(two_trait, rows, first_missing, second_missing)
    expected_first = sum(1 for index in range(SAMPLE_COUNT) if not first_missing(index))
    expected_second = sum(1 for index in range(SAMPLE_COUNT) if not second_missing(index))

    output = run_gcta(
        gcta,
        work,
        "bivar_missing",
        ["he", "bivariate", 1, 2, "--grm", grm, "--pheno", two_trait],
    )
    sections = parse_hereg(output.with_suffix(".HEreg"))
    assert set(sections) == {"HE-CP"}, sections
    section = sections["HE-CP"]
    assert section["N_tr1"] == [float(expected_first)]
    assert section["N_tr2"] == [float(expected_second)]
    assert math.isfinite(section["Intercept_tr1"][0])
    assert math.isfinite(section["V(G)/Vp_tr1"][0])
    assert math.isfinite(section["C(G)/Vp_tr12"][0])
    assert math.isfinite(section["rG"][0])
    assert expected_first != expected_second

    swapped = run_gcta(
        gcta,
        work,
        "bivar_swapped",
        ["he", "bivariate", 2, 1, "--grm", grm, "--pheno", two_trait],
    )
    swapped_sections = parse_hereg(swapped.with_suffix(".HEreg"))
    assert swapped_sections["HE-CP"]["N_tr1"] == [float(expected_second)]
    assert swapped_sections["HE-CP"]["N_tr2"] == [float(expected_first)]
    assert math.isfinite(swapped_sections["HE-CP"]["rG"][0])

    subset_rows = [rows[index] for index in range(SAMPLE_COUNT) if index % 5 != 0]
    subset_pheno = Path(work) / "input" / "subset.phen"
    write_two_trait_phenotype(subset_pheno, subset_rows, lambda index: False, lambda index: False)
    subset = run_gcta(
        gcta,
        work,
        "bivar_subset",
        ["he", "bivariate", 1, 2, "--grm", grm, "--pheno", subset_pheno],
    )
    subset_section = parse_hereg(subset.with_suffix(".HEreg"))["HE-CP"]
    assert subset_section["N_tr1"] == [float(len(subset_rows))]
    assert subset_section["N_tr2"] == [float(len(subset_rows))]
    assert math.isfinite(subset_section["V(G)/Vp_tr1"][0])
    assert math.isfinite(subset_section["C(G)/Vp_tr12"][0])


def make_subset_grm(gcta, work, prefix, name, marker_indices):
    extract = Path(work) / "input" / f"{name}.snplist"
    extract.write_text("".join(f"rs{index}\n" for index in marker_indices), encoding="utf-8")
    return run_gcta(
        gcta,
        work,
        name,
        ["grm", "build", "--bfile", prefix, "--extract", extract],
    )


def write_mgrm(path, grms):
    Path(path).write_text("".join(f"{grm}\n" for grm in grms), encoding="utf-8")


def check_bivar_multigrm(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    rows = read_phenotype_rows(pheno)
    two_trait = Path(work) / "input" / "two.phen"
    write_two_trait_phenotype(two_trait, rows, lambda index: False, lambda index: False)
    first = make_subset_grm(gcta, work, prefix, "grm_first", range(0, 32))
    second = make_subset_grm(gcta, work, prefix, "grm_second", range(32, MARKER_COUNT))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [first, second])

    output = run_gcta(
        gcta,
        work,
        "bivar_multigrm",
        ["he", "bivariate", 1, 2, "--mgrm", mgrm, "--pheno", two_trait],
    )
    sections = parse_hereg(output.with_suffix(".HEreg"))
    names = set(sections["HE-CP"])
    for trait in (1, 2):
        assert f"V(G1)/Vp_tr{trait}" in names
        assert f"V(G2)/Vp_tr{trait}" in names
        assert f"Sum of V(G)/Vp_tr{trait}" in names
    assert "C(G1)/Vp_tr12" in names and "C(G2)/Vp_tr12" in names
    assert "Sum of C(G)/Vp_tr12" in names
    assert "rG1" in names and "rG2" in names and "Total rG" in names
    assert sections["HE-CP"]["N_tr1"] == [float(SAMPLE_COUNT)]
    assert sections["HE-CP"]["N_tr2"] == [float(SAMPLE_COUNT)]
    assert math.isfinite(sections["HE-CP"]["Total rG"][0])


def check_regression_multigrm(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    first = make_subset_grm(gcta, work, prefix, "grm_first", range(0, 32))
    second = make_subset_grm(gcta, work, prefix, "grm_second", range(32, MARKER_COUNT))
    mgrm = Path(work) / "input" / "mgrm.txt"
    write_mgrm(mgrm, [first, second])

    output = run_gcta(
        gcta,
        work,
        "regression_multigrm",
        ["he", "univariate", "--mgrm", mgrm, "--pheno", pheno],
    )
    sections = parse_hereg(output.with_suffix(".HEreg"))
    for name in ("HE-CP", "HE-SD"):
        table = sections[name]
        assert "V(G1)/Vp" in table
        assert "V(G2)/Vp" in table
        assert "Sum of V(G)/Vp" in table
        assert all(math.isfinite(value) for row in table.values() for value in row)


def check_grm_errors(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    keep = Path(work) / "input" / "subset.keep"
    keep.write_text("".join(f"{fid}\t{iid}\n" for fid, iid in ids[::2]), encoding="utf-8")
    subset = run_gcta(
        gcta,
        work,
        "subset_grm",
        ["grm", "build", "--bfile", prefix, "--keep", keep],
    )
    mgrm = Path(work) / "input" / "bad_mgrm.txt"
    write_mgrm(mgrm, [grm, subset])
    expect_error(
        gcta,
        work,
        "different_sizes",
        ["he", "univariate", "--mgrm", mgrm, "--pheno", pheno, "--out", work / "different_sizes"],
    )
    console = (work / "different_sizes.console").read_text(encoding="utf-8")
    assert "contains a different number of individuals from other GRM files." in console
    assert str(subset) in console

    blocked = work / "blocked"
    blocked.mkdir(exist_ok=True)
    (blocked / "result.HEreg").mkdir(exist_ok=True)
    expect_error(
        gcta,
        work,
        "blocked_output",
        ["he", "univariate", "--grm", grm, "--pheno", pheno, "--out", blocked / "result"],
    )
    console = (work / "blocked_output.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console


def check_bivar_errors(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    rows = read_phenotype_rows(pheno)
    missing_first = Path(work) / "input" / "first_missing.phen"
    write_two_trait_phenotype(missing_first, rows, lambda index: True, lambda index: False)
    expect_error(
        gcta,
        work,
        "first_missing",
        ["he", "bivariate", 1, 2, "--grm", grm, "--pheno", missing_first, "--out", work / "first_missing"],
    )
    console = (work / "first_missing.console").read_text(encoding="utf-8")
    assert "no non-missing phenotypes for trait 1." in console

    missing_second = Path(work) / "input" / "second_missing.phen"
    write_two_trait_phenotype(missing_second, rows, lambda index: False, lambda index: True)
    expect_error(
        gcta,
        work,
        "second_missing",
        ["he", "bivariate", 1, 2, "--grm", grm, "--pheno", missing_second, "--out", work / "second_missing"],
    )
    console = (work / "second_missing.console").read_text(encoding="utf-8")
    assert "no non-missing phenotypes for trait 2." in console


def main():
    parser = argparse.ArgumentParser(description="GCTA HE branch-coverage matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    if args.scenario == "bivar_missing":
        check_bivar(args.gcta, work)
    elif args.scenario == "bivar_multigrm":
        check_bivar_multigrm(args.gcta, work)
    elif args.scenario == "regression_multigrm":
        check_regression_multigrm(args.gcta, work)
    elif args.scenario == "grm_errors":
        check_grm_errors(args.gcta, work)
    else:
        check_bivar_errors(args.gcta, work)
    print(f"Passed HE branch matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
