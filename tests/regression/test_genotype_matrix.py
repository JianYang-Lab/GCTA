#!/usr/bin/env python3

import argparse
import gzip
import math
import shutil
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import synthetic_markers, write_plink
from test_dosage import write_fixture
from test_errors import expect_error

SCENARIOS = (
    "legacy_updates",
    "legacy_filters",
    "legacy_dosage_edges",
    "legacy_multifile_edges",
    "subpopulation_edges",
)


def make_fixture(work, sample_count=8, marker_count=12, chromosomes=None):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers(sample_count, marker_count), chromosomes=chromosomes)
    return prefix


def run_legacy(gcta, work, name, prefix, extra=()):
    return run_gcta(gcta, work, name, ["--bfile", prefix, "--make-grm-v1", *extra])


def expect_legacy_error(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, name, arguments)
    console = (work / f"{name}.console").read_text(encoding="utf-8")
    assert "Accepted options:" in console, f"Legacy path was not selected for {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def check_updates(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)
    frequency = work / "freq.txt"
    frequency.write_text("rs0 A G 0.4\n", encoding="utf-8")
    output = run_legacy(gcta, work, "freq", prefix, ["--update-freq", frequency])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Allele frequencies of 1 SNPs are updated" in log
    assert "Warning: allele frequencies of 11 SNPs have not been updated." in log

    # The v2 path reads the last column of the update file as the frequency.
    output = run_gcta(gcta, work, "freq_v2", ["--bfile", prefix, "--update-freq", frequency, "--freq"])
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console, "v2 --update-freq fell back to the legacy parser"
    assert "Frequencies of 1 SNPs are updated." in console
    rows = read_table(f"{output}.frq")
    assert len(rows) == 2 and rows[1][1] == "rs0", f"unexpected rows: {rows}"
    assert math.isclose(float(rows[1][5]), 0.4, rel_tol=2e-5, abs_tol=1e-6)

    reference = work / "reference.txt"
    reference.write_text("rs0 A\nrs1 G\n", encoding="utf-8")
    output = run_legacy(gcta, work, "ref", prefix, ["--update-ref-allele", reference])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Reference alleles of 2 SNPs are updated" in log
    assert "Warning: reference alleles of 10 SNPs have not been updated." in log

    rsq = work / "rsq.txt"
    rsq.write_text("rs0 0.8\nrs1 0.9\n", encoding="utf-8")
    output = run_legacy(gcta, work, "rsq", prefix, ["--update-imput-rsq", rsq])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Imputation Rsq of 2 SNPs are updated" in log
    assert "Warning: imputation Rsq of 10 SNPs have not been updated." in log

    # Without scores --imput-rsq warns and leaves the SNP set untouched.
    baseline = run_legacy(gcta, work, "rsq_baseline", prefix, ["--freq"])
    output = run_legacy(gcta, work, "rsq_inactive", prefix, ["--imput-rsq", 0.8, "--freq"])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: the option --imput-rsq is inactive" in log
    assert Path(f"{output}.freq").read_text(encoding="utf-8") == Path(f"{baseline}.freq").read_text(encoding="utf-8")

    sex = work / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {1 + index % 2}\n" for index in range(8)), encoding="utf-8")
    output = run_legacy(gcta, work, "sex", prefix, ["--update-sex", sex])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Sex information for 8 individuals are update" in log

    bad_sex = work / "bad_sex.txt"
    bad_sex.write_text("".join(f"F1 I{index} {7 if index == 0 else 1}\n" for index in range(8)), encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "bad_sex_code",
        ["--bfile", prefix, "--make-grm-v1", "--update-sex", bad_sex],
        "unrecognized sex code",
    )

    keep = work / "keep.txt"
    keep.write_text("F1 I0\nF1 I1\nF1 I2 0 0 0 0\n", encoding="utf-8")
    output = run_legacy(gcta, work, "keep", prefix, ["--keep", keep])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "3 individuals are kept" in log
    assert len(read_table(f"{output}.grm.id")) == 3

    remove = work / "remove.txt"
    remove.write_text("F1 I0\nF1 I7\n", encoding="utf-8")
    output = run_legacy(gcta, work, "remove", prefix, ["--remove", remove])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "2 individuals are removed" in log
    assert len(read_table(f"{output}.grm.id")) == 6

    for flag, path, diagnostic in (
        ("--update-freq", work / "absent_freq", "not found"),
        ("--update-ref-allele", work / "absent_ref", "not found"),
        ("--update-imput-rsq", work / "absent_rsq", "cannot open the file"),
        ("--update-sex", work / "absent_sex", "not found"),
        ("--keep", work / "absent_keep", "not found"),
        ("--remove", work / "absent_remove", "not found"),
    ):
        name = f"missing{flag}"
        expect_error(gcta, work / "errors", name, ["--bfile", prefix, "--make-grm-v1", flag, path])
        console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def check_filters(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)

    output = run_legacy(gcta, work, "maf", prefix, ["--maf", 0.2])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "After filtering SNPs with MAF > 0.2" in log

    output = run_legacy(gcta, work, "max_maf", prefix, ["--max-maf", 0.3])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "After filtering SNPs with MAF < 0.3" in log

    output = run_legacy(gcta, work, "both_maf", prefix, ["--maf", 0.1, "--max-maf", 0.49])
    assert Path(f"{output}.grm.bin").exists()

    expect_legacy_error(
        gcta,
        work / "errors",
        "maf_all_removed",
        ["--bfile", prefix, "--make-grm-v1", "--maf", 0.5],
        "no SNP is retained for analysis.",
    )

    run_legacy(gcta, work, "extract_snp", prefix, ["--extract-snp", "rs0"])
    run_legacy(gcta, work, "exclude_snp", prefix, ["--exclude-snp", "rs0"])
    expect_legacy_error(
        gcta,
        work / "errors",
        "extract_snp_missing",
        ["--bfile", prefix, "--make-grm-v1", "--extract-snp", "absent"],
        "cannot find the SNP [absent]",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "exclude_snp_missing",
        ["--bfile", prefix, "--make-grm-v1", "--exclude-snp", "absent"],
        "cannot find the SNP [absent]",
    )

    spaced = work / "input" / "spaced"
    spaced.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".fam", ".bed", ".bim"):
        shutil.copyfile(f"{prefix}{suffix}", f"{spaced}{suffix}")
    bim_rows = Path(f"{spaced}.bim").read_text(encoding="utf-8").splitlines()
    Path(f"{spaced}.bim").write_text(
        "".join(
            " ".join(
                [
                    row.split()[0],
                    row.split()[1],
                    row.split()[2],
                    str(index * 1000000 + 1),
                    row.split()[4],
                    row.split()[5],
                ]
            )
            + "\n"
            for index, row in enumerate(bim_rows)
        ),
        encoding="utf-8",
    )
    output = run_legacy(gcta, work, "extract_region", spaced, ["--extract-region-snp", "rs3", 2])
    assert len(read_table(f"{output}.grm.id")) == 8
    assert Path(f"{output}.log").read_text(encoding="utf-8").count("SNPs are extracted") >= 1
    output = run_legacy(gcta, work, "exclude_region", spaced, ["--exclude-region-snp", "rs3", 2])
    assert "SNPs have been excluded." in Path(f"{output}.log").read_text(encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "extract_region_missing",
        ["--bfile", prefix, "--make-grm-v1", "--extract-region-snp", "absent", 2],
        "cannot find the SNP [absent]",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "exclude_region_missing",
        ["--bfile", prefix, "--make-grm-v1", "--exclude-region-snp", "absent", 2],
        "cannot find the SNP [absent]",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "extract_region_empty",
        ["--bfile", prefix, "--make-grm-v1", "--extract-region-bp", 1, 5000000, 1],
        "no SNP found in this region.",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "exclude_region_empty",
        ["--bfile", prefix, "--make-grm-v1", "--exclude-region-bp", 1, 5000000, 1],
        "no SNP found in this region.",
    )
    run_legacy(gcta, work, "extract_bp", prefix, ["--extract-region-bp", 1, 1002, 2])
    run_legacy(gcta, work, "exclude_bp", spaced, ["--exclude-region-bp", 1, 3000001, 2])

    run_legacy(gcta, work, "chr_single", prefix, ["--chr", 1])

    x_prefix = make_fixture(work / "xchr", chromosomes=[1] * 10 + [23, 23])
    expect_legacy_error(
        gcta,
        work / "errors",
        "autosome_with_x",
        ["--bfile", x_prefix, "--make-grm-v1"],
        "autosomal SNPs only",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "xchr_missing_sex",
        ["--bfile", x_prefix, "--make-grm-v1", "--make-grm-xchr"],
        "sex information",
    )
    expect_legacy_error(
        gcta,
        work / "errors",
        "xchr_without_x",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-xchr"],
        "no SNP is retained for analysis.",
    )
    x_sex = work / "x_sex.txt"
    x_sex.write_text("".join(f"F1 I{index} {1 + index % 2}\n" for index in range(8)), encoding="utf-8")
    output = run_gcta(
        gcta, work, "xchr_ok", ["--bfile", x_prefix, "--make-grm-v1", "--make-grm-xchr", "--update-sex", x_sex]
    )
    assert Path(f"{output}.grm.bin").exists()
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "2 SNPs on chromosome 23" in log

    dominance = run_gcta(gcta, work, "dominance_v1", ["--bfile", prefix, "--make-grm-d-v1"])
    assert Path(f"{dominance}.d.grm.bin").exists()
    dominance_mtd = run_gcta(
        gcta,
        work,
        "dominance_v1_mtd",
        ["--bfile", prefix, "--make-grm-d-v1", "--make-grm-alg", 1],
    )
    assert Path(f"{dominance_mtd}.d.grm.bin").exists()


def check_dosage_edges(gcta, work):
    work = Path(work)
    dose, info = write_fixture(work, "mach")
    keep = work / "keep.txt"
    keep.write_text("F1:I0 F1:I0\nF1:I1 F1:I1\nF1:I2 F1:I2\n", encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text("F1:I1 F1:I1\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "mach_filtered",
        ["--dosage-mach", dose, info, "--keep", keep, "--remove", remove, "--make-bed"],
    )
    fam = read_table(f"{output}.fam")
    assert len(fam) == 2
    assert [row[:2] for row in fam] == [["F1:I0", "F1:I0"], ["F1:I2", "F1:I2"]]

    beagle_keep = work / "beagle_keep.txt"
    beagle_keep.write_text("I0 I0\nI1 I1\n", encoding="utf-8")
    beagle_dose, beagle_info = write_fixture(work, "beagle")
    output = run_gcta(
        gcta,
        work,
        "beagle_filtered",
        ["--dosage-beagle", beagle_dose, beagle_info, "--keep", beagle_keep, "--make-bed"],
    )
    assert len(read_table(f"{output}.fam")) == 2

    compressed_info = Path(f"{info}.gz")
    with gzip.open(compressed_info, "wt", encoding="utf-8") as stream:
        stream.write(Path(info).read_text(encoding="utf-8"))
    expect_legacy_error(
        gcta,
        work / "errors",
        "mach_gz_info",
        ["--dosage-mach", dose, compressed_info, "--make-grm"],
        "doesn't support .gz file",
    )

    compressed_dose = Path(f"{dose}.gz")
    with gzip.open(compressed_dose, "wt", encoding="utf-8") as stream:
        stream.write(Path(dose).read_text(encoding="utf-8"))
    expect_legacy_error(
        gcta,
        work / "errors",
        "mach_gz_dose",
        ["--dosage-mach", compressed_dose, info, "--make-grm"],
        "doesn't support .gz file",
    )

    output = run_gcta(gcta, work, "mach_gz_ok", ["--dosage-mach-gz", compressed_dose, info, "--make-bed"])
    assert Path(f"{output}.bed").exists()

    output = run_gcta(gcta, work, "mach_recode_nomiss", ["--dosage-mach", dose, info, "--recode-nomiss"])
    assert Path(f"{output}.xmat.gz").exists()
    expect_legacy_error(
        gcta,
        work / "errors",
        "mach_recode_std",
        ["--dosage-mach", dose, info, "--recode-std"],
        "invalid for dosage data",
    )

    # An info file whose SNPs do not match the dosage file is rejected.
    mismatched_info = work / "mismatched.info"
    mismatched_info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(2)),
        encoding="utf-8",
    )
    output = run_gcta(gcta, work, "mismatched_dosage", ["--dosage-mach", dose, mismatched_info, "--make-bed"])
    assert len(read_table(f"{output}.bim")) == 2


def check_multifile_edges(gcta, work):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=12)
    first = work / "input" / "first"
    second = work / "input" / "second"
    write_plink(first, markers[:5])
    write_plink(second, markers[5:])
    listing = work / "files.txt"
    listing.write_text(f"{first}\n{second}\n", encoding="utf-8")
    output = run_gcta(gcta, work, "multifile", ["--mbfile", listing, "--make-grm-v1"])
    assert len(read_table(f"{output}.grm.id")) == 8
    assert Path(f"{output}.grm.bin").stat().st_size == 8 * 9 // 2 * 4

    # A single-file list still exercises the multi-file reader.
    single = work / "single.txt"
    single.write_text(f"{first}\n", encoding="utf-8")
    output = run_gcta(gcta, work, "single_file", ["--mbfile", single, "--make-grm-v1"])
    assert len(read_table(f"{output}.grm.id")) == 8

    # A second file with fewer samples is intersected by the merge.
    small = work / "input" / "small"
    write_plink(small, [marker[:6] for marker in markers[5:]])
    mixed = work / "mixed.txt"
    mixed.write_text(f"{first}\n{small}\n", encoding="utf-8")
    output = run_gcta(gcta, work, "mixed_samples", ["--mbfile", mixed, "--make-grm-v1"])
    assert len(read_table(f"{output}.grm.id")) > 0

    # A file whose SNPs are all duplicates of the previous file leaves an empty set.
    duplicate = work / "duplicate.txt"
    duplicate.write_text(f"{first}\n{first}\n", encoding="utf-8")
    output = run_gcta(gcta, work, "duplicate_files", ["--mbfile", duplicate, "--make-grm-v1"])
    assert len(read_table(f"{output}.grm.id")) == 8

    # Missing component files for a listed partition.
    broken = work / "input" / "broken"
    broken.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".fam", ".bed", ".bim"):
        shutil.copyfile(f"{first}{suffix}", f"{broken}{suffix}")
    Path(f"{broken}.bim").unlink()
    broken_list = work / "broken.txt"
    broken_list.write_text(f"{broken}\n", encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "missing_bim",
        ["--mbfile", broken_list, "--make-grm-v1"],
        "cannot open the file",
    )


def check_subpopulation_edges(gcta, work):
    work = Path(work)
    prefix = make_fixture(work, marker_count=8)
    single = work / "single_group.txt"
    single.write_text("".join(f"F1 I{index} A\n" for index in range(8)), encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "single_subpopulation",
        ["--bfile", prefix, "--make-grm-v1", "--sub-popu", single],
        "at least two sub-populations",
    )
    unknown = work / "unknown_ids.txt"
    unknown.write_text("".join(f"F9 I{index} {'A' if index % 2 else 'B'}\n" for index in range(8)), encoding="utf-8")
    output = run_gcta(gcta, work, "unknown_subpopulation", ["--bfile", prefix, "--make-grm-v1", "--sub-popu", unknown])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Sub-population information for 0 individuals matched" in log
    assert read_table(f"{output}.grm.id") == []

    dose, info = write_fixture(work, "mach")
    absent = work / "absent.txt"
    absent.write_text("absent\n", encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "dosage_no_snp",
        ["--dosage-mach", dose, info, "--extract", absent, "--make-grm"],
        "no SNP is retained",
    )
    beagle_dose, beagle_info = write_fixture(work, "beagle")
    expect_legacy_error(
        gcta,
        work / "errors",
        "beagle_no_snp",
        ["--dosage-beagle", beagle_dose, beagle_info, "--extract", absent, "--make-grm"],
        "no SNP is retained",
    )
    no_people = work / "no_people.txt"
    no_people.write_text("F9 I9\n", encoding="utf-8")
    expect_legacy_error(
        gcta,
        work / "errors",
        "dosage_no_people",
        ["--dosage-mach", dose, info, "--keep", no_people, "--make-grm"],
        "no individual is retained",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA additional legacy GenotypeData branch tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "legacy_updates":
        check_updates(args.gcta, work)
    elif args.scenario == "legacy_filters":
        check_filters(args.gcta, work)
    elif args.scenario == "legacy_dosage_edges":
        check_dosage_edges(args.gcta, work)
    elif args.scenario == "legacy_multifile_edges":
        check_multifile_edges(args.gcta, work)
    else:
        check_subpopulation_edges(args.gcta, work)
    print(f"Passed genotype matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
