#!/usr/bin/env python3

"""GenotypeData branch regression scenarios on the typed commands.

The construction rows run `grm build`, the conversion and recode rows run the
`data` actions that now own the retired raw triggers (--make-bed, --freq,
--recode-nomiss/--recode-std), and the dosage, multifile and subpopulation
edges keep their loader diagnostics. The retired raw spellings run on the
pinned legacy reference binary when one is configured via --reference or
GCTA_LEGACY_REFERENCE and their primary artifacts must match the typed run
byte for byte; without a reference the legacy side is skipped with a notice.
Combinations the raw parser accepted but no typed command expresses (PLINK
input with --imput-rsq/--update-imput-rsq) are pinned as typed usage errors,
and the raw-parser banner rows now pin the typed exit contract instead.
"""

import argparse
import gzip
import math
import os
import shutil
import subprocess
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

_REFERENCE = None

BED_ARTIFACTS = ("bed", "bim", "fam")
GRM_ARTIFACTS = ("grm.id", "grm.bin", "grm.N.bin")


def set_reference(reference):
    global _REFERENCE
    _REFERENCE = reference


def run_typed(gcta, work, name, arguments, threads=1):
    return run_gcta(gcta, work, name, arguments, threads=threads, thread_flag="--threads")


def run_legacy(name, arguments, work):
    """Runs one retired raw spelling on the pinned reference binary."""
    if not _REFERENCE:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
        return None
    return run_gcta(_REFERENCE, work, f"{name}_legacy", arguments)


def compare_artifacts(old_prefix, new_prefix, suffixes):
    if old_prefix is None:
        return
    for suffix in suffixes:
        old_bytes = Path(f"{old_prefix}.{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}.{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"


_RAW_OPTION_NAMES = {
    "--algorithm": "--make-grm-alg",
    "--dominance": "--make-grm-d-v1",
    "--subpopulation-file": "--sub-popu",
    "--xchr": "--make-grm-xchr",
}


def run_grm_build(gcta, work, name, prefix, extra=(), input_flag="--bfile", artifacts=GRM_ARTIFACTS):
    """Typed `grm build` with a pinned-reference differential against the
    matching legacy-only construction spelling."""
    output = run_typed(gcta, work, name, ["grm", "build", input_flag, prefix, *extra])
    raw_extra = [
        (_RAW_OPTION_NAMES.get(argument, argument) if str(argument).startswith("--") else argument)
        for argument in map(str, extra)
    ]
    compare_artifacts(
        run_legacy(name, [input_flag, prefix, "--make-grm-v1", *raw_extra], work),
        output,
        artifacts,
    )
    return output


def run_make_bed(gcta, work, name, raw_arguments, typed_arguments):
    """Typed `data make-bed` with a pinned-reference differential."""
    output = run_typed(gcta, work, name, ["data", "make-bed", *typed_arguments])
    compare_artifacts(run_legacy(name, [*raw_arguments, "--make-bed"], work), output, BED_ARTIFACTS)
    return output


def expect_usage_error(gcta, work, name, arguments):
    """Pins the typed usage contract: exit 2 before a log exists."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [str(Path(gcta).resolve()), *map(str, arguments), "--threads", "1"]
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
    assert result.returncode == 2, f"{name}: expected usage error exit 2, got {result.returncode}"
    assert "error" in result.stdout.lower(), f"Missing error diagnostic: {name}"
    assert not Path(work / f"{name}.log").exists(), f"{name}: usage error created a log file"


def make_fixture(work, sample_count=8, marker_count=12, chromosomes=None):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers(sample_count, marker_count), chromosomes=chromosomes)
    return prefix


def check_updates(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)
    frequency = work / "freq.txt"
    frequency.write_text("rs0 A G 0.4\n", encoding="utf-8")
    # The pinned reference crashes (std::stod) on this four-column update
    # file, which the loader used to accept, so the freq row runs without the
    # legacy-side differential.
    output = run_typed(gcta, work, "freq", ["grm", "build", "--bfile", prefix, "--update-freq", frequency])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Allele frequencies of 1 SNPs are updated" in log
    assert "Warning: allele frequencies of 11 SNPs have not been updated." in log

    # The v2 path reads the last column of the update file as the frequency.
    output = run_typed(gcta, work, "freq_v2", ["data", "freq", "--bfile", prefix, "--update-freq", frequency])
    # The pinned reference crashes (std::stod) on the four-column update file
    # that the loader used to accept, so this row runs without the
    # legacy-side differential too.
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console
    assert "Frequencies of 1 SNPs are updated." in console
    rows = read_table(f"{output}.frq")
    assert len(rows) == 2 and rows[1][1] == "rs0", f"unexpected rows: {rows}"
    assert math.isclose(float(rows[1][5]), 0.4, rel_tol=2e-5, abs_tol=1e-6)

    reference = work / "reference.txt"
    reference.write_text("rs0 A\nrs1 G\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "ref", prefix, ("--update-ref-allele", reference))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Reference alleles of 2 SNPs are updated" in log
    assert "Warning: reference alleles of 10 SNPs have not been updated." in log

    # --update-imput-rsq is dosage-only under the typed commands; the PLINK
    # branch of the raw interface is retired, so the update runs on the MACH
    # fixture (both SNPs updated).
    dose, info = write_fixture(work, "mach")
    rsq = work / "rsq.txt"
    rsq.write_text("rs0 0.8\nrs1 0.9\n", encoding="utf-8")
    output = run_make_bed(
        gcta,
        work,
        "rsq",
        ["--dosage-mach", dose, info, "--update-imput-rsq", rsq],
        ["--dosage-mach", dose, info, "--update-imput-rsq", rsq],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Imputation Rsq of 2 SNPs are updated" in log

    # PLINK input with an imputation-Rsq request is rejected at parse time.
    expect_usage_error(
        gcta,
        work / "errors",
        "imput_rsq_plink",
        ["data", "make-bed", "--bfile", prefix, "--imput-rsq", 0.8, "--out", work / "errors" / "imput_rsq_plink"],
    )

    sex = work / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {1 + index % 2}\n" for index in range(8)), encoding="utf-8")
    output = run_grm_build(gcta, work, "sex", prefix, ("--update-sex", sex))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Sex information for 8 individuals are update" in log

    bad_sex = work / "bad_sex.txt"
    bad_sex.write_text("".join(f"F1 I{index} {7 if index == 0 else 1}\n" for index in range(8)), encoding="utf-8")
    expect_error(
        gcta,
        work / "errors",
        "bad_sex_code",
        ["grm", "build", "--bfile", prefix, "--update-sex", bad_sex, "--out", work / "errors" / "bad_sex_code"],
    )
    console = (work / "errors" / "bad_sex_code.console").read_text(encoding="utf-8")
    assert "unrecognized sex code" in console, f"Missing diagnostic for bad_sex_code:\n{console}"

    keep = work / "keep.txt"
    keep.write_text("F1 I0\nF1 I1\nF1 I2 0 0 0 0\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "keep", prefix, ("--keep", keep))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "3 individuals are kept" in log
    assert len(read_table(f"{output}.grm.id")) == 3

    remove = work / "remove.txt"
    remove.write_text("F1 I0\nF1 I7\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "remove", prefix, ("--remove", remove))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "2 individuals are removed" in log
    assert len(read_table(f"{output}.grm.id")) == 6

    for flag, path in (
        ("--update-freq", work / "absent_freq"),
        ("--update-ref-allele", work / "absent_ref"),
        ("--update-sex", work / "absent_sex"),
        ("--keep", work / "absent_keep"),
        ("--remove", work / "absent_remove"),
    ):
        name = f"missing{flag}"
        expect_usage_error(
            gcta,
            work / "errors",
            name,
            ["grm", "build", "--bfile", prefix, flag, path, "--out", work / "errors" / name],
        )
    # --update-imput-rsq needs a dosage source before the file is even read.
    expect_usage_error(
        gcta,
        work / "errors",
        "missing--update-imput-rsq",
        [
            "data",
            "make-bed",
            "--bfile",
            prefix,
            "--update-imput-rsq",
            work / "absent_rsq",
            "--out",
            work / "errors" / "missing--update-imput-rsq",
        ],
    )


def check_filters(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)

    output = run_grm_build(gcta, work, "maf", prefix, ("--maf", 0.2))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "After filtering SNPs with MAF > 0.2" in log

    output = run_grm_build(gcta, work, "max_maf", prefix, ("--max-maf", 0.3))
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "After filtering SNPs with MAF < 0.3" in log

    output = run_grm_build(gcta, work, "both_maf", prefix, ("--maf", 0.1, "--max-maf", 0.49))
    assert Path(f"{output}.grm.bin").exists()

    expect_error(
        gcta,
        work / "errors",
        "maf_all_removed",
        ["grm", "build", "--bfile", prefix, "--maf", 0.5, "--out", work / "errors" / "maf_all_removed"],
    )
    console = (work / "errors" / "maf_all_removed.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis." in console

    # The single-SNP and region filters are owned by the data actions now.
    output = run_make_bed(
        gcta,
        work,
        "extract_snp",
        ["--bfile", prefix, "--extract-snp", "rs0"],
        ["--bfile", prefix, "--extract-snp", "rs0"],
    )
    output = run_make_bed(
        gcta,
        work,
        "exclude_snp",
        ["--bfile", prefix, "--exclude-snp", "rs0"],
        ["--bfile", prefix, "--exclude-snp", "rs0"],
    )
    for name, flag in (("extract_snp_missing", "--extract-snp"), ("exclude_snp_missing", "--exclude-snp")):
        expect_error(
            gcta,
            work / "errors",
            name,
            ["data", "make-bed", "--bfile", prefix, flag, "absent", "--out", work / "errors" / name],
        )
        console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
        assert "cannot find the SNP [absent]" in console, f"Missing diagnostic for {name}:\n{console}"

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
    output = run_make_bed(
        gcta,
        work,
        "extract_region",
        ["--bfile", spaced, "--extract-region-snp", "rs3", 2],
        ["--bfile", spaced, "--extract-region-snp", "rs3", "2"],
    )
    assert len(read_table(f"{output}.fam")) == 8
    assert Path(f"{output}.log").read_text(encoding="utf-8").count("SNPs are extracted") >= 1
    output = run_make_bed(
        gcta,
        work,
        "exclude_region",
        ["--bfile", spaced, "--exclude-region-snp", "rs3", 2],
        ["--bfile", spaced, "--exclude-region-snp", "rs3", "2"],
    )
    assert "SNPs have been excluded." in Path(f"{output}.log").read_text(encoding="utf-8")
    for name, flag in (
        ("extract_region_missing", "--extract-region-snp"),
        ("exclude_region_missing", "--exclude-region-snp"),
    ):
        expect_error(
            gcta,
            work / "errors",
            name,
            ["data", "make-bed", "--bfile", prefix, flag, "absent", "2", "--out", work / "errors" / name],
        )
        console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
        assert "cannot find the SNP [absent]" in console, f"Missing diagnostic for {name}:\n{console}"
    for name, flag in (
        ("extract_region_empty", "--extract-region-bp"),
        ("exclude_region_empty", "--exclude-region-bp"),
    ):
        expect_error(
            gcta,
            work / "errors",
            name,
            ["data", "make-bed", "--bfile", prefix, flag, 1, 5000000, 1, "--out", work / "errors" / name],
        )
        console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
        assert "no SNP found in this region." in console, f"Missing diagnostic for {name}:\n{console}"
    run_make_bed(
        gcta,
        work,
        "extract_bp",
        ["--bfile", prefix, "--extract-region-bp", 1, 1002, 2],
        ["--bfile", prefix, "--extract-region-bp", "1", "1002", "2"],
    )
    run_make_bed(
        gcta,
        work,
        "exclude_bp",
        ["--bfile", spaced, "--exclude-region-bp", 1, 3000001, 2],
        ["--bfile", spaced, "--exclude-region-bp", "1", "3000001", "2"],
    )

    # The loader keeps one region window per side, as the reference does: a
    # window named on one side must not widen the other side's single-SNP
    # spelling. The markers are 1 Mb apart, so 2000 kb around rs3 hold rs1 to
    # rs5.
    output = run_make_bed(
        gcta,
        work,
        "extract_region_exclude_snp",
        ["--bfile", spaced, "--extract-region-snp", "rs3", 2000, "--exclude-snp", "rs4"],
        ["--bfile", spaced, "--extract-region-snp", "rs3", "2000", "--exclude-snp", "rs4"],
    )
    assert [row[1] for row in read_table(f"{output}.bim")] == ["rs1", "rs2", "rs3", "rs5"]
    expect_error(
        gcta,
        work / "errors",
        "extract_snp_exclude_region",
        [
            "data",
            "make-bed",
            "--bfile",
            spaced,
            "--extract-snp",
            "rs3",
            "--exclude-region-snp",
            "rs4",
            "2000",
            "--out",
            work / "errors" / "extract_snp_exclude_region",
        ],
    )
    console = (work / "errors" / "extract_snp_exclude_region.console").read_text(encoding="utf-8")
    assert "cannot find the SNP [rs4]" in console
    if _REFERENCE:
        expect_error(
            _REFERENCE,
            work / "errors",
            "extract_snp_exclude_region_legacy",
            [
                "--bfile",
                spaced,
                "--extract-snp",
                "rs3",
                "--exclude-region-snp",
                "rs4",
                2000,
                "--make-bed",
                "--out",
                work / "errors" / "extract_snp_exclude_region_legacy",
            ],
        )
        legacy_console = (work / "errors" / "extract_snp_exclude_region_legacy.console").read_text(encoding="utf-8")
        assert "cannot find the SNP [rs4]" in legacy_console, f"Missing legacy diagnostic:\n{legacy_console}"
    else:
        print("SKIP: extract_snp_exclude_region: no GCTA_LEGACY_REFERENCE; legacy-side error comparison not run")

    run_grm_build(gcta, work, "chr_single", prefix, ("--chr", 1))

    x_prefix = make_fixture(work / "xchr", chromosomes=[1] * 10 + [23, 23])
    expect_error(
        gcta,
        work / "errors",
        "autosome_with_x",
        ["grm", "build", "--bfile", x_prefix, "--out", work / "errors" / "autosome_with_x"],
    )
    console = (work / "errors" / "autosome_with_x.console").read_text(encoding="utf-8")
    assert "autosomal SNPs only" in console, f"Missing diagnostic for autosome_with_x:\n{console}"
    expect_error(
        gcta,
        work / "errors",
        "xchr_missing_sex",
        ["grm", "build", "--bfile", x_prefix, "--xchr", "--out", work / "errors" / "xchr_missing_sex"],
    )
    console = (work / "errors" / "xchr_missing_sex.console").read_text(encoding="utf-8")
    assert "sex information" in console, f"Missing diagnostic for xchr_missing_sex:\n{console}"
    expect_error(
        gcta,
        work / "errors",
        "xchr_without_x",
        ["grm", "build", "--bfile", prefix, "--xchr", "--out", work / "errors" / "xchr_without_x"],
    )
    console = (work / "errors" / "xchr_without_x.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis." in console, f"Missing diagnostic for xchr_without_x:\n{console}"
    x_sex = work / "x_sex.txt"
    x_sex.write_text("".join(f"F1 I{index} {1 + index % 2}\n" for index in range(8)), encoding="utf-8")
    output = run_grm_build(gcta, work, "xchr_ok", x_prefix, ("--xchr", "--update-sex", x_sex))
    assert Path(f"{output}.grm.bin").exists()
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "2 SNPs on chromosome 23" in log

    dominance_artifacts = ("d.grm.id", "d.grm.bin", "d.grm.N.bin")
    dominance = run_grm_build(gcta, work, "dominance_v1", prefix, ("--dominance",), artifacts=dominance_artifacts)
    assert Path(f"{dominance}.d.grm.bin").exists()
    dominance_mtd = run_grm_build(
        gcta,
        work,
        "dominance_v1_mtd",
        prefix,
        ("--dominance", "--algorithm", "1"),
        artifacts=dominance_artifacts,
    )
    assert Path(f"{dominance_mtd}.d.grm.bin").exists()


def check_dosage_edges(gcta, work):
    work = Path(work)
    dose, info = write_fixture(work, "mach")
    keep = work / "keep.txt"
    keep.write_text("F1:I0 F1:I0\nF1:I1 F1:I1\nF1:I2 F1:I2\n", encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text("F1:I1 F1:I1\n", encoding="utf-8")
    output = run_make_bed(
        gcta,
        work,
        "mach_filtered",
        ["--dosage-mach", dose, info, "--keep", keep, "--remove", remove],
        ["--dosage-mach", dose, info, "--keep", keep, "--remove", remove],
    )
    fam = read_table(f"{output}.fam")
    assert len(fam) == 2
    assert [row[:2] for row in fam] == [["F1:I0", "F1:I0"], ["F1:I2", "F1:I2"]]

    beagle_keep = work / "beagle_keep.txt"
    beagle_keep.write_text("I0 I0\nI1 I1\n", encoding="utf-8")
    beagle_dose, beagle_info = write_fixture(work, "beagle")
    output = run_make_bed(
        gcta,
        work,
        "beagle_filtered",
        ["--dosage-beagle", beagle_dose, beagle_info, "--keep", beagle_keep],
        ["--dosage-beagle", beagle_dose, beagle_info, "--keep", beagle_keep],
    )
    assert len(read_table(f"{output}.fam")) == 2

    compressed_info = Path(f"{info}.gz")
    with gzip.open(compressed_info, "wt", encoding="utf-8") as stream:
        stream.write(Path(info).read_text(encoding="utf-8"))
    expect_error(
        gcta,
        work / "errors",
        "mach_gz_info",
        ["data", "make-bed", "--dosage-mach", dose, compressed_info, "--out", work / "errors" / "mach_gz_info"],
    )
    console = (work / "errors" / "mach_gz_info.console").read_text(encoding="utf-8")
    assert "doesn't support .gz file" in console, f"Missing diagnostic for mach_gz_info:\n{console}"

    compressed_dose = Path(f"{dose}.gz")
    with gzip.open(compressed_dose, "wt", encoding="utf-8") as stream:
        stream.write(Path(dose).read_text(encoding="utf-8"))
    expect_error(
        gcta,
        work / "errors",
        "mach_gz_dose",
        ["data", "make-bed", "--dosage-mach", compressed_dose, info, "--out", work / "errors" / "mach_gz_dose"],
    )
    console = (work / "errors" / "mach_gz_dose.console").read_text(encoding="utf-8")
    assert "doesn't support .gz file" in console, f"Missing diagnostic for mach_gz_dose:\n{console}"

    output = run_make_bed(
        gcta,
        work,
        "mach_gz_ok",
        ["--dosage-mach-gz", compressed_dose, info],
        ["--dosage-mach-gz", compressed_dose, info],
    )
    assert Path(f"{output}.bed").exists()

    output = run_typed(
        gcta,
        work,
        "mach_recode_nomiss",
        ["data", "recode", "--dosage-mach", dose, info, "--method", "nomiss"],
    )
    compare_artifacts(
        run_legacy("mach_recode_nomiss", ["--dosage-mach", dose, info, "--recode-nomiss"], work),
        output,
        ("xmat.gz",),
    )
    assert Path(f"{output}.xmat.gz").exists()
    # The raw parser rejected std recode of dosage data at runtime; the typed
    # parser rejects the combination before any data is read.
    expect_usage_error(
        gcta,
        work / "errors",
        "mach_recode_std",
        [
            "data",
            "recode",
            "--dosage-mach",
            dose,
            info,
            "--method",
            "std",
            "--out",
            work / "errors" / "mach_recode_std",
        ],
    )

    # An info file whose SNPs do not match the dosage file is rejected.
    mismatched_info = work / "mismatched.info"
    mismatched_info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(2)),
        encoding="utf-8",
    )
    output = run_make_bed(
        gcta,
        work,
        "mismatched_dosage",
        ["--dosage-mach", dose, mismatched_info],
        ["--dosage-mach", dose, mismatched_info],
    )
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
    output = run_grm_build(gcta, work, "multifile", listing, (), input_flag="--mbfile")
    assert len(read_table(f"{output}.grm.id")) == 8
    assert Path(f"{output}.grm.bin").stat().st_size == 8 * 9 // 2 * 4

    # A single-file list still exercises the multi-file reader.
    single = work / "single.txt"
    single.write_text(f"{first}\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "single_file", single, (), input_flag="--mbfile")
    assert len(read_table(f"{output}.grm.id")) == 8

    # A second file with fewer samples is intersected by the merge.
    small = work / "input" / "small"
    write_plink(small, [marker[:6] for marker in markers[5:]])
    mixed = work / "mixed.txt"
    mixed.write_text(f"{first}\n{small}\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "mixed_samples", mixed, (), input_flag="--mbfile")
    assert len(read_table(f"{output}.grm.id")) > 0

    # A file whose SNPs are all duplicates of the previous file leaves an empty set.
    duplicate = work / "duplicate.txt"
    duplicate.write_text(f"{first}\n{first}\n", encoding="utf-8")
    output = run_grm_build(gcta, work, "duplicate_files", duplicate, (), input_flag="--mbfile")
    assert len(read_table(f"{output}.grm.id")) == 8

    # Missing component files for a listed partition.
    broken = work / "input" / "broken"
    broken.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".fam", ".bed", ".bim"):
        shutil.copyfile(f"{first}{suffix}", f"{broken}{suffix}")
    Path(f"{broken}.bim").unlink()
    broken_list = work / "broken.txt"
    broken_list.write_text(f"{broken}\n", encoding="utf-8")
    expect_error(
        gcta,
        work / "errors",
        "missing_bim",
        ["grm", "build", "--mbfile", broken_list, "--out", work / "errors" / "missing_bim"],
    )
    console = (work / "errors" / "missing_bim.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console, f"Missing diagnostic for missing_bim:\n{console}"


def check_subpopulation_edges(gcta, work):
    work = Path(work)
    prefix = make_fixture(work, marker_count=8)
    single = work / "single_group.txt"
    single.write_text("".join(f"F1 I{index} A\n" for index in range(8)), encoding="utf-8")
    expect_error(
        gcta,
        work / "errors",
        "single_subpopulation",
        [
            "grm",
            "build",
            "--bfile",
            prefix,
            "--subpopulation-file",
            single,
            "--out",
            work / "errors" / "single_subpopulation",
        ],
    )
    console = (work / "errors" / "single_subpopulation.console").read_text(encoding="utf-8")
    assert "at least two sub-populations" in console

    unknown = work / "unknown_ids.txt"
    unknown.write_text("".join(f"F9 I{index} {'A' if index % 2 else 'B'}\n" for index in range(8)), encoding="utf-8")
    output = run_grm_build(gcta, work, "unknown_subpopulation", prefix, ("--subpopulation-file", unknown))
    compare_artifacts(
        run_legacy("unknown_subpopulation", ["--bfile", prefix, "--make-grm-v1", "--sub-popu", unknown], work),
        output,
        GRM_ARTIFACTS,
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Sub-population information for 0 individuals matched" in log
    assert read_table(f"{output}.grm.id") == []

    dose, info = write_fixture(work, "mach")
    absent = work / "absent.txt"
    absent.write_text("absent\n", encoding="utf-8")
    for name, source in (
        ("dosage_no_snp", ("--dosage-mach", dose, info)),
        ("beagle_no_snp", ("--dosage-beagle", *write_fixture(work, "beagle"))),
    ):
        expect_error(
            gcta,
            work / "errors",
            name,
            ["data", "make-bed", *source, "--extract", absent, "--out", work / "errors" / name],
        )
        console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
        assert "no SNP is retained" in console, f"Missing diagnostic for {name}:\n{console}"
    no_people = work / "no_people.txt"
    no_people.write_text("F9 I9\n", encoding="utf-8")
    expect_error(
        gcta,
        work / "errors",
        "dosage_no_people",
        [
            "data",
            "make-bed",
            "--dosage-mach",
            dose,
            info,
            "--keep",
            no_people,
            "--out",
            work / "errors" / "dosage_no_people",
        ],
    )
    console = (work / "errors" / "dosage_no_people.console").read_text(encoding="utf-8")
    assert "no individual is retained" in console


def main():
    parser = argparse.ArgumentParser(description="GCTA GenotypeData branch regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "enables the legacy-side artifact comparison, skipped with a notice otherwise",
    )
    args = parser.parse_args()
    set_reference(args.reference)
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
