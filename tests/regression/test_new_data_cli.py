#!/usr/bin/env python3

"""Differential tests for the migration-period `next data` command tree.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta64 next data ...` invocation of the same analysis and compares the
primary artifacts byte for byte, gzip outputs included. Logs and console
output are not compared, but key pairs additionally assert that the new run
routed to the expected legacy or v2 output writer. The errors scenario pins
the parse contract: help exits 0, usage errors exit 2 without creating a log
file, and runtime analysis failures keep exit 1.

Routing notes pinned by the artifact matrix: `make-bed` uses the v2 streaming
writer for bfile/mbfile inputs unless a legacy region option or a dosage
input is present, `freq`/`freq-x`/`recode-transposed`/`sum-geno-x` always use
the v2 streaming writers, and `freq-v1`/`recode`/`raw-illumina` always use
the legacy writers. The v2-only metadata options (--bim/--fam/--pheno/
--mpheno) are accepted by the streaming actions only; the legacy actions
freq-v1 and recode do not register them.
"""

import argparse
import gzip
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink
from test_dosage import write_fixture as write_dosage_fixture
from test_freqx import make_fixture as make_x_fixture
from test_new_cojo_cli import run_next
from test_raw import make_fixture as make_raw_fixture

SCENARIOS = (
    "artifacts",
    "errors",
)

ACTIONS = (
    "make-bed",
    "freq",
    "freq-v1",
    "freq-x",
    "sum-geno-x",
    "recode",
    "recode-transposed",
    "raw-illumina",
)

PLINK_ARTIFACTS = (".bed", ".bim", ".fam")
FREQ_ARTIFACTS = (".frq",)
FREQ_V1_ARTIFACTS = (".freq",)
SUM_ARTIFACTS = (".sum",)
XMAT_GZ_ARTIFACTS = (".xmat.gz",)
XMAT_ARTIFACTS = (".xmat",)
ILLUMINA_ARTIFACTS = (".ped", ".map")

# Ten markers over eight samples with spread allele frequencies and missing
# calls, so --maf/--max-maf/--geno and the phenotype updates visibly change
# the outputs instead of passing through as no-ops.
DATA_MARKERS = [
    [0, 1, 2, 0, 1, 2, 0, 1],
    [0, 0, 1, 1, 2, 2, None, 1],
    [2, 2, 2, 2, 1, 0, 0, None],
    [1, 1, 1, 1, 1, 1, 1, 1],
    [0, 0, 0, 0, 2, 2, 2, 2],
    [2, 0, 1, 2, 0, 1, None, 2],
    [1, None, None, 1, 2, 0, 1, 2],
    [0, 0, 0, 0, 0, 0, 0, 0],
    [2, 2, 2, 2, 2, 2, 2, 2],
    [0, 2, 1, None, 2, 0, 1, 0],
]


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, new_writer_line=None):
    old_prefix = run_gcta(gcta, work, f"{name}_legacy", old_arguments, threads=threads)
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["next", "data", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    for suffix in suffixes:
        old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
    if new_writer_line is not None:
        console = (work / f"{name}_next.console").read_text(encoding="utf-8")
        assert new_writer_line in console, f"{name}: next run missed the writer line {new_writer_line!r}:\n{console}"
    print(f"Passed next data equivalence: {name}")


def assert_outputs_differ(work, first_name, second_name, suffix):
    first_bytes = (Path(work) / f"{first_name}{suffix}").read_bytes()
    second_bytes = (Path(work) / f"{second_name}{suffix}").read_bytes()
    assert first_bytes != second_bytes, f"Expected different {suffix} between {first_name} and {second_name}"


def write_data_fixture(work):
    prefix = Path(work) / "input" / "data"
    write_plink(prefix, DATA_MARKERS)
    return prefix


def write_region_fixture(work):
    # Three chromosomes so that --chr ranges and the legacy region options
    # visibly select a subset of the markers.
    prefix = Path(work) / "input" / "region"
    write_plink(prefix, synthetic_markers(8, 8), chromosomes=[1, 1, 1, 2, 2, 2, 3, 3])
    return prefix


def write_mbfile(work, markers):
    input_dir = Path(work) / "input"
    prefixes = []
    for part, part_markers in enumerate((markers[:5], markers[5:])):
        prefix = input_dir / f"part_{part}"
        write_plink(prefix, part_markers)
        prefixes.append(prefix)
    file_list = input_dir / "bfiles.txt"
    file_list.write_text("".join(f"{prefix.resolve()}\n" for prefix in prefixes), encoding="utf-8")
    return file_list


def write_annotation_files(work, prefix):
    # Alternative single-component overrides of --bfile: the .bim shifts the
    # marker positions and the .fam rewrites the sexes, so both overrides are
    # visible in the artifacts.
    input_dir = Path(work) / "input"
    alt_bim = input_dir / "alt.bim"
    alt_bim.write_text(
        "".join(
            f"{fields[0]} {fields[1]} 0.5 {5000 + int(fields[3])} {fields[4]} {fields[5]}\n"
            for fields in (line.split() for line in prefix.with_suffix(".bim").read_text(encoding="utf-8").splitlines())
        ),
        encoding="utf-8",
    )
    alt_fam = input_dir / "alt.fam"
    alt_fam.write_text(
        "".join(
            f"{fields[0]} {fields[1]} 0 0 {2 - index % 2} {0.25 * index}\n"
            for index, fields in enumerate(
                line.split() for line in prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
            )
        ),
        encoding="utf-8",
    )
    return alt_bim, alt_fam


def write_pheno_files(work):
    # Two phenotype columns per row: --mpheno 2 selects the second one.
    input_dir = Path(work) / "input"
    full = input_dir / "pheno.txt"
    full.write_text("".join(f"F1 I{index} {0.1 * index} {1.0 - 0.2 * index}\n" for index in range(8)), encoding="utf-8")
    partial = input_dir / "pheno_partial.txt"
    partial.write_text(
        "".join(f"F1 I{index} {0.5 * index} {-0.3 * index}\n" for index in (0, 2, 4, 6)), encoding="utf-8"
    )
    return full, partial


def write_sample_lists(work):
    input_dir = Path(work) / "input"
    keep = input_dir / "keep.txt"
    keep.write_text("F1 I0\nF1 I2\nF1 I4\n", encoding="utf-8")
    remove = input_dir / "remove.txt"
    remove.write_text("F1 I7\n", encoding="utf-8")
    extract = input_dir / "extract.txt"
    extract.write_text("rs0\nrs2\nrs4\n", encoding="utf-8")
    exclude = input_dir / "exclude.txt"
    exclude.write_text("rs1\nrs3\n", encoding="utf-8")
    sex = input_dir / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {sex}\n" for index, sex in ((0, 1), (2, 2), (4, 1), (6, 2))), encoding="utf-8")
    ref = input_dir / "ref.txt"
    ref.write_text("rs0 G\nrs2 G\n", encoding="utf-8")
    freq = input_dir / "freq.txt"
    freq.write_text("rs0 A 0.25\nrs1 G 0.4\n", encoding="utf-8")
    return keep, remove, extract, exclude, sex, ref, freq


def write_dosage_fixtures(work):
    directory = Path(work) / "input" / "dosage"
    mach_dose, mach_info = write_dosage_fixture(directory, "mach")
    beagle_dose, beagle_info = write_dosage_fixture(directory, "beagle")
    gz_dose = directory / "mach.dose.gz"
    with gzip.open(gz_dose, "wt", encoding="utf-8") as stream:
        stream.write(Path(mach_dose).read_text(encoding="utf-8"))
    info_lines = Path(mach_info).read_text(encoding="utf-8").splitlines()
    fields = info_lines[1].split()
    fields[-1] = "0.2"
    info_lines[1] = " ".join(fields)
    low_info = directory / "lowrsq.info"
    low_info.write_text("\n".join(info_lines) + "\n", encoding="utf-8")
    rsq_update = directory / "rsq_update.txt"
    rsq_update.write_text("rs0 0.3\nrs1 0.95\nrs2 0.95\nrs3 0.95\n", encoding="utf-8")
    return mach_dose, mach_info, gz_dose, beagle_dose, beagle_info, low_info, rsq_update


def write_x_support_files(work):
    sex = Path(work) / "input" / "x_sex.txt"
    sex.write_text("F1 I0 1\nF1 I2 2\nF1 I4 1\n", encoding="utf-8")
    pheno = Path(work) / "input" / "x_pheno.txt"
    pheno.write_text("F1 I0 0.5 1.5\nF1 I2 1.5 0.5\nF1 I4 -0.5 2.5\n", encoding="utf-8")
    return sex, pheno


def check_artifacts(gcta, work):
    prefix = write_data_fixture(work)
    region_prefix = write_region_fixture(work)
    bfiles = write_mbfile(work, DATA_MARKERS)
    alt_bim, alt_fam = write_annotation_files(work, prefix)
    pheno, pheno_partial = write_pheno_files(work)
    keep, remove, extract, exclude, sex, ref, freq = write_sample_lists(work)
    mach_dose, mach_info, gz_dose, beagle_dose, beagle_info, low_info, rsq_update = write_dosage_fixtures(work)
    x_prefix = make_x_fixture(work)
    x_sex, x_pheno = write_x_support_files(work)
    raw_list, raw_summary = make_raw_fixture(work / "raw_modern", "modern")
    old_list, old_summary = make_raw_fixture(work / "raw_old", "old")

    v2_bed_line = "Saving genotype to PLINK binary PED format"
    legacy_bed_line = "Writing genotypes to PLINK BED file"
    dosage_bed_line = "Converting dosage data into PLINK binary PED format"
    freq_line = "Computing allele frequencies and saving them to"
    freq_v1_line = "Writing allele frequencies of"
    recode_line = "Saving the recoded genotype matrix"
    recodet_line = "Recoding genotypes and saving them to"
    sum_line = "Summing up genotypes based on sex"
    illumina_line = "Reading summary information of the SNPs"

    check_pair(
        gcta,
        work,
        "make_bed_default",
        ["--bfile", prefix, "--make-bed"],
        ["make-bed", "--bfile", prefix],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=v2_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_mbfile",
        ["--mbfile", bfiles, "--make-bed"],
        ["make-bed", "--mbfile", bfiles],
        PLINK_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "make_bed_filters",
        [
            "--bfile",
            prefix,
            "--make-bed",
            "--keep",
            keep,
            "--remove",
            remove,
            "--extract",
            extract,
            "--exclude",
            exclude,
        ],
        ["make-bed", "--bfile", prefix, "--keep", keep, "--remove", remove, "--extract", extract, "--exclude", exclude],
        PLINK_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "make_bed_updates",
        [
            "--bfile",
            prefix,
            "--make-bed",
            "--update-sex",
            sex,
            "--update-ref-allele",
            ref,
            "--update-freq",
            freq,
        ],
        [
            "make-bed",
            "--bfile",
            prefix,
            "--update-sex",
            sex,
            "--update-ref-allele",
            ref,
            "--update-freq",
            freq,
        ],
        PLINK_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "make_bed_maf",
        ["--bfile", prefix, "--make-bed", "--maf", 0.1, "--max-maf", 0.45],
        ["make-bed", "--bfile", prefix, "--maf", 0.1, "--max-maf", 0.45],
        PLINK_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "make_bed_chr_range",
        ["--bfile", region_prefix, "--make-bed", "--chr", 1, 2],
        ["make-bed", "--bfile", region_prefix, "--chr", 1, 2],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=v2_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_autosome",
        ["--bfile", region_prefix, "--make-bed", "--autosome"],
        ["make-bed", "--bfile", region_prefix, "--autosome"],
        PLINK_ARTIFACTS,
        new_writer_line=v2_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_bim_fam",
        ["--bfile", prefix, "--bim", alt_bim, "--fam", alt_fam, "--make-bed"],
        ["make-bed", "--bfile", prefix, "--bim", alt_bim, "--fam", alt_fam],
        PLINK_ARTIFACTS,
        new_writer_line=v2_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_pheno_mpheno",
        ["--bfile", prefix, "--pheno", pheno, "--mpheno", 2, "--make-bed"],
        ["make-bed", "--bfile", prefix, "--pheno", pheno, "--mpheno", 2],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=v2_bed_line,
    )
    # Legacy region options route make-bed to the legacy PLINK writer on both
    # sides; the same raw flags stay the comparison oracle.
    check_pair(
        gcta,
        work,
        "make_bed_extract_snp",
        ["--bfile", region_prefix, "--make-bed", "--extract-snp", "rs5"],
        ["make-bed", "--bfile", region_prefix, "--extract-snp", "rs5"],
        PLINK_ARTIFACTS,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_exclude_snp",
        ["--bfile", region_prefix, "--make-bed", "--exclude-snp", "rs5"],
        ["make-bed", "--bfile", region_prefix, "--exclude-snp", "rs5"],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_extract_region_snp",
        ["--bfile", region_prefix, "--make-bed", "--extract-region-snp", "rs5", 1],
        ["make-bed", "--bfile", region_prefix, "--extract-region-snp", "rs5", 1],
        PLINK_ARTIFACTS,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_exclude_region_snp",
        ["--bfile", region_prefix, "--make-bed", "--exclude-region-snp", "rs5", 1],
        ["make-bed", "--bfile", region_prefix, "--exclude-region-snp", "rs5", 1],
        PLINK_ARTIFACTS,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_extract_region_bp",
        ["--bfile", region_prefix, "--make-bed", "--extract-region-bp", 2, 2004, 1],
        ["make-bed", "--bfile", region_prefix, "--extract-region-bp", 2, 2004, 1],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_exclude_region_bp",
        ["--bfile", region_prefix, "--make-bed", "--exclude-region-bp", 2, 2004, 1],
        ["make-bed", "--bfile", region_prefix, "--exclude-region-bp", 2, 2004, 1],
        PLINK_ARTIFACTS,
        new_writer_line=legacy_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_dosage_mach",
        ["--dosage-mach", mach_dose, mach_info, "--make-bed"],
        ["make-bed", "--dosage-mach", mach_dose, mach_info],
        PLINK_ARTIFACTS,
        new_writer_line=dosage_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_dosage_mach_gz",
        ["--dosage-mach-gz", gz_dose, mach_info, "--make-bed"],
        ["make-bed", "--dosage-mach-gz", gz_dose, mach_info],
        PLINK_ARTIFACTS,
        threads=4,
        new_writer_line=dosage_bed_line,
    )
    check_pair(
        gcta,
        work,
        "make_bed_dosage_beagle",
        ["--dosage-beagle", beagle_dose, beagle_info, "--make-bed"],
        ["make-bed", "--dosage-beagle", beagle_dose, beagle_info],
        PLINK_ARTIFACTS,
        new_writer_line=dosage_bed_line,
    )
    assert_outputs_differ(work, "make_bed_default_legacy", "make_bed_maf_legacy", ".bed")

    check_pair(
        gcta,
        work,
        "freq_default",
        ["--bfile", prefix, "--freq"],
        ["freq", "--bfile", prefix],
        FREQ_ARTIFACTS,
        threads=4,
        new_writer_line=freq_line,
    )
    check_pair(
        gcta,
        work,
        "freq_mbfile",
        ["--mbfile", bfiles, "--freq"],
        ["freq", "--mbfile", bfiles],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_chr_range",
        ["--bfile", region_prefix, "--freq", "--chr", 1, 2],
        ["freq", "--bfile", region_prefix, "--chr", 1, 2],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_chr_single",
        ["--bfile", region_prefix, "--freq", "--chr", 2],
        ["freq", "--bfile", region_prefix, "--chr", 2],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_keep_remove",
        ["--bfile", prefix, "--freq", "--keep", keep, "--remove", remove],
        ["freq", "--bfile", prefix, "--keep", keep, "--remove", remove],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_extract_exclude",
        ["--bfile", prefix, "--freq", "--extract", extract, "--exclude", exclude],
        ["freq", "--bfile", prefix, "--extract", extract, "--exclude", exclude],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_update_sex",
        ["--bfile", prefix, "--freq", "--update-sex", sex],
        ["freq", "--bfile", prefix, "--update-sex", sex],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_update_ref_freq",
        ["--bfile", prefix, "--freq", "--update-ref-allele", ref, "--update-freq", freq],
        ["freq", "--bfile", prefix, "--update-ref-allele", ref, "--update-freq", freq],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_maf",
        ["--bfile", prefix, "--freq", "--maf", 0.45],
        ["freq", "--bfile", prefix, "--maf", 0.45],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_max_maf",
        ["--bfile", prefix, "--freq", "--max-maf", 0.45],
        ["freq", "--bfile", prefix, "--max-maf", 0.45],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_geno",
        ["--bfile", prefix, "--freq", "--geno", 0.1],
        ["freq", "--bfile", prefix, "--geno", 0.1],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_bim",
        ["--bfile", prefix, "--bim", alt_bim, "--freq"],
        ["freq", "--bfile", prefix, "--bim", alt_bim],
        FREQ_ARTIFACTS,
        new_writer_line=freq_line,
    )
    check_pair(
        gcta,
        work,
        "freq_pheno_missing",
        ["--bfile", prefix, "--pheno", pheno_partial, "--freq"],
        ["freq", "--bfile", prefix, "--pheno", pheno_partial],
        FREQ_ARTIFACTS,
        threads=4,
    )
    for filtered in ("freq_maf", "freq_max_maf", "freq_geno", "freq_pheno_missing"):
        assert_outputs_differ(work, "freq_default_legacy", f"{filtered}_legacy", ".frq")

    check_pair(
        gcta,
        work,
        "freq_v1_default",
        ["--bfile", prefix, "--freq-v1"],
        ["freq-v1", "--bfile", prefix],
        FREQ_V1_ARTIFACTS,
        new_writer_line=freq_v1_line,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_mbfile",
        ["--mbfile", bfiles, "--freq-v1"],
        ["freq-v1", "--mbfile", bfiles],
        FREQ_V1_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_mach",
        ["--dosage-mach", mach_dose, mach_info, "--freq-v1"],
        ["freq-v1", "--dosage-mach", mach_dose, mach_info],
        FREQ_V1_ARTIFACTS,
        new_writer_line=freq_v1_line,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_mach_gz",
        ["--dosage-mach-gz", gz_dose, mach_info, "--freq-v1"],
        ["freq-v1", "--dosage-mach-gz", gz_dose, mach_info],
        FREQ_V1_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_beagle",
        ["--dosage-beagle", beagle_dose, beagle_info, "--freq-v1"],
        ["freq-v1", "--dosage-beagle", beagle_dose, beagle_info],
        FREQ_V1_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_filters",
        ["--bfile", prefix, "--freq-v1", "--extract", extract, "--exclude", exclude],
        ["freq-v1", "--bfile", prefix, "--extract", extract, "--exclude", exclude],
        FREQ_V1_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_region",
        ["--bfile", region_prefix, "--freq-v1", "--extract-snp", "rs5"],
        ["freq-v1", "--bfile", region_prefix, "--extract-snp", "rs5"],
        FREQ_V1_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_imput_rsq",
        ["--dosage-mach", mach_dose, low_info, "--imput-rsq", 0.5, "--freq-v1"],
        ["freq-v1", "--dosage-mach", mach_dose, low_info, "--imput-rsq", 0.5],
        FREQ_V1_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_v1_update_imput_rsq",
        ["--dosage-mach", mach_dose, mach_info, "--update-imput-rsq", rsq_update, "--imput-rsq", 0.5, "--freq-v1"],
        ["freq-v1", "--dosage-mach", mach_dose, mach_info, "--update-imput-rsq", rsq_update, "--imput-rsq", 0.5],
        FREQ_V1_ARTIFACTS,
        threads=4,
    )
    assert_outputs_differ(work, "freq_v1_default_legacy", "freq_v1_imput_rsq_legacy", ".freq")

    check_pair(
        gcta,
        work,
        "freq_x_default",
        ["--bfile", x_prefix, "--freqx"],
        ["freq-x", "--bfile", x_prefix],
        FREQ_ARTIFACTS,
        threads=4,
        new_writer_line=freq_line,
    )
    check_pair(
        gcta,
        work,
        "freq_x_update_sex",
        ["--bfile", x_prefix, "--freqx", "--update-sex", x_sex],
        ["freq-x", "--bfile", x_prefix, "--update-sex", x_sex],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_x_geno",
        ["--bfile", x_prefix, "--freqx", "--geno", 0.2],
        ["freq-x", "--bfile", x_prefix, "--geno", 0.2],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_x_maf",
        ["--bfile", x_prefix, "--freqx", "--maf", 0.4],
        ["freq-x", "--bfile", x_prefix, "--maf", 0.4],
        FREQ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "freq_x_max_maf",
        ["--bfile", x_prefix, "--freqx", "--max-maf", 0.4],
        ["freq-x", "--bfile", x_prefix, "--max-maf", 0.4],
        FREQ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "freq_x_pheno",
        ["--bfile", x_prefix, "--pheno", x_pheno, "--freqx"],
        ["freq-x", "--bfile", x_prefix, "--pheno", x_pheno],
        FREQ_ARTIFACTS,
    )
    for filtered in ("freq_x_update_sex", "freq_x_geno", "freq_x_maf", "freq_x_max_maf", "freq_x_pheno"):
        assert_outputs_differ(work, "freq_x_default_legacy", f"{filtered}_legacy", ".frq")

    check_pair(
        gcta,
        work,
        "sum_geno_x_default",
        ["--bfile", x_prefix, "--sum-geno-x"],
        ["sum-geno-x", "--bfile", x_prefix],
        SUM_ARTIFACTS,
        threads=4,
        new_writer_line=sum_line,
    )
    check_pair(
        gcta,
        work,
        "sum_geno_x_maf",
        ["--bfile", x_prefix, "--sum-geno-x", "--maf", 0.3],
        ["sum-geno-x", "--bfile", x_prefix, "--maf", 0.3],
        SUM_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "sum_geno_x_max_maf",
        ["--bfile", x_prefix, "--sum-geno-x", "--max-maf", 0.4],
        ["sum-geno-x", "--bfile", x_prefix, "--max-maf", 0.4],
        SUM_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "sum_geno_x_pheno",
        ["--bfile", x_prefix, "--pheno", x_pheno, "--sum-geno-x"],
        ["sum-geno-x", "--bfile", x_prefix, "--pheno", x_pheno],
        SUM_ARTIFACTS,
    )
    for filtered in ("sum_geno_x_maf", "sum_geno_x_max_maf", "sum_geno_x_pheno"):
        assert_outputs_differ(work, "sum_geno_x_default_legacy", f"{filtered}_legacy", ".sum")

    check_pair(
        gcta,
        work,
        "recode_raw",
        ["--bfile", prefix, "--recode"],
        ["recode", "--bfile", prefix, "--method", "raw"],
        XMAT_GZ_ARTIFACTS,
        threads=4,
        new_writer_line=recode_line,
    )
    check_pair(
        gcta,
        work,
        "recode_nomiss",
        ["--bfile", prefix, "--recode-nomiss"],
        ["recode", "--bfile", prefix, "--method", "nomiss"],
        XMAT_GZ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "recode_std",
        ["--bfile", prefix, "--recode-std"],
        ["recode", "--bfile", prefix, "--method", "std"],
        XMAT_GZ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "recode_region",
        ["--bfile", region_prefix, "--exclude-snp", "rs5", "--recode"],
        ["recode", "--bfile", region_prefix, "--exclude-snp", "rs5"],
        XMAT_GZ_ARTIFACTS,
        new_writer_line=recode_line,
    )
    check_pair(
        gcta,
        work,
        "recode_dosage_mach_raw",
        ["--dosage-mach", mach_dose, mach_info, "--recode"],
        ["recode", "--dosage-mach", mach_dose, mach_info, "--method", "raw"],
        XMAT_GZ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "recode_dosage_mach_nomiss",
        ["--dosage-mach", mach_dose, mach_info, "--recode-nomiss"],
        ["recode", "--dosage-mach", mach_dose, mach_info, "--method", "nomiss"],
        XMAT_GZ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "recode_dosage_beagle_raw",
        ["--dosage-beagle", beagle_dose, beagle_info, "--recode"],
        ["recode", "--dosage-beagle", beagle_dose, beagle_info, "--method", "raw"],
        XMAT_GZ_ARTIFACTS,
    )

    check_pair(
        gcta,
        work,
        "recodet_default",
        ["--bfile", prefix, "--recodet"],
        ["recode-transposed", "--bfile", prefix],
        XMAT_ARTIFACTS,
        threads=4,
        new_writer_line=recodet_line,
    )
    check_pair(
        gcta,
        work,
        "recodet_raw",
        ["--bfile", prefix, "--recodet", "raw"],
        ["recode-transposed", "--bfile", prefix, "--method", "raw"],
        XMAT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "recodet_std",
        ["--bfile", prefix, "--recodet", "std"],
        ["recode-transposed", "--bfile", prefix, "--method", "std"],
        XMAT_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "recodet_mbfile",
        ["--mbfile", bfiles, "--recodet"],
        ["recode-transposed", "--mbfile", bfiles],
        XMAT_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "recodet_geno_filters",
        ["--bfile", prefix, "--recodet", "--geno", 0.15, "--extract", extract, "--maf", 0.1],
        ["recode-transposed", "--bfile", prefix, "--geno", 0.15, "--extract", extract, "--maf", 0.1],
        XMAT_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "recodet_pheno",
        ["--bfile", prefix, "--pheno", pheno, "--mpheno", 1, "--recodet"],
        ["recode-transposed", "--bfile", prefix, "--pheno", pheno, "--mpheno", 1],
        XMAT_ARTIFACTS,
    )
    assert_outputs_differ(work, "recodet_default_legacy", "recodet_geno_filters_legacy", ".xmat")

    check_pair(
        gcta,
        work,
        "raw_illumina_modern_default",
        ["--raw-files", raw_list, "--raw-summary", raw_summary],
        ["raw-illumina", raw_list, raw_summary],
        ILLUMINA_ARTIFACTS,
        threads=4,
        new_writer_line=illumina_line,
    )
    check_pair(
        gcta,
        work,
        "raw_illumina_old_gencall",
        ["--raw-files", old_list, "--raw-summary", old_summary, "--gencall", 0.8],
        ["raw-illumina", old_list, old_summary, "--gencall", 0.8],
        ILLUMINA_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "raw_illumina_modern_gencall",
        ["--raw-files", raw_list, "--raw-summary", raw_summary, "--gencall", 0.75],
        ["raw-illumina", raw_list, raw_summary, "--gencall", 0.75],
        ILLUMINA_ARTIFACTS,
        threads=4,
    )

    print("Passed next data artifact matrix")


def check_errors(gcta, work):
    prefix = write_data_fixture(work)
    region_prefix = write_region_fixture(work)
    bfiles = write_mbfile(work, DATA_MARKERS)
    alt_bim, alt_fam = write_annotation_files(work, prefix)
    pheno, _ = write_pheno_files(work)
    mach_dose, mach_info, *_ = write_dosage_fixtures(work)
    raw_list, raw_summary = make_raw_fixture(work / "raw_modern", "modern")
    mismatch_list, mismatch_summary = make_raw_fixture(work / "raw_mismatch", "modern", mismatch=True)

    data = ["data"]

    help_code = run_next(gcta, work, "help_root", [*data, "--help"])
    assert help_code == 0, f"next data --help: expected exit 0, got {help_code}"
    assert not (work / "data.log").exists(), "next data --help must not create a log"
    assert (work / "help_root.console").read_text(encoding="utf-8"), "next data --help printed nothing"
    for action in ACTIONS:
        help_code = run_next(gcta, work, f"help_{action}", [*data, action, "--help"])
        assert help_code == 0, f"{action} --help: expected exit 0, got {help_code}"
        assert not (work / f"{action}.log").exists(), f"{action} --help must not create a log"
        assert (work / f"help_{action}.console").read_text(encoding="utf-8"), f"{action} --help printed nothing"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*data, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("no_action", [])
    expect_error("unknown_action", ["explode", "--bfile", prefix, "--out", "unknown_action"])
    expect_error("missing_out", ["freq", "--bfile", prefix, "--threads", 1])
    expect_error("missing_input", ["freq", "--out", "missing_input", "--threads", 1])
    expect_error(
        "both_bfile_mbfile",
        ["freq", "--bfile", prefix, "--mbfile", bfiles, "--out", "both_bfile_mbfile", "--threads", 1],
    )
    expect_error(
        "bfile_with_dosage",
        [
            "freq",
            "--bfile",
            prefix,
            "--dosage-mach",
            mach_dose,
            mach_info,
            "--out",
            "bfile_with_dosage",
            "--threads",
            1,
        ],
    )
    expect_error(
        "mbfile_with_dosage",
        [
            "make-bed",
            "--mbfile",
            bfiles,
            "--dosage-mach",
            mach_dose,
            mach_info,
            "--out",
            "mbfile_with_dosage",
            "--threads",
            1,
        ],
    )
    expect_error("recode_bad_method", ["recode", "--bfile", prefix, "--method", "nope", "--out", "recode_bad_method"])
    expect_error(
        "transposed_bad_method",
        ["recode-transposed", "--bfile", prefix, "--method", "compressed", "--out", "transposed_bad_method"],
    )
    expect_error("maf_above_ceiling", ["freq", "--bfile", prefix, "--maf", 0.8, "--out", "maf_above_ceiling"])
    expect_error("maf_below_floor", ["freq", "--bfile", prefix, "--maf", -0.5, "--out", "maf_below_floor"])
    expect_error("maf_nan", ["freq", "--bfile", prefix, "--maf", "nan", "--out", "maf_nan"])
    expect_error("max_maf_inf", ["freq", "--bfile", prefix, "--max-maf", "inf", "--out", "max_maf_inf"])
    expect_error("max_maf_zero", ["freq", "--bfile", prefix, "--max-maf", 0, "--out", "max_maf_zero"])
    expect_error("geno_nan", ["freq", "--bfile", prefix, "--geno", "nan", "--out", "geno_nan"])
    expect_error("geno_above_ceiling", ["freq", "--bfile", prefix, "--geno", 1.5, "--out", "geno_above_ceiling"])
    expect_error(
        "imput_rsq_inf",
        ["freq-v1", "--dosage-mach", mach_dose, mach_info, "--imput-rsq", "inf", "--out", "imput_rsq_inf"],
    )
    expect_error(
        "imput_rsq_above_ceiling",
        ["freq-v1", "--dosage-mach", mach_dose, mach_info, "--imput-rsq", 1.5, "--out", "imput_rsq_above_ceiling"],
    )
    expect_error(
        "gencall_nan",
        ["raw-illumina", raw_list, raw_summary, "--gencall", "nan", "--out", "gencall_nan"],
    )
    expect_error(
        "gencall_above_ceiling",
        ["raw-illumina", raw_list, raw_summary, "--gencall", 1.5, "--out", "gencall_above_ceiling"],
    )
    expect_error("chr_out_of_range", ["freq", "--bfile", prefix, "--chr", 101, "--out", "chr_out_of_range"])
    expect_error(
        "autosome_num_out_of_range",
        ["freq", "--bfile", prefix, "--autosome-num", 101, "--out", "autosome_num_out_of_range"],
    )
    expect_error("threads_zero", ["freq", "--bfile", prefix, "--out", "threads_zero", "--threads", 0])
    expect_error(
        "region_wind_zero",
        ["make-bed", "--bfile", region_prefix, "--extract-region-snp", "rs5", 0, "--out", "region_wind_zero"],
    )
    expect_error(
        "extract_snp_with_region_snp",
        [
            "make-bed",
            "--bfile",
            region_prefix,
            "--extract-snp",
            "rs5",
            "--extract-region-snp",
            "rs4",
            1,
            "--out",
            "extract_snp_with_region_snp",
        ],
    )
    expect_error(
        "exclude_snp_with_exclude_region_snp",
        [
            "make-bed",
            "--bfile",
            region_prefix,
            "--exclude-snp",
            "rs5",
            "--exclude-region-snp",
            "rs4",
            1,
            "--out",
            "exclude_snp_with_exclude_region_snp",
        ],
    )
    expect_error(
        "region_windows_differ",
        [
            "make-bed",
            "--bfile",
            region_prefix,
            "--extract-region-bp",
            2,
            2004,
            1,
            "--exclude-region-bp",
            3,
            3005,
            2,
            "--out",
            "region_windows_differ",
        ],
    )
    expect_error(
        "chr_range_with_region",
        ["make-bed", "--bfile", region_prefix, "--chr", 1, 2, "--extract-snp", "rs5", "--out", "chr_range_with_region"],
    )
    expect_error(
        "recode_std_dosage",
        ["recode", "--dosage-mach", mach_dose, mach_info, "--method", "std", "--out", "recode_std_dosage"],
    )
    expect_error("mbfile_bim", ["freq", "--mbfile", bfiles, "--bim", alt_bim, "--out", "mbfile_bim"])
    expect_error("mbfile_fam", ["make-bed", "--mbfile", bfiles, "--fam", alt_fam, "--out", "mbfile_fam"])
    expect_error(
        "dosage_pheno",
        ["make-bed", "--dosage-mach", mach_dose, mach_info, "--pheno", pheno, "--out", "dosage_pheno"],
    )
    expect_error(
        "region_bim",
        ["make-bed", "--bfile", region_prefix, "--extract-snp", "rs5", "--bim", alt_bim, "--out", "region_bim"],
    )
    expect_error(
        "dosage_chr",
        ["make-bed", "--dosage-mach", mach_dose, mach_info, "--chr", 1, "--out", "dosage_chr"],
    )
    expect_error(
        "dosage_region_bp",
        [
            "make-bed",
            "--dosage-mach",
            mach_dose,
            mach_info,
            "--extract-region-bp",
            2,
            2004,
            1,
            "--out",
            "dosage_region_bp",
        ],
    )
    expect_error("mpheno_without_pheno", ["freq", "--bfile", prefix, "--mpheno", 2, "--out", "mpheno_without_pheno"])
    expect_error(
        "mpheno_below_floor",
        ["freq", "--bfile", prefix, "--pheno", pheno, "--mpheno", 0, "--out", "mpheno_below_floor"],
    )
    expect_error(
        "imput_rsq_with_bfile",
        ["freq-v1", "--bfile", prefix, "--imput-rsq", 0.5, "--out", "imput_rsq_with_bfile"],
    )
    expect_error("geno_on_make_bed", ["make-bed", "--bfile", prefix, "--geno", 0.1, "--out", "geno_on_make_bed"])
    expect_error("geno_on_sum_geno_x", ["sum-geno-x", "--bfile", prefix, "--geno", 0.1, "--out", "geno_on_sum_geno_x"])
    expect_error("chr_on_freq_x", ["freq-x", "--bfile", prefix, "--chr", 23, "--out", "chr_on_freq_x"])
    expect_error(
        "freq_v1_pheno_rejected", ["freq-v1", "--bfile", prefix, "--pheno", pheno, "--out", "freq_v1_pheno_rejected"]
    )
    expect_error("recode_fam_rejected", ["recode", "--bfile", prefix, "--fam", alt_fam, "--out", "recode_fam_rejected"])
    expect_error("legacy_freq_flag", ["freq", "--bfile", prefix, "--freq", "--out", "legacy_freq_flag"])
    expect_error("legacy_make_bed_flag", ["make-bed", "--bfile", prefix, "--make-bed", "--out", "legacy_make_bed_flag"])
    expect_error(
        "legacy_recodet_flag",
        ["recode-transposed", "--bfile", prefix, "--recodet", "raw", "--out", "legacy_recodet_flag"],
    )
    expect_error(
        "legacy_raw_files_flag",
        ["raw-illumina", raw_list, raw_summary, "--raw-files", raw_list, "--out", "legacy_raw_files_flag"],
    )
    expect_error("unknown_flag", ["freq", "--bfile", prefix, "--output-format", "gz", "--out", "unknown_flag"])
    expect_error("missing_illumina_summary", ["raw-illumina", raw_list, "--out", "missing_illumina_summary"])

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_missing_bfile"
    code = run_next(
        gcta,
        work,
        "runtime_missing_bfile",
        [*data, "freq", "--bfile", "absent/missing", "--out", "runtime_missing_bfile"],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_missing_bfile.console").read_text(encoding="utf-8")
    assert "Error" in console, console

    runtime_out = Path(work) / "runtime_freqx_no_x"
    code = run_next(
        gcta, work, "runtime_freqx_no_x", [*data, "freq-x", "--bfile", prefix, "--out", "runtime_freqx_no_x"]
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_freqx_no_x.console").read_text(encoding="utf-8")
    assert "0 individual remains" in console, console

    runtime_out = Path(work) / "runtime_raw_snp_mismatch"
    code = run_next(
        gcta,
        work,
        "runtime_raw_snp_mismatch",
        [*data, "raw-illumina", mismatch_list, mismatch_summary, "--out", "runtime_raw_snp_mismatch"],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_raw_snp_mismatch.console").read_text(encoding="utf-8")
    assert "Has the order of the SNPs been changed?" in console, console

    print("Passed next data error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI data regression matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "artifacts": check_artifacts,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI data scenario: {args.scenario}")


if __name__ == "__main__":
    main()
