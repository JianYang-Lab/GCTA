#!/usr/bin/env python3

"""Differential tests for the typed `blup-snp` command.

Every artifacts scenario runs the legacy raw-flag invocation
(`--blup-snp <indi-blup-file>`) and the `gcta64 blup-snp ...` invocation
of the same analysis and compares the `.snp.blp` artifact byte for byte, for
PLINK, MACH, gzip MACH and BEAGLE inputs plus the shared filters and the
dosage imputation-rsq cutoff, at representative 1 and 4 thread settings.
Logs and console output are not compared: the new entry point does not
reproduce the legacy banner or footer, and each scenario asserts the new log
reaches the SNPBLUP workflow without the legacy "Accepted options:" echo.
The errors scenario pins the parse contract: help exits 0, usage errors exit
2 without creating a log file, and runtime analysis failures keep exit 1
with a log.
"""

import argparse
import gzip
import math
import os
from pathlib import Path

from gcta_runner import run_gcta
from legacy_fixtures import make_polymorphic_fixture
from test_dosage import write_fixture as write_dosage_fixture
from test_new_cojo_cli import run_next

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

BLUP_ARTIFACTS = (".snp.blp",)
SAMPLE_COUNT = 8


def genetic_values():
    return [(index - 3.5) / 3.0 + 0.2 * math.sin(index + 1) for index in range(SAMPLE_COUNT)]


def write_blup_file(work, name, sample_ids, values):
    path = Path(work) / "input" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join(f"{fid} {iid} {value:.17g} 0.1\n" for (fid, iid), value in zip(sample_ids, values, strict=False)),
        encoding="utf-8",
    )
    return path


def write_extract(work):
    extract = Path(work) / "input" / "extracted.txt"
    extract.write_text("rs0\nrs2\n", encoding="utf-8")
    return extract


def write_absent_extract(work):
    extract = Path(work) / "input" / "absent.txt"
    extract.write_text("rs9999\n", encoding="utf-8")
    return extract


def write_filtered_info(work, info):
    # One SNP at Rsq 0.5 so --imput-rsq 0.8 drops exactly that marker on both
    # entry points and the .snp.blp keeps the remaining three.
    info_lines = Path(info).read_text(encoding="utf-8").splitlines()
    fields = info_lines[1].split()
    fields[-1] = "0.5"
    info_lines[1] = " ".join(fields)
    filtered_info = Path(work) / "input" / "filtered.info"
    filtered_info.write_text("\n".join(info_lines) + "\n", encoding="utf-8")
    return filtered_info


def check_pair(gcta, work, name, old_arguments, new_arguments, threads=1, reference=None):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["blup-snp", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in BLUP_ARTIFACTS:
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"

    log = Path(f"{new_prefix}.log").read_text(encoding="utf-8")
    assert "Accepted options:" not in log, "typed blup-snp echoed the legacy option block"
    assert "Calculating the BLUP solutions to SNP effects" in log, log
    print(f"Passed typed blup-snp equivalence: {name}")
    return new_prefix


def check_artifacts(gcta, work):
    prefix, _markers = make_polymorphic_fixture(work)
    values = genetic_values()
    plink_blup = write_blup_file(
        work, "individual.blup", [("F1", f"I{index}") for index in range(SAMPLE_COUNT)], values
    )
    dose, info = write_dosage_fixture(Path(work) / "input" / "mach", "mach")
    mach_blup = write_blup_file(
        work, "mach_individual.blup", [(f"F1:I{index}",) * 2 for index in range(SAMPLE_COUNT)], values
    )
    beagle_dose, beagle_info = write_dosage_fixture(Path(work) / "input" / "beagle", "beagle")
    beagle_blup = write_blup_file(
        work, "beagle_individual.blup", [(f"I{index}",) * 2 for index in range(SAMPLE_COUNT)], values
    )
    extract = write_extract(work)
    filtered_info = write_filtered_info(work, info)
    compressed_dose = Path(f"{dose}.gz")
    with gzip.open(compressed_dose, "wt", encoding="utf-8") as stream:
        stream.write(Path(dose).read_text(encoding="utf-8"))

    for threads in (1, 4):
        check_pair(
            gcta,
            work,
            f"plink_default_t{threads}",
            ["--bfile", prefix, "--blup-snp", plink_blup],
            [plink_blup, "--bfile", prefix],
            threads=threads,
        )
        check_pair(
            gcta,
            work,
            f"mach_default_t{threads}",
            ["--dosage-mach", dose, info, "--blup-snp", mach_blup],
            [mach_blup, "--dosage-mach", dose, info],
            threads=threads,
        )
        check_pair(
            gcta,
            work,
            f"beagle_default_t{threads}",
            ["--dosage-beagle", beagle_dose, beagle_info, "--blup-snp", beagle_blup],
            [beagle_blup, "--dosage-beagle", beagle_dose, beagle_info],
            threads=threads,
        )

    new_prefix = check_pair(
        gcta,
        work,
        "mach_gz",
        ["--dosage-mach-gz", compressed_dose, info, "--blup-snp", mach_blup],
        [mach_blup, "--dosage-mach-gz", compressed_dose, info],
        threads=4,
    )
    assert "using imputed dosage scores" in Path(f"{new_prefix}.log").read_text(encoding="utf-8")

    check_pair(
        gcta,
        work,
        "plink_filters",
        ["--bfile", prefix, "--blup-snp", plink_blup, "--extract", extract, "--maf", 0.1],
        [plink_blup, "--bfile", prefix, "--extract", extract, "--maf", 0.1],
        threads=1,
    )
    check_pair(
        gcta,
        work,
        "plink_region",
        ["--bfile", prefix, "--blup-snp", plink_blup, "--extract-snp", "rs1"],
        [plink_blup, "--bfile", prefix, "--extract-snp", "rs1"],
        threads=1,
    )

    new_prefix = check_pair(
        gcta,
        work,
        "mach_imput_rsq",
        ["--dosage-mach", dose, filtered_info, "--imput-rsq", 0.8, "--blup-snp", mach_blup],
        [mach_blup, "--dosage-mach", dose, filtered_info, "--imput-rsq", 0.8],
        threads=4,
    )
    log = Path(f"{new_prefix}.log").read_text(encoding="utf-8")
    assert "After filtering for imputation Rsq > 0.8, there are 3 SNPs" in log, log


def check_errors(gcta, work):
    prefix, _markers = make_polymorphic_fixture(work)
    blup = write_blup_file(
        work, "individual.blup", [("F1", f"I{index}") for index in range(SAMPLE_COUNT)], genetic_values()
    )
    dose, info = write_dosage_fixture(Path(work) / "input" / "mach", "mach")
    absent_extract = write_absent_extract(work)

    help_code = run_next(gcta, work, "help_blup_snp", ["blup-snp", "--help"])
    assert help_code == 0, f"blup-snp --help: expected exit 0, got {help_code}"
    assert not (work / "blup-snp.log").exists(), "blup-snp --help must not create a log"
    assert (work / "help_blup_snp.console").read_text(encoding="utf-8"), "blup-snp --help printed nothing"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["blup-snp", *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_indi_blup", ["--bfile", prefix, "--out", "missing_indi_blup", "--threads", 1])
    expect_error(
        "missing_indi_blup_file", ["absent.blup", "--bfile", prefix, "--out", "missing_indi_blup_file", "--threads", 1]
    )
    expect_error("two_indi_blup_files", [blup, blup, "--bfile", prefix, "--out", "two_indi_blup_files", "--threads", 1])
    expect_error("missing_out", [blup, "--bfile", prefix, "--threads", 1])
    expect_error("missing_input", [blup, "--out", "missing_input", "--threads", 1])
    expect_error(
        "both_plink_inputs", [blup, "--bfile", prefix, "--mbfile", prefix, "--out", "both_plink_inputs", "--threads", 1]
    )
    expect_error(
        "bfile_with_dosage",
        [blup, "--bfile", prefix, "--dosage-mach", dose, info, "--out", "bfile_with_dosage", "--threads", 1],
    )
    expect_error(
        "imput_rsq_with_bfile",
        [blup, "--bfile", prefix, "--imput-rsq", 0.8, "--out", "imput_rsq_with_bfile", "--threads", 1],
    )
    expect_error(
        "update_imput_rsq_with_bfile",
        [blup, "--bfile", prefix, "--update-imput-rsq", info, "--out", "update_imput_rsq_with_bfile", "--threads", 1],
    )
    expect_error("dosage_chr", [blup, "--dosage-mach", dose, info, "--chr", 1, "--out", "dosage_chr", "--threads", 1])
    expect_error(
        "dosage_autosome", [blup, "--dosage-mach", dose, info, "--autosome", "--out", "dosage_autosome", "--threads", 1]
    )
    expect_error("maf_nan", [blup, "--bfile", prefix, "--maf", "nan", "--out", "maf_nan", "--threads", 1])
    expect_error(
        "maf_above_ceiling", [blup, "--bfile", prefix, "--maf", 0.6, "--out", "maf_above_ceiling", "--threads", 1]
    )
    expect_error("max_maf_inf", [blup, "--bfile", prefix, "--max-maf", "inf", "--out", "max_maf_inf", "--threads", 1])
    expect_error("max_maf_zero", [blup, "--bfile", prefix, "--max-maf", 0, "--out", "max_maf_zero", "--threads", 1])
    expect_error(
        "imput_rsq_nan",
        [blup, "--dosage-mach", dose, info, "--imput-rsq", "nan", "--out", "imput_rsq_nan", "--threads", 1],
    )
    expect_error(
        "imput_rsq_above_ceiling",
        [blup, "--dosage-mach", dose, info, "--imput-rsq", 1.5, "--out", "imput_rsq_above_ceiling", "--threads", 1],
    )
    expect_error(
        "autosome_num_out_of_range",
        [blup, "--bfile", prefix, "--autosome-num", 101, "--out", "autosome_num_out_of_range", "--threads", 1],
    )
    expect_error("threads_zero", [blup, "--bfile", prefix, "--out", "threads_zero", "--threads", 0])
    expect_error(
        "unknown_flag_rejected",
        [blup, "--bfile", prefix, "--out", "unknown_flag_rejected", "--output-format", "gz", "--threads", 1],
    )
    expect_error(
        "legacy_flag_rejected",
        [blup, "--bfile", prefix, "--out", "legacy_flag_rejected", "--blup-snp", blup, "--threads", 1],
    )
    expect_error(
        "reml_flag_rejected", [blup, "--bfile", prefix, "--out", "reml_flag_rejected", "--reml", "--threads", 1]
    )
    # The four region windows are inactive for dosage data; the single-SNP
    # pair stays available there.
    expect_error(
        "region_dosage_snp",
        [
            blup,
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_snp",
            "--extract-region-snp",
            "rs1",
            10,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_dosage_bp",
        [
            blup,
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_bp",
            "--exclude-region-bp",
            1,
            100,
            10,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_extract_conflict",
        [
            blup,
            "--bfile",
            prefix,
            "--out",
            "region_extract_conflict",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            2,
            "--threads",
            1,
        ],
    )
    expect_error(
        "region_window_high",
        [blup, "--bfile", prefix, "--out", "region_window_high", "--extract-region-snp", "rs1", 100001, "--threads", 1],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_no_snp"
    code = run_next(
        gcta,
        work,
        "runtime_no_snp",
        ["blup-snp", blup, "--bfile", prefix, "--extract", absent_extract, "--out", "runtime_no_snp", "--threads", 1],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_no_snp.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis" in console, console

    runtime_out = Path(work) / "runtime_unknown_snp"
    code = run_next(
        gcta,
        work,
        "runtime_unknown_snp",
        [
            "blup-snp",
            blup,
            "--bfile",
            prefix,
            "--extract-snp",
            "rs9999",
            "--out",
            "runtime_unknown_snp",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"unknown SNP: expected runtime exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "unknown SNP did not create the log"
    console = (work / "runtime_unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP" in console, console

    print("Passed typed blup-snp error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI SNP BLUP regression matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "when omitted the legacy-side comparisons are skipped with an explicit notice",
    )
    args = parser.parse_args()
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "artifacts": check_artifacts,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI SNP BLUP scenario: {args.scenario}")


if __name__ == "__main__":
    main()
