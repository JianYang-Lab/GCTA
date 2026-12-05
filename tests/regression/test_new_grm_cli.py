#!/usr/bin/env python3

"""Differential tests for the migration-period `next grm build` command.

Every artifacts scenario runs the legacy raw-flag construction trigger (the
non-v2 spellings such as --make-grm-v1/--make-grm-bin; the bare --make-grm
dispatches to the separate v2 BLAS path and is not a byte oracle) and the
`gcta64 next grm build ...` invocation of the same analysis, comparing the
primary artifacts byte for byte. Logs and console output are not compared:
the new entry point does not reproduce the legacy banner or footer. The
errors scenario pins the parse contract: help exits 0, usage errors exit 2
without creating a log file, and runtime analysis failures keep exit 1.
"""

import argparse
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink
from test_grm_x import SEXES
from test_grm_x import make_fixture as make_x_fixture
from test_new_cojo_cli import run_next
from test_population import GROUPS, MARKERS

SCENARIOS = (
    "artifacts",
    "errors",
)

BINARY_ARTIFACTS = (".grm.bin", ".grm.N.bin", ".grm.id")
GZ_ARTIFACTS = (".grm.gz", ".grm.id")
DOMINANCE_ARTIFACTS = (".d.grm.bin", ".d.grm.N.bin", ".d.grm.id")
DOMINANCE_GZ_ARTIFACTS = (".d.grm.gz", ".d.grm.id")


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1):
    old_prefix = run_gcta(gcta, work, f"{name}_legacy", old_arguments, threads=threads)
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["next", "grm", "build", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    for suffix in suffixes:
        old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"
    print(f"Passed next grm build equivalence: {name}")


def make_fixture(work):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers())
    return prefix


def make_split_fixtures(work):
    markers = synthetic_markers()
    halves = (markers[: len(markers) // 2], markers[len(markers) // 2 :])
    prefixes = []
    for part, part_markers in enumerate(halves):
        prefix = Path(work) / "input" / f"part_{part}"
        write_plink(prefix, part_markers)
        prefixes.append(prefix)
    file_list = Path(work) / "input" / "bfiles.txt"
    file_list.write_text("".join(f"{prefix}\n" for prefix in prefixes), encoding="utf-8")
    return file_list


def write_groups(work):
    groups = Path(work) / "input" / "groups.txt"
    groups.write_text("".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)), encoding="utf-8")
    return groups


def write_sex_file(work):
    sex_file = Path(work) / "input" / "sex.txt"
    sex_file.write_text(
        "".join(f"F1 I{index} {2 if sex == 0 else sex}\n" for index, sex in enumerate(SEXES)),
        encoding="utf-8",
    )
    return sex_file


def write_extract(work, marker_count):
    extract = Path(work) / "input" / "extracted.txt"
    extract.write_text("".join(f"rs{index}\n" for index in range(0, marker_count, 2)), encoding="utf-8")
    return extract


def check_artifacts(gcta, work):
    prefix = make_fixture(work)
    file_list = make_split_fixtures(work)
    groups = write_groups(work)
    extract = write_extract(work, len(synthetic_markers()))

    standard = (".grm.bin", ".grm.N.bin", ".grm.id")
    check_pair(gcta, work, "default", ["--bfile", prefix, "--make-grm-v1"], ["--bfile", prefix], standard, threads=4)
    check_pair(gcta, work, "bin_alias", ["--bfile", prefix, "--make-grm-bin"], ["--bfile", prefix], standard)
    check_pair(
        gcta,
        work,
        "algorithm_1",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-alg", 1],
        ["--bfile", prefix, "--algorithm", 1],
        standard,
    )
    check_pair(
        gcta,
        work,
        "algorithm_0_explicit",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-alg", 0],
        ["--bfile", prefix, "--algorithm", 0],
        standard,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "gz",
        ["--bfile", prefix, "--make-grm-gz"],
        ["--bfile", prefix, "--output-format", "gz"],
        GZ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "dominance",
        ["--bfile", prefix, "--make-grm-d-bin"],
        ["--bfile", prefix, "--dominance"],
        DOMINANCE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "dominance_flag_alias",
        ["--bfile", prefix, "--make-grm-v1", "--dominance"],
        ["--bfile", prefix, "--dominance"],
        DOMINANCE_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "dominance_gz",
        ["--bfile", prefix, "--make-grm-d-gz"],
        ["--bfile", prefix, "--dominance", "--output-format", "gz"],
        DOMINANCE_GZ_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "inbred",
        ["--bfile", prefix, "--make-grm-inbred-bin", "--autosome"],
        ["--bfile", prefix, "--inbred", "--autosome"],
        standard,
    )
    check_pair(
        gcta,
        work,
        "inbred_gz",
        ["--bfile", prefix, "--make-grm-inbred-gz"],
        ["--bfile", prefix, "--inbred", "--output-format", "gz"],
        GZ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "f3",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-f3"],
        ["--bfile", prefix, "--f3-diagonal"],
        standard,
    )
    # Both legacy f3+gz orders are valid capabilities, covered by two explicit
    # new commands: the gz-then-f3 order ends on the binary writer (direct
    # oracle of plain --f3-diagonal), and the f3-then-gz order ends on the
    # gzip writer (direct oracle of --f3-diagonal --output-format gz).
    check_pair(
        gcta,
        work,
        "f3_gz_direct",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-gz", "--make-grm-f3"],
        ["--bfile", prefix, "--f3-diagonal"],
        standard,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "f3_gz_gzip",
        ["--bfile", prefix, "--make-grm-v1", "--make-grm-f3", "--make-grm-gz"],
        ["--bfile", prefix, "--f3-diagonal", "--output-format", "gz"],
        GZ_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "shared_filters",
        ["--bfile", prefix, "--make-grm-v1", "--extract", extract, "--maf", 0.1],
        ["--bfile", prefix, "--extract", extract, "--maf", 0.1],
        standard,
    )
    check_pair(
        gcta,
        work,
        "mbfile",
        ["--mbfile", file_list, "--make-grm-v1"],
        ["--mbfile", file_list],
        standard,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "subpopulation",
        ["--bfile", prefix, "--make-grm-v1", "--sub-popu", groups],
        ["--bfile", prefix, "--subpopulation-file", groups],
        standard,
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "rm_high_ld",
        ["--bfile", prefix, "--make-grm-v1", "--rm-high-ld", 0.8],
        ["--bfile", prefix, "--rm-high-ld", 0.8],
        standard,
    )

    # The X-chromosome fixture needs complete sex information; both paths take
    # it from --update-sex before the bed data is read.
    x_work = Path(work) / "xchr"
    x_prefix = make_x_fixture(x_work, 23)
    sex_file = write_sex_file(x_work)
    check_pair(
        gcta,
        x_work,
        "xchr",
        ["--bfile", x_prefix, "--make-grm-xchr-bin", "--update-sex", sex_file],
        ["--bfile", x_prefix, "--xchr", "--update-sex", sex_file],
        standard,
    )

    # The separate-marker fixture set exercises the subpopulation and missing
    # data paths against a second independent oracle below.
    pop_prefix = Path(work) / "input" / "population"
    write_plink(pop_prefix, MARKERS)
    pop_groups = write_groups(work)
    check_pair(
        gcta,
        work,
        "subpopulation_missing_data",
        ["--bfile", pop_prefix, "--make-grm-v1", "--sub-popu", pop_groups],
        ["--bfile", pop_prefix, "--subpopulation-file", pop_groups],
        standard,
    )


def check_errors(gcta, work):
    prefix = make_fixture(work)
    missing_snp = Path(work) / "input" / "missing_snp.txt"
    missing_snp.write_text("rs9999\n", encoding="utf-8")

    grm = ["grm"]

    help_code = run_next(gcta, work, "help_build", [*grm, "build", "--help"])
    assert help_code == 0, f"build --help: expected exit 0, got {help_code}"
    assert not (work / "build.log").exists(), "build --help must not create a log"
    assert (work / "help_build.console").read_text(encoding="utf-8"), "build --help printed nothing"
    help_code = run_next(gcta, work, "help_root", [*grm, "--help"])
    assert help_code == 0, f"next grm --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*grm, *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", ["build", "--bfile", prefix, "--threads", 1])
    expect_error("missing_input", ["build", "--out", "missing_input", "--threads", 1])
    expect_error(
        "both_inputs",
        ["build", "--bfile", prefix, "--mbfile", prefix, "--out", "both_inputs", "--threads", 1],
    )
    expect_error("no_action", [])
    expect_error("unknown_action", ["merge", "--bfile", prefix, "--out", "unknown_action"])
    expect_error(
        "algorithm_out_of_range",
        ["build", "--bfile", prefix, "--out", "algorithm_out_of_range", "--algorithm", 2, "--threads", 1],
    )
    expect_error(
        "rm_high_ld_out_of_range",
        ["build", "--bfile", prefix, "--out", "rm_high_ld_out_of_range", "--rm-high-ld", 1.5, "--threads", 1],
    )
    expect_error(
        "rm_high_ld_nan",
        ["build", "--bfile", prefix, "--out", "rm_high_ld_nan", "--rm-high-ld", "nan", "--threads", 1],
    )
    expect_error(
        "output_format_unknown",
        ["build", "--bfile", prefix, "--out", "output_format_unknown", "--output-format", "text", "--threads", 1],
    )
    expect_error(
        "xchr_with_dominance",
        ["build", "--bfile", prefix, "--out", "xchr_with_dominance", "--xchr", "--dominance", "--threads", 1],
    )
    expect_error(
        "maf_above_half", ["build", "--bfile", prefix, "--out", "maf_above_half", "--maf", 0.8, "--threads", 1]
    )
    expect_error("threads_zero", ["build", "--bfile", prefix, "--out", "threads_zero", "--threads", 0])
    expect_error(
        "legacy_flag_rejected",
        ["build", "--bfile", prefix, "--out", "legacy_flag_rejected", "--make-grm-v1", "--threads", 1],
    )
    expect_error(
        "legacy_option_rejected",
        ["build", "--bfile", prefix, "--out", "legacy_option_rejected", "--sub-popu", "x.txt", "--threads", 1],
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_no_snp"
    code = run_next(
        gcta,
        work,
        "runtime_no_snp",
        [
            *grm,
            "build",
            "--bfile",
            prefix,
            "--extract",
            missing_snp,
            "--out",
            "runtime_no_snp",
            "--threads",
            1,
        ],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_no_snp.console").read_text(encoding="utf-8")
    assert "no SNP is retained for analysis" in console, console


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI GRM build regression matrix")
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
    print(f"Passed new-CLI GRM scenario: {args.scenario}")


if __name__ == "__main__":
    main()
