#!/usr/bin/env python3

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta
from legacy_fixtures import (
    make_basic_fixture,
    make_polymorphic_fixture,
    make_summary_fixture,
    normal_pvalue,
    write_eigen_files,
)
from plink import write_plink
from test_dosage import write_fixture as write_dosage_fixture
from test_fst import GROUPS, MARKERS

_REFERENCE = None

SCENARIOS = ("artifacts", "errors")


def run_next(gcta, work, name, arguments, threads=1):
    work = Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["MKL_DYNAMIC"] = "FALSE"
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    result = subprocess.run(
        [str(Path(gcta).resolve()), *(str(argument) for argument in arguments)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=120,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result.returncode


def assert_equal(old_prefix, new_prefix, suffixes):
    for suffix in suffixes:
        old_path = Path(f"{old_prefix}{suffix}")
        new_path = Path(f"{new_prefix}{suffix}")
        assert old_path.read_bytes() == new_path.read_bytes(), f"Artifact mismatch: {old_path} != {new_path}"


def check_pair(gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, reference=None):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        [*new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        assert_equal(old_prefix, new_prefix, suffixes)

    print(f"Passed typed population/PC equivalence: {name}")


def check_population(gcta, work):
    work.mkdir(parents=True, exist_ok=True)
    prefix, markers = make_basic_fixture(work)
    ancestral_file = work / "input" / "ancestral.txt"
    ancestral_file.write_text(
        "".join(f"rs{index} {'A' if index % 2 else 'G'}\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    check_pair(
        gcta,
        work,
        "paa",
        ["--bfile", prefix, "--paa", ancestral_file],
        ["paa", ancestral_file, "--bfile", prefix],
        (".paa",),
    )
    keep = work / "input" / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in range(2, 8)), encoding="utf-8")
    check_pair(
        gcta,
        work,
        "paa_keep",
        ["--bfile", prefix, "--keep", keep, "--paa", ancestral_file],
        ["paa", ancestral_file, "--bfile", prefix, "--keep", keep],
        (".paa",),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "ibc",
        ["--bfile", prefix, "--ibc"],
        ["ibc", "--bfile", prefix],
        (".ibc",),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "ibc_all",
        ["--bfile", prefix, "--ibc-all"],
        ["ibc", "--all", "--bfile", prefix],
        (".ibc",),
    )
    check_pair(
        gcta,
        work,
        "paa_region",
        ["--bfile", prefix, "--paa", ancestral_file, "--extract-snp", "rs2"],
        ["paa", ancestral_file, "--bfile", prefix, "--extract-snp", "rs2"],
        (".paa",),
    )
    check_pair(
        gcta,
        work,
        "ibc_region",
        ["--bfile", prefix, "--ibc", "--extract-snp", "rs2"],
        ["ibc", "--bfile", prefix, "--extract-snp", "rs2"],
        (".ibc",),
    )


def check_fst(gcta, work):
    prefix = work / "input" / "populations"
    write_plink(prefix, MARKERS)
    subpopu = work / "subpopu.txt"
    subpopu.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
        encoding="utf-8",
    )
    check_pair(
        gcta,
        work,
        "fst",
        ["--bfile", prefix, "--fst", "--sub-popu", subpopu],
        ["fst", "--sub-popu", subpopu, "--bfile", prefix],
        (".fst",),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "fst_region",
        ["--bfile", prefix, "--fst", "--sub-popu", subpopu, "--extract-snp", "rs0"],
        ["fst", "--sub-popu", subpopu, "--bfile", prefix, "--extract-snp", "rs0"],
        (".fst",),
        threads=4,
    )


def write_projection_weights(work, prefix, markers):
    mus = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mus.append(sum(observed) / len(observed))
    loadings = [(0.03 * (index + 1), -0.02 + 0.005 * index) for index in range(len(markers))]
    weights = work / "weights.pcl"
    weights.write_text(
        "SNP\tA1\tA2\tmu\tpc1_loading\tpc2_loading\n"
        + "".join(
            f"rs{index}\tA\tG\t{mus[index]:.17g}\t{loadings[index][0]:.17g}\t{loadings[index][1]:.17g}\n"
            for index in range(len(markers))
        )
        + "rsMissing\tA\tG\t1\t0.1\t0.1\n",
        encoding="utf-8",
    )
    return weights.with_suffix("")


def check_pc(gcta, work):
    prefix, markers = make_polymorphic_fixture(work)
    pcs = write_eigen_files(work, len(markers[0]))
    check_pair(
        gcta,
        work,
        "pc_load",
        ["--bfile", prefix, "--pc-loading", pcs],
        ["pc", "load", pcs, "--bfile", prefix],
        (".pcl",),
    )
    check_pair(
        gcta,
        work,
        "pc_load_region",
        ["--bfile", prefix, "--pc-loading", pcs, "--exclude-snp", "rs0"],
        ["pc", "load", pcs, "--bfile", prefix, "--exclude-snp", "rs0"],
        (".pcl",),
    )
    weights = write_projection_weights(work, prefix, markers)
    check_pair(
        gcta,
        work,
        "pc_project",
        ["--bfile", prefix, "--project-loading", weights, 2],
        ["pc", "project", weights, 2, "--bfile", prefix],
        (".proj.eigenvec", ".proj.missnp"),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "pc_project_region",
        ["--bfile", prefix, "--project-loading", weights, 2, "--extract-snp", "rs2"],
        ["pc", "project", weights, 2, "--bfile", prefix, "--extract-snp", "rs2"],
        (".proj.eigenvec", ".proj.missnp"),
        threads=4,
    )


def check_pc_adjust(gcta, work):
    prefix, _, meta, statistics = make_summary_fixture(work)
    pcs = write_eigen_files(work, 48)
    covariate = work / "covariate.ma"
    covariate_stats = []
    for index, stat in enumerate(statistics):
        beta = 0.35 * stat["beta"] + 0.02 * (index % 3 - 1)
        se = stat["se"]
        covariate_stats.append((beta, se, normal_pvalue(beta / se)))
    covariate.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {statistics[index]['freq']:.17g} {beta:.17g} {se:.17g} {p_value:.17g} 48\n"
            for index, (beta, se, p_value) in enumerate(covariate_stats)
        ),
        encoding="utf-8",
    )
    file_list = work / "pcadjust.txt"
    file_list.write_text(f"{meta.resolve()}\n{covariate.resolve()}\n", encoding="utf-8")
    check_pair(
        gcta,
        work,
        "pc_adjust",
        ["--bfile", prefix, "--gwas-adj-pc", file_list, "--gwas-adj-pc-wind", 10000, "--pc-loading", pcs],
        ["gwas-adj-pc", pcs, file_list, "--bfile", prefix, "--window-kb", 10000],
        (".pcadj.cma",),
    )
    check_pair(
        gcta,
        work,
        "pc_adjust_4threads",
        ["--bfile", prefix, "--gwas-adj-pc", file_list, "--gwas-adj-pc-wind", 1, "--pc-loading", pcs],
        ["gwas-adj-pc", pcs, file_list, "--bfile", prefix, "--window-kb", 1],
        (".pcadj.cma",),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "pc_adjust_region",
        [
            "--bfile",
            prefix,
            "--gwas-adj-pc",
            file_list,
            "--gwas-adj-pc-wind",
            10000,
            "--pc-loading",
            pcs,
            "--exclude-snp",
            "rs0",
        ],
        ["gwas-adj-pc", pcs, file_list, "--bfile", prefix, "--window-kb", 10000, "--exclude-snp", "rs0"],
        (".pcadj.cma",),
    )


def check_artifacts(gcta, work):
    check_population(gcta, work / "population")
    check_fst(gcta, work / "fst")
    check_pc(gcta, work / "pc")
    check_pc_adjust(gcta, work / "adjust")


def check_errors(gcta, work):
    work.mkdir(parents=True, exist_ok=True)
    for family in ("paa", "ibc", "fst", "pc", "gwas-adj-pc"):
        code = run_next(gcta, work, f"help_{family}", [family, "--help"])
        assert code == 0, f"{family} help returned {code}"
    for action in ("load", "project"):
        code = run_next(gcta, work, f"help_pc_{action}", ["pc", action, "--help"])
        assert code == 0, f"pc {action} help returned {code}"
    assert not list(work.glob("*.log")), "help created a log file"

    def expect_usage(name, arguments):
        code = run_next(gcta, work, name, arguments)
        assert code == 2, f"{name}: expected exit 2, got {code}"
        assert not (work / f"{name}.log").exists(), f"{name}: usage error created a log"

    expect_usage("missing_out", ["ibc", "--bfile", work / "missing"])
    expect_usage("no_input", ["ibc", "--out", "no_input"])
    expect_usage("both_inputs", ["ibc", "--bfile", "one", "--mbfile", "two", "--out", "both_inputs"])
    expect_usage("fst_without_subpopu", ["fst", "--bfile", "data", "--out", "fst_without_subpopu"])
    expect_usage(
        "project_bad_count", ["pc", "project", "weights", "0", "--bfile", "data", "--out", "project_bad_count"]
    )
    expect_usage("nan_maf", ["ibc", "--bfile", "data", "--maf", "nan", "--out", "nan_maf"])
    expect_usage("inf_max_maf", ["pc", "load", "pcs", "--bfile", "data", "--max-maf", "inf", "--out", "inf_max_maf"])
    expect_usage("legacy_flag", ["ibc", "--bfile", "data", "--ibc-all", "--out", "legacy_flag"])
    expect_usage("unknown_action", ["pc", "adjust", "pcs", "--bfile", "data", "--out", "unknown_action"])
    expect_usage(
        "region_extract_conflict",
        [
            "ibc",
            "--bfile",
            "data",
            "--out",
            "region_extract_conflict",
            "--extract-snp",
            "rs1",
            "--extract-region-snp",
            "rs1",
            2,
        ],
    )
    expect_usage(
        "region_window_zero",
        ["ibc", "--bfile", "data", "--out", "region_window_zero", "--extract-region-snp", "rs1", 0],
    )
    dose, info = write_dosage_fixture(work / "input" / "dosage_errors", "mach")
    subpopu = work / "input" / "fst_subpopu.txt"
    subpopu.parent.mkdir(parents=True, exist_ok=True)
    subpopu.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
        encoding="utf-8",
    )
    expect_usage(
        "region_dosage_snp",
        [
            "fst",
            "--sub-popu",
            subpopu,
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_snp",
            "--extract-region-snp",
            "rs0",
            10,
        ],
    )
    expect_usage(
        "region_dosage_bp",
        [
            "fst",
            "--sub-popu",
            subpopu,
            "--dosage-mach",
            dose,
            info,
            "--out",
            "region_dosage_bp",
            "--exclude-region-bp",
            1,
            100,
            10,
        ],
    )
    # The shared dosage rules on fst: quality options require a dosage
    # source, and the chromosome filters are usage errors with one.
    expect_usage(
        "imput_rsq_without_dosage",
        ["fst", "--sub-popu", subpopu, "--bfile", "data", "--out", "imput_rsq_without_dosage", "--imput-rsq", 0.8],
    )
    expect_usage(
        "dosage_with_chr",
        ["fst", "--sub-popu", subpopu, "--dosage-mach", dose, info, "--out", "dosage_with_chr", "--chr", 1],
    )

    prefix, _ = make_polymorphic_fixture(work / "runtime")
    runtime_out = work / "runtime" / "missing_eigen"
    code = run_next(
        gcta,
        work / "runtime",
        "missing_eigen",
        ["pc", "load", "absent-pcs", "--bfile", prefix, "--out", runtime_out, "--threads", 1],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create a log"
    console = (work / "runtime" / "missing_eigen.console").read_text(encoding="utf-8")
    assert "cannot open the file" in console, console

    runtime_out = work / "runtime" / "unknown_snp"
    code = run_next(
        gcta,
        work / "runtime",
        "unknown_snp",
        ["ibc", "--bfile", prefix, "--extract-snp", "rs9999", "--out", runtime_out, "--threads", 1],
    )
    assert code == 1, f"unknown SNP: expected runtime exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "unknown SNP did not create a log"
    console = (work / "runtime" / "unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP" in console, console

    print("Passed typed population/PC error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI population/PC regression matrix")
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
    if args.scenario == "artifacts":
        check_artifacts(args.gcta, work)
    else:
        check_errors(args.gcta, work)
    print(f"Passed new-CLI population/PC scenario: {args.scenario}")


if __name__ == "__main__":
    main()
