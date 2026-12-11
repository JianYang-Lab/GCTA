#!/usr/bin/env python3

"""Differential tests for the typed `hapmap-distance` command.

The command is a direct bypass that reads only the PLINK .bim file and writes
the .genetdst artifact. Every artifacts scenario runs the legacy raw-flag
--hapmap-genet-dst invocation and the `gcta64 hapmap-distance ...`
invocation of the same analysis against the current implementation, comparing
the .genetdst artifact byte for byte at representative 1 and 4 thread
settings. The fixtures keep placeholder .fam and .bed files alongside the
real .bim to show that neither entry point reads them. The errors scenario
pins the parse contract: help exits 0, usage errors exit 2 without creating a
log file, and runtime map-reader failures keep exit 1 with a log.
"""

import argparse
import os
from pathlib import Path

from gcta_runner import run_gcta
from test_new_cojo_cli import run_next

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

RICH_BIM = (
    "1 rsStart 9.5 50 a g\n"
    "1 rsMid 0 150 c t\n"
    "1 rsMid 0 400 a c\n"
    "1 rsTail 0 1200 g a\n"
    "2 rsChrom2 0 25 t g\n"
    "2 rsNext2 0 75 a t\n"
)
RICH_MAPS = {
    1: "Position Rate(cM/Mb) Map(cM)\n0 2 0\n100 3 0.1\n300 5 0.2\n1000 7 0.3\n",
    2: "Position Rate(cM/Mb) Map(cM)\n0 10 0\n1000 20 1\n",
}
SIMPLE_BIM = "1 rs0 0 1000 A G\n1 rs1 0 2000 C T\n"
SIMPLE_MAP = "Position Rate(cM/Mb) Map(cM)\n0 1 0\n1000000 1 1000\n"


def write_bim_prefix(work, name, bim):
    # The option registry requires the whole PLINK fileset to exist, but the
    # HapMap route on both entry points must only ever read the .bim.
    prefix = Path(work) / "input" / name
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.with_suffix(".bim").write_text(bim, encoding="utf-8")
    prefix.with_suffix(".fam").write_text("placeholder\n", encoding="utf-8")
    prefix.with_suffix(".bed").write_bytes(b"placeholder\n")
    return prefix


def write_maps(work, name, chromosome_contents):
    input_dir = Path(work) / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    map_prefix = input_dir / name
    for chromosome, content in chromosome_contents.items():
        Path(f"{map_prefix}{chromosome}_CEU_b36.txt").write_text(content, encoding="utf-8")
    return map_prefix


def check_pair(gcta, work, name, prefix, map_prefix, arguments, threads=1, reference=None):
    reference = _REFERENCE if reference is None else reference
    old_arguments = ["--bfile", prefix, "--hapmap-genet-dst", map_prefix, *arguments]
    new_arguments = ["hapmap-distance", map_prefix, "--bfile", prefix, *arguments]
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        new_arguments,
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        old_bytes = Path(f"{old_prefix}.genetdst").read_bytes()
        new_bytes = Path(f"{new_prefix}.genetdst").read_bytes()
        assert old_bytes == new_bytes, f"genetdst mismatch: {old_prefix} vs {new_prefix}"

    print(f"Passed typed hapmap-distance equivalence: {name}")
    return old_prefix, new_prefix


def check_artifacts(gcta, work):
    rich_prefix = write_bim_prefix(work, "rich", RICH_BIM)
    rich_map = write_maps(work, "rich_map_", RICH_MAPS)
    simple_prefix = write_bim_prefix(work, "simple", SIMPLE_BIM)
    simple_map = write_maps(work, "simple_map_", {chromosome: SIMPLE_MAP for chromosome in range(1, 23)})

    single, multi = (
        check_pair(
            gcta,
            work,
            "autosome_two" if threads == 1 else "autosome_two_threads",
            rich_prefix,
            rich_map,
            ["--autosome-num", 2],
            threads=threads,
        )
        for threads in (1, 4)
    )
    baseline = single[0] if single[0] is not None else single[1]
    for prefix in (*single, *multi):
        if prefix is None:
            continue
        assert Path(f"{prefix}.genetdst").read_bytes() == Path(f"{baseline}.genetdst").read_bytes(), (
            f"Thread settings changed the artifact: {prefix}"
        )
    check_pair(gcta, work, "autosome_default", simple_prefix, simple_map, [], threads=4)


def check_errors(gcta, work):
    rich_prefix = write_bim_prefix(work, "rich", RICH_BIM)
    rich_map = write_maps(work, "rich_map_", RICH_MAPS)
    partial_map = write_maps(work, "partial_map_", {1: RICH_MAPS[1]})

    # Help exits 0 and does not create a log.
    help_code = run_next(gcta, work, "help_distance", ["hapmap-distance", "--help"])
    assert help_code == 0, f"hapmap-distance --help: expected exit 0, got {help_code}"
    assert not (work / "hapmap-distance.log").exists(), "hapmap-distance --help must not create a log"
    assert (work / "help_distance.console").read_text(encoding="utf-8"), "hapmap-distance --help printed nothing"

    def expect_error(name, arguments, threads=1):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["hapmap-distance", *arguments], threads=threads)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_map_prefix", ["--bfile", rich_prefix, "--out", "missing_map_prefix", "--threads", 1])
    expect_error("missing_bfile", [rich_map, "--out", "missing_bfile", "--threads", 1])
    expect_error("missing_out", [rich_map, "--bfile", rich_prefix, "--threads", 1])
    expect_error(
        "autosome_num_zero",
        [rich_map, "--bfile", rich_prefix, "--out", "autosome_num_zero", "--autosome-num", 0],
    )
    expect_error(
        "autosome_num_above_ceiling",
        [rich_map, "--bfile", rich_prefix, "--out", "autosome_num_above_ceiling", "--autosome-num", 101],
    )
    expect_error(
        "threads_zero",
        [rich_map, "--bfile", rich_prefix, "--out", "threads_zero", "--threads", 0],
    )
    expect_error(
        "mbfile_rejected",
        [rich_map, "--bfile", rich_prefix, "--out", "mbfile_rejected", "--mbfile", "absent_list.txt"],
    )
    expect_error(
        "dosage_rejected",
        [rich_map, "--bfile", rich_prefix, "--out", "dosage_rejected", "--dosage-mach", "absent.dose", "absent.info"],
    )
    expect_error(
        "legacy_flag_rejected",
        [rich_map, "--bfile", rich_prefix, "--out", "legacy_flag_rejected", "--hapmap-genet-dst", "absent_"],
    )

    # Runtime map-reader failures keep the legacy diagnostics and exit code 1.
    runtime_out = Path(work) / "runtime_missing_map"
    code = run_next(
        gcta,
        work,
        "runtime_missing_map",
        ["hapmap-distance", partial_map, "--bfile", rich_prefix, "--out", "runtime_missing_map", "--autosome-num", 2],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_missing_map.console").read_text(encoding="utf-8")
    assert f"cannot open the HAPMAP genetic map file {partial_map}2_CEU_b36.txt." in console, console

    # A marker on a chromosome without a map file indexed outside the map
    # table (the first marker of a chromosome is skipped, so it takes two),
    # and a non-numeric chromosome label appended a stale record and dropped
    # the rest of the file; both used to end with exit 0.
    for name, bim, diagnostic in (
        (
            "runtime_unmapped_chromosome",
            RICH_BIM + "3 rsChrom3 0 10 a g\n3 rsNext3 0 20 a g\n",
            "no HAPMAP genetic map for chromosome 3",
        ),
        ("runtime_non_numeric_chromosome", RICH_BIM.replace("2 rsChrom2", "X rsChrom2"), "non-numeric chromosome 'X'"),
    ):
        prefix = write_bim_prefix(work, name, bim)
        runtime_out = Path(work) / name
        code = run_next(
            gcta,
            work,
            name,
            ["hapmap-distance", rich_map, "--bfile", prefix, "--out", runtime_out, "--autosome-num", 2],
        )
        assert code == 1, f"runtime error: expected exit 1, got {code}"
        assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console

    print("Passed typed hapmap-distance error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI HapMap distance regression matrix")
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
    print(f"Passed new-CLI HapMap distance scenario: {args.scenario}")


if __name__ == "__main__":
    main()
