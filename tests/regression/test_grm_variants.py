#!/usr/bin/env python3

"""GRM existing-file and partition edge scenarios on the typed commands.

Happy paths run `grm build`, `grm prune-big-k` and `grm cutoff`; the retired
raw spellings still run on the pinned legacy reference binary (configured via
--reference or GCTA_LEGACY_REFERENCE) for a byte comparison of the primary
artifacts, skipped with a notice when no reference is configured. The
partition-error rows pin the typed usage contract: invalid combinations exit
2 before a log exists instead of the retired raw-parser diagnostics.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink

SCENARIOS = ("keep_remove", "partition_errors", "cutoff_without_counts", "prune_value")

_REFERENCE = None


def make_fixture(work, sample_count=8, marker_count=12):
    prefix = Path(work) / "input" / "synthetic"
    ids = write_plink(prefix, synthetic_markers(sample_count, marker_count))
    return prefix, ids


def make_grm(gcta, work, name="source"):
    """Feeds the scenarios with the typed v2 builder: the original rows were
    the bare `--make-grm` trigger, not a legacy-only construction spelling."""
    prefix, ids = make_fixture(work)
    output = run_gcta(
        gcta,
        work,
        name,
        ["grm", "build", "--bfile", prefix, "--part", "1", "1"],
        thread_flag="--threads",
    )
    if _REFERENCE:
        legacy = run_gcta(_REFERENCE, work, f"{name}_legacy", ["--bfile", prefix, "--make-grm"])
        for suffix in ("grm.id", "grm.bin", "grm.N.bin"):
            assert Path(f"{legacy}.{suffix}").read_bytes() == Path(f"{output}.part_1_1.{suffix}").read_bytes(), (
                f"Artifact mismatch for {name} {suffix}"
            )
    return Path(f"{output}.part_1_1"), ids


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


def check_keep_remove(gcta, work):
    work = Path(work)
    grm, ids = make_grm(gcta, work)
    id_rows = [line.split() for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    keep_rows = list(reversed(id_rows[1:6]))
    removed = keep_rows[2]
    kept = [index for index, row in enumerate(id_rows) if row in keep_rows and row != removed]

    keep = work / "keep.txt"
    keep.write_text("".join(f"{row[0]}\t{row[1]}\n" for row in keep_rows), encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text(f"{removed[0]}\t{removed[1]}\n", encoding="utf-8")

    output = run_gcta(
        gcta,
        work,
        "subset",
        ["grm", "prune-big-k", "--grm", grm, "--threshold", 0.99, "--keep", keep, "--remove", remove],
        thread_flag="--threads",
    )
    if _REFERENCE:
        legacy = run_gcta(
            _REFERENCE,
            work,
            "subset_legacy",
            ["--grm", grm, "--keep", keep, "--remove", remove, "--make-bK", 0.99, "--save-ram"],
        )
        for suffix in ("grm.id", "grm.bin", "grm.N.bin"):
            assert Path(f"{legacy}.{suffix}").read_bytes() == Path(f"{output}.{suffix}").read_bytes(), (
                f"Artifact mismatch for subset {suffix}"
            )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "5 individuals are kept from" in log
    assert "1 individuals are removed from" in log
    assert "Accepted options:" not in log

    expected_ids = "".join(f"{id_rows[index][0]}\t{id_rows[index][1]}\n" for index in kept)
    assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == expected_ids
    assert len(kept) == 4
    return output


def check_partition_errors(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    cases = (
        ("non_integer", ["abc", 1]),
        ("zero_parts", [0, 1]),
        ("part_before_total", [1, 2]),
        ("missing_argument", [2]),
    )
    for name, part_arguments in cases:
        expect_usage_error(
            gcta,
            work / "errors",
            name,
            ["grm", "build", "--bfile", prefix, "--part", *part_arguments, "--out", work / "errors" / name],
        )


def check_cutoff_without_counts(gcta, work):
    work = Path(work)
    grm, _ = make_grm(gcta, work, "no_counts_source")
    Path(f"{grm}.grm.N.bin").unlink()
    output = run_gcta(
        gcta,
        work,
        "pruned",
        ["grm", "cutoff", "--grm", grm, "--grm-cutoff", 0.05],
        thread_flag="--threads",
    )
    if _REFERENCE:
        legacy = run_gcta(_REFERENCE, work, "pruned_legacy", ["--grm", grm, "--make-grm", "--grm-cutoff", 0.05])
        for suffix in ("grm.id", "grm.bin"):
            assert Path(f"{legacy}.{suffix}").read_bytes() == Path(f"{output}.{suffix}").read_bytes(), (
                f"Artifact mismatch for pruned {suffix}"
            )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "There is no" in log
    assert Path(f"{output}.grm.bin").exists()
    assert not Path(f"{output}.grm.N.bin").exists()
    assert Path(f"{output}.grm.id").stat().st_size > 0
    return output


def check_prune_value(gcta, work):
    work = Path(work)
    grm, _ = make_grm(gcta, work, "value_source")
    direct = run_gcta(
        gcta,
        work,
        "direct",
        ["grm", "prune-big-k", "--grm", grm, "--threshold", 0.05, "--sparse"],
        thread_flag="--threads",
    )
    valued = run_gcta(
        gcta,
        work,
        "valued",
        ["grm", "prune-big-k", "--grm", grm, "--threshold", 0.05, "--sparse", "--set-value", 0.5],
        thread_flag="--threads",
    )
    if _REFERENCE:
        direct_legacy = run_gcta(_REFERENCE, work, "direct_legacy", ["--grm", grm, "--make-bK-sparse", 0.05])
        valued_legacy = run_gcta(
            _REFERENCE,
            work,
            "valued_legacy",
            ["--grm", grm, "--make-bK-sparse", 0.05, 0.5],
        )
        assert Path(f"{direct_legacy}.grm.sp").read_bytes() == Path(f"{direct}.grm.sp").read_bytes()
        assert Path(f"{valued_legacy}.grm.sp").read_bytes() == Path(f"{valued}.grm.sp").read_bytes()
    direct_rows = [line.split() for line in Path(f"{direct}.grm.sp").read_text().splitlines()]
    valued_rows = [line.split() for line in Path(f"{valued}.grm.sp").read_text().splitlines()]
    assert len(direct_rows) > 8
    assert len(direct_rows) == len(valued_rows)
    for direct_row, valued_row in zip(direct_rows, valued_rows, strict=False):
        assert direct_row[:2] == valued_row[:2]
        assert float(direct_row[2]) > 0.05
        assert float(valued_row[2]) == 0.5
    return valued


def main():
    parser = argparse.ArgumentParser(description="GCTA GRM existing-file and partition edge regression tests")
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
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work)
    if args.scenario == "keep_remove":
        check_keep_remove(args.gcta, work)
    elif args.scenario == "partition_errors":
        check_partition_errors(args.gcta, work)
    elif args.scenario == "cutoff_without_counts":
        check_cutoff_without_counts(args.gcta, work)
    else:
        check_prune_value(args.gcta, work)
    print(f"Passed GRM variant regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
