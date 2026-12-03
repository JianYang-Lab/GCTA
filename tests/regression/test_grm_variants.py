#!/usr/bin/env python3

import argparse
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("keep_remove", "partition_errors", "cutoff_without_counts", "prune_value")


def make_fixture(work, sample_count=8, marker_count=12):
    prefix = Path(work) / "input" / "synthetic"
    ids = write_plink(prefix, synthetic_markers(sample_count, marker_count))
    return prefix, ids


def make_grm(gcta, work, name="source"):
    prefix, ids = make_fixture(work)
    grm = run_gcta(gcta, work, name, ["--bfile", prefix, "--make-grm"])
    return grm, ids


def expect_v2_error(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    try:
        expect_error(gcta, work, name, arguments)
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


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
        ["--grm", grm, "--keep", keep, "--remove", remove, "--make-bK", 0.99],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Get 5 samples from list" in log
    assert "Get 1 samples from list" in log
    assert "Accepted options:" not in log

    expected_ids = "".join(f"{id_rows[index][0]}\t{id_rows[index][1]}\n" for index in kept)
    assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == expected_ids
    assert len(kept) == 4
    return output


def check_partition_errors(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    cases = (
        ("non_integer", ["--make-grm-part", "abc", 1], "can only deal with integer value."),
        ("zero_parts", ["--make-grm-part", 0, 1], "arguments should be >= 1"),
        ("part_before_total", ["--make-grm-part", 1, 2], "can't be smaller than the 2nd parameter"),
        (
            "missing_argument",
            ["--make-grm-part", 2],
            "takes two arguments: the number of total parts and the part number",
        ),
    )
    for name, arguments, diagnostic in cases:
        expect_v2_error(
            gcta,
            work / "errors",
            name,
            ["--bfile", prefix, *arguments],
            diagnostic,
        )


def check_cutoff_without_counts(gcta, work):
    work = Path(work)
    grm, _ = make_grm(gcta, work, "no_counts_source")
    Path(f"{grm}.grm.N.bin").unlink()
    output = run_gcta(gcta, work, "pruned", ["--grm", grm, "--make-grm", "--grm-cutoff", 0.05])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "There is no" in log
    assert Path(f"{output}.grm.bin").exists()
    assert not Path(f"{output}.grm.N.bin").exists()
    assert Path(f"{output}.grm.id").stat().st_size > 0
    return output


def check_prune_value(gcta, work):
    work = Path(work)
    grm, _ = make_grm(gcta, work, "value_source")
    direct = run_gcta(gcta, work, "direct", ["--grm", grm, "--make-bK-sparse", 0.05])
    valued = run_gcta(gcta, work, "valued", ["--grm", grm, "--make-bK-sparse", 0.05, 0.5])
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
    args = parser.parse_args()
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
