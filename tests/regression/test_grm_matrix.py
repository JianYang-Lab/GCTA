#!/usr/bin/env python3

import argparse
import shutil
from pathlib import Path

from gcta_runner import assert_floats_close, read_floats, read_table, run_gcta
from plink import expected_grm, synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("grm_operations", "grm_errors", "grm_manipulation_errors")


def make_fixture(work, sample_count=8, marker_count=12):
    prefix = Path(work) / "input" / "synthetic"
    ids = write_plink(prefix, synthetic_markers(sample_count, marker_count))
    return prefix, ids


def make_grm(gcta, work, name, prefix, extra=()):
    return run_gcta(gcta, work, name, ["--bfile", prefix, "--make-grm", *extra])


def expect_v2_error(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    try:
        expect_error(gcta, work, name, arguments)
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def read_id_lines(prefix):
    return [line.split() for line in Path(f"{prefix}.grm.id").read_text(encoding="utf-8").splitlines()]


def check_operations(gcta, work):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=12)
    prefix, ids = make_fixture(work)
    full = make_grm(gcta, work, "full", prefix)

    subset_markers = markers[:7]
    subset_prefix = work / "input" / "subset"
    write_plink(subset_prefix, subset_markers)
    subset = make_grm(gcta, work, "subset", subset_prefix)

    # Subtraction recovers the GRM of the markers that only the first GRM saw.
    list_file = work / "subtract.txt"
    list_file.write_text(f"{full}\n{subset}\n", encoding="utf-8")
    subtracted = run_gcta(gcta, work, "subtracted", ["--mgrm", list_file, "--subtract-grm"])
    complement_values, complement_counts = expected_grm(markers[7:], 0)
    assert_floats_close(read_floats(f"{subtracted}.grm.bin"), complement_values, f"{subtracted}.grm.bin")
    assert_floats_close(read_floats(f"{subtracted}.grm.N.bin"), complement_counts, f"{subtracted}.grm.N.bin")
    assert read_id_lines(subtracted) == read_id_lines(full)

    # Unify aligns GRMs with partly different sample sets and honours --keep/--remove.
    keep = work / "keep.txt"
    keep_rows = [line.split() for line in Path(f"{subset}.grm.id").read_text(encoding="utf-8").splitlines()][:6]
    keep.write_text("".join(f"{row[0]}\t{row[1]}\n" for row in keep_rows), encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text(f"{keep_rows[0][0]}\t{keep_rows[0][1]}\n", encoding="utf-8")
    unified_list = work / "unify.txt"
    unified_list.write_text(f"{full}\n{subset}\n", encoding="utf-8")
    unified_work = work / "unify_work"
    unified_work.mkdir(parents=True, exist_ok=True)
    run_gcta(
        gcta,
        unified_work,
        "unified",
        ["--mgrm", unified_list, "--unify-grm", "--keep", keep, "--remove", remove],
    )
    expected_ids = [row for row in keep_rows if row != keep_rows[0]]
    # unify_grm concatenates the output directory and the input basename.
    unified_full = Path(f"{unified_work}full_unified")
    unified_subset = Path(f"{unified_work}subset_unified")
    for unified_prefix in (unified_full, unified_subset):
        assert read_id_lines(unified_prefix) == expected_ids
        assert Path(f"{unified_prefix}.grm.bin").stat().st_size == len(expected_ids) * (len(expected_ids) + 1) // 2 * 4

    # Dense and sparse pruning with a custom value, details and singleton output.
    cutoff = run_gcta(
        gcta,
        work,
        "cutoff",
        ["--grm", full, "--make-grm", "--grm-cutoff", 0.05],
    )
    original_ids = read_id_lines(full)
    cutoff_rows = read_id_lines(cutoff)
    assert len(cutoff_rows) <= len(original_ids)
    assert Path(f"{cutoff}.grm.bin").stat().st_size == len(cutoff_rows) * (len(cutoff_rows) + 1) // 2 * 4
    assert Path(f"{cutoff}.grm.N.bin").stat().st_size == Path(f"{cutoff}.grm.bin").stat().st_size

    detailed = run_gcta(
        gcta,
        work,
        "detailed",
        ["--grm", full, "--make-grm", "--grm-cutoff", 0.05, "--cutoff-detail"],
    )
    assert Path(f"{detailed}.family.txt").exists()
    assert Path(f"{detailed}.singleton.txt").exists()

    singleton = run_gcta(
        gcta,
        work,
        "singleton",
        ["--grm", full, "--make-grm", "--grm-singleton", 0.05],
    )
    log = Path(f"{singleton}.log").read_text(encoding="utf-8")
    assert "Pruned singleton IDs have been saved" in log
    assert Path(f"{singleton}.singleton.txt").exists()
    assert not Path(f"{singleton}.grm.bin").exists()

    singleton_detail = run_gcta(
        gcta,
        work,
        "singleton_detail",
        ["--grm", full, "--grm-singleton", 0.05, "--cutoff-detail"],
    )
    assert Path(f"{singleton_detail}.family.txt").exists()
    assert Path(f"{singleton_detail}.singleton.txt").exists()
    assert not Path(f"{singleton_detail}.grm.bin").exists()

    dense = run_gcta(
        gcta,
        work,
        "dense",
        ["--grm", full, "--make-bK", 0.05, 0.25],
    )
    assert Path(f"{dense}.grm.bin").exists()
    assert Path(f"{dense}.grm.N.bin").stat().st_size == Path(f"{dense}.grm.bin").stat().st_size

    sparse = run_gcta(
        gcta,
        work,
        "sparse",
        ["--grm", full, "--make-bK-sparse", 0.05, 0.25],
    )
    sparse_rows = [line.split() for line in Path(f"{sparse}.grm.sp").read_text().splitlines()]
    assert sparse_rows and all(float(row[2]) == 0.25 for row in sparse_rows)

    # Thresholded sparse output from a genotype GRM, and the MTD weighting.
    genotype_sparse = run_gcta(
        gcta,
        work,
        "genotype_sparse",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.0],
    )
    assert Path(f"{genotype_sparse}.grm.sp").exists()
    assert not Path(f"{genotype_sparse}.grm.N.bin").exists()
    sparse_values = [float(row.split()[2]) for row in Path(f"{genotype_sparse}.grm.sp").read_text().splitlines()]
    assert sparse_values and all(value > 0.0 for value in sparse_values)

    for algorithm in (0, 1):
        weighted = run_gcta(
            gcta,
            work,
            f"algorithm_{algorithm}",
            ["--bfile", prefix, "--make-grm", "--make-grm-alg", algorithm],
        )
        assert Path(f"{weighted}.grm.bin").exists()

    # Many more parts than samples triggers the fallback warning.
    run_gcta(
        gcta,
        work,
        "many_parts",
        ["--bfile", prefix, "--make-grm-part", 20, 1],
    )
    part_logs = sorted(work.glob("many_parts.part_*.log"))
    assert part_logs, "Missing partition log"
    log = part_logs[0].read_text(encoding="utf-8")
    assert "Subset 1/20" in log
    assert sorted(work.glob("many_parts.part_20_01.grm.id"))

    # Explicit partitions cover both sides of the partition calculation.
    for parts in (2, 3):
        for part in range(1, parts + 1):
            name = f"part_{parts}_{part}"
            run_gcta(gcta, work, name, ["--bfile", prefix, "--make-grm-part", parts, part])
            outputs = sorted(work.glob(f"{name}.part_*.grm.bin"))
            assert len(outputs) == 1, outputs
            assert read_id_lines(Path(str(outputs[0])[: -len(".grm.bin")]))

    # X-chromosome and dominance GRMs.
    x_markers = [markers[index] for index in range(len(markers))]
    x_prefix = work / "input" / "xchr"
    write_plink(x_prefix, x_markers, chromosomes=[1, 2, "X", "X", 3, 4, 5, 6, 7, 8, 9, 10])
    x_grm = run_gcta(gcta, work, "xchr", ["--bfile", x_prefix, "--make-grm-xchr"])
    assert Path(f"{x_grm}.grm.bin").stat().st_size == 8 * 9 // 2 * 4

    dominance = run_gcta(gcta, work, "dominance", ["--bfile", prefix, "--make-grm-d"])
    assert Path(f"{dominance}.d.grm.bin").exists()
    dominance_mtd = run_gcta(gcta, work, "dominance_mtd", ["--bfile", prefix, "--make-grm-d", "--make-grm-alg", 1])
    assert Path(f"{dominance_mtd}.d.grm.bin").exists()
    return full


def check_errors(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    full = make_grm(gcta, work, "source", prefix)
    cases = (
        ("grm_multiple", ["--grm", full, full, "--make-grm", "--grm-cutoff", 0.05], "can't handle multiple GRM files"),
        ("same_in_out", ["--grm", full, "--make-grm", "--grm-cutoff", 0.05], "not allowed to have the same file name"),
        (
            "cutoff_multiple",
            ["--grm", full, "--make-grm", "--grm-cutoff", 0.05, 0.1],
            "can't deal with more than one value",
        ),
        (
            "singleton_multiple",
            ["--grm", full, "--make-grm", "--grm-singleton", 0.05, 0.1],
            "can't deal with more than one value",
        ),
        ("make_bk_without_grm", ["--bfile", prefix, "--make-bK", 0.05], "can't find the --grm flag"),
        ("make_bk_sparse_without_grm", ["--bfile", prefix, "--make-bK-sparse", 0.05], "can't find the --grm flag"),
        ("make_bk_three_values", ["--grm", full, "--make-bK", 0.05, 1, 2], "more than one value"),
        ("part_non_integer_d", ["--bfile", prefix, "--make-grm-d-part", "abc", 1], "can only deal with integer value"),
        ("part_zero_xchr", ["--bfile", prefix, "--make-grm-xchr-part", 0, 1], "arguments should be >= 1"),
        (
            "part_negative",
            ["--bfile", prefix, "--make-grm-part", -1, 1],
            "arguments should be >= 1",
        ),
        (
            "chr_part_missing",
            ["--bfile", prefix, "--make-grm-xchr-part", 2],
            "takes two arguments",
        ),
        ("cutoff_without_grm", ["--bfile", prefix, "--make-grm", "--grm-cutoff", 0.05], None),
    )
    for name, arguments, diagnostic in cases:
        if diagnostic is None:
            # Without --grm the cutoff flag is ignored and the GRM is generated normally.
            output = run_gcta(gcta, work, name, arguments)
            assert Path(f"{output}.grm.bin").exists()
            continue
        if name == "same_in_out":
            arguments = [*arguments, "--out", full]
        expect_v2_error(gcta, work / "errors", name, arguments, diagnostic)

    # An unreadable keep list cannot be validated at option parsing time for --grm.
    missing_keep = work / "missing.keep"
    expect_v2_error(
        gcta,
        work / "errors",
        "missing_keep",
        ["--grm", full, "--make-bK-sparse", 0.05, "--keep", missing_keep],
        "not found",
    )

    # Source GRM corruption.
    damaged = work / "damaged"
    damaged.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(f"{full}.grm.id", damaged.with_suffix(".grm.id"))
    Path(f"{damaged}.grm.bin").write_bytes(Path(f"{full}.grm.bin").read_bytes()[:-4])
    shutil.copyfile(f"{full}.grm.N.bin", damaged.with_suffix(".grm.N.bin"))
    expect_v2_error(
        gcta,
        work / "errors",
        "grm_size_mismatch",
        ["--grm", damaged, "--make-grm", "--grm-cutoff", 0.05],
        "do not match",
    )

    missing = work / "missing_grm"
    shutil.copyfile(f"{full}.grm.id", missing.with_suffix(".grm.id"))
    expect_v2_error(
        gcta,
        work / "errors",
        "grm_missing_bin",
        ["--grm", missing, "--make-grm", "--grm-cutoff", 0.05],
        "can't open",
    )

    # Pruning with a corrupted GRM.N file stops after writing the GRM values.
    truncated = work / "truncated"
    shutil.copyfile(f"{full}.grm.id", truncated.with_suffix(".grm.id"))
    shutil.copyfile(f"{full}.grm.bin", truncated.with_suffix(".grm.bin"))
    Path(f"{truncated}.grm.N.bin").write_bytes(b"")
    output = run_gcta(gcta, work, "truncated_N", ["--grm", truncated, "--make-bK", 0.05])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Reading GRM N failed" in log
    assert "Stop pruning the GRM N" in log


def check_manipulation_errors(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    first = make_grm(gcta, work, "first", prefix)
    second_prefix = work / "input" / "second"
    write_plink(second_prefix, synthetic_markers(sample_count=8, marker_count=10))
    second = make_grm(gcta, work, "second", second_prefix)

    # Different identifiers in the two GRMs.
    renamed = work / "renamed"
    shutil.copyfile(f"{second}.grm.bin", renamed.with_suffix(".grm.bin"))
    shutil.copyfile(f"{second}.grm.N.bin", renamed.with_suffix(".grm.N.bin"))
    rows = read_table(f"{second}.grm.id")
    Path(f"{renamed}.grm.id").write_text(
        "".join(f"{'F9' if index == 2 else row[0]}\t{row[1]}\n" for index, row in enumerate(rows)),
        encoding="utf-8",
    )
    mismatched = work / "mismatched.txt"
    mismatched.write_text(f"{first}\n{renamed}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "mismatched_subtract",
        ["--mgrm", mismatched, "--subtract-grm"],
        "not same",
    )

    # Invalid list contents.
    single = work / "single.txt"
    single.write_text(f"{first}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "unify_single",
        ["--mgrm", single, "--unify-grm"],
        "not enough valid GRMs",
    )
    expect_v2_error(
        gcta,
        work / "errors",
        "subtract_single",
        ["--mgrm", single, "--subtract-grm"],
        "only 2 GRMs are supported",
    )
    bad_entry = work / "bad_entry.txt"
    bad_entry.write_text(f"{first}\n{work / 'absent'}\n{second}\n", encoding="utf-8")
    for operation in ("--subtract-grm", "--unify-grm"):
        expect_v2_error(
            gcta,
            work / "errors",
            f"bad_entry{operation}",
            ["--mgrm", bad_entry, operation],
            "can't read GRM",
        )

    three = work / "three.txt"
    three.write_text(f"{first}\n{second}\n{first}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "subtract_three",
        ["--mgrm", three, "--subtract-grm"],
        "only 2 GRMs are supported",
    )

    # Wrong file sizes for each of the four subtraction inputs.
    for label, suffix in (("grm1", ".grm.bin"), ("grmN1", ".grm.N.bin"), ("grm2", ".grm.bin"), ("grmN2", ".grm.N.bin")):
        source = first if label.endswith("1") else second
        broken = work / f"size_{label}"
        broken.mkdir(parents=True, exist_ok=True)
        for copy_suffix in (".grm.id", ".grm.bin", ".grm.N.bin"):
            shutil.copyfile(f"{source}{copy_suffix}", broken.with_suffix(copy_suffix))
        target = broken.with_suffix(suffix)
        target.write_bytes(target.read_bytes()[:-4])
        list_file = work / f"size_{label}.txt"
        entries = [str(broken) if entry == source else str(entry) for entry in (first, second)]
        list_file.write_text("".join(f"{entry}\n" for entry in entries), encoding="utf-8")
        expect_v2_error(
            gcta,
            work / "errors",
            f"size_{label}",
            ["--mgrm", list_file, "--subtract-grm"],
            "is not correct",
        )


def main():
    parser = argparse.ArgumentParser(description="GCTA additional GRM branch regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "grm_operations":
        check_operations(args.gcta, work)
    elif args.scenario == "grm_errors":
        check_errors(args.gcta, work)
    else:
        check_manipulation_errors(args.gcta, work)
    print(f"Passed GRM matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
