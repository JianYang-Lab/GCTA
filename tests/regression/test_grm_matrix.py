#!/usr/bin/env python3

"""Additional GRM branch scenarios on the typed `grm` command tree.

Every operation runs through its typed entry (`grm build`, `grm cutoff`,
`grm singleton`, `grm prune-big-k`, `grm subtract`, `grm unify`); the retired
raw spellings only run on the pinned legacy reference binary when one is
configured via --reference or GCTA_LEGACY_REFERENCE, and their primary
artifacts must match the typed run byte for byte. Without a reference the
legacy side is skipped with an explicit notice and only the typed side runs.
The independent numerical oracles (subtraction complements, prune values,
partition joins) and every runtime diagnostic of the shared GRM modules stay
unchanged; invalid combinations that the raw parser rejected after the banner
are now typed usage errors that exit 2 before a log exists.
"""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from gcta_runner import assert_floats_close, read_floats, read_table, run_gcta
from plink import expected_grm, synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("grm_operations", "grm_errors", "grm_manipulation_errors")

_REFERENCE = None

BUILD_ARTIFACTS = ("grm.id", "grm.bin", "grm.N.bin")


def make_fixture(work, sample_count=8, marker_count=12):
    prefix = Path(work) / "input" / "synthetic"
    ids = write_plink(prefix, synthetic_markers(sample_count, marker_count))
    return prefix, ids


def make_grm(gcta, work, name, prefix, extra=()):
    return run_gcta(
        gcta,
        work,
        name,
        ["grm", "build", "--bfile", prefix, *extra],
        thread_flag="--threads",
    )


def bare_build(gcta, work, name, prefix, extra=()):
    """The typed v2 builder for one bare raw `--make-grm*` row."""
    return make_grm(gcta, work, name, prefix, ("--part", "1", "1", *extra))


def bare_compare(name, legacy_arguments, typed_prefix, work, dominance=False):
    """Compares one bare raw row on the reference against its typed v2 build."""
    if not _REFERENCE:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
        return
    legacy = run_gcta(_REFERENCE, work, f"{name}_legacy", legacy_arguments)
    stem = "d.grm.bin" if dominance else "grm.bin"
    assert Path(f"{legacy}.{stem}").read_bytes() == Path(f"{typed_prefix}.{stem}").read_bytes(), (
        f"Artifact mismatch for {name} {stem}"
    )


def run_legacy(name, arguments, work):
    """Runs one retired raw spelling on the pinned reference binary."""
    if not _REFERENCE:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
        return None
    return run_gcta(_REFERENCE, work, f"{name}_legacy", arguments)


def assert_artifacts_equal(old_prefix, new_prefix, suffixes):
    if old_prefix is None:
        return
    for suffix in suffixes:
        old_bytes = Path(f"{old_prefix}.{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}.{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"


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
    prefix = make_fixture(work)[0]
    full = bare_build(gcta, work, "full", prefix)
    bare_compare("full", ["--bfile", prefix, "--make-grm"], f"{full}.part_1_1", work)
    full_grm = f"{full}.part_1_1"

    subset_markers = markers[:7]
    subset_prefix = work / "input" / "subset"
    write_plink(subset_prefix, subset_markers)
    subset = bare_build(gcta, work, "subset", subset_prefix)
    bare_compare("subset", ["--bfile", subset_prefix, "--make-grm"], f"{subset}.part_1_1", work)
    subset_grm = f"{subset}.part_1_1"

    # Subtraction recovers the GRM of the markers that only the first GRM saw.
    list_file = work / "subtract.txt"
    list_file.write_text(f"{full_grm}\n{subset_grm}\n", encoding="utf-8")
    subtracted = run_gcta(gcta, work, "subtracted", ["grm", "subtract", "--mgrm", list_file], thread_flag="--threads")
    assert_artifacts_equal(
        run_legacy("subtracted", ["--mgrm", list_file, "--subtract-grm"], work), subtracted, BUILD_ARTIFACTS
    )
    complement_values, complement_counts = expected_grm(markers[7:], 0)
    assert_floats_close(read_floats(f"{subtracted}.grm.bin"), complement_values, f"{subtracted}.grm.bin")
    assert_floats_close(read_floats(f"{subtracted}.grm.N.bin"), complement_counts, f"{subtracted}.grm.N.bin")
    assert read_id_lines(subtracted) == read_id_lines(full_grm)

    # Unify aligns GRMs with partly different sample sets and honours --keep/--remove.
    keep = work / "keep.txt"
    keep_rows = [line.split() for line in Path(f"{subset_grm}.grm.id").read_text(encoding="utf-8").splitlines()][:6]
    keep.write_text("".join(f"{row[0]}\t{row[1]}\n" for row in keep_rows), encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text(f"{keep_rows[0][0]}\t{keep_rows[0][1]}\n", encoding="utf-8")
    unified_list = work / "unify.txt"
    unified_list.write_text(f"{full_grm}\n{subset_grm}\n", encoding="utf-8")
    unified_work = work / "unify_work"
    unified_work.mkdir(parents=True, exist_ok=True)
    run_gcta(
        gcta,
        unified_work,
        "unified",
        ["grm", "unify", "--mgrm", unified_list, "--keep", keep, "--remove", remove],
        thread_flag="--threads",
    )
    legacy_unified = run_legacy(
        "unified", ["--mgrm", unified_list, "--unify-grm", "--keep", keep, "--remove", remove], unified_work
    )
    expected_ids = [row for row in keep_rows if row != keep_rows[0]]
    # Unified outputs are written into the output directory under the input basename.
    unified_full = unified_work / "full.part_1_1_unified"
    unified_subset = unified_work / "subset.part_1_1_unified"
    for unified_prefix in (unified_full, unified_subset):
        assert read_id_lines(unified_prefix) == expected_ids
        assert Path(f"{unified_prefix}.grm.bin").stat().st_size == len(expected_ids) * (len(expected_ids) + 1) // 2 * 4
    if legacy_unified is not None:
        # The pinned reference concatenates the output directory and the input
        # stem without a path separator, so its artifacts land at the quirky
        # name below; the typed runner writes the same content at the proper
        # joined path.
        legacy_dir = str(legacy_unified.parent)
        for basename in ("full.part_1_1", "subset.part_1_1"):
            for suffix in ("grm.id", "grm.bin"):
                legacy_path = Path(f"{legacy_dir}{basename}_{legacy_unified.name}.{suffix}")
                typed_path = unified_work / f"{basename}_unified.{suffix}"
                assert legacy_path.read_bytes() == typed_path.read_bytes(), f"Unify mismatch: {typed_path}"

    # Dense and sparse pruning with a custom value, details and singleton output.
    cutoff = run_gcta(
        gcta,
        work,
        "cutoff",
        ["grm", "cutoff", "--grm", full_grm, "--grm-cutoff", 0.05],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("cutoff", ["--grm", full_grm, "--make-grm", "--grm-cutoff", 0.05], work), cutoff, BUILD_ARTIFACTS
    )
    original_ids = read_id_lines(full_grm)
    cutoff_rows = read_id_lines(cutoff)
    assert len(cutoff_rows) <= len(original_ids)
    assert Path(f"{cutoff}.grm.bin").stat().st_size == len(cutoff_rows) * (len(cutoff_rows) + 1) // 2 * 4
    assert Path(f"{cutoff}.grm.N.bin").stat().st_size == Path(f"{cutoff}.grm.bin").stat().st_size

    detailed = run_gcta(
        gcta,
        work,
        "detailed",
        ["grm", "cutoff", "--grm", full_grm, "--grm-cutoff", 0.05, "--cutoff-detail"],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("detailed", ["--grm", full_grm, "--make-grm", "--grm-cutoff", 0.05, "--cutoff-detail"], work),
        detailed,
        (*BUILD_ARTIFACTS, "family.txt", "singleton.txt"),
    )
    assert Path(f"{detailed}.family.txt").exists()
    assert Path(f"{detailed}.singleton.txt").exists()

    singleton = run_gcta(
        gcta,
        work,
        "singleton",
        ["grm", "singleton", "--grm", full_grm, "0.05"],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("singleton", ["--grm", full_grm, "--make-grm", "--grm-singleton", 0.05], work),
        singleton,
        ("family.txt", "singleton.txt"),
    )
    log = Path(f"{singleton}.log").read_text(encoding="utf-8")
    assert "Pruned singleton IDs have been saved" in log
    assert Path(f"{singleton}.singleton.txt").exists()
    assert not Path(f"{singleton}.grm.bin").exists()

    # The typed singleton command always writes the detail files; the raw
    # spelling needed the separate --cutoff-detail trigger for the same set.
    singleton_detail = run_gcta(
        gcta,
        work,
        "singleton_detail",
        ["grm", "singleton", "--grm", full_grm, "0.05"],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("singleton_detail", ["--grm", full_grm, "--grm-singleton", 0.05, "--cutoff-detail"], work),
        singleton_detail,
        ("family.txt", "singleton.txt"),
    )
    assert Path(f"{singleton_detail}.family.txt").exists()
    assert Path(f"{singleton_detail}.singleton.txt").exists()
    assert not Path(f"{singleton_detail}.grm.bin").exists()

    dense = run_gcta(
        gcta,
        work,
        "dense",
        ["grm", "prune-big-k", "--grm", full_grm, "--threshold", 0.05, "--set-value", 0.25],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("dense", ["--grm", full_grm, "--make-bK", 0.05, 0.25], work), dense, ("grm.bin", "grm.N.bin")
    )
    assert Path(f"{dense}.grm.bin").exists()
    assert Path(f"{dense}.grm.N.bin").stat().st_size == Path(f"{dense}.grm.bin").stat().st_size

    sparse = run_gcta(
        gcta,
        work,
        "sparse",
        ["grm", "prune-big-k", "--grm", full_grm, "--threshold", 0.05, "--sparse", "--set-value", 0.25],
        thread_flag="--threads",
    )
    assert_artifacts_equal(
        run_legacy("sparse", ["--grm", full_grm, "--make-bK-sparse", 0.05, 0.25], work), sparse, ("grm.sp",)
    )
    sparse_rows = [line.split() for line in Path(f"{sparse}.grm.sp").read_text().splitlines()]
    assert sparse_rows and all(float(row[2]) == 0.25 for row in sparse_rows)

    # Thresholded sparse output from a genotype GRM, and the MTD weighting.
    genotype_sparse = make_grm(gcta, work, "genotype_sparse", prefix, ("--sparse-cutoff", "0.0"))
    assert_artifacts_equal(
        run_legacy("genotype_sparse", ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.0], work),
        genotype_sparse,
        ("grm.sp",),
    )
    assert Path(f"{genotype_sparse}.grm.sp").exists()
    assert not Path(f"{genotype_sparse}.grm.N.bin").exists()
    sparse_values = [float(row.split()[2]) for row in Path(f"{genotype_sparse}.grm.sp").read_text().splitlines()]
    assert sparse_values and all(value > 0.0 for value in sparse_values)

    for algorithm in (0, 1):
        weighted = bare_build(gcta, work, f"algorithm_{algorithm}", prefix, ("--algorithm", str(algorithm)))
        bare_compare(
            f"algorithm_{algorithm}",
            ["--bfile", prefix, "--make-grm", "--make-grm-alg", algorithm],
            f"{weighted}.part_1_1",
            work,
        )
        assert Path(f"{weighted}.part_1_1.grm.bin").exists()

    # Many more parts than samples triggers the fallback warning.
    run_legacy("many_parts", ["--bfile", prefix, "--make-grm-part", 20, 1], work)
    make_grm(gcta, work, "many_parts", prefix, ("--part", "20", "1"))
    part_logs = sorted(work.glob("many_parts.part_*.log"))
    assert part_logs, "Missing partition log"
    log = part_logs[0].read_text(encoding="utf-8")
    assert "Subset 1/20" in log
    assert sorted(work.glob("many_parts.part_20_01.grm.id"))

    # Explicit partitions cover both sides of the partition calculation.
    for parts in (2, 3):
        for part in range(1, parts + 1):
            name = f"part_{parts}_{part}"
            stem = f"part_{parts}_{part:0{len(str(parts))}d}"
            run_legacy(name, ["--bfile", prefix, "--make-grm-part", parts, part], work)
            make_grm(gcta, work, name, prefix, ("--part", str(parts), str(part)))
            outputs = sorted(work.glob(f"{name}.part_*.grm.bin"))
            assert len(outputs) == 1, outputs
            assert outputs[0].name == f"{name}.{stem}.grm.bin", outputs
            if _REFERENCE:
                legacy_output = sorted(work.glob(f"{name}_legacy.part_*.grm.bin"))
                assert len(legacy_output) == 1
                assert legacy_output[0].read_bytes() == outputs[0].read_bytes()
            assert read_id_lines(Path(str(outputs[0])[: -len(".grm.bin")]))

    # X-chromosome and dominance GRMs.
    x_markers = [markers[index] for index in range(len(markers))]
    x_prefix = work / "input" / "xchr"
    write_plink(x_prefix, x_markers, chromosomes=[1, 2, "X", "X", 3, 4, 5, 6, 7, 8, 9, 10])
    # K22: X construction with missing sex drifted between HEAD and the pinned
    # reference, so this row is asserted on the typed output only.
    x_grm = make_grm(gcta, work, "xchr", x_prefix, ("--part", "1", "1", "--xchr"))
    assert Path(f"{x_grm}.part_1_1.grm.bin").stat().st_size == 8 * 9 // 2 * 4

    dominance = bare_build(gcta, work, "dominance", prefix, ("--dominance",))
    bare_compare("dominance", ["--bfile", prefix, "--make-grm-d"], f"{dominance}.part_1_1", work, dominance=True)
    assert Path(f"{dominance}.part_1_1.d.grm.bin").exists()
    dominance_mtd = bare_build(gcta, work, "dominance_mtd", prefix, ("--dominance", "--algorithm", "1"))
    bare_compare(
        "dominance_mtd",
        ["--bfile", prefix, "--make-grm-d", "--make-grm-alg", 1],
        f"{dominance_mtd}.part_1_1",
        work,
        dominance=True,
    )
    assert Path(f"{dominance_mtd}.part_1_1.d.grm.bin").exists()
    return full


def check_errors(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)[0]
    full = bare_build(gcta, work, "source", prefix)
    full_grm = f"{full}.part_1_1"
    cases = (
        (
            "grm_multiple",
            [
                "grm",
                "cutoff",
                "--grm",
                full_grm,
                full_grm,
                "--grm-cutoff",
                0.05,
                "--out",
                work / "errors" / "grm_multiple",
            ],
        ),
        (
            "cutoff_multiple",
            [
                "grm",
                "cutoff",
                "--grm",
                full_grm,
                "--grm-cutoff",
                0.05,
                0.1,
                "--out",
                work / "errors" / "cutoff_multiple",
            ],
        ),
        (
            "singleton_multiple",
            ["grm", "singleton", "--grm", full_grm, "0.05", "0.1", "--out", work / "errors" / "singleton_multiple"],
        ),
        (
            "make_bk_without_grm",
            ["grm", "prune-big-k", "--threshold", 0.05, "--out", work / "errors" / "make_bk_without_grm"],
        ),
        (
            "make_bk_sparse_without_grm",
            [
                "grm",
                "prune-big-k",
                "--threshold",
                0.05,
                "--sparse",
                "--out",
                work / "errors" / "make_bk_sparse_without_grm",
            ],
        ),
        (
            "make_bk_three_values",
            [
                "grm",
                "prune-big-k",
                "--grm",
                full_grm,
                "--threshold",
                0.05,
                "--set-value",
                1,
                2,
                "--out",
                work / "errors" / "make_bk_three_values",
            ],
        ),
        (
            "part_non_integer_d",
            [
                "grm",
                "build",
                "--bfile",
                prefix,
                "--part",
                "abc",
                1,
                "--dominance",
                "--out",
                work / "errors" / "part_non_integer_d",
            ],
        ),
        (
            "part_zero_xchr",
            ["grm", "build", "--bfile", prefix, "--part", 0, 1, "--xchr", "--out", work / "errors" / "part_zero_xchr"],
        ),
        (
            "part_negative",
            ["grm", "build", "--bfile", prefix, "--part", -1, 1, "--out", work / "errors" / "part_negative"],
        ),
        (
            "chr_part_missing",
            ["grm", "build", "--bfile", prefix, "--part", 2, "--xchr", "--out", work / "errors" / "chr_part_missing"],
        ),
        # The raw parser ignored a cutoff given without a GRM input; the typed
        # parser rejects the unknown option instead of running silently.
        (
            "cutoff_without_grm",
            ["grm", "build", "--bfile", prefix, "--grm-cutoff", 0.05, "--out", work / "errors" / "cutoff_without_grm"],
        ),
        (
            "missing_keep",
            [
                "grm",
                "prune-big-k",
                "--grm",
                full,
                "--threshold",
                0.05,
                "--sparse",
                "--keep",
                work / "missing.keep",
                "--out",
                work / "errors" / "missing_keep",
            ],
        ),
    )
    for name, arguments in cases:
        expect_usage_error(gcta, work / "errors", name, arguments)

    # The dense prune-big-k rejects a same-named input and output at parse time.
    same = work / "errors" / "same_in_out"
    same.mkdir(parents=True, exist_ok=True)
    expect_usage_error(
        gcta,
        same,
        "same_in_out",
        ["grm", "cutoff", "--grm", full_grm, "--grm-cutoff", 0.05, "--out", full_grm],
    )
    console = (same / "same_in_out.console").read_text(encoding="utf-8")
    assert "not allowed to have the same file name" in console, console

    # Source GRM corruption keeps the shared module diagnostics at runtime.
    damaged = work / "damaged"
    damaged.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(f"{full_grm}.grm.id", damaged.with_suffix(".grm.id"))
    Path(f"{damaged}.grm.bin").write_bytes(Path(f"{full_grm}.grm.bin").read_bytes()[:-4])
    shutil.copyfile(f"{full_grm}.grm.N.bin", damaged.with_suffix(".grm.N.bin"))
    expect_v2_error(
        gcta,
        work / "errors",
        "grm_size_mismatch",
        ["grm", "cutoff", "--grm", damaged, "--grm-cutoff", 0.05, "--out", work / "errors" / "grm_size_mismatch"],
        "do not match",
    )

    missing = work / "missing_grm"
    shutil.copyfile(f"{full_grm}.grm.id", missing.with_suffix(".grm.id"))
    expect_v2_error(
        gcta,
        work / "errors",
        "grm_missing_bin",
        ["grm", "cutoff", "--grm", missing, "--grm-cutoff", 0.05, "--out", work / "errors" / "grm_missing_bin"],
        "can't open",
    )

    # The sparse pruner does not consume the count file, so a corrupted
    # GRM.N.bin neither warns nor stops it; the dense form rejects the size
    # mismatch before any output.
    truncated = work / "truncated"
    truncated.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(f"{full_grm}.grm.id", truncated.with_suffix(".grm.id"))
    shutil.copyfile(f"{full_grm}.grm.bin", truncated.with_suffix(".grm.bin"))
    Path(f"{truncated}.grm.N.bin").write_bytes(b"")
    output = run_gcta(
        gcta,
        work,
        "truncated_N",
        ["grm", "prune-big-k", "--grm", truncated, "--threshold", 0.05, "--sparse"],
        thread_flag="--threads",
    )
    assert Path(f"{output}.grm.sp").exists()
    expect_v2_error(
        gcta,
        work / "errors",
        "truncated_N_dense",
        ["grm", "prune-big-k", "--grm", truncated, "--threshold", 0.05, "--out", work / "errors" / "truncated_N_dense"],
        "file incorrect",
    )


def check_manipulation_errors(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)[0]
    first = bare_build(gcta, work, "first", prefix)
    first_grm = f"{first}.part_1_1"
    second_prefix = work / "input" / "second"
    write_plink(second_prefix, synthetic_markers(sample_count=8, marker_count=10))
    second = bare_build(gcta, work, "second", second_prefix)
    second_grm = f"{second}.part_1_1"

    # Different identifiers in the two GRMs.
    renamed = work / "renamed"
    shutil.copyfile(f"{second_grm}.grm.bin", renamed.with_suffix(".grm.bin"))
    shutil.copyfile(f"{second_grm}.grm.N.bin", renamed.with_suffix(".grm.N.bin"))
    rows = read_table(f"{second_grm}.grm.id")
    Path(f"{renamed}.grm.id").write_text(
        "".join(f"{'F9' if index == 2 else row[0]}\t{row[1]}\n" for index, row in enumerate(rows)),
        encoding="utf-8",
    )
    mismatched = work / "mismatched.txt"
    mismatched.write_text(f"{first_grm}\n{renamed}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "mismatched_subtract",
        ["grm", "subtract", "--mgrm", mismatched, "--out", work / "errors" / "mismatched_subtract"],
        "not same",
    )

    # Invalid list contents.
    single = work / "single.txt"
    single.write_text(f"{first_grm}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "unify_single",
        ["grm", "unify", "--mgrm", single, "--out", work / "errors" / "unify_single"],
        "not enough valid GRMs",
    )
    expect_v2_error(
        gcta,
        work / "errors",
        "subtract_single",
        ["grm", "subtract", "--mgrm", single, "--out", work / "errors" / "subtract_single"],
        "only 2 GRMs are supported",
    )
    bad_entry = work / "bad_entry.txt"
    bad_entry.write_text(f"{first_grm}\n{work / 'absent'}\n{second_grm}\n", encoding="utf-8")
    for operation in ("subtract", "unify"):
        expect_v2_error(
            gcta,
            work / "errors",
            f"bad_entry_{operation}",
            ["grm", operation, "--mgrm", bad_entry, "--out", work / "errors" / f"bad_entry_{operation}"],
            "can't read GRM",
        )

    three = work / "three.txt"
    three.write_text(f"{first_grm}\n{second_grm}\n{first_grm}\n", encoding="utf-8")
    expect_v2_error(
        gcta,
        work / "errors",
        "subtract_three",
        ["grm", "subtract", "--mgrm", three, "--out", work / "errors" / "subtract_three"],
        "only 2 GRMs are supported",
    )

    # Wrong file sizes for each of the four subtraction inputs.
    for label, suffix in (("grm1", ".grm.bin"), ("grmN1", ".grm.N.bin"), ("grm2", ".grm.bin"), ("grmN2", ".grm.N.bin")):
        source = first_grm if label.endswith("1") else second_grm
        broken = work / f"size_{label}"
        broken.mkdir(parents=True, exist_ok=True)
        for copy_suffix in (".grm.id", ".grm.bin", ".grm.N.bin"):
            shutil.copyfile(f"{source}{copy_suffix}", broken.with_suffix(copy_suffix))
        target = broken.with_suffix(suffix)
        target.write_bytes(target.read_bytes()[:-4])
        list_file = work / f"size_{label}.txt"
        entries = [str(broken) if entry == source else str(entry) for entry in (first_grm, second_grm)]
        list_file.write_text("".join(f"{entry}\n" for entry in entries), encoding="utf-8")
        expect_v2_error(
            gcta,
            work / "errors",
            f"size_{label}",
            ["grm", "subtract", "--mgrm", list_file, "--out", work / "errors" / f"size_{label}"],
            "is not correct",
        )


def main():
    parser = argparse.ArgumentParser(description="GCTA additional GRM branch regression tests")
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
    if args.scenario == "grm_operations":
        check_operations(args.gcta, work)
    elif args.scenario == "grm_errors":
        check_errors(args.gcta, work)
    else:
        check_manipulation_errors(args.gcta, work)
    print(f"Passed GRM matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
