#!/usr/bin/env python3

"""GRM construction regression scenarios on the typed `grm build` command.

Every run goes through the typed entry of the current binary. The retired
raw spellings only run on the pinned legacy reference binary when one is
configured via --reference or GCTA_LEGACY_REFERENCE, and their primary
artifacts must match the typed run byte for byte; without a reference the
legacy-side comparison is skipped with an explicit notice and only the typed
side runs. The bare raw `--make-grm` rows are the v2 builder, so their typed
form is `grm build --part 1 1` with the partition stem on every artifact;
the algorithm and plain construction rows keep the unsuffixed artifacts of
`grm build --algorithm`. The independent numerical oracles (expected GRM
values, marker counts, partition joins, sparse products) always check the
typed output.
"""

import argparse
import os
import shutil
from pathlib import Path

from gcta_runner import assert_floats_close, assert_grm_equal, assert_tables_close, read_floats, run_gcta
from plink import expected_grm, synthetic_markers, write_plink
from synthetic import family_markers
from test_errors import expect_error

_REFERENCE = None

BUILD_ARTIFACTS = ("grm.bin", "grm.N.bin", "grm.id")
SPARSE_ARTIFACTS = ("grm.sp", "grm.id")


def set_reference(reference):
    global _REFERENCE
    _REFERENCE = reference


def pair(
    gcta, work_dir, name, old_arguments, new_arguments, new_suffixes, old_suffixes=None, threads=1, reference=None
):
    """Runs the raw spelling on the pinned reference (if configured) and the
    typed command on the current binary, comparing the primary artifacts byte
    for byte through each side's own suffix, positionally paired; returns the
    typed output prefix."""
    reference = _REFERENCE if reference is None else reference
    old_prefix = None
    if reference:
        old_prefix = run_gcta(reference, work_dir, f"{name}_legacy", old_arguments, threads=threads)
    else:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    output = run_gcta(
        gcta,
        work_dir,
        name,
        ["grm", "build", *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for old_suffix, new_suffix in zip(old_suffixes or new_suffixes, new_suffixes, strict=True):
            old_bytes = Path(f"{old_prefix}.{old_suffix}").read_bytes()
            new_bytes = Path(f"{output}.{new_suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {new_suffix}: {old_prefix} vs {output}"
    return output


def bare_build(gcta, work_dir, prefix, name, extra=(), threads=1):
    """The typed v2 builder for one bare `--make-grm` row."""
    return run_gcta(
        gcta,
        work_dir,
        name,
        ["grm", "build", "--bfile", prefix, "--part", "1", "1", *extra],
        threads=threads,
        thread_flag="--threads",
    )


def make_fixture(work_dir):
    prefix = Path(work_dir) / "input" / "synthetic"
    sample_ids = write_plink(prefix, synthetic_markers())
    return prefix, sample_ids


def check_oracle(gcta, work_dir, algorithm, markers=None):
    if markers is None:
        markers = synthetic_markers()
    prefix = Path(work_dir) / "input" / "synthetic"
    sample_ids = write_plink(prefix, markers)
    output = bare_build(gcta, work_dir, prefix, f"algorithm_{algorithm}", ("--algorithm", algorithm))
    if _REFERENCE:
        legacy = run_gcta(
            _REFERENCE,
            work_dir,
            f"algorithm_{algorithm}_legacy",
            ["--bfile", prefix, "--make-grm", "--make-grm-alg", algorithm],
        )
        for suffix in BUILD_ARTIFACTS:
            old_bytes = Path(f"{legacy}.{suffix}").read_bytes()
            new_bytes = Path(f"{output}.part_1_1.{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {legacy} vs {output}"
    expected_grm_values, expected_counts = expected_grm(markers, algorithm)
    assert_floats_close(read_floats(f"{output}.part_1_1.grm.bin"), expected_grm_values, f"{output}.part_1_1.grm.bin")
    actual_counts = read_floats(f"{output}.part_1_1.grm.N.bin")
    assert actual_counts == expected_counts, f"GRM marker counts differ: {output}"
    expected_ids = "".join(f"{fid}\t{iid}\n" for fid, iid in sample_ids)
    assert Path(f"{output}.part_1_1.grm.id").read_text(encoding="utf-8") == expected_ids


def check_missing(gcta, work_dir):
    # Ten samples run both the four-wide vector loop and its scalar tail in
    # the GRM N-matrix popcount; the oracle checks every pair's marker count.
    markers = [
        [0, 1, None, 2, 0, 1, 2, None, 1, 0],
        [2, 1, 0, None, 1, 2, 0, 1, None, 2],
        [0, None, 2, 1, 2, 0, None, 1, 2, 1],
        [None, 2, 1, 0, 1, None, 2, 0, 1, 2],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [None, None, 1, 1, 2, 2, 0, 0, None, 1],
    ]
    for algorithm in (0, 1):
        check_oracle(gcta, Path(work_dir) / f"algorithm_{algorithm}", algorithm, markers)

    # 73 samples and 190 markers cross the 64-sample transpose block and
    # 64-marker N-mask word boundaries: three N-mask blocks per block, a
    # multi-word missing mask with vector loop + scalar tail, and sub_miss_
    # offsets beyond one 64-word block. Check both GRM algorithms and threads.
    wide = [
        [
            (sample * 5 + snp * 7 + (sample * snp) % 11) % 3 if (sample * 13 + snp * 29) % 17 != 0 else None
            for sample in range(73)
        ]
        for snp in range(190)
    ]
    for snp in range(len(wide)):
        wide[snp][0] = 0
        wide[snp][1] = 1
        wide[snp][2] = 2
    wide_dir = Path(work_dir) / "wide_missing"
    for algorithm in (0, 1):
        check_oracle(gcta, wide_dir / f"alg{algorithm}", algorithm, wide)
    wide_input = wide_dir / "alg0" / "input" / "synthetic"
    single_base = f"{wide_dir / 'alg0' / 'algorithm_0'}.part_1_1"
    multi = bare_build(gcta, wide_dir / "threads4", wide_input, "wide_threads4", ("--algorithm", 0), threads=4)
    multi_base = f"{multi}.part_1_1"
    assert Path(f"{single_base}.grm.N.bin").read_bytes() == Path(f"{multi_base}.grm.N.bin").read_bytes(), (
        "wide missing GRM N counts differ between 1 and 4 threads"
    )
    assert_grm_equal(single_base, multi_base)


def check_threads(gcta, data_dir, work_dir):
    prefix = Path(data_dir) / "gcta_legacy" / "test"
    single = bare_build(gcta, work_dir, prefix, "single")
    if _REFERENCE:
        legacy = run_gcta(_REFERENCE, work_dir, "single_legacy", ["--bfile", prefix, "--make-grm"])
        for suffix in BUILD_ARTIFACTS:
            assert Path(f"{legacy}.{suffix}").read_bytes() == Path(f"{single}.part_1_1.{suffix}").read_bytes(), (
                f"Artifact mismatch for {suffix}: {legacy} vs {single}"
            )
    multi = bare_build(gcta, work_dir, prefix, "multi", threads=4)
    assert_grm_equal(f"{single}.part_1_1", f"{multi}.part_1_1")


def check_sparse(gcta, work_dir):
    markers, chromosomes = family_markers()
    prefix = Path(work_dir) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    dense = bare_build(gcta, work_dir, prefix, "dense")
    if _REFERENCE:
        run_gcta(_REFERENCE, work_dir, "dense_legacy", ["--bfile", prefix, "--make-grm"])
    direct = pair(
        gcta,
        work_dir,
        "direct",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.05],
        ["--bfile", prefix, "--sparse-cutoff", 0.05],
        SPARSE_ARTIFACTS,
    )
    multi = pair(
        gcta,
        work_dir,
        "multi",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.05],
        ["--bfile", prefix, "--sparse-cutoff", 0.05],
        SPARSE_ARTIFACTS,
        threads=4,
    )
    pruned = run_gcta(
        gcta,
        work_dir,
        "pruned",
        ["grm", "prune-big-k", "--grm", f"{dense}.part_1_1", "--threshold", 0.05, "--sparse"],
        thread_flag="--threads",
    )
    if _REFERENCE:
        pruned_legacy = run_gcta(
            _REFERENCE,
            work_dir,
            "pruned_legacy",
            ["--grm", Path(work_dir) / "dense_legacy", "--make-bK-sparse", 0.05],
        )
        for suffix in SPARSE_ARTIFACTS:
            assert Path(f"{pruned_legacy}.{suffix}").read_bytes() == Path(f"{pruned}.{suffix}").read_bytes(), (
                f"Artifact mismatch for pruned {suffix}"
            )
    for suffix in SPARSE_ARTIFACTS:
        assert_tables_close(direct.with_suffix(f".{suffix}"), pruned.with_suffix(f".{suffix}"))
        assert_tables_close(direct.with_suffix(f".{suffix}"), multi.with_suffix(f".{suffix}"))
    rows = [line.split() for line in direct.with_suffix(".grm.sp").read_text().splitlines()]
    assert len(rows) > len(markers[0])
    for row, column, value in rows:
        row = int(row)
        column = int(column)
        assert 0 <= column <= row < len(markers[0])
        assert float(value) >= 0.05


def check_snp_merge(gcta, work_dir):
    prefix, _ = make_fixture(work_dir)
    whole = bare_build(gcta, work_dir, prefix, "whole")
    subset_outputs = []
    subset_legacy_outputs = []
    for subset, remainder in enumerate((0, 1)):
        snplist = Path(work_dir) / f"subset_{subset}.snplist"
        snplist.write_text("".join(f"rs{index}\n" for index in range(131) if index % 2 == remainder), encoding="utf-8")
        subset_outputs.append(bare_build(gcta, work_dir, prefix, f"subset_{subset}", ("--extract", snplist)))
        if _REFERENCE:
            legacy = run_gcta(
                _REFERENCE,
                work_dir,
                f"subset_{subset}_legacy",
                ["--bfile", prefix, "--extract", snplist, "--make-grm"],
            )
            subset_legacy_outputs.append(legacy)
            for suffix in BUILD_ARTIFACTS:
                typed_bytes = Path(f"{subset_outputs[-1]}.part_1_1.{suffix}").read_bytes()
                assert Path(f"{legacy}.{suffix}").read_bytes() == typed_bytes, (
                    f"Artifact mismatch for subset_{subset} {suffix}"
                )
    mgrm = Path(work_dir) / "mgrm.txt"
    mgrm.write_text("".join(f"{output}.part_1_1\n" for output in subset_outputs), encoding="utf-8")
    merged = run_gcta(gcta, work_dir, "merged", ["grm", "merge", "--mgrm", mgrm], thread_flag="--threads")
    if _REFERENCE:
        legacy_list = Path(work_dir) / "mgrm_legacy.txt"
        legacy_list.write_text("".join(f"{output}\n" for output in subset_legacy_outputs), encoding="utf-8")
        merged_legacy = run_gcta(_REFERENCE, work_dir, "merged_legacy", ["--mgrm-bin", legacy_list, "--make-grm-v1"])
        for suffix in BUILD_ARTIFACTS:
            assert Path(f"{merged_legacy}.{suffix}").read_bytes() == Path(f"{merged}.{suffix}").read_bytes(), (
                f"Artifact mismatch for merged {suffix}"
            )
    assert_grm_equal(f"{whole}.part_1_1", merged)


def check_partitions(gcta, work_dir):
    prefix, _ = make_fixture(work_dir)
    whole = bare_build(gcta, work_dir, prefix, "whole")
    part_outputs = []
    for part in range(1, 4):
        base = pair(
            gcta,
            work_dir,
            f"partition_{part}",
            ["--bfile", prefix, "--make-grm-part", 3, part],
            ["--bfile", prefix, "--part", 3, part],
            tuple(f"part_3_{part}.{suffix}" for suffix in BUILD_ARTIFACTS),
            threads=2,
        )
        part_outputs.append(Path(f"{base}.part_3_{part}"))
    joined = Path(work_dir) / "joined"
    for suffix in ("grm.bin", "grm.N.bin", "grm.id"):
        Path(f"{joined}.{suffix}").write_bytes(b"".join(Path(f"{part}.{suffix}").read_bytes() for part in part_outputs))
    assert_grm_equal(f"{whole}.part_1_1", joined)


def build_grm(gcta, work_dir, name, genotypes, sample_ids=None):
    """A standard GRM from the v2 builder for genotypes, which the expected
    GRM oracle describes; sample_ids renames the PLINK samples. Returns the
    artifact prefix of the partition."""
    prefix = Path(work_dir) / "input" / name
    write_plink(prefix, genotypes)
    if sample_ids is not None:
        prefix.with_suffix(".fam").write_text(
            "".join(f"{fid} {iid} 0 0 0 -9\n" for fid, iid in sample_ids), encoding="utf-8"
        )
    output = run_gcta(
        gcta,
        work_dir,
        f"grm_{name}",
        ["grm", "build", "--bfile", prefix, "--algorithm", "0", "--part", "1", "1"],
        thread_flag="--threads",
    )
    return f"{output}.part_1_1"


def lower_triangle(values, row, column):
    return values[row * (row + 1) // 2 + column]


def merged_grm_oracle(genotypes, overlap_start):
    """The count-weighted average of two standard GRMs, one over every sample
    and one over the samples from overlap_start on, keyed by the positions of
    the full sample list."""
    grm_a, count_a = expected_grm(genotypes, 0)
    grm_b, count_b = expected_grm([marker[overlap_start:] for marker in genotypes], 0)
    merged = {}
    for row in range(overlap_start, len(genotypes[0])):
        for column in range(overlap_start, row + 1):
            weight_a = lower_triangle(count_a, row, column)
            weight_b = lower_triangle(count_b, row - overlap_start, column - overlap_start)
            merged[row, column] = (
                lower_triangle(grm_a, row, column) * weight_a
                + lower_triangle(grm_b, row - overlap_start, column - overlap_start) * weight_b
            ) / (weight_a + weight_b)
    return merged


def check_mgrm_write(gcta, work_dir):
    """`grm write --mgrm` over two GRMs whose overlap is not a prefix.

    The merged matrix is in common-ID order, so a keep or remove list must
    select its rows by ID and not by the position in the first GRM's IDs.
    """
    genotypes = synthetic_markers(10, 131)
    first = build_grm(gcta, work_dir, "first", genotypes)
    second = build_grm(
        gcta,
        work_dir,
        "second",
        [marker[2:] for marker in genotypes],
        [("F1", f"I{index + 2}") for index in range(8)],
    )
    list_file = Path(work_dir) / "mgrm.txt"
    list_file.write_text(f"{first}\n{second}\n", encoding="utf-8")
    merged = merged_grm_oracle(genotypes, 2)
    for option, listed, kept in (
        ("--keep", (3, 5, 9), (3, 5, 9)),
        ("--remove", (2, 4, 6, 8), (3, 5, 7, 9)),
    ):
        id_file = Path(work_dir) / f"{option[2:]}.txt"
        id_file.write_text("".join(f"F1 I{index}\n" for index in listed), encoding="utf-8")
        output = run_gcta(
            gcta,
            work_dir,
            f"mgrm_{option[2:]}",
            ["grm", "write", "--mgrm", list_file, option, id_file],
            thread_flag="--threads",
        )
        assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == "".join(f"F1\tI{index}\n" for index in kept)
        expected = [merged[kept[row], kept[column]] for row in range(len(kept)) for column in range(row + 1)]
        assert_floats_close(read_floats(f"{output}.grm.bin"), expected, f"{output}.grm.bin")


def check_mgrm_errors(gcta, work_dir):
    """A list with nothing in common, or with a duplicate ID in a later file,
    fails instead of merging what the IDs do not share."""
    genotypes = synthetic_markers(10, 131)
    first = build_grm(gcta, work_dir, "first", genotypes)
    disjoint = build_grm(gcta, work_dir, "disjoint", genotypes, [("F2", f"J{index}") for index in range(10)])
    third = build_grm(
        gcta, work_dir, "third", [marker[1:] for marker in genotypes], [("F1", f"I{index + 1}") for index in range(9)]
    )
    disjoint_list = Path(work_dir) / "mgrm_disjoint.txt"
    disjoint_list.write_text(f"{first}\n{disjoint}\n{third}\n", encoding="utf-8")
    disjoint_output = Path(work_dir) / "mgrm_disjoint"
    disjoint_code = expect_error(
        gcta, work_dir, "mgrm_disjoint", ["grm", "write", "--mgrm", disjoint_list, "--out", disjoint_output]
    )
    assert disjoint_code == 1, f"mgrm_disjoint: expected runtime exit 1, got {disjoint_code}"
    assert "no individual is in common among the GRM files." in Path(f"{disjoint_output}.log").read_text(
        encoding="utf-8"
    )
    align_disjoint_output = Path(work_dir) / "align_mgrm_disjoint"
    align_disjoint_code = expect_error(
        gcta,
        work_dir,
        "align_mgrm_disjoint",
        ["grm", "align", "--mgrm", disjoint_list, "--out", align_disjoint_output],
    )
    assert align_disjoint_code == 1, f"align_mgrm_disjoint: expected runtime exit 1, got {align_disjoint_code}"
    assert "no individual is in common among the GRM files." in Path(f"{align_disjoint_output}.log").read_text(
        encoding="utf-8"
    )

    duplicated = Path(work_dir) / "duplicated"
    for suffix in ("grm.bin", "grm.N.bin"):
        shutil.copyfile(f"{first}.{suffix}", f"{duplicated}.{suffix}")
    ids = Path(f"{first}.grm.id").read_text(encoding="utf-8")
    Path(f"{duplicated}.grm.id").write_text(ids + ids.splitlines(keepends=True)[0], encoding="utf-8")
    duplicate_list = Path(work_dir) / "mgrm_duplicate.txt"
    duplicate_list.write_text(f"{first}\n{duplicated}\n", encoding="utf-8")
    duplicate_output = Path(work_dir) / "mgrm_duplicate"
    duplicate_code = expect_error(
        gcta, work_dir, "mgrm_duplicate", ["grm", "write", "--mgrm", duplicate_list, "--out", duplicate_output]
    )
    assert duplicate_code == 1, f"mgrm_duplicate: expected runtime exit 1, got {duplicate_code}"
    assert 'Duplicate individual ID found: "F1\tI0".' in Path(f"{duplicate_output}.log").read_text(encoding="utf-8")
    align_duplicate_output = Path(work_dir) / "align_mgrm_duplicate"
    align_duplicate_code = expect_error(
        gcta,
        work_dir,
        "align_mgrm_duplicate",
        ["grm", "align", "--mgrm", duplicate_list, "--out", align_duplicate_output],
    )
    assert align_duplicate_code == 1, f"align_mgrm_duplicate: expected runtime exit 1, got {align_duplicate_code}"
    assert 'Duplicate individual ID found: "F1\tI0".' in Path(f"{align_duplicate_output}.log").read_text(
        encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA GRM regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument(
        "--scenario",
        required=True,
        choices=(
            "standard",
            "weighted",
            "missing",
            "threads",
            "sparse",
            "snp_merge",
            "partitions",
            "mgrm_write",
            "mgrm_errors",
        ),
    )
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "enables the legacy-side artifact comparison, skipped with a notice otherwise",
    )
    args = parser.parse_args()
    set_reference(args.reference)
    work_dir = Path(args.work)
    work_dir.mkdir(parents=True, exist_ok=True)

    if args.scenario == "standard":
        check_oracle(args.gcta, work_dir, 0)
    elif args.scenario == "weighted":
        check_oracle(args.gcta, work_dir, 1)
    elif args.scenario == "missing":
        check_missing(args.gcta, work_dir)
    elif args.scenario == "threads":
        check_threads(args.gcta, args.data, work_dir)
    elif args.scenario == "sparse":
        check_sparse(args.gcta, work_dir)
    elif args.scenario == "snp_merge":
        check_snp_merge(args.gcta, work_dir)
    elif args.scenario == "mgrm_write":
        check_mgrm_write(args.gcta, work_dir)
    elif args.scenario == "mgrm_errors":
        check_mgrm_errors(args.gcta, work_dir)
    else:
        check_partitions(args.gcta, work_dir)
    print(f"Passed GRM regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
