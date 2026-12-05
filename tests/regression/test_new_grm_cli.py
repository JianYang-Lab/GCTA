#!/usr/bin/env python3

"""Differential tests for the migration-period `next grm` command tree.

Build artifacts use legacy-only construction triggers because bare
--make-grm dispatches to the separate v2 BLAS path. Input operations select
the matching legacy workflow or v2 module explicitly. Every primary artifact
is compared byte for byte; logs and console output are not compared. PCA adds
only the documented cross-thread eigenvector-sign check. Help exits 0, usage
errors exit 2 before log/data, and runtime analysis failures keep exit 1.
"""

import argparse
import shutil
import struct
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
    "operations",
    "operation_errors",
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
    expect_error("unknown_action", ["unknown", "--bfile", prefix, "--out", "unknown_action"])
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


def write_manual_grm(prefix, ids, matrix, counts=None):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{prefix}.grm.id").write_text("".join(f"F1\tI{index}\n" for index in ids), encoding="utf-8")
    if counts is None:
        counts = [[10.0 for _ in ids] for _ in ids]
    values = [matrix[row][column] for row in range(len(ids)) for column in range(row + 1)]
    count_values = [counts[row][column] for row in range(len(ids)) for column in range(row + 1)]
    Path(f"{prefix}.grm.bin").write_bytes(struct.pack(f"<{len(values)}f", *values))
    Path(f"{prefix}.grm.N.bin").write_bytes(struct.pack(f"<{len(count_values)}f", *count_values))


def make_operation_fixture(work):
    input_dir = Path(work) / "input"
    ids = [0, 1, 2, 3, 4]
    matrix = [[1.0 + 0.05 * row if row == column else 0.05 for column in ids] for row in ids]
    for row, column, value in ((1, 0, 0.8), (3, 2, 0.7), (4, 0, 0.6)):
        matrix[row][column] = matrix[column][row] = value
    source = input_dir / "source"
    counts = [[20.0 for _ in ids] for _ in ids]
    write_manual_grm(source, ids, matrix, counts)

    second_ids = [2, 3, 4, 5, 6]
    second_matrix = [
        [1.0 + 0.1 * row if row == column else (row + column + 1) / 20.0 for column in second_ids]
        for row in range(len(second_ids))
    ]
    second = input_dir / "second"
    write_manual_grm(second, second_ids, second_matrix)
    merge_list = input_dir / "merge.txt"
    merge_list.write_text(f"{source}\n{second}\n", encoding="utf-8")

    subtract = input_dir / "subtract"
    subtract_matrix = [[value * 0.5 for value in row] for row in matrix]
    write_manual_grm(subtract, ids, subtract_matrix)
    subtract_list = input_dir / "subtract.txt"
    subtract_list.write_text(f"{source}\n{subtract}\n", encoding="utf-8")

    keep = input_dir / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in ids), encoding="utf-8")
    remove = input_dir / "remove.txt"
    remove.write_text("F1 I4\n", encoding="utf-8")
    merge_keep = input_dir / "merge_keep.txt"
    merge_keep.write_text("F1 I2\nF1 I3\nF1 I4\n", encoding="utf-8")
    sex = input_dir / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {1 if index % 2 == 0 else 2}\n" for index in ids), encoding="utf-8")
    return source, second, merge_list, subtract_list, keep, remove, merge_keep, sex


def check_operation_pair(gcta, work, name, action, old_arguments, new_arguments, suffixes, threads=1):
    old_prefix = run_gcta(gcta, work, f"{name}_legacy", old_arguments, threads=threads)
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["next", "grm", action, *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    for suffix in suffixes:
        old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
        new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
        assert old_bytes == new_bytes, f"Artifact mismatch for {action}{suffix}: {old_prefix} vs {new_prefix}"
    print(f"Passed next grm {action} equivalence: {name}")
    return old_prefix, new_prefix


def copy_grm(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".grm.id", ".grm.bin", ".grm.N.bin"):
        shutil.copyfile(f"{source}{suffix}", f"{destination}{suffix}")


def check_align_pair(gcta, work, source, second, threads):
    case = Path(work) / f"align_{threads}"
    outputs = []
    for side in ("legacy", "next"):
        side_dir = case / side
        first = side_dir / "source"
        other = side_dir / "second"
        copy_grm(source, first)
        copy_grm(second, other)
        file_list = side_dir / "grms.txt"
        file_list.write_text(f"{first}\n{other}\n", encoding="utf-8")
        arguments = ["--mgrm-bin", file_list, "--grm-align"]
        if side == "next":
            arguments = ["next", "grm", "align", "--mgrm", file_list]
        run_gcta(
            gcta,
            side_dir,
            "align",
            arguments,
            threads=threads,
            thread_flag="--threads" if side == "next" else "--thread-num",
        )
        outputs.append((first, other))
    for source_index in range(2):
        for suffix in (".aligned.grm.bin", ".aligned.grm.N.bin", ".aligned.grm.id"):
            old_bytes = Path(f"{outputs[0][source_index]}{suffix}").read_bytes()
            new_bytes = Path(f"{outputs[1][source_index]}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Alignment artifact mismatch: {source_index}{suffix}"
    print(f"Passed next grm align equivalence: {threads} threads")


def assert_pca_cross_thread(first, second):
    assert Path(f"{first}.eigenval").read_bytes() == Path(f"{second}.eigenval").read_bytes()
    old_rows = [line.split() for line in Path(f"{first}.eigenvec").read_text(encoding="utf-8").splitlines()]
    new_rows = [line.split() for line in Path(f"{second}.eigenvec").read_text(encoding="utf-8").splitlines()]
    assert len(old_rows) == len(new_rows)
    for old_row, new_row in zip(old_rows, new_rows, strict=True):
        assert len(old_row) == len(new_row) and old_row[:2] == new_row[:2]
    for column in range(2, len(old_rows[0])):
        flipped = None
        for old_row, new_row in zip(old_rows, new_rows, strict=True):
            old_value = old_row[column]
            new_value = new_row[column]
            assert old_value.removeprefix("-") == new_value.removeprefix("-")
            current = old_value.startswith("-") != new_value.startswith("-")
            if float(old_value) != 0.0:
                if flipped is None:
                    flipped = current
                assert flipped == current, f"Mixed sign changes in PCA column {column - 1}"


def check_operations(gcta, work):
    source, second, merge_list, subtract_list, keep, remove, merge_keep, sex = make_operation_fixture(work)
    standard = (".grm.bin", ".grm.N.bin", ".grm.id")

    check_operation_pair(
        gcta,
        work,
        "convert_binary",
        "convert",
        ["--grm", source, "--make-grm-v1"],
        ["--grm", source],
        standard,
        threads=4,
    )
    _, gzip_source = check_operation_pair(
        gcta,
        work,
        "convert_gz",
        "convert",
        ["--grm", source, "--make-grm-gz"],
        ["--grm", source, "--output-format", "gz"],
        (".grm.gz", ".grm.id"),
    )
    check_operation_pair(
        gcta,
        work,
        "convert_gz_input",
        "convert",
        ["--grm-gz", gzip_source, "--make-grm-v1"],
        ["--grm", gzip_source, "--input-format", "gz"],
        standard,
        threads=4,
    )
    check_operation_pair(
        gcta,
        work,
        "write_default",
        "write",
        ["--grm", source, "--make-grm-v1"],
        ["--grm", source],
        standard,
    )
    check_operation_pair(
        gcta,
        work,
        "write_gz",
        "write",
        ["--grm", source, "--make-grm-gz"],
        ["--grm", source, "--output-format", "gz"],
        (".grm.gz", ".grm.id"),
        threads=4,
    )
    check_operation_pair(
        gcta,
        work,
        "write_combined",
        "write",
        [
            "--grm",
            source,
            "--make-grm-v1",
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-cutoff-v1",
            0.5,
            "--grm-adj",
            0.05,
            "--update-sex",
            sex,
            "--dc",
            1,
        ],
        [
            "--grm",
            source,
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-cutoff",
            0.5,
            "--grm-adj",
            0.05,
            "--update-sex",
            sex,
            "--dc",
            1,
        ],
        standard,
        threads=4,
    )
    check_operation_pair(
        gcta,
        work,
        "write_multi",
        "write",
        ["--mgrm-bin", merge_list, "--make-grm-v1", "--keep", merge_keep, "--remove", remove],
        ["--mgrm", merge_list, "--keep", merge_keep, "--remove", remove],
        standard,
    )
    check_operation_pair(
        gcta,
        work,
        "merge",
        "merge",
        ["--mgrm-bin", merge_list, "--make-grm-v1"],
        ["--mgrm", merge_list],
        standard,
        threads=4,
    )
    for threads in (1, 4):
        check_align_pair(gcta, work, source, second, threads)

    check_operation_pair(
        gcta,
        work,
        "prune_big_k",
        "prune-big-k",
        ["--grm", source, "--make-bK", 0.5, "--save-ram"],
        ["--grm", source, "--threshold", 0.5],
        standard,
        threads=4,
    )
    check_operation_pair(
        gcta,
        work,
        "prune_big_k_filtered",
        "prune-big-k",
        ["--grm", source, "--make-bK", 0.5, "--save-ram", "--keep", keep, "--remove", remove],
        ["--grm", source, "--threshold", 0.5, "--keep", keep, "--remove", remove],
        standard,
    )

    pca_next = []
    for threads in (1, 4):
        _, new_prefix = check_operation_pair(
            gcta,
            work,
            f"pca_{threads}",
            "pca",
            ["--grm", source, "--pca", 3],
            ["--grm", source, "3"],
            (".eigenval", ".eigenvec"),
            threads=threads,
        )
        pca_next.append(new_prefix)
    assert_pca_cross_thread(*pca_next)
    check_operation_pair(
        gcta,
        work,
        "pca_filtered",
        "pca",
        ["--grm", source, "--pca", 2, "--keep", keep, "--remove", remove, "--grm-cutoff-v1", 0.5],
        ["--grm", source, "2", "--keep", keep, "--remove", remove, "--grm-cutoff", 0.5],
        (".eigenval", ".eigenvec"),
        threads=4,
    )
    check_operation_pair(
        gcta,
        work,
        "pca_multi",
        "pca",
        ["--mgrm-bin", merge_list, "--pca", 2],
        ["--mgrm", merge_list, "2"],
        (".eigenval", ".eigenvec"),
    )

    check_operation_pair(
        gcta,
        work,
        "cutoff_detail",
        "cutoff",
        ["--grm", source, "--make-grm", "--grm-cutoff", 0.5, "--cutoff-detail"],
        ["--grm", source, "--grm-cutoff", 0.5, "--cutoff-detail"],
        (*standard, ".family.txt", ".singleton.txt"),
        threads=4,
    )
    singleton_old, singleton_new = check_operation_pair(
        gcta,
        work,
        "singleton",
        "singleton",
        ["--grm", source, "--grm-singleton", 0.5],
        ["--grm", source, 0.5],
        (".family.txt", ".singleton.txt"),
    )
    for prefix in (singleton_old, singleton_new):
        assert not Path(f"{prefix}.grm.bin").exists()
        assert not Path(f"{prefix}.grm.id").exists()

    unified = []
    for side, arguments in (
        ("legacy", ["--mgrm", merge_list, "--unify-grm", "--keep", merge_keep, "--remove", remove]),
        ("next", ["--mgrm", merge_list, "--keep", merge_keep, "--remove", remove]),
    ):
        name = f"unify_{side}"
        prefix = run_gcta(
            gcta,
            work,
            name,
            arguments if side == "legacy" else ["next", "grm", "unify", *arguments],
            threads=4,
            thread_flag="--threads" if side == "next" else "--thread-num",
        )
        unified.append(prefix)
    for basename in (source.name, second.name):
        for suffix in (".grm.id", ".grm.bin"):
            old_path = Path(work) / f"{basename}_{unified[0].name}{suffix}"
            new_path = Path(work) / f"{basename}_{unified[1].name}{suffix}"
            assert old_path.read_bytes() == new_path.read_bytes(), f"Unify mismatch: {old_path} vs {new_path}"
        for prefix in unified:
            assert not (Path(work) / f"{basename}_{prefix.name}.grm.N.bin").exists()
    print("Passed next grm unify equivalence")

    check_operation_pair(
        gcta,
        work,
        "subtract",
        "subtract",
        ["--mgrm", subtract_list, "--subtract-grm"],
        ["--mgrm", subtract_list],
        standard,
        threads=4,
    )


def check_operation_errors(gcta, work):
    for action in (
        "convert",
        "write",
        "merge",
        "align",
        "prune-big-k",
        "pca",
        "cutoff",
        "singleton",
        "unify",
        "subtract",
    ):
        code = run_next(gcta, work, f"help_{action}", ["grm", action, "--help"])
        assert code == 0, f"{action} --help: expected 0, got {code}"
        assert (work / f"help_{action}.console").read_text(encoding="utf-8")

    def expect_usage(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["grm", *arguments])
        assert code == 2, f"{name}: expected usage exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log"

    expect_usage("missing_out", ["convert", "--grm", "missing"])
    expect_usage("missing_input", ["write", "--out", "missing_input"])
    expect_usage("both_inputs", ["write", "--grm", "a", "--mgrm", "b", "--out", "both_inputs"])
    expect_usage("missing_threshold", ["prune-big-k", "--grm", "missing", "--out", "missing_threshold"])
    expect_usage("missing_cutoff", ["cutoff", "--grm", "missing", "--out", "missing_cutoff"])
    expect_usage("dc_without_sex", ["write", "--grm", "missing", "--dc", 1, "--out", "dc_without_sex"])
    expect_usage("multi_cutoff", ["write", "--mgrm", "missing", "--grm-cutoff", 0.5, "--out", "multi_cutoff"])
    expect_usage("pca_zero", ["pca", 0, "--grm", "missing", "--out", "pca_zero"])
    expect_usage("legacy_v2_flag", ["unify", "--mgrm", "missing", "--unify-grm", "--out", "legacy_v2_flag"])
    for value in ("nan", "inf"):
        expect_usage(
            f"write_nan_{value}", ["write", "--grm", "missing", "--grm-cutoff", value, "--out", f"write_nan_{value}"]
        )
        expect_usage(
            f"adjust_nan_{value}", ["write", "--grm", "missing", "--grm-adj", value, "--out", f"adjust_nan_{value}"]
        )
        expect_usage(
            f"threshold_nan_{value}",
            ["prune-big-k", "--grm", "missing", "--threshold", value, "--out", f"threshold_nan_{value}"],
        )
        expect_usage(
            f"singleton_nan_{value}", ["singleton", "--grm", "missing", value, "--out", f"singleton_nan_{value}"]
        )

    def expect_runtime(name, arguments, diagnostic):
        output = Path(work) / name
        code = run_next(gcta, work, name, ["grm", *arguments])
        assert code == 1, f"{name}: expected runtime exit 1, got {code}"
        assert Path(f"{output}.log").exists(), f"{name}: runtime error did not create a log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, f"{name}: missing {diagnostic!r}:\n{console}"

    expect_runtime(
        "missing_list", ["merge", "--mgrm", work / "absent.txt", "--out", "missing_list"], "cannot open the file"
    )
    disjoint_a = work / "input" / "disjoint_a"
    disjoint_b = work / "input" / "disjoint_b"
    write_manual_grm(disjoint_a, [0, 1], [[1.0, 0.5], [0.5, 1.0]])
    write_manual_grm(disjoint_b, [2, 3], [[1.0, 0.5], [0.5, 1.0]])
    disjoint_list = work / "input" / "disjoint.txt"
    disjoint_list.write_text(f"{disjoint_a}\n{disjoint_b}\n", encoding="utf-8")
    expect_runtime("no_common", ["merge", "--mgrm", disjoint_list, "--out", "no_common"], "no individual is in common")

    mismatched = work / "input" / "mismatched"
    write_manual_grm(mismatched, [0, 9], [[1.0, 0.5], [0.5, 1.0]])
    mismatch_list = work / "input" / "mismatch.txt"
    mismatch_list.write_text(f"{disjoint_a}\n{mismatched}\n", encoding="utf-8")
    expect_runtime(
        "mismatched_subtract", ["subtract", "--mgrm", mismatch_list, "--out", "mismatched_subtract"], "not same"
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI GRM regression matrix")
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
        "operations": check_operations,
        "operation_errors": check_operation_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI GRM scenario: {args.scenario}")


if __name__ == "__main__":
    main()
