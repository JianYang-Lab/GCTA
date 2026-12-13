#!/usr/bin/env python3

"""Byte differentials for the typed `fastgwa` command tree.

Primary association and requested residual/inverse/side artifacts are compared
byte for byte first. When x86-64-v3 rounding moves their last bits, the text
`.fastGWA`/`.cinf`/residual/REML tables and the binary save-bin/inverse records
fall back to their format-specific numeric comparisons at written or storage
precision; identifiers, integer fields, record and matrix shapes, row counts and
absent values stay exact. Model containers are exercised by magic checks and
complete load-model roundtrips: their IDs and loaded primary artifacts are
compared byte for byte, but the containers themselves are not, because the
existing writer leaves MDLHeader padding and some LR/GRAM fields uninitialized
and repeated legacy-only writes already differ. This is a documented legacy
defect, not a normalization or a replacement baseline.
"""

import argparse
import math
import os
import shutil
import struct
from pathlib import Path

from bgen import write_bgen
from gcta_runner import assert_tables_close, preload_library, read_table, run_gcta
from pgen import write_pgen
from test_fastgwa_2df import write_envir
from test_fastgwa_coverage import make_family_fixture, make_sparse
from test_new_cojo_cli import run_next

# The CTest sanitizer environment already requires ASan first in LD_PRELOAD.
# Append the deterministic clock only when this test requests it, rather than
# replacing the sanitizer runtime or changing the production RNG.
clock_library = os.environ.get("GCTA_TEST_SYSTEM_CLOCK_LIBRARY")
if clock_library:
    preload_library(clock_library)

_REFERENCE = None

SCENARIOS = ("artifacts", "errors")
TRIGGERS = {
    "lr": "--fastGWA-lr",
    "mlm": "--fastGWA-mlm",
    "exact": "--fastGWA-mlm-exact",
    "binary": "--fastGWA-mlm-binary",
}
MODEL_SUFFIXES = {
    "binary": (".fastGWA.mdl.id",),
    "linear": (".fastGWA.mdl.id",),
}
MODEL_MAGIC = {
    "binary": (".fastGWA.mdl.bin2", b"fGLM"),
    "linear": (".fastGWA.mdl.bin", b"fGWA"),
}
# Text output is written with six significant digits, except the REML grid's
# digits10 detail; tolerances follow those written precisions.
TEXT_REL_TOL = 2e-5
TEXT_ABS_TOL = 1e-10
REML_REL_TOL = 1e-6
REML_ABS_TOL = 1e-9
FLOAT32_REL_TOL = 2e-5
FLOAT32_ABS_TOL = 1e-7
SAVE_BIN_REL_TOL = 1e-6
SAVE_BIN_ABS_TOL = 1e-13
INVERSE_REL_TOL = 1e-12
INVERSE_ABS_TOL = 1e-15

# FastFAM::output_res, output_res_spa and output_res_2df records, with and
# without the optional INFO float.
BINARY_LAYOUTS = (
    struct.Struct("<fffdI"),
    struct.Struct("<fffdIf"),
    struct.Struct("<fffddI"),
    struct.Struct("<fffddIf"),
    struct.Struct("<fffffffffdddI"),
    struct.Struct("<fffffffffdddIf"),
)
INVERSE_LAYOUT = struct.Struct("<iid")

# Association tables write these as counts or positions; a numeric fallback must
# not absorb a change there.
EXACT_COLUMNS = {"CHR", "POS", "N", "START", "END", "VAR_N"}


def check_model_magic(outputs, kind):
    suffix, magic = MODEL_MAGIC[kind]
    for output in outputs:
        if output is None:
            continue
        assert Path(f"{output}{suffix}").read_bytes()[:4] == magic


def assert_exact_columns(actual_rows, expected_rows, name, suffix, columns, start):
    for column in columns:
        for line, (actual_row, expected_row) in enumerate(
            zip(actual_rows[start:], expected_rows[start:], strict=False), start=start + 1
        ):
            assert actual_row[column] == expected_row[column], (
                f"Non-numeric field mismatch for {name}{suffix} at line {line}, column {column + 1}: "
                f"{actual_row[column]} != {expected_row[column]}"
            )


def assert_table_matches(
    actual, expected, name, suffix, rel_tol, abs_tol, *, header=True, exact_names=(), exact_indices=()
):
    assert_tables_close(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol)
    actual_rows = read_table(actual)
    expected_rows = read_table(expected)
    if not actual_rows:
        return
    start = 1 if header else 0
    if exact_names:
        exact_indices = tuple(index for index, column_name in enumerate(actual_rows[0]) if column_name in exact_names)
    assert_exact_columns(actual_rows, expected_rows, name, suffix, exact_indices, start)


def assert_binary_records_match(actual, expected, name, suffix):
    actual = Path(actual)
    expected = Path(expected)
    actual_data = actual.read_bytes()
    expected_data = expected.read_bytes()
    actual_count = len(read_table(actual.with_suffix(".snpinfo"))) - 1
    expected_count = len(read_table(expected.with_suffix(".snpinfo"))) - 1
    assert actual_count == expected_count, f"Record count mismatch for {name}{suffix}"
    candidates = [layout for layout in BINARY_LAYOUTS if len(actual_data) == actual_count * layout.size]
    assert len(candidates) == 1, (
        f"Unsupported binary layout for {name}{suffix}: {len(actual_data)} bytes, {actual_count} records"
    )
    layout = candidates[0]
    assert len(expected_data) == len(actual_data), f"Binary size mismatch for {name}{suffix}"
    actual_records = list(layout.iter_unpack(actual_data))
    expected_records = list(layout.iter_unpack(expected_data))
    assert len(actual_records) == actual_count, f"Truncated records for {name}{suffix}"
    field_types = tuple(char for char in layout.format if char in "fdI")
    for index, (actual_record, expected_record) in enumerate(zip(actual_records, expected_records, strict=True)):
        for column, (observed, reference) in enumerate(zip(actual_record, expected_record, strict=True)):
            kind = field_types[column]
            if kind == "I":
                assert observed == reference, f"Integer mismatch for {name}{suffix}[{index}][{column}]"
                continue
            if math.isnan(observed) and math.isnan(reference):
                continue
            if kind == "f":
                rel_tol, abs_tol = FLOAT32_REL_TOL, FLOAT32_ABS_TOL
            else:
                rel_tol, abs_tol = SAVE_BIN_REL_TOL, SAVE_BIN_ABS_TOL
            assert math.isclose(observed, reference, rel_tol=rel_tol, abs_tol=abs_tol), (
                f"Value mismatch for {name}{suffix}[{index}][{column}]: {observed} != {reference}"
            )


def assert_inverse_matches(actual, expected, name, suffix):
    actual_data = Path(actual).read_bytes()
    expected_data = Path(expected).read_bytes()
    assert len(actual_data) == len(expected_data), f"Size mismatch for {name}{suffix}"
    assert len(actual_data) % INVERSE_LAYOUT.size == 0, f"Truncated record for {name}{suffix}"
    actual_records = INVERSE_LAYOUT.iter_unpack(actual_data)
    expected_records = INVERSE_LAYOUT.iter_unpack(expected_data)
    for index, (actual_record, expected_record) in enumerate(zip(actual_records, expected_records, strict=True)):
        assert actual_record[:2] == expected_record[:2], (
            f"Matrix index mismatch for {name}{suffix}[{index}]: {actual_record[:2]} != {expected_record[:2]}"
        )
        assert math.isclose(actual_record[2], expected_record[2], rel_tol=INVERSE_REL_TOL, abs_tol=INVERSE_ABS_TOL), (
            f"Value mismatch for {name}{suffix}[{index}]: {actual_record[2]} != {expected_record[2]}"
        )


def assert_artifact_matches(actual, expected, name, suffix):
    """Exact bytes first, then a format-specific numeric record or table compare.

    Vector-ISA rounding can move the last bits of a floating-point reduction.
    Identifiers, integer fields, record and matrix shapes, row counts and absent
    values stay exact; only declared float columns use the tight tolerances above.
    """
    actual = Path(actual)
    expected = Path(expected)
    if actual.read_bytes() == expected.read_bytes():
        return
    if suffix == ".fastGWA":
        assert_table_matches(actual, expected, name, suffix, TEXT_REL_TOL, TEXT_ABS_TOL, exact_names=EXACT_COLUMNS)
    elif suffix == ".fastGWA.cinf":
        assert_table_matches(actual, expected, name, suffix, TEXT_REL_TOL, TEXT_ABS_TOL, exact_names={"CHR", "POS"})
    elif suffix == ".fastGWA.fastGWA.residual":
        assert_table_matches(
            actual, expected, name, suffix, TEXT_REL_TOL, TEXT_ABS_TOL, header=False, exact_indices=(0, 1)
        )
    elif suffix == ".fastGWA.reml":
        assert_table_matches(actual, expected, name, suffix, REML_REL_TOL, REML_ABS_TOL, exact_indices=(0,))
    elif suffix == ".fastGWA.bin":
        assert_binary_records_match(actual, expected, name, suffix)
    elif suffix == ".fastGWA.grm.inv":
        assert_inverse_matches(actual, expected, name, suffix)
    else:
        raise AssertionError(f"Artifact mismatch for {name}{suffix}: {expected} vs {actual}")


def compare(
    gcta,
    work,
    name,
    action,
    old_arguments,
    new_arguments,
    suffixes=(".fastGWA",),
    threads=1,
    new_positionals=(),
    reference=None,
    typed_only=False,
):
    reference = _REFERENCE if reference is None else reference
    old = (
        run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads, timeout=300)
        if reference and not typed_only
        else None
    )
    if old is None and not typed_only:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["fastgwa", action, *new_positionals, *new_arguments],
        threads=threads,
        timeout=300,
        thread_flag="--threads",
    )
    if old:
        for suffix in suffixes:
            assert_artifact_matches(Path(f"{new}{suffix}"), Path(f"{old}{suffix}"), name, suffix)
    if typed_only:
        repeat = run_gcta(
            gcta,
            work,
            f"{name}_next_repeat",
            ["fastgwa", action, *new_positionals, *new_arguments],
            threads=threads,
            timeout=300,
            thread_flag="--threads",
        )
        for suffix in suffixes:
            assert Path(f"{new}{suffix}").read_bytes() == Path(f"{repeat}{suffix}").read_bytes(), (
                f"{name}: typed run is not deterministic ({suffix})"
            )
    print(f"Passed typed fastgwa {action} byte equivalence: {name} ({threads} threads)")
    return old, new


def compare_mode(
    gcta,
    work,
    name,
    action,
    old_arguments,
    new_arguments=None,
    suffixes=(".fastGWA",),
    threads=1,
    reference=None,
    typed_only=False,
):
    if new_arguments is None:
        new_arguments = old_arguments
    return compare(
        gcta,
        work,
        name,
        action,
        [*old_arguments, TRIGGERS[action]],
        new_arguments,
        suffixes,
        threads,
        reference=reference,
        typed_only=typed_only,
    )


def compare_loaded(
    gcta,
    work,
    name,
    old_model,
    new_model,
    old_arguments,
    new_arguments=None,
    suffixes=(".fastGWA",),
    threads=1,
    reference=None,
):
    if new_arguments is None:
        new_arguments = old_arguments
    return compare(
        gcta,
        work,
        name,
        "load-model",
        [*old_arguments, "--load-model", Path(f"{old_model}.fastGWA")],
        new_arguments,
        suffixes,
        threads,
        (Path(f"{new_model}.fastGWA"),),
    )


def write_multi_list(path, prefixes, suffix=""):
    path.write_text("".join(f"{prefix}{suffix}\n" for prefix in prefixes), encoding="utf-8")
    return path


def write_input_matrix(work, prefix, markers, chromosomes):
    input_dir = Path(work) / "input"
    inputs = {
        "bfile": ["--bfile", prefix],
    }
    mbfile = write_multi_list(input_dir / "mbfile.txt", [prefix])
    inputs["mbfile"] = ["--mbfile", mbfile]

    bgen_prefixes = {}
    for compression in ("zlib", "none", "zstd"):
        bgen_prefix = input_dir / f"family_{compression}"
        write_bgen(bgen_prefix, markers, chromosomes, compression=compression)
        bgen_prefixes[compression] = bgen_prefix
        inputs[f"bgen-{compression}"] = [
            "--bgen",
            bgen_prefix.with_suffix(".bgen"),
            "--sample",
            bgen_prefix.with_suffix(".sample"),
        ]

    bgen_parts = []
    pgen_parts = []
    for index, (start, stop) in enumerate(((0, len(markers) // 2), (len(markers) // 2, len(markers)))):
        part_markers = markers[start:stop]
        part_chromosomes = chromosomes[start:stop]
        bgen_part = input_dir / f"bgen_part{index}"
        write_bgen(bgen_part, part_markers, part_chromosomes, compression="zstd")
        bgen_parts.append(bgen_part)
        pgen_part = input_dir / f"pgen_part{index}"
        write_pgen(pgen_part, part_markers, part_chromosomes, dosage=True)
        pgen_parts.append(pgen_part)
    mbgen = write_multi_list(input_dir / "mbgen.txt", bgen_parts, ".bgen")
    inputs["mbgen"] = [
        "--mbgen",
        mbgen,
        "--sample",
        bgen_parts[0].with_suffix(".sample"),
    ]
    mpfile = write_multi_list(input_dir / "mpfile.txt", pgen_parts)
    inputs["mpfile"] = ["--mpfile", mpfile]
    inputs["mbpfile"] = ["--mbpfile", mpfile]

    pgen_hardcall = input_dir / "family_pgen_hardcall"
    write_pgen(pgen_hardcall, markers, chromosomes)
    inputs["pfile-hardcall"] = ["--pfile", pgen_hardcall]
    inputs["bpfile"] = ["--bpfile", pgen_hardcall]
    pgen_dosage = input_dir / "family_pgen_dosage"
    write_pgen(pgen_dosage, markers, chromosomes, dosage=True)
    inputs["pfile-dosage"] = ["--pfile", pgen_dosage]
    return inputs


def write_covariate_extras(work, prefix, markers):
    input_dir = Path(work) / "input"
    sample_count = len(markers[0])
    rcovar = input_dir / "ranked.covar"
    rcovar.write_text(
        "".join(
            f"F1\tI{index}\t{'L' if index % 3 == 0 else 'M' if index % 3 == 1 else 'H'}\n"
            for index in range(sample_count)
        ),
        encoding="utf-8",
    )
    sex = input_dir / "sex.txt"
    sex.write_text("".join(f"F1\tI{index}\t{1 + index % 2}\n" for index in range(sample_count)), encoding="utf-8")
    references = input_dir / "references.txt"
    references.write_text(
        "".join(f"rs{index}\t{'G' if index % 2 == 0 else 'A'}\n" for index in range(len(markers))), encoding="utf-8"
    )
    frequencies = input_dir / "frequencies.txt"
    frequencies.write_text("".join(f"rs{index}\tA\t0.25\n" for index in range(len(markers))), encoding="utf-8")
    keep = input_dir / "keep.txt"
    keep.write_text("".join(f"F1\tI{index}\n" for index in range(sample_count)), encoding="utf-8")
    remove = input_dir / "remove.txt"
    remove.write_text(f"F1\tI{sample_count - 1}\n", encoding="utf-8")
    extract = input_dir / "extract.txt"
    extract.write_text("".join(f"rs{index}\n" for index in range(len(markers))), encoding="utf-8")
    exclude = input_dir / "exclude.txt"
    exclude.write_text(f"rs{len(markers) - 1}\n", encoding="utf-8")
    return rcovar, sex, references, frequencies, keep, remove, extract, exclude


def check_artifacts(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, markers, chromosomes = make_family_fixture(
        work, sample_count=64, marker_count=2049, case_fraction=0.4
    )
    sparse = make_sparse(gcta, work, prefix, 1)
    inputs = write_input_matrix(work, prefix, markers, chromosomes)
    rcovar, sex, references, frequencies, keep, remove, extract, exclude = write_covariate_extras(work, prefix, markers)
    envir = write_envir(prefix, len(markers[0]))

    def source(name):
        return inputs[name]

    def mixed(name, pheno_file=pheno):
        return [*source(name), "--grm-sparse", sparse, "--pheno", pheno_file]

    # Every source spelling, BGEN compression/payload variant and PGEN hard-call/dosage input.
    for index, name in enumerate(inputs):
        compare_mode(
            gcta,
            work,
            f"lr_{name.replace('-', '_')}",
            "lr",
            [*source(name), "--pheno", pheno, "--seed", 12345],
            threads=4 if index % 2 else 1,
        )
    compare_mode(
        gcta, work, "lr_bfile_threads4", "lr", ["--bfile", prefix, "--pheno", pheno, "--seed", 12345], threads=4
    )

    # Representative BGEN/PGEN inputs in every mixed model family, with 1/4-thread bfile anchors.
    for action in ("mlm", "exact", "binary"):
        for threads in (1, 4):
            arguments = mixed("bfile")
            if action == "binary":
                arguments = [*arguments, "--mpheno", 2]
            if action == "exact":
                arguments = [*arguments, "--ge", 0.4, 0.6]
            arguments = [*arguments, "--seed", 12345]
            compare_mode(gcta, work, f"{action}_bfile_threads{threads}", action, arguments, threads=threads)
    for action, name in (
        ("mlm", "bgen-zstd"),
        ("mlm", "pfile-dosage"),
        ("exact", "pfile-hardcall"),
        ("binary", "bgen-zlib"),
        ("binary", "pfile-dosage"),
    ):
        arguments = [*mixed(name), "--seed", 12345]
        if action == "binary":
            arguments = [*arguments, "--mpheno", 2]
        if action == "exact":
            arguments = [*arguments, "--ge", 0.4, 0.6]
        compare_mode(gcta, work, f"{action}_{name.replace('-', '_')}", action, arguments, threads=4)

    # Output encoding, implicit no-filter and covariate diagnostics/joint fitting.
    compare_mode(
        gcta,
        work,
        "lr_save_bin_no_filter",
        "lr",
        ["--bfile", prefix, "--pheno", pheno, "--save-bin", "--nofilter", "--seed", 12345],
        suffixes=(".fastGWA.snpinfo", ".fastGWA.bin"),
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "lr_maf_zero_no_filter",
        "lr",
        ["--bfile", prefix, "--pheno", pheno, "--maf", 0, "--seed", 12345],
        threads=1,
    )
    compare_mode(
        gcta,
        work,
        "lr_geno_zero_no_filter",
        "lr",
        ["--bfile", prefix, "--pheno", pheno, "--geno", 0, "--seed", 12345],
        threads=1,
    )
    # The raw covariate combination segfaults in the pinned reference. Keep the
    # typed conditioned-phenotype path and pin repeatability; the independent
    # workflow.fastgwa_save_pheno oracle supplies the numerical residual check.
    covariate_outputs = compare_mode(
        gcta,
        work,
        "lr_covariates",
        "lr",
        [
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--rcovar",
            rcovar,
            "--covar-maxlevel",
            5,
            "--joint-covar",
            "--save-pheno",
            "--test-covar",
            qcovar,
            "--seed",
            12345,
        ],
        suffixes=(".fastGWA", ".fastGWA.cphen"),
        threads=4,
        typed_only=True,
    )
    assert covariate_outputs[1]
    test_covar_console = (work / "lr_covariates_next.console").read_text(encoding="utf-8")
    assert "template:" in test_covar_console and "X size:" in test_covar_console
    compare_mode(
        gcta,
        work,
        "lr_shared_filters",
        "lr",
        [
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--keep",
            keep,
            "--remove",
            remove,
            "--extract",
            extract,
            "--exclude",
            exclude,
            "--chr",
            1,
            "--autosome",
            "--autosome-num",
            22,
            "--update-ref-allele",
            references,
            "--update-freq",
            frequencies,
            "--update-sex",
            sex,
            "--dc",
            1,
            "--max-maf",
            0.5,
            "--info",
            0,
            "--seed",
            12345,
        ],
        threads=1,
        typed_only=True,
    )
    compare_mode(
        gcta,
        work,
        "lr_bgen_hardcall_compatibility",
        "lr",
        [*source("bgen-zlib"), "--pheno", pheno, "--hard-call-thresh", 0.8, "--dosage-call", "--seed", 12345],
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "lr_bgen_qc",
        "lr",
        [
            *source("bgen-zlib"),
            "--pheno",
            pheno,
            "--maf",
            0.01,
            "--max-maf",
            0.45,
            "--geno",
            0.9,
            "--info",
            0.1,
            "--seed",
            12345,
        ],
        threads=1,
    )

    # Vg estimators, fixed components, GRAM residual/confidence and GxE modifiers.
    compare_mode(gcta, work, "mlm_est_reml", "mlm", [*mixed("bfile"), "--est-vg", "REML", "--seed", 12345], threads=1)
    compare_mode(
        gcta,
        work,
        "mlm_est_he_related",
        "mlm",
        [*mixed("bfile"), "--est-vg", "HE", "--rel-only", "--seed", 12345],
        threads=4,
    )
    if os.environ.get("GCTA_TEST_SYSTEM_CLOCK") == "1":
        compare_mode(
            gcta, work, "mlm_est_mcreml", "mlm", [*mixed("bfile"), "--est-vg", "MCREML", "--seed", 12345], threads=1
        )
    else:
        print("MCREML byte differential requires the system-clock test interposition")
    compare_mode(
        gcta,
        work,
        "mlm_fixed_force",
        "mlm",
        [*mixed("bfile"), "--ge", 0.12345678901234566, 0.6, "--force-gwa", "--seed", 12345],
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "mlm_residual_cinf",
        "mlm",
        [
            *mixed("bfile"),
            "--save-fastGWA-mlm-residual",
            "--c-inf",
            "--c-inf-no-filter",
            "--seed",
            12345,
        ],
        [
            *mixed("bfile"),
            "--save-residual",
            "--c-inf",
            "--c-inf-no-filter",
            "--seed",
            12345,
        ],
        suffixes=(".fastGWA", ".fastGWA.fastGWA.residual", ".fastGWA.fastGWA.gamma", ".fastGWA.cinf"),
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "mlm_environment_grid",
        "mlm",
        [
            *mixed("bfile"),
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--est-vg",
            "HE",
            "--rel-only",
            "--grid-size",
            3,
            "--optimal-rho",
            "--noSandwich",
            "--force-gwa",
            "--seed",
            12345,
        ],
        [
            *mixed("bfile"),
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--est-vg",
            "HE",
            "--rel-only",
            "--grid-size",
            3,
            "--optimal-rho",
            "--no-sandwich",
            "--force-gwa",
            "--seed",
            12345,
        ],
        suffixes=(".fastGWA", ".fastGWA.optimalrho"),
        threads=4,
    )

    # Exact inverse methods and binary tuning/output.
    compare_mode(
        gcta,
        work,
        "exact_ldlt",
        "exact",
        [*mixed("bfile"), "--ge", 0.4, 0.6, "--ldlt", "--seed", 12345],
        [*mixed("bfile"), "--ge", 0.4, 0.6, "--inverse", "ldlt", "--seed", 12345],
        threads=4,
    )
    # Binary tuning/output (the shared fixture has enough null markers).
    binary_base = [
        "--bfile",
        prefix,
        "--grm-sparse",
        sparse,
        "--pheno",
        pheno,
        "--mpheno",
        2,
        "--cv-threshold",
        0.2,
        "--tao-start",
        0.01,
        "--seed",
        12345,
    ]
    compare_mode(gcta, work, "binary_tuned", "binary", binary_base, threads=4)
    compare_mode(
        gcta,
        work,
        "mlm_save_bin",
        "mlm",
        [*mixed("bfile"), "--save-bin", "--seed", 12345],
        suffixes=(".fastGWA.snpinfo", ".fastGWA.bin"),
        threads=1,
    )
    compare_mode(
        gcta,
        work,
        "exact_save_bin",
        "exact",
        [*mixed("bfile"), "--ge", 0.4, 0.6, "--save-bin", "--seed", 12345],
        suffixes=(".fastGWA.snpinfo", ".fastGWA.bin"),
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "lr_environment",
        "lr",
        ["--bfile", prefix, "--pheno", pheno, "--qcovar", qcovar, "--envir", envir, "--noSandwich", "--seed", 12345],
        ["--bfile", prefix, "--pheno", pheno, "--qcovar", qcovar, "--envir", envir, "--no-sandwich", "--seed", 12345],
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "binary_save_bin_tuned",
        "binary",
        [*binary_base, "--save-bin"],
        suffixes=(".fastGWA.snpinfo", ".fastGWA.bin"),
        threads=1,
    )

    # Model-only side effects and model loading for LR, MLM, exact and binary models.
    models = {}
    models["lr"] = compare_mode(
        gcta,
        work,
        "model_lr",
        "lr",
        [
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--save-pheno",
            "--model-only",
            "--seed",
            12345,
        ],
        suffixes=(*MODEL_SUFFIXES["linear"], ".fastGWA.cphen"),
        threads=1,
    )
    check_model_magic(models["lr"], "linear")
    models["mlm"] = compare_mode(
        gcta,
        work,
        "model_mlm",
        "mlm",
        [
            *mixed("bfile"),
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--model-only",
            "--save-fastGWA-mlm-residual",
            "--reml-detail",
            "--h2-limit",
            1.2,
            "--seed",
            12345,
        ],
        [
            *mixed("bfile"),
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--model-only",
            "--save-residual",
            "--reml-detail",
            "--h2-limit",
            1.2,
            "--seed",
            12345,
        ],
        suffixes=(
            *MODEL_SUFFIXES["linear"],
            ".fastGWA.fastGWA.residual",
            ".fastGWA.fastGWA.gamma",
            ".fastGWA.reml",
        ),
        threads=4,
    )
    check_model_magic(models["mlm"], "linear")
    models["exact"] = compare_mode(
        gcta,
        work,
        "model_exact",
        "exact",
        [
            *mixed("bfile"),
            "--ge",
            0.4,
            0.6,
            "--model-only",
            "--save-inv",
            "--seed",
            12345,
        ],
        suffixes=(*MODEL_SUFFIXES["linear"], ".fastGWA.grm.id", ".fastGWA.grm.inv"),
        threads=1,
    )
    check_model_magic(models["exact"], "linear")
    exact_detail_model = compare_mode(
        gcta,
        work,
        "model_exact_reml_detail",
        "exact",
        [*mixed("bfile"), "--reml-detail", "--h2-limit", 1.2, "--model-only", "--seed", 12345],
        suffixes=(*MODEL_SUFFIXES["linear"], ".fastGWA.reml"),
        threads=4,
    )
    check_model_magic(exact_detail_model, "linear")
    models["binary"] = compare_mode(
        gcta,
        work,
        "model_binary",
        "binary",
        [
            *binary_base,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--model-only",
            "--reml-detail",
            "--c-inf",
            "--c-inf-no-filter",
        ],
        suffixes=(*MODEL_SUFFIXES["binary"], ".fastGWA.reml", ".fastGWA.cinf"),
        threads=4,
    )
    check_model_magic(models["binary"], "binary")

    for index, action in enumerate(("lr", "mlm", "exact")):
        compare_loaded(
            gcta,
            work,
            f"loaded_{action}",
            *models[action],
            ["--bfile", prefix, "--seed", 12345],
            threads=4 if index % 2 else 1,
        )
    compare_loaded(
        gcta,
        work,
        "loaded_binary",
        *models["binary"],
        ["--bfile", prefix, "--seed", 12345],
        threads=4,
    )
    compare_loaded(
        gcta,
        work,
        "loaded_lr_save_bin",
        *models["lr"],
        ["--bfile", prefix, "--save-bin", "--nofilter", "--seed", 12345],
        suffixes=(".fastGWA.snpinfo", ".fastGWA.bin"),
        threads=1,
    )

    # Loading the exact inverse generated beside the exact model reproduces the direct primary artifact.
    old_inverse = Path(f"{models['exact'][0]}.fastGWA")
    new_inverse = Path(f"{models['exact'][1]}.fastGWA")
    compare_mode(
        gcta,
        work,
        "exact_load_inverse",
        "exact",
        [*mixed("bfile"), "--ge", 0.4, 0.6, "--load-inv", old_inverse, "--seed", 12345],
        [*mixed("bfile"), "--ge", 0.4, 0.6, "--load-inv", new_inverse, "--seed", 12345],
        threads=4,
    )
    compare_mode(
        gcta,
        work,
        "mlm_load_inverse",
        "mlm",
        [*mixed("bfile"), "--load-inv", old_inverse, "--seed", 12345],
        [*mixed("bfile"), "--load-inv", new_inverse, "--seed", 12345],
        threads=1,
    )

    # GxE models carry their environment; --no-sandwich remains a second-step modifier.
    environment_model = compare_mode(
        gcta,
        work,
        "model_environment",
        "mlm",
        [
            *mixed("bfile"),
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--joint-covar",
            "--ge",
            0.4,
            0.6,
            "--model-only",
            "--seed",
            12345,
        ],
        suffixes=MODEL_SUFFIXES["linear"],
        threads=1,
    )
    check_model_magic(environment_model, "linear")
    compare_loaded(
        gcta,
        work,
        "loaded_environment_no_sandwich",
        *environment_model,
        ["--bfile", prefix, "--noSandwich", "--seed", 12345],
        ["--bfile", prefix, "--no-sandwich", "--seed", 12345],
        threads=4,
    )


def next_status(gcta, work, name, arguments):
    output = Path(work) / name
    status = run_next(gcta, work, name, ["fastgwa", *arguments, "--out", output])
    return status, output


def check_errors(gcta, work):
    work = Path(work)
    prefix, pheno, qcovar, _, _ = make_family_fixture(work, sample_count=64, marker_count=257)
    sparse = make_sparse(gcta, work, prefix, 1)
    envir = write_envir(prefix, 64)

    help_output = work / "help"
    status = run_next(gcta, work, "help", ["fastgwa", "lr", "--help"])
    assert status == 0
    assert not Path(f"{help_output}.log").exists()

    valid = ["lr", "--bfile", prefix, "--pheno", pheno]
    usage_cases = {
        "missing_input": ["lr", "--pheno", pheno],
        "missing_pheno": ["lr", "--bfile", prefix],
        "missing_sparse": ["mlm", "--bfile", prefix, "--pheno", pheno],
        "sparse_lr": ["lr", "--bfile", prefix, "--grm-sparse", sparse, "--pheno", pheno],
        "bgen_without_sample": ["lr", "--bgen", prefix.with_suffix(".bed"), "--pheno", pheno],
        "residual_exact": [
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--save-residual",
        ],
        "exact_environment_rejected": [
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--envir",
            envir,
        ],
        "nan_maf": [*valid, "--maf", "nan"],
        "inf_ge": [
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--ge",
            "inf",
            "0.6",
        ],
        "grid_too_small": [*valid, "--envir", qcovar, "--grid-size", 1],
        "legacy_spelling": [*valid, "--fastGWA-lr"],
        "no_marker_noop": [*valid, "--no-marker"],
        "dosage_noop": [*valid, "--dosage"],
        "constraint_noop": [*valid, "--gwa-no-constrain"],
        "load_model_and_save": ["load-model", work / "missing", "--bfile", prefix, "--model-only"],
    }
    # GLMM load-model burden is valid and covered by burden_features. A burden
    # without its set list is a usage error; a named but unreadable model is a
    # runtime error, not a global rejection of burden/set-list.
    genes = work / "input" / "genes.txt"
    genes.write_text("gene chr start end strand\nGENE1 1 1000 1100 +\n", encoding="utf-8")
    usage_cases["burden_missing_set_list"] = ["load-model", prefix, "--bfile", prefix, "--burden"]
    for name, arguments in usage_cases.items():
        status, output = next_status(gcta, work, name, arguments)
        assert status == 2, f"Usage case {name} returned {status}"
        assert not Path(f"{output}.log").exists(), f"Usage case {name} opened a log"

    runtime_cases = [
        (
            "burden_missing_model",
            ["load-model", prefix, "--bfile", prefix, "--burden", "--set-list", genes],
            "can't read",
        ),
        ("set_list_missing_model", ["load-model", prefix, "--bfile", prefix, "--set-list", genes], "can't read"),
    ]
    runtime_cases.append(
        (
            "unknown_inverse",
            [
                "exact",
                "--bfile",
                prefix,
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--ge",
                0.4,
                0.6,
                "--inverse",
                "cg",
            ],
            "unknown matrix inverse method.",
        )
    )
    constant = work / "input" / "constant.phen"
    constant.write_text("".join(f"F1\tI{index}\t1\n" for index in range(64)), encoding="utf-8")
    runtime_cases.append(("constant_pheno", ["lr", "--bfile", prefix, "--pheno", constant], "the Vp is below 1e-5"))
    runtime_cases.append(("missing_model", ["load-model", work / "absent_model", "--bfile", prefix], "can't read"))
    runtime_cases.append(
        (
            "mlm_too_few_markers",
            ["mlm", "--bfile", prefix, "--grm-sparse", sparse, "--pheno", pheno, "--ge", 0.4, 0.6, "--seed", 12345],
            "can't read 2000 SNPs",
        )
    )
    runtime_cases.append(
        (
            "mcreml_environment",
            [
                "mlm",
                "--bfile",
                prefix,
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--envir",
                envir,
                "--est-vg",
                "MCREML",
            ],
            "Unknown method to estimate the Vg",
        )
    )
    # A later sample file in another order used to pass the consistency check
    # (the mismatch was overwritten) and was read in the first file's order.
    reordered_dir = work / "input" / "reordered_fam"
    reordered_dir.mkdir(parents=True, exist_ok=True)
    reordered = reordered_dir / "part"
    for suffix in (".bed", ".bim"):
        shutil.copyfile(Path(f"{prefix}{suffix}"), Path(f"{reordered}{suffix}"))
    fam_lines = Path(f"{prefix}.fam").read_text(encoding="utf-8").splitlines()
    fam_lines[0], fam_lines[1] = fam_lines[1], fam_lines[0]
    Path(f"{reordered}.fam").write_text("\n".join(fam_lines) + "\n", encoding="utf-8")
    reordered_mbfile = write_multi_list(reordered_dir / "mbfile.txt", [prefix, reordered])
    runtime_cases.append(
        (
            "mbfile_sample_order",
            ["lr", "--mbfile", reordered_mbfile, "--pheno", pheno],
            "GCTA requires all files with same sample information.",
        )
    )
    for name, arguments, diagnostic in runtime_cases:
        status, output = next_status(gcta, work, name, arguments)
        assert status == 1, f"Runtime case {name} returned {status}"
        assert Path(f"{output}.log").exists(), f"Runtime case {name} did not open a log"
        console = Path(work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, f"Missing {diagnostic!r} for {name}:\n{console}"
        print(f"Passed typed fastgwa runtime error contract: {name}")

    # The GLMM model container used to be written without checking its
    # stream (K20): a directory at its path now ends the run. The fit needs
    # the 2000-SNP tuning set of the artifacts fixture.
    model_work = work / "model_fixture"
    model_prefix, model_pheno, model_qcovar, _, _ = make_family_fixture(
        model_work, sample_count=64, marker_count=2049, case_fraction=0.4
    )
    model_sparse = make_sparse(gcta, model_work, model_prefix, 1)
    Path(f"{model_work}/unwritable_model.fastGWA.mdl.bin2").mkdir(parents=True, exist_ok=True)
    status, _ = next_status(
        gcta,
        model_work,
        "unwritable_model",
        [
            "binary",
            "--bfile",
            model_prefix,
            "--grm-sparse",
            model_sparse,
            "--pheno",
            model_pheno,
            "--mpheno",
            2,
            "--qcovar",
            model_qcovar,
            "--joint-covar",
            "--model-only",
            "--seed",
            12345,
        ],
    )
    assert status == 1, f"unwritable_model returned {status}"
    console = (model_work / "unwritable_model.console").read_text(encoding="utf-8")
    assert "cannot open the file [" in console, console

    # An LR model estimates no variance components but still saves them: the
    # container used to carry indeterminate bytes, so two saves differed.
    model_arguments = ["lr", "--bfile", prefix, "--pheno", pheno, "--model-only"]
    saved = []
    for run in (1, 2):
        status, _ = next_status(gcta, work, f"repeatable_model_{run}", model_arguments)
        assert status == 0, f"repeatable_model_{run} returned {status}"
        saved.append((work / f"repeatable_model_{run}.fastGWA.mdl.bin").read_bytes())
    assert saved[0] == saved[1], "two saves of one LR model differ"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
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
    if args.scenario == "artifacts":
        check_artifacts(args.gcta, Path(args.work))
    else:
        check_errors(args.gcta, Path(args.work))
    print(f"Passed typed fastgwa scenario: {args.scenario}")


if __name__ == "__main__":
    main()
