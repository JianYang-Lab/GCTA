#!/usr/bin/env python3

"""Covariate design-matrix regression through the standalone diagnostic.

`data test-covar <template>` carries the typed `--test-covar` diagnostic
(the raw and mapped design matrices printed by the Covar module); the
printed matrices are checked against independent encodings for every
covariate combination, including NA filtering and the covariate-file
failures. The joint `fastgwa lr --test-covar` association diagnostics are
covered by the typed fastGWA suite.
"""

import argparse
import math
from pathlib import Path

from gcta_runner import assert_floats_close, run_gcta
from plink import synthetic_markers, write_plink
from test_errors import expect_error

SAMPLE_COUNT = 8
FLAGS = ("qcovar", "covar", "rcovar", "envir")
COMBINATIONS = (
    ("qcovar",),
    ("covar",),
    ("qcovar", "covar"),
    ("rcovar",),
    ("qcovar", "rcovar"),
    ("covar", "rcovar"),
    ("qcovar", "covar", "rcovar"),
    ("envir",),
    ("qcovar", "envir"),
    ("covar", "envir"),
    ("qcovar", "covar", "envir"),
    ("rcovar", "envir"),
    ("qcovar", "rcovar", "envir"),
    ("covar", "rcovar", "envir"),
    ("qcovar", "covar", "rcovar", "envir"),
)
ERROR_SCENARIOS = (
    "duplicate_ids",
    "non_numeric",
    "single_level",
    "single_rank_level",
    "disjoint_samples",
)
SCENARIOS = tuple("_".join(flags) for flags in COMBINATIONS) + ("na_filtering",) + ERROR_SCENARIOS

QCOVAR_TEXT = (
    ("-1.5", "0", "2.25", "3.5", "-4", "5.25", "6", "7.75"),
    ("10", "11", "12", "13", "14", "15", "16", "17"),
)
COVAR_TEXT = (
    ("B", "A", "C", "B", "A", "C", "B", "A"),
    ("M", "F", "M", "F", "M", "F", "M", "F"),
)
RCOVAR_TEXT = (
    ("H", "L", "M", "H", "L", "M", "H", "L"),
    ("high", "low", "low", "high", "low", "high", "high", "low"),
)
ENVIR_TEXT = (
    ("0.5", "-1", "2", "3.25", "4", "-5.5", "6", "7"),
    ("8", "6.5", "5", "3.5", "2", "0.5", "-1", "-2.5"),
)

RAW_COLUMNS = {
    "qcovar": [[float(value) for value in column] for column in QCOVAR_TEXT],
    "covar": [
        [0.0, 1.0, 2.0, 0.0, 1.0, 2.0, 0.0, 1.0],
        [0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0],
    ],
    "rcovar": [
        [0.0, 1.0, 2.0, 0.0, 1.0, 2.0, 0.0, 1.0],
        [0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0],
    ],
    "envir": [],
}
TRANSFORMED_COLUMNS = {
    "qcovar": RAW_COLUMNS["qcovar"],
    "covar": [
        [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
    ],
    "rcovar": [
        [
            -1.0 / math.sqrt(2.0),
            0.0,
            1.0 / math.sqrt(2.0),
            -1.0 / math.sqrt(2.0),
            0.0,
            1.0 / math.sqrt(2.0),
            -1.0 / math.sqrt(2.0),
            0.0,
        ],
        [
            1.0 / math.sqrt(6.0),
            -math.sqrt(2.0 / 3.0),
            1.0 / math.sqrt(6.0),
            1.0 / math.sqrt(6.0),
            -math.sqrt(2.0 / 3.0),
            1.0 / math.sqrt(6.0),
            1.0 / math.sqrt(6.0),
            -math.sqrt(2.0 / 3.0),
        ],
        [
            -1.0 / math.sqrt(2.0),
            1.0 / math.sqrt(2.0),
            1.0 / math.sqrt(2.0),
            -1.0 / math.sqrt(2.0),
            1.0 / math.sqrt(2.0),
            -1.0 / math.sqrt(2.0),
            -1.0 / math.sqrt(2.0),
            1.0 / math.sqrt(2.0),
        ],
    ],
    "envir": [[float(value) for value in column] for column in ENVIR_TEXT],
}


def write_columns(path, columns, header=None):
    text = "" if header is None else header + "\n"
    text += "".join(
        f"F1 I{index} " + " ".join(column[index] for column in columns) + "\n" for index in range(SAMPLE_COUNT)
    )
    Path(path).write_text(text, encoding="utf-8")


def make_fixture(work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    prefix = work / "input" / "data"
    write_plink(prefix, synthetic_markers(sample_count=SAMPLE_COUNT, marker_count=4))
    paths = {flag: work / f"{flag}.txt" for flag in FLAGS}
    write_columns(paths["qcovar"], QCOVAR_TEXT, "FID IID Q1 Q2")
    write_columns(paths["covar"], COVAR_TEXT, "#FID IID C1 C2")
    write_columns(paths["rcovar"], RCOVAR_TEXT)
    write_columns(paths["envir"], ENVIR_TEXT)
    template = work / "samples.txt"
    template.write_text(
        "FID IID\n" + "".join(f"F1 I{index}\n" for index in range(SAMPLE_COUNT)),
        encoding="utf-8",
    )
    pheno = work / "pheno.txt"
    pheno.write_text("".join(f"F1 I{index} {0.5 * index}\n" for index in range(SAMPLE_COUNT)), encoding="utf-8")
    return prefix, template, paths, pheno


def replace_value(path, sample, column, value):
    path = Path(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    for index, line in enumerate(lines):
        fields = line.split()
        if len(fields) >= 2 and fields[:2] == ["F1", f"I{sample}"]:
            fields[column + 2] = value
            lines[index] = " ".join(fields)
            break
    else:
        raise AssertionError(f"Sample I{sample} not found in {path}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def arguments_for(prefix, template, paths, pheno, flags):
    arguments = ["data", "test-covar", template]
    for flag in FLAGS:
        if flag in flags:
            arguments.extend((f"--{flag}", paths[flag]))
    return arguments


def read_designs(output, expected_samples):
    lines = Path(f"{output}.console").read_text(encoding="utf-8").splitlines()
    assert "template: 8" in lines, f"Unexpected template sample count: {output}"
    starts = [index for index, line in enumerate(lines) if line.startswith("samples ")]
    assert len(starts) == 2, f"Expected raw and transformed matrices: {output}"
    designs = []
    for start in starts:
        assert lines[start] == f"samples {expected_samples}"
        assert lines[start + 1].startswith("X size: ")
        size = int(lines[start + 1].split(": ")[1])
        assert size % expected_samples == 0
        column_count = size // expected_samples
        matrix = []
        for line in lines[start + 2 : start + 2 + column_count]:
            fields = line.split()
            assert len(fields) == expected_samples, f"Malformed design-matrix row: {line}"
            matrix.append([float(value) for value in fields])
        designs.append(matrix)
    return designs


def expected_designs(flags, indices):
    raw = []
    transformed = []
    for flag in FLAGS:
        if flag not in flags:
            continue
        raw.extend([[column[index] for index in indices] for column in RAW_COLUMNS[flag]])
        transformed.extend([[column[index] for index in indices] for column in TRANSFORMED_COLUMNS[flag]])
    return raw, transformed


def assert_design(actual, expected, label):
    assert len(actual) == len(expected), f"Column count mismatch for {label}"
    for index, (observed, reference) in enumerate(zip(actual, expected, strict=False)):
        assert_floats_close(
            observed,
            reference,
            f"{label}, column {index + 1}",
            rel_tol=0.0,
            abs_tol=6e-7,
        )


def assert_typed_run(output):
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {output}"
    assert Path(f"{output}.log").exists(), f"Missing typed run log: {output}"


def check_combination(gcta, work, flags, indices=range(SAMPLE_COUNT), na_filtering=False):
    prefix, template, paths, pheno = make_fixture(work)
    if na_filtering:
        replace_value(paths["qcovar"], 0, 0, "NA")
        replace_value(paths["covar"], 3, 0, "NaN")
        replace_value(paths["rcovar"], 4, 0, ".")
        replace_value(paths["envir"], 5, 0, "-9")
    output = run_gcta(
        gcta,
        work,
        "covar",
        arguments_for(prefix, template, paths, pheno, flags),
        threads=1,
    )
    assert_typed_run(output)
    actual_raw, actual_transformed = read_designs(output, len(indices))
    expected_raw, expected_transformed = expected_designs(flags, indices)
    assert_design(actual_raw, expected_raw, f"{output} raw design")
    assert_design(actual_transformed, expected_transformed, f"{output} transformed design")


def expect_covar_error(gcta, work, scenario, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, scenario, [*arguments, "--out", work / scenario])
    console = (work / f"{scenario}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {scenario}"


def check_error(gcta, work, scenario):
    prefix, template, paths, pheno = make_fixture(work)
    flags = ("qcovar",)
    if scenario == "duplicate_ids":
        with paths["qcovar"].open("a", encoding="utf-8") as stream:
            stream.write("F1 I0 9 18\n")
        diagnostic = "duplicated FID+IID in the covariate file."
    elif scenario == "non_numeric":
        replace_value(paths["qcovar"], 2, 0, "not_a_number")
        diagnostic = f"line 4 contains non-numeric values in [{paths['qcovar']}]."
    elif scenario == "single_level":
        write_columns(paths["covar"], (("B",) * SAMPLE_COUNT, COVAR_TEXT[1]), "#FID IID C1 C2")
        flags = ("covar",)
        diagnostic = "column 0, can't specify inconsistent or single covariate labels."
    elif scenario == "single_rank_level":
        write_columns(paths["rcovar"], (("H",) * SAMPLE_COUNT, RCOVAR_TEXT[1]))
        flags = ("covar", "rcovar")
        diagnostic = "column 0, can't specify inconsistent or single ranked covariate labels."
    else:
        paths["covar"].write_text(
            paths["covar"].read_text(encoding="utf-8").replace("F1 ", "F2 "),
            encoding="utf-8",
        )
        flags = ("qcovar", "covar")
        diagnostic = "no covariate to be included."
    expect_covar_error(
        gcta,
        work,
        scenario,
        arguments_for(prefix, template, paths, pheno, flags),
        diagnostic,
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA covariate design-matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario in ERROR_SCENARIOS:
        check_error(args.gcta, work, args.scenario)
    elif args.scenario == "na_filtering":
        check_combination(
            args.gcta,
            work,
            FLAGS,
            indices=(1, 2, 6, 7),
            na_filtering=True,
        )
    else:
        check_combination(args.gcta, work, args.scenario.split("_"))
    print(f"Passed covariate design-matrix regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
