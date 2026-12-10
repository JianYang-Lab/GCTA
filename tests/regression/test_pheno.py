#!/usr/bin/env python3

"""Typed phenotype and sample parsing regression tests.

Phenotype selection, sample files and BGEN sample handling ride `data
make-bed` and `data freq`; file-content failures keep the v2 loader
diagnostics at runtime, while missing list files are parse-time usage
rejections of the typed actions.
"""

import argparse
import math
import os
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

SAMPLE_COUNT = 8
MARKERS = [
    [0, 1, 2, 0, 1, 2, 1, 0],
    [2, 1, 0, 2, 1, 0, 2, 1],
    [0, 0, 1, 2, 2, 1, 0, 2],
    [2, 0, 1, 2, 0, 1, 2, 0],
]
SCENARIOS = (
    "bgen_sample",
    "bgen_sample_bad_header",
    "bgen_sample_inconsistent_row",
    "fam_variations",
    "fam_short_row",
    "pheno_numeric_missing",
    "pheno_inconsistent_rows",
    "pheno_duplicate_ids",
    "pheno_too_few_columns",
    "pheno_missing_selected_column",
    "duplicate_keep_remove",
    "keep_one_column",
    "keep_missing_file",
    "remove_all",
)


def make_fixture(work, input_format="plink"):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    prefix = work / "input" / "data"
    if input_format == "bgen":
        write_bgen(prefix, MARKERS)
    else:
        write_plink(prefix, MARKERS)
    return prefix


def input_arguments(prefix, input_format="plink"):
    if input_format == "bgen":
        return [
            "--bgen",
            prefix.with_suffix(".bgen"),
            "--sample",
            prefix.with_suffix(".sample"),
        ]
    return ["--bfile", prefix]


def assert_v2(output):
    """The typed run routed to the v2 writer: no legacy banner, log present."""
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {output}"
    assert Path(f"{output}.log").exists(), f"Missing typed run log: {output}"


def assert_fam(path, rows):
    expected = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    assert Path(path).read_text(encoding="utf-8") == expected


def expected_fam(indices, phenotypes=None):
    rows = []
    for index in indices:
        phenotype = "nan" if phenotypes is None else phenotypes[index]
        rows.append(("F1", f"I{index}", 0, 0, 0, phenotype))
    return rows


def assert_frequencies(path, sample_indices):
    rows = read_table(path)
    assert rows[0] == ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
    assert len(rows) == len(MARKERS) + 1
    for marker_index, (fields, marker) in enumerate(zip(rows[1:], MARKERS, strict=False)):
        observed = [marker[index] for index in sample_indices if marker[index] is not None]
        expected_frequency = sum(observed) / (2.0 * len(observed))
        assert fields[:5] == ["1", f"rs{marker_index}", str(1000 + marker_index), "A", "G"]
        assert math.isclose(float(fields[5]), expected_frequency, rel_tol=0.0, abs_tol=1e-6)
        assert fields[6] == str(2 * len(observed))


def run_make_bed(gcta, work, name, arguments):
    output = run_gcta(gcta, work, name, ["data", "make-bed", *arguments], threads=1)
    assert_v2(output)
    return output


def write_bgen_sample(prefix, sex_values=None, bad_header=False, inconsistent_row=False):
    if sex_values is None:
        sex_values = ("0", "1", "2", "NA", "NAN", "na", "nan", "other")
    first_id = "BAD" if bad_header else "ID_1"
    lines = [f"{first_id}\tID_2\tmissing\tsex", "0\t0\t0\tD"]
    for index in range(SAMPLE_COUNT):
        row = f"F{index}\tsample-{index}\t0\t{sex_values[index]}"
        if inconsistent_row and index == 0:
            row = row.rsplit("\t", 1)[0]
        lines.append(row)
    prefix.with_suffix(".sample").write_text("\r\n".join(lines) + "\r\n", encoding="utf-8")


def check_bgen_sample(gcta, work):
    prefix = make_fixture(work, "bgen")
    write_bgen_sample(prefix)
    output = run_make_bed(gcta, work, "converted", input_arguments(prefix, "bgen"))
    expected_sex = (0, 1, 2, 0, 0, 0, 0, 0)
    assert_fam(
        output.with_suffix(".fam"),
        [(f"F{index}", f"sample-{index}", 0, 0, expected_sex[index], "nan") for index in range(SAMPLE_COUNT)],
    )


def check_fam_variations(gcta, work):
    prefix = make_fixture(work)
    rows = []
    expected = []
    for index in range(SAMPLE_COUNT):
        fields = [f"F{index}", f"I{index}", f"P{index}", f"M{index}", str(index % 3), str(index + 0.5)]
        fields.extend(f"extra-{index}-{column}" for column in range(index % 3))
        rows.append("\t".join(fields))
        expected.append((f"F{index}", f"I{index}", f"P{index}", f"M{index}", index % 3, "nan"))
    prefix.with_suffix(".fam").write_text("\n".join(rows) + "\n", encoding="utf-8")
    output = run_make_bed(gcta, work, "converted", input_arguments(prefix))
    assert_fam(output.with_suffix(".fam"), expected)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert console.count("have different elements") == SAMPLE_COUNT - 1


def write_phenotypes(path, rows):
    Path(path).write_text("\n".join(" ".join(map(str, row)) for row in rows) + "\n", encoding="utf-8")


def check_pheno_numeric_missing(gcta, work):
    prefix = make_fixture(work)
    pheno = Path(work) / "phenotypes.txt"
    second_values = ("1.25", "-9", "NA", "-2.5", ".", "NaN", "1e1", "not-a-number")
    write_phenotypes(
        pheno,
        [("F1", f"I{index}", 100 + index, second_values[index]) for index in range(SAMPLE_COUNT)],
    )
    arguments = [*input_arguments(prefix), "--pheno", pheno, "--mpheno", 2]
    output = run_make_bed(gcta, work, "converted", arguments)
    retained = (0, 3, 6)
    phenotypes = {0: "1.25", 3: "-2.5", 6: "10"}
    assert_fam(output.with_suffix(".fam"), expected_fam(retained, phenotypes))
    frequency = run_gcta(gcta, work, "frequency", ["data", "freq", *arguments], threads=1)
    assert_v2(frequency)
    assert_frequencies(frequency.with_suffix(".frq"), retained)


def check_pheno_inconsistent_rows(gcta, work):
    prefix = make_fixture(work)
    pheno = Path(work) / "phenotypes.txt"
    rows = [
        ("F1", "I0", "0.5"),
        ("F1", "I1", "1.5", "101"),
        ("F1", "I2", "2.5", "102", "202"),
        *[("F1", f"I{index}", f"{index}.5") for index in range(3, SAMPLE_COUNT)],
    ]
    write_phenotypes(pheno, rows)
    arguments = [*input_arguments(prefix), "--pheno", pheno, "--mpheno", 1]
    output = run_make_bed(gcta, work, "converted", arguments)
    assert_fam(
        output.with_suffix(".fam"),
        expected_fam(range(SAMPLE_COUNT), {index: f"{index}.5" for index in range(SAMPLE_COUNT)}),
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    for line_number in (2, 3, 4):
        assert f"line {line_number} has different number of columns." in console


def check_duplicate_keep_remove(gcta, work):
    prefix = make_fixture(work)
    keep = Path(work) / "keep.txt"
    remove = Path(work) / "remove.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in (6, 2, 2, 4, 6, 0, 0)), encoding="utf-8")
    remove.write_text("".join(f"F1 I{index}\n" for index in (2, 7, 2)), encoding="utf-8")
    arguments = [*input_arguments(prefix), "--keep", keep, "--remove", remove]
    output = run_make_bed(gcta, work, "converted", arguments)
    retained = (0, 4, 6)
    assert_fam(output.with_suffix(".fam"), expected_fam(retained))
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "3 duplicated samples were ignored in the list." in console
    assert "1 duplicated samples were ignored in the list." in console
    frequency = run_gcta(gcta, work, "frequency", ["data", "freq", *arguments], threads=1)
    assert_v2(frequency)
    assert_frequencies(frequency.with_suffix(".frq"), retained)


def expect_rejection(gcta, work, name, arguments):
    """A typed parse rejection: exit 2, no log, no legacy fallback banner."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [str(Path(gcta).resolve()), *map(str, arguments)]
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
    assert result.returncode == 2, f"{name}: expected usage rejection exit 2, got {result.returncode}:\n{result.stdout}"
    assert not (work / f"{name}.log").exists(), f"{name}: usage rejection created a log file"
    assert "Accepted options:" not in result.stdout, f"{name}: unexpected legacy fallback"


def check_error(gcta, work, scenario, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, scenario, [*arguments, "--out", work / scenario])
    console = (work / f"{scenario}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {scenario}"


def check_error_scenario(gcta, work, scenario):
    work = Path(work)
    input_format = "bgen" if scenario.startswith("bgen_") else "plink"
    prefix = make_fixture(work, input_format)
    arguments = input_arguments(prefix, input_format)
    action = "make-bed"
    if scenario == "bgen_sample_bad_header":
        write_bgen_sample(prefix, bad_header=True)
        diagnostic = "invalid sample file"
    elif scenario == "bgen_sample_inconsistent_row":
        write_bgen_sample(prefix, inconsistent_row=True)
        diagnostic = "line 3 has different number of columns."
    elif scenario == "fam_short_row":
        lines = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
        lines[0] = " ".join(lines[0].split()[:5])
        prefix.with_suffix(".fam").write_text("\n".join(lines) + "\n", encoding="utf-8")
        diagnostic = "line 1 has elements less than 6"
    elif scenario == "pheno_duplicate_ids":
        pheno = work / "phenotypes.txt"
        write_phenotypes(
            pheno,
            [("F1", "I0" if index == 1 else f"I{index}", index + 1) for index in range(SAMPLE_COUNT)],
        )
        arguments.extend(("--pheno", pheno))
        diagnostic = "duplicated IDs found in the phenotype data."
    elif scenario == "pheno_too_few_columns":
        pheno = work / "phenotypes.txt"
        write_phenotypes(pheno, [("F1", f"I{index}") for index in range(SAMPLE_COUNT)])
        arguments.extend(("--pheno", pheno))
        diagnostic = "has less than 3 columns"
    elif scenario == "pheno_missing_selected_column":
        pheno = work / "phenotypes.txt"
        rows = [("F1", "I0", "1", "10")]
        rows.extend(("F1", f"I{index}", index + 1) for index in range(1, SAMPLE_COUNT))
        write_phenotypes(pheno, rows)
        arguments.extend(("--pheno", pheno, "--mpheno", 2))
        diagnostic = "line 2 has not enough elements"
    elif scenario == "keep_one_column":
        keep = work / "keep.txt"
        keep.write_text("I0\n", encoding="utf-8")
        arguments.extend(("--keep", keep))
        action = "freq"
        diagnostic = "has less than 2 columns."
    elif scenario == "keep_missing_file":
        # A missing list file fails the typed option validation before any
        # data is read: exit 2 without a log.
        expect_rejection(
            gcta,
            work,
            "keep_missing_file",
            ["data", "freq", *arguments, "--keep", work / "absent.txt", "--out", work / "keep_missing_file"],
        )
        return
    else:
        remove = work / "remove.txt"
        remove.write_text("".join(f"F1 I{index}\n" for index in range(SAMPLE_COUNT)), encoding="utf-8")
        arguments.extend(("--remove", remove))
        action = "freq"
        diagnostic = "0 individual remains for further analysis."
    check_error(gcta, work, scenario, ["data", action, *arguments], diagnostic)


def main():
    parser = argparse.ArgumentParser(description="GCTA v2 phenotype and sample parsing regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    if args.scenario == "bgen_sample":
        check_bgen_sample(args.gcta, work)
    elif args.scenario == "fam_variations":
        check_fam_variations(args.gcta, work)
    elif args.scenario == "pheno_numeric_missing":
        check_pheno_numeric_missing(args.gcta, work)
    elif args.scenario == "pheno_inconsistent_rows":
        check_pheno_inconsistent_rows(args.gcta, work)
    elif args.scenario == "duplicate_keep_remove":
        check_duplicate_keep_remove(args.gcta, work)
    else:
        check_error_scenario(args.gcta, work, args.scenario)
    print(f"Passed Pheno regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
