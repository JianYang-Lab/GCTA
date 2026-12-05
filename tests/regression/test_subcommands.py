#!/usr/bin/env python3

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import (
    assert_floats_close,
    assert_grm_equal,
    read_floats,
    run_gcta,
)
from plink import expected_grm
from test_legacy_commands import make_basic_fixture
from test_workflows import write_keep_file


def compare_artifacts(new_output, old_output, suffixes):
    for suffix in suffixes:
        new_path = Path(f"{new_output}{suffix}")
        old_path = Path(f"{old_output}{suffix}")
        assert new_path.exists(), f"Subcommand did not create {new_path}"
        assert old_path.exists(), f"Legacy flags did not create {old_path}"
        assert new_path.read_bytes() == old_path.read_bytes(), (
            f"Artifact mismatch for {suffix}: {new_path} != {old_path}"
        )


def run_pair(gcta, work, label, new_arguments, old_arguments, suffixes, threads=1):
    new_output = run_gcta(gcta, Path(work) / "new" / label, label, new_arguments, threads=threads)
    old_output = run_gcta(gcta, Path(work) / "old" / label, label, old_arguments, threads=threads)
    compare_artifacts(new_output, old_output, suffixes)
    return new_output, old_output


def check_make_grm(gcta, work, prefix, markers, threads):
    new_output, old_output = run_pair(
        gcta,
        work,
        f"threads_{threads}",
        ["make-grm", "--bfile", prefix],
        ["--bfile", prefix, "--make-grm"],
        (".grm.bin", ".grm.N.bin", ".grm.id"),
        threads=threads,
    )
    assert_grm_equal(new_output, old_output)
    expected_values, expected_counts = expected_grm(markers, 0)
    for output in (new_output, old_output):
        assert_floats_close(read_floats(Path(f"{output}.grm.bin")), expected_values, output)
        assert_floats_close(read_floats(Path(f"{output}.grm.N.bin")), expected_counts, output)


def check_greml(gcta, data_dir, work):
    legacy = Path(data_dir) / "gcta_legacy" / "test"
    pheno = legacy.with_suffix(".phen")
    keep = write_keep_file(data_dir, work)
    grm = run_gcta(
        gcta,
        work / "grm_input",
        "grm",
        ["--bfile", legacy, "--keep", keep, "--make-grm"],
        threads=1,
    )

    greml_options = [
        "--grm",
        grm,
        "--pheno",
        pheno,
        "--reml-priors",
        0.5,
        "--reml-maxit",
        100,
        "--reml-no-lrt",
    ]
    run_pair(
        gcta,
        work,
        "greml",
        ["greml", *greml_options],
        ["--reml", *greml_options],
        (".hsq",),
    )


def expect_subcommand_error(gcta, work, name, arguments, message, usage):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 1, f"{name} exited with {result.returncode}, expected 1:\n{result.stdout}"
    assert f"Error: {message}" in result.stdout, f"Missing diagnostic {message!r} for {name}:\n{result.stdout}"
    assert usage in result.stdout, f"Missing usage line {usage!r} for {name}:\n{result.stdout}"


def check_errors(gcta, work):
    simple_usage = "Usage: gcta64 <command> [options]"
    greml_usage = "Usage: gcta64 greml [options] | greml bivar [trait1 trait2] [options]"
    cases = (
        ("make_grm_positional", ["make-grm", "stray"], "make-grm does not take positional arguments", simple_usage),
        ("greml_positional", ["greml", "stray"], "greml does not take positional arguments", greml_usage),
        ("greml_bivar_missing", ["greml", "bivar", "1"], "greml bivar requires two traits", greml_usage),
        (
            "greml_bivar_extra",
            ["greml", "bivar", "1", "2", "3"],
            "greml bivar accepts only two traits",
            greml_usage,
        ),
    )
    for name, arguments, message, usage in cases:
        expect_subcommand_error(gcta, Path(work) / "errors", name, arguments, message, usage)


def main():
    parser = argparse.ArgumentParser(description="GCTA subcommand frontend tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("subcommands",))
    args = parser.parse_args()
    work = Path(args.work)

    basic_prefix, basic_markers = make_basic_fixture(work)
    for threads in (1, 4):
        check_make_grm(args.gcta, work, basic_prefix, basic_markers, threads)

    check_greml(args.gcta, Path(args.data), work)
    check_errors(args.gcta, work)
    print("Passed subcommand regression scenarios")


if __name__ == "__main__":
    main()
