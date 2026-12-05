#!/usr/bin/env python3

"""Byte differential tests for `next erm` and `next ecojo`."""

import argparse
from pathlib import Path

from gcta_runner import run_gcta
from test_expression import (
    ECOJO_LAMBDA,
    run_ecojo_blup,
    run_ecojo_collinear_skip,
    run_ecojo_select,
    run_erm,
    run_erm_gz,
    write_ecojo_fixture,
    write_expression,
)
from test_new_cojo_cli import run_next

SCENARIOS = ("artifacts", "errors")


def assert_bytes(old, new):
    old = Path(old)
    new = Path(new)
    assert old.read_bytes() == new.read_bytes(), f"{old} != {new}"


def next_erm(gcta, work, algorithm=1, output_format="binary", threads=1):
    return run_gcta(
        gcta,
        work,
        "next",
        [
            "next",
            "erm",
            "--efile",
            work / "input" / "expression.txt",
            "--algorithm",
            algorithm,
            "--output-format",
            output_format,
        ],
        threads=threads,
        thread_flag="--threads",
    )


def next_ecojo(gcta, work, action, data_flag="--efile", threads=1, extra=()):
    data = work / "input" / "ecojo.txt" if data_flag == "--efile" else work / "ecojo.cor"
    arguments = ["next", "ecojo", action, work / "ecojo.ma"]
    if action == "blup":
        arguments.append(str(ECOJO_LAMBDA))
    arguments.extend((data_flag, data, *extra))
    return run_gcta(
        gcta,
        work,
        f"next_{data_flag[2:]}",
        arguments,
        threads=threads,
        thread_flag="--threads",
    )


def check_artifacts(gcta, work):
    for threads in (1, 4):
        root = work / f"threads_{threads}"
        for scenario, algorithm in (("erm_std", 1), ("erm_center", 2), ("erm_individual", 3)):
            case = root / scenario
            old = run_erm(gcta, case, scenario, threads)
            new = next_erm(gcta, case, algorithm, threads=threads)
            for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
                assert_bytes(Path(f"{old}{suffix}"), Path(f"{new}.E{suffix}"))

        case = root / "erm_gz"
        old = run_erm_gz(gcta, case, threads)
        new = next_erm(gcta, case, output_format="gz", threads=threads)
        assert_bytes(old, Path(f"{new}.E.grm.gz"))
        assert_bytes(old.with_suffix(".id"), Path(f"{new}.E.grm.id"))

        case = root / "select"
        old = run_ecojo_select(gcta, case, threads)
        new = next_ecojo(gcta, case, "select", threads=threads)
        assert_bytes(old, Path(f"{new}.slct.ecojo"))

        case = root / "select_collinear"
        old = run_ecojo_collinear_skip(gcta, case, threads)
        new = next_ecojo(gcta, case, "select", threads=threads, extra=("--collinearity", "0.9"))
        assert_bytes(old, Path(f"{new}.slct.ecojo"))

        case = root / "blup"
        old = run_ecojo_blup(gcta, case, threads)
        new_file = next_ecojo(gcta, case, "blup", threads=threads)
        new_cor = next_ecojo(gcta, case, "blup", data_flag="--e-cor", threads=threads)
        assert_bytes(old, Path(f"{new_file}.blup.ecojo"))
        assert_bytes(case / "blup_cor.blup.ecojo", Path(f"{new_cor}.blup.ecojo"))


def check_errors(gcta, work):
    for arguments in (
        ["erm", "--help"],
        ["ecojo", "--help"],
        ["ecojo", "select", "--help"],
        ["ecojo", "blup", "--help"],
    ):
        name = "help_" + "_".join(arguments[:-1])
        assert run_next(gcta, work, name, arguments) == 0
        assert not (work / f"{name}.log").exists(), f"{name} must not create a log"

    expression = work / "expression.txt"
    summary = work / "summary.txt"
    correlation = work / "correlation.txt"
    for path in (expression, summary, correlation):
        path.write_text("invalid\n", encoding="utf-8")

    def usage(name, arguments):
        code = run_next(gcta, work, name, arguments)
        assert code == 2, f"{name}: expected 2, got {code}"
        assert not (work / f"{name}.log").exists(), f"{name}: usage error opened a log"

    usage("erm_missing_file", ["erm", "--out", "erm_missing_file"])
    usage("erm_algorithm", ["erm", "--efile", expression, "--algorithm", "4", "--out", "erm_algorithm"])
    usage("select_nan", ["ecojo", "select", summary, "--efile", expression, "--p-cutoff", "nan", "--out", "select_nan"])
    usage(
        "select_correlation",
        ["ecojo", "select", summary, "--e-cor", correlation, "--out", "select_correlation"],
    )
    usage(
        "blup_infinite_lambda",
        ["ecojo", "blup", summary, "inf", "--efile", expression, "--out", "blup_infinite_lambda"],
    )
    usage(
        "blup_select_option",
        ["ecojo", "blup", summary, "0.5", "--efile", expression, "--p-cutoff", "0.01", "--out", "blup_select_option"],
    )

    runtime = work / "runtime"
    expression = runtime / "input" / "expression.txt"
    write_expression(expression)
    expression.write_text("FID IID P0 P0\nF0 I0 1 2\n", encoding="utf-8")
    code = run_next(
        gcta,
        work,
        "runtime_duplicate",
        ["erm", "--efile", expression, "--out", runtime / "duplicate"],
    )
    assert code == 1, f"runtime failure: expected 1, got {code}"
    assert (runtime / "duplicate.log").is_file()

    expression, summary, _ = write_ecojo_fixture(work / "runtime_ecojo")
    summary.write_text("Probe z N\nUNMATCHED 1 100\n", encoding="utf-8")
    code = run_next(
        gcta,
        work,
        "runtime_no_probe",
        [
            "ecojo",
            "select",
            summary,
            "--efile",
            expression,
            "--out",
            work / "runtime_ecojo" / "no_probe",
        ],
    )
    assert code == 1, f"eCOJO runtime failure: expected 1, got {code}"
    assert (work / "runtime_ecojo" / "no_probe.log").is_file()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)
    {"artifacts": check_artifacts, "errors": check_errors}[args.scenario](args.gcta, work)
    print(f"Passed new-CLI eQTL scenario: {args.scenario}")


if __name__ == "__main__":
    main()
