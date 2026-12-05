#!/usr/bin/env python3

import argparse
import math
import os
import subprocess
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from test_dosage import write_fixture as write_dosage_fixture

MARKERS = [
    [0, 0, 0, 0, 2, 2, 2, 2],
]
GROUPS = ["A", "A", "A", "A", "B", "B", "B", "B"]


def expected_fst(first, second):
    n_bar = 4.0
    n_c = 6.0
    p_bar = (first + second) / 2.0
    s_sq = (first - p_bar) ** 2 + (second - p_bar) ** 2
    h_bar = first * (1.0 - first) + second * (1.0 - second)
    d_buf = p_bar * (1.0 - p_bar) - 0.5 * s_sq
    among_component = (n_bar / n_c) * (s_sq - (d_buf - 0.25 * h_bar) / (n_bar - 1.0))
    within_component = (n_bar / (n_bar - 1.0)) * (d_buf - (2 * n_bar - 1.0) * h_bar / (4 * n_bar))
    heterozygosity_component = 0.5 * h_bar
    return among_component / (among_component + within_component + heterozygosity_component)


def main():
    parser = argparse.ArgumentParser(description="GCTA Fst regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", default="output", choices=("output",))
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the fst oracle is typed-only",
    )
    args = parser.parse_args()

    # The dosage FST path produces only an empty table in the pinned
    # reference, so the typed fst keeps its PLINK-only input and rejects the
    # dosage sources as usage errors.
    dose, info = write_dosage_fixture(Path(args.work) / "input" / "dosage", "mach")
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [
            str(Path(args.gcta).resolve()),
            "fst",
            "--dosage-mach",
            str(dose),
            str(info),
            "--sub-popu",
            "x",
            "--out",
            str(Path(args.work) / "dosage_rejected"),
            "--threads",
            "1",
        ],
        cwd=args.work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (Path(args.work) / "dosage_rejected.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"dosage fst: expected usage rejection exit 2, got {result.returncode}"
    print("Passed dosage-FST rejection pin")

    outputs = []
    for threads in (1, 4):
        work = Path(args.work) / f"threads_{threads}"
        prefix = work / "input" / "populations"
        write_plink(prefix, MARKERS)
        subpopu = work / "subpopu.txt"
        subpopu.write_text(
            "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
            encoding="utf-8",
        )
        output = run_gcta(
            args.gcta,
            work,
            "fst",
            ["fst", "--sub-popu", subpopu, "--bfile", prefix],
            threads=threads,
        )
        rows = read_table(output.with_suffix(".fst"))
        assert len(rows) == 2
        assert rows[0][-1] == "Fst"
        for index, fields in enumerate(rows[1:]):
            first = MARKERS[index][0] / 2.0
            second = MARKERS[index][4] / 2.0
            assert math.isclose(float(fields[4]), first, abs_tol=1e-6)
            assert math.isclose(float(fields[5]), second, abs_tol=1e-6)
            assert math.isclose(float(fields[6]), expected_fst(first, second), rel_tol=2e-5, abs_tol=1e-6)
        outputs.append(output.with_suffix(".fst"))
    assert_tables_close(*outputs)
    print("Passed Fst frequency and variance oracles with 1/4-thread agreement")


if __name__ == "__main__":
    main()
