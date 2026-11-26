#!/usr/bin/env python3

import argparse
import math
from pathlib import Path
import random

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink

SCENARIOS = ("binary",)
HEADER = [
    "GENE", "START", "END", "VAR_N", "MAF_MEAN", "T",
    "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE",
]


def make_fixture(work_dir):
    work_dir = Path(work_dir)
    sample_count = 240
    marker_count = 2200
    rng = random.Random(99)
    markers = []
    for _ in range(marker_count):
        maf = rng.uniform(0.01, 0.5)
        markers.append([
            1 if rng.random() < maf else (2 if rng.random() < maf else 0)
            for _ in range(sample_count)
        ])

    markers[0] = [0] * sample_count
    causal_index = 50
    carriers = rng.sample(range(sample_count), 10)
    markers[causal_index] = [
        1 if sample in carriers else 0 for sample in range(sample_count)
    ]
    prefix = work_dir / "input" / "rare"
    write_plink(prefix, markers, [1] * marker_count)

    noise = rng.sample(
        [sample for sample in range(sample_count) if sample not in carriers], 10
    )
    cases = set(carriers) | set(noise)
    pheno = work_dir / "rare.phen"
    with pheno.open("w", encoding="utf-8") as stream:
        for sample in range(sample_count):
            binary = 1 if sample in cases else 0
            stream.write(
                f"F1 I{sample}\t{binary + rng.gauss(0, 0.01):.17g}\t{binary}\n"
            )
    qcovar = work_dir / "rare.qcovar"
    qcovar.write_text(
        "".join(
            f"F1 I{sample}\t{rng.gauss(0, 1):.17g}\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    genes = work_dir / "genes.txt"
    genes.write_text(
        "gene chr start end strand\n"
        "G0 1 1040 1060 +\n"
        "G1 1 1200 1220 -\n"
        "G2 1 1000 1060 +\n"
        "G3 1 1000 1000 +\n",
        encoding="utf-8",
    )
    return prefix, pheno, qcovar, genes


def check_output(output):
    result = Path(f"{output}.fastGWA")
    rows = read_table(result)
    assert rows[0] == HEADER
    assert len(rows) == 4
    assert all(len(row) == len(HEADER) for row in rows)
    assert [row[0] for row in rows[1:]] == ["G0", "G1", "G2"]
    assert [row[1:4] for row in rows[1:]] == [
        ["1040", "1060", "21"],
        ["1200", "1220", "21"],
        ["1000", "1060", "60"],
    ]

    for row in rows[1:]:
        values = [float(value) for value in row[1:]]
        assert all(math.isfinite(value) for value in values), f"Non-finite burden result: {row}"
        assert 0.0 <= values[6] <= 1.0, f"Invalid P_noSPA: {row}"
        assert 0.0 <= values[9] <= 1.0, f"Invalid adjusted P: {row}"
        assert row[11] == "1", f"Burden SPA did not converge: {row}"

    causal = [float(value) for value in rows[1][1:]]
    assert causal[6] < 1e-10, f"Causal gene missed by unadjusted test: {rows[1]}"
    assert causal[6] < causal[9] < 1e-3, f"Causal gene SPA result is invalid: {rows[1]}"
    null = rows[2]
    assert null[7] == null[10], f"Null gene unexpectedly used SPA: {null}"
    assert float(null[7]) > 0.05, f"Null gene is significant: {null}"
    assert "Processing 4 genes by burden test" in Path(f"{output}.log").read_text(
        encoding="utf-8"
    )
    return result


def run_model(gcta, work_dir, prefix, pheno, qcovar, sparse, genes, joint, threads):
    name = "joint" if joint else "nonjoint"
    arguments = [
        "--bfile", prefix,
        "--grm-sparse", sparse,
        "--fastGWA-mlm-binary",
        "--pheno", pheno,
        "--qcovar", qcovar,
        "--mpheno", 2,
        "--model-only",
        "--seed", 12345,
    ]
    if joint:
        arguments.append("--joint-covar")
    model = run_gcta(
        gcta, work_dir, f"model_{name}", arguments, threads=threads, timeout=60
    )
    model_log = Path(f"{model}.log").read_text(encoding="utf-8")
    assert "fastGWA-BB-REML converged." in model_log
    joint_message = "Fitting covariates jointly in the association analysis."
    assert (joint_message in model_log) == joint
    output = run_gcta(
        gcta,
        work_dir,
        f"burden_{name}",
        [
            "--bfile", prefix,
            "--load-model", Path(f"{model}.fastGWA"),
            "--set-list", genes,
            "--burden",
        ],
        threads=threads,
        timeout=30,
    )
    return check_output(output)


def run_binary(gcta, work_dir, threads=1):
    work_dir = Path(work_dir)
    prefix, pheno, qcovar, genes = make_fixture(work_dir)
    sparse = run_gcta(
        gcta,
        work_dir,
        "sparse",
        ["--bfile", prefix, "--make-grm", "--sparse-cutoff", 0.05],
        threads=threads,
        timeout=30,
    )
    outputs = [
        run_model(
            gcta, work_dir, prefix, pheno, qcovar, sparse, genes, joint, threads
        )
        for joint in (True, False)
    ]
    assert_tables_close(*outputs, rel_tol=2e-2, abs_tol=1e-6)
    return outputs


def main():
    parser = argparse.ArgumentParser(description="GCTA binary burden regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    single = run_binary(args.gcta, Path(args.work) / "single", threads=1)
    multi = run_binary(args.gcta, Path(args.work) / "multi", threads=4)
    for single_output, multi_output in zip(single, multi):
        assert_tables_close(single_output, multi_output)
    print(f"Passed binary burden regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
