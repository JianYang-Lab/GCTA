#!/usr/bin/env python3

"""fastBAT/mBAT gene/set/segment limit and retained-subset coverage.

The main suites exercise ordinary gene and set lists.  These scenarios cover
mBAT gene-level retained SNP-set output and the fastBAT guards that skip genes
with more than 10,000 SNPs, sets with more than 20,000 SNPs and segments with
more than 20,000 SNPs.
"""

import argparse
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error
from test_summary import make_fixture as make_summary_fixture

SCENARIOS = ("mbat_gene_snpset", "fastbat_large_skips")
BIG_COUNT = 20005


def scenario_mbat_gene_snpset(gcta, work):
    work = Path(work)
    prefix, meta, genes, _, _ = make_summary_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "mbat",
        ["--bfile", prefix, "--mBAT-combo", meta, "--mBAT-gene-list", genes, "--mBAT-write-snpset"],
        timeout=300,
    )
    rows = read_table(f"{output}.gene.assoc.mbat")
    assert len(rows) == 2 and rows[1][0] == "GENE1"
    snpset = Path(f"{output}.gene.snpset.mbat").read_text(encoding="utf-8")
    assert snpset.startswith("GENE1\n")
    assert snpset.endswith("END\n\n")
    retained = [line for line in snpset.splitlines() if line.startswith("rs")]
    assert retained == ["rs1", "rs2"]

    # A gene whose SNP interval cannot be mapped is skipped, leaving a row with zero SNPs.
    unmatched = work / "unmatched_gene.txt"
    unmatched.write_text("9 1 10000 ABSENT_GENE\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "mbat_unmatched",
        ["--bfile", prefix, "--mBAT-combo", meta, "--mBAT-gene-list", unmatched, "--out", work / "mbat_unmatched"],
    )
    console = (work / "mbat_unmatched.console").read_text(encoding="utf-8")
    assert "no gene can be mapped to the SNP data." in console


def big_fixture(work):
    work = Path(work)
    markers = [[(sample + marker) % 3 for sample in range(8)] for marker in range(BIG_COUNT)]
    prefix = work / "input" / "big"
    write_plink(prefix, markers)
    meta = work / "big.ma"
    meta.write_text(
        "SNP A1 A2 freq b se p N\n" + "".join(f"rs{index} A G 0.4 0.02 0.05 0.01 1000\n" for index in range(BIG_COUNT)),
        encoding="utf-8",
    )
    genes = work / "big_genes.txt"
    genes.write_text("1 1 30000 BIG_GENE\n", encoding="utf-8")
    sets = work / "big_sets.txt"
    sets.write_text("BIG_SET " + " ".join(f"rs{index}" for index in range(BIG_COUNT)) + " END\n", encoding="utf-8")
    return prefix, meta, genes, sets


def scenario_fastbat_large_skips(gcta, work):
    work = Path(work)
    prefix, meta, genes, sets = big_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "gene",
        ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-gene-list", genes, "--fastBAT-wind", "0"],
        timeout=300,
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert (
        "Warning: Too many SNPs in the gene region [BIG_GENE]. Maximum limit is 10000. "
        "This gene is ignored in the analysis." in log
    )
    rows = read_table(f"{output}.gene.fastbat")
    assert len(rows) == 1

    output = run_gcta(
        gcta,
        work,
        "set",
        ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-set-list", sets],
        timeout=300,
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert (
        "Warning: Too many SNPs in the set [BIG_SET]. Maximum limit is 20000. "
        "This gene is ignored in the analysis." in log
    )
    rows = read_table(f"{output}.fastbat")
    assert len(rows) == 1

    output = run_gcta(
        gcta,
        work,
        "segment",
        ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-seg", 100],
        timeout=300,
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: Too many SNPs in the set on [chr1:1000-21004]. Maximum limit is 20000." in log
    rows = read_table(f"{output}.seg.fastbat")
    assert len(rows) == 1


def main():
    parser = argparse.ArgumentParser(description="GCTA fastBAT/mBAT matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {"mbat_gene_snpset": scenario_mbat_gene_snpset, "fastbat_large_skips": scenario_fastbat_large_skips}[args.scenario](
        args.gcta, work
    )
    print(f"Passed fastBAT matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
