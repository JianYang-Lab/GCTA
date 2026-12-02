#!/usr/bin/env python3

import argparse
import math
from pathlib import Path

from gcta_runner import read_table, run_gcta
from test_errors import expect_error


def beta_density(value, first, second):
    normalizer = math.gamma(first + second) / (math.gamma(first) * math.gamma(second))
    return normalizer * value ** (first - 1.0) * (1.0 - value) ** (second - 1.0)


def expected_acat(rows):
    weights = [(beta_density(af, 1.0, 25.0) / beta_density(af, 0.5, 0.5)) ** 2 for af, _ in rows]
    weight_sum = sum(weights)
    statistic = sum(
        weight / weight_sum * math.tan((0.5 - p_value) * math.pi)
        for weight, (_, p_value) in zip(weights, rows, strict=False)
    )
    if abs(statistic) > 1.0:
        result = math.atan(1.0 / statistic) / math.pi
        return result if statistic > 0.0 else 1.0 + result
    return 0.5 - math.atan(statistic) / math.pi


def write_inputs(work):
    inputs = work / "input"
    inputs.mkdir(parents=True, exist_ok=True)
    genes = inputs / "genes.txt"
    snps = inputs / "snps.txt"
    genes.write_text("1 100 200 GENE1\n", encoding="utf-8")
    header = ["CHR", "SNP", "POS", "A1", "A2", "N", "AF", "BETA", "SE", "Z", "LOG10P", "EXTRA", "P"]
    included = [(0.02, 0.05), (0.03, 0.2)]
    rows = [
        ["1", "rs1", "150", "A", "G", "1000", "0.02", "0", "0", "0", "0", "0", "0.05"],
        ["1", "rs2", "160", "A", "G", "1000", "0.03", "0", "0", "0", "0", "0", "0.2"],
        ["1", "rs3", "170", "A", "G", "1000", "0.20", "0", "0", "0", "0", "0", "0.01"],
        ["1", "rs4", "500", "A", "G", "1000", "0.02", "0", "0", "0", "0", "0", "0.01"],
    ]
    snps.write_text(
        " ".join(header) + "\n" + "".join(" ".join(row) + "\n" for row in rows),
        encoding="utf-8",
    )
    return genes, snps, expected_acat(included)


def snp_row(chrom, name, position, af, p_value, sample_size=1000):
    return [
        str(chrom),
        name,
        str(position),
        "A",
        "G",
        str(sample_size),
        str(af),
        "0",
        "0",
        "0",
        "0",
        "0",
        str(p_value),
    ]


def write_gene_list(path, genes):
    path.write_text(
        "".join(f"{chrom} {start} {end} {name}\n" for chrom, start, end, name in genes),
        encoding="utf-8",
    )


def write_snp_list(path, rows):
    header = ["CHR", "SNP", "POS", "A1", "A2", "N", "AF", "BETA", "SE", "Z", "LOG10P", "EXTRA", "P"]
    path.write_text(
        " ".join(header) + "\n" + "".join(" ".join(row) + "\n" for row in rows),
        encoding="utf-8",
    )


def assert_acat_rows(output, expected):
    rows = read_table(output)
    assert rows[0] == ["CHR", "GENE", "START", "END", "SNP_NUM", "P_ACAT"]
    assert len(rows) == len(expected) + 1
    for row, (chrom, gene, start, end, included) in zip(rows[1:], expected, strict=False):
        assert len(row) == 6
        assert row[:5] == [chrom, gene, str(start), str(end), str(len(included))]
        expected_p = expected_acat(included)
        assert math.isclose(float(row[5]), expected_p, rel_tol=1e-6, abs_tol=0.0), (
            f"ACAT P value differs for {gene}: {row[5]} != {expected_p}"
        )
    return rows


def run_filtering(gcta, work):
    genes = work / "input" / "filter_genes.txt"
    snps = work / "input" / "filter_snps.txt"
    write_gene_list(genes, [("1", 100, 200, "FILTER")])
    write_snp_list(
        snps,
        [
            snp_row(1, "rs_keep", 150, 0.02, 0.05),
            snp_row(1, "rs_folded", 151, 0.98, 0.2),
            snp_row(1, "rs_max_maf", 152, 0.06, 0.01),
            snp_row(1, "rs_min_mac", 153, 0.02, 0.01, sample_size=400),
            snp_row(1, "rs_mac_boundary", 154, 0.01, 0.3),
            snp_row(1, "rs_maf_boundary", 155, 0.05, 0.4),
            snp_row(1, "rs_outside", 500, 0.02, 0.01),
        ],
    )
    output = run_gcta(
        gcta,
        work,
        "filtering.csv",
        ["--acat", "--gene-list", genes, "--snp-list", snps, "--max-maf", 0.05, "--min-mac", 20],
    )
    included = [(0.02, 0.05), (0.02, 0.2), (0.01, 0.3), (0.05, 0.4)]
    assert_acat_rows(output, [("1", "FILTER", 100, 200, included)])


def run_window(gcta, work):
    genes = work / "input" / "window_genes.txt"
    snps = work / "input" / "window_snps.txt"
    write_gene_list(genes, [("1", 100, 200, "WINDOW")])
    write_snp_list(
        snps,
        [
            snp_row(1, "rs_core", 150, 0.02, 0.05),
            snp_row(1, "rs_left_boundary", 90, 0.03, 0.2),
            snp_row(1, "rs_right_boundary", 210, 0.04, 0.3),
            snp_row(1, "rs_beyond_window", 211, 0.02, 0.01),
        ],
    )
    arguments = ["--acat", "--gene-list", genes, "--snp-list", snps, "--max-maf", 0.05]
    no_window = run_gcta(gcta, work, "window_0.csv", arguments)
    assert_acat_rows(no_window, [("1", "WINDOW", 100, 200, [(0.02, 0.05)])])
    with_window = run_gcta(gcta, work, "window_10.csv", [*arguments, "--wind", 10])
    included = [(0.02, 0.05), (0.03, 0.2), (0.04, 0.3)]
    assert_acat_rows(with_window, [("1", "WINDOW", 100, 200, included)])


def run_associations(gcta, work):
    genes = work / "input" / "association_genes.txt"
    snps = work / "input" / "association_snps.txt"
    write_gene_list(
        genes,
        [
            ("1", 200, 220, "MIDDLE"),
            ("1", 100, 190, "LONG"),
            ("1", 300, 320, "LAST"),
            ("1", 150, 180, "INNER"),
            ("X", 10, 20, "XGENE"),
            ("Y", 10, 20, "YGENE"),
            ("XY", 10, 20, "XYGENE"),
            ("2", 100, 200, "NO_SNPS"),
        ],
    )
    write_snp_list(
        snps,
        [
            snp_row(1, "rs_long", 120, 0.02, 0.05),
            snp_row(1, "rs_shared", 170, 0.03, 0.2),
            snp_row(1, "rs_middle", 210, 0.04, 0.01),
            snp_row(1, "rs_gap", 250, 0.02, 0.01),
            snp_row(1, "rs_last", 310, 0.05, 0.4),
            snp_row("X", "rs_x", 15, 0.02, 0.125),
            snp_row("Y", "rs_y", 15, 0.03, 0.25),
            snp_row("XY", "rs_xy", 15, 0.04, 0.5),
            snp_row(3, "rs_no_gene", 15, 0.02, 0.01),
        ],
    )
    arguments = ["--acat", "--gene-list", genes, "--snp-list", snps, "--max-maf", 0.05]
    single = run_gcta(gcta, work, "associations_1thread.csv", arguments, threads=1)
    multiple = run_gcta(gcta, work, "associations_4threads.csv", arguments, threads=4)
    expected = [
        ("1", "LONG", 100, 190, [(0.02, 0.05), (0.03, 0.2)]),
        ("1", "INNER", 150, 180, [(0.03, 0.2)]),
        ("1", "MIDDLE", 200, 220, [(0.04, 0.01)]),
        ("1", "LAST", 300, 320, [(0.05, 0.4)]),
        ("XY", "XYGENE", 10, 20, [(0.04, 0.5)]),
        ("Y", "YGENE", 10, 20, [(0.03, 0.25)]),
        ("X", "XGENE", 10, 20, [(0.02, 0.125)]),
    ]
    assert_acat_rows(single, expected)
    assert_acat_rows(multiple, expected)
    assert single.read_bytes() == multiple.read_bytes(), "ACAT output differs between 1 and 4 threads"


def main():
    parser = argparse.ArgumentParser(description="GCTA ACAT regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("output", "missing_input"))
    args = parser.parse_args()
    work = Path(args.work).resolve()
    genes, snps, expected = write_inputs(work)

    if args.scenario == "missing_input":
        expect_error(
            args.gcta,
            work,
            "missing_gene_list",
            ["--acat", "--gene-list", work / "absent.genes", "--snp-list", snps, "--out", work / "missing.csv"],
        )
        console = (work / "missing_gene_list.console").read_text(encoding="utf-8")
        assert "error, open gene list file failed." in console
        expect_error(
            args.gcta,
            work,
            "missing_snp_list",
            ["--acat", "--gene-list", genes, "--snp-list", work / "absent.snps", "--out", work / "missing_snp.csv"],
        )
        console = (work / "missing_snp_list.console").read_text(encoding="utf-8")
        assert "error, open snp list file failed." in console
        bad_genes = work / "input" / "bad_chrom_genes.txt"
        write_gene_list(bad_genes, [("M", 100, 200, "BAD")])
        expect_error(
            args.gcta,
            work,
            "invalid_chromosome",
            ["--acat", "--gene-list", bad_genes, "--snp-list", snps, "--out", work / "invalid_chromosome.csv"],
        )
        console = (work / "invalid_chromosome.console").read_text(encoding="utf-8")
        assert "error, chrom M not recognized." in console
    else:
        output = run_gcta(
            args.gcta,
            work,
            "acat.csv",
            ["--acat", "--gene-list", genes, "--snp-list", snps, "--max-maf", 0.05, "--min-mac", 20],
        )
        rows = read_table(output)
        assert rows[0] == ["CHR", "GENE", "START", "END", "SNP_NUM", "P_ACAT"]
        assert len(rows) == 2
        assert rows[1][:5] == ["1", "GENE1", "100", "200", "2"]
        assert math.isclose(float(rows[1][5]), expected, rel_tol=1e-6, abs_tol=1e-12), (
            f"ACAT P value differs: {rows[1][5]} != {expected}"
        )
        run_filtering(args.gcta, work)
        run_window(args.gcta, work)
        run_associations(args.gcta, work)
    print(f"Passed ACAT regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
