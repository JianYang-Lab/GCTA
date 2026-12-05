#!/usr/bin/env python3

"""Summary-statistics workflows against the typed `cojo`/`fastbat`/`mbat` commands.

The retired raw `--cojo-file/--cojo-joint`, `--fastBAT*` and `--mBAT-combo`
spellings are gone from the binary; the typed `cojo joint`, `fastbat gene`
and `mbat gene` commands keep the artifacts (`.jma.cojo`/`.ldr.cojo`,
`.gene.fastbat`/`.gene.snpset`, `.gene.assoc.mbat`) and the log line of the
gene mapping. The joint COJO numbers are checked against an independent
two-marker joint-model oracle.
"""

import argparse
import math
import os
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes

MARKER_INDICES = (1, 2)


def normal_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def assert_close(observed, expected, context):
    assert math.isfinite(observed), f"Non-finite {context}: {observed}"
    assert math.isclose(observed, expected, rel_tol=2e-5, abs_tol=2e-6), (
        f"Value mismatch for {context}: {observed} != {expected}"
    )


def expected_joint(statistics, markers):
    sample_count = len(markers[0])
    centered = []
    genotype_variances = []
    for marker in markers:
        mean = sum(marker) / sample_count
        values = [value - mean for value in marker]
        centered.append(values)
        genotype_variances.append(sum(value * value for value in values) / sample_count)
    genotype_covariance = (
        sum(first * second for first, second in zip(centered[0], centered[1], strict=False)) / sample_count
    )

    phenotypic_variances = []
    for stat in statistics:
        genotype_variance = 2.0 * stat["af"] * (1.0 - stat["af"])
        phenotypic_variances.append(
            genotype_variance * sample_count * stat["se"] ** 2
            + genotype_variance * stat["beta"] ** 2 * sample_count / (sample_count - 1.0)
        )
    phenotypic_variance = sum(phenotypic_variances) / 2.0
    msx = [2.0 * stat["af"] * (1.0 - stat["af"]) for stat in statistics]
    effective_n = [
        (phenotypic_variance - msx[index] * stat["beta"] ** 2) / (msx[index] * stat["se"] ** 2) + 1.0
        for index, stat in enumerate(statistics)
    ]
    d_n = [msx[index] * effective_n[index] for index in range(2)]
    weighted_covariance = (
        genotype_covariance
        * min(effective_n)
        * math.sqrt(msx[0] * msx[1] / (genotype_variances[0] * genotype_variances[1]))
    )
    determinant = d_n[0] * d_n[1] - weighted_covariance**2
    assert determinant > 0.0
    inverse = [
        [d_n[1] / determinant, -weighted_covariance / determinant],
        [-weighted_covariance / determinant, d_n[0] / determinant],
    ]
    effects = [
        sum(inverse[row][column] * d_n[column] * statistics[column]["beta"] for column in range(2)) for row in range(2)
    ]
    standard_errors = [math.sqrt(phenotypic_variance * inverse[index][index]) for index in range(2)]
    return {
        "n": effective_n,
        "bJ": effects,
        "bJ_se": standard_errors,
        "pJ": [normal_pvalue(effects[index] / standard_errors[index]) for index in range(2)],
        "ld": genotype_covariance / math.sqrt(genotype_variances[0] * genotype_variances[1]),
    }


def assert_joint_pair(output, markers, genotype_statistics, summary_statistics):
    expected = expected_joint(summary_statistics, [markers[index] for index in MARKER_INDICES])
    jma = Path(f"{output}.jma.cojo")
    rows = read_table(jma)
    assert rows[0] == [
        "Chr",
        "SNP",
        "bp",
        "refA",
        "freq",
        "b",
        "se",
        "p",
        "n",
        "freq_geno",
        "bJ",
        "bJ_se",
        "pJ",
        "LD_r",
    ]
    assert len(rows) == 3
    assert [row[1] for row in rows[1:]] == ["rs1", "rs2"]
    for position, (row, index) in enumerate(zip(rows[1:], MARKER_INDICES, strict=False)):
        marginal = genotype_statistics[position]
        summary = summary_statistics[position]
        assert row[:4] == ["1", f"rs{index}", str(1000 + index), "A"]
        for column, key in ((4, "af"), (5, "beta"), (6, "se"), (7, "p")):
            assert_close(float(row[column]), summary[key], f"joint marginal rs{index}")
        assert_close(float(row[8]), expected["n"][position], f"joint effective n rs{index}")
        assert_close(float(row[9]), marginal["af"], f"joint genotype frequency rs{index}")
        assert 0.0 < abs(summary["af"] - marginal["af"]) < 0.2
        assert float(row[4]) != float(row[9])
        for column, key in ((10, "bJ"), (11, "bJ_se"), (12, "pJ")):
            assert_close(float(row[column]), expected[key][position], f"joint {key} rs{index}")
    assert_close(float(rows[1][13]), expected["ld"], "adjacent joint LD_r")
    assert rows[2][13] == "0"

    ldr = Path(f"{output}.ldr.cojo")
    raw_lines = ldr.read_text(encoding="utf-8").splitlines(keepends=True)
    assert len(raw_lines) == 3
    assert raw_lines[0] == "SNP\trs1\trs2\t\n"
    assert all(line.endswith("\t\n") and line.count("\t") == 3 for line in raw_lines)
    fields = [line[:-2].split("\t") for line in raw_lines]
    assert fields[1][0] == "rs1" and fields[2][0] == "rs2"
    expected_matrix = [[1.0, expected["ld"]], [expected["ld"], 1.0]]
    for row_index in range(2):
        for column_index in range(2):
            assert_close(
                float(fields[row_index + 1][column_index + 1]),
                expected_matrix[row_index][column_index],
                f"joint LDR [{row_index}][{column_index}]",
            )
    return [jma, ldr]


def make_fixture(work_dir):
    markers, chromosomes = family_markers()
    prefix = Path(work_dir) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)
    phenotypes = [float(line.split()[2]) for line in pheno.read_text().splitlines()]
    statistics = []
    for index in MARKER_INDICES:
        genotypes = [float(value) for value in markers[index]]
        marker_mean = sum(genotypes) / len(genotypes)
        phenotype_mean = sum(phenotypes) / len(phenotypes)
        covariance = sum(
            (genotype - marker_mean) * (phenotype - phenotype_mean)
            for genotype, phenotype in zip(genotypes, phenotypes, strict=False)
        )
        variance = sum((genotype - marker_mean) ** 2 for genotype in genotypes)
        beta = covariance / variance
        residuals = [
            phenotype - phenotype_mean - beta * (genotype - marker_mean)
            for genotype, phenotype in zip(genotypes, phenotypes, strict=False)
        ]
        se = math.sqrt(sum(value * value for value in residuals) / (len(genotypes) - 2) / variance)
        z_value = beta / se
        statistics.append(
            {
                "index": index,
                "beta": beta,
                "se": se,
                "af": marker_mean / 2.0,
                "p": normal_pvalue(z_value),
                "chisq": z_value * z_value,
            }
        )
    meta = Path(work_dir) / "meta.ma"
    meta.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{stat['index']} A G {stat['af']} {stat['beta']} {stat['se']} {stat['p']} {len(phenotypes)}\n"
            for stat in statistics
        ),
        encoding="utf-8",
    )
    genes = Path(work_dir) / "genes.txt"
    genes.write_text("1 1001 1002 GENE1\n", encoding="utf-8")
    return prefix, meta, genes, statistics, markers


def run_fastbat_mapping(gcta, work_dir, source_prefix, meta, threads):
    prefix = Path(work_dir) / "input" / "family_mapping"
    for suffix in ("bed", "bim", "fam"):
        source = source_prefix.with_suffix(f".{suffix}")
        prefix.with_suffix(f".{suffix}").write_bytes(source.read_bytes())
    bim = prefix.with_suffix(".bim")
    original = bim.read_text(encoding="utf-8")
    assert original.count("1 rs2 0 1002 A G\n") == 1
    bim.write_text(original.replace("1 rs2 0 1002 A G\n", "1 rs2 0 2002 A G\n"), encoding="utf-8")

    genes = Path(work_dir) / "mapping_genes.txt"
    genes.write_text(
        "1 1001 2002 EXACT_END\n"
        "1 1001 1500 BETWEEN_SNPS\n"
        "1 1001 3000 CHR_END\n"
        "4 1001 2002 NO_CHROMOSOME\n"
        "1 2003 3000 AFTER_LAST\n"
        "1 1001 1001 ONE_SNP\n"
        "1 2002 1001 REVERSED\n",
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work_dir,
        "fastbat_mapping",
        ["fastbat", "gene", meta, genes, "--bfile", prefix, "--window-kb", 0],
        threads=threads,
    )
    result = Path(f"{output}.gene.fastbat")
    rows = read_table(result)
    assert rows[0] == [
        "Gene",
        "Chr",
        "Start",
        "End",
        "No.SNPs",
        "SNP_start",
        "SNP_end",
        "Chisq(Obs)",
        "Pvalue",
        "TopSNP.Pvalue",
        "TopSNP",
    ]
    assert [row[0] for row in rows[1:]] == ["EXACT_END", "CHR_END"]
    assert [row[:7] for row in rows[1:]] == [
        ["EXACT_END", "1", "1001", "2002", "2", "rs1", "rs2"],
        ["CHR_END", "1", "1001", "3000", "2", "rs1", "rs2"],
    ]
    log_lines = Path(f"{output}.log").read_text(encoding="utf-8").splitlines()
    assert log_lines.count("5 genes have been mapped to SNP data.") == 1
    return result


def run_scenario(gcta, work_dir, scenario, threads):
    prefix, meta, genes, statistics, markers = make_fixture(work_dir)
    if scenario == "cojo_joint":
        snplist = Path(work_dir) / "rs.snplist"
        snplist.write_text("rs1\n", encoding="utf-8")
        output = run_gcta(
            gcta,
            work_dir,
            "joint",
            ["cojo", "joint", "--bfile", prefix, "--extract", snplist, "--summary-file", meta],
            threads=threads,
        )
        rows = read_table(Path(f"{output}.jma.cojo"))
        assert len(rows) == 2
        expected = statistics[0]
        assert rows[1][1] == "rs1"
        assert math.isclose(float(rows[1][5]), expected["beta"], rel_tol=1e-5, abs_tol=1e-6)
        assert math.isclose(float(rows[1][6]), expected["se"], rel_tol=1e-5, abs_tol=1e-6)
        assert math.isclose(float(rows[1][10]), expected["beta"], rel_tol=1e-5, abs_tol=1e-6)
        assert math.isclose(float(rows[1][11]), expected["se"], rel_tol=2e-5, abs_tol=2e-6)
        assert math.isclose(float(rows[1][12]), expected["p"], rel_tol=2e-4, abs_tol=1e-6)
        artifacts = [Path(f"{output}.jma.cojo"), Path(f"{output}.ldr.cojo")]

        joint_snplist = Path(work_dir) / "rs_pair.snplist"
        joint_snplist.write_text("rs1\nrs2\n", encoding="utf-8")
        summary_statistics = [dict(stat, af=stat["af"] + 0.05) for stat in statistics]
        joint_meta = Path(work_dir) / "meta_frequency.ma"
        joint_meta.write_text(
            "SNP A1 A2 freq b se p N\n"
            + "".join(
                f"rs{stat['index']} A G {stat['af']} {stat['beta']} {stat['se']} {stat['p']} {len(markers[0])}\n"
                for stat in summary_statistics
            ),
            encoding="utf-8",
        )
        joint_output = run_gcta(
            gcta,
            work_dir,
            "joint_pair",
            ["cojo", "joint", "--bfile", prefix, "--extract", joint_snplist, "--summary-file", joint_meta],
            threads=threads,
        )
        artifacts.extend(assert_joint_pair(joint_output, markers, statistics, summary_statistics))
        return artifacts

    if scenario == "fastbat":
        arguments = [
            "fastbat",
            "gene",
            meta,
            genes,
            "--bfile",
            prefix,
            "--write-snpset",
        ]
    else:
        arguments = [
            "mbat",
            "gene",
            meta,
            genes,
            "--bfile",
            prefix,
        ]
    output = run_gcta(
        gcta,
        work_dir,
        scenario,
        arguments,
        threads=threads,
    )
    suffix = ".gene.fastbat" if scenario == "fastbat" else ".gene.assoc.mbat"
    result = Path(f"{output}{suffix}")
    rows = read_table(result)
    assert len(rows) == 2 and rows[1][0] == "GENE1"
    best = min(statistics, key=lambda stat: stat["p"])
    assert rows[1][4] == "2"
    if scenario == "fastbat":
        assert math.isclose(float(rows[1][7]), sum(stat["chisq"] for stat in statistics), rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(rows[1][9]), best["p"], rel_tol=2e-5, abs_tol=1e-6)
        assert rows[1][10] == f"rs{best['index']}"
        assert 0.0 < float(rows[1][8]) < 1.0
    else:
        assert rows[1][7] == f"rs{best['index']}"
        assert math.isclose(float(rows[1][8]), best["p"], rel_tol=2e-5, abs_tol=1e-6)
        assert rows[1][9] == "2"
        assert float(rows[1][10]) > 0.0
        assert 0.0 < float(rows[1][11]) < 1.0
    if scenario == "fastbat":
        retained = Path(f"{output}.gene.snpset")
        assert retained.read_text(encoding="utf-8") == "GENE1\nrs1\nrs2\nEND\n\n"
        return [result, retained, run_fastbat_mapping(gcta, work_dir, prefix, meta, threads)]
    return result


def main():
    parser = argparse.ArgumentParser(description="GCTA summary-statistics workflow regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("cojo_joint", "fastbat", "mbat"))
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the summary oracles are typed-only",
    )
    args = parser.parse_args()
    single = run_scenario(args.gcta, Path(args.work) / "single", args.scenario, 1)
    multi = run_scenario(args.gcta, Path(args.work) / "multi", args.scenario, 4)
    if args.scenario in ("cojo_joint", "fastbat"):
        assert len(single) == len(multi)
        for single_artifact, multi_artifact in zip(single, multi, strict=False):
            assert single_artifact.read_bytes() == multi_artifact.read_bytes(), (
                f"Thread-dependent {args.scenario} artifact: {single_artifact} != {multi_artifact}"
            )
    else:
        assert_tables_close(single, multi)
    print(f"Passed summary-statistics workflow scenario: {args.scenario}")


if __name__ == "__main__":
    main()
