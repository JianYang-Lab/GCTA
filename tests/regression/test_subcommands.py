#!/usr/bin/env python3

import argparse
import math
import os
import subprocess
from pathlib import Path

from gcta_runner import (
    assert_floats_close,
    assert_grm_equal,
    read_floats,
    read_table,
    run_gcta,
)
from plink import expected_grm
from test_legacy_commands import (
    expected_fastbat,
    expected_sblup,
    make_basic_fixture,
    make_summary_fixture,
    write_snp_sets,
)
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


def check_greml_mlma(gcta, data_dir, work):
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

    mlma_options = [
        "--bfile",
        legacy,
        "--keep",
        keep,
        "--pheno",
        pheno,
        "--reml-priors",
        0.5,
        "--reml-maxit",
        100,
    ]
    run_pair(
        gcta,
        work,
        "mlma",
        ["mlma", *mlma_options],
        ["--mlma", *mlma_options],
        (".mlma",),
    )


def check_cojo(gcta, work, prefix, markers, meta, statistics):
    select_arguments = [
        "--bfile",
        prefix,
        "--cojo-file",
        meta,
        "--cojo-p",
        0.05,
        "--cojo-collinear",
        0.9,
        "--cojo-wind",
        100,
    ]
    run_pair(
        gcta,
        work,
        "select",
        ["cojo", "select", *select_arguments],
        ["--cojo-slct", *select_arguments],
        (".jma.cojo", ".ldr.cojo", ".cma.cojo"),
    )

    joint_list = Path(work) / "joint.snplist"
    joint_list.write_text("rs1\nrs2\n", encoding="utf-8")
    joint_arguments = [
        "--bfile",
        prefix,
        "--extract",
        joint_list,
        "--cojo-file",
        meta,
    ]
    run_pair(
        gcta,
        work,
        "joint",
        ["cojo", "joint", *joint_arguments],
        ["--cojo-joint", *joint_arguments],
        (".jma.cojo", ".ldr.cojo"),
    )

    given = Path(work) / "given.snplist"
    given.write_text("rs1\n", encoding="utf-8")
    cond_arguments = [
        "--bfile",
        prefix,
        "--cojo-file",
        meta,
    ]
    run_pair(
        gcta,
        work,
        "cond",
        ["cojo", "cond", given, *cond_arguments],
        ["--cojo-cond", given, *cond_arguments],
        (".cma.cojo", ".given.cojo"),
    )

    sblup_arguments = [
        "--bfile",
        prefix,
        "--cojo-file",
        meta,
    ]
    new_sblup, _ = run_pair(
        gcta,
        work,
        "sblup",
        ["cojo", "sblup", 100, *sblup_arguments],
        ["--cojo-sblup", 100, *sblup_arguments],
        (".sblup.cojo",),
    )
    expected = expected_sblup(markers, statistics, 100)
    rows = read_table(Path(f"{new_sblup}.sblup.cojo"))
    assert len(rows) == len(statistics)
    for index, row in enumerate(rows):
        assert row[:2] == [f"rs{index}", "A"]
        assert math.isclose(float(row[3]), expected[index], rel_tol=2e-5, abs_tol=2e-6), (
            f"SBLUP joint effect mismatch for rs{index}"
        )


def check_fastbat_gene(gcta, work, prefix, markers, meta, statistics):
    genes = Path(work) / "genes.txt"
    genes.write_text("1 1000 1003 GENE1\n", encoding="utf-8")
    arguments = [
        "--bfile",
        prefix,
        "--fastBAT-wind",
        0,
        "--fastBAT-ld-cutoff",
        0.9,
    ]
    new_output, _ = run_pair(
        gcta,
        work,
        "gene",
        ["fastbat", "gene", meta, genes, *arguments],
        ["--fastBAT", meta, "--fastBAT-gene-list", genes, *arguments],
        (".gene.fastbat",),
    )
    rows = read_table(Path(f"{new_output}.gene.fastbat"))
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
    assert len(rows) == 2
    assert rows[1][0] == "GENE1"
    count, chisq, pvalue = expected_fastbat(markers, statistics, tuple(range(4)), math.sqrt(0.9))
    assert rows[1][4] == str(count)
    assert math.isclose(float(rows[1][7]), chisq, rel_tol=2e-5, abs_tol=2e-6)
    assert math.isclose(float(rows[1][8]), pvalue, rel_tol=2e-5, abs_tol=2e-6)


def check_fastbat_set(gcta, work, prefix, markers, meta, statistics):
    sets = write_snp_sets(work)
    arguments = [
        "--bfile",
        prefix,
        "--fastBAT-write-snpset",
        "--fastBAT-ld-cutoff",
        0.9,
        "--fastBAT-wind",
        50,
    ]
    new_output, _ = run_pair(
        gcta,
        work,
        "set",
        ["fastbat", "set", meta, sets, *arguments],
        ["--fastBAT", meta, "--fastBAT-set-list", sets, *arguments],
        (".fastbat", ".snpset"),
    )
    groups = (("SET1", (1, 2, 3)), ("SET2", (4, 5)), ("SINGLE", (9,)))
    rows = read_table(Path(f"{new_output}.fastbat"))
    assert len(rows) == len(groups) + 1
    for row, (name, indices) in zip(rows[1:], groups, strict=False):
        assert row[0] == name
        count, chisq, pvalue = expected_fastbat(markers, statistics, indices, math.sqrt(0.9))
        assert row[1] == str(count)
        assert math.isclose(float(row[2]), chisq, rel_tol=2e-5, abs_tol=2e-6)
        if len(indices) == 1:
            pvalue = statistics[indices[0]]["p"]
        assert math.isclose(float(row[3]), pvalue, rel_tol=2e-5, abs_tol=2e-6)


def check_fastbat_segment(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(Path(work) / "segment")
    positions = [1000 + 20000 * (index // 3) + index % 3 for index in range(len(statistics))]
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {positions[index]} A G\n" for index in range(len(statistics))),
        encoding="utf-8",
    )

    arguments = ["--bfile", prefix, "--fastBAT-write-snpset"]
    new_output, _ = run_pair(
        gcta,
        work,
        "segment_size",
        ["fastbat", "segment", meta, 10, *arguments],
        ["--fastBAT", meta, "--fastBAT-seg", 10, *arguments],
        (".seg.fastbat", ".seg.snpset"),
    )
    rows = read_table(Path(f"{new_output}.seg.fastbat"))
    assert rows[0] == [
        "Chr",
        "Start",
        "End",
        "No.SNPs",
        "Chisq(Obs)",
        "Pvalue",
        "TopSNP.Pvalue",
        "TopSNP",
    ]
    groups = [tuple(range(start, start + 3)) for start in range(0, len(markers), 3)]
    assert len(rows) == len(groups) + 1
    for row, indices in zip(rows[1:], groups, strict=False):
        assert row[:4] == [
            "1",
            str(positions[indices[0]]),
            str(positions[indices[-1]]),
            str(len(indices)),
        ]
        expected_chisq = sum(statistics[index]["chisq"] for index in indices)
        assert math.isclose(float(row[4]), expected_chisq, rel_tol=2e-5, abs_tol=2e-6)
        assert 0.0 < float(row[5]) < 1.0

    run_pair(
        gcta,
        work,
        "segment_default",
        ["fastbat", "segment", meta, "--bfile", prefix],
        ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-seg"],
        (".seg.fastbat",),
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
    mlma_usage = "Usage: gcta64 mlma [options] | mlma loco [options]"
    cojo_usage = (
        "Usage: gcta64 cojo select|joint [options] | cojo cond <snplist> [options] | cojo sblup <lambda> [options]"
    )
    fastbat_usage = (
        "Usage: gcta64 fastbat gene <ma> <gene-list> [options] | fastbat set <ma> "
        "<set-list> [options] | fastbat segment <ma> [size] [options]"
    )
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
        ("mlma_positional", ["mlma", "stray"], "mlma does not take positional arguments", mlma_usage),
        ("mlma_loco_positional", ["mlma", "loco", "stray"], "mlma loco does not take positional arguments", mlma_usage),
        (
            "cojo_missing",
            ["cojo"],
            "cojo requires a subcommand: select, joint, cond <snplist> or sblup <lambda>",
            cojo_usage,
        ),
        ("cojo_unknown", ["cojo", "explode"], "unknown cojo subcommand 'explode'", cojo_usage),
        (
            "cojo_select_positional",
            ["cojo", "select", "stray"],
            "cojo select does not take positional arguments",
            cojo_usage,
        ),
        (
            "cojo_joint_positional",
            ["cojo", "joint", "stray"],
            "cojo joint does not take positional arguments",
            cojo_usage,
        ),
        ("cojo_cond_missing", ["cojo", "cond", "--bfile", "data"], "cojo cond requires a SNP list file", cojo_usage),
        (
            "cojo_cond_extra",
            ["cojo", "cond", "first.txt", "second.txt"],
            "cojo cond accepts only one SNP list file",
            cojo_usage,
        ),
        ("cojo_sblup_missing", ["cojo", "sblup"], "cojo sblup requires a lambda", cojo_usage),
        ("cojo_sblup_extra", ["cojo", "sblup", "1", "2"], "cojo sblup accepts only one lambda", cojo_usage),
        ("fastbat_missing", ["fastbat"], "fastbat requires a subcommand: gene, set or segment", fastbat_usage),
        ("fastbat_unknown", ["fastbat", "explode"], "unknown fastbat subcommand 'explode'", fastbat_usage),
        (
            "fastbat_gene_missing",
            ["fastbat", "gene", "meta.txt"],
            "fastbat gene requires a summary file and a gene list file",
            fastbat_usage,
        ),
        (
            "fastbat_set_missing",
            ["fastbat", "set", "meta.txt"],
            "fastbat set requires a summary file and a set list file",
            fastbat_usage,
        ),
        ("fastbat_segment_missing", ["fastbat", "segment"], "fastbat segment requires a summary file", fastbat_usage),
        (
            "fastbat_segment_extra",
            ["fastbat", "segment", "meta.txt", "10", "stray"],
            "fastbat segment accepts only one summary file and one optional size",
            fastbat_usage,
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

    check_greml_mlma(args.gcta, Path(args.data), work)

    summary_prefix, summary_markers, summary_meta, summary_statistics = make_summary_fixture(work)
    check_cojo(
        args.gcta,
        work,
        summary_prefix,
        summary_markers,
        summary_meta,
        summary_statistics,
    )
    check_fastbat_gene(
        args.gcta,
        work,
        summary_prefix,
        summary_markers,
        summary_meta,
        summary_statistics,
    )
    check_fastbat_set(
        args.gcta,
        work,
        summary_prefix,
        summary_markers,
        summary_meta,
        summary_statistics,
    )
    check_fastbat_segment(args.gcta, work)
    check_errors(args.gcta, work)
    print("Passed subcommand regression scenarios")


if __name__ == "__main__":
    main()
