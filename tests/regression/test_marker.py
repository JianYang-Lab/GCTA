#!/usr/bin/env python3

"""Marker parsing and burden-test regression on the typed command tree.

PVAR/BGEN marker reading rides `data freq`; the gene-set scenario drives the
typed fastGWA family (`grm build --sparse-cutoff`, `fastgwa binary
--model-only`, `fastgwa load-model --burden`). Reader diagnostics are
preserved; the frequency products keep their independent formulas.
"""

import argparse
import math
import sqlite3
from pathlib import Path

from bgen import write_bgen
from gcta_runner import read_table, run_gcta
from pgen import write_pgen
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error

SCENARIOS = (
    "gene_sets",
    "pvar_layouts",
    "pvar_errors",
    "bgen_filters",
    "bgen_index_errors",
)
MARKERS = [
    [0, 0, 0, 0, 2, 2, 2, 2],
    [0, 0, 0, 0, 0, 0, 2, 2],
    [0, 0, 0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 1, 1, 2, 2],
    [2, 2, 2, 2, 0, 0, 0, 0],
    [0, 1, 2, 0, 1, 2, 0, 1],
]
GENE_HEADER = [
    "GENE",
    "START",
    "END",
    "VAR_N",
    "MAF_MEAN",
    "T",
    "SE_T",
    "P_noSPA",
    "BETA",
    "SE",
    "P",
    "CONVERGE",
]


def expect_diagnostic(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, name, [*arguments, "--out", work / name])
    console = (work / f"{name}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"


def check_frequencies(path, markers, indices, metadata, bgen=False):
    rows = read_table(path)
    header = ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
    if bgen:
        header.append("INFO")
    assert rows[0] == header
    assert len(rows) == len(indices) + 1
    for fields, index, expected_metadata in zip(rows[1:], indices, metadata, strict=False):
        chromosome, name, position = expected_metadata
        assert fields[:5] == [str(chromosome), name, str(position), "A", "G"]
        observed = [value for value in markers[index] if value is not None]
        expected_af = sum(observed) / (2.0 * len(observed))
        assert math.isclose(float(fields[5]), expected_af, rel_tol=0.0, abs_tol=1e-6)
        assert fields[6] == str(2 * len(observed))
        if bgen:
            assert fields[7] == "1"


def make_gene_model(gcta, work):
    markers, chromosomes = family_markers(sample_count=64, marker_count=2049)
    prefix = work / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers)
    sparse = run_gcta(
        gcta,
        work,
        "sparse",
        ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05],
    )
    model = run_gcta(
        gcta,
        work,
        "model",
        [
            "fastgwa",
            "binary",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--mpheno",
            2,
            "--model-only",
            "--seed",
            12345,
        ],
    )
    return prefix, Path(f"{model}.fastGWA"), markers


def check_gene_output(output, markers):
    rows = read_table(Path(f"{output}.fastGWA"))
    assert rows[0] == GENE_HEADER
    expected = [
        ("G0", "1001", "1003", range(1, 4)),
        ("G1", "1010", "1012", range(10, 13)),
        ("G2", "1700", "1704", range(700, 705)),
        ("G5", "2400", "2402", range(1400, 1403)),
    ]
    assert len(rows) == len(expected) + 1
    for fields, (name, start, end, indices) in zip(rows[1:], expected, strict=False):
        indices = list(indices)
        assert fields[:4] == [name, start, end, str(len(indices))]
        frequencies = []
        for index in indices:
            observed = [value for value in markers[index] if value is not None]
            frequency = sum(observed) / (2.0 * len(observed))
            frequencies.append(min(frequency, 1.0 - frequency))
        expected_maf = sum(frequencies) / len(frequencies)
        assert math.isclose(float(fields[4]), expected_maf, rel_tol=1e-6, abs_tol=1e-8)
        assert all(math.isfinite(float(value)) for value in fields[4:-1])
        assert fields[-1] == "1"
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Processing 4 genes by burden test" in log


def run_gene_sets(gcta, work):
    prefix, model, markers = make_gene_model(gcta, work)
    genes = work / "genes.txt"
    genes.write_text(
        "gene chr start end strand\n"
        "G0 1 1001 1003 +\n"
        "G1 1 1010 1012 -\n"
        "G2 2 1700 1704 +\n"
        "G3 4 1000 4000 +\n"
        "G4 2 9000 9010 +\n"
        "G5 3 2400 2402 +\n",
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "burden",
        [
            "fastgwa",
            "load-model",
            model,
            "--bfile",
            prefix,
            "--set-list",
            genes,
            "--burden",
        ],
    )
    check_gene_output(output, markers)

    invalid_genes = [
        (
            "bad_gene_header",
            "name chr start end strand\nG0 1 1001 1003 +\n",
            "invalid gene list file.",
        ),
        (
            "bad_gene_fields",
            "gene chr start end strand\nG0 1 1001 1003\n",
            "line 2 has elements not equal to 5",
        ),
        (
            "bad_gene_chromosome",
            "gene chr start end strand\nG0 BAD 1001 1003 +\n",
            "line 2 of",
        ),
        (
            "bad_gene_position",
            "gene chr start end strand\nG0 1 invalid 1003 +\n",
            "contains invalid position value, please check",
        ),
    ]
    for name, contents, diagnostic in invalid_genes:
        gene_file = work / f"{name}.txt"
        gene_file.write_text(contents, encoding="utf-8")
        expect_diagnostic(
            gcta,
            work,
            name,
            [
                "fastgwa",
                "load-model",
                model,
                "--bfile",
                prefix,
                "--set-list",
                gene_file,
                "--burden",
            ],
            diagnostic,
        )
        if name == "bad_gene_chromosome":
            console = (work / f"{name}.console").read_text(encoding="utf-8")
            assert "contains invalid chr, please check" in console


def run_pvar_layouts(gcta, work):
    commented = work / "input" / "commented"
    write_pgen(commented, MARKERS)
    commented.with_suffix(".pvar").write_text(
        "##fileformat=VCFv4.2\n"
        "##source=marker-regression\n"
        "#CHROM\tPOS\tID\tREF\tALT\tCM\n"
        + "".join(
            f"{chromosome}\t{200 + index}\tpv{index}\tg\ta\t{index / 10}\n"
            for index, chromosome in enumerate((1, "BAD", 2, 27, "X", 1))
        ),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "commented",
        ["data", "freq", "--pfile", commented, "--chr", 1, 2],
    )
    check_frequencies(
        output.with_suffix(".frq"),
        MARKERS,
        [0, 2, 5],
        [(1, "pv0", 200), (2, "pv2", 202), (1, "pv5", 205)],
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "6 SNPs to be included from PVAR file(s)." in log
    assert "3 SNPs to be included on valid chromosomes" in log

    for layout in ("six", "five"):
        prefix = work / "input" / layout
        write_pgen(prefix, MARKERS)
        if layout == "six":
            contents = "".join(f"1\th{index}\t7.5\t{300 + index}\ta\tg\n" for index in range(len(MARKERS)))
        else:
            contents = "".join(f"1\th{index}\t{300 + index}\ta\tg\n" for index in range(len(MARKERS)))
        prefix.with_suffix(".pvar").write_text(contents, encoding="utf-8")
        output = run_gcta(gcta, work, layout, ["data", "freq", "--pfile", prefix])
        check_frequencies(
            output.with_suffix(".frq"),
            MARKERS,
            range(len(MARKERS)),
            [(1, f"h{index}", 300 + index) for index in range(len(MARKERS))],
        )


def run_pvar_errors(gcta, work):
    cases = [
        (
            "missing_essential_column",
            "#CHROM ID CM POS ALT\n1 rs0 0 1000 A\n",
            "can't find all the essential columns in the PVAR file.",
        ),
        (
            "invalid_header",
            "#ID POS ID ALT REF\nrs0 1000 rs0 A G\n",
            "invalid PVAR file. It should start with #CHROM.",
        ),
        (
            "invalid_position",
            "#CHROM ID CM POS ALT REF\n1 rs0 0 invalid A G\n",
            "line 2 contains invalid distance value.",
        ),
        (
            "headerless_seven_columns",
            "1 rs0 0 1000 A G extra\n",
            "The .bim file only has 7 columns, which is not valid.",
        ),
    ]
    for name, contents, diagnostic in cases:
        case_work = work / name
        prefix = case_work / "input" / "source"
        write_pgen(prefix, MARKERS[:3])
        prefix.with_suffix(".pvar").write_text(contents, encoding="utf-8")
        expect_diagnostic(
            gcta,
            case_work,
            name,
            ["data", "freq", "--pfile", prefix],
            diagnostic,
        )


def run_bgen_filters(gcta, work):
    mixed = work / "input" / "mixed"
    write_bgen(mixed, MARKERS, chromosomes=[1, "X", "BAD", 2, 27, 1])
    output = run_gcta(
        gcta,
        work,
        "mixed",
        [
            "data",
            "freq",
            "--bgen",
            mixed.with_suffix(".bgen"),
            "--sample",
            mixed.with_suffix(".sample"),
        ],
    )
    check_frequencies(
        output.with_suffix(".frq"),
        MARKERS,
        [0, 1, 3, 5],
        [
            (1, "rs0", 1000),
            (23, "rs1", 1001),
            (2, "rs3", 1003),
            (1, "rs5", 1005),
        ],
        bgen=True,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "2 SNPs excluded due to filtering of chromosomes." in log
    assert "Total SNPs included: 4/4." in log

    selected = work / "input" / "selected"
    write_bgen(selected, MARKERS[:5], chromosomes=[1, "X", 2, 27, 1])
    output = run_gcta(
        gcta,
        work,
        "chromosome",
        [
            "data",
            "freq",
            "--bgen",
            selected.with_suffix(".bgen"),
            "--sample",
            selected.with_suffix(".sample"),
            "--chr",
            2,
        ],
    )
    check_frequencies(output.with_suffix(".frq"), MARKERS, [2], [(2, "rs2", 1002)], bgen=True)

    extracted = work / "input" / "extracted"
    write_bgen(extracted, MARKERS[:4])
    extract = work / "extract.txt"
    extract.write_text("rs0 ignored\nrs2\nrs0\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "extract",
        [
            "data",
            "freq",
            "--bgen",
            extracted.with_suffix(".bgen"),
            "--sample",
            extracted.with_suffix(".sample"),
            "--extract",
            extract,
        ],
    )
    check_frequencies(
        output.with_suffix(".frq"),
        MARKERS,
        [0, 2],
        [(1, "rs0", 1000), (1, "rs2", 1002)],
        bgen=True,
    )
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert "line 2 has different elements" in log
    assert "1 duplicated SNPs were ignored in the list." in log
    assert "After extracting SNP, 2 SNPs remain." in log


def update_index(index, sql, parameters=()):
    connection = sqlite3.connect(index)
    with connection:
        connection.execute(sql, parameters)
    connection.close()


def run_bgen_index_errors(gcta, work):
    cases = [
        ("missing_index", "can't open the index file:"),
        ("bad_bytes", "bad index file, the first 1000 bytes aren't consistent."),
        ("bad_size", "bad index file, the file size isn't consistent."),
        (
            "bad_count",
            "bad index file, the indexed SNPs are different from those in the bgen file.",
        ),
        ("bad_magic", "bad magic number in the bgen file."),
        (
            "bad_first_variant",
            "the first variant in the bgen file is not consistent with that in the index file.",
        ),
        (
            "bad_last_variant",
            "the variants in bgen file aren't consistent with those in the index file.",
        ),
    ]
    for name, diagnostic in cases:
        case_work = work / name
        prefix = case_work / "input" / "source"
        write_bgen(prefix, MARKERS[:3])
        bgen = prefix.with_suffix(".bgen")
        index = Path(f"{bgen}.bgi")
        if name == "missing_index":
            index.unlink()
        elif name == "bad_bytes":
            update_index(index, "UPDATE Metadata SET first_1000_bytes=?", (b"invalid",))
        elif name == "bad_size":
            update_index(index, "UPDATE Metadata SET file_size=file_size-1")
        elif name == "bad_count":
            update_index(index, "DELETE FROM Variant WHERE rowid=(SELECT MIN(rowid) FROM Variant)")
        elif name == "bad_magic":
            contents = bytearray(bgen.read_bytes())
            contents[16:20] = b"nope"
            bgen.write_bytes(contents)
            update_index(
                index,
                "UPDATE Metadata SET file_size=?, first_1000_bytes=?",
                (len(contents), bytes(contents[:1000])),
            )
        elif name == "bad_first_variant":
            update_index(
                index,
                "UPDATE Variant SET rsid='wrong' WHERE rowid=(SELECT MIN(rowid) FROM Variant)",
            )
        else:
            update_index(
                index,
                "UPDATE Variant SET rsid='wrong' WHERE rowid=(SELECT MAX(rowid) FROM Variant)",
            )
        expect_diagnostic(
            gcta,
            case_work,
            name,
            [
                "data",
                "freq",
                "--bgen",
                bgen,
                "--sample",
                prefix.with_suffix(".sample"),
            ],
            diagnostic,
        )


def main():
    parser = argparse.ArgumentParser(description="GCTA marker parsing regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    if args.scenario == "gene_sets":
        run_gene_sets(args.gcta, work)
    elif args.scenario == "pvar_layouts":
        run_pvar_layouts(args.gcta, work)
    elif args.scenario == "pvar_errors":
        run_pvar_errors(args.gcta, work)
    elif args.scenario == "bgen_filters":
        run_bgen_filters(args.gcta, work)
    else:
        run_bgen_index_errors(args.gcta, work)
    print(f"Passed marker regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
