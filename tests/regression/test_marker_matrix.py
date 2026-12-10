#!/usr/bin/env python3

"""Additional marker parsing regression through the typed data actions.

BGEN index/header corruption, format edges, reference-allele updates and
chromosome filters ride `data freq` (or `data make-bed` for the legacy
region filters, which `freq` does not offer); the reader diagnostics are
preserved. Chromosome values outside the parse ranges are usage rejections
of the typed actions.
"""

import argparse
import os
import sqlite3
import struct
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import read_table, run_gcta
from plink import synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = (
    "bgen_index_corrupt",
    "bgen_header_variants",
    "format_edges",
    "ref_allele_edges",
    "chromosome_filters",
    "pvar_edges",
)
MARKERS = [
    [0, 0, 0, 0, 2, 2, 2, 2],
    [0, 0, 0, 0, 0, 0, 2, 2],
    [0, 0, 0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 1, 1, 2, 2],
]


def expect_rejection(gcta, work, name, arguments):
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


def expect_diagnostic(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    try:
        expect_error(gcta, work, name, [*arguments, "--out", work / name])
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def run_bgen(gcta, work, name, prefix, extra=()):
    return run_gcta(
        gcta,
        work,
        name,
        [
            "data",
            "freq",
            "--bgen",
            prefix.with_suffix(".bgen"),
            "--sample",
            prefix.with_suffix(".sample"),
            *extra,
        ],
    )


def refresh_metadata(index, bgen):
    bgen = Path(bgen)
    connection = sqlite3.connect(index)
    with connection:
        connection.execute(
            "UPDATE Metadata SET file_size=?, first_1000_bytes=?",
            (bgen.stat().st_size, bgen.read_bytes()[:1000]),
        )
    connection.close()


def patch_bgen(bgen, index, offset, value, width="<I"):
    contents = bytearray(Path(bgen).read_bytes())
    struct.pack_into(width, contents, offset, value)
    Path(bgen).write_bytes(bytes(contents))
    refresh_metadata(index, bgen)


def check_bgen_index_corrupt(gcta, work):
    work = Path(work)
    cases = []

    prefix = work / "missing_metadata" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    connection = sqlite3.connect(prefix.with_suffix(".bgen.bgi"))
    with connection:
        connection.execute("DROP TABLE Metadata")
    connection.close()
    cases.append((prefix, "no Metadata table", "bad index file:"))

    prefix = work / "empty_metadata" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    connection = sqlite3.connect(prefix.with_suffix(".bgen.bgi"))
    with connection:
        connection.execute("DELETE FROM Metadata")
    connection.close()
    cases.append((prefix, "empty Metadata table", "bad index file: missing Metadata row."))

    prefix = work / "null_metadata_blob" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    connection = sqlite3.connect(prefix.with_suffix(".bgen.bgi"))
    with connection:
        connection.execute("UPDATE Metadata SET first_1000_bytes=NULL")
    connection.close()
    cases.append((prefix, "null Metadata blob", "bad index file: missing Metadata row."))

    prefix = work / "missing_variant" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    connection = sqlite3.connect(prefix.with_suffix(".bgen.bgi"))
    with connection:
        connection.execute("DROP TABLE Variant")
    connection.close()
    cases.append((prefix, "no Variant table", "bad index file:"))

    prefix = work / "wrong_variant_schema" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    connection = sqlite3.connect(prefix.with_suffix(".bgen.bgi"))
    with connection:
        connection.execute(
            "CREATE TABLE VariantOld AS SELECT chromosome, position, rsid, allele1, allele2,"
            " file_start_position, size_in_bytes FROM Variant"
        )
        connection.execute("DROP TABLE Variant")
        connection.execute("ALTER TABLE VariantOld RENAME TO Variant")
    connection.close()
    cases.append((prefix, "Variant without number_of_alleles", "bad index file:"))

    prefix = work / "short_bgen" / "input" / "source"
    write_bgen(prefix, MARKERS[:3])
    bgen = prefix.with_suffix(".bgen")
    index = Path(f"{bgen}.bgi")
    bgen.write_bytes(bgen.read_bytes()[:300])
    connection = sqlite3.connect(index)
    with connection:
        connection.execute("UPDATE Metadata SET file_size=2000")
    connection.close()
    cases.append((prefix, "truncated bgen", "can't read the bgen file"))

    for prefix, name, diagnostic in cases:
        expect_diagnostic(
            gcta,
            work / "errors",
            name.replace(" ", "_"),
            ["data", "freq", "--bgen", prefix.with_suffix(".bgen"), "--sample", prefix.with_suffix(".sample")],
            diagnostic,
        )

    # A valid BGEN whose index has no Variant rows. The header declares zero
    # variants, so the index is consistent but empty.
    prefix = work / "empty_variant_table" / "input" / "source"
    write_bgen(prefix, MARKERS[:1])
    bgen = prefix.with_suffix(".bgen")
    index = Path(f"{bgen}.bgi")
    with bgen.open("wb") as stream:
        stream.write(struct.pack("<I", 20))
        stream.write(struct.pack("<III", 20, 0, 8))
        stream.write(b"bgen")
        stream.write(struct.pack("<I", 2 << 2))
    refresh_metadata(index, bgen)
    connection = sqlite3.connect(index)
    with connection:
        connection.execute("DELETE FROM Variant")
    connection.close()
    expect_diagnostic(
        gcta,
        work / "errors",
        "empty_variant_table",
        ["data", "freq", "--bgen", bgen, "--sample", prefix.with_suffix(".sample")],
        "no SNP remained.",
    )
    log = (work / "errors" / "empty_variant_table.console").read_text(encoding="utf-8")
    assert "No biallelic variants." in log

    # An index whose only variant is on a chromosome name that cannot be mapped.
    prefix = work / "unknown_chromosome" / "input" / "source"
    write_bgen(prefix, MARKERS[:2], chromosomes=["BAD", "BAD"])
    run_bgen_output = expect_diagnostic(
        gcta,
        work / "errors",
        "unknown_chromosome",
        ["data", "freq", "--bgen", prefix.with_suffix(".bgen"), "--sample", prefix.with_suffix(".sample")],
        "no SNP remained.",
    )
    assert run_bgen_output is None
    log = (work / "errors" / "unknown_chromosome.console").read_text(encoding="utf-8")
    assert "2 SNPs excluded due to filtering of chromosomes." in log
    assert "Total SNPs included: 0/0." in log


def check_bgen_header_variants(gcta, work):
    work = Path(work)
    prefix = work / "input" / "source"
    write_bgen(prefix, MARKERS[:3])

    layouts = (
        ("layout_1", 20, 1 | (1 << 2), "GCTA only supports bgen version 1.2 and 1.3."),
        ("short_header", 4, 16, "unusual header length"),
    )
    for name, offset, value, diagnostic in layouts:
        case = work / name / "input" / "source"
        write_bgen(case, MARKERS[:3])
        patch_bgen(case.with_suffix(".bgen"), Path(f"{case}.bgen.bgi"), offset, value)
        expect_diagnostic(
            gcta,
            work / "errors",
            name,
            ["data", "freq", "--bgen", case.with_suffix(".bgen"), "--sample", case.with_suffix(".sample")],
            diagnostic,
        )

    built_in_sample = work / "built_in_sample" / "input" / "source"
    write_bgen(built_in_sample, MARKERS[:3])
    patch_bgen(
        built_in_sample.with_suffix(".bgen"),
        Path(f"{built_in_sample}.bgen.bgi"),
        20,
        1 | (2 << 2) | (1 << 31),
    )
    output = run_bgen(gcta, work, "built_in_sample", built_in_sample)
    log = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "GCTA reads sample information from '--sample' input, but ignores the built-in sample data." in log
    rows = read_table(f"{output}.frq")
    assert len(rows) == 4

    unknown_compression = work / "unknown_compression" / "input" / "source"
    write_bgen(unknown_compression, MARKERS[:3])
    patch_bgen(unknown_compression.with_suffix(".bgen"), Path(f"{unknown_compression}.bgen.bgi"), 20, 3 | (2 << 2))
    expect_diagnostic(
        gcta,
        work / "errors",
        "unknown_compression",
        [
            "data",
            "freq",
            "--bgen",
            unknown_compression.with_suffix(".bgen"),
            "--sample",
            unknown_compression.with_suffix(".sample"),
        ],
        "unknown",
    )

    long_header = work / "long_header" / "input" / "source"
    write_bgen(long_header, MARKERS[:3])
    bgen = long_header.with_suffix(".bgen")
    contents = bytearray(bgen.read_bytes())
    padding = 12
    contents = contents[:20] + b"\x00" * padding + contents[20:]
    struct.pack_into("<I", contents, 0, 20 + padding)
    struct.pack_into("<I", contents, 4, 20 + padding)
    bgen.write_bytes(bytes(contents))
    connection = sqlite3.connect(Path(f"{bgen}.bgi"))
    with connection:
        connection.execute("UPDATE Variant SET file_start_position=file_start_position+?", (padding,))
    connection.close()
    refresh_metadata(Path(f"{bgen}.bgi"), bgen)
    output = run_bgen(gcta, work, "long_header", long_header)
    rows = read_table(f"{output}.frq")
    assert len(rows) == 4


def check_format_edges(gcta, work):
    work = Path(work)
    prefix = work / "input" / "synthetic"
    markers = synthetic_markers(sample_count=8, marker_count=12)
    write_plink(prefix, markers)
    bim_rows = Path(f"{prefix}.bim").read_text(encoding="utf-8").splitlines()

    # A bim with Windows line endings and mixed whitespace is parsed.
    crlf = work / "input" / "crlf.bim"
    crlf.write_text("\r\n".join(row.replace("\t", " ") for row in bim_rows) + "\r\n", encoding="utf-8")
    output = run_gcta(gcta, work, "crlf", ["data", "freq", "--bfile", prefix, "--bim", crlf])
    assert len(read_table(f"{output}.frq")) == len(markers) + 1

    # Chromosome aliases and the non-autosomal chromosomes are mapped.
    aliases = work / "input" / "aliases"
    alias_rows = []
    for index, row in enumerate(bim_rows):
        fields = row.split()
        fields[0] = ("X", "x", "Y", "y", "XY", "xy", "MT", "mt", "0", "1", "22", "chr1")[index]
        alias_rows.append("\t".join(fields))
    aliases.with_suffix(".bim").write_text("".join(f"{row}\n" for row in alias_rows), encoding="utf-8")
    expect_diagnostic(
        gcta,
        work / "errors",
        "bad_chr_alias",
        ["data", "freq", "--bfile", prefix, "--bim", aliases.with_suffix(".bim")],
        "contains illegal chr number",
    )

    # Chromosome aliases that the v2 mapper does not know and out-of-range numbers.
    for name, chromosome, diagnostic in (
        ("named_chr", "chr1", "contains illegal chr number"),
        ("chr_too_large", "27", "contains illegal chr number"),
    ):
        bad = work / "input" / f"{name}.bim"
        rows = []
        for index, row in enumerate(bim_rows):
            fields = row.split()
            fields[0] = chromosome if index == 0 else fields[0]
            rows.append("\t".join(fields))
        bad.write_text("".join(f"{row}\n" for row in rows), encoding="utf-8")
        expect_diagnostic(
            gcta,
            work / "errors",
            name,
            ["data", "freq", "--bfile", prefix, "--bim", bad],
            diagnostic,
        )

    five_columns = work / "input" / "five.bim"
    five_columns.write_text("1\trs0\t0\t1000\tA\n", encoding="utf-8")
    expect_diagnostic(
        gcta,
        work / "errors",
        "five_columns",
        ["data", "freq", "--bfile", prefix, "--bim", five_columns],
        "has elements less than 6",
    )

    # A negative base-pair position and a NaN genetic distance are accepted by the reader.
    odd = work / "input" / "odd.bim"
    odd_rows = []
    for index, row in enumerate(bim_rows):
        fields = row.split()
        fields[2] = "nan" if index == 0 else "1.5"
        fields[3] = "-10" if index == 1 else fields[3]
        odd_rows.append("\t".join(fields))
    odd.write_text("".join(f"{row}\n" for row in odd_rows), encoding="utf-8")
    output = run_gcta(gcta, work, "odd", ["data", "freq", "--bfile", prefix, "--bim", odd])
    assert len(read_table(f"{output}.frq")) == len(markers) + 1

    # An extract list with a comment line, extra columns and duplicated names.
    extract = work / "extract.txt"
    extract.write_text("# comment\nrs2 extra\nrs0\nrs2\nrs99\n", encoding="utf-8")
    output = run_gcta(gcta, work, "extract", ["data", "freq", "--bfile", prefix, "--extract", extract])
    rows = read_table(f"{output}.frq")
    assert [row[1] for row in rows[1:]] == ["rs0", "rs2"]
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "1 duplicated SNPs were ignored in the list." in log
    assert "After extracting SNP, 2 SNPs remain." in log

    # An exclude list that removes every SNP is an error.
    exclude = work / "exclude.txt"
    exclude.write_text("".join(f"rs{index}\n" for index in range(len(markers))), encoding="utf-8")
    expect_diagnostic(
        gcta,
        work / "errors",
        "exclude_all",
        ["data", "freq", "--bfile", prefix, "--exclude", exclude],
        "no SNP remains.",
    )

    # Region filters have no `data freq` form: they ride the legacy-backed
    # make-bed, which keeps the loader diagnostics.
    expect_diagnostic(
        gcta,
        work / "errors",
        "empty_region",
        ["data", "make-bed", "--bfile", prefix, "--extract-region-snp", "rsmissing", 1],
        "cannot find the SNP [rsmissing]",
    )
    expect_diagnostic(
        gcta,
        work / "errors",
        "empty_bp_region",
        ["data", "make-bed", "--bfile", prefix, "--extract-region-bp", "1", "5000000", 1],
        "no SNP found in this region.",
    )


def check_ref_allele_edges(gcta, work):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=6)
    prefix = work / "input" / "synthetic"
    write_plink(prefix, markers)

    reference = work / "reference.txt"
    reference.write_text(
        "rs0 G\nrs1 A\nrs2 g\nrs3 bad\nrs4 A\nrs5 G extra\nrs99 G\n",
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "flipped",
        ["data", "freq", "--bfile", prefix, "--update-ref-allele", reference],
    )
    rows = read_table(f"{output}.frq")
    assert len(rows) == 6
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "1 SNPs are removed due to mismatched SNP IDs or alleles." in log
    assert "reference alleles are updated." in log

    # Extra columns after the allele are ignored.
    extra = work / "extra.txt"
    extra.write_text("rs0 G extra\n", encoding="utf-8")
    output = run_gcta(gcta, work, "extra_columns", ["data", "freq", "--bfile", prefix, "--update-ref-allele", extra])
    assert len(read_table(f"{output}.frq")) == 2
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "5 SNPs are removed due to mismatched SNP IDs or alleles." in log

    # A reference file without an allele column is rejected with file and line.
    no_allele = work / "no_allele.txt"
    no_allele.write_text("rs0\nrs1\n", encoding="utf-8")
    expect_diagnostic(
        gcta,
        work / "errors",
        "reference_no_allele",
        ["data", "freq", "--bfile", prefix, "--update-ref-allele", no_allele],
        f"the file [{no_allele}], line 1 has elements less than 2",
    )


def check_chromosome_filters(gcta, work):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=8)
    prefix = work / "input" / "chromosomes"
    write_plink(prefix, markers, chromosomes=[1, 1, 2, 23, 24, 25, 26, 1])

    def frequency(name, arguments, expected_counts):
        output = run_gcta(gcta, work, name, ["data", "freq", "--bfile", prefix, *arguments])
        rows = read_table(f"{output}.frq")
        observed = [sum(1 for row in rows[1:] if row[0] == str(chromosome)) for chromosome in expected_counts]
        assert observed == list(expected_counts.values()), f"{name}: {rows}"
        return Path(f"{output}.log").read_text(encoding="utf-8")

    frequency("autosome_then_chr", ["--autosome", "--chr", 1], {1: 3, 2: 0})
    frequency("remapped_autosome", ["--autosome-num", 25, "--autosome"], {1: 3, 25: 1})
    frequency("remapped_chr", ["--autosome-num", 25, "--chr", 25], {25: 1})

    # Chromosome values outside the parse ranges are usage rejections.
    for name, arguments in (
        ("chr_zero", ["--chr", 0]),
        ("chrx_large", ["--chr", 30]),
        ("chr_range_large", ["--chr", 1, 30]),
        ("remapped_range_large", ["--autosome-num", 25, "--chr", 30]),
        ("autosome_num_zero", ["--autosome-num", 0]),
    ):
        expect_rejection(
            gcta,
            work / "errors",
            name,
            ["data", "freq", "--bfile", prefix, *arguments, "--out", name],
        )


def check_pvar_edges(gcta, work):
    work = Path(work)
    from pgen import write_pgen

    markers = synthetic_markers(sample_count=8, marker_count=6)
    layouts = (
        ("five_with_header", "#CHROM ID POS REF ALT\n", "five"),
        ("six_with_cm", "#CHROM ID POS REF ALT CM\n", "six"),
        ("seven_columns", "#CHROM ID POS REF ALT CM EXTRA\n", "seven"),
    )
    for name, header, layout in layouts:
        prefix = work / "input" / name
        write_pgen(prefix, markers)
        if layout == "five":
            rows = "".join(f"1\th{index}\t{200 + index}\ta\tg\n" for index in range(len(markers)))
        elif layout == "six":
            rows = "".join(f"1\th{index}\t7.5\t{200 + index}\ta\tg\n" for index in range(len(markers)))
        else:
            rows = "".join(f"1\th{index}\t7.5\t{200 + index}\ta\tg\textra\n" for index in range(len(markers)))
        prefix.with_suffix(".pvar").write_text(header + rows, encoding="utf-8")
        output = run_gcta(gcta, work, name, ["data", "freq", "--pfile", prefix])
        assert len(read_table(f"{output}.frq")) == len(markers) + 1

    prefix = work / "input" / "duplicates"
    write_pgen(prefix, markers)
    prefix.with_suffix(".pvar").write_text(
        "#CHROM\tID\tPOS\tREF\tALT\n" + "".join(f"1\trs0\t{1000 + index}\ta\tg\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    output = run_gcta(gcta, work, "duplicates", ["data", "freq", "--pfile", prefix])
    rows = read_table(f"{output}.frq")
    assert len(rows) == len(markers) + 1
    assert all(row[3:5] == ["A", "G"] or row[3:5] == ["G", "A"] for row in rows[1:])


def main():
    parser = argparse.ArgumentParser(description="GCTA additional marker parsing regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "bgen_index_corrupt":
        check_bgen_index_corrupt(args.gcta, work)
    elif args.scenario == "bgen_header_variants":
        check_bgen_header_variants(args.gcta, work)
    elif args.scenario == "format_edges":
        check_format_edges(args.gcta, work)
    elif args.scenario == "ref_allele_edges":
        check_ref_allele_edges(args.gcta, work)
    elif args.scenario == "chromosome_filters":
        check_chromosome_filters(args.gcta, work)
    else:
        check_pvar_edges(args.gcta, work)
    print(f"Passed marker matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
