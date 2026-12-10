#!/usr/bin/env python3

"""Marker reader, chromosome-filter and LD edge cases on the typed tree.

The BIM override rides `data make-bed` (its metadata slice), the chromosome
value rejections are parse-time usage errors of `data freq`, the reference
allele flip feeds `ld blocks`, and the zstd BGEN failures keep their runtime
reader diagnostics under `data freq`.
"""

import argparse
import ctypes
import ctypes.util
import os
import sqlite3
import struct
import subprocess
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import synthetic_markers, write_plink
from test_errors import expect_error

SCENARIOS = ("bim_errors", "chromosome_errors", "ref_allele_ld", "bgen_zstd_errors")


def make_fixture(work, sample_count=8, marker_count=12):
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, synthetic_markers(sample_count, marker_count))
    return prefix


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


def check_bim_errors(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)
    reference = run_gcta(gcta, work, "reference", ["data", "make-bed", "--bfile", prefix])

    bad = work / "bim"
    bad.mkdir(parents=True, exist_ok=True)
    short = bad / "short.bim"
    short.write_text("1\trs0\t0\n", encoding="utf-8")
    illegal_chr = bad / "illegal_chr.bim"
    illegal_chr.write_text("X?\trs0\t0\t1000\tA\tG\n", encoding="utf-8")
    illegal_distance = bad / "illegal_distance.bim"
    illegal_distance.write_text("1\trs0\tbad\t1000\tA\tG\n", encoding="utf-8")
    mixed_width = bad / "mixed_width.bim"
    source_rows = Path(f"{prefix}.bim").read_text(encoding="utf-8").splitlines()
    mixed_width.write_text(
        source_rows[0] + "\textra\n" + "".join(f"{line}\n" for line in source_rows[1:]),
        encoding="utf-8",
    )

    cases = (
        ("short_row", short, "has elements less than 6"),
        ("illegal_chr", illegal_chr, "contains illegal chr number"),
        ("illegal_distance", illegal_distance, "contains illegal distance value"),
    )
    for name, bim, diagnostic in cases:
        try:
            expect_error(
                gcta,
                work / "errors",
                name,
                ["data", "make-bed", "--bfile", prefix, "--bim", bim, "--out", work / "errors" / name],
            )
        finally:
            console = (work / "errors" / f"{name}.console").read_text(encoding="utf-8")
            assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
        assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"

    output = run_gcta(gcta, work, "mixed", ["data", "make-bed", "--bfile", prefix, "--bim", mixed_width])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "have different elements, take care" in log
    for suffix in (".bed", ".bim", ".fam"):
        assert output.with_suffix(suffix).read_bytes() == reference.with_suffix(suffix).read_bytes(), suffix
    return output


def check_chromosome_errors(gcta, work):
    work = Path(work)
    prefix = make_fixture(work)
    cases = (
        ("autosome_numeric", ["--autosome-num", "abc"]),
        ("autosome_multiple", ["--autosome-num", 22, 23]),
        ("chr_numeric", ["--chr", "abc"]),
        ("chr_multiple", ["--chr", "1", "2", "3"]),
        ("chr_range", ["--chr", 100]),
    )
    for name, arguments in cases:
        expect_rejection(
            gcta,
            work / "errors",
            name,
            ["data", "freq", "--bfile", prefix, *arguments, "--out", name],
        )


def check_ref_allele_ld(gcta, work):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=12)
    markers[1][0] = None
    prefix = work / "input" / "synthetic"
    write_plink(prefix, markers)

    target = work / "target.txt"
    target.write_text("rs1\n", encoding="utf-8")
    references = work / "references.txt"
    references.write_text(
        "".join(f"rs{index} G\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "flipped",
        [
            "ld",
            "blocks",
            target,
            "--bfile",
            prefix,
            "--update-ref-allele",
            references,
            "--window-kb",
            1000,
            "--alpha",
            1.0,
        ],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert f"Reference alleles of {len(markers)} SNPs are updated" in log
    assert "Estimating LD structure" in log
    summary = read_table(f"{output}.rsq.ld")
    assert summary[0][0] == "target_SNP"
    assert len(summary) == 2 and summary[1][0] == "rs1"
    observed = [value for value in markers[1] if value is not None]
    original_frequency = sum(observed) / (2.0 * len(observed))
    assert abs(float(summary[1][1]) - (1.0 - original_frequency)) <= 1e-6
    assert Path(f"{output}.snp.ld").exists()
    return output


def zstd_compress(payload, content_size):
    # Match bgen.py: resolve the library by platform instead of the Linux
    # soname, which does not exist on macOS.
    library_name = ctypes.util.find_library("zstd")
    if library_name is None:
        raise RuntimeError("zstd is unavailable")
    library = ctypes.CDLL(library_name)
    library.ZSTD_createCCtx.restype = ctypes.c_void_p
    library.ZSTD_freeCCtx.argtypes = [ctypes.c_void_p]
    library.ZSTD_CCtx_setParameter.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
    library.ZSTD_compress2.restype = ctypes.c_size_t
    library.ZSTD_compress2.argtypes = [
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_size_t,
        ctypes.c_void_p,
        ctypes.c_size_t,
    ]
    library.ZSTD_compressBound.restype = ctypes.c_size_t
    library.ZSTD_compressBound.argtypes = [ctypes.c_size_t]
    library.ZSTD_isError.restype = ctypes.c_uint
    library.ZSTD_isError.argtypes = [ctypes.c_size_t]

    context = library.ZSTD_createCCtx()
    assert context
    try:
        library.ZSTD_CCtx_setParameter(context, 100, 3)
        library.ZSTD_CCtx_setParameter(context, 200, 1 if content_size else 0)
        capacity = library.ZSTD_compressBound(len(payload))
        buffer = ctypes.create_string_buffer(capacity)
        size = library.ZSTD_compress2(context, buffer, capacity, payload, len(payload))
        assert not library.ZSTD_isError(size)
        return bytes(buffer.raw[:size])
    finally:
        library.ZSTD_freeCCtx(context)


def write_zstd_bgen(prefix, compressed_payload):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    sample_count = 4
    payload = struct.pack("<I H B B", sample_count, 2, 2, 2)
    payload += bytes([2, 2, 2, 2])
    payload += b"\x00\x08"
    payload += bytes([255, 0, 0, 0, 0, 255, 128, 127])
    frame = compressed_payload(payload)
    bgen_path = prefix.with_suffix(".bgen")
    variant_start = 24
    record = struct.pack("<H", 0)
    rsid = b"rs0"
    record += struct.pack("<H", len(rsid)) + rsid
    record += struct.pack("<H", 1) + b"1"
    record += struct.pack("<I H", 1000, 2)
    record += struct.pack("<I", 1) + b"A"
    record += struct.pack("<I", 1) + b"G"
    record += struct.pack("<II", len(frame) + 4, len(payload))
    record += frame
    with bgen_path.open("wb") as stream:
        stream.write(struct.pack("<I", 20))
        stream.write(struct.pack("<III", 20, 1, sample_count))
        stream.write(b"bgen")
        stream.write(struct.pack("<I", 2 | (2 << 2)))
        stream.write(record)
    prefix.with_suffix(".sample").write_text(
        "ID_1 ID_2 missing sex\n0 0 0 D\n" + "".join(f"F1 I{index} 0 0\n" for index in range(sample_count)),
        encoding="utf-8",
    )
    index_path = Path(f"{bgen_path}.bgi")
    index_path.unlink(missing_ok=True)
    connection = sqlite3.connect(index_path)
    with connection:
        connection.execute(
            "CREATE TABLE Metadata (filename TEXT, file_size INTEGER, reserved INTEGER, first_1000_bytes BLOB)"
        )
        connection.execute(
            "INSERT INTO Metadata VALUES (?, ?, 0, ?)",
            (bgen_path.name, bgen_path.stat().st_size, bgen_path.read_bytes()[:1000]),
        )
        connection.execute(
            "CREATE TABLE Variant (chromosome TEXT, position INTEGER, rsid TEXT, allele1 TEXT, allele2 TEXT,"
            " file_start_position INTEGER, size_in_bytes INTEGER, number_of_alleles INTEGER)"
        )
        connection.execute(
            "INSERT INTO Variant VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            ("1", 1000, "rs0", "A", "G", variant_start, len(record), 2),
        )
    connection.close()
    return bgen_path


def check_bgen_zstd_errors(gcta, work):
    work = Path(work)
    unknown = work / "unknown"
    write_zstd_bgen(unknown, lambda payload: zstd_compress(payload, False))
    try:
        expect_error(
            gcta,
            work,
            "unknown_content_size",
            [
                "data",
                "freq",
                "--bgen",
                unknown.with_suffix(".bgen"),
                "--sample",
                unknown.with_suffix(".sample"),
                "--out",
                work / "unknown_content_size",
            ],
        )
    finally:
        console = (work / "unknown_content_size.console").read_text(encoding="utf-8")
    assert "original size unknown" in console, console
    assert "Accepted options:" not in console

    def corrupt(payload):
        frame = zstd_compress(payload, True)
        return frame[:-1]

    truncated = work / "truncated"
    write_zstd_bgen(truncated, corrupt)
    try:
        expect_error(
            gcta,
            work,
            "truncated_frame",
            [
                "data",
                "freq",
                "--bgen",
                truncated.with_suffix(".bgen"),
                "--sample",
                truncated.with_suffix(".sample"),
                "--out",
                work / "truncated_frame",
            ],
        )
    finally:
        console = (work / "truncated_frame.console").read_text(encoding="utf-8")
    assert "decompressing genotype error" in console, console
    assert "Accepted options:" not in console


def main():
    parser = argparse.ArgumentParser(description="GCTA marker reader and chromosome filter edge tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "bim_errors":
        check_bim_errors(args.gcta, work)
    elif args.scenario == "chromosome_errors":
        check_chromosome_errors(args.gcta, work)
    elif args.scenario == "ref_allele_ld":
        check_ref_allele_ld(args.gcta, work)
    else:
        check_bgen_zstd_errors(args.gcta, work)
    print(f"Passed marker edge regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
