#!/usr/bin/env python3

"""Live BGEN coverage regression through the typed data and grm commands.

The BGEN (and PGEN) readers are reached only through the typed tree: `data
make-bed`/`freq`/`freq-x`/`recode-transposed` and `grm build` with `--bgen`
input, including the compression, update-frequency, dominance and
X-chromosome slices. The bare --make-grm was the v2 full-sample builder, so
the PLINK-sourced GRM row rides `grm build --part 1 1` (artifacts suffixed
`.part_1_1`) while the BGEN/PGEN sources select the same builder
automatically and stay unsuffixed. Every row is checked against independent
fixture formulas (hard-call cutoffs, dominance coding, supplied-frequency
selection and the X-chromosome statistics) at 1 and 4 threads; the exported
fixture helpers are shared with the typed differential suites.
"""

import argparse
import ctypes.util
import math
import sqlite3
import struct
import zlib
from pathlib import Path

from bgen import write_bgen
from gcta_runner import assert_floats_close, read_floats, read_table, run_gcta
from pgen import write_pgen
from plink import write_plink

SCENARIOS = (
    "p2_make_bed",
    "p3_dominance",
    "p4_update_freq",
    "p5_compression",
    "p6_recodet",
    "p13_chrx",
)

RECODE_MARKERS = [
    [2, None, 1, 0, 2, 0, 1, 2],
    [None, 1, 0, 2, None, 1, 2, 0],
    [1, 0, 2, None, 1, 2, 0, 1],
    [0, 2, None, 1, 0, 2, 1, 0],
    [0, 0, 1, 1, 2, 2, 1, 0],
    [1, 1, 1, 1, 1, 1, 1, 1],
]

SOFT_MARKERS = [
    [(255, 0), (0, 0), (0, 255), (100, 100), (220, 30), None],
    [(0, 128), (0, 127), (191, 0), (192, 0), (0, 229), (230, 0)],
    [(229, 0), (229, 26), (26, 229), (128, 127), (255, 0), None],
]
# Puts the 8-bit cutoff (ceil(255 * 0.88) = 225) strictly between the fixture's
# 220 and 229 probabilities, so four hard calls change and no probability sits
# exactly on the cutoff.
ALT_HARD_CALL_THRESHOLD = 0.88

P3_MARKERS = [
    [0, 1, 2, 0, 1, 2, 1, 0],
    [2, 2, 1, 0, None, 1, 0, 2],
    [0, 0, 1, 2, 2, 1, 0, 2],
    [1, 2, 0, 1, 2, 0, None, 1],
    [0, 1, 1, 2, 0, 2, 1, 2],
    [0, 0, 0, 0, 0, 0, 0, 0],
]
P3_REVERSED = {1, 3, 4}

P4_MARKERS = [
    [0, 1, 2, 0, 1, 2, 0, 1],
    [2, 1, 0, 2, None, 0, 1, 2],
    [0, 0, 1, 1, 2, 2, 1, 0],
    [2, 2, 2, 0, 1, 0, 1, 2],
    [0, 1, None, 2, 0, 1, 2, 1],
    [1, 0, 2, 1, 0, 2, 1, 0],
]
P4_SUPPLIED = [("A", 0.30), ("G", 0.70), ("A", 0.10), ("G", 0.75), ("A", 0.48), ("A", 0.40)]
P4_SELECTED = {0: 0.30, 1: 0.30, 3: 0.25, 5: 0.40}

X_MARKERS = [
    [0, 1, 2, 0, 2, 2],
    [2, 2, 0, 2, 2, 0],
    [0, 0, 2, 2, 2, 2],
    [None, 2, 0, 2, 2, 2],
    [2, 2, 2, 2, 2, 2],
]
X_SEXES = [1, 2, 1, 2, 2, 1]


def assert_close(actual, expected, context, rel_tol=2e-5, abs_tol=1e-6):
    assert math.isclose(float(actual), expected, rel_tol=rel_tol, abs_tol=abs_tol), f"{context}: {actual} != {expected}"


def write_probability_bgen(prefix, markers):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    sample_count = len(markers[0])
    variants = []
    bgen_path = prefix.with_suffix(".bgen")
    with bgen_path.open("wb") as stream:
        stream.write(struct.pack("<I", 20))
        stream.write(struct.pack("<III", 20, len(markers), sample_count))
        stream.write(b"bgen")
        stream.write(struct.pack("<I", 1 | (2 << 2)))
        for marker_index, marker in enumerate(markers):
            assert len(marker) == sample_count
            variant_start = stream.tell()
            rsid = f"rs{marker_index}".encode()
            stream.write(struct.pack("<H", 0))
            stream.write(struct.pack("<H", len(rsid)))
            stream.write(rsid)
            stream.write(struct.pack("<H", 1))
            stream.write(b"1")
            stream.write(struct.pack("<I H", 1000 + marker_index, 2))
            for allele in (b"A", b"G"):
                stream.write(struct.pack("<I", len(allele)))
                stream.write(allele)
            probabilities = bytearray()
            ploidy = bytearray()
            for probabilities_pair in marker:
                if probabilities_pair is None:
                    ploidy.append(0x80 | 2)
                    probabilities.extend((0, 0))
                else:
                    first, second = probabilities_pair
                    assert 0 <= first <= 255 and 0 <= second <= 255 and first + second <= 255
                    ploidy.append(2)
                    probabilities.extend((first, second))
            payload = struct.pack("<I H B B", sample_count, 2, 2, 2)
            payload += ploidy + b"\x00\x08" + probabilities
            compressed = zlib.compress(payload)
            stream.write(struct.pack("<II", len(compressed) + 4, len(payload)))
            stream.write(compressed)
            variants.append(
                (
                    "1",
                    1000 + marker_index,
                    rsid.decode(),
                    "A",
                    "G",
                    variant_start,
                    stream.tell() - variant_start,
                    2,
                )
            )
    with prefix.with_suffix(".sample").open("w", encoding="utf-8") as stream:
        stream.write("ID_1 ID_2 missing sex\n0 0 0 D\n")
        for sample in range(sample_count):
            stream.write(f"F1 I{sample} 0 0\n")
    index_path = Path(f"{bgen_path}.bgi")
    if index_path.exists():
        index_path.unlink()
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
        connection.executemany("INSERT INTO Variant VALUES (?, ?, ?, ?, ?, ?, ?, ?)", variants)
    connection.close()


def bgen_arguments(prefix):
    prefix = Path(prefix)
    return ["--bgen", prefix.with_suffix(".bgen"), "--sample", prefix.with_suffix(".sample")]


def hard_call_cutoff(hard_call_thresh):
    return math.ceil(255 * hard_call_thresh)


def expected_hardcalls(dosage_call, hard_call_thresh=0.9):
    expected = []
    cutoff = hard_call_cutoff(hard_call_thresh)
    for marker in SOFT_MARKERS:
        calls = []
        for pair in marker:
            if pair is None:
                calls.append(None)
                continue
            first, second = pair
            third = 255 - first - second
            if dosage_call:
                dosage = 2 * first + second
                calls.append(2 if dosage > 382 else 0 if dosage < 128 else 1)
            elif first >= cutoff:
                calls.append(2)
            elif second >= cutoff:
                calls.append(1)
            elif third >= cutoff:
                calls.append(0)
            else:
                calls.append(None)
        expected.append(calls)
    return expected


def assert_cutoff_unambiguous(hard_call_thresh):
    cutoff = hard_call_cutoff(hard_call_thresh)
    for marker in SOFT_MARKERS:
        for pair in marker:
            if pair is None:
                continue
            first, second = pair
            probabilities = (first, second, 255 - first - second)
            assert cutoff not in probabilities, (hard_call_thresh, pair)
            assert sum(value >= cutoff for value in probabilities) <= 1, (hard_call_thresh, pair)


def expected_bed(markers):
    sample_count = len(markers[0])
    codes = {2: 0, None: 1, 1: 2, 0: 3}
    result = bytearray(b"\x6c\x1b\x01")
    for marker in markers:
        for offset in range(0, sample_count, 4):
            value = 0
            for within_byte, genotype in enumerate(marker[offset : offset + 4]):
                value |= codes[genotype] << (2 * within_byte)
            result.append(value)
    return bytes(result)


def run_make_bed(gcta, work, dosage_call, threads, hard_call_thresh=None):
    prefix = work / "input" / "soft"
    write_probability_bgen(prefix, SOFT_MARKERS)
    name = "dosage_call" if dosage_call else "hardcall"
    arguments = ["data", "make-bed", *bgen_arguments(prefix)]
    if hard_call_thresh is not None:
        assert not dosage_call, "--dosage-call takes precedence over --hard-call-thresh"
        name = f"{name}_cutoff_{hard_call_cutoff(hard_call_thresh)}"
        arguments.extend(["--hard-call-thresh", hard_call_thresh])
    if dosage_call:
        arguments.append("--dosage-call")
    output = run_gcta(gcta, work, name, arguments, threads=threads)
    threshold = 0.9 if hard_call_thresh is None else hard_call_thresh
    markers = expected_hardcalls(dosage_call, threshold)
    assert output.with_suffix(".bed").read_bytes() == expected_bed(markers)
    assert output.with_suffix(".bim").read_text(encoding="utf-8") == "".join(
        f"1\trs{index}\t0\t{1000 + index}\tA\tG\n" for index in range(len(markers))
    )
    assert output.with_suffix(".fam").read_text(encoding="utf-8") == "".join(
        f"F1\tI{index}\t0\t0\t0\tnan\n" for index in range(len(markers[0]))
    )
    return output


def check_make_bed(gcta, work):
    outputs = {}
    for threads in (1, 4):
        for dosage_call in (False, True):
            outputs[threads, dosage_call] = run_make_bed(gcta, work / f"threads_{threads}", dosage_call, threads)
        outputs[threads, "threshold"] = run_make_bed(
            gcta,
            work / f"threads_{threads}",
            False,
            threads,
            hard_call_thresh=ALT_HARD_CALL_THRESHOLD,
        )
    for dosage_call in (False, True):
        for suffix in ("bed", "bim", "fam"):
            assert (
                outputs[1, dosage_call].with_suffix(f".{suffix}").read_bytes()
                == outputs[4, dosage_call].with_suffix(f".{suffix}").read_bytes()
            )
    for suffix in ("bed", "bim", "fam"):
        assert (
            outputs[1, "threshold"].with_suffix(f".{suffix}").read_bytes()
            == outputs[4, "threshold"].with_suffix(f".{suffix}").read_bytes()
        )
    assert_cutoff_unambiguous(ALT_HARD_CALL_THRESHOLD)
    default_calls = expected_hardcalls(False)
    threshold_calls = expected_hardcalls(False, ALT_HARD_CALL_THRESHOLD)
    changed = [
        (marker_index, sample, before, after)
        for marker_index, (default_marker, threshold_marker) in enumerate(
            zip(default_calls, threshold_calls, strict=False)
        )
        for sample, (before, after) in enumerate(zip(default_marker, threshold_marker, strict=False))
        if before != after
    ]
    assert changed == [
        (1, 4, None, 1),
        (2, 0, None, 2),
        (2, 1, None, 2),
        (2, 2, None, 1),
    ], f"unexpected hard-call changes at {ALT_HARD_CALL_THRESHOLD}: {changed}"
    assert (
        outputs[1, "threshold"].with_suffix(".bed").read_bytes() != outputs[1, False].with_suffix(".bed").read_bytes()
    )
    assert any(
        hardcall is None and dosage is not None
        for hardcall_marker, dosage_marker in zip(expected_hardcalls(False), expected_hardcalls(True), strict=False)
        for hardcall, dosage in zip(hardcall_marker, dosage_marker, strict=False)
    )


def pair_sums(transformed, markers):
    sample_count = len(markers[0])
    values = []
    counts = []
    for row in range(sample_count):
        for column in range(row + 1):
            total = 0.0
            count = 0
            for marker_index, values_by_sample in transformed:
                if markers[marker_index][row] is None or markers[marker_index][column] is None:
                    continue
                total += values_by_sample[row] * values_by_sample[column]
                count += 1
            values.append(total / count if count else 0.0)
            counts.append(float(count))
    return values, counts


def expected_dominance_grm():
    transformed = []
    for marker_index, marker in enumerate(P3_MARKERS):
        observed = [value for value in marker if value is not None]
        mean = sum(observed) / len(observed)
        sample_variance = sum((value - mean) ** 2 for value in observed) / (len(observed) - 1)
        if sample_variance < 1e-50:
            continue
        center = 0.5 * mean * mean
        if marker_index in P3_REVERSED:
            dominance_values = {0: 2.0 * mean - 2.0, 1: mean, 2: 0.0}
        else:
            dominance_values = {0: 0.0, 1: mean, 2: 2.0 * mean - 2.0}
        values = [0.0 if value is None else (dominance_values[value] - center) / sample_variance for value in marker]
        transformed.append((marker_index, values))
    return pair_sums(transformed, P3_MARKERS)


def run_dominance(gcta, work, threads):
    prefix = work / "input" / "dominance"
    write_bgen(prefix, P3_MARKERS)
    references = work / "input" / "references.txt"
    references.write_text(
        "".join(f"rs{index} {'G' if index in P3_REVERSED else 'A'}\n" for index in range(len(P3_MARKERS))),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "grm",
        ["grm", "build", *bgen_arguments(prefix), "--update-ref-allele", references, "--dominance"],
        threads=threads,
    )
    expected, counts = expected_dominance_grm()
    assert_floats_close(read_floats(Path(f"{output}.d.grm.bin")), expected, output)
    assert read_floats(Path(f"{output}.d.grm.N.bin")) == counts
    assert Path(f"{output}.d.grm.id").read_text(encoding="utf-8") == "".join(
        f"F1\tI{index}\n" for index in range(len(P3_MARKERS[0]))
    )
    return output


def check_dominance(gcta, work):
    single = run_dominance(gcta, work / "single", 1)
    multi = run_dominance(gcta, work / "multi", 4)
    assert_floats_close(read_floats(Path(f"{single}.d.grm.bin")), read_floats(Path(f"{multi}.d.grm.bin")), multi)
    assert Path(f"{single}.d.grm.N.bin").read_bytes() == Path(f"{multi}.d.grm.N.bin").read_bytes()
    assert Path(f"{single}.d.grm.id").read_bytes() == Path(f"{multi}.d.grm.id").read_bytes()


def expected_additive_grm(markers, supplied=None, x_sexes=None):
    transformed = []
    selected = range(len(markers)) if supplied is None else sorted(supplied)
    for marker_index in selected:
        marker = markers[marker_index]
        observed = [value for value in marker if value is not None]
        valid_n = len(observed)
        if supplied is not None:
            frequency = supplied[marker_index]
            mean = 2.0 * frequency
            variance = 2.0 * frequency * (1.0 - frequency)
        elif x_sexes is None:
            mean = sum(observed) / valid_n
            variance = sum((value - mean) ** 2 for value in observed) / (valid_n - 1)
        else:
            adjusted = [
                value / 2.0 if sex == 1 else value
                for value, sex in zip(marker, x_sexes, strict=False)
                if value is not None
            ]
            mean = sum(adjusted) / valid_n
            variance = sum((value - mean) ** 2 for value in adjusted) / (valid_n - 1)
        if variance < 1e-50:
            continue
        scale = 1.0 / math.sqrt(variance)
        values = []
        for sample, value in enumerate(marker):
            if value is None:
                item = 0.0
            else:
                item = (value - mean) * scale
                if supplied is None and x_sexes is not None and x_sexes[sample] == 1:
                    item *= math.sqrt(0.5)
            values.append(item)
        transformed.append((marker_index, values))
    return pair_sums(transformed, markers)


def x_statistics(marker, sexes):
    valid = [(value, sex) for value, sex in zip(marker, sexes, strict=False) if value is not None]
    valid_n = len(valid)
    male_n = sum(sex == 1 for _, sex in valid)
    dosage = sum(value for value, _ in valid)
    male_hom_alt = sum(value == 2 and sex == 1 for value, sex in valid)
    male_het = sum(value == 1 and sex == 1 for value, sex in valid)
    valid_alleles = 2 * valid_n - male_n
    frequency = (dosage - male_hom_alt - 0.5 * male_het) / valid_alleles
    return frequency, valid_alleles, dosage / valid_n


def frequency_rows(markers, sexes=None):
    rows = []
    for marker_index, marker in enumerate(markers):
        observed = [value for value in marker if value is not None]
        if sexes is None:
            frequency = sum(observed) / (2 * len(observed))
            valid_alleles = 2 * len(observed)
        else:
            frequency, valid_alleles, _ = x_statistics(marker, sexes)
        rows.append((marker_index, frequency, valid_alleles, 1.0))
    return rows


def recode_rows(markers, mode, sexes=None, male_weight=1.0):
    assert mode in ("std", "nomiss", "raw")
    if mode == "raw":
        assert sexes is not None
    rows = []
    for marker_index, marker in enumerate(markers):
        observed = [value for value in marker if value is not None]
        valid_n = len(observed)
        if sexes is None:
            frequency = sum(observed) / (2 * valid_n)
            valid_alleles = 2 * valid_n
        else:
            frequency, valid_alleles, _ = x_statistics(marker, sexes)
        if mode == "raw":
            values = [
                None if value is None else value * (male_weight if sex == 1 else 1.0)
                for value, sex in zip(marker, sexes, strict=False)
            ]
            adjusted = [value for value in values if value is not None]
            mean = sum(adjusted) / valid_n
            sample_variance = sum((value - mean) ** 2 for value in adjusted) / (valid_n - 1)
        else:
            mean = sum(observed) / valid_n
            sample_variance = sum((value - mean) ** 2 for value in observed) / (valid_n - 1)
        if sample_variance < 1e-50:
            continue
        if mode == "std":
            values = [0.0 if value is None else (value - mean) / math.sqrt(sample_variance) for value in marker]
        elif mode == "nomiss":
            values = [mean if value is None else float(value) for value in marker]
        rows.append((marker_index, frequency, valid_alleles, 1.0, values))
    return rows


def assert_frequency(path, rows, chromosome=1, bgen=True):
    actual = read_table(path)
    expected_header = ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
    if bgen:
        expected_header.append("INFO")
    assert actual[0] == expected_header
    assert len(actual) == len(rows) + 1
    for fields, (marker_index, frequency, valid_alleles, info) in zip(actual[1:], rows, strict=False):
        assert fields[:5] == [str(chromosome), f"rs{marker_index}", str(1000 + marker_index), "A", "G"]
        assert_close(fields[5], frequency, f"{path}:{marker_index}:AF")
        assert fields[6] == str(valid_alleles)
        if bgen:
            assert_close(fields[7], info, f"{path}:{marker_index}:INFO")


def assert_xmat(path, rows, sample_count, chromosome=1):
    lines = [line.split("\t") for line in Path(path).read_text(encoding="utf-8").splitlines()]
    assert lines[0] == [
        "CHR",
        "SNP",
        "POS",
        "A1",
        "A2",
        "AF",
        "NCHROBS",
        "INFO",
        *[f"F1|I{index}" for index in range(sample_count)],
    ]
    assert len(lines) == len(rows) + 1
    for fields, row in zip(lines[1:], rows, strict=False):
        marker_index, frequency, valid_alleles, info, expected = row
        assert fields[:5] == [str(chromosome), f"rs{marker_index}", str(1000 + marker_index), "A", "G"]
        assert_close(fields[5], frequency, f"{path}:{marker_index}:AF")
        assert fields[6] == str(valid_alleles)
        assert_close(fields[7], info, f"{path}:{marker_index}:INFO")
        assert len(fields[8:]) == len(expected)
        for sample, (actual, reference) in enumerate(zip(fields[8:], expected, strict=False)):
            if reference is None:
                assert actual == "NA", f"{path}:{marker_index}:I{sample}: {actual} != NA"
            else:
                assert_close(actual, reference, f"{path}:{marker_index}:I{sample}")


def assert_additive_grm(output, expected, counts, sample_count, dominance=False):
    suffix = ".d.grm" if dominance else ".grm"
    assert_floats_close(read_floats(Path(f"{output}{suffix}.bin")), expected, output)
    assert read_floats(Path(f"{output}{suffix}.N.bin")) == counts
    assert Path(f"{output}{suffix}.id").read_text(encoding="utf-8") == "".join(
        f"F1\tI{index}\n" for index in range(sample_count)
    )


def write_update_frequency(work, format_name):
    prefix = work / "input" / "source"
    if format_name == "bed":
        write_plink(prefix, P4_MARKERS)
        arguments = ["--bfile", prefix]
    elif format_name == "bgen":
        write_bgen(prefix, P4_MARKERS)
        arguments = bgen_arguments(prefix)
    else:
        assert format_name == "pgen"
        write_pgen(prefix, P4_MARKERS)
        arguments = ["--pfile", prefix]
    frequencies = work / "input" / "frequencies.txt"
    frequencies.write_text(
        "".join(f"rs{index} {allele} {frequency}\n" for index, (allele, frequency) in enumerate(P4_SUPPLIED)),
        encoding="utf-8",
    )
    return arguments, frequencies


def run_update_frequency(gcta, work, format_name, threads):
    arguments, frequencies = write_update_frequency(work, format_name)
    common = [*arguments, "--update-freq", frequencies, "--maf", "0.2", "--max-maf", "0.45"]
    frequency = run_gcta(gcta, work, "freq", ["data", "freq", *common], threads=threads)
    selected_rows = [row for row in frequency_rows(P4_MARKERS) if row[0] in P4_SELECTED]
    selected_rows = [
        (marker_index, P4_SELECTED[marker_index], valid_alleles, info)
        for marker_index, _, valid_alleles, info in selected_rows
    ]
    assert_frequency(frequency.with_suffix(".frq"), selected_rows, bgen=format_name == "bgen")
    # The bare --make-grm is the v2 full-sample builder: the PLINK source
    # keeps that route through --part 1 1 (artifacts suffixed .part_1_1),
    # while the BGEN/PGEN sources select the same builder automatically and
    # write unsuffixed artifacts.
    if format_name == "bed":
        grm = run_gcta(gcta, work, "grm", ["grm", "build", *common, "--part", 1, 1], threads=threads)
        grm_prefix = f"{grm}.part_1_1"
    else:
        grm = run_gcta(gcta, work, "grm", ["grm", "build", *common], threads=threads)
        grm_prefix = str(grm)
    expected, counts = expected_additive_grm(P4_MARKERS, supplied=P4_SELECTED)
    assert_additive_grm(grm_prefix, expected, counts, len(P4_MARKERS[0]))
    return frequency.with_suffix(".frq"), grm_prefix


def check_update_frequency(gcta, work):
    outputs = {}
    for format_name in ("bed", "bgen", "pgen"):
        for threads in (1, 4):
            outputs[format_name, threads] = run_update_frequency(
                gcta, work / format_name / f"threads_{threads}", format_name, threads
            )
        single, multi = outputs[format_name, 1], outputs[format_name, 4]
        assert single[0].read_bytes() == multi[0].read_bytes()
        assert Path(f"{single[1]}.grm.N.bin").read_bytes() == Path(f"{multi[1]}.grm.N.bin").read_bytes()
        assert_floats_close(
            read_floats(Path(f"{single[1]}.grm.bin")), read_floats(Path(f"{multi[1]}.grm.bin")), multi[1]
        )
    reference = read_floats(Path(f"{outputs['bed', 1][1]}.grm.bin"))
    for format_name in ("bgen", "pgen"):
        assert_floats_close(
            read_floats(Path(f"{outputs[format_name, 1][1]}.grm.bin")), reference, outputs[format_name, 1][1]
        )


def run_compression(gcta, work, compression, threads):
    prefix = work / "input" / compression
    write_bgen(prefix, RECODE_MARKERS, compression=compression)
    common = bgen_arguments(prefix)
    frequency = run_gcta(gcta, work, "freq", ["data", "freq", *common], threads=threads)
    assert_frequency(frequency.with_suffix(".frq"), frequency_rows(RECODE_MARKERS))
    recode = run_gcta(gcta, work, "recode", ["data", "recode-transposed", *common, "--method", "std"], threads=threads)
    assert_xmat(recode.with_suffix(".xmat"), recode_rows(RECODE_MARKERS, "std"), len(RECODE_MARKERS[0]))
    grm = run_gcta(gcta, work, "grm", ["grm", "build", *common], threads=threads)
    expected, counts = expected_additive_grm(RECODE_MARKERS)
    assert_additive_grm(grm, expected, counts, len(RECODE_MARKERS[0]))
    return frequency.with_suffix(".frq"), recode.with_suffix(".xmat"), grm


def check_compression(gcta, work):
    compressions = ["none", "zlib"]
    if ctypes.util.find_library("zstd"):
        compressions.append("zstd")
    else:
        print("SKIP: zstd compression variant (libzstd is unavailable)")
    outputs = {}
    for compression in compressions:
        for threads in (1, 4):
            outputs[compression, threads] = run_compression(
                gcta, work / compression / f"threads_{threads}", compression, threads
            )
        single, multi = outputs[compression, 1], outputs[compression, 4]
        assert single[0].read_bytes() == multi[0].read_bytes()
        assert single[1].read_bytes() == multi[1].read_bytes()
        assert_floats_close(
            read_floats(Path(f"{single[2]}.grm.bin")), read_floats(Path(f"{multi[2]}.grm.bin")), multi[2]
        )
        assert Path(f"{single[2]}.grm.N.bin").read_bytes() == Path(f"{multi[2]}.grm.N.bin").read_bytes()
    reference = outputs["none", 1]
    for compression in compressions[1:]:
        observed = outputs[compression, 1]
        assert observed[0].read_bytes() == reference[0].read_bytes()
        assert observed[1].read_bytes() == reference[1].read_bytes()
        assert_floats_close(
            read_floats(Path(f"{observed[2]}.grm.bin")), read_floats(Path(f"{reference[2]}.grm.bin")), observed[2]
        )
        assert Path(f"{observed[2]}.grm.N.bin").read_bytes() == Path(f"{reference[2]}.grm.N.bin").read_bytes()


def run_recodet(gcta, work, threads):
    prefix = work / "input" / "source"
    write_bgen(prefix, RECODE_MARKERS)
    common = bgen_arguments(prefix)
    standard = run_gcta(gcta, work, "std", ["data", "recode-transposed", *common, "--method", "std"], threads=threads)
    assert_xmat(standard.with_suffix(".xmat"), recode_rows(RECODE_MARKERS, "std"), len(RECODE_MARKERS[0]))
    nomiss = run_gcta(gcta, work, "nomiss", ["data", "recode-transposed", *common], threads=threads)
    assert_xmat(nomiss.with_suffix(".xmat"), recode_rows(RECODE_MARKERS, "nomiss"), len(RECODE_MARKERS[0]))
    explicit = run_gcta(
        gcta, work, "explicit", ["data", "recode-transposed", *common, "--method", "nomiss"], threads=threads
    )
    assert explicit.with_suffix(".xmat").read_bytes() == nomiss.with_suffix(".xmat").read_bytes()
    return standard.with_suffix(".xmat"), nomiss.with_suffix(".xmat")


def check_recodet(gcta, work):
    single = run_recodet(gcta, work / "single", 1)
    multi = run_recodet(gcta, work / "multi", 4)
    for first, second in zip(single, multi, strict=False):
        assert first.read_bytes() == second.read_bytes()


def write_x_fixture(work):
    prefix = work / "input" / "x"
    write_bgen(prefix, X_MARKERS, chromosomes=[23] * len(X_MARKERS))
    prefix.with_suffix(".sample").write_text(
        "ID_1 ID_2 missing sex\n0 0 0 D\n" + "".join(f"F1 I{index} 0 {sex}\n" for index, sex in enumerate(X_SEXES)),
        encoding="utf-8",
    )
    return prefix


def run_chrx(gcta, work, threads):
    prefix = write_x_fixture(work)
    common = bgen_arguments(prefix)
    frequency_x = run_gcta(gcta, work, "freqx", ["data", "freq-x", *common], threads=threads)
    expected_frequency = frequency_rows(X_MARKERS, X_SEXES)
    assert_frequency(frequency_x.with_suffix(".frq"), expected_frequency, chromosome=23)
    frequency = run_gcta(gcta, work, "freq", ["data", "freq", *common], threads=threads)
    assert_frequency(frequency.with_suffix(".frq"), expected_frequency, chromosome=23)
    assert frequency.with_suffix(".frq").read_bytes() == frequency_x.with_suffix(".frq").read_bytes()
    recode = run_gcta(gcta, work, "recode", ["data", "recode-transposed", *common, "--method", "std"], threads=threads)
    assert_xmat(recode.with_suffix(".xmat"), recode_rows(X_MARKERS, "std", X_SEXES), len(X_SEXES), chromosome=23)
    raw = run_gcta(gcta, work, "recode_raw", ["data", "recode-transposed", *common, "--method", "raw"], threads=threads)
    assert_xmat(raw.with_suffix(".xmat"), recode_rows(X_MARKERS, "raw", X_SEXES), len(X_SEXES), chromosome=23)
    dc0 = run_gcta(
        gcta,
        work,
        "recode_raw_dc0",
        ["data", "recode-transposed", *common, "--method", "raw", "--dc", "0"],
        threads=threads,
    )
    assert_xmat(
        dc0.with_suffix(".xmat"),
        recode_rows(X_MARKERS, "raw", X_SEXES, male_weight=0.5),
        len(X_SEXES),
        chromosome=23,
    )
    grm = run_gcta(gcta, work, "grm", ["grm", "build", *common, "--xchr"], threads=threads)
    expected, counts = expected_additive_grm(X_MARKERS, x_sexes=X_SEXES)
    assert_additive_grm(grm, expected, counts, len(X_SEXES))
    return (
        frequency_x.with_suffix(".frq"),
        recode.with_suffix(".xmat"),
        raw.with_suffix(".xmat"),
        dc0.with_suffix(".xmat"),
        grm,
    )


def check_chrx(gcta, work):
    single = run_chrx(gcta, work / "single", 1)
    multi = run_chrx(gcta, work / "multi", 4)
    for first, second in zip(single[:4], multi[:4], strict=False):
        assert first.read_bytes() == second.read_bytes(), f"{first} differs between thread counts"
    assert_floats_close(read_floats(Path(f"{single[4]}.grm.bin")), read_floats(Path(f"{multi[4]}.grm.bin")), multi[4])
    assert Path(f"{single[4]}.grm.N.bin").read_bytes() == Path(f"{multi[4]}.grm.N.bin").read_bytes()
    assert Path(f"{single[4]}.grm.id").read_bytes() == Path(f"{multi[4]}.grm.id").read_bytes()


def main():
    parser = argparse.ArgumentParser(description="GCTA live BGEN coverage regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    runners = {
        "p2_make_bed": check_make_bed,
        "p3_dominance": check_dominance,
        "p4_update_freq": check_update_frequency,
        "p5_compression": check_compression,
        "p6_recodet": check_recodet,
        "p13_chrx": check_chrx,
    }
    runners[args.scenario](Path(args.gcta).resolve(), work)
    print(f"Passed BGEN coverage scenario: {args.scenario}")


if __name__ == "__main__":
    main()
