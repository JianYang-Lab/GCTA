#!/usr/bin/env python3

import argparse
import gzip
import math
import os
import random
import re
import shutil
import struct
import subprocess
from pathlib import Path
from statistics import median

from gcta_runner import (
    assert_floats_close,
    assert_grm_equal,
    assert_tables_close,
    read_floats,
    read_table,
    run_gcta,
)
from plink import synthetic_markers, write_plink
from synthetic import family_markers, write_family_phenotypes
from test_dosage import write_fixture as write_dosage_fixture
from test_errors import expect_error
from test_grm_x import MARKERS as X_MARKERS
from test_grm_x import SEXES as X_SEXES
from test_grm_x import expected_grm as expected_special_grm
from test_ld_legacy import MARKERS as LD_MARKERS
from test_legacy import expected_legacy_grm
from test_raw import GENOTYPES as RAW_GENOTYPES
from test_raw import make_fixture as make_raw_fixture
from test_v2_flags import write_manual_grm

SCENARIOS = (
    "raw-files",
    "hapmap-genet-dst",
    "paa",
    "ibc",
    "make-grm-formats",
    "make-grm-d-formats",
    "make-grm-xchr-formats",
    "make-grm-inbred-formats",
    "recode",
    "ld",
    "ld-file",
    "ld-score-multi",
    "ld-score-region",
    "ld-max-rsq",
    "blup-snp",
    "cojo-select",
    "cojo-cond",
    "cojo-sblup",
    "fastbat-set",
    "fastbat-seg",
    "mbat-set",
    "gwas-adj-pc",
    "pc-loading",
    "project-loading",
    "hereg-bivar",
    "reml-variants",
    "grm-manipulate",
    "grm-merge",
    "grm-conversion",
    "grm-align",
    "make-bk",
    "grm-pca",
)


def path_with(prefix, suffix):
    return Path(f"{prefix}{suffix}")


def gzip_table(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return [line.split() for line in stream.read().splitlines()]


def assert_gzip_tables_close(actual, expected):
    actual_rows = gzip_table(actual)
    expected_rows = gzip_table(expected)
    assert len(actual_rows) == len(expected_rows)
    for row_index, (actual_row, expected_row) in enumerate(zip(actual_rows, expected_rows, strict=False)):
        assert len(actual_row) == len(expected_row), (actual, row_index)
        for column_index, (observed, reference) in enumerate(zip(actual_row, expected_row, strict=False)):
            if observed == reference:
                continue
            try:
                observed_number = float(observed)
                reference_number = float(reference)
            except ValueError as error:
                raise AssertionError(
                    f"Text mismatch at {actual}:{row_index + 1}:{column_index + 1}: {observed} != {reference}"
                ) from error
            assert math.isclose(observed_number, reference_number, rel_tol=3e-5, abs_tol=2e-6), (
                f"Value mismatch at {actual}:{row_index + 1}:{column_index + 1}: {observed} != {reference}"
            )


def run_legacy(gcta, work, name, arguments, threads, terminal_log):
    output = run_gcta(gcta, work, name, arguments, threads=threads, timeout=120)
    log = output.with_suffix(".log").read_text(encoding="utf-8")
    assert terminal_log in log, f"Legacy terminal path not reached for {name}: {terminal_log}\n{log}"
    assert "Accepted options:" in log
    return output


def assert_close(observed, expected, context="", rel_tol=3e-5, abs_tol=2e-6):
    assert math.isfinite(observed), f"Non-finite value for {context}: {observed}"
    assert math.isclose(observed, expected, rel_tol=rel_tol, abs_tol=abs_tol), (
        f"Value mismatch for {context}: {observed} != {expected}"
    )


def make_basic_fixture(work, sample_count=8, marker_count=12):
    markers = synthetic_markers(sample_count, marker_count)
    markers[1][0] = None
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, markers)
    return prefix, markers


def make_polymorphic_fixture(work):
    rng = random.Random(4401)
    sample_count = 8
    markers = []
    for _ in range(10):
        while True:
            marker = [rng.randrange(3) for _ in range(sample_count)]
            if len(set(marker)) == 3:
                break
        markers.append(marker)
    markers[1][0] = None
    prefix = Path(work) / "input" / "polymorphic"
    write_plink(prefix, markers)
    return prefix, markers


def compare_suffixes(single, multi, suffixes):
    for suffix in suffixes:
        assert_tables_close(path_with(single, suffix), path_with(multi, suffix))


def scenario_raw_files(gcta, work):
    expected_by_version = {}
    for version in ("modern", "old"):
        outputs = []
        for threads in (1, 4):
            case = Path(work) / version / f"threads_{threads}"
            file_list, summary = make_raw_fixture(case, version)
            output = run_legacy(
                gcta,
                case,
                "raw",
                ["--raw-files", file_list, "--raw-summary", summary, "--gencall", 0.8],
                threads,
                "Reading the raw genotype files and saving the genotype data in PLINK PED format",
            )
            expected = []
            for sample, markers in enumerate(RAW_GENOTYPES):
                fid = f"I{sample}" if version == "old" else f"F{sample}"
                alleles = []
                for a1, a2, gencall in markers:
                    alleles.extend(("0", "0") if gencall < 0.8 else (a1, a2))
                expected.append(f"{fid} I{sample} -9 -9 -9 -9 " + " ".join(alleles) + " \n")
            expected_by_version[version] = "".join(expected)
            assert output.with_suffix(".ped").read_text(encoding="utf-8") == expected_by_version[version]
            assert output.with_suffix(".map").read_text(encoding="utf-8") == (
                "1\trs0\t0\t1000\n1\trs1\t0\t2000\n1\trs2\t0\t3000\n"
            )
            outputs.append(output)
        for suffix in (".ped", ".map"):
            assert path_with(outputs[0], suffix).read_bytes() == path_with(outputs[1], suffix).read_bytes()

    bfile = Path(work) / "input" / "precedence"
    write_plink(bfile, synthetic_markers(2, 4))
    for threads in (1, 4):
        case = Path(work) / "precedence" / f"threads_{threads}"
        file_list, summary = make_raw_fixture(case, "modern")
        output = run_legacy(
            gcta,
            case,
            "raw",
            ["--raw-files", file_list, "--raw-summary", summary, "--gencall", 0.8, "--bfile", bfile, "--make-bed"],
            threads,
            "Reading the raw genotype files and saving the genotype data in PLINK PED format",
        )
        assert output.with_suffix(".ped").read_text(encoding="utf-8") == expected_by_version["modern"]
        assert output.with_suffix(".map").read_text(encoding="utf-8") == (
            "1\trs0\t0\t1000\n1\trs1\t0\t2000\n1\trs2\t0\t3000\n"
        )
        log = path_with(output, ".log").read_text(encoding="utf-8")
        assert "Reading PLINK FAM file" not in log
        for suffix in (".bed", ".bim", ".fam"):
            assert not path_with(output, suffix).exists(), f"Raw conversion did not take precedence for {suffix}"


def scenario_hapmap(gcta, work):
    prefix, markers = make_basic_fixture(work)
    map_prefix = Path(work) / "input" / "genetic_map_"
    for chromosome in range(1, 23):
        Path(f"{map_prefix}{chromosome}_CEU_b36.txt").write_text(
            "Position Rate(cM/Mb) Map(cM)\n0 1 0\n1000000 1 1000\n", encoding="utf-8"
        )
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "distance",
            ["--bfile", prefix, "--hapmap-genet-dst", map_prefix],
            threads,
            "Genetic distances have been created",
        )
        rows = read_table(path_with(output, ".genetdst"))
        assert len(rows) == len(markers)
        for index, row in enumerate(rows):
            assert row[:2] == ["1", f"rs{index}"]
            assert_close(float(row[2]), 0.0 if index == 0 else 1e-6, f"genetic distance {index}")
            assert row[3:] == [str(1000 + index), "A", "G"]
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".genetdst",))

    rich_prefix = Path(work) / "input" / "rich"
    Path(f"{rich_prefix}.bim").write_text(
        "1 rsStart 9.5 50 a g\n"
        "1 rsMid 0 150 c t\n"
        "1 rsMid 0 400 a c\n"
        "1 rsTail 0 1200 g a\n"
        "2 rsChrom2 0 25 t g\n"
        "2 rsNext2 0 75 a t\n",
        encoding="utf-8",
    )
    # The option registry requires these files; the HapMap route must not read them.
    Path(f"{rich_prefix}.fam").write_text("placeholder\n", encoding="utf-8")
    Path(f"{rich_prefix}.bed").write_bytes(b"placeholder\n")
    rich_map = Path(work) / "input" / "rich_map_"
    Path(f"{rich_map}1_CEU_b36.txt").write_text(
        "Position Rate(cM/Mb) Map(cM)\n0 2 0\n100 3 0.1\n300 5 0.2\n1000 7 0.3\n",
        encoding="utf-8",
    )
    Path(f"{rich_map}2_CEU_b36.txt").write_text("Position Rate(cM/Mb) Map(cM)\n0 10 0\n1000 20 1\n", encoding="utf-8")
    expected_genetdst = (
        "1\trsStart\t0\t50\tA\tG\n"
        "1\trsMid\t0.00025\t150\tC\tT\n"
        "1\trsMid_3\t0.00095\t400\tA\tC\n"
        "1\trsTail\t0.0008\t1200\tG\tA\n"
        "2\trsChrom2\t0\t25\tT\tG\n"
        "2\trsNext2\t0.0005\t75\tA\tT\n"
    ).encode("utf-8")
    rich_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "rich" / f"threads_{threads}",
            "distance",
            [
                "--bfile",
                rich_prefix,
                "--hapmap-genet-dst",
                rich_map,
                "--autosome-num",
                "2",
            ],
            threads,
            "Genetic distances have been created",
        )
        assert path_with(output, ".genetdst").read_bytes() == expected_genetdst
        log = path_with(output, ".log").read_text(encoding="utf-8")
        order = [
            log.index("Reading PLINK BIM file"),
            log.index("6 SNPs to be included"),
            log.index('Warning: Duplicated SNP ID "rsMid"'),
            log.index("Genetic distances have been created"),
        ]
        assert order == sorted(order)
        assert 'has been changed to "rsMid_3"' in log
        assert "Reading PLINK FAM file" not in log
        assert "Reading PLINK BED file" not in log
        rich_outputs.append(output)
    assert path_with(rich_outputs[0], ".genetdst").read_bytes() == path_with(rich_outputs[1], ".genetdst").read_bytes()

    terminal = run_legacy(
        gcta,
        Path(work) / "rich" / "terminal",
        "distance",
        [
            "--bfile",
            rich_prefix,
            "--hapmap-genet-dst",
            rich_map,
            "--autosome-num",
            "2",
            "--make-bed",
            # --freq and --make-bed are both v2 mains and are rejected before legacy
            # dispatch, so use the legacy frequency flag for the reachable path.
            "--freq-v1",
            "--extract-snp",
            "rsStart",
        ],
        1,
        "Genetic distances have been created",
    )
    assert path_with(terminal, ".genetdst").read_bytes() == expected_genetdst
    for suffix in (".bed", ".bim", ".fam", ".frq", ".nosex"):
        assert not path_with(terminal, suffix).exists(), f"terminal interaction produced {suffix}"

    error_dir = Path(work) / "errors" / "terminal_make_bed_freq"
    expect_error(
        gcta,
        error_dir,
        "missing",
        [
            "--bfile",
            rich_prefix,
            "--hapmap-genet-dst",
            rich_map,
            "--autosome-num",
            "2",
            "--make-bed",
            "--freq",
            "--extract-snp",
            "rsStart",
            "--out",
            error_dir / "out",
        ],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert "multiple main functions are not supported currently." in console
    for suffix in (".genetdst", ".bed", ".bim", ".fam", ".frq"):
        assert not path_with(error_dir / "out", suffix).exists()

    missing_bim = Path(work) / "input" / "missing_bim"
    Path(f"{missing_bim}.fam").write_text("placeholder\n", encoding="utf-8")
    Path(f"{missing_bim}.bed").write_bytes(b"placeholder\n")
    error_dir = Path(work) / "errors" / "missing_bim"
    expect_error(
        gcta,
        error_dir,
        "missing",
        ["--bfile", missing_bim, "--hapmap-genet-dst", rich_map, "--autosome-num", "2", "--out", error_dir / "out"],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert f"--bfile {missing_bim}.bim not found" in console
    assert not path_with(error_dir / "out", ".genetdst").exists()

    partial_map = Path(work) / "input" / "partial_map_"
    Path(f"{partial_map}1_CEU_b36.txt").write_text("Position Rate(cM/Mb) Map(cM)\n0 2 0\n100 3 0.1\n", encoding="utf-8")
    error_dir = Path(work) / "errors" / "missing_chr2_map"
    expect_error(
        gcta,
        error_dir,
        "missing",
        ["--bfile", rich_prefix, "--hapmap-genet-dst", partial_map, "--autosome-num", "2", "--out", error_dir / "out"],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert "Reading PLINK BIM file" in console
    assert f"cannot open the HAPMAP genetic map file {partial_map}2_CEU_b36.txt." in console
    assert console.index("Reading PLINK BIM file") < console.index("cannot open the HAPMAP")
    assert not path_with(error_dir / "out", ".genetdst").exists()

    error_dir = Path(work) / "errors" / "no_bfile"
    expect_error(
        gcta,
        error_dir,
        "missing",
        ["--hapmap-genet-dst", rich_map, "--autosome-num", "2", "--out", error_dir / "out"],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert "no analysis has been launched by the option(s)." in console
    assert not path_with(error_dir / "out", ".genetdst").exists()

    second_prefix = Path(work) / "input" / "second"
    error_dir = Path(work) / "errors" / "bfile2_without_update_freq"
    expect_error(
        gcta,
        error_dir,
        "missing",
        [
            "--bfile",
            rich_prefix,
            "--bfile2",
            second_prefix,
            "--hapmap-genet-dst",
            rich_map,
            "--autosome-num",
            "2",
            "--out",
            error_dir / "out",
        ],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert (
        "you need to update the allele frequency by the option --update-freq because there are two datasets." in console
    )
    assert not path_with(error_dir / "out", ".genetdst").exists()

    mbfile_list = Path(work) / "input" / "mbfile.txt"
    mbfile_list.write_text("unused\n", encoding="utf-8")
    error_dir = Path(work) / "errors" / "mbfile_alone"
    expect_error(
        gcta,
        error_dir,
        "missing",
        ["--mbfile", mbfile_list, "--hapmap-genet-dst", rich_map, "--autosome-num", "2", "--out", error_dir / "out"],
    )
    console = (error_dir / "missing.console").read_text(encoding="utf-8")
    assert "cannot open the file [.bim] to read." in console
    assert "Reading PLINK BIM file" not in console
    assert not path_with(error_dir / "out", ".genetdst").exists()

    bogus_list = Path(work) / "input" / "bogus_mbfile.txt"
    bogus_list.write_text(f"{Path(work) / 'input' / 'does_not_exist'}\n", encoding="utf-8")
    output = run_legacy(
        gcta,
        Path(work) / "rich" / "bfile_mbfile",
        "distance",
        [
            "--bfile",
            rich_prefix,
            "--mbfile",
            bogus_list,
            "--hapmap-genet-dst",
            rich_map,
            "--autosome-num",
            "2",
        ],
        1,
        "Genetic distances have been created",
    )
    assert path_with(output, ".genetdst").read_bytes() == expected_genetdst
    log = path_with(output, ".log").read_text(encoding="utf-8")
    assert f"Reading PLINK BIM file from [{rich_prefix}.bim]." in log
    assert "does_not_exist" not in log


def expected_paa(markers, ancestral):
    sample_count = len(markers[0])
    expected = []
    for sample in range(sample_count):
        counts = [0.0] * 6
        nomiss = 0
        for marker, ancestor in zip(markers, ancestral, strict=False):
            observed = [value for value in marker if value is not None]
            mu = sum(observed) / len(observed)
            value = marker[sample]
            if value is None or ancestor == ".":
                continue
            nomiss += 1
            if value == 0:
                if ancestor == "A":
                    category = 2 if mu > 1.0 else 3
                else:
                    category = 0 if mu > 1.0 else 1
            elif value == 2:
                if ancestor == "A":
                    category = 1 if mu > 1.0 else 0
                else:
                    category = 3 if mu > 1.0 else 2
            else:
                if ancestor == "A":
                    category = 5 if mu > 1.0 else 4
                else:
                    category = 4 if mu > 1.0 else 5
            counts[category] += 1.0
        expected.append([float(nomiss)] + [value / nomiss for value in counts])
    return expected


def scenario_paa(gcta, work):
    prefix, markers = make_basic_fixture(work)
    ancestral = ["A" if index % 2 else "G" for index in range(len(markers))]
    ancestral_file = Path(work) / "input" / "ancestral.txt"
    ancestral_file.write_text(
        "".join(f"rs{index} {allele}\n" for index, allele in enumerate(ancestral)), encoding="utf-8"
    )
    expected = expected_paa(markers, ancestral)
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "paa",
            ["--bfile", prefix, "--paa", ancestral_file],
            threads,
            "Calculating proportion of ancestral alleles",
        )
        rows = read_table(output.with_suffix(".paa"))
        assert rows[0] == [
            "FID",
            "IID",
            "NOMISS",
            "HOM_AA_RARE",
            "HOM_AA_COMM",
            "HOM_DA_RARE",
            "HOM_DA_COMM",
            "HET_AA_RARE",
            "HET_AA_COMM",
        ]
        assert len(rows) == len(markers[0]) + 1
        for sample, (row, reference) in enumerate(zip(rows[1:], expected, strict=False)):
            assert row[:2] == ["F1", f"I{sample}"]
            for column, value in enumerate(reference):
                assert_close(float(row[column + 2]), value, f"PAA sample {sample} column {column}")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".paa",))

    keep = Path(work) / "input" / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in range(2, 8)), encoding="utf-8")
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "keep" / f"threads_{threads}",
            "paa",
            ["--bfile", prefix, "--keep", keep, "--paa", ancestral_file],
            threads,
            "Calculating proportion of ancestral alleles",
        )
        rows = read_table(output.with_suffix(".paa"))
        assert len(rows) == 7
        for sample, row in enumerate(rows[1:]):
            assert row[:2] == ["F1", f"I{sample + 2}"]
            for column, value in enumerate(expected[sample + 2]):
                assert_close(float(row[column + 2]), value, f"PAA kept sample {sample} column {column}")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".paa",))


def expected_ibc(markers, all_estimators):
    sample_count = len(markers[0])
    rows = []
    for sample in range(sample_count):
        sums = [0.0] * 11
        nomiss = 0.0
        sum_w = 0.0
        sum_h = 0.0
        for marker in markers:
            observed = [value for value in marker if value is not None]
            mu = sum(observed) / len(observed)
            allele_frequency = 0.5 * mu
            heterozygosity = 2.0 * allele_frequency * (1.0 - allele_frequency)
            h_i = 0.0 if abs(heterozygosity) < 1e-50 else 1.0 / heterozygosity
            heterozygosity_weight = heterozygosity / (1.0 - heterozygosity)
            p_q = allele_frequency / (1.0 - allele_frequency) if allele_frequency != 1.0 else math.inf
            q_p = 0.0 if abs(p_q) < 1e-50 or math.isinf(p_q) else 1.0 / p_q
            value = marker[sample]
            if value is None:
                continue
            genotype_value = float(value)
            base = (genotype_value - mu) ** 2
            f1 = base * h_i
            f2 = (heterozygosity - genotype_value * (2.0 - genotype_value)) * h_i
            f3 = (genotype_value * (genotype_value - 1.0 - mu) + mu * allele_frequency) * h_i
            sums[0] += f1
            sums[2] += f2
            sums[4] += f3
            if all_estimators:
                sums[1] += f1 * heterozygosity_weight
                sums[3] += f2 * heterozygosity_weight
                sums[5] += base
                sums[6] += genotype_value * (genotype_value - 1.0 - mu) + mu * allele_frequency
                sums[7] += heterozygosity - genotype_value * (2.0 - genotype_value)
                if genotype_value < 0.1:
                    sums[8] += p_q
                    if allele_frequency > 0.5:
                        sums[9] += 1.0
                    else:
                        sums[10] += 1.0
                elif genotype_value > 1.9:
                    sums[8] += q_p
                    if allele_frequency < 0.5:
                        sums[9] += 1.0
                    else:
                        sums[10] += 1.0
                sum_w += heterozygosity_weight
                sum_h += heterozygosity
            nomiss += 1.0
        simple = [nomiss, sums[0] / nomiss - 1.0, sums[2] / nomiss, sums[4] / nomiss]
        if not all_estimators:
            rows.append(simple)
            continue
        rows.append(
            [
                nomiss,
                sums[9] / nomiss,
                sums[10] / nomiss,
                simple[1],
                sums[1] / sum_w - 1.0,
                simple[2],
                sums[3] / sum_w,
                simple[3],
                sums[5] / sum_h - 1.0,
                sums[6] / sum_h,
                sums[7] / sum_h,
                sums[8] / nomiss,
            ]
        )
    return rows


def scenario_ibc(gcta, work):
    prefix, markers = make_basic_fixture(work)
    for option in ("--ibc", "--ibc-all"):
        all_estimators = option == "--ibc-all"
        expected = expected_ibc(markers, all_estimators)
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "ibc",
                ["--bfile", prefix, option],
                threads,
                "Calculating the inbreeding coefficients",
            )
            rows = read_table(output.with_suffix(".ibc"))
            assert len(rows) == len(markers[0]) + 1
            assert len(rows[0]) == (14 if all_estimators else 6)
            for sample, (row, reference) in enumerate(zip(rows[1:], expected, strict=False)):
                assert row[:2] == ["F1", f"I{sample}"]
                for column, value in enumerate(reference):
                    assert_close(float(row[column + 2]), value, f"IBC sample {sample} column {column}")
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".ibc",))


def assert_gz_grm(output, stem, expected_values, expected_counts):
    rows = gzip_table(path_with(output, f"{stem}.grm.gz"))
    assert len(rows) == len(expected_values)
    sample_count = len(read_table(path_with(output, f"{stem}.grm.id")))
    expected_indices = [(row, column) for row in range(sample_count) for column in range(row + 1)]
    for index, (row, value, count) in enumerate(zip(rows, expected_values, expected_counts, strict=False)):
        assert [int(row[0]) - 1, int(row[1]) - 1] == list(expected_indices[index])
        assert_close(float(row[2]), count, f"GRM count {index}")
        assert_close(float(row[3]), value, f"GRM value {index}")


def scenario_make_grm_formats(gcta, work):
    prefix, markers = make_basic_fixture(work)
    expected, counts = expected_legacy_grm(markers, 0)
    f3_expected = list(expected)
    for sample in range(len(markers[0])):
        diagonal = 0.0
        for marker in markers:
            observed = [value for value in marker if value is not None]
            mu = sum(observed) / len(observed)
            variance = mu * (1.0 - 0.5 * mu)
            if variance > 1e-50 and marker[sample] is not None:
                diagonal += (marker[sample] - mu) * (marker[sample] - 1.0) / variance
        f3_expected[sample * (sample + 1) // 2 + sample] = diagonal / len(markers)
    variants = (
        ("--make-grm-bin", expected),
        ("--make-grm-v1", expected),
        ("--make-grm-gz", expected),
        ("--make-grm-f3", f3_expected),
    )
    outputs = {}
    for option, reference in variants:
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "grm",
                ["--bfile", prefix, option],
                threads,
                "Calculating the genetic relationship matrix",
            )
            if option.endswith("gz"):
                assert_gz_grm(output, "", reference, counts)
            else:
                assert_floats_close(read_floats(output.with_suffix(".grm.bin")), reference, output)
                assert_floats_close(read_floats(output.with_suffix(".grm.N.bin")), counts, output)
            outputs[(option, threads)] = output
        if option.endswith("gz"):
            assert_gzip_tables_close(
                path_with(outputs[(option, 1)], ".grm.gz"), path_with(outputs[(option, 4)], ".grm.gz")
            )
        else:
            assert_grm_equal(outputs[(option, 1)], outputs[(option, 4)])
    assert_grm_equal(outputs[("--make-grm-bin", 1)], outputs[("--make-grm-v1", 1)])


def make_x_fixture(work, chromosome):
    prefix = Path(work) / "input" / "x"
    write_plink(prefix, X_MARKERS, chromosomes=[chromosome] * len(X_MARKERS))
    lines = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
    prefix.with_suffix(".fam").write_text(
        "".join(
            f"{line.split()[0]}\t{line.split()[1]}\t0\t0\t{sex}\t-9\n"
            for line, sex in zip(lines, X_SEXES, strict=False)
        ),
        encoding="utf-8",
    )
    return prefix


def scenario_special_grm(gcta, work, kind):
    x_mode = kind == "xchr"
    prefix = make_x_fixture(work, 23 if x_mode else 1)
    expected, counts = expected_special_grm(x_mode, not x_mode)
    if kind == "d":
        options = ("--make-grm-d-v1", "--make-grm-d-bin", "--make-grm-d-gz")
        stem = ".d"
    else:
        options = ("--make-grm-xchr-bin", "--make-grm-xchr-gz")
        stem = ""
    outputs = {}
    sex_file = None
    if x_mode:
        sex_file = Path(work) / "input" / "sex.txt"
        sex_file.write_text(
            "".join(f"F1 I{index} {2 if sex == 0 else sex}\n" for index, sex in enumerate(X_SEXES)),
            encoding="utf-8",
        )
    for option in options:
        for threads in (1, 4):
            arguments = ["--bfile", prefix, option]
            if sex_file is not None:
                arguments.extend(("--update-sex", sex_file))
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "grm",
                arguments,
                threads,
                "Calculating the dominance genetic relationship matrix"
                if kind == "d"
                else "genetic relationship matrix (GRM) for the X chromosome",
            )
            if option.endswith("gz"):
                assert_gz_grm(output, stem, expected, counts)
            else:
                assert_floats_close(read_floats(path_with(output, f"{stem}.grm.bin")), expected, output)
                assert_floats_close(read_floats(path_with(output, f"{stem}.grm.N.bin")), counts, output)
            outputs[(option, threads)] = output
        if option.endswith("gz"):
            assert_gzip_tables_close(
                path_with(outputs[(option, 1)], f"{stem}.grm.gz"),
                path_with(outputs[(option, 4)], f"{stem}.grm.gz"),
            )
        else:
            for suffix in (f"{stem}.grm.bin", f"{stem}.grm.N.bin", f"{stem}.grm.id"):
                first = path_with(outputs[(option, 1)], suffix)
                second = path_with(outputs[(option, 4)], suffix)
                if suffix.endswith(".id") or first.read_bytes() == second.read_bytes():
                    assert first.read_bytes() == second.read_bytes()
                else:
                    assert_floats_close(read_floats(first), read_floats(second), first)
    if kind == "d":
        for suffix in (".d.grm.bin", ".d.grm.N.bin", ".d.grm.id"):
            assert (
                path_with(outputs[("--make-grm-d-v1", 1)], suffix).read_bytes()
                == path_with(outputs[("--make-grm-d-bin", 1)], suffix).read_bytes()
            )


def scenario_inbred_grm(gcta, work):
    prefix, markers = make_basic_fixture(work)
    standard, counts = expected_legacy_grm(markers, 0)
    expected = [0.5 * value for value in standard]
    outputs = {}
    for option in ("--make-grm-inbred", "--make-grm-inbred-bin", "--make-grm-inbred-gz"):
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "grm",
                ["--bfile", prefix, option],
                threads,
                "Calculating the genetic relationship matrix",
            )
            if option.endswith("gz"):
                assert_gz_grm(output, "", expected, counts)
            else:
                assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
                assert_floats_close(read_floats(output.with_suffix(".grm.N.bin")), counts, output)
            outputs[(option, threads)] = output
        if option.endswith("gz"):
            assert_gzip_tables_close(
                path_with(outputs[(option, 1)], ".grm.gz"), path_with(outputs[(option, 4)], ".grm.gz")
            )
        else:
            assert_grm_equal(outputs[(option, 1)], outputs[(option, 4)])
    assert_grm_equal(outputs[("--make-grm-inbred", 1)], outputs[("--make-grm-inbred-bin", 1)])


def expected_recode(markers, mode):
    mus = []
    scales = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mu = sum(observed) / len(observed)
        mus.append(mu)
        variance = mu * (1.0 - 0.5 * mu)
        scales.append(0.0 if abs(variance) < 1e-50 else 1.0 / math.sqrt(variance))
    rows = []
    for sample in range(len(markers[0])):
        row = []
        for marker, mu, scale in zip(markers, mus, scales, strict=False):
            value = marker[sample]
            if mode == "std":
                row.append(0.0 if value is None else (value - mu) * scale)
            elif value is None:
                row.append(mu if mode == "nomiss" else "NA")
            else:
                row.append(float(value))
        rows.append(row)
    return mus, rows


def scenario_recode(gcta, work):
    prefix, markers = make_basic_fixture(work)
    for option, mode in (("--recode", "raw"), ("--recode-nomiss", "nomiss"), ("--recode-std", "std")):
        mus, expected = expected_recode(markers, mode)
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "recode",
                ["--bfile", prefix, option],
                threads,
                "Saving the recoded genotype matrix",
            )
            result = path_with(output, ".xmat.gz")
            rows = gzip_table(result)
            assert rows[0] == ["FID", "IID"] + [f"rs{index}" for index in range(len(markers))]
            assert rows[1] == ["Reference", "Allele"] + ["A"] * len(markers)
            for sample, (row, reference) in enumerate(zip(rows[2:], expected, strict=False)):
                assert row[:2] == ["F1", f"I{sample}"]
                for marker_index, value in enumerate(reference):
                    observed = row[marker_index + 2]
                    if value == "NA":
                        assert observed == "NA"
                    else:
                        assert_close(float(observed), value, f"recode {mode} {sample}/{marker_index}")
            outputs.append(result)
        assert_gzip_tables_close(outputs[0], outputs[1])


def correlation(first, second):
    pairs = [
        (first_value, second_value)
        for first_value, second_value in zip(first, second, strict=False)
        if first_value is not None and second_value is not None
    ]
    first_mean = sum(first_value for first_value, _ in pairs) / len(pairs)
    second_mean = sum(second_value for _, second_value in pairs) / len(pairs)
    covariance = sum((first_value - first_mean) * (second_value - second_mean) for first_value, second_value in pairs)
    first_ss = sum((first_value - first_mean) ** 2 for first_value, _ in pairs)
    second_ss = sum((second_value - second_mean) ** 2 for _, second_value in pairs)
    if first_ss == 0.0 or second_ss == 0.0:
        return 0.0
    return covariance / math.sqrt(first_ss * second_ss)


def scenario_ld(gcta, work):
    markers = synthetic_markers(40, 20)
    prefix = Path(work) / "input" / "ld"
    write_plink(prefix, markers)
    target = Path(work) / "input" / "target.txt"
    target.write_text("rs5\nmissing\n", encoding="utf-8")
    outputs = []
    expected_snps = ["rs1", "rs4", "rs7", "rs10", "rs13", "rs16"]
    expected_r = correlation(markers[5], markers[1])
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "ld",
            ["--bfile", prefix, "--ld", target, "--ld-wind", 1000, "--ld-sig", 1.0],
            threads,
            "Estimating LD structure",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "2 target SNPs are read" in log and "1 of which exist in the data" in log
        summary = read_table(path_with(output, ".rsq.ld"))
        assert len(summary) == 2
        assert summary[1][0] == "rs5" and summary[1][6] == "6"
        assert_close(float(summary[1][7]), expected_r * expected_r, "mean LD rsq")
        assert_close(float(summary[1][8]), expected_r * expected_r, "median LD rsq")
        assert_close(float(summary[1][9]), expected_r * expected_r, "maximum LD rsq")
        assert read_table(path_with(output, ".snp.ld"))[0] == expected_snps
        for value in read_table(path_with(output, ".r.ld"))[0]:
            assert_close(float(value), expected_r, "signed LD correlation")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".rsq.ld", ".r.ld", ".snp.ld"))

    window_prefix = Path(work) / "window_input" / "ld"
    write_plink(window_prefix, markers)
    window_prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {1000 + 2000 * index} A G\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    for window in (1, 2):
        window_outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / f"window_{window}" / f"threads_{threads}",
                "ld",
                ["--bfile", window_prefix, "--ld", target, "--ld-wind", window, "--ld-sig", 2.0],
                threads,
                "Estimating LD structure",
            )
            expected_indices = [] if window == 1 else [4, 6]
            expected_correlations = [correlation(markers[5], markers[index]) for index in expected_indices]
            summary = read_table(path_with(output, ".rsq.ld"))
            assert len(summary) == 2
            if expected_indices:
                assert summary[1][1:7] == ["0.5", "2000", "2000", "rs4", "rs6", "2"]
                expected_rsq = [value * value for value in expected_correlations]
                for column, reference in (
                    (7, sum(expected_rsq) / 2),
                    (8, sum(expected_rsq) / 2),
                    (9, max(expected_rsq)),
                ):
                    assert_close(float(summary[1][column]), reference, f"LD window {window} summary")
                assert summary[1][10] == "rs4"
            else:
                assert summary[1] == ["rs5", "0.5", "0", "0", "NA", "NA", "0", "0", "0", "0", "NA"]
            snp_rows = read_table(path_with(output, ".snp.ld"))
            r_rows = read_table(path_with(output, ".r.ld"))
            assert snp_rows[0] == ([f"rs{index}" for index in expected_indices] if expected_indices else ["NA"])
            assert len(r_rows) == 1 and len(r_rows[0]) == max(1, len(expected_indices))
            for observed, reference in zip(r_rows[0], expected_correlations or [0.0], strict=False):
                assert_close(float(observed), reference, f"LD window {window} correlation")
            window_outputs.append(output)
        compare_suffixes(window_outputs[0], window_outputs[1], (".rsq.ld", ".r.ld", ".snp.ld"))

    pruning_markers = [
        [0, 2, 1, 0, 1, 1, 0, 2],
        [0, 2, 2, 1, 1, 2, 1, 2],
        [1, 0, 1, 2, 1, 1, 2, 0],
    ]
    pruning_rsq = [[correlation(first, second) ** 2 for second in pruning_markers] for first in pruning_markers]
    assert pruning_rsq[0][1] > 0.5 and pruning_rsq[0][2] > 0.5 and pruning_rsq[1][2] < 0.5
    pruning_prefix = Path(work) / "pruning_input" / "ld"
    write_plink(pruning_prefix, pruning_markers)
    pruning_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruning" / f"threads_{threads}",
            "prune",
            ["--bfile", pruning_prefix, "--ld-pruning", 0.5, "--ld-wind", 1000],
            threads,
            "Pruning SNPs for LD",
        )
        assert output.with_suffix(".prune.in").read_text(encoding="utf-8") == "rs1\nrs2\n\n"
        assert "After LD-pruning, 2 SNPs remain." in output.with_suffix(".log").read_text(encoding="utf-8")
        pruning_outputs.append(output)
    assert (
        pruning_outputs[0].with_suffix(".prune.in").read_bytes()
        == pruning_outputs[1].with_suffix(".prune.in").read_bytes()
    )

    update_ref = Path(work) / "input" / "pruning_ref.txt"
    update_ref.write_text("rs0 G\nrs1 G\nrs2 G\n", encoding="utf-8")
    ref_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruning_ref" / f"threads_{threads}",
            "prune",
            [
                "--bfile",
                pruning_prefix,
                "--update-ref-allele",
                update_ref,
                "--ld-pruning",
                0.5,
                "--ld-wind",
                1000,
            ],
            threads,
            "Pruning SNPs for LD",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Reference alleles of 3 SNPs are updated" in log
        assert "After LD-pruning, 2 SNPs remain." in log
        assert output.with_suffix(".prune.in").read_text(encoding="utf-8") == "rs1\nrs2\n\n"
        ref_outputs.append(output)
    assert ref_outputs[0].with_suffix(".prune.in").read_bytes() == ref_outputs[1].with_suffix(".prune.in").read_bytes()

    dosage_markers = [list(marker) for marker in pruning_markers]
    dosage_markers[1][7] = None
    dosage_dir = Path(work) / "pruning_dosage_input"
    dosage_dir.mkdir(parents=True, exist_ok=True)
    dose = dosage_dir / "mach.dose"
    info = dosage_dir / "mach.info"
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE "
            + " ".join("NA" if marker[sample] is None else str(marker[sample]) for marker in dosage_markers)
            + "\n"
            for sample in range(len(dosage_markers[0]))
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(len(dosage_markers))),
        encoding="utf-8",
    )
    dosage_ref = dosage_dir / "update_ref.txt"
    dosage_ref.write_text("rs0 G\nrs1 A\nrs2 G\n", encoding="utf-8")

    # GCTA recodes dosages as allele1 or 2-allele1, centers on the allele1 mean,
    # and scales by the variance of the recoded values including missing 1e6.
    references = ["G", "A", "G"]
    sample_count = len(dosage_markers[0])

    def dosage_column(marker, reference):
        observed = [value for value in marker if value is not None]
        mean = sum(observed) / len(observed)
        recoded = [1e6 if value is None else (value if reference == "A" else 2.0 - value) for value in marker]
        variance = sum((value - mean) ** 2 for value in recoded) / (sample_count - 1)
        scale = math.sqrt(1.0 / variance) if variance > 1e-50 else 0.0
        return [0.0 if value >= 1e5 else (value - mean) * scale for value in recoded]

    columns = [dosage_column(marker, reference) for marker, reference in zip(dosage_markers, references, strict=False)]
    dosage_rsq = [
        [
            (sum(first[sample] * second[sample] for sample in range(sample_count)) / sample_count) ** 2
            for second in columns
        ]
        for first in columns
    ]
    assert dosage_rsq[0][2] > 0.5 and dosage_rsq[0][2] < 0.6
    assert dosage_rsq[0][1] < 0.5 and dosage_rsq[1][2] < 0.5
    unflipped_rs0 = dosage_column(dosage_markers[0], "A")
    unflipped_rs2 = dosage_column(dosage_markers[2], "A")
    unflipped_rsq = (
        sum(unflipped_rs0[sample] * unflipped_rs2[sample] for sample in range(sample_count)) / sample_count
    ) ** 2
    assert unflipped_rsq > 0.6

    dosage_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruning_dosage" / f"threads_{threads}",
            "prune",
            [
                "--dosage-mach",
                dose,
                info,
                "--update-ref-allele",
                dosage_ref,
                "--ld-pruning",
                0.5,
                "--ld-wind",
                1000,
            ],
            threads,
            "Pruning SNPs for LD",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Reading dosage data from" in log
        assert "Warning: missing values detected in the dosage data." in log
        assert "Reference alleles of 3 SNPs are updated" in log
        assert "After LD-pruning, 2 SNPs remain." in log
        assert output.with_suffix(".prune.in").read_text(encoding="utf-8") == "rs0\nrs1\n\n"
        dosage_outputs.append(output)
    assert (
        dosage_outputs[0].with_suffix(".prune.in").read_bytes()
        == dosage_outputs[1].with_suffix(".prune.in").read_bytes()
    )

    control_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruning_dosage" / "cutoff_0.6" / f"threads_{threads}",
            "prune",
            [
                "--dosage-mach",
                dose,
                info,
                "--update-ref-allele",
                dosage_ref,
                "--ld-pruning",
                0.6,
                "--ld-wind",
                1000,
            ],
            threads,
            "Pruning SNPs for LD",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Reference alleles of 3 SNPs are updated" in log
        assert "After LD-pruning, 3 SNPs remain." in log
        assert output.with_suffix(".prune.in").read_text(encoding="utf-8") == "rs0\nrs1\nrs2\n\n"
        control_outputs.append(output)
    assert (
        control_outputs[0].with_suffix(".prune.in").read_bytes()
        == control_outputs[1].with_suffix(".prune.in").read_bytes()
    )


def scenario_ld_file(gcta, work):
    for marker_count in (4, 40):
        markers = synthetic_markers(8, marker_count)
        prefix = Path(work) / f"input/ld{marker_count}"
        write_plink(prefix, markers)
        score = run_gcta(
            gcta,
            Path(work) / f"score{marker_count}",
            "score",
            ["--bfile", prefix, "--ld-score", "--ld-wind", 1000],
            threads=1,
        )
        score_file = Path(f"{score}.score.ld")
        score_rows = [row for row in read_table(score_file) if row]
        assert len(score_rows) == len(markers) + 1
        expected_mean = sum(float(row[7]) for row in score_rows[1:]) / len(markers)
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / f"ldfile{marker_count}" / f"threads_{threads}",
                "region",
                ["--ld-file", score_file, "--ld-score-region", 10],
                threads,
                "Calculating regional mean LD score",
            )
            rows = read_table(output.with_suffix(".score.ld"))
            assert rows[0] == [
                "SNP",
                "chr",
                "bp",
                "freq",
                "mean_rsq",
                "snp_num",
                "max_rsq",
                "ldscore_SNP",
                "ldscore_region",
            ]
            assert len(rows) == len(markers) + 1
            for index, row in enumerate(rows[1:]):
                assert row[:3] == [f"rs{index}", "1", str(1000 + index)]
                values = [float(value) for value in row[4:]]
                assert all(math.isfinite(value) for value in values)
                assert_close(values[3], 1.0 + values[0] * values[1], f"LD file identity {index}")
                assert_close(values[4], expected_mean, f"regional LD mean {index}")
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".score.ld",))


def scenario_ld_multi(gcta, work):
    prefix = Path(work) / "input" / "ld"
    write_plink(prefix, LD_MARKERS)
    set_groups = ([0, 1], [2, 3])
    filenames = []
    for set_index, group in enumerate(set_groups):
        filename = Path(work) / "input" / f"set{set_index}.txt"
        filename.write_text("".join(f"rs{index}\n" for index in group), encoding="utf-8")
        filenames.append(filename)
    duplicate_file = Path(work) / "input" / "set_duplicates.txt"
    duplicate_file.write_text("rs1\nrs1\nrs9\n", encoding="utf-8")
    filenames.append(duplicate_file)
    file_list = Path(work) / "input" / "sets.txt"
    file_list.write_text("".join(f"{filename}\n" for filename in filenames), encoding="utf-8")
    rsq = [[correlation(first, second) ** 2 for second in LD_MARKERS] for first in LD_MARKERS]
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "multi",
            ["--bfile", prefix, "--ld-score-multi", file_list, "--ld-wind", 1000],
            threads,
            "Calculating multi-component LD score",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        events = []
        for line in log.splitlines():
            read_match = re.fullmatch(r"Reading the list of SNPs from \[(.+)\]\.", line)
            if read_match:
                events.append(("read", Path(read_match.group(1)).name))
                continue
            count_match = re.fullmatch(r"(\d+) SNPs included from \[(.+)\]\. ", line)
            if count_match:
                events.append(("included", int(count_match.group(1)), Path(count_match.group(2)).name))
        assert events == [
            ("read", "set0.txt"),
            ("read", "set1.txt"),
            ("read", "set_duplicates.txt"),
            ("included", 2, "set0.txt"),
            ("included", 2, "set1.txt"),
            ("included", 2, "set_duplicates.txt"),
        ], f"multi LD membership log order or counts differ: {events}"
        rows = [row for row in read_table(path_with(output, ".multi_score.ld")) if row]
        assert len(rows) == len(LD_MARKERS) + 1
        for marker_index, row in enumerate(rows[1:]):
            assert row[:3] == [f"rs{marker_index}", "1", str(1000 + marker_index)]
            observed = LD_MARKERS[marker_index]
            frequency = sum(observed) / (2.0 * len(observed))
            assert_close(float(row[3]), min(frequency, 1.0 - frequency), "multi LD MAF")
            for set_index, group in enumerate(set_groups):
                values = [rsq[marker_index][other] for other in group if other != marker_index]
                base = 4 + 3 * set_index
                assert_close(float(row[base]), sum(values) / len(values), "multi LD mean")
                assert_close(float(row[base + 1]), float(len(values)), "multi LD count")
                assert_close(float(row[base + 2]), max(values), "multi LD maximum")
            duplicate_base = 4 + 3 * len(set_groups)
            if marker_index == 1:
                assert_close(float(row[duplicate_base]), 0.0, "multi LD duplicate-set mean")
                assert_close(float(row[duplicate_base + 1]), 0.0, "multi LD duplicate-set count")
                assert_close(float(row[duplicate_base + 2]), -1.0, "multi LD duplicate-set maximum")
            else:
                assert_close(float(row[duplicate_base]), rsq[marker_index][1], "multi LD duplicate-set mean")
                assert_close(float(row[duplicate_base + 1]), 1.0, "multi LD duplicate-set count")
                assert_close(float(row[duplicate_base + 2]), rsq[marker_index][1], "multi LD duplicate-set maximum")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".multi_score.ld",))


def scenario_ld_region(gcta, work):
    # Multiple chromosomes avoid the legacy single-block regional segmentation dead path.
    markers, chromosomes = family_markers(sample_count=32, marker_count=99)
    prefix = Path(work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "region",
            ["--bfile", prefix, "--ld-score-region", 10, "--ld-wind", 1000],
            threads,
            "Calculating regional mean LD score",
        )
        rows = read_table(output.with_suffix(".score.ld"))
        assert rows[0] == [
            "SNP",
            "chr",
            "bp",
            "freq",
            "mean_rsq",
            "snp_num",
            "max_rsq",
            "ldscore_SNP",
            "ldscore_region",
        ]
        assert len(rows) == len(markers) + 1
        for index, row in enumerate(rows[1:]):
            assert row[:3] == [f"rs{index}", str(chromosomes[index]), str(1000 + index)]
            values = [float(value) for value in row[4:]]
            assert all(math.isfinite(value) for value in values)
            assert_close(values[3], 1.0 + values[0] * values[1], f"regional LD identity {index}")
            assert values[4] > 0.0
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".score.ld",))


def scenario_ld_max(gcta, work):
    markers = synthetic_markers(40, 9)
    prefix = Path(work) / "input" / "ld"
    write_plink(prefix, markers)
    rsq = [[correlation(first, second) ** 2 for second in markers] for first in markers]
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "max",
            ["--bfile", prefix, "--ld-max-rsq", "--ld-wind", 1000],
            threads,
            "Calculating maximum LD rsq",
        )
        rows = [row for row in read_table(path_with(output, ".max_rsq.ld")) if row]
        assert len(rows) == len(markers) + 1
        for index, row in enumerate(rows[1:]):
            assert row[0] == f"rs{index}"
            frequency = sum(markers[index]) / (2.0 * len(markers[index]))
            assert_close(float(row[1]), frequency, "max LD frequency")
            values = [rsq[index][other] for other in range(len(markers)) if other != index]
            if max(values) == 0.0:
                assert float(row[2]) == 0.0
                assert abs(float(row[4])) <= 1e-6
                assert math.isfinite(float(row[5]))
            else:
                assert_close(float(row[2]), max(values), f"max pairwise rsq {index}")
                assert row[3].startswith("rs")
                assert 0.0 <= float(row[4]) <= 1.0
                assert math.isfinite(float(row[5]))
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".max_rsq.ld",))


def scenario_blup(gcta, work):
    def check_output(output, expected):
        result = path_with(output, ".snp.blp")
        contents = result.read_bytes()
        assert contents.endswith(b"\t\n")
        assert all(line.endswith(b"\t") for line in contents.splitlines())
        rows = read_table(result)
        assert len(rows) == len(expected)
        for index, (row, reference) in enumerate(zip(rows, expected, strict=False)):
            assert row[:2] == [f"rs{index}", "A"]
            assert_close(float(row[2]), reference, f"BLUP SNP {index}")

    prefix, markers = make_polymorphic_fixture(work)
    sample_count = len(markers[0])
    genetic_values = [(index - 3.5) / 3.0 + 0.2 * math.sin(index + 1) for index in range(sample_count)]
    blup_file = Path(work) / "input" / "individual.blup"
    blup_file.write_text(
        "".join(f"F1 I{index} {value:.17g} 0.1\n" for index, value in enumerate(genetic_values)),
        encoding="utf-8",
    )
    expected = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mu = sum(observed) / len(observed)
        variance = mu * (1.0 - 0.5 * mu)
        total = sum((value - mu) * genetic_values[sample] for sample, value in enumerate(marker) if value is not None)
        count = len(observed)
        expected.append(total / variance / count * sample_count / len(markers))
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "blup",
            ["--bfile", prefix, "--blup-snp", blup_file],
            threads,
            "Calculating the BLUP solutions to SNP effects",
        )
        check_output(output, expected)
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".snp.blp",))

    dosage_markers = [
        [0.0, 0.25, 1.0, 1.75, 2.0, 1.25, 0.5, 0.125],
        [2.0, 1.75, 1.0, 0.25, 0.0, 0.75, 1.5, 1.875],
        [0.5, 1.5, 0.25, 1.25, 1.75, 0.75, 1.125, 0.375],
        [1.875, 0.125, 1.25, 0.625, 0.375, 1.625, 0.875, 1.125],
    ]
    dose, info = write_dosage_fixture(Path(work) / "input" / "mach", "mach")
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE " + " ".join(str(marker[sample]) for marker in dosage_markers) + "\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    dosage_blup_file = Path(work) / "input" / "dosage_individual.blup"
    dosage_blup_file.write_text(
        "".join(f"F1:I{index} F1:I{index} {value:.17g} 0.1\n" for index, value in enumerate(genetic_values)),
        encoding="utf-8",
    )
    dosage_expected = []
    for marker in dosage_markers:
        mu = sum(marker) / sample_count
        centered = [value - mu for value in marker]
        variance = sum(value * value for value in centered) / (sample_count - 1)
        total = sum(centered[sample] * genetic_values[sample] for sample in range(sample_count))
        dosage_expected.append(total / variance / len(dosage_markers))
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "dosage" / f"threads_{threads}",
            "blup",
            ["--dosage-mach", dose, info, "--blup-snp", dosage_blup_file],
            threads,
            "Calculating the BLUP solutions to SNP effects using imputed dosage scores",
        )
        check_output(output, dosage_expected)
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".snp.blp",))


def normal_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def make_summary_fixture(work):
    rng = random.Random(8128)
    sample_count = 48
    marker_count = 12
    markers = []
    for _ in range(marker_count):
        while True:
            marker = [rng.randrange(3) for _ in range(sample_count)]
            if len(set(marker)) == 3:
                break
        markers.append(marker)
    phenotypes = [
        1.3 * (markers[1][sample] - 1.0) - 0.9 * (markers[4][sample] - 1.0) + rng.gauss(0.0, 0.3)
        for sample in range(sample_count)
    ]
    statistics = []
    for marker in markers:
        marker_mean = sum(marker) / sample_count
        phenotype_mean = sum(phenotypes) / sample_count
        variance = sum((value - marker_mean) ** 2 for value in marker)
        beta = (
            sum(
                (marker[sample] - marker_mean) * (phenotypes[sample] - phenotype_mean) for sample in range(sample_count)
            )
            / variance
        )
        residuals = [
            phenotypes[sample] - phenotype_mean - beta * (marker[sample] - marker_mean)
            for sample in range(sample_count)
        ]
        se = math.sqrt(sum(value * value for value in residuals) / (sample_count - 2) / variance)
        z_value = beta / se
        statistics.append(
            {
                "beta": beta,
                "se": se,
                "p": normal_pvalue(z_value),
                "freq": marker_mean / 2.0,
                "chisq": z_value * z_value,
            }
        )
    meta = Path(work) / "input.ma"
    meta.parent.mkdir(parents=True, exist_ok=True)
    meta.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {stat['freq']:.17g} {stat['beta']:.17g} {stat['se']:.17g} {stat['p']:.17g} {sample_count}\n"
            for index, stat in enumerate(statistics)
        ),
        encoding="utf-8",
    )
    prefix = Path(work) / "input" / "summary"
    write_plink(prefix, markers)
    return prefix, markers, meta, statistics


def assert_jma(output, statistics, expected_ids, markers):
    rows = read_table(path_with(output, ".jma.cojo"))
    assert len(rows) == len(expected_ids) + 1
    assert [row[1] for row in rows[1:]] == expected_ids
    for position, row in enumerate(rows[1:]):
        index = int(row[1][2:])
        assert_close(float(row[4]), statistics[index]["freq"], "JMA frequency")
        assert_close(float(row[5]), statistics[index]["beta"], "JMA marginal beta")
        assert_close(float(row[6]), statistics[index]["se"], "JMA marginal SE")
        assert_close(float(row[7]), statistics[index]["p"], "JMA marginal p")
        assert all(math.isfinite(float(row[column])) for column in (10, 11, 12))
        next_index = int(expected_ids[position + 1][2:]) if position + 1 < len(expected_ids) else None
        expected_ld = 0.0 if next_index is None else correlation(markers[index], markers[next_index])
        assert_close(float(row[13]), expected_ld, "JMA adjacent LD")
    ld_rows = read_table(path_with(output, ".ldr.cojo"))
    assert len(ld_rows) == len(expected_ids) + 1
    for row in range(len(expected_ids)):
        for column in range(len(expected_ids)):
            first = int(expected_ids[row][2:])
            second = int(expected_ids[column][2:])
            expected = correlation(markers[first], markers[second])
            assert_close(float(ld_rows[row + 1][column + 1]), expected, "JMA LD matrix")


def write_strong_summary(path, markers):
    # GCTA recomputes p from b/se, so the output p_GC is chi-square(25), not 1e-6.
    statistics = [
        {
            "freq": sum(marker) / (2.0 * len(marker)),
            "beta": 1.0,
            "se": 0.2,
            "p": normal_pvalue(5.0),
        }
        for marker in markers
    ]
    path.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {stat['freq']:.17g} {stat['beta']:.17g} {stat['se']:.17g} 1e-6 {len(marker)}\n"
            for index, (marker, stat) in enumerate(zip(markers, statistics, strict=False))
        ),
        encoding="utf-8",
    )
    return statistics


def make_collinear_fixture(work):
    # rs1 is an exact duplicate of rs0.
    markers = [
        [int(value) for value in "120010200202100220221002021211020202011020220202"],
        [int(value) for value in "120010200202100220221002021211020202011020220202"],
        [int(value) for value in "102212022011222102001220101011202020212202002120"],
        [int(value) for value in "112211022020012002211220221011102020200202002021"],
        [int(value) for value in "212020120222121012100211121220201112210120220222"],
    ]
    prefix = Path(work) / "input" / "collinear"
    write_plink(prefix, markers)
    summary = Path(work) / "collinear.ma"
    statistics = write_strong_summary(summary, markers)
    return prefix, summary, markers, statistics


def write_cojo_erase_summary(path, markers, betas, standard_errors):
    sample_size = 100
    statistics = []
    for marker, beta, se in zip(markers, betas, standard_errors, strict=False):
        statistics.append(
            {
                "freq": sum(marker) / (2.0 * len(marker)),
                "beta": beta,
                "se": se,
                "p": normal_pvalue(beta / se),
            }
        )
    path.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {stat['freq']:.17g} {stat['beta']:.17g} {stat['se']:.17g} {stat['p']:.17g} {sample_size}\n"
            for index, stat in enumerate(statistics)
        ),
        encoding="utf-8",
    )
    return statistics


def scenario_cojo_select(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)
    variants = (
        ("slct", ["--cojo-slct", "--cojo-p", 0.05], ["rs1", "rs4"], "Performing stepwise model selection"),
        ("stepwise", ["--cojo-stepwise", "--cojo-p", 0.05], ["rs1", "rs4"], "Performing stepwise model selection"),
        ("forward", ["--cojo-forward", "--cojo-p", 0.05], ["rs1", "rs4"], "Performing forward model selection"),
        ("backward", ["--cojo-backward", "--cojo-p", 0.05], ["rs1", "rs3", "rs4"], "Performing backward selection"),
        ("top", ["--cojo-top-SNPs", 2], ["rs1", "rs4"], "threshold p-value has been set to 0.5"),
    )
    for name, options, expected_ids, terminal_log in variants:
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / name / f"threads_{threads}",
                "cojo",
                [
                    "--bfile",
                    prefix,
                    "--cojo-file",
                    meta,
                    "--cojo-collinear",
                    0.9,
                    "--cojo-wind",
                    100,
                    "--restrict-output-pC",
                    1,
                    "--cojo-actual-geno",
                    "--cojo-gc",
                    1,
                ]
                + options,
                threads,
                terminal_log,
            )
            assert_jma(output, statistics, expected_ids, markers)
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".jma.cojo", ".ldr.cojo"))
        # Backward-only selection does not perform conditional analysis.
        if name != "backward":
            compare_suffixes(outputs[0], outputs[1], (".cma.cojo",))

    strong = Path(work) / "strong.ma"
    strong_statistics = write_strong_summary(strong, markers)
    insert_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "insert_heavy" / f"threads_{threads}",
            "cojo",
            [
                "--bfile",
                prefix,
                "--cojo-file",
                strong,
                "--cojo-top-SNPs",
                4,
                "--cojo-collinear",
                0.9,
                "--cojo-wind",
                100,
                "--restrict-output-pC",
                1,
                "--cojo-gc",
                1,
            ],
            threads,
            "threshold p-value has been set to 0.5",
        )
        assert_jma(output, strong_statistics, ["rs0", "rs1", "rs5", "rs9"], markers)
        insert_outputs.append(output)
    compare_suffixes(insert_outputs[0], insert_outputs[1], (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    # rs1 is an exact duplicate of rs0, but the conditional collinearity guard
    # marks it with pC = 2.0, so it is skipped before insert_B_and_Z is reached.
    # Inserting rs3 into the selected rs0/rs2 pair pushes rs0 over the
    # collinearity cutoff, so insert_B_and_Z rejects it and slct_entry retries
    # the next candidate, rs4.
    collinear_prefix, collinear_summary, collinear_markers, collinear_statistics = make_collinear_fixture(work)
    collinear_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "collinear_retry" / f"threads_{threads}",
            "cojo",
            [
                "--bfile",
                collinear_prefix,
                "--cojo-file",
                collinear_summary,
                "--cojo-top-SNPs",
                3,
                "--cojo-collinear",
                0.9,
                "--cojo-wind",
                100,
                "--restrict-output-pC",
                1,
                "--cojo-gc",
                1,
            ],
            threads,
            "Performing stepwise model selection",
        )
        assert_jma(output, collinear_statistics, ["rs0", "rs2", "rs4"], collinear_markers)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "1 SNPs filtered by collinearity test" in log
        collinear_outputs.append(output)
    compare_suffixes(collinear_outputs[0], collinear_outputs[1], (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    # --cojo-joint goes straight to the joint fit, so the exact rs0/rs1
    # duplicate is rejected during initialization without a joint artifact.
    joint_error_work = Path(work) / "errors"
    expect_error(
        gcta,
        joint_error_work,
        "collinear_joint",
        [
            "--bfile",
            collinear_prefix.resolve(),
            "--cojo-file",
            collinear_summary.resolve(),
            "--cojo-joint",
            "--cojo-collinear",
            0.9,
            "--cojo-wind",
            100,
            "--out",
            (joint_error_work / "collinear_joint").resolve(),
        ],
    )
    console = (joint_error_work / "collinear_joint.console").read_text(encoding="utf-8")
    assert (
        "Error: there is a collinearity problem of the given list of SNPs.\n"
        "You can try the option --cojo-slct to remove one of each pair of highly correlated SNPs."
    ) in console
    for suffix in (".jma.cojo", ".ldr.cojo"):
        assert not path_with(joint_error_work / "collinear_joint", suffix).exists()

    default_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "collinear_default_output" / f"threads_{threads}",
            "cojo",
            [
                "--bfile",
                collinear_prefix,
                "--cojo-file",
                collinear_summary,
                "--cojo-top-SNPs",
                3,
                "--cojo-collinear",
                0.9,
                "--cojo-wind",
                100,
                "--cojo-gc",
                1,
            ],
            threads,
            "Performing stepwise model selection",
        )
        assert_jma(output, collinear_statistics, ["rs0", "rs2", "rs4"], collinear_markers)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Restricting output threshold" not in log
        rows = read_table(path_with(output, ".cma.cojo"))
        assert rows[0] == [
            "Chr",
            "SNP",
            "bp",
            "refA",
            "freq",
            "b",
            "se",
            "p_GC",
            "n",
            "freq_geno",
            "bC",
            "bC_se",
            "pC_GC",
        ]
        assert len(rows) == 2
        row = rows[1]
        assert row[:4] == ["1", "rs1", "1001", "A"]
        for column, key in ((4, "freq"), (5, "beta"), (6, "se"), (7, "p")):
            assert_close(float(row[column]), collinear_statistics[1][key], f"default conditional marginal {column}")
        expected = expected_conditional(collinear_markers, collinear_statistics, [0, 2, 4])
        assert_close(float(row[8]), expected[1][0], "default conditional effective N")
        assert_close(float(row[9]), collinear_statistics[1]["freq"], "default conditional genotype frequency")
        assert row[10:] == ["NA", "NA", "NA"]
        default_outputs.append(output)
    compare_suffixes(default_outputs[0], default_outputs[1], (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    # rs0 is selected first and rs1 is inserted, leaving non-empty Z/Z_N.
    # The final backward pass then erases rs0 and retains only rs1.
    erase_markers = [
        [int(value) for value in "0000000000111111111111111111112222222222"],
        [int(value) for value in "0001000101212011011211011111111222112222"],
        [int(value) for value in "0010100020111111112111201111010222122122"],
        [int(value) for value in "1201210112022110011111111001122110002122"],
    ]
    erase_prefix = Path(work) / "input" / "erase_stay"
    write_plink(erase_prefix, erase_markers)
    erase_summary = Path(work) / "erase_stay.ma"
    erase_statistics = write_cojo_erase_summary(
        erase_summary,
        erase_markers,
        [0.9894748447265573, 0.9643596441268798, 0.7979647222304347, 0.2082974902860708],
        [0.012804223346796732, 0.014034418373255983, 0.12852721389361269, 0.08476170441071294],
    )
    erase_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "z_present_erase" / f"threads_{threads}",
            "cojo",
            [
                "--bfile",
                erase_prefix,
                "--cojo-file",
                erase_summary,
                "--cojo-slct",
                "--cojo-p",
                0.05,
                "--cojo-collinear",
                0.9,
                "--cojo-wind",
                100,
                "--restrict-output-pC",
                1,
                "--cojo-gc",
                1,
            ],
            threads,
            "Performing stepwise model selection",
        )
        assert_jma(output, erase_statistics, ["rs1"], erase_markers)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert (
            "(1 SNPs eliminated by backward selection and 0 SNPs filtered by collinearity test "
            "are not included in the output)" in log
        )
        erase_outputs.append(output)
    compare_suffixes(erase_outputs[0], erase_outputs[1], (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    strict_variants = (
        ("slct_inner_backward", "--cojo-slct", ["rs1"], [1], "Performing stepwise model selection", 1),
        ("forward_no_backward", "--cojo-forward", ["rs0", "rs1"], [0, 1], "Performing forward model selection", 0),
    )
    for name, selection_option, expected_ids, selected_indices, terminal_log, eliminated in strict_variants:
        outputs = []
        expected = expected_conditional(erase_markers, erase_statistics, selected_indices, summary_sample_size=100)
        if eliminated:
            # Backward-eliminated rs0 is omitted from the conditional output.
            expected.pop(0)
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / name / f"threads_{threads}",
                "cojo",
                [
                    "--bfile",
                    erase_prefix,
                    "--cojo-file",
                    erase_summary,
                    selection_option,
                    "--cojo-p",
                    0.001,
                    "--cojo-collinear",
                    0.9,
                    "--cojo-wind",
                    100,
                    "--restrict-output-pC",
                    1,
                ],
                threads,
                terminal_log,
            )
            assert_jma(output, erase_statistics, expected_ids, erase_markers)
            assert_conditional_output(output, erase_statistics, expected, threshold=1)
            log = output.with_suffix(".log").read_text(encoding="utf-8")
            assert "p cutoff = 0.001" in log
            assert "Switched to perform a forward model selection" not in log
            assert (
                f"({eliminated} SNPs eliminated by backward selection and 0 SNPs filtered by collinearity test "
                "are not included in the output)" in log
            )
            if selection_option == "--cojo-forward":
                assert "Performing backward elimination..." not in log
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    # rs0 is selected first and rs3 is inserted. The final backward pass erases
    # rs0 and then rs3, exercising Z-present deletion and the final 0x0 Z rebuild.
    zero_markers = [
        [int(value) for value in "0000000000111111111111111111112222222222"],
        [int(value) for value in "0100102111121211102110112011122120100212"],
        [int(value) for value in "1100010000011111110112111110222222222111"],
        [int(value) for value in "1010101001121021111110111120001222222121"],
    ]
    zero_prefix = Path(work) / "input" / "erase_zero"
    write_plink(zero_prefix, zero_markers)
    zero_summary = Path(work) / "erase_zero.ma"
    write_cojo_erase_summary(
        zero_summary,
        zero_markers,
        [0.45994912561155044, -0.10822596307314081, -0.05543869758971964, -0.09954712410950672],
        [0.1916712963946919, 0.06198455465212401, 0.034581916552810586, 0.05330537928506351],
    )
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "erase_to_zero" / f"threads_{threads}",
            "cojo",
            [
                "--bfile",
                zero_prefix,
                "--cojo-file",
                zero_summary,
                "--cojo-slct",
                "--cojo-p",
                0.05,
                "--cojo-collinear",
                0.9,
                "--cojo-wind",
                100,
                "--restrict-output-pC",
                1,
                "--cojo-gc",
                1,
            ],
            threads,
            "Performing stepwise model selection",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Finally, 0 associated SNPs are selected." in log
        assert "No SNPs have been selected." in log
        for suffix in (".jma.cojo", ".ldr.cojo", ".cma.cojo"):
            assert not path_with(output, suffix).exists()


def expected_conditional(
    markers,
    statistics,
    given_indices,
    positions=None,
    window_size=None,
    summary_sample_size=None,
    phenotypic_variance=None,
):
    given_indices = sorted(given_indices)
    if positions is None:
        positions = [1000 + index for index in range(len(markers))]
    if summary_sample_size is None:
        summary_sample_size = len(markers[0])

    def in_window(first, second):
        return window_size is None or abs(positions[first] - positions[second]) < 1000 * window_size

    sample_count = len(markers[0])
    variances = []
    for stat in statistics:
        genotype_variance = 2.0 * stat["freq"] * (1.0 - stat["freq"])
        variances.append(
            genotype_variance * summary_sample_size * stat["se"] ** 2
            + genotype_variance * stat["beta"] ** 2 * summary_sample_size / (summary_sample_size - 1.0)
        )
    if phenotypic_variance is None:
        phenotypic_variance = median(variances)
    msx = [2.0 * stat["freq"] * (1.0 - stat["freq"]) for stat in statistics]
    nd = [
        (phenotypic_variance - msx[index] * stat["beta"] ** 2) / (msx[index] * stat["se"] ** 2) + 1.0
        for index, stat in enumerate(statistics)
    ]
    centered = []
    msx_b = []
    for marker in markers:
        mu = sum(marker) / sample_count
        values = [value - mu for value in marker]
        centered.append(values)
        msx_b.append(sum(value * value for value in values) / sample_count)
    expected = {}
    if len(given_indices) == 1:
        given_index = given_indices[0]
        for index, stat in enumerate(statistics):
            if index == given_index:
                continue
            covariance = (
                sum(first * second for first, second in zip(centered[index], centered[given_index], strict=False))
                / sample_count
            )
            z_score = (
                covariance
                * min(nd[index], nd[given_index])
                * math.sqrt(msx[index] * msx[given_index] / (msx_b[index] * msx_b[given_index]))
                if in_window(given_index, index)
                else 0.0
            )
            b2 = msx[index] * nd[index]
            beta = stat["beta"] - z_score * statistics[given_index]["beta"] / b2
            se = math.sqrt(phenotypic_variance / b2)
            expected[index] = (nd[index], beta, se, normal_pvalue(beta / se))
        return expected
    covariance = [
        [
            sum(first * second for first, second in zip(centered[row], centered[column], strict=False)) / sample_count
            for column in range(len(markers))
        ]
        for row in range(len(markers))
    ]

    def weighted_covariance(first, second):
        if first != second and not in_window(first, second):
            return 0.0
        return (
            covariance[first][second]
            * min(nd[first], nd[second])
            * math.sqrt(msx[first] * msx[second] / (msx_b[first] * msx_b[second]))
        )

    b_n = [[weighted_covariance(first, second) for second in given_indices] for first in given_indices]
    b_n_inverse = invert_matrix(b_n)
    d_n = [msx[index] * nd[index] for index in given_indices]
    for index, stat in enumerate(statistics):
        if index in given_indices:
            continue
        z_n = [weighted_covariance(given, index) for given in given_indices]
        z_bi = [
            sum(z_n[row] * b_n_inverse[row][column] for row in range(len(given_indices)))
            for column in range(len(given_indices))
        ]
        b2 = msx[index] * nd[index]
        beta = (
            stat["beta"]
            - sum(
                z_bi[position] * d_n[position] * statistics[given]["beta"]
                for position, given in enumerate(given_indices)
            )
            / b2
        )
        se = math.sqrt(phenotypic_variance / b2)
        expected[index] = (nd[index], beta, se, normal_pvalue(beta / se))
    return expected


def assert_conditional_output(output, statistics, expected, threshold=None, positions=None, gc=None):
    expected_indices = [index for index, values in expected.items() if threshold is None or values[3] < threshold]
    rows = read_table(path_with(output, ".cma.cojo"))
    gc_suffix = "_GC" if gc is not None else ""
    assert rows[0] == [
        "Chr",
        "SNP",
        "bp",
        "refA",
        "freq",
        "b",
        "se",
        f"p{gc_suffix}",
        "n",
        "freq_geno",
        "bC",
        "bC_se",
        f"pC{gc_suffix}",
    ]
    assert [row[1] for row in rows[1:]] == [f"rs{index}" for index in expected_indices]
    for row, index in zip(rows[1:], expected_indices, strict=False):
        stat = statistics[index]
        bp = 1000 + index if positions is None else positions[index]
        assert row[:4] == ["1", f"rs{index}", str(bp), stat.get("refA", "A")]
        for column, key in ((4, "freq"), (5, "beta"), (6, "se"), (7, "p")):
            reference = stat[key]
            if key == "p" and gc is not None:
                reference = normal_pvalue(stat["beta"] / stat["se"] / math.sqrt(gc))
            assert_close(float(row[column]), reference, f"conditional marginal {index}")
        assert_close(float(row[8]), expected[index][0], f"conditional effective N {index}")
        assert_close(float(row[9]), stat["freq"], f"conditional genotype frequency {index}")
        for column, reference in zip((10, 11, 12), expected[index][1:], strict=False):
            if column == 12 and gc is not None:
                reference = normal_pvalue(expected[index][1] / expected[index][2] / math.sqrt(gc))
            assert_close(float(row[column]), reference, f"conditional statistic {index}")


def scenario_cojo_cond(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)

    def check_conditional(
        given,
        given_indices,
        expected,
        name,
        extra=(),
        threshold=None,
        positions=None,
        metafile=None,
        output_statistics=None,
        gc=None,
    ):
        if metafile is None:
            metafile = meta
        if output_statistics is None:
            output_statistics = statistics
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / name / f"threads_{threads}",
                "conditional",
                ["--bfile", prefix, "--cojo-file", metafile, "--cojo-cond", given, *extra],
                threads,
                "Performing single-SNP association analysis conditional",
            )
            given_rows = read_table(path_with(output, ".given.cojo"))
            assert given_rows[0] == ["Chr", "SNP", "bp", "refA", "freq", "b", "se", "p"]
            assert [row[1] for row in given_rows[1:]] == [f"rs{index}" for index in given_indices]
            for row, index in zip(given_rows[1:], given_indices, strict=False):
                bp = 1000 + index if positions is None else positions[index]
                assert row[2] == str(bp)
                for column, key in ((4, "freq"), (5, "beta"), (6, "se"), (7, "p")):
                    reference = output_statistics[index][key]
                    if key == "p" and gc is not None:
                        reference = normal_pvalue(
                            output_statistics[index]["beta"] / output_statistics[index]["se"] / math.sqrt(gc)
                        )
                    assert_close(float(row[column]), reference, "given COJO statistic")
            assert_conditional_output(output, output_statistics, expected, threshold, positions, gc)
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".given.cojo", ".cma.cojo"))
        return outputs

    given = Path(work) / "given.txt"
    given.write_text("rs1\n", encoding="utf-8")
    expected = expected_conditional(markers, statistics, [1])
    check_conditional(given, [1], expected, "all")
    check_conditional(given, [1], expected, "restricted", ["--restrict-output-pC", 0.05], 0.05)
    bim = path_with(prefix, ".bim")
    original_bim = bim.read_text(encoding="utf-8")
    positions = [1000 + 2000 * index for index in range(len(markers))]
    rows = []
    for index, line in enumerate(original_bim.splitlines()):
        fields = line.split()
        fields[3] = str(positions[index])
        rows.append(" ".join(fields))
    bim.write_text("".join(f"{row}\n" for row in rows), encoding="utf-8")
    try:
        for given_indices in ([1, 4], [1, 3, 4]):
            name = f"given_{'_'.join(str(index) for index in given_indices)}"
            given = Path(work) / f"{name}.txt"
            given.write_text("".join(f"rs{index}\n" for index in given_indices), encoding="utf-8")
            expected = {
                wind: expected_conditional(markers, statistics, given_indices, positions, wind) for wind in (1, 2, 100)
            }
            for wind in (1, 2):
                assert any(
                    not math.isclose(
                        expected[wind][index][1],
                        expected[100][index][1],
                        rel_tol=1e-12,
                        abs_tol=1e-15,
                    )
                    for index in expected[wind]
                ), f"--cojo-wind {wind} did not exclude any conditional estimator for {name}"
            for wind in (1, 2, 100):
                check_conditional(
                    given,
                    given_indices,
                    expected[wind],
                    f"{name}/wind_{wind}",
                    ["--cojo-wind", wind],
                    positions=positions,
                )
    finally:
        bim.write_text(original_bim, encoding="utf-8")

    weak = Path(work) / "weak.ma"
    weak.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {stat['freq']:.17g} {0.2 * stat['se']:.17g} {stat['se']:.17g} 0.9 {len(markers[0])}\n"
            for index, stat in enumerate(statistics)
        ),
        encoding="utf-8",
    )
    no_signal = run_legacy(
        gcta,
        Path(work) / "no_signal",
        "cojo",
        ["--bfile", prefix, "--cojo-file", weak, "--cojo-slct", "--cojo-p", 0.05],
        1,
        "Performing stepwise model selection",
    )
    assert "No SNPs have been selected." in no_signal.with_suffix(".log").read_text(encoding="utf-8")
    assert not any(path_with(no_signal, suffix).exists() for suffix in (".jma.cojo", ".ldr.cojo", ".cma.cojo"))

    mixed_statistics = [dict(stat) for stat in statistics]
    bad_frequency = 0.01 if mixed_statistics[2]["freq"] > 0.5 else 0.99
    original_bad_frequency = mixed_statistics[2]["freq"]
    mixed_statistics[2]["freq"] = bad_frequency
    mixed_statistics[3]["freq"] = 1.0 - mixed_statistics[3]["freq"]
    mixed_statistics[3]["refA"] = "G"
    original_flipped_bad_frequency = mixed_statistics[4]["freq"]
    mixed_statistics[4]["freq"] = bad_frequency
    unmatched_stat = {
        "freq": 0.42,
        "beta": 0.37,
        "se": 0.11,
        "p": normal_pvalue(0.37 / 0.11),
        "N": 120,
    }
    mixed_meta = Path(work) / "mixed_qc.ma"
    mixed_lines = ["SNP A1 A2 freq b se p N\n"]
    for index, stat in enumerate(mixed_statistics):
        a1 = "C" if index == 0 else "G" if index in (3, 4) else "A"
        a2 = "A" if index in (3, 4) else "G"
        mixed_lines.append(
            f"rs{index} {a1} {a2} {stat['freq']:.17g} {stat['beta']:.17g} {stat['se']:.17g} "
            f"{stat['p']:.17g} {len(markers[0])}\n"
        )
    mixed_lines.extend(
        [
            "skipBetaNA A G 0.4 NA 0.1 0.5 48\n",
            "skipBetaDot A G 0.4 . 0.1 0.5 48\n",
            "skipSeNA A G 0.4 0.1 NA 0.5 48\n",
            "skipSeDot A G 0.4 0.1 . 0.5 48\n",
            "skipSeZero A G 0.4 0.1 0 0.5 48\n",
            "skipPNA A G 0.4 0.1 0.1 NA 48\n",
            "skipPDot A G 0.4 0.1 0.1 . 48\n",
            "skipNNA A G 0.4 0.1 0.1 0.5 NA\n",
            "skipNDot A G 0.4 0.1 0.1 0.5 .\n",
        ]
    )
    mixed_lines.append(
        f"summaryOnly T C {unmatched_stat['freq']} {unmatched_stat['beta']} {unmatched_stat['se']} "
        f"{unmatched_stat['p']:.17g} {unmatched_stat['N']}\n"
    )
    mixed_meta.write_text("".join(mixed_lines), encoding="utf-8")

    def summary_vp(stat):
        sample_size = stat.get("N", len(markers[0]))
        genotype_variance = 2.0 * stat["freq"] * (1.0 - stat["freq"])
        return genotype_variance * sample_size * stat["se"] ** 2 + genotype_variance * stat[
            "beta"
        ] ** 2 * sample_size / (sample_size - 1.0)

    mixed_valid_statistics = [*mixed_statistics, unmatched_stat]
    mixed_vp = median([summary_vp(stat) for stat in mixed_valid_statistics])
    mixed_gc = median([stat["beta"] ** 2 / stat["se"] ** 2 for stat in mixed_valid_statistics]) / 0.455
    mixed_markers = [list(marker) for marker in markers]
    mixed_markers[3] = [2 - value for value in mixed_markers[3]]
    mixed_expected = expected_conditional(mixed_markers, mixed_statistics, [1], phenotypic_variance=mixed_vp)
    del mixed_expected[0]
    del mixed_expected[2]
    del mixed_expected[4]
    qc_given = Path(work) / "qc_given.txt"
    qc_given.write_text("rs1\n", encoding="utf-8")
    mixed_outputs = check_conditional(
        qc_given,
        [1],
        mixed_expected,
        "mixed_qc",
        ["--cojo-gc"],
        metafile=mixed_meta,
        output_statistics=mixed_statistics,
        gc=mixed_gc,
    )
    for output in mixed_outputs:
        assert path_with(output, ".badsnps").read_text(encoding="utf-8") == ("SNP\tA1\tA2\tRefA\nrs0\tA\tG\tC\n")
        assert path_with(output, ".freq.badsnps").read_text(encoding="utf-8") == (
            "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n"
            f"rs2\tA\tG\t{bad_frequency:.6g}\tA\tG\t{original_bad_frequency:.6g}\n"
            f"rs4\tG\tA\t{bad_frequency:.6g}\tA\tG\t{original_flipped_bad_frequency:.6g}\n"
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "GWAS summary statistics of 13 SNPs read from [" in log
        assert "9 SNPs are matched to the genotype data." in log
        assert "Saving the conditional analysis results of 8 remaining SNPs" in log
        assert (
            "Phenotypic variance estimated from summary statistics of all 13 SNPs: "
            f"{mixed_vp:.6g} (variance of logit for case-control studies)."
        ) in log
        assert f"Genomic inflation factor calculated from 13 SNPs: {mixed_gc:.6g}" in log
        assert "p-values will be adjusted by the genomic control approach." in log
    for suffix in (".badsnps", ".freq.badsnps"):
        assert path_with(mixed_outputs[0], suffix).read_bytes() == path_with(mixed_outputs[1], suffix).read_bytes()

    eof_text = meta.read_text(encoding="utf-8")
    assert eof_text.endswith("\n")
    eof_cases = (("with_final_newline", eof_text, 12), ("without_final_newline", eof_text[:-1], 11))
    for name, text, read_count in eof_cases:
        eof_meta = Path(work) / f"{name}.ma"
        eof_meta.write_text(text, encoding="utf-8")
        eof_vp = median([summary_vp(stat) for stat in statistics[:read_count]])
        eof_expected = expected_conditional(markers, statistics, [1], phenotypic_variance=eof_vp)
        if read_count == 11:
            del eof_expected[11]
        eof_outputs = check_conditional(qc_given, [1], eof_expected, f"eof/{name}", metafile=eof_meta)
        for output in eof_outputs:
            log = output.with_suffix(".log").read_text(encoding="utf-8")
            assert f"GWAS summary statistics of {read_count} SNPs read from [" in log
            assert f"{read_count} SNPs are matched to the genotype data." in log
            assert f"Saving the conditional analysis results of {read_count - 1} remaining SNPs" in log
            assert (
                f"Phenotypic variance estimated from summary statistics of all {read_count} SNPs: "
                f"{eof_vp:.6g} (variance of logit for case-control studies)."
            ) in log

    unmatched = Path(work) / "unmatched.txt"
    unmatched.write_text("notPresent\n", encoding="utf-8")
    error_work = Path(work) / "errors"
    expect_error(
        gcta,
        error_work,
        "unmatched_conditional",
        [
            "--bfile",
            prefix.resolve(),
            "--cojo-file",
            meta.resolve(),
            "--cojo-cond",
            unmatched.resolve(),
            "--out",
            (error_work / "unmatched").resolve(),
        ],
    )
    console = (error_work / "unmatched_conditional.console").read_text(encoding="utf-8")
    assert "none of the given SNPs can be matched to the genotype and summary data." in console

    bad_header = Path(work) / "bad_header.ma"
    bad_header.write_text("SNP A1 A2 freq b se\n", encoding="utf-8")
    expect_error(
        gcta,
        error_work,
        "short_header",
        [
            "--bfile",
            prefix.resolve(),
            "--cojo-file",
            bad_header.resolve(),
            "--cojo-cond",
            qc_given.resolve(),
            "--out",
            (error_work / "short_header").resolve(),
        ],
    )
    console = (error_work / "short_header.console").read_text(encoding="utf-8")
    assert f"Error: format error in the input file [{bad_header.resolve()}]." in console

    invalid_n = Path(work) / "invalid_n.ma"
    invalid_n_line = "rs0 A G 0.5 0.1 0.2 0.5 9"
    invalid_n.write_text(f"SNP A1 A2 freq b se p N\n{invalid_n_line}\n", encoding="utf-8")
    expect_error(
        gcta,
        error_work,
        "invalid_sample_size",
        [
            "--bfile",
            prefix.resolve(),
            "--cojo-file",
            invalid_n.resolve(),
            "--cojo-cond",
            qc_given.resolve(),
            "--out",
            (error_work / "invalid_sample_size").resolve(),
        ],
    )
    console = (error_work / "invalid_sample_size.console").read_text(encoding="utf-8")
    assert f'Error: invalid sample size in line:\n"{invalid_n_line}"' in console

    # An exact-duplicate rs0/rs1 given list is rejected during initialization,
    # after the given-SNP summary is written but before any conditional output.
    collinear_prefix, collinear_summary, _, _ = make_collinear_fixture(work)
    collinear_given = Path(work) / "collinear_given.txt"
    collinear_given.write_text("rs0\nrs1\n", encoding="utf-8")
    expect_error(
        gcta,
        error_work,
        "collinear_conditional",
        [
            "--bfile",
            collinear_prefix.resolve(),
            "--cojo-file",
            collinear_summary.resolve(),
            "--cojo-cond",
            collinear_given.resolve(),
            "--cojo-collinear",
            0.9,
            "--cojo-wind",
            100,
            "--out",
            (error_work / "collinear_conditional").resolve(),
        ],
    )
    console = (error_work / "collinear_conditional.console").read_text(encoding="utf-8")
    assert (
        "Error: there is a collinearity problem of the given list of SNPs.\n"
        "You can try the option --cojo-slct to remove one of each pair of highly correlated SNPs."
    ) in console
    assert not path_with(error_work / "collinear_conditional", ".cma.cojo").exists()


def expected_sblup(markers, statistics, lambda_value):
    sample_count = len(markers[0])
    variances = []
    for stat in statistics:
        genotype_variance = 2.0 * stat["freq"] * (1.0 - stat["freq"])
        variances.append(
            genotype_variance * sample_count * stat["se"] ** 2
            + genotype_variance * stat["beta"] ** 2 * sample_count / (sample_count - 1.0)
        )
    phenotypic_variance = median(variances)
    msx = [2.0 * stat["freq"] * (1.0 - stat["freq"]) for stat in statistics]
    nd = [
        (phenotypic_variance - msx[index] * stat["beta"] ** 2) / (msx[index] * stat["se"] ** 2) + 1.0
        for index, stat in enumerate(statistics)
    ]
    centered = []
    msx_b = []
    for marker in markers:
        mu = sum(marker) / sample_count
        values = [value - mu for value in marker]
        centered.append(values)
        msx_b.append(sum(value * value for value in values) / sample_count)

    size = len(markers)
    matrix = [[0.0] * size for _ in range(size)]
    for index in range(size):
        matrix[index][index] = sample_count + lambda_value
    for first in range(size):
        for second in range(first + 1, size):
            correlation = (
                sum(
                    row_value * vector_value
                    for row_value, vector_value in zip(centered[first], centered[second], strict=False)
                )
                / sample_count
            )
            correlation /= math.sqrt(msx_b[first] * msx_b[second])
            value = (
                correlation
                * min(nd[first], nd[second])
                * math.sqrt(msx[first] * msx[second] / (msx_b[first] * msx_b[second]))
            )
            matrix[first][second] = matrix[second][first] = value
    xty = [math.sqrt(msx[index]) * sample_count * statistics[index]["beta"] for index in range(size)]
    inverse = invert_matrix(matrix)
    joint = [
        sum(row_value * vector_value for row_value, vector_value in zip(row, xty, strict=False)) for row in inverse
    ]
    return [joint[index] / math.sqrt(msx[index]) for index in range(size)]


def scenario_cojo_sblup(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)
    expected = expected_sblup(markers, statistics, 100)
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "sblup",
            ["--bfile", prefix, "--cojo-file", meta, "--cojo-sblup", 100],
            threads,
            "Estimating the joint effects of all SNPs",
        )
        rows = read_table(path_with(output, ".sblup.cojo"))
        assert len(rows) == len(statistics)
        for index, row in enumerate(rows):
            assert row[:2] == [f"rs{index}", "A"]
            assert_close(float(row[2]), statistics[index]["beta"], "SBLUP marginal beta")
            assert_close(float(row[3]), expected[index], f"SBLUP joint effect {index}")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".sblup.cojo",))


def write_snp_sets(work):
    sets = Path(work) / "sets.txt"
    sets.write_text(
        "SET1 rs1 rs2 rs2 rs3 rsMissing END\nSET2 rs4 rs5 END\nSINGLE rs9 END\nEMPTY rsMissing END\n",
        encoding="utf-8",
    )
    return sets


def scenario_fastbat_set(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)
    sets = write_snp_sets(work)
    groups = (("SET1", (1, 2, 3)), ("SET2", (4, 5)), ("SINGLE", (9,)))
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "fastbat",
            [
                "--bfile",
                prefix,
                "--fastBAT",
                meta,
                "--fastBAT-set-list",
                sets,
                "--fastBAT-write-snpset",
                "--fastBAT-ld-cutoff",
                0.9,
                "--fastBAT-wind",
                50,
            ],
            threads,
            "Running fastBAT analysis",
        )
        rows = read_table(path_with(output, ".fastbat"))
        assert rows[0] == ["Set", "No.SNPs", "Chisq(Obs)", "Pvalue", "TopSNP.Pvalue", "TopSNP"]
        assert len(rows) == len(groups) + 1
        for row, (name, indices) in zip(rows[1:], groups, strict=False):
            assert row[0] == name and row[1] == str(len(indices))
            assert_close(float(row[2]), sum(statistics[index]["chisq"] for index in indices), "fastBAT chisq")
            best = min(indices, key=lambda index: statistics[index]["p"])
            assert_close(float(row[4]), statistics[best]["p"], "fastBAT top p")
            assert row[5] == f"rs{best}"
            if len(indices) == 1:
                assert_close(float(row[3]), statistics[indices[0]]["p"], "fastBAT singleton p")
            else:
                count, chisq, pvalue = expected_fastbat(markers, statistics, indices, math.sqrt(0.9))
                assert row[1] == str(count)
                assert_close(float(row[2]), chisq, f"{name} fastBAT weighted chisq")
                assert_close(float(row[3]), pvalue, f"{name} fastBAT weighted p")
        assert path_with(output, ".snpset").read_text(encoding="utf-8") == (
            "SET1\nrs1\nrs2\nrs3\nEND\n\nSET2\nrs4\nrs5\nEND\n\n"
        )
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".fastbat", ".snpset"))

    pair = (9, 10)
    pair_rsq = correlation(markers[pair[0]], markers[pair[1]]) ** 2
    assert pair_rsq > 0.1
    pair_sets = Path(work) / "pruned_set.txt"
    pair_sets.write_text("PRUNED rs9 rs10 END\n", encoding="utf-8")
    pruned_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruned" / f"threads_{threads}",
            "fastbat",
            [
                "--bfile",
                prefix,
                "--fastBAT",
                meta,
                "--fastBAT-set-list",
                pair_sets,
                "--fastBAT-write-snpset",
                "--fastBAT-ld-cutoff",
                0.1,
            ],
            threads,
            "Running fastBAT analysis",
        )
        rows = read_table(path_with(output, ".fastbat"))
        assert len(rows) == 2 and rows[1][0] == "PRUNED"
        count, chisq, pvalue = expected_fastbat(markers, statistics, (9, 10), 0.1)
        assert rows[1][1] == str(count)
        assert_close(float(rows[1][2]), chisq, "pruned fastBAT chisq")
        assert_close(float(rows[1][3]), pvalue, "pruned fastBAT weighted p")
        assert_close(float(rows[1][4]), statistics[10]["p"], "pruned fastBAT top p")
        assert rows[1][5] == "rs10"
        assert path_with(output, ".snpset").read_text(encoding="utf-8") == "PRUNED\nrs9\nEND\n\n"
        pruned_outputs.append(output)
    compare_suffixes(pruned_outputs[0], pruned_outputs[1], (".fastbat", ".snpset"))


def scenario_fastbat_seg(gcta, work):
    prefix, _, meta, statistics = make_summary_fixture(work)
    positions = [1000 + 20000 * (index // 3) + index % 3 for index in range(len(statistics))]
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {positions[index]} A G\n" for index in range(len(statistics))),
        encoding="utf-8",
    )
    groups = tuple(tuple(range(start, start + 3)) for start in range(0, len(statistics), 3))
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "segment",
            ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-seg", 10, "--fastBAT-write-snpset"],
            threads,
            "Running fastBAT analysis at genomic segments",
        )
        rows = read_table(path_with(output, ".seg.fastbat"))
        assert rows[0] == ["Chr", "Start", "End", "No.SNPs", "Chisq(Obs)", "Pvalue", "TopSNP.Pvalue", "TopSNP"]
        assert len(rows) == len(groups) + 1
        expected_snpsets = []
        for segment, (row, indices) in enumerate(zip(rows[1:], groups, strict=False)):
            assert row[:4] == ["1", str(positions[indices[0]]), str(positions[indices[-1]]), str(len(indices))]
            assert_close(float(row[4]), sum(statistics[index]["chisq"] for index in indices), "segment chisq")
            best = min(indices, key=lambda index: statistics[index]["p"])
            assert_close(float(row[6]), statistics[best]["p"], "segment top p")
            assert row[7] == f"rs{best}"
            assert 0.0 < float(row[5]) < 1.0
            expected_snpsets.append(
                f"SEG{segment}:{positions[indices[0]]}-{positions[indices[-1]]}\n"
                + "".join(f"rs{index}\n" for index in indices)
                + "END\n\n"
            )
        assert path_with(output, ".seg.snpset").read_text(encoding="utf-8") == "".join(expected_snpsets)
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".seg.fastbat", ".seg.snpset"))

    positions = [1000, 1001, 1002, 20000, 20001, 40000, 100, 101, 102, 70000, 70001, 70002]
    chromosomes = [1] * 6 + [2] * 6
    prefix.with_suffix(".bim").write_text(
        "".join(f"{chromosomes[index]} rs{index} 0 {positions[index]} A G\n" for index in range(len(statistics))),
        encoding="utf-8",
    )
    groups = ((0, 1, 2), (3, 4), (5,), (6, 7, 8), (9, 10, 11))
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "boundary" / f"threads_{threads}",
            "segment",
            ["--bfile", prefix, "--fastBAT", meta, "--fastBAT-seg", 10, "--fastBAT-write-snpset"],
            threads,
            "Running fastBAT analysis at genomic segments",
        )
        rows = read_table(path_with(output, ".seg.fastbat"))
        assert len(rows) == len(groups) + 1
        expected_snpsets = []
        for segment, (row, indices) in enumerate(zip(rows[1:], groups, strict=False)):
            assert row[:4] == [
                str(chromosomes[indices[0]]),
                str(positions[indices[0]]),
                str(positions[indices[-1]]),
                str(len(indices)),
            ]
            assert_close(float(row[4]), sum(statistics[index]["chisq"] for index in indices), "boundary segment chisq")
            best = min(indices, key=lambda index: statistics[index]["p"])
            assert_close(float(row[6]), statistics[best]["p"], "boundary segment top p")
            assert row[7] == f"rs{best}"
            assert 0.0 < float(row[5]) < 1.0
            if len(indices) > 1:
                expected_snpsets.append(
                    f"SEG{segment}:{positions[indices[0]]}-{positions[indices[-1]]}\n"
                    + "".join(f"rs{index}\n" for index in indices)
                    + "END\n\n"
                )
        assert path_with(output, ".seg.snpset").read_text(encoding="utf-8") == "".join(expected_snpsets)
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".seg.fastbat", ".seg.snpset"))


def symmetric_eigen(matrix):
    size = len(matrix)
    if size == 1:
        return [matrix[0][0]], [[1.0]]
    values = [row[:] for row in matrix]
    vectors = [[float(row == column) for column in range(size)] for row in range(size)]
    for _ in range(100):
        first, second = max(
            ((row, column) for row in range(size) for column in range(row + 1, size)),
            key=lambda pair: abs(values[pair[0]][pair[1]]),
        )
        if abs(values[first][second]) < 1e-12:
            break
        theta = (values[second][second] - values[first][first]) / (2.0 * values[first][second])
        tangent = (1.0 if theta >= 0.0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
        cosine = 1.0 / math.sqrt(tangent * tangent + 1.0)
        sine = tangent * cosine
        diagonal_first = values[first][first]
        diagonal_second = values[second][second]
        off_diagonal = values[first][second]
        values[first][first] = diagonal_first - tangent * off_diagonal
        values[second][second] = diagonal_second + tangent * off_diagonal
        values[first][second] = values[second][first] = 0.0
        for index in range(size):
            if index in (first, second):
                continue
            old_first = values[index][first]
            old_second = values[index][second]
            values[index][first] = values[first][index] = cosine * old_first - sine * old_second
            values[index][second] = values[second][index] = sine * old_first + cosine * old_second
        for index in range(size):
            old_first = vectors[index][first]
            old_second = vectors[index][second]
            vectors[index][first] = cosine * old_first - sine * old_second
            vectors[index][second] = sine * old_first + cosine * old_second
    order = sorted(range(size), key=lambda index: values[index][index])
    return [values[index][index] for index in order], [[vectors[row][index] for index in order] for row in range(size)]


def chi_square_upper(value, degrees):
    assert degrees in (1, 2, 3)
    if degrees == 1:
        return math.erfc(math.sqrt(value / 2.0))
    if degrees == 2:
        return math.exp(-value / 2.0)
    return math.erfc(math.sqrt(value / 2.0)) + math.sqrt(2.0 * value / math.pi) * math.exp(-value / 2.0)


def gamma_upper(shape, value):
    if value < 0.0 or shape <= 0.0:
        return -9.0
    if value == 0.0:
        return 1.0
    if value < shape + 1.0:
        term = 1.0 / shape
        total = term
        for index in range(1, 1000):
            term *= value / (shape + index)
            total += term
            if abs(term) < abs(total) * 1e-12:
                break
        return 1.0 - total * math.exp(-value + shape * math.log(value) - math.lgamma(shape))
    tiny = 1e-300
    numerator = value + 1.0 - shape
    denominator = 1.0 / tiny
    ratio = 1.0 / numerator
    result = ratio
    for index in range(1, 1000):
        factor = -index * (index - shape)
        numerator += 2.0
        ratio = factor * ratio + numerator
        if abs(ratio) < tiny:
            ratio = tiny
        denominator = numerator + factor / denominator
        if abs(denominator) < tiny:
            denominator = tiny
        ratio = 1.0 / ratio
        delta = ratio * denominator
        result *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return math.exp(-value + shape * math.log(value) - math.lgamma(shape)) * result


def normal_upper(value):
    z_score = -value if value > 0.0 else value
    t_value = 1.0 / (1.0 + 0.2316419 * abs(z_score))
    density = math.exp(-0.5 * z_score * z_score) / 2.50662827463
    tail_probability = (
        density
        * t_value
        * (
            0.31938153
            + t_value * (-0.356563782 + t_value * (1.781477937 + t_value * (-1.821255978 + 1.330274429 * t_value)))
        )
    )
    return tail_probability if value >= 0.0 else 1.0 - tail_probability


def weighted_chi_square_upper(value, eigenvalues):
    largest = max(eigenvalues)
    if largest <= 0.0:
        return 2.0
    weights = [value / largest for value in eigenvalues]
    observed = value / largest
    minimum = min(weights)
    if minimum < 0.0:
        lower = 0.499995 / minimum
    elif observed > sum(weights):
        lower = -0.01
    else:
        lower = -0.5 * len(weights) / observed
    upper = 0.499995 / max(weights)

    def first(zeta):
        return sum(weight / (1.0 - 2.0 * zeta * weight) for weight in weights) - observed

    lower_value = first(lower)
    upper_value = first(upper)
    if lower_value * upper_value >= 0.0:
        zeta = lower if lower_value < upper_value else upper
    else:
        zeta = (lower + upper) / 2.0
        for _ in range(200):
            zeta = (lower + upper) / 2.0
            middle = first(zeta)
            if abs(middle) < 1e-12 or upper - lower < 1e-12:
                break
            if lower_value * middle < 0.0:
                upper = zeta
                upper_value = middle
            else:
                lower = zeta
                lower_value = middle

    pvalue = 2.0
    if zeta <= upper + 9.0 and abs(zeta) >= 1e-4:
        cumulant = -0.5 * sum(math.log(1.0 - 2.0 * zeta * weight) for weight in weights)
        second = 2.0 * sum((weight / (1.0 - 2.0 * zeta * weight)) ** 2 for weight in weights)
        sign = -1.0 if zeta < 0.0 else 1.0
        chi_value = sign * math.sqrt(2.0 * (zeta * observed - cumulant))
        scale_value = zeta * math.sqrt(second)
        pvalue = normal_upper(chi_value + math.log(scale_value / chi_value) / chi_value)
    if pvalue <= 1.0:
        return pvalue
    total = sum(weights)
    if abs(total) < 1e-12:
        return 2.0
    square_total = sum(weight * weight for weight in weights)
    scale = square_total / total
    degrees = total * total / square_total
    return gamma_upper(degrees / 2.0, observed / scale / 2.0)


def remove_correlated_pairs(matrix, cutoff):
    first = []
    second = []
    for row in range(len(matrix)):
        for column in range(row):
            if abs(matrix[row][column]) > cutoff:
                first.append(row)
                second.append(column)
    counts = {index: first.count(index) + second.count(index) for index in set(first + second)}
    for index in range(len(first)):
        if counts[first[index]] < counts[second[index]]:
            first[index], second[index] = second[index], first[index]
    return sorted(set(first))


def expected_fastbat(markers, statistics, indices, cutoff):
    matrix = [[correlation(markers[first], markers[second]) for second in indices] for first in indices]
    removed = set(remove_correlated_pairs(matrix, cutoff)) if cutoff < 1.0 else set()
    retained = [index for index in range(len(indices)) if index not in removed]
    reduced = [[matrix[first][second] for second in retained] for first in retained]
    eigenvalues, _ = symmetric_eigen(reduced)
    chisq = sum(statistics[indices[index]]["chisq"] for index in retained)
    if len(retained) == 1 and chisq == 0.0:
        return len(retained), chisq, 1.0
    return len(retained), chisq, weighted_chi_square_upper(chisq, eigenvalues)


def combine_mbat_pvalues(first, second):
    values = [first, second]
    small = [False, False]
    for index in range(2):
        if values[index] == 1.0:
            values[index] = 1.0 - 1e-16
        small[index] = values[index] < 1e-16
    if sum(small) == 0:
        statistic = sum(math.tan((0.5 - value) * math.pi) for value in values)
    elif sum(small) == 1:
        index = int(small[1])
        statistic = 1.0 / values[index] / math.pi + math.tan((0.5 - values[1 - index]) * math.pi)
    else:
        statistic = sum(1.0 / value / math.pi for value in values)
    statistic /= 2.0
    if statistic > 1e15:
        return 1.0 / statistic / math.pi
    return 0.5 - math.atan(statistic) / math.pi


def expected_mbat(markers, statistics, indices, gamma):
    matrix = [[correlation(markers[first], markers[second]) for second in indices] for first in indices]
    eigenvalues, eigenvectors = symmetric_eigen(matrix)
    size = len(indices)
    cumulative = [0.0] * size
    component_index = size - 1
    cumulative[component_index] = eigenvalues[component_index]
    total = eigenvalues[component_index]
    component_index -= 1
    while eigenvalues[component_index] > 1e-10:
        total += eigenvalues[component_index]
        cumulative[component_index] = eigenvalues[component_index] + cumulative[component_index + 1]
        component_index -= 1
        if component_index < 0:
            break
    cumulative = [value / total for value in cumulative]
    found = False
    for reverse in range(component_index + 1, size):
        if gamma >= cumulative[reverse]:
            reverse -= 1
            found = True
            break
    if not found:
        reverse = size - 1
    selected = list(range(reverse, size))
    zscores = [statistics[index]["beta"] / statistics[index]["se"] for index in indices]
    chisq = 0.0
    for column in selected:
        projection = sum(eigenvectors[row][column] * zscores[row] for row in range(size))
        chisq += projection * projection / eigenvalues[column]
    count = len(selected)
    p_mbat = chi_square_upper(chisq, count)
    return count, chisq, p_mbat


def assert_mbat_singleton(row, stat):
    chisq = stat["chisq"] / 0.9999997
    p_mbat = normal_pvalue(math.sqrt(chisq))
    cct = 0.5 * (math.tan((0.5 - p_mbat) * math.pi) + math.tan((0.5 - stat["p"]) * math.pi))
    combined = 0.5 - math.atan(cct) / math.pi
    assert row[4] == "1"
    assert_close(float(row[5]), chisq, "mBAT singleton chisq")
    assert_close(float(row[6]), combined, "mBAT singleton combined p")
    assert_close(float(row[7]), p_mbat, "mBAT singleton p")
    assert_close(float(row[8]), stat["chisq"], "mBAT singleton fastBAT chisq")
    assert_close(float(row[9]), stat["p"], "mBAT singleton fastBAT p")


def scenario_mbat_set(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)
    sets = write_snp_sets(work)
    groups = (("SET1", (1, 2, 3)), ("SET2", (4, 5)), ("SINGLE", (9,)))
    outputs = {}
    compact_outputs = {}
    for threads in (1, 4):
        common = [
            "--bfile",
            prefix,
            "--mBAT-combo",
            meta,
            "--mBAT-set-list",
            sets,
            "--mBAT-write-snpset",
            "--mBAT-svd-gamma",
            0.9,
            "--mBAT-wind",
            50,
        ]
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "mbat",
            [*common, "--mBAT-print-all-p"],
            threads,
            "Running mBAT-combo analysis",
        )
        rows = read_table(path_with(output, ".set.assoc.mbat"))
        assert rows[0] == [
            "Set",
            "No.SNPs",
            "TopSNP",
            "TopSNP_Pvalue",
            "No.Eigenvalues",
            "Chisq_mBAT",
            "P_mBATcombo",
            "P_mBAT",
            "Chisq_fastBAT",
            "P_fastBAT",
        ]
        assert len(rows) == len(groups) + 1
        for row, (name, indices) in zip(rows[1:], groups, strict=False):
            assert row[0] == name and row[1] == str(len(indices))
            best = min(indices, key=lambda index: statistics[index]["p"])
            assert row[2] == f"rs{best}"
            assert_close(float(row[3]), statistics[best]["p"], "mBAT top p")
            assert 1 <= int(row[4]) <= len(indices)
            assert float(row[5]) > 0.0 and 0.0 < float(row[6]) < 1.0
            assert_close(float(row[8]), sum(statistics[index]["chisq"] for index in indices), "mBAT fastBAT chisq")
            if len(indices) == 1:
                assert_mbat_singleton(row, statistics[indices[0]])
            else:
                count, chisq, p_mbat = expected_mbat(markers, statistics, indices, 0.9)
                _, _, fastbat_p = expected_fastbat(markers, statistics, indices, math.sqrt(0.9))
                assert int(row[4]) == count
                assert_close(float(row[5]), chisq, f"{name} mBAT chisq")
                assert_close(float(row[6]), combine_mbat_pvalues(p_mbat, fastbat_p), f"{name} mBAT combined p")
                assert_close(float(row[7]), p_mbat, f"{name} mBAT p")
                assert_close(float(row[9]), fastbat_p, f"{name} fastBAT weighted p")
        assert path_with(output, ".set.snpset.mbat").read_text(encoding="utf-8") == (
            "SET1\nrs1\nrs2\nrs3\nEND\n\nSET2\nrs4\nrs5\nEND\n\n"
        )
        outputs[threads] = output

        compact = run_legacy(
            gcta,
            Path(work) / "compact" / f"threads_{threads}",
            "mbat",
            common,
            threads,
            "Running mBAT-combo analysis",
        )
        compact_rows = read_table(path_with(compact, ".set.assoc.mbat"))
        assert compact_rows[0] == [
            "Set",
            "No.SNPs",
            "TopSNP",
            "TopSNP_Pvalue",
            "No.Eigenvalues",
            "Chisq_mBAT",
            "P_mBATcombo",
        ]
        assert compact_rows[1:] == [row[:7] for row in rows[1:]]
        compact_outputs[threads] = compact
    compare_suffixes(outputs[1], outputs[4], (".set.assoc.mbat", ".set.snpset.mbat"))
    compare_suffixes(compact_outputs[1], compact_outputs[4], (".set.assoc.mbat", ".set.snpset.mbat"))

    pair_rsq = correlation(markers[9], markers[10]) ** 2
    assert pair_rsq > 0.1
    pair_sets = Path(work) / "pruned_set.txt"
    pair_sets.write_text("PRUNED rs9 rs10 END\n", encoding="utf-8")
    pruned_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "pruned" / f"threads_{threads}",
            "mbat",
            [
                "--bfile",
                prefix,
                "--mBAT-combo",
                meta,
                "--mBAT-set-list",
                pair_sets,
                "--mBAT-write-snpset",
                "--mBAT-svd-gamma",
                0.9,
                "--mBAT-print-all-p",
                "--fastBAT-ld-cutoff",
                0.1,
            ],
            threads,
            "Running mBAT-combo analysis",
        )
        rows = read_table(path_with(output, ".set.assoc.mbat"))
        assert len(rows) == 2 and rows[1][0] == "PRUNED"
        assert rows[1][1] == "2"
        assert rows[1][2] == "rs10"
        assert_close(float(rows[1][3]), statistics[10]["p"], "pruned mBAT top p")
        count, chisq, p_mbat = expected_mbat(markers, statistics, (9, 10), 0.9)
        _, _, fastbat_p = expected_fastbat(markers, statistics, (9, 10), 0.1)
        assert int(rows[1][4]) == count
        assert_close(float(rows[1][5]), chisq, "pruned mBAT chisq")
        assert_close(float(rows[1][8]), statistics[9]["chisq"], "pruned mBAT fastBAT chisq")
        assert_close(float(rows[1][9]), fastbat_p, "pruned fastBAT weighted p")
        assert_close(float(rows[1][6]), combine_mbat_pvalues(p_mbat, fastbat_p), "pruned mBAT combined p")
        assert_close(float(rows[1][7]), p_mbat, "pruned mBAT p")
        assert path_with(output, ".set.snpset.mbat").read_text(encoding="utf-8") == ("PRUNED\nrs9\nrs10\nEND\n\n")
        pruned_outputs.append(output)
    compare_suffixes(pruned_outputs[0], pruned_outputs[1], (".set.assoc.mbat", ".set.snpset.mbat"))


def write_eigen_files(work, sample_count):
    prefix = Path(work) / "pcs"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.with_suffix(".eigenval").write_text("2\n1\n", encoding="utf-8")
    prefix.with_suffix(".eigenvec").write_text(
        "".join(
            f"F1 I{index} {math.cos(index + 1):.17g} {math.sin(index + 1):.17g}\n" for index in range(sample_count)
        ),
        encoding="utf-8",
    )
    return prefix


def run_pc_adjust(
    gcta,
    work,
    name,
    prefix,
    pcs,
    target,
    covariate,
    threads=1,
    wind=10000,
    target_extra=None,
    additional_covariates=(),
):
    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    file_list = case / "pcadjust.txt"
    target_line = str(target.resolve())
    if target_extra is not None:
        target_line += f" {target_extra}"
    lines = [target_line, str(covariate.resolve())]
    lines.extend(str(summary.resolve()) for summary in additional_covariates)
    file_list.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return run_legacy(
        gcta,
        case,
        "pcadj",
        ["--bfile", prefix, "--gwas-adj-pc", file_list, "--gwas-adj-pc-wind", wind, "--pc-loading", pcs],
        threads,
        "PC1, bxy =",
    )


PC_ADJUST_MISSING_FREQUENCY_ERROR = (
    "there are too many SNPs without allele frequencies. Please check the GWAS summary data."
)

PC_ADJUST_FREQUENCY_ERROR = (
    "there are too many SNPs that have large difference in allele frequency. Please check the GWAS summary data."
)


def run_pc_adjust_error(
    gcta,
    work,
    name,
    prefix,
    pcs,
    target,
    covariate=None,
    threads=1,
    wind=10000,
    additional_covariates=(),
):
    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    file_list = case / "pcadjust.txt"
    summaries = [target]
    if covariate is not None:
        summaries.append(covariate)
    summaries.extend(additional_covariates)
    file_list.write_text("".join(f"{summary.resolve()}\n" for summary in summaries), encoding="utf-8")
    output = (case / "pcadj").resolve()
    expect_error(
        gcta,
        case,
        "pcadj",
        [
            "--bfile",
            prefix.resolve(),
            "--gwas-adj-pc",
            file_list.resolve(),
            "--gwas-adj-pc-wind",
            wind,
            "--pc-loading",
            pcs.resolve(),
            "--out",
            output,
        ],
        threads=threads,
    )
    return output, (case / "pcadj.console").read_text(encoding="utf-8")


def assert_no_pc_adjust_outputs(output):
    assert not path_with(output, ".pcadj.cma").exists()
    for suffix in (".badsnps", ".miss_freq.badsnps", ".freq.badsnps"):
        assert not path_with(output, suffix).exists(), f"Unexpected PC-adjust artifact {suffix}"


# Six two-SNP windows for the sliding-window run: SNP indices, chromosome, bp.
PC_ADJUST_WINDOWS = (
    ((0, 1), 1, 1000),
    ((2, 3), 1, 2000),
    ((4, 5), 1, 3000),
    ((6, 7), 2, 1000),
    ((8, 9), 2, 2000),
    ((10, 11), 2, 3000),
)

# Regions of those windows: each is the window plus at most its neighbouring
# windows on the same chromosome. The legacy scan treats every boundary as a
# chromosome end after the first chromosome, so the chr2 windows have no
# previous window.
PC_ADJUST_WINDOW_REGIONS = (
    (0, 1, 2, 3),
    (0, 1, 2, 3, 4, 5),
    (2, 3, 4, 5),
    (6, 7, 8, 9),
    (8, 9, 10, 11),
    (10, 11),
)


def write_windowed_pc_prefix(source, destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".bed", ".fam"):
        shutil.copyfile(path_with(source, suffix), path_with(destination, suffix))
    layout = {}
    for window, chromosome, position in PC_ADJUST_WINDOWS:
        for index in window:
            layout[index] = (chromosome, position)
    bim_lines = []
    map_lines = []
    for index, line in enumerate(path_with(source, ".bim").read_text(encoding="utf-8").splitlines()):
        fields = line.split()
        chromosome, position = layout[index]
        fields[0] = str(chromosome)
        fields[3] = str(position)
        bim_lines.append(" ".join(fields))
        map_lines.append(f"{chromosome} {fields[1]} 0 {position}")
    path_with(destination, ".bim").write_text("\n".join(bim_lines) + "\n", encoding="utf-8")
    path_with(destination, ".map").write_text("\n".join(map_lines) + "\n", encoding="utf-8")


def expected_pc_adjust(markers, statistics, covariate_stats_list, regions=None, eigenvalues=(2.0,)):
    sample_count = len(markers[0])
    count = len(statistics)
    frequencies = [stat["freq"] for stat in statistics]
    target_beta = [stat["beta"] for stat in statistics]
    target_se = [stat["se"] for stat in statistics]
    heritability = [2.0 * frequency * (1.0 - frequency) for frequency in frequencies]
    covariate_beta = [[stat[0] for stat in covariate_stats] for covariate_stats in covariate_stats_list]
    covariate_se = [[stat[1] for stat in covariate_stats] for covariate_stats in covariate_stats_list]
    assert len(covariate_stats_list) == len(eigenvalues)

    def trait_variance(beta, se):
        return median(
            heritability[index] * beta[index] * beta[index] + heritability[index] * sample_count * se[index] * se[index]
            for index in range(count)
        )

    def reestimated_n(variance, beta, se):
        return [
            (variance - heritability[index] * beta[index] * beta[index]) / (heritability[index] * se[index] * se[index])
            + 1.0
            for index in range(count)
        ]

    target_n = reestimated_n(trait_variance(target_beta, target_se), target_beta, target_se)
    # The fixture uses the same frequencies in every summary and the reference
    # sample and N=48 everywhere, so all per-summary Vp and per-SNP N estimates
    # share the target h_i and sample size. Distinct per-summary frequencies
    # and sample sizes are not covered.
    covariate_n = [
        reestimated_n(trait_variance(beta, se), beta, se)
        for beta, se in zip(covariate_beta, covariate_se, strict=False)
    ]
    n_o = [median(sample_size) for sample_size in covariate_n]
    # The marker count is the covariate intersection size; the fixture shares
    # all 12 SNP IDs across the target and every covariate.
    marker_count = count
    bxy = [
        sum(
            heritability[index] * covariate_beta[k][index] * target_beta[index] * covariate_n[k][index]
            for index in range(count)
        )
        * n_o[k]
        / (marker_count * eigenvalues[k])
        for k in range(len(covariate_stats_list))
    ]
    delta = [
        sum(
            math.sqrt(heritability[index]) * covariate_beta[k][index] * covariate_n[k][index] * bxy[k] / eigenvalues[k]
            for k in range(len(covariate_stats_list))
        )
        for index in range(count)
    ]
    delta2 = [
        sum(
            math.sqrt(heritability[index]) * covariate_beta[k][index] * covariate_n[k][index] / eigenvalues[k]
            for k in range(len(covariate_stats_list))
        )
        for index in range(count)
    ]

    means = [sum(marker) / sample_count for marker in markers]
    msx = [
        sum((value - means[index]) ** 2 for value in marker) / (sample_count - 1)
        for index, marker in enumerate(markers)
    ]
    standardized = [
        [(value - means[index]) / math.sqrt(msx[index]) for value in marker] for index, marker in enumerate(markers)
    ]
    covariance = [
        [
            sum(standardized[row][sample] * standardized[column][sample] for sample in range(sample_count))
            / (sample_count - 1)
            for column in range(count)
        ]
        for row in range(count)
    ]

    if regions is None:
        regions = [tuple(range(count))] * count
    expected = {}
    for index in range(count):
        region = regions[index]
        scale = math.sqrt(msx[index])
        b_c = target_beta[index] - sum(covariance[index][other] * delta[other] for other in region) / scale / len(
            region
        )
        b_zx = sum(covariance[index][other] * delta2[other] for other in region) / scale / len(region)
        expected[index] = (target_n[index], b_c, b_zx)
    return expected


def assert_pc_adjust_output(output, statistics, retained_indices=None, expected=None):
    if retained_indices is None:
        retained_indices = range(len(statistics))
    rows = read_table(path_with(output, ".pcadj.cma"))
    assert rows[0] == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N", "bC", "bzx"]
    assert len(rows) == len(retained_indices) + 1
    changed = False
    for index, row in zip(retained_indices, rows[1:], strict=False):
        assert row[:3] == [f"rs{index}", "A", "G"]
        assert_close(float(row[3]), statistics[index]["freq"], "PC-adjust frequency")
        assert_close(float(row[4]), statistics[index]["beta"], "PC-adjust original beta")
        assert_close(float(row[5]), statistics[index]["se"], "PC-adjust original SE")
        assert_close(float(row[6]), statistics[index]["p"], "PC-adjust original p")
        if expected is None:
            assert all(math.isfinite(float(row[column])) for column in (7, 8, 9))
            assert float(row[7]) > 0.0
            changed |= not math.isclose(float(row[8]), statistics[index]["beta"], rel_tol=1e-4, abs_tol=1e-6)
        else:
            expected_n, expected_bc, expected_bzx = expected[index]
            assert_close(float(row[7]), expected_n, f"PC-adjust N {index}")
            assert_close(float(row[8]), expected_bc, f"PC-adjust bC {index}")
            assert_close(float(row[9]), expected_bzx, f"PC-adjust bzx {index}")
    if expected is None:
        assert changed


def write_reversed_summary(source, destination, snp_index):
    lines = source.read_text(encoding="utf-8").splitlines()
    fields = lines[snp_index + 1].split()
    fields[1], fields[2] = fields[2], fields[1]
    fields[3] = f"{1.0 - float(fields[3]):.17g}"
    fields[4] = f"{-float(fields[4]):.17g}"
    lines[snp_index + 1] = " ".join(fields)
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_missing_frequency_summary(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    extra = f"rsMissingFreq A G . 0.05 0.1 {normal_pvalue(0.5):.17g} 48"
    destination.write_text(source.read_text(encoding="utf-8").rstrip("\n") + f"\n{extra}\n", encoding="utf-8")


def write_frequency_discrepancy_summary(source, destination, snp_index, frequency):
    lines = source.read_text(encoding="utf-8").splitlines()
    fields = lines[snp_index + 1].split()
    fields[3] = f"{frequency:.17g}"
    lines[snp_index + 1] = " ".join(fields)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_seven_token_summary(source, destination, compressed=False):
    lines = source.read_text(encoding="utf-8").splitlines()
    lines[1] = " ".join(lines[1].split()[:-1])
    data = "\n".join(lines) + "\n"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if compressed:
        with gzip.open(destination, "wb") as stream:
            stream.write(data.encode("utf-8"))
    else:
        destination.write_text(data, encoding="utf-8")
    return lines[1]


def scenario_gwas_adj_pc(gcta, work):
    prefix, markers, meta, statistics = make_summary_fixture(work)
    pcs = write_eigen_files(work, 48)
    covariate = Path(work) / "covariate.ma"
    covariate_stats = []
    for index, stat in enumerate(statistics):
        beta = 0.35 * stat["beta"] + 0.02 * (index % 3 - 1)
        se = stat["se"]
        covariate_stats.append((beta, se, normal_pvalue(beta / se)))
    covariate.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {statistics[index]['freq']:.17g} {beta:.17g} {se:.17g} {p_value:.17g} 48\n"
            for index, (beta, se, p_value) in enumerate(covariate_stats)
        ),
        encoding="utf-8",
    )
    summary_inputs = {"text": (meta, covariate)}
    compressed = []
    for source in (meta, covariate):
        destination = Path(f"{source}.gz")
        with gzip.open(destination, "wb") as stream:
            stream.write(source.read_bytes())
        compressed.append(destination)
    summary_inputs["gzip"] = tuple(compressed)

    expected = expected_pc_adjust(markers, statistics, [covariate_stats])
    outputs = {}
    for input_format, (target, covariate_summary) in summary_inputs.items():
        for threads in (1, 4):
            output = run_pc_adjust(
                gcta, work, f"{input_format}/threads_{threads}", prefix, pcs, target, covariate_summary, threads
            )
            assert_pc_adjust_output(output, statistics, expected=expected)
            outputs[(input_format, threads)] = output
    for threads in (1, 4):
        text_output = path_with(outputs[("text", threads)], ".pcadj.cma").read_bytes()
        gzip_output = path_with(outputs[("gzip", threads)], ".pcadj.cma").read_bytes()
        assert text_output == gzip_output
    compare_suffixes(outputs[("text", 1)], outputs[("text", 4)], (".pcadj.cma",))
    compare_suffixes(outputs[("gzip", 1)], outputs[("gzip", 4)], (".pcadj.cma",))

    second_covariate = Path(work) / "covariate-2.ma"
    second_covariate_stats = []
    for index, stat in enumerate(statistics):
        beta = -0.20 * stat["beta"] + 0.015 * (index % 3 - 1)
        se = 1.10 * stat["se"]
        second_covariate_stats.append((beta, se, normal_pvalue(beta / se)))
    second_covariate.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {statistics[index]['freq']:.17g} {beta:.17g} {se:.17g} {p_value:.17g} 48\n"
            for index, (beta, se, p_value) in enumerate(second_covariate_stats)
        ),
        encoding="utf-8",
    )
    two_covariate_expected = expected_pc_adjust(
        markers,
        statistics,
        [covariate_stats, second_covariate_stats],
        eigenvalues=(2.0, 1.0),
    )
    two_covariate_outputs = {}
    for threads in (1, 4):
        output = run_pc_adjust(
            gcta,
            work,
            f"two-covariate/threads_{threads}",
            prefix,
            pcs,
            meta,
            covariate,
            threads,
            additional_covariates=(second_covariate,),
        )
        assert_pc_adjust_output(output, statistics, expected=two_covariate_expected)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "PC1, bxy =" in log
        assert "PC2, bxy =" in log
        for suffix in (".badsnps", ".miss_freq.badsnps", ".freq.badsnps"):
            assert not path_with(output, suffix).exists()
        two_covariate_outputs[threads] = output
    assert (
        path_with(two_covariate_outputs[1], ".pcadj.cma").read_bytes()
        == path_with(two_covariate_outputs[4], ".pcadj.cma").read_bytes()
    )
    two_covariate_rows = read_table(path_with(two_covariate_outputs[1], ".pcadj.cma"))[1:]
    one_covariate_rows = read_table(path_with(outputs[("text", 1)], ".pcadj.cma"))[1:]
    assert len(two_covariate_rows) == len(one_covariate_rows) == len(statistics)
    for row, baseline in zip(two_covariate_rows, one_covariate_rows, strict=False):
        assert_close(float(row[7]), float(baseline[7]), "PC-adjust two-covariate target N")
    assert any(row[8] != baseline[8] for row, baseline in zip(two_covariate_rows, one_covariate_rows, strict=False))
    assert any(row[9] != baseline[9] for row, baseline in zip(two_covariate_rows, one_covariate_rows, strict=False))

    windowed_prefix = Path(work) / "input" / "windowed"
    write_windowed_pc_prefix(prefix, windowed_prefix)
    windowed_regions = [None] * len(statistics)
    for (window, _, _), region in zip(PC_ADJUST_WINDOWS, PC_ADJUST_WINDOW_REGIONS, strict=False):
        for index in window:
            windowed_regions[index] = region
    windowed_expected = expected_pc_adjust(markers, statistics, [covariate_stats], windowed_regions)
    windowed_outputs = {}
    for threads in (1, 4):
        output = run_pc_adjust(
            gcta,
            work,
            f"windowed/threads_{threads}",
            windowed_prefix,
            pcs,
            meta,
            covariate,
            threads,
            wind=1,
        )
        assert_pc_adjust_output(output, statistics, expected=windowed_expected)
        windowed_outputs[threads] = output
    compare_suffixes(windowed_outputs[1], windowed_outputs[4], (".pcadj.cma",))
    windowed_rows = read_table(path_with(windowed_outputs[1], ".pcadj.cma"))
    baseline_rows = read_table(path_with(outputs[("text", 1)], ".pcadj.cma"))
    assert [row[:3] for row in windowed_rows] == [row[:3] for row in baseline_rows]
    assert any(row[8] != baseline[8] for row, baseline in zip(windowed_rows[1:], baseline_rows[1:], strict=False))

    # Terminal-SNP filtering is independent of the legacy non-compacted output-indexing defect.
    bad_index = len(statistics) - 1
    bad_snp = f"rs{bad_index}"
    dirty_cases = (
        ("missing-b", 4, "NA", False),
        ("missing-se", 5, ".", True),
        ("missing-p", 6, "NAN", False),
        ("missing-n", 7, "NA", True),
        ("tiny-se", 5, "1e-7", False),
    )
    gzip_meta, gzip_covariate = summary_inputs["gzip"]
    for name, column, value, edit_covariate in dirty_cases:
        source = covariate if edit_covariate else meta
        dirty = Path(work) / f"{name}.ma"
        lines = source.read_text(encoding="utf-8").splitlines()
        fields = lines[bad_index + 1].split()
        fields[column] = value
        lines[bad_index + 1] = " ".join(fields)
        dirty.write_text("\n".join(lines) + "\n", encoding="utf-8")
        output = run_pc_adjust(
            gcta,
            work,
            name,
            prefix,
            pcs,
            meta if edit_covariate else dirty,
            dirty if edit_covariate else covariate,
        )
        assert path_with(output, ".badsnps").read_text(encoding="utf-8") == f"{bad_snp}\n"
        assert_pc_adjust_output(output, statistics, range(bad_index))

        dirty_gzip = Path(f"{dirty}.gz")
        with gzip.open(dirty_gzip, "wb") as stream:
            stream.write(dirty.read_bytes())
        gzip_outputs = {}
        for threads in (1, 4):
            gzip_output = run_pc_adjust(
                gcta,
                work,
                f"dirty-gzip/{name}/threads_{threads}",
                prefix,
                pcs,
                gzip_meta if edit_covariate else dirty_gzip,
                dirty_gzip if edit_covariate else gzip_covariate,
                threads,
            )
            qc_message = (
                "1 SNPs have missing value or mismatched alleles. "
                f"These SNPs have been saved in [{path_with(gzip_output, '.badsnps')}]."
            )
            console = gzip_output.with_suffix(".console").read_text(encoding="utf-8")
            assert qc_message in console.splitlines()
            assert path_with(gzip_output, ".badsnps").read_text(encoding="utf-8") == f"{bad_snp}\n"
            assert_pc_adjust_output(gzip_output, statistics, range(bad_index))
            for suffix in (".miss_freq.badsnps", ".freq.badsnps"):
                assert not path_with(gzip_output, suffix).exists()
            for suffix in (".pcadj.cma", ".badsnps"):
                assert path_with(gzip_output, suffix).read_bytes() == path_with(output, suffix).read_bytes()
            gzip_outputs[threads] = gzip_output
        for suffix in (".pcadj.cma", ".badsnps"):
            assert path_with(gzip_outputs[1], suffix).read_bytes() == path_with(gzip_outputs[4], suffix).read_bytes()

    reversed_target = Path(work) / "reversed-target.ma"
    reversed_covariate = Path(work) / "reversed-covariate.ma"
    write_reversed_summary(meta, reversed_target, 5)
    write_reversed_summary(covariate, reversed_covariate, 6)
    reversed_output = run_pc_adjust(gcta, work, "reversed-alleles", prefix, pcs, reversed_target, reversed_covariate)
    assert not path_with(reversed_output, ".badsnps").exists()
    assert (
        path_with(reversed_output, ".pcadj.cma").read_bytes()
        == path_with(outputs[("text", 1)], ".pcadj.cma").read_bytes()
    )

    # One missing-frequency SNP exceeds the legacy 5% limit with the 12-SNP fixture.
    missing_target = Path(work) / "missing-freq" / "target.ma"
    missing_covariate = Path(work) / "missing-freq" / "covariate.ma"
    write_missing_frequency_summary(meta, missing_target)
    write_missing_frequency_summary(covariate, missing_covariate)
    assert "rsMissingFreq" not in path_with(prefix, ".bim").read_text(encoding="utf-8")
    missing_inputs = {"text": (missing_target, missing_covariate)}
    compressed = []
    for source in (missing_target, missing_covariate):
        destination = Path(f"{source}.gz")
        with gzip.open(destination, "wb") as stream:
            stream.write(source.read_bytes())
        compressed.append(destination)
    missing_inputs["gzip"] = tuple(compressed)
    missing_badsnps = {}
    for input_format, (target, covariate_summary) in missing_inputs.items():
        for threads in (1, 4):
            output, console = run_pc_adjust_error(
                gcta,
                work,
                f"missing-freq/{input_format}/threads_{threads}",
                prefix,
                pcs,
                target,
                covariate_summary,
                threads,
            )
            badsnps = path_with(output, ".miss_freq.badsnps")
            assert badsnps.read_text(encoding="utf-8") == "rsMissingFreq\n"
            assert not path_with(output, ".pcadj.cma").exists()
            assert "Update allele frequencies for the GWAS summary data ..." in console
            assert "1 SNP(s) do not have allele frequency information." in console
            assert f"Error: {PC_ADJUST_MISSING_FREQUENCY_ERROR}" in console
            missing_badsnps[(input_format, threads)] = badsnps
    assert len({path.read_bytes() for path in missing_badsnps.values()}) == 1

    # One frequency-discrepant SNP exceeds the legacy 5% limit with the 12-SNP fixture.
    discrepancy_target = Path(work) / "freq-discrepancy" / "target.ma"
    discrepancy_covariate = Path(work) / "freq-discrepancy" / "covariate.ma"
    reference_frequency = statistics[0]["freq"]
    # rs0 is A/G in the fixture, so no allele flip changes the supplied A frequency.
    discrepant_frequency = reference_frequency - 0.25 if reference_frequency > 0.5 else reference_frequency + 0.25
    assert abs(discrepant_frequency - reference_frequency) > 0.2
    write_frequency_discrepancy_summary(meta, discrepancy_target, 0, discrepant_frequency)
    write_frequency_discrepancy_summary(covariate, discrepancy_covariate, 0, discrepant_frequency)
    discrepancy_inputs = {"text": (discrepancy_target, discrepancy_covariate)}
    compressed = []
    for source in (discrepancy_target, discrepancy_covariate):
        destination = Path(f"{source}.gz")
        with gzip.open(destination, "wb") as stream:
            stream.write(source.read_bytes())
        compressed.append(destination)
    discrepancy_inputs["gzip"] = tuple(compressed)
    frequency_badsnps = {}
    for input_format, (target, covariate_summary) in discrepancy_inputs.items():
        for threads in (1, 4):
            output, console = run_pc_adjust_error(
                gcta,
                work,
                f"freq-discrepancy/{input_format}/threads_{threads}",
                prefix,
                pcs,
                target,
                covariate_summary,
                threads,
            )
            badsnps = path_with(output, ".freq.badsnps")
            assert badsnps.read_text(encoding="utf-8") == "rs0\n"
            assert not path_with(output, ".pcadj.cma").exists()
            assert (
                "1 SNP(s) have large difference of allele frequency between the GWAS "
                "summary data and the reference sample." in console
            )
            assert f"Error: {PC_ADJUST_FREQUENCY_ERROR}" in console.splitlines()
            frequency_badsnps[(input_format, threads)] = badsnps
    assert len(frequency_badsnps) == 4
    assert len({path.read_bytes() for path in frequency_badsnps.values()}) == 1

    # The legacy parser consumes only the first token of each eigenvalue and
    # list line. Extra tokens must warn without being opened as summary files.
    warning_case = Path(work) / "warning-sentinel"
    warning_case.mkdir(parents=True, exist_ok=True)
    warning_pcs = warning_case / "local-pcs"
    warning_pcs.with_suffix(".eigenval").write_text("2 0.5\n1 0.25\n", encoding="utf-8")
    warning_output = run_pc_adjust(
        gcta,
        work,
        "warning-sentinel",
        prefix,
        warning_pcs,
        meta,
        covariate,
        target_extra="sentinel-not-a-file.ma",
    )
    warning_log = warning_output.with_suffix(".log").read_text(encoding="utf-8")
    expected_warnings = [
        f"Warning: Only the first element would be accepted. File [{warning_pcs.resolve()}.eigenval], line 1.",
        f"Warning: Only the first element would be accepted. File [{warning_pcs.resolve()}.eigenval], line 2.",
        "Warning: Only the first element would be accepted. "
        f"File [{(warning_case / 'pcadjust.txt').resolve()}], line 1.",
    ]
    assert [
        line for line in warning_log.splitlines() if line.startswith("Warning: Only the first element")
    ] == expected_warnings
    assert not (warning_case / "sentinel-not-a-file.ma").exists()
    warning_output_file = path_with(warning_output, ".pcadj.cma")
    assert warning_output_file.read_bytes() == path_with(outputs[("text", 1)], ".pcadj.cma").read_bytes()
    assert_pc_adjust_output(warning_output, statistics, expected=expected)
    for suffix in (".badsnps", ".miss_freq.badsnps", ".freq.badsnps"):
        assert not path_with(warning_output, suffix).exists()

    # A list with only the target has no covariates to adjust for.
    target_only_output, target_only_console = run_pc_adjust_error(
        gcta, work, "target-only", prefix, pcs, meta, covariate=None
    )
    assert "Error: At least 1 PC loading vector is required." in target_only_console.splitlines()
    assert_no_pc_adjust_outputs(target_only_output)

    # The eigenvalue-count grammar check precedes all summary parsing.
    two_covariate_case = Path(work) / "two-covariates"
    two_covariate_case.mkdir(parents=True, exist_ok=True)
    second_covariate = two_covariate_case / "covariate-2.ma"
    shutil.copyfile(covariate, second_covariate)
    one_eigenvalue_pcs = two_covariate_case / "one-eigenvalue"
    one_eigenvalue_pcs.with_suffix(".eigenval").write_text("2\n", encoding="utf-8")
    two_covariate_output, two_covariate_console = run_pc_adjust_error(
        gcta,
        work,
        "two-covariates",
        prefix,
        one_eigenvalue_pcs,
        meta,
        covariate,
        additional_covariates=(second_covariate,),
    )
    assert (
        "Error: there are summary data for 2 covariates, but 1 eigenvalues are provided."
        in two_covariate_console.splitlines()
    )
    assert_no_pc_adjust_outputs(two_covariate_output)

    # Missing and malformed summary inputs fail before any PC-adjust output.
    covariate_gzip = Path(f"{covariate}.gz")
    missing_text_covariate = Path(work) / "missing-text-covariate" / "covariate.ma"
    missing_text_output, missing_text_console = run_pc_adjust_error(
        gcta, work, "missing-text-covariate", prefix, pcs, meta, missing_text_covariate
    )
    assert (
        f"Error: cannot open the file [{missing_text_covariate.resolve()}] to read."
        in missing_text_console.splitlines()
    )
    assert_no_pc_adjust_outputs(missing_text_output)

    missing_gzip_target = Path(work) / "missing-gzip-target" / "target.ma.gz"
    missing_gzip_output, missing_gzip_console = run_pc_adjust_error(
        gcta, work, "missing-gzip-target", prefix, pcs, missing_gzip_target, covariate_gzip
    )
    assert (
        f"Error: cannot open the file [{missing_gzip_target.resolve()}] to read." in missing_gzip_console.splitlines()
    )
    assert_no_pc_adjust_outputs(missing_gzip_output)

    malformed_covariate = Path(work) / "malformed-covariate" / "covariate.ma"
    write_seven_token_summary(covariate, malformed_covariate)
    malformed_covariate_output, malformed_covariate_console = run_pc_adjust_error(
        gcta, work, "malformed-covariate", prefix, pcs, meta, malformed_covariate
    )
    assert (
        "Error: the GWAS summary data file "
        f"[{malformed_covariate.resolve()}] should be in GCTA-COJO format, line 2."
        in malformed_covariate_console.splitlines()
    )
    assert_no_pc_adjust_outputs(malformed_covariate_output)

    malformed_gzip_target = Path(work) / "malformed-gzip-target" / "target.ma.gz"
    malformed_gzip_line = write_seven_token_summary(meta, malformed_gzip_target, compressed=True)
    malformed_gzip_output, malformed_gzip_console = run_pc_adjust_error(
        gcta, work, "malformed-gzip-target", prefix, pcs, malformed_gzip_target, covariate_gzip
    )
    assert (
        f"Error: Failed to read [{malformed_gzip_target.resolve()}]. "
        f"An error occurs in line 2,{malformed_gzip_line}" in malformed_gzip_console.splitlines()
    )
    assert_no_pc_adjust_outputs(malformed_gzip_output)


def scenario_pc_loading(gcta, work):
    prefix, markers = make_polymorphic_fixture(work)
    pcs = write_eigen_files(work, len(markers[0]))
    eigenvectors = [(math.cos(index + 1), math.sin(index + 1)) for index in range(len(markers[0]))]
    eigenvalues = (2.0, 1.0)
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "loading",
            ["--bfile", prefix, "--pc-loading", pcs],
            threads,
            "Calculating PC loadings of SNPs",
        )
        rows = read_table(path_with(output, ".pcl"))
        assert rows[0] == ["SNP", "A1", "A2", "mu", "pc1_loading", "pc2_loading"]
        for marker_index, (marker, row) in enumerate(zip(markers, rows[1:], strict=False)):
            observed = [value for value in marker if value is not None]
            mu = sum(observed) / len(observed)
            scale = 1.0 / math.sqrt(mu * (1.0 - 0.5 * mu))
            standardized = [0.0 if value is None else (value - mu) * scale for value in marker]
            assert row[:3] == [f"rs{marker_index}", "A", "G"]
            assert_close(float(row[3]), mu, "PC loading mu")
            for pc in range(2):
                expected = sum(eigenvectors[sample][pc] * standardized[sample] for sample in range(len(marker))) / (
                    eigenvalues[pc] * len(markers)
                )
                assert_close(float(row[4 + pc]), expected, f"PC loading {marker_index}/{pc}")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".pcl",))


def scenario_project_loading(gcta, work):
    prefix, markers = make_polymorphic_fixture(work)
    mus = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mus.append(sum(observed) / len(observed))
    loadings = [(0.03 * (index + 1), -0.02 + 0.005 * index) for index in range(len(markers))]
    weights = Path(work) / "weights.pcl"
    weights.write_text(
        "SNP\tA1\tA2\tmu\tpc1_loading\tpc2_loading\n"
        + "".join(
            f"rs{index}\tA\tG\t{mus[index]:.17g}\t{loadings[index][0]:.17g}\t{loadings[index][1]:.17g}\n"
            for index in range(len(markers))
        )
        + "rsMissing\tA\tG\t1\t0.1\t0.1\n",
        encoding="utf-8",
    )
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "project",
            ["--bfile", prefix, "--project-loading", weights.with_suffix(""), 2],
            threads,
            "Standardizing genotypes and projecting PCs",
        )
        assert path_with(output, ".proj.missnp").read_text(encoding="utf-8") == "rsMissing\n"
        rows = read_table(path_with(output, ".proj.eigenvec"))
        assert len(rows) == len(markers[0])
        for sample, row in enumerate(rows):
            assert row[:2] == ["F1", f"I{sample}"]
            for pc in range(2):
                expected = 0.0
                for marker, mu, loading in zip(markers, mus, loadings, strict=False):
                    value = marker[sample]
                    if value is not None:
                        expected += (value - mu) / math.sqrt(mu * (1.0 - 0.5 * mu)) * loading[pc]
                assert_close(float(row[2 + pc]), expected, f"projection {sample}/{pc}")
        outputs.append(output)
    compare_suffixes(outputs[0], outputs[1], (".proj.eigenvec", ".proj.missnp"))


def make_family_grm(gcta, work, sample_count=64, marker_count=201):
    markers, chromosomes = family_markers(sample_count=sample_count, marker_count=marker_count)
    prefix = Path(work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)
    grm = run_gcta(gcta, work, "grm", ["--bfile", prefix, "--make-grm-v1"])
    return grm, pheno


def solve_he_bivar(grm_prefixes, pheno_path):
    grm_ids = [line.split() for line in path_with(grm_prefixes[0], ".grm.id").read_text().splitlines()]
    id_indices = {f"{fields[0]}:{fields[1]}": index for index, fields in enumerate(grm_ids)}
    grms = [read_floats(path_with(prefix, ".grm.bin")) for prefix in grm_prefixes]

    def relatedness(grm, first, second):
        row, column = max(first, second), min(first, second)
        return grm[row * (row + 1) // 2 + column]

    raw_traits = [[], []]
    for line in Path(pheno_path).read_text(encoding="utf-8").splitlines():
        fields = line.split()
        grm_index = id_indices[f"{fields[0]}:{fields[1]}"]
        for trait, column in ((0, 2), (1, 3)):
            if fields[column] not in ("NA", "-9"):
                raw_traits[trait].append((grm_index, float(fields[column])))

    traits = []
    for raw in raw_traits:
        mean = sum(value for _, value in raw) / len(raw)
        scale = math.sqrt(sum((value - mean) ** 2 for _, value in raw) / (len(raw) - 1))
        traits.append(([(value - mean) / scale for _, value in raw], [index for index, _ in raw]))

    observations = []
    for trait in (0, 1):
        values, indices = traits[trait]
        group = []
        for row in range(len(values)):
            for column in range(row):
                design = [1.0] + [relatedness(grm, indices[row], indices[column]) for grm in grms]
                group.append(((row, column), values[row] * values[column], design))
        observations.append(group)
    first, second = traits
    cross = []
    for row in range(len(first[0])):
        for column in range(len(second[0])):
            design = [1.0] + [relatedness(grm, first[1][row], second[1][column]) for grm in grms]
            cross.append(((row, column), first[0][row] * second[0][column], design))
    observations.append(cross)

    first_indices = {grm_index: pheno_index for pheno_index, grm_index in enumerate(first[1])}
    second_indices = {grm_index: pheno_index for pheno_index, grm_index in enumerate(second[1])}
    selected_cross = []
    first_row = second_row = 0
    for grm_row in range(len(grm_ids)):
        first_column = second_column = 0
        for grm_column in range(grm_row + 1):
            if grm_row == grm_column:
                continue
            if grm_row == first[1][first_row] and grm_column == second[1][second_column]:
                row, column = first_indices[grm_row], second_indices[grm_column]
                second_column += 1
            elif grm_row == second[1][second_row] and grm_column == first[1][first_column]:
                row, column = first_indices[grm_column], second_indices[grm_row]
                first_column += 1
            else:
                continue
            design = [1.0] + [relatedness(grm, grm_row, grm_column) for grm in grms]
            selected_cross.append(((row, column), first[0][row] * second[0][column], design))
        if grm_row == first[1][first_row]:
            first_row += 1
        if grm_row == second[1][second_row]:
            second_row += 1

    def normal_equations(group, trait, omitted=None):
        width = len(grms) + 1
        lhs = [[0.0] * width for _ in range(width)]
        rhs = [0.0] * width
        total = 0.0
        if trait == 2:
            for _, response, _ in group:
                lhs[0][0] += 1.0
                rhs[0] += response
                total += response * response
            for _, response, design in selected_cross:
                for first_index in range(1, width):
                    rhs[first_index] += design[first_index] * response
                    lhs[0][first_index] += design[first_index]
                    lhs[first_index][0] += design[first_index]
                    for second_index in range(1, width):
                        lhs[first_index][second_index] += design[first_index] * design[second_index]
            if omitted is None:
                return lhs, rhs, total

            first_count, second_count = len(first[0]), len(second[0])
            minimum = min(first_count, second_count)
            maximum = max(first_count, second_count)
            shorter, longer = (first[0], second[0]) if first_count == minimum else (second[0], first[0])
            lhs_jk = [[0.0] * width for _ in range(width)]
            rhs_jk = [0.0] * width
            lhs_jk[0][0] = first_count + second_count - 1.0
            for row in range(minimum):
                for column in range(maximum):
                    if column >= minimum:
                        continue
                    response = shorter[row] * longer[column]
                    if row == omitted:
                        rhs_jk[0] += response
                    if column == omitted:
                        rhs_jk[0] += response
                    if row == omitted and column == omitted:
                        rhs_jk[0] -= response
            for (row, column), response, design in selected_cross:
                if row >= minimum or column >= minimum:
                    continue
                multiplier = int(row == omitted) + int(column == omitted)
                if row == omitted and column == omitted:
                    multiplier -= 1
                if multiplier == 0:
                    continue
                for first_index in range(1, width):
                    rhs_jk[first_index] += multiplier * design[first_index] * response
                    lhs_jk[0][first_index] += multiplier * design[first_index]
                    lhs_jk[first_index][0] += multiplier * design[first_index]
                    for second_index in range(1, width):
                        lhs_jk[first_index][second_index] += multiplier * design[first_index] * design[second_index]
            lhs = [[lhs[row][column] - lhs_jk[row][column] for column in range(width)] for row in range(width)]
            rhs = [rhs[index] - rhs_jk[index] for index in range(width)]
            return lhs, rhs, total

        for (row, column), response, design in group:
            if omitted is not None and (row == omitted or column == omitted):
                continue
            for first_index in range(width):
                rhs[first_index] += design[first_index] * response
                for second_index in range(width):
                    lhs[first_index][second_index] += design[first_index] * design[second_index]
            total += response * response
        return lhs, rhs, total

    width = len(grms) + 1
    beta = []
    standard_errors = []
    jackknife = []
    beta_jackknife = []
    for trait, group in enumerate(observations):
        lhs, rhs, total = normal_equations(group, trait)
        inverse = invert_matrix(lhs)
        coefficients = [
            sum(row_value * rhs_value for row_value, rhs_value in zip(row, rhs, strict=False)) for row in inverse
        ]
        residual = total - sum(row_value * rhs_value for row_value, rhs_value in zip(coefficients, rhs, strict=False))
        degrees = len(group) - width
        variance = residual / degrees
        beta.append(coefficients)
        standard_errors.append([math.sqrt(inverse[index][index] * variance) for index in range(width)])

        leave_out_count = min(len(traits[0][0]), len(traits[1][0])) if trait == 2 else len(traits[trait][0])
        estimates = []
        for omitted in range(leave_out_count):
            lhs_i, rhs_i, _ = normal_equations(group, trait, omitted)
            inverse_i = invert_matrix(lhs_i)
            estimates.append(
                [
                    sum(row_value * rhs_value for row_value, rhs_value in zip(row, rhs_i, strict=False))
                    for row in inverse_i
                ]
            )
        beta_jackknife.append(estimates)
        errors = []
        for coefficient in range(width):
            mean = sum(row[coefficient] for row in estimates) / leave_out_count
            errors.append(
                math.sqrt(
                    (leave_out_count - 1) / leave_out_count * sum((row[coefficient] - mean) ** 2 for row in estimates)
                )
            )
        jackknife.append(errors)

    expected = {}
    trait_ids = (1, 2, 12)
    trait_codes = ("V", "V", "C")
    for trait in range(3):
        expected[f"Intercept_tr{trait_ids[trait]}"] = (beta[trait][0], standard_errors[trait][0], jackknife[trait][0])
    for component in range(len(grms)):
        for trait in range(3):
            suffix = "" if len(grms) == 1 else str(component + 1)
            name = f"{trait_codes[trait]}(G{suffix})/Vp_tr{trait_ids[trait]}"
            expected[name] = (
                beta[trait][component + 1],
                standard_errors[trait][component + 1],
                jackknife[trait][component + 1],
            )

    sums = []
    sum_errors = []
    sum_jackknife = []
    if len(grms) > 1:
        for trait in range(3):
            sums.append(sum(beta[trait][1:]))
            inverse = invert_matrix(normal_equations(observations[trait], trait)[0])
            degrees = len(observations[trait]) - width
            _, rhs, total = normal_equations(observations[trait], trait)
            variance = (
                total - sum(row_value * rhs_value for row_value, rhs_value in zip(beta[trait], rhs, strict=False))
            ) / degrees
            sum_variance = sum(inverse[row][column] * variance for row in range(1, width) for column in range(1, width))
            sum_errors.append(math.sqrt(sum_variance))
            estimates = [sum(row[1:]) for row in beta_jackknife[trait]]
            mean = sum(estimates) / len(estimates)
            sum_jackknife.append(
                math.sqrt((len(estimates) - 1) / len(estimates) * sum((value - mean) ** 2 for value in estimates))
            )
            expected[f"Sum of {trait_codes[trait]}(G)/Vp_tr{trait_ids[trait]}"] = (
                sums[-1],
                sum_errors[-1],
                sum_jackknife[-1],
            )

    def signed_sqrt(value):
        return math.sqrt(value) if value >= 0.0 else math.nan

    def correlation(first, second, cross_value, first_se, second_se, cross_se):
        estimate = cross_value / signed_sqrt(first * second)
        error = signed_sqrt(
            estimate
            * estimate
            * (
                cross_se * cross_se / (cross_value * cross_value)
                + first_se * first_se / (4 * first * first)
                + second_se * second_se / (4 * second * second)
            )
        )
        return estimate, error

    for component in range(len(grms)):
        estimate, error = correlation(
            beta[0][component + 1],
            beta[1][component + 1],
            beta[2][component + 1],
            standard_errors[0][component + 1],
            standard_errors[1][component + 1],
            standard_errors[2][component + 1],
        )
        count = min(len(beta_jackknife[0]), len(beta_jackknife[1]))
        values = [
            beta_jackknife[2][index][component + 1]
            / signed_sqrt(beta_jackknife[0][index][component + 1] * beta_jackknife[1][index][component + 1])
            for index in range(count)
        ]
        mean = sum(values) / count
        error_jk = math.sqrt((count - 1) / count * sum((value - mean) ** 2 for value in values))
        expected["rG" if len(grms) == 1 else f"rG{component + 1}"] = (estimate, error, error_jk)

    if len(grms) > 1:
        estimate, error = correlation(sums[0], sums[1], sums[2], sum_errors[0], sum_errors[1], sum_errors[2])
        count = min(len(beta_jackknife[0]), len(beta_jackknife[1]))
        first_sum = [sum(row[1:]) for row in beta_jackknife[0]][:count]
        second_sum = [sum(row[1:]) for row in beta_jackknife[1]][:count]
        cross_sum = [sum(row[1:]) for row in beta_jackknife[2]][:count]
        values = [cross_sum[index] / signed_sqrt(first_sum[index] * second_sum[index]) for index in range(count)]
        mean = sum(values) / count
        error_jk = math.sqrt((count - 1) / count * sum((value - mean) ** 2 for value in values))
        expected["Total rG"] = (estimate, error, error_jk)
    return expected, len(traits[0][0]), len(traits[1][0])


def assert_he_bivar_output(result, grm_prefixes, pheno_path):
    expected, first_count, second_count = solve_he_bivar(grm_prefixes, pheno_path)
    found = set()
    counts = {}
    for row in read_table(result):
        if not row:
            continue
        if row[0] == "Sum":
            name, fields = " ".join(row[:3]), row[3:]
        elif row[0] == "Total":
            name, fields = " ".join(row[:2]), row[2:]
        else:
            name, fields = row[0], row[1:]
        if name in expected:
            found.add(name)
            for column, reference in zip((1, 2, 3), expected[name], strict=False):
                observed = float(fields[column - 1])
                if math.isnan(reference):
                    assert math.isnan(observed), (result, name, column, observed, reference)
                else:
                    # The cross-trait leave-one-out systems can be ill-conditioned; the exact
                    # old/new differential remains byte-for-byte, independent of solver roundoff.
                    cross_jackknife = column == 3 and (
                        name.endswith("tr12") or name.startswith("rG") or name == "Total rG"
                    )
                    assert_close(
                        observed,
                        reference,
                        f"bivariate HE {name} column {column}",
                        rel_tol=0.05 if cross_jackknife else 3e-5,
                    )
        elif name in ("N_tr1", "N_tr2"):
            counts[name] = int(fields[0])
    assert found == set(expected), (result, sorted(set(expected) - found), sorted(found - set(expected)))
    assert counts == {"N_tr1": first_count, "N_tr2": second_count}


def scenario_hereg_bivar(gcta, work):
    grm, pheno = make_family_grm(gcta, work, sample_count=32, marker_count=99)
    two_traits = Path(work) / "two.phen"
    rows = []
    for index, line in enumerate(pheno.read_text(encoding="utf-8").splitlines()):
        fields = line.split()
        first = float(fields[2])
        rows.append(f"{fields[0]} {fields[1]} {first:.17g} {0.8 * first + 0.05 * (index % 7 - 3):.17g}\n")
    two_traits.write_text("".join(rows), encoding="utf-8")
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "he",
            ["--grm", grm, "--pheno", two_traits, "--HEreg-bivar", 1, 2],
            threads,
            "Performing Haseman-Elston regression",
        )
        result = path_with(output, ".HEreg")
        assert_he_bivar_output(result, [grm], two_traits)
        outputs.append(result)
    assert_tables_close(outputs[0], outputs[1])

    prefix = Path(work) / "input" / "family"
    components = []
    for name, indices in (("first", range(50)), ("second", range(50, 99))):
        selected = Path(work) / "input" / f"{name}.snps"
        selected.write_text("".join(f"rs{index}\n" for index in indices), encoding="utf-8")
        component = run_gcta(
            gcta,
            Path(work) / "components" / name,
            name,
            ["--bfile", prefix, "--extract", selected, "--make-grm-v1"],
        )
        components.append(component)
    grm_list = Path(work) / "input" / "grms.txt"
    grm_list.write_text("".join(f"{component.resolve()}\n" for component in components), encoding="utf-8")

    missing_traits = Path(work) / "missing.phen"
    rows = []
    for index, line in enumerate(pheno.read_text(encoding="utf-8").splitlines()):
        fields = line.split()
        first = float(fields[2])
        second = 0.8 * first + 0.05 * (index % 7 - 3)
        first_text = "-9" if index % 9 == 0 else f"{first:.17g}"
        second_text = "-9" if index % 7 in (1, 2) else f"{second:.17g}"
        rows.append(f"{fields[0]} {fields[1]} {first_text} {second_text}\n")
    missing_traits.write_text("".join(rows), encoding="utf-8")
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "multi-missing" / f"threads_{threads}",
            "he",
            ["--mgrm-bin", grm_list, "--pheno", missing_traits, "--HEreg-bivar", 1, 2],
            threads,
            "Performing Haseman-Elston regression",
        )
        result = path_with(output, ".HEreg")
        assert_he_bivar_output(result, components, missing_traits)
        outputs.append(result)
    assert_tables_close(outputs[0], outputs[1])


def assert_hsq(path, sample_count):
    values = {}
    for row in read_table(path):
        if len(row) < 2:
            continue
        try:
            values[row[0]] = float(row[1])
        except ValueError:
            pass
    assert values["n"] == sample_count
    for name in ("V(G)", "V(e)", "Vp", "V(G)/Vp", "logL"):
        assert math.isfinite(values[name]), (path, name, values)
    assert_close(values["V(G)"] + values["V(e)"], values["Vp"], "REML variance sum")
    assert_close(values["V(G)"] / values["Vp"], values["V(G)/Vp"], "REML heritability")


def invert_matrix(matrix):
    size = len(matrix)
    augmented = [
        [float(value) for value in row] + [float(row_index == column) for column in range(size)]
        for row_index, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = max(range(column, size), key=lambda row: abs(augmented[row][column]))
        assert abs(augmented[pivot][column]) > 1e-12
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        augmented[column] = [value / divisor for value in augmented[column]]
        for row in range(size):
            if row == column:
                continue
            factor = augmented[row][column]
            augmented[row] = [
                value - factor * pivot_value
                for value, pivot_value in zip(augmented[row], augmented[column], strict=False)
            ]
    return [row[size:] for row in augmented]


def expected_mlma(markers, phenotypes, covariates, indices):
    expected = {}
    for index in indices:
        marker = markers[index]
        observed = [value for value in marker if value is not None]
        mu = sum(observed) / len(observed)
        genotypes = [0.0 if value is None else value - mu for value in marker]
        design = [
            [1.0, *covariates[sample], genotypes[sample]] if covariates else [1.0, genotypes[sample]]
            for sample in range(len(phenotypes))
        ]
        width = len(design[0])
        xtx = [[sum(row[first] * row[second] for row in design) for second in range(width)] for first in range(width)]
        xty = [
            sum(row[column] * value for row, value in zip(design, phenotypes, strict=False)) for column in range(width)
        ]
        inverse = invert_matrix(xtx)
        coefficients = [
            sum(row_value * vector_value for row_value, vector_value in zip(row, xty, strict=False)) for row in inverse
        ]
        beta = coefficients[-1]
        se = math.sqrt(inverse[-1][-1])
        frequency = sum(observed) / (2.0 * len(observed))
        expected[index] = (frequency, beta, se, normal_pvalue(beta / se))
    return expected


def expected_subtracted_mlma(markers, phenotypes, indices, full_grm, subset_grm):
    sample_count = len(phenotypes)
    full_values = read_floats(path_with(full_grm, ".grm.bin"))
    full_counts = read_floats(path_with(full_grm, ".grm.N.bin"))
    subset_values = read_floats(path_with(subset_grm, ".grm.bin"))
    subset_counts = read_floats(path_with(subset_grm, ".grm.N.bin"))
    triangle_size = sample_count * (sample_count + 1) // 2
    assert len(full_values) == len(full_counts) == triangle_size
    assert len(subset_values) == len(subset_counts) == triangle_size

    variance = [[0.0] * sample_count for _ in range(sample_count)]
    for row in range(sample_count):
        for column in range(row + 1):
            index = row * (row + 1) // 2 + column
            count_difference = subset_counts[index] - full_counts[index]
            assert count_difference < 0.0
            relationship = (
                subset_values[index] * subset_counts[index] - full_values[index] * full_counts[index]
            ) / count_difference
            value = 0.25 * relationship + (0.75 if row == column else 0.0)
            variance[row][column] = variance[column][row] = value

    inverse_variance = invert_matrix(variance)
    inverse_variance_intercept = [sum(row) for row in inverse_variance]
    intercept = sum(
        value * phenotype for value, phenotype in zip(inverse_variance_intercept, phenotypes, strict=False)
    ) / sum(inverse_variance_intercept)
    adjusted_phenotypes = [phenotype - intercept for phenotype in phenotypes]

    expected = {}
    for index in indices:
        marker = markers[index]
        observed = [value for value in marker if value is not None]
        mu = sum(observed) / len(observed)
        genotypes = [0.0 if value is None else value - mu for value in marker]
        inverse_variance_genotypes = [
            sum(value * genotype for value, genotype in zip(row, genotypes, strict=False)) for row in inverse_variance
        ]
        precision = sum(
            genotype * value for genotype, value in zip(genotypes, inverse_variance_genotypes, strict=False)
        )
        beta = (
            sum(
                phenotype * value
                for phenotype, value in zip(adjusted_phenotypes, inverse_variance_genotypes, strict=False)
            )
            / precision
        )
        se = math.sqrt(1.0 / precision)
        frequency = sum(observed) / (2.0 * len(observed))
        expected[index] = (frequency, beta, se, normal_pvalue(beta / se))
    return expected


def assert_mlma_output(output, chromosomes, indices, expected):
    rows = read_table(output.with_suffix(".mlma"))
    assert rows[0] == ["Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"]
    assert [row[1] for row in rows[1:]] == [f"rs{index}" for index in indices]
    for row, index in zip(rows[1:], indices, strict=False):
        assert row[:5] == [str(chromosomes[index]), f"rs{index}", str(1000 + index), "A", "G"]
        for column, reference in zip((5, 6, 7, 8), expected[index], strict=False):
            assert_close(float(row[column]), reference, f"MLMA rs{index}")


def check_mlma_variants(gcta, work, grm, pheno):
    prefix = pheno.with_suffix("")
    markers, chromosomes = family_markers(sample_count=64, marker_count=201)
    indices = list(range(1, 200))
    exclude = Path(work) / "monomorphic.txt"
    exclude.parent.mkdir(parents=True, exist_ok=True)
    exclude.write_text("rs0\nrs200\n", encoding="utf-8")
    pheno_rows = [line.split() for line in pheno.read_text(encoding="utf-8").splitlines()]
    phenotypes = [float(fields[2]) for fields in pheno_rows]
    qcovar = pheno.with_suffix(".qcovar")
    covariates = [
        tuple(float(value) for value in line.split()[2:4]) for line in qcovar.read_text(encoding="utf-8").splitlines()
    ]
    covar = pheno.with_suffix(".covar")
    covar_levels = ["A" if sample % 3 else "B" for sample in range(len(pheno_rows))]
    covar.write_text(
        "".join(
            f"{fields[0]}\t{fields[1]}\t{level}\n" for fields, level in zip(pheno_rows, covar_levels, strict=False)
        ),
        encoding="utf-8",
    )
    # coeff_mat stable-sorts level labels, so A is the dropped reference level
    # and B contributes the single dummy column.
    discrete = [(float(level == "B"),) for level in covar_levels]
    expected = expected_mlma(markers, phenotypes, [], indices)
    expected_covariate = expected_mlma(markers, phenotypes, covariates, indices)
    expected_discrete = expected_mlma(markers, phenotypes, discrete, indices)
    extract = Path(work) / "even.snplist"
    extract.write_text("".join(f"rs{index}\n" for index in range(0, len(markers), 2)), encoding="utf-8")
    subset_grm = run_gcta(
        gcta,
        Path(work) / "subset",
        "grm",
        ["--bfile", prefix, "--extract", extract, "--make-grm-v1"],
    )
    expected_subtracted = expected_subtracted_mlma(markers, phenotypes, indices, grm, subset_grm)
    grm_list = Path(work) / "grms.txt"
    grm_list.write_text(f"{grm.resolve()}\n{grm.resolve()}\n", encoding="utf-8")
    variants = (
        ("fixed", ["--grm", grm, "--reml-fixed-var", 0, 1], expected),
        (
            "covariate",
            [
                "--grm",
                grm,
                "--qcovar",
                qcovar,
                "--mlma-no-preadj-covar",
                "--reml-fixed-var",
                0,
                1,
            ],
            expected_covariate,
        ),
        (
            "discrete_covar",
            [
                "--grm",
                grm,
                "--covar",
                covar,
                "--mlma-no-preadj-covar",
                "--reml-fixed-var",
                0,
                1,
            ],
            expected_discrete,
        ),
        ("multi-grm", ["--mgrm-bin", grm_list, "--reml-fixed-var", 0, 0, 1], expected),
        (
            "subtract",
            ["--grm", grm, "--mlma-subtract-grm", subset_grm, "--reml-fixed-var", 0.25, 0.75],
            expected_subtracted,
        ),
    )
    outputs = {}
    for name, options, reference in variants:
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / name / f"threads_{threads}",
                "mlma",
                ["--bfile", prefix, "--pheno", pheno, "--mlma", "--exclude", exclude, *options],
                threads,
                "Running association tests",
            )
            assert_mlma_output(output, chromosomes, indices, reference)
            outputs[(name, threads)] = output
        compare_suffixes(outputs[(name, 1)], outputs[(name, 4)], (".mlma",))
    for name in ("subtract", "discrete_covar"):
        assert (
            path_with(outputs[(name, 1)], ".mlma").read_bytes() == path_with(outputs[(name, 4)], ".mlma").read_bytes()
        )
    fixed_rows = read_table(path_with(outputs[("fixed", 1)], ".mlma"))
    subtract_rows = read_table(path_with(outputs[("subtract", 1)], ".mlma"))
    assert any(
        not math.isclose(float(subtract_row[column]), float(fixed_row[column]), rel_tol=3e-5, abs_tol=2e-6)
        for fixed_row, subtract_row in zip(fixed_rows[1:], subtract_rows[1:], strict=False)
        for column in (6, 7, 8)
    )
    compare_suffixes(outputs[("fixed", 1)], outputs[("multi-grm", 1)], (".mlma",))

    error_work = Path(work) / "errors"
    expect_error(
        gcta,
        error_work,
        "missing_phenotype",
        ["--bfile", prefix.resolve(), "--mlma", "--out", (error_work / "missing_phenotype").resolve()],
    )
    assert "no file name in --pheno." in (error_work / "missing_phenotype.console").read_text(encoding="utf-8")
    expect_error(
        gcta,
        error_work,
        "loco_missing_phenotype",
        ["--bfile", prefix.resolve(), "--mlma-loco", "--out", (error_work / "loco_missing_phenotype").resolve()],
    )
    loco_console = (error_work / "loco_missing_phenotype.console").read_text(encoding="utf-8")
    assert "Error: no file name in --pheno." in loco_console
    assert not path_with(error_work / "loco_missing_phenotype", ".loco.mlma").exists()

    disjoint_pheno = error_work / "disjoint.phen"
    disjoint_pheno.write_text(
        "".join(f"F9\t{fields[1]}\t{fields[2]}\t{fields[3]}\n" for fields in pheno_rows),
        encoding="utf-8",
    )
    expect_error(
        gcta,
        error_work,
        "disjoint_phenotype",
        [
            "--bfile",
            prefix.resolve(),
            "--pheno",
            disjoint_pheno.resolve(),
            "--mlma",
            "--out",
            (error_work / "disjoint_phenotype").resolve(),
        ],
    )
    disjoint_console = (error_work / "disjoint_phenotype.console").read_text(encoding="utf-8")
    assert "Error: no individual is in common among the input files." in disjoint_console
    assert not path_with(error_work / "disjoint_phenotype", ".mlma").exists()
    expect_error(
        gcta,
        error_work,
        "subtract_mgrm",
        [
            "--bfile",
            prefix.resolve(),
            "--mgrm-bin",
            grm_list.resolve(),
            "--mlma-subtract-grm",
            grm.resolve(),
            "--pheno",
            pheno.resolve(),
            "--mlma",
            "--out",
            (error_work / "subtract_mgrm").resolve(),
        ],
    )
    assert "the --mlma-subtract-grm option cannot be used in combination with the --mgrm option." in (
        error_work / "subtract_mgrm.console"
    ).read_text(encoding="utf-8")


def scenario_reml_variants(gcta, work):
    grm, pheno = make_family_grm(gcta, work)
    for option in ("--reml-no-constrain", "--reml-wfam"):
        outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / option[2:] / f"threads_{threads}",
                "reml",
                [
                    "--grm",
                    grm,
                    "--pheno",
                    pheno,
                    option,
                    "--reml-priors",
                    0.5,
                    "--reml-no-lrt",
                    "--reml-maxit",
                    100,
                ],
                threads,
                "Log-likelihood ratio converged.",
            )
            assert_hsq(output.with_suffix(".hsq"), 64)
            outputs.append(output)
        compare_suffixes(outputs[0], outputs[1], (".hsq",))
    check_mlma_variants(gcta, Path(work) / "mlma", grm, pheno)


def scenario_grm_manipulate(gcta, work):
    prefix = Path(work) / "input" / "source"
    matrix = [
        [1.0, 0.9, 0.8, 0.2],
        [0.9, 1.1, 0.1, 0.3],
        [0.8, 0.1, 1.2, 0.7],
        [0.2, 0.3, 0.7, 1.4],
    ]
    counts = [
        [10, 11, 12, 13],
        [11, 20, 14, 15],
        [12, 14, 30, 16],
        [13, 15, 16, 40],
    ]
    write_manual_grm(prefix, [0, 1, 2, 3], matrix, counts)
    sex = Path(work) / "input" / "sex.txt"
    sex.write_text("F1 I0 1\nF1 I1 1\nF1 I2 1\nF1 I3 2\n", encoding="utf-8")

    diag_mean = sum(matrix[index][index] for index in range(4)) / 4.0
    off_values = [matrix[row][column] for row in range(4) for column in range(row)]
    off_mean = sum(off_values) / len(off_values)
    diag_var = sum((matrix[index][index] - diag_mean) ** 2 for index in range(4)) / 3.0
    off_var = sum((value - off_mean) ** 2 for value in off_values) / 5.0
    adjusted = []
    for row in range(4):
        for column in range(row + 1):
            value = matrix[row][column]
            count = counts[row][column]
            if row == column:
                factor = 1.0 - (0.05 + 1.0 / count) / diag_var
                adjusted.append(1.0 + factor * (value - 1.0) if value > 0 else value)
            elif count > 0:
                adjusted.append(value * (1.0 - (0.05 + 1.0 / count) / off_var))
            else:
                adjusted.append(value)
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "adjust" / f"threads_{threads}",
            "adjusted",
            ["--grm", prefix, "--make-grm", "--grm-adj", 0.05],
            threads,
            "Adjusting the GRM for sampling errors ...",
        )
        assert_floats_close(read_floats(output.with_suffix(".grm.bin")), adjusted, output)
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == "F1\tI0\nF1\tI1\nF1\tI2\nF1\tI3\n"

    keep = Path(work) / "input" / "keep.txt"
    keep.write_text("F1 I3\nF1 I0\nF1 I1\n", encoding="utf-8")
    remove = Path(work) / "input" / "remove.txt"
    remove.write_text("F1 I0\n", encoding="utf-8")
    kept_matrix = struct.pack("<3f", matrix[1][1], matrix[3][1], matrix[3][3])
    kept_counts = struct.pack("<3f", float(counts[1][1]), float(counts[3][1]), float(counts[3][3]))
    kept_ids = "F1\tI1\nF1\tI3\n"
    kept_gzip_rows = [
        f"1\t1\t{counts[1][1]:.6e}\t{matrix[1][1]:.6e}",
        f"2\t1\t{counts[3][1]:.6e}\t{matrix[3][1]:.6e}",
        f"2\t2\t{counts[3][3]:.6e}\t{matrix[3][3]:.6e}",
    ]
    for threads in (1, 4):
        case = Path(work) / "keep-remove" / f"threads_{threads}"
        output = run_legacy(
            gcta,
            case,
            "kept",
            ["--grm", prefix, "--keep", keep, "--remove", remove, "--make-grm"],
            threads,
            "individuals are kept from",
        )
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert log.index("3 individuals are kept from") < log.index("1 individuals are removed from")
        assert output.with_suffix(".grm.bin").read_bytes() == kept_matrix
        assert output.with_suffix(".grm.N.bin").read_bytes() == kept_counts
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == kept_ids

        gzip_output = run_legacy(
            gcta,
            case,
            "kept_gzip",
            ["--grm", prefix, "--keep", keep, "--remove", remove, "--make-grm-gz"],
            threads,
            "The genetic relationship matrix has been saved",
        )
        with gzip.open(gzip_output.with_suffix(".grm.gz"), "rt", encoding="utf-8") as stream:
            assert stream.read().splitlines() == kept_gzip_rows
        assert gzip_output.with_suffix(".grm.id").read_text(encoding="utf-8") == kept_ids

    for mode in (0, 1):
        # Legacy dc scales loop indices before subsetting with keep, leaving these values unchanged.
        expected = [1.1, 0.3, 1.4]
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                Path(work) / f"dc{mode}" / f"threads_{threads}",
                "pruned",
                ["--grm", prefix, "--make-grm", "--grm-cutoff-v1", 0.5, "--update-sex", sex, "--dc", mode],
                threads,
                "Parameterizing the GRM under the assumption of ",
            )
            assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
            assert read_floats(output.with_suffix(".grm.N.bin")) == [20.0, 15.0, 40.0]
            assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == "F1\tI1\nF1\tI3\n"


def scenario_grm_merge(gcta, work):
    first_prefix = Path(work) / "input" / "first"
    second_prefix = Path(work) / "input" / "second"
    first_matrix = [
        [1.0, 0.1, 0.2, 0.3],
        [0.1, 1.1, 0.4, 0.5],
        [0.2, 0.4, 1.2, 0.6],
        [0.3, 0.5, 0.6, 1.3],
    ]
    first_counts = [
        [10, 11, 12, 13],
        [11, 20, 14, 15],
        [12, 14, 30, 16],
        [13, 15, 16, 40],
    ]
    # The first source stores samples 2 and 3 in ascending order while the
    # second source stores 3 before 2, exercising the reversed-index branch.
    second_ids = [3, 2, 4, 5]
    second_order = [1, 0, 2, 3]
    source_matrix = [
        [2.0, 0.7, 0.8, 0.9],
        [0.7, 2.1, 1.0, 1.1],
        [0.8, 1.0, 2.2, 1.2],
        [0.9, 1.1, 1.2, 2.3],
    ]
    source_counts = [
        [21, 22, 23, 24],
        [22, 25, 26, 27],
        [23, 26, 28, 29],
        [24, 27, 29, 31],
    ]
    second_matrix = [[source_matrix[row][column] for column in second_order] for row in second_order]
    second_counts = [[source_counts[row][column] for column in second_order] for row in second_order]
    write_manual_grm(first_prefix, [0, 1, 2, 3], first_matrix, first_counts)
    write_manual_grm(second_prefix, second_ids, second_matrix, second_counts)
    first_gzip = Path(work) / "input" / "first_gzip"
    second_gzip = Path(work) / "input" / "second_gzip"
    write_manual_gzip_grm(first_gzip, [0, 1, 2, 3], first_matrix, first_counts)
    write_manual_gzip_grm(second_gzip, second_ids, second_matrix, second_counts)
    grm_list = Path(work) / "input" / "grms.txt"
    grm_list.write_text(f"{first_prefix}\n{second_prefix}\n", encoding="utf-8")
    gzip_list = Path(work) / "input" / "grms_gzip.txt"
    gzip_list.write_text(f"{first_gzip}\n{second_gzip}\n", encoding="utf-8")
    expected = [78.0 / 51.0, 25.0 / 38.0, 104.5 / 65.0]
    expected_counts = [51.0, 38.0, 65.0]
    expected_ids = "F1\tI2\nF1\tI3\n"

    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / f"threads_{threads}",
            "merged",
            ["--mgrm-bin", grm_list, "--make-grm"],
            threads,
            "2 GRMs have been merged together.",
        )
        assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
        assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == expected_ids
        outputs.append(output)
    assert_grm_equal(outputs[0], outputs[1])

    combinations = (
        ("binary-binary", "--mgrm-bin", grm_list, "--make-grm", True),
        ("gzip-binary", "--mgrm-gz", gzip_list, "--make-grm", True),
        ("binary-gzip", "--mgrm-bin", grm_list, "--make-grm-gz", False),
        ("gzip-gzip", "--mgrm-gz", gzip_list, "--make-grm-gz", False),
    )
    format_outputs = {}
    for threads in (1, 4):
        case = Path(work) / "formats" / f"threads_{threads}"
        for name, list_option, list_path, make_option, binary_output in combinations:
            output = run_legacy(
                gcta,
                case / name,
                "merged",
                [list_option, list_path, make_option],
                threads,
                "2 GRMs have been merged together.",
            )
            assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == expected_ids
            if binary_output:
                assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
                assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
            else:
                rows = gzip_table(output.with_suffix(".grm.gz"))
                assert [row[:2] for row in rows] == [["1", "1"], ["2", "1"], ["2", "2"]]
                assert [float(row[2]) for row in rows] == expected_counts
                for row, value in zip(rows, expected, strict=False):
                    assert_close(float(row[3]), value, output)
            format_outputs[(threads, name)] = output
    for threads in (1, 4):
        assert_floats_close(
            read_floats(format_outputs[(threads, "binary-binary")].with_suffix(".grm.bin")),
            read_floats(format_outputs[(threads, "gzip-binary")].with_suffix(".grm.bin")),
            format_outputs[(threads, "gzip-binary")],
        )
        assert_gzip_tables_close(
            format_outputs[(threads, "binary-gzip")].with_suffix(".grm.gz"),
            format_outputs[(threads, "gzip-gzip")].with_suffix(".grm.gz"),
        )

    for threads in (1, 4):
        case = Path(work) / "align-flag" / f"threads_{threads}"
        output = run_legacy(
            gcta,
            case,
            "merged",
            ["--mgrm-bin", grm_list, "--make-grm", "--grm-align"],
            threads,
            "2 GRMs have been merged together.",
        )
        assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
        assert read_floats(output.with_suffix(".grm.N.bin")) == expected_counts
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == expected_ids
        assert not list(case.rglob("*.aligned.grm.*"))

    keep = Path(work) / "input" / "keep.txt"
    keep.write_text("F1\tI3\n", encoding="utf-8")
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            Path(work) / "fallback" / f"threads_{threads}",
            "kept",
            ["--mgrm-bin", grm_list, "--make-grm", "--keep", keep],
            threads,
            "1 individuals are kept from",
        )
        # Legacy --keep indexes the merged matrix with first-source positions,
        # so this fallback retains the last source's row for the kept sample.
        assert_floats_close(read_floats(output.with_suffix(".grm.bin")), [2.3], output)
        assert read_floats(output.with_suffix(".grm.N.bin")) == [31.0]
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == "F1\tI3\n"

    errors = Path(work) / "errors"

    def expect_merge_error(name, arguments, diagnostics, full_pass):
        case = errors / name
        expect_error(gcta, case, "merge", [*arguments, "--out", "out"])
        console = (case / "merge.console").read_text(encoding="utf-8")
        for diagnostic in diagnostics:
            assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
        assert full_pass == ("Reading the GRM from the" in console)
        assert not list(case.glob("out.grm.*"))
        return console

    missing_list = errors / "missing.txt"
    expect_merge_error(
        "missing",
        ["--mgrm-bin", missing_list, "--make-grm"],
        [f"cannot open the file [{missing_list}] to read."],
        False,
    )

    empty_list = errors / "empty.txt"
    empty_list.write_text("", encoding="utf-8")
    expect_merge_error(
        "empty",
        ["--mgrm-bin", empty_list, "--make-grm"],
        [
            f"There are 0 GRM file names specified in [{empty_list}].",
            f"no GRM file name is found in [{empty_list}].",
        ],
        False,
    )

    many_list = errors / "many.txt"
    many_list.write_text(f"{first_prefix}\n" * 1001, encoding="utf-8")
    expect_merge_error(
        "many",
        ["--mgrm-bin", many_list, "--make-grm"],
        [
            f"There are 1001 GRM file names specified in [{many_list}].",
            f"too many GRM file names specified in [{many_list}]. The maximum number is 1000.",
        ],
        False,
    )

    disjoint = errors / "disjoint"
    write_manual_grm(disjoint / "input" / "a", [0, 1], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    write_manual_grm(disjoint / "input" / "b", [2, 3], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    disjoint_list = disjoint / "grms.txt"
    disjoint_list.write_text(f"{disjoint / 'input' / 'a'}\n{disjoint / 'input' / 'b'}\n", encoding="utf-8")
    expect_merge_error(
        "disjoint",
        ["--mgrm-bin", disjoint_list, "--make-grm"],
        ["no individual is in common among the GRM files."],
        False,
    )

    duplicate = errors / "duplicate"
    duplicate_source = duplicate / "input" / "a"
    write_manual_grm(duplicate_source, [0, 0], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    duplicate_list = duplicate / "grms.txt"
    duplicate_list.write_text(f"{duplicate_source}\n", encoding="utf-8")
    expect_merge_error(
        "duplicate",
        ["--mgrm-bin", duplicate_list, "--make-grm"],
        ['Duplicate individual ID found: "F1\tI0".'],
        False,
    )

    missing_id = errors / "missing-id"
    missing_id_source = missing_id / "input" / "a"
    write_manual_grm(missing_id_source, [0, 1], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    missing_id_source.with_suffix(".grm.id").unlink()
    missing_id_list = missing_id / "grms.txt"
    missing_id_list.write_text(f"{missing_id_source}\n", encoding="utf-8")
    expect_merge_error(
        "missing-id",
        ["--mgrm-bin", missing_id_list, "--make-grm"],
        [f"cannot open the file [{missing_id_source}.grm.id] to read."],
        False,
    )

    missing_matrix = errors / "missing-matrix"
    missing_matrix_source = missing_matrix / "input" / "a"
    write_manual_grm(missing_matrix_source, [0, 1], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    missing_matrix_source.with_suffix(".grm.bin").unlink()
    missing_matrix_list = missing_matrix / "grms.txt"
    missing_matrix_list.write_text(f"{missing_matrix_source}\n", encoding="utf-8")
    console = expect_merge_error(
        "missing-matrix",
        ["--mgrm-bin", missing_matrix_list, "--make-grm"],
        [
            "Reading the GRM from the 1th file ...",
            f"cannot open the file [{missing_matrix_source}.grm.bin] to read.",
        ],
        True,
    )
    assert "GRMs have been merged together." not in console

    missing_counts = errors / "missing-counts"
    missing_counts_source = missing_counts / "input" / "a"
    write_manual_grm(missing_counts_source, [0, 1], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    missing_counts_source.with_suffix(".grm.N.bin").unlink()
    missing_counts_list = missing_counts / "grms.txt"
    missing_counts_list.write_text(f"{missing_counts_source}\n", encoding="utf-8")
    console = expect_merge_error(
        "missing-counts",
        ["--mgrm-bin", missing_counts_list, "--make-grm"],
        [
            "Reading the GRM from the 1th file ...",
            f"cannot open the file [{missing_counts_source}.grm.N.bin] to read.",
        ],
        True,
    )
    assert "GRMs have been merged together." not in console


def scenario_grm_conversion(gcta, work):
    work = Path(work)
    sample_ids = [("F:1", "I:0"), ("F:1", "I:1"), ("F:2", "I:0"), ("F:2", "I:2")]
    matrix = [
        [1.0, 0.125, -0.25, 0.5],
        [0.125, 1.25, 0.375, -0.5],
        [-0.25, 0.375, 0.75, 0.625],
        [0.5, -0.5, 0.625, 1.5],
    ]
    counts = [
        [10, 11, 12, 13],
        [11, 20, 14, 15],
        [12, 14, 30, 16],
        [13, 15, 16, 40],
    ]
    sample_count = len(sample_ids)
    canonical_ids = "".join(f"{family}\t{individual}\n" for family, individual in sample_ids)
    source_ids = "".join(
        f"{family}\t{individual}" + ("\textra\n" if index % 2 == 0 else "\n")
        for index, (family, individual) in enumerate(sample_ids)
    )
    matrix_values = [matrix[row][column] for row in range(sample_count) for column in range(row + 1)]
    count_values = [float(counts[row][column]) for row in range(sample_count) for column in range(row + 1)]
    binary_matrix = struct.pack(f"<{len(matrix_values)}f", *matrix_values)
    binary_counts = struct.pack(f"<{len(count_values)}f", *count_values)
    expected_gzip_rows = [
        f"{row + 1}\t{column + 1}\t{counts[row][column]:.6e}\t{matrix[row][column]:.6e}"
        for row in range(sample_count)
        for column in range(row + 1)
    ]

    def write_binary(prefix, ids_text=source_ids):
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{prefix}.grm.id").write_text(ids_text, encoding="utf-8")
        Path(f"{prefix}.grm.bin").write_bytes(binary_matrix)
        Path(f"{prefix}.grm.N.bin").write_bytes(binary_counts)

    binary_source = work / "input" / "binary"
    gzip_source = work / "input" / "gzip"
    write_binary(binary_source)
    gzip_source.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{gzip_source}.grm.id").write_text(source_ids, encoding="utf-8")
    with gzip.open(f"{gzip_source}.grm.gz", "wt", encoding="utf-8") as stream:
        for row in range(sample_count):
            for column in range(row + 1):
                stream.write(f"{row + 1}\t{column + 1}\t{counts[row][column]}\t{matrix[row][column]}\n")

    def assert_conversion_output(output, binary_output):
        output = Path(output)
        if binary_output:
            assert Path(f"{output}.grm.bin").read_bytes() == binary_matrix
            assert Path(f"{output}.grm.N.bin").read_bytes() == binary_counts
            assert not Path(f"{output}.grm.gz").exists()
        else:
            with gzip.open(f"{output}.grm.gz", "rt", encoding="utf-8") as stream:
                rows = stream.read().splitlines()
            assert rows == expected_gzip_rows
            assert len(rows) == sample_count * (sample_count + 1) // 2
            assert not Path(f"{output}.grm.bin").exists()
            assert not Path(f"{output}.grm.N.bin").exists()
        assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == canonical_ids

    directions = (
        ("binary-binary", "--grm", binary_source, "--make-grm", True),
        ("binary-gzip", "--grm", binary_source, "--make-grm-gz", False),
        ("gzip-binary", "--grm-gz", gzip_source, "--make-grm", True),
        ("gzip-gzip", "--grm-gz", gzip_source, "--make-grm-gz", False),
    )
    converted = {}
    for threads in (1, 4):
        case = work / f"threads_{threads}"
        for name, input_option, source, make_option, binary_output in directions:
            terminal = (
                "GRM of 4 individuals has been saved"
                if binary_output
                else "The genetic relationship matrix has been saved"
            )
            output = run_legacy(
                gcta,
                case,
                name,
                [input_option, source, make_option],
                threads,
                terminal,
            )
            assert_conversion_output(output, binary_output)
            converted[(threads, name)] = output
    for name, _, _, _, _ in directions:
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.gz", ".grm.id"):
            first = Path(f"{converted[(1, name)]}{suffix}")
            second = Path(f"{converted[(4, name)]}{suffix}")
            assert first.exists() == second.exists()
            if first.exists():
                assert first.read_bytes() == second.read_bytes()

    def run_default_output(threads):
        case = work / "default" / f"threads_{threads}"
        case.mkdir(parents=True, exist_ok=True)
        environment = os.environ.copy()
        environment.update(
            {
                "OMP_NUM_THREADS": str(threads),
                "OMP_DYNAMIC": "FALSE",
                "MKL_NUM_THREADS": str(threads),
                "MKL_DYNAMIC": "FALSE",
            }
        )
        command = [
            str(Path(gcta).resolve()),
            "--grm",
            str(Path(binary_source).resolve()),
            "--make-grm",
            "--thread-num",
            str(threads),
        ]
        result = subprocess.run(
            command,
            cwd=case,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=120,
            check=False,
        )
        (case / "default.console").write_text(result.stdout, encoding="utf-8")
        assert result.returncode == 0, result.stdout
        assert "Using default output file 'output'" in result.stdout
        return case / "gcta"

    default_outputs = []
    for threads in (1, 4):
        output = run_default_output(threads)
        assert_conversion_output(output, True)
        case = output.parent
        assert (case / "output.log").is_file()
        assert not (case / "gcta.log").exists()
        assert not (case / "output.grm.bin").exists()
        default_outputs.append(output)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert Path(f"{default_outputs[0]}{suffix}").read_bytes() == Path(f"{default_outputs[1]}{suffix}").read_bytes()

    for threads in (1, 4):
        case = work / "in_place" / f"threads_{threads}"
        source = case / "source"
        write_binary(source, canonical_ids)
        before = {suffix: Path(f"{source}{suffix}").read_bytes() for suffix in (".grm.bin", ".grm.N.bin", ".grm.id")}
        output = run_legacy(
            gcta,
            case,
            "source",
            ["--grm", source, "--make-grm"],
            threads,
            "GRM of 4 individuals has been saved",
        )
        assert output == source
        for suffix, data in before.items():
            assert Path(f"{source}{suffix}").read_bytes() == data

    alias_cases = (
        ("alias-d", ["--grm", binary_source, "--make-grm-d-v1"], True, ".d.grm"),
        ("alias-inbred", ["--grm", binary_source, "--make-grm-inbred-bin"], True, None),
        ("alias-alg", ["--grm", binary_source, "--make-grm-alg", "1"], True, None),
        ("order-gz-make", ["--grm", binary_source, "--make-grm-gz", "--make-grm"], False, None),
        ("order-f3-gz", ["--grm", binary_source, "--make-grm-f3", "--make-grm-gz"], False, None),
        ("order-gz-f3", ["--grm-gz", gzip_source, "--make-grm-gz", "--make-grm-f3"], True, None),
        ("order-gz-bin", ["--grm", binary_source, "--make-grm-gz", "--make-grm-bin"], False, None),
        ("order-gz-d", ["--grm", binary_source, "--make-grm-gz", "--make-grm-d-v1"], False, ".d.grm"),
    )
    for threads in (1, 4):
        case = work / "aliases" / f"threads_{threads}"
        for name, arguments, binary_output, d_suffix in alias_cases:
            terminal = (
                "GRM of 4 individuals has been saved"
                if binary_output
                else "The genetic relationship matrix has been saved"
            )
            output = run_legacy(gcta, case, name, arguments, threads, terminal)
            assert_conversion_output(output, binary_output)
            if d_suffix:
                assert not list(case.glob(f"{name}{d_suffix}.*"))

    keep = work / "input" / "keep.txt"
    keep.write_text("F:1\tI:1\n", encoding="utf-8")
    fallback_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            work / "fallback" / f"threads_{threads}",
            "kept",
            ["--grm", binary_source, "--make-grm", "--keep", keep],
            threads,
            "1 individuals are kept from",
        )
        assert read_floats(output.with_suffix(".grm.bin")) == [matrix[1][1]]
        assert read_floats(output.with_suffix(".grm.N.bin")) == [float(counts[1][1])]
        assert output.with_suffix(".grm.id").read_text(encoding="utf-8") == "F:1\tI:1\n"
        fallback_outputs.append(output)
    for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
        assert (
            Path(f"{fallback_outputs[0]}{suffix}").read_bytes() == Path(f"{fallback_outputs[1]}{suffix}").read_bytes()
        )

    errors = work / "errors"

    def expect_conversion_error(name, arguments, diagnostics, forbidden, threads):
        case = errors / name / f"threads_{threads}"
        expect_error(gcta, case, "convert", [*arguments, "--out", "out"], threads=threads)
        console = (case / "convert.console").read_text(encoding="utf-8")
        position = -1
        for diagnostic in diagnostics:
            assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
            index = console.index(diagnostic)
            assert index > position, f"Diagnostic out of order {diagnostic!r}:\n{console}"
            position = index
        for diagnostic in forbidden:
            assert diagnostic not in console, f"Unexpected diagnostic {diagnostic!r}:\n{console}"
        assert not list(case.glob("out.grm.*"))

    duplicate = work / "input" / "duplicate"
    duplicate.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{duplicate}.grm.id").write_text("F:1\tI:0\nF:1\tI:0\n", encoding="utf-8")
    missing_counts = work / "input" / "missing_counts"
    write_binary(missing_counts)
    Path(f"{missing_counts}.grm.N.bin").unlink()
    short_gzip = work / "input" / "short_gzip"
    Path(f"{short_gzip}.grm.id").write_text("F1\tI0\nF1\tI1\nF1\tI2\n", encoding="utf-8")
    with gzip.open(f"{short_gzip}.grm.gz", "wt", encoding="utf-8") as stream:
        stream.write("1\t1\t10\t1.0\n2\t1\t11\t0.1\n2\t2\t20\t1.1\n")

    for threads in (1, 4):
        expect_conversion_error(
            "duplicate",
            ["--grm", duplicate, "--make-grm"],
            [
                f"Reading IDs of the GRM from [{duplicate}.grm.id].",
                f"2 IDs are read from [{duplicate}.grm.id].",
                'Duplicate individual ID found: "F:1\tI:0".',
            ],
            ["Reading the GRM from [", "cannot open the file"],
            threads,
        )
        expect_conversion_error(
            "missing-counts",
            ["--grm", missing_counts, "--make-grm"],
            [
                f"Reading the GRM from [{missing_counts}.grm.bin].",
                f"cannot open the file [{missing_counts}.grm.N.bin] to read.",
            ],
            ["GRM for 4 individuals"],
            threads,
        )
        expect_conversion_error(
            "short-gzip",
            ["--grm-gz", short_gzip, "--make-grm"],
            [
                f"Reading the GRM from [{short_gzip}.grm.gz].",
                f"there are 3 lines in the [{short_gzip}.grm.gz] file. The expected number of lines is 6.",
            ],
            ["GRM for 3 individuals"],
            threads,
        )


def write_manual_gzip_grm(prefix, ids, matrix, counts):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{prefix}.grm.id").write_text("".join(f"F1\tI{index}\n" for index in ids), encoding="utf-8")
    with gzip.open(f"{prefix}.grm.gz", "wt", encoding="utf-8") as stream:
        for row in range(len(ids)):
            for column in range(row + 1):
                stream.write(f"{row + 1}\t{column + 1}\t{counts[row][column]}\t{matrix[row][column]}\n")


def scenario_grm_align(gcta, work):
    prefix, _ = make_basic_fixture(work)
    keep = Path(work) / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in range(2, 8)), encoding="utf-8")
    outputs = []
    for threads in (1, 4):
        case = Path(work) / f"threads_{threads}"
        full = run_gcta(gcta, case, "full", ["--bfile", prefix, "--make-grm-v1"])
        subset = run_gcta(gcta, case, "subset", ["--bfile", prefix, "--keep", keep, "--make-grm-v1"])
        grm_list = case / "grms.txt"
        grm_list.write_text(f"{full}\n{subset}\n", encoding="utf-8")
        run_legacy(
            gcta,
            case,
            "align",
            ["--mgrm", grm_list, "--grm-align"],
            threads,
            "2 GRMs have been aligned",
        )
        assert path_with(full, ".aligned.grm.id").read_bytes() == path_with(subset, ".aligned.grm.id").read_bytes()
        assert all(math.isfinite(value) for value in read_floats(path_with(full, ".aligned.grm.bin")))
        assert all(math.isfinite(value) for value in read_floats(path_with(subset, ".aligned.grm.bin")))
        outputs.append((full, subset))
    for first, second in zip(outputs[0], outputs[1], strict=False):
        for suffix in (".aligned.grm.bin", ".aligned.grm.N.bin", ".aligned.grm.id"):
            assert path_with(first, suffix).read_bytes() == path_with(second, suffix).read_bytes()

    matrix_a = [[1.0, 0.1, 0.2], [0.1, 1.1, 0.4], [0.2, 0.4, 1.2]]
    counts_a = [[10, 11, 12], [11, 20, 14], [12, 14, 30]]
    matrix_b = [[2.2, 0.7, 0.9], [0.7, 2.0, 0.8], [0.9, 0.8, 2.3]]
    counts_b = [[28, 26, 24], [26, 21, 23], [24, 23, 31]]
    expected = {
        "a": ([1.0, 0.2, 1.2], [10.0, 12.0, 30.0]),
        "b": ([2.0, 0.7, 2.2], [21.0, 26.0, 28.0]),
    }
    permuted_bytes = {}
    for threads in (1, 4):
        case = Path(work) / "permuted" / f"threads_{threads}"
        binary_a = case / "binary" / "a"
        binary_b = case / "binary" / "b"
        gzip_a = case / "gzip" / "a"
        gzip_b = case / "gzip" / "b"
        write_manual_grm(binary_a, [0, 1, 2], matrix_a, counts_a)
        write_manual_grm(binary_b, [2, 0, 3], matrix_b, counts_b)
        write_manual_gzip_grm(gzip_a, [0, 1, 2], matrix_a, counts_a)
        write_manual_gzip_grm(gzip_b, [2, 0, 3], matrix_b, counts_b)
        binary_list = case / "binary" / "grms.txt"
        binary_list.write_text(f"{binary_a}\n{binary_b}\n", encoding="utf-8")
        gzip_list = case / "gzip" / "grms.txt"
        gzip_list.write_text(f"{gzip_a}\n{gzip_b}\n", encoding="utf-8")
        for option, grm_list, sources in (
            ("--mgrm-bin", binary_list, (binary_a, binary_b)),
            ("--mgrm-gz", gzip_list, (gzip_a, gzip_b)),
        ):
            run_legacy(
                gcta,
                case / option.removeprefix("--"),
                "aligned",
                [option, grm_list, "--grm-align"],
                threads,
                "2 GRMs have been aligned",
            )
            for source, name in zip(sources, ("a", "b"), strict=False):
                values, counts = expected[name]
                assert_floats_close(read_floats(path_with(source, ".aligned.grm.bin")), values, source)
                assert read_floats(path_with(source, ".aligned.grm.N.bin")) == counts
                assert path_with(source, ".aligned.grm.id").read_text(encoding="utf-8") == "F1\tI0\nF1\tI2\n"
        for suffix in (".aligned.grm.bin", ".aligned.grm.N.bin", ".aligned.grm.id"):
            for name, binary_source, gzip_source in (
                ("a", binary_a, gzip_a),
                ("b", binary_b, gzip_b),
            ):
                binary_data = path_with(binary_source, suffix).read_bytes()
                assert binary_data == path_with(gzip_source, suffix).read_bytes()
                permuted_bytes.setdefault((name, suffix), {})[threads] = binary_data
    for name, suffix in permuted_bytes:
        assert permuted_bytes[(name, suffix)][1] == permuted_bytes[(name, suffix)][4]

    errors = Path(work) / "errors"
    missing_list = errors / "missing.txt"
    expect_error(
        gcta,
        errors / "missing",
        "align",
        ["--mgrm-bin", missing_list, "--grm-align"],
    )
    console = (errors / "missing" / "align.console").read_text(encoding="utf-8")
    assert f"cannot open the file [{missing_list}] to read." in console
    assert "Reading the GRM from the" not in console
    assert not list((errors / "missing").glob("*.aligned.grm.*"))

    empty_list = errors / "empty.txt"
    empty_list.write_text("", encoding="utf-8")
    expect_error(
        gcta,
        errors / "empty",
        "align",
        ["--mgrm-bin", empty_list, "--grm-align"],
    )
    console = (errors / "empty" / "align.console").read_text(encoding="utf-8")
    assert f"There are 0 GRM file names specified in [{empty_list}]." in console
    assert f"no GRM file name is found in [{empty_list}]." in console
    assert "Reading the GRM from the" not in console
    assert not list((errors / "empty").glob("*.aligned.grm.*"))

    disjoint = errors / "disjoint"
    disjoint_a = disjoint / "a"
    disjoint_b = disjoint / "b"
    write_manual_grm(disjoint_a, [0, 1], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    write_manual_grm(disjoint_b, [2, 3], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    disjoint_list = disjoint / "grms.txt"
    disjoint_list.write_text(f"{disjoint_a}\n{disjoint_b}\n", encoding="utf-8")
    expect_error(
        gcta,
        disjoint,
        "align",
        ["--mgrm-bin", disjoint_list, "--grm-align"],
    )
    console = (disjoint / "align.console").read_text(encoding="utf-8")
    assert "no individual is in common among the GRM files." in console
    assert "Reading the GRM from the" not in console
    assert not list(disjoint.glob("*.aligned.grm.*"))

    duplicate = errors / "duplicate"
    duplicate_source = duplicate / "a"
    write_manual_grm(duplicate_source, [0, 0], [[1.0, 0.5], [0.5, 1.0]], [[10, 11], [11, 20]])
    duplicate_list = duplicate / "grms.txt"
    duplicate_list.write_text(f"{duplicate_source}\n", encoding="utf-8")
    expect_error(
        gcta,
        duplicate,
        "align",
        ["--mgrm-bin", duplicate_list, "--grm-align"],
    )
    console = (duplicate / "align.console").read_text(encoding="utf-8")
    assert 'Duplicate individual ID found: "F1\tI0".' in console
    assert "Reading the GRM from the" not in console
    assert not list(duplicate.glob("*.aligned.grm.*"))

    missing_grm = errors / "no-grm"
    expect_error(gcta, missing_grm, "align", ["--grm-align"])
    console = (missing_grm / "align.console").read_text(encoding="utf-8")
    assert "no analysis has been launched by the option(s)." in console
    assert "Reading the GRM from the" not in console
    assert not list(missing_grm.glob("*.aligned.grm.*"))

    precedence = Path(work) / "precedence"
    source = precedence / "source"
    write_manual_grm(source, [0, 1, 2], matrix_a, counts_a)
    for threads in (1, 4):
        pca = run_legacy(
            gcta,
            precedence / f"pca_{threads}",
            "pca",
            ["--grm", source, "--pca", 2, "--grm-align"],
            threads,
            "Eigenvalues of",
        )
        eigenvalues = [float(row[0]) for row in read_table(path_with(pca, ".eigenval"))]
        assert len(eigenvalues) == 3
        assert_close(sum(eigenvalues), 3.3, "PCA eigenvalue trace")
        eigenvectors = read_table(path_with(pca, ".eigenvec"))
        assert [row[:2] for row in eigenvectors] == [["F1", "I0"], ["F1", "I1"], ["F1", "I2"]]
        for column in range(2, 4):
            assert_close(
                sum(float(row[column]) ** 2 for row in eigenvectors),
                1.0,
                "PCA eigenvector norm",
            )
        make = run_legacy(
            gcta,
            precedence / f"make_{threads}",
            "make",
            ["--grm", source, "--make-grm", "--grm-align"],
            threads,
            "GRM of 3 individuals has been saved",
        )
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
            assert path_with(make, suffix).read_bytes() == path_with(source, suffix).read_bytes()
    assert not list(precedence.glob("**/*.aligned.grm.*"))


def scenario_make_bk(gcta, work):
    work = Path(work)
    prefix, _ = make_basic_fixture(work)
    grm = run_gcta(gcta, work, "source", ["--bfile", prefix, "--make-grm-v1"])
    original = read_floats(path_with(grm, ".grm.bin"))
    expected = []
    sample_count = 8
    index = 0
    for row in range(sample_count):
        for column in range(row + 1):
            value = original[index]
            expected.append(0.0 if column < row and value < 0.05 else value)
            index += 1
    outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            work / f"threads_{threads}",
            "bk",
            ["--grm", grm, "--make-bK", 0.05, "--save-ram"],
            threads,
            "The off-diagonals that are < 0.05 are set to zero.",
        )
        assert_floats_close(read_floats(output.with_suffix(".grm.bin")), expected, output)
        assert path_with(output, ".grm.N.bin").read_bytes() == path_with(grm, ".grm.N.bin").read_bytes()
        assert path_with(output, ".grm.id").read_bytes() == path_with(grm, ".grm.id").read_bytes()
        outputs.append(output)
    assert_grm_equal(outputs[0], outputs[1])

    threshold = 0.25
    threshold_ids = [("F2", "I3"), ("F1", "I10"), ("F1", "I2"), ("F2", "I1")]
    threshold_matrix = [
        [0.1, 0.2, 0.25, 0.15],
        [0.2, 0.9, 0.3, 0.25],
        [0.25, 0.3, 0.8, 0.4],
        [0.15, 0.25, 0.4, 0.7],
    ]
    threshold_counts = [
        [100, 101, 102, 103],
        [101, 104, 105, 106],
        [102, 105, 107, 108],
        [103, 106, 108, 109],
    ]

    def write_binary(prefix, sample_ids, values, sample_counts):
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        path_with(prefix, ".grm.id").write_text(
            "".join(f"{family}\t{individual}\n" for family, individual in sample_ids),
            encoding="utf-8",
        )
        lower = [values[row][column] for row in range(len(values)) for column in range(row + 1)]
        path_with(prefix, ".grm.bin").write_bytes(struct.pack(f"<{len(lower)}f", *lower))
        lower_counts = [sample_counts[row][column] for row in range(len(sample_counts)) for column in range(row + 1)]
        path_with(prefix, ".grm.N.bin").write_bytes(struct.pack(f"<{len(lower_counts)}f", *lower_counts))

    threshold_source = work / "threshold" / "input" / "source"
    write_binary(threshold_source, threshold_ids, threshold_matrix, threshold_counts)
    source_values = read_floats(path_with(threshold_source, ".grm.bin"))
    expected_values = []
    index = 0
    for row in range(len(threshold_ids)):
        for column in range(row + 1):
            value = source_values[index]
            expected_values.append(0.0 if column < row and value < threshold else value)
            index += 1
    assert expected_values[0] == source_values[0]
    assert expected_values[1] == 0.0
    assert expected_values[3] == source_values[3]
    expected_bin = struct.pack(f"<{len(expected_values)}f", *expected_values)
    threshold_outputs = []
    for threads in (1, 4):
        output = run_legacy(
            gcta,
            work / "threshold" / f"threads_{threads}",
            "pruned",
            ["--grm", threshold_source, "--make-bK", threshold, "--save-ram"],
            threads,
            f"The off-diagonals that are < {threshold} are set to zero.",
        )
        assert path_with(output, ".grm.bin").read_bytes() == expected_bin
        assert path_with(output, ".grm.N.bin").read_bytes() == path_with(threshold_source, ".grm.N.bin").read_bytes()
        assert path_with(output, ".grm.id").read_bytes() == path_with(threshold_source, ".grm.id").read_bytes()
        threshold_outputs.append(output)
    assert (
        path_with(threshold_outputs[0], ".grm.bin").read_bytes()
        == path_with(threshold_outputs[1], ".grm.bin").read_bytes()
    )

    def expected_subset(indices):
        source_bin = read_floats(path_with(threshold_source, ".grm.bin"))
        source_counts = read_floats(path_with(threshold_source, ".grm.N.bin"))
        subset_bin = []
        subset_counts = []
        for subset_row, source_row in enumerate(indices):
            for subset_column, source_column in enumerate(indices[: subset_row + 1]):
                index = source_row * (source_row + 1) // 2 + source_column
                value = source_bin[index]
                subset_bin.append(0.0 if subset_column < subset_row and value < threshold else value)
                subset_counts.append(source_counts[index])
        return (
            struct.pack(f"<{len(subset_bin)}f", *subset_bin),
            struct.pack(f"<{len(subset_counts)}f", *subset_counts),
        )

    (work / "fallback").mkdir(parents=True, exist_ok=True)
    keep_file = work / "fallback" / "keep.txt"
    keep_file.write_text("F1\tI10\nF2\tI1\n", encoding="utf-8")
    remove_file = work / "fallback" / "remove.txt"
    remove_file.write_text("F2\tI3\n", encoding="utf-8")
    fallback_cases = (
        ("keep", ["--keep", keep_file], [1, 3], "2 individuals are kept from"),
        ("remove", ["--remove", remove_file], [1, 2, 3], "1 individuals are removed from"),
    )
    for name, modifier, indices, terminal in fallback_cases:
        expected_bin, expected_counts = expected_subset(indices)
        fallback_outputs = []
        for threads in (1, 4):
            output = run_legacy(
                gcta,
                work / "fallback" / name / f"threads_{threads}",
                "pruned",
                ["--grm", threshold_source, "--make-bK", threshold, "--save-ram", *modifier],
                threads,
                f"The off-diagonals that are < {threshold} are set to zero.",
            )
            assert path_with(output, ".grm.bin").read_bytes() == expected_bin
            assert path_with(output, ".grm.N.bin").read_bytes() == expected_counts
            log = path_with(output, ".log").read_text(encoding="utf-8")
            assert terminal in log
            fallback_outputs.append(output)
        assert (
            path_with(fallback_outputs[0], ".grm.bin").read_bytes()
            == path_with(fallback_outputs[1], ".grm.bin").read_bytes()
        )

    for threads in (1, 4):
        output = run_legacy(
            gcta,
            work / "precedence" / "make" / f"threads_{threads}",
            "made",
            ["--grm", threshold_source, "--make-grm", "--make-bK", threshold, "--save-ram"],
            threads,
            "GRM of 4 individuals has been saved",
        )
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.id"):
            assert path_with(output, suffix).read_bytes() == path_with(threshold_source, suffix).read_bytes()
        log = path_with(output, ".log").read_text(encoding="utf-8")
        assert "The off-diagonals that are <" not in log

    for threads in (1, 4):
        case = work / "precedence" / "align" / f"threads_{threads}"
        alignment_sources = [case / "source_a", case / "source_b"]
        for source in alignment_sources:
            write_binary(source, threshold_ids, threshold_matrix, threshold_counts)
        grm_list = case / "grms.txt"
        grm_list.write_text("".join(f"{source}\n" for source in alignment_sources), encoding="utf-8")
        output = run_legacy(
            gcta,
            case,
            "aligned",
            ["--grm", grm_list, "--grm-align", "--make-bK", threshold, "--save-ram"],
            threads,
            "2 GRMs have been aligned",
        )
        for source in alignment_sources:
            for suffix in (".aligned.grm.bin", ".aligned.grm.N.bin", ".aligned.grm.id"):
                assert path_with(source, suffix).is_file()
            assert (
                path_with(source, ".aligned.grm.N.bin").read_bytes()
                == path_with(threshold_source, ".grm.N.bin").read_bytes()
            )
            assert (
                path_with(source, ".aligned.grm.id").read_bytes() == path_with(threshold_source, ".grm.id").read_bytes()
            )
        assert not path_with(output, ".grm.bin").exists()
        log = path_with(output, ".log").read_text(encoding="utf-8")
        assert "The off-diagonals that are <" not in log

    errors = work / "errors"
    if errors.exists():
        shutil.rmtree(errors)

    missing_counts = errors / "missing-counts" / "source"
    write_binary(missing_counts, threshold_ids, threshold_matrix, threshold_counts)
    path_with(missing_counts, ".grm.N.bin").unlink()
    expect_error(
        gcta,
        errors / "missing-counts",
        "prune",
        ["--grm", missing_counts, "--make-bK", threshold, "--save-ram", "--out", "out"],
    )
    console = (errors / "missing-counts" / "prune.console").read_text(encoding="utf-8")
    diagnostics = [
        f"Reading IDs of the GRM from [{missing_counts}.grm.id].",
        f"4 IDs are read from [{missing_counts}.grm.id].",
        f"Reading the GRM from [{missing_counts}.grm.bin].",
        f"cannot open the file [{missing_counts}.grm.N.bin] to read.",
    ]
    position = -1
    for diagnostic in diagnostics:
        assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
        index = console.index(diagnostic)
        assert index > position, f"Diagnostic out of order {diagnostic!r}:\n{console}"
        position = index
    assert "The off-diagonals that are <" not in console
    assert not list((errors / "missing-counts").glob("out.grm.*"))

    gzip_source = errors / "gzip" / "source"
    path_with(gzip_source, ".grm.id").parent.mkdir(parents=True, exist_ok=True)
    path_with(gzip_source, ".grm.id").write_text(
        "".join(f"{family}\t{individual}\n" for family, individual in threshold_ids),
        encoding="utf-8",
    )
    with gzip.open(path_with(gzip_source, ".grm.gz"), "wt", encoding="utf-8") as stream:
        for row in range(len(threshold_ids)):
            for column in range(row + 1):
                stream.write(
                    f"{row + 1}\t{column + 1}\t{threshold_counts[row][column]}\t{threshold_matrix[row][column]}\n"
                )
    expect_error(
        gcta,
        errors / "gzip",
        "prune",
        ["--grm-gz", gzip_source, "--make-bK", threshold, "--out", "out"],
    )
    console = (errors / "gzip" / "prune.console").read_text(encoding="utf-8")
    assert "can't find the --grm flag that is essential to --make-bK" in console
    assert "Accepted options:" not in console
    assert "The off-diagonals that are <" not in console
    assert not list((errors / "gzip").glob("out.grm.*"))

    expect_error(
        gcta,
        errors / "two-values",
        "prune",
        [
            "--grm",
            threshold_source,
            "--make-bK",
            threshold,
            0.5,
            "--save-ram",
            "--out",
            "out",
        ],
    )
    console = (errors / "two-values" / "prune.console").read_text(encoding="utf-8")
    assert 'invalid option "0.5".' in console
    assert "The off-diagonals that are <" not in console
    assert not list((errors / "two-values").glob("out.grm.*"))


def scenario_grm_pca(gcta, work):
    work = Path(work)
    ids = [("F2", "I1"), ("F1", "I2"), ("F1", "I1")]
    matrix = [
        [2.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 0.0, 0.5],
    ]
    counts = [
        [10, 11, 12],
        [11, 20, 14],
        [12, 14, 30],
    ]
    expected_eigenvalues = b"3\n1\n0.5\n"
    expected_values = (3.0, 1.0, 0.5)
    off_diagonal = 1.0 / math.sqrt(2.0)
    expected_components = {
        ids[0]: (off_diagonal, off_diagonal, 0.0),
        ids[1]: (off_diagonal, off_diagonal, 0.0),
        ids[2]: (0.0, 0.0, 1.0),
    }

    def write_binary(prefix, sample_ids, values, sample_counts=None):
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{prefix}.grm.id").write_text(
            "".join(f"{family}\t{individual}\n" for family, individual in sample_ids),
            encoding="utf-8",
        )
        lower = [values[row][column] for row in range(len(values)) for column in range(row + 1)]
        Path(f"{prefix}.grm.bin").write_bytes(struct.pack(f"<{len(lower)}f", *lower))
        if sample_counts is not None:
            lower_counts = [
                sample_counts[row][column] for row in range(len(sample_counts)) for column in range(row + 1)
            ]
            Path(f"{prefix}.grm.N.bin").write_bytes(struct.pack(f"<{len(lower_counts)}f", *lower_counts))

    def write_gzip(prefix, sample_ids, values, sample_counts):
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{prefix}.grm.id").write_text(
            "".join(f"{family}\t{individual}\n" for family, individual in sample_ids),
            encoding="utf-8",
        )
        with gzip.open(f"{prefix}.grm.gz", "wt", encoding="utf-8") as stream:
            for row in range(len(values)):
                for column in range(row + 1):
                    stream.write(f"{row + 1}\t{column + 1}\t{sample_counts[row][column]}\t{values[row][column]}\n")

    def assert_analytic(output, requested, sample_ids=ids, values=matrix, components=None):
        output = Path(output)
        assert output.with_suffix(".eigenval").read_bytes() == expected_eigenvalues
        rows = read_table(output.with_suffix(".eigenvec"))
        sample_count = len(sample_ids)
        selected = min(requested, sample_count)
        assert [tuple(row[:2]) for row in rows] == sample_ids
        assert all(len(row) == 2 + selected for row in rows)
        if components is None:
            components = expected_components
        vectors = [[float(row[2 + column]) for row in rows] for column in range(selected)]
        for column, vector in enumerate(vectors):
            assert_close(
                sum(value * value for value in vector),
                1.0,
                f"{output} eigenvector {column} norm",
                abs_tol=1e-6,
            )
            for previous in range(column):
                assert_close(
                    sum(left * right for left, right in zip(vector, vectors[previous], strict=False)),
                    0.0,
                    f"{output} eigenvector {column} orthogonality",
                    abs_tol=1e-6,
                )
            for index, row in enumerate(values):
                residual = (
                    sum(row[k] * vector[k] for k in range(sample_count)) - expected_values[column] * vector[index]
                )
                assert abs(residual) <= 5e-6, f"{output} eigenpair {column} residual {residual}"
            for row in rows:
                identity = tuple(row[:2])
                assert_close(
                    abs(float(row[2 + column])),
                    components[identity][column],
                    f"{output} eigenvector {column} component for {identity}",
                    abs_tol=1e-6,
                )

    def run_fresh(case, name, arguments, threads, terminal):
        directory = work / case / f"threads_{threads}"
        if directory.exists():
            shutil.rmtree(directory)
        return run_legacy(gcta, directory, name, arguments, threads, terminal)

    def run_pca(case, arguments, threads, requested=3, sample_ids=ids, values=matrix, components=None):
        output = run_fresh(
            case,
            "pca",
            arguments,
            threads,
            f"Eigenvalues of {len(sample_ids)} individuals",
        )
        assert_analytic(output, requested, sample_ids, values, components)
        return output

    binary_source = work / "input" / "binary"
    write_binary(binary_source, ids, matrix, counts)
    gzip_source = work / "input" / "gzip"
    write_gzip(gzip_source, ids, matrix, counts)
    no_counts_source = work / "input" / "binary-no-counts"
    write_binary(no_counts_source, ids, matrix)

    for threads in (1, 4):
        output = run_pca("analytic/binary", ["--grm", binary_source, "--pca", 3], threads)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Reading the number of SNPs for the GRM" not in log

        output = run_pca("analytic/gzip", ["--grm-gz", gzip_source, "--pca", 3], threads)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert f"Reading the GRM from [{gzip_source}.grm.gz]." in log

        output = run_pca("analytic/binary-no-counts", ["--grm", no_counts_source, "--pca", 3], threads)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Reading the number of SNPs for the GRM" not in log

        run_pca("cap/requested_5", ["--grm", binary_source, "--pca", 5], threads, requested=5)
        run_pca("cap/requested_1", ["--grm", binary_source, "--pca", 1], threads, requested=1)
        run_pca("cap/default", ["--grm", binary_source, "--pca"], threads, requested=20)

        make_output = run_pca(
            "precedence/make",
            ["--grm", binary_source, "--pca", 3, "--make-grm"],
            threads,
        )
        for suffix in (".grm.bin", ".grm.N.bin", ".grm.gz", ".grm.id"):
            assert not path_with(make_output, suffix).exists(), (
                f"--make-grm did not yield to --pca: {make_output}{suffix}"
            )
        align_output = run_pca(
            "precedence/align",
            ["--grm", binary_source, "--pca", 3, "--grm-align"],
            threads,
        )
        assert not path_with(align_output, ".aligned.grm.bin").exists()
        assert not list((work / "precedence" / "align" / f"threads_{threads}").rglob("*.aligned.grm.*"))
        bk_output = run_pca(
            "precedence/make-bk",
            ["--grm", binary_source, "--pca", 3, "--make-bK", 0.05],
            threads,
        )
        assert not path_with(bk_output, ".grm.bin").exists()
        assert not path_with(bk_output, ".grm.N.bin").exists()

        cutoff_output = run_fresh(
            "fallback/cutoff",
            "pca",
            ["--grm", binary_source, "--pca", 3, "--grm-cutoff", 1.0],
            threads,
            "Eigenvalues of 3 individuals",
        )
        assert_analytic(cutoff_output, 3)
        cutoff_log = cutoff_output.with_suffix(".log").read_text(encoding="utf-8")
        assert "Pruning the GRM with a cutoff of 1 ..." in cutoff_log

    keep = work / "input" / "keep.txt"
    keep.write_text("F1\tI2\nF1\tI1\n", encoding="utf-8")
    kept_ids = [ids[1], ids[2]]
    for threads in (1, 4):
        output = run_fresh(
            "fallback/keep",
            "pca",
            ["--grm", binary_source, "--pca", 3, "--keep", keep],
            threads,
            "Eigenvalues of 2 individuals",
        )
        assert output.with_suffix(".eigenval").read_bytes() == b"2\n0.5\n"
        rows = read_table(output.with_suffix(".eigenvec"))
        assert [tuple(row[:2]) for row in rows] == kept_ids
        assert [abs(float(value)) for value in rows[0][2:]] == [1.0, 0.0]
        assert [abs(float(value)) for value in rows[1][2:]] == [0.0, 1.0]
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert f"2 individuals are kept from [{keep}]." in log

    merge_list = work / "input" / "grms.txt"
    merge_list.write_text(f"{binary_source}\n{binary_source}\n", encoding="utf-8")
    for threads in (1, 4):
        output = run_fresh(
            "fallback/merge",
            "pca",
            ["--mgrm-bin", merge_list, "--pca", 3],
            threads,
            "Eigenvalues of 3 individuals",
        )
        assert_analytic(output, 3)
        log = output.with_suffix(".log").read_text(encoding="utf-8")
        assert "2 GRMs have been merged together." in log

    permuted_ids = [ids[2], ids[0], ids[1]]
    permutation = [2, 0, 1]
    permuted_matrix = [[matrix[row][column] for column in permutation] for row in permutation]
    permuted_source = work / "input" / "permuted"
    write_binary(permuted_source, permuted_ids, permuted_matrix, counts)

    def projection(output):
        rows = read_table(output.with_suffix(".eigenvec"))
        vectors = [[float(row[2 + column]) for row in rows] for column in range(2)]
        return {
            tuple(row[:2]): [
                sum(vectors[column][index] * vectors[column][other] for column in range(2))
                for other in range(len(rows))
            ]
            for index, row in enumerate(rows)
        }

    for threads in (1, 4):
        base = run_pca(
            "permuted/base",
            ["--grm", binary_source, "--pca", 2],
            threads,
            requested=2,
        )
        permuted = run_pca(
            "permuted/permuted",
            ["--grm", permuted_source, "--pca", 2],
            threads,
            requested=2,
            sample_ids=permuted_ids,
            values=permuted_matrix,
        )
        permuted_rows = read_table(permuted.with_suffix(".eigenvec"))
        assert [tuple(row[:2]) for row in permuted_rows] == permuted_ids
        base_projection = projection(base)
        permuted_projection = projection(permuted)
        for identity in ids:
            for other in ids:
                base_index = ids.index(other)
                permuted_index = permuted_ids.index(other)
                assert_close(
                    permuted_projection[identity][permuted_index],
                    base_projection[identity][base_index],
                    f"{permuted} subspace entry {identity} {other}",
                    abs_tol=5e-6,
                )

    errors = work / "errors"
    if errors.exists():
        shutil.rmtree(errors)

    def assert_no_eigen_artifacts(case):
        assert not (case / "out.eigenval").is_file()
        assert not (case / "out.eigenvec").is_file()

    def expect_pca_error(name, arguments, diagnostics, forbidden=()):
        case = errors / name
        expect_error(gcta, case, "pca", [*arguments, "--out", "out"])
        console = (case / "pca.console").read_text(encoding="utf-8")
        position = -1
        for diagnostic in diagnostics:
            assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"
            index = console.index(diagnostic)
            assert index > position, f"Diagnostic out of order {diagnostic!r}:\n{console}"
            position = index
        for diagnostic in forbidden:
            assert diagnostic not in console, f"Unexpected diagnostic {diagnostic!r}:\n{console}"
        assert_no_eigen_artifacts(case)
        return console

    duplicate = errors / "duplicate" / "source"
    write_binary(duplicate, [ids[0], ids[0], ids[2]], matrix, counts)
    expect_pca_error(
        "duplicate",
        ["--grm", duplicate, "--pca", 3],
        [
            f"Reading IDs of the GRM from [{duplicate}.grm.id].",
            f"3 IDs are read from [{duplicate}.grm.id].",
            'Duplicate individual ID found: "F2\tI1".',
        ],
        forbidden=["Reading the GRM from ["],
    )

    missing_matrix = errors / "missing-matrix" / "source"
    write_binary(missing_matrix, ids, matrix, counts)
    Path(f"{missing_matrix}.grm.bin").unlink()
    expect_pca_error(
        "missing-matrix",
        ["--grm", missing_matrix, "--pca", 3],
        [
            f"Reading IDs of the GRM from [{missing_matrix}.grm.id].",
            f"3 IDs are read from [{missing_matrix}.grm.id].",
            f"cannot open the file [{missing_matrix}.grm.bin] to read.",
        ],
        forbidden=["Reading the GRM from ["],
    )

    short_gzip = errors / "short-gzip" / "source"
    Path(f"{short_gzip}.grm.id").parent.mkdir(parents=True, exist_ok=True)
    Path(f"{short_gzip}.grm.id").write_text(
        "".join(f"{family}\t{individual}\n" for family, individual in ids),
        encoding="utf-8",
    )
    with gzip.open(f"{short_gzip}.grm.gz", "wt", encoding="utf-8") as stream:
        stream.write("1\t1\t10\t2.0\n2\t1\t11\t1.0\n2\t2\t20\t2.0\n")
    expect_pca_error(
        "short-gzip",
        ["--grm-gz", short_gzip, "--pca", 3],
        [
            f"Reading IDs of the GRM from [{short_gzip}.grm.id].",
            f"3 IDs are read from [{short_gzip}.grm.id].",
            f"Reading the GRM from [{short_gzip}.grm.gz].",
            f"there are 3 lines in the [{short_gzip}.grm.gz] file. The expected number of lines is 6.",
        ],
        forbidden=["Performing principal component analysis"],
    )

    missing_count = errors / "missing-count-column" / "source"
    Path(f"{missing_count}.grm.id").parent.mkdir(parents=True, exist_ok=True)
    Path(f"{missing_count}.grm.id").write_text(
        "".join(f"{family}\t{individual}\n" for family, individual in ids),
        encoding="utf-8",
    )
    with gzip.open(f"{missing_count}.grm.gz", "wt", encoding="utf-8") as stream:
        stream.write("1\t1\t10\t2.0\n2\t1\t2.0\n2\t2\t20\t2.0\n3\t1\t30\t0.0\n3\t2\t31\t0.0\n3\t3\t32\t1.0\n")
    expect_pca_error(
        "missing-count-column",
        ["--grm-gz", missing_count, "--pca", 3],
        [
            f"Reading the GRM from [{missing_count}.grm.gz].",
            f"failed to read [{missing_count}.grm.gz]. The format of the GRM file has been changed?",
            "Error occurs in line:",
            "2\t1\t2.0",
        ],
        forbidden=["Performing principal component analysis"],
    )

    open_vector = errors / "output-open-eigenvec"
    open_vector.mkdir(parents=True)
    (open_vector / "out.eigenvec").mkdir()
    expect_error(gcta, open_vector, "pca", ["--grm", binary_source, "--pca", 3, "--out", "out"])
    console = (open_vector / "pca.console").read_text(encoding="utf-8")
    assert "Eigenvalues of 3 individuals have been saved" in console
    assert "cannot open the file [out.eigenvec] to read." in console
    assert (open_vector / "out.eigenval").read_bytes() == expected_eigenvalues
    assert not (open_vector / "out.eigenvec").is_file()

    open_values = errors / "output-open-eigenval"
    open_values.mkdir(parents=True)
    (open_values / "out.eigenval").mkdir()
    expect_error(gcta, open_values, "pca", ["--grm", binary_source, "--pca", 3, "--out", "out"])
    console = (open_values / "pca.console").read_text(encoding="utf-8")
    assert "cannot open the file [out.eigenval] to read." in console
    assert not (open_values / "out.eigenvec").exists()


def main():
    parser = argparse.ArgumentParser(description="Behavioral tests for legacy terminal commands")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    scenario = args.scenario
    if scenario == "raw-files":
        scenario_raw_files(args.gcta, work)
    elif scenario == "hapmap-genet-dst":
        scenario_hapmap(args.gcta, work)
    elif scenario == "paa":
        scenario_paa(args.gcta, work)
    elif scenario == "ibc":
        scenario_ibc(args.gcta, work)
    elif scenario == "make-grm-formats":
        scenario_make_grm_formats(args.gcta, work)
    elif scenario == "make-grm-d-formats":
        scenario_special_grm(args.gcta, work, "d")
    elif scenario == "make-grm-xchr-formats":
        scenario_special_grm(args.gcta, work, "xchr")
    elif scenario == "make-grm-inbred-formats":
        scenario_inbred_grm(args.gcta, work)
    elif scenario == "recode":
        scenario_recode(args.gcta, work)
    elif scenario == "ld":
        scenario_ld(args.gcta, work)
    elif scenario == "ld-file":
        scenario_ld_file(args.gcta, work)
    elif scenario == "ld-score-multi":
        scenario_ld_multi(args.gcta, work)
    elif scenario == "ld-score-region":
        scenario_ld_region(args.gcta, work)
    elif scenario == "ld-max-rsq":
        scenario_ld_max(args.gcta, work)
    elif scenario == "blup-snp":
        scenario_blup(args.gcta, work)
    elif scenario == "cojo-select":
        scenario_cojo_select(args.gcta, work)
    elif scenario == "cojo-cond":
        scenario_cojo_cond(args.gcta, work)
    elif scenario == "cojo-sblup":
        scenario_cojo_sblup(args.gcta, work)
    elif scenario == "fastbat-set":
        scenario_fastbat_set(args.gcta, work)
    elif scenario == "fastbat-seg":
        scenario_fastbat_seg(args.gcta, work)
    elif scenario == "mbat-set":
        scenario_mbat_set(args.gcta, work)
    elif scenario == "gwas-adj-pc":
        scenario_gwas_adj_pc(args.gcta, work)
    elif scenario == "pc-loading":
        scenario_pc_loading(args.gcta, work)
    elif scenario == "project-loading":
        scenario_project_loading(args.gcta, work)
    elif scenario == "hereg-bivar":
        scenario_hereg_bivar(args.gcta, work)
    elif scenario == "reml-variants":
        scenario_reml_variants(args.gcta, work)
    elif scenario == "grm-manipulate":
        scenario_grm_manipulate(args.gcta, work)
    elif scenario == "grm-merge":
        scenario_grm_merge(args.gcta, work)
    elif scenario == "grm-conversion":
        scenario_grm_conversion(args.gcta, work)
    elif scenario == "grm-align":
        scenario_grm_align(args.gcta, work)
    elif scenario == "grm-pca":
        scenario_grm_pca(args.gcta, work)
    else:
        scenario_make_bk(args.gcta, work)
    print(f"Passed legacy terminal regression scenario: {scenario}")


if __name__ == "__main__":
    main()
