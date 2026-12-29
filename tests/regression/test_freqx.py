#!/usr/bin/env python3

"""X-chromosome frequency regression through the typed data actions.

`data freq-x`, `data freq` and `data sum-geno-x` carry the X-chromosome
products; every row is checked against independent per-marker formulas at 1
and 4 threads. `sum-geno-x` stays PLINK-only, so the BGEN spelling is a typed
usage rejection, and the autosome-only `no_x` row keeps its runtime failure.
The MAF filter of `data sum-geno-x` sizes its table through the same male mask,
so its kept SNPs are checked against the formulas over a 100-sample layout.
Inclusive MAF boundaries are also checked against `data freq-x` on a fixture
with monomorphic markers and exact positive threshold frequencies.
"""

import argparse
import math
import os
import random
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

MARKERS = [
    [0, 1, 2, 0, 1, 2],
    [0, 0, 1, 1, 2, 2],
    [2, 2, 2, 0, 1, 0],
    [None, 1, None, 0, 2, 1],
]
SEXES = [1, 2, 1, 2, 0, 1]

FREQ_X_HEADER = ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
SUM_HEADER = ["CHR", "SNP", "POS", "A1", "A2", "AAm", "ABm", "BBm", "Mm", "AAf", "ABf", "BBf", "Mf"]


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


def write_x_plink(work_dir, name, markers, sexes):
    prefix = Path(work_dir) / "input" / name
    write_plink(prefix, markers, chromosomes=[23] * len(markers))
    lines = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
    prefix.with_suffix(".fam").write_text(
        "".join(
            f"{line.split()[0]}\t{line.split()[1]}\t0\t0\t{sex}\t-9\n" for line, sex in zip(lines, sexes, strict=False)
        ),
        encoding="utf-8",
    )
    return prefix


def make_fixture(work_dir):
    return write_x_plink(work_dir, "x", MARKERS, SEXES)


def expected_rows(include_unknown=False, minimum_maf=0.0, maximum_maf=0.5):
    expected = []
    for index, marker in enumerate(MARKERS):
        valid_n = 0
        male_valid_n = 0
        dosage = 0.0
        male_hom_alt_n = 0
        male_het_n = 0
        for value, sex in zip(marker, SEXES, strict=False):
            if value is None or (sex == 0 and not include_unknown):
                continue
            valid_n += 1
            dosage += value
            if sex == 1:
                male_valid_n += 1
                if value == 2:
                    male_hom_alt_n += 1
                elif value == 1:
                    male_het_n += 1
        valid_alleles = 2 * valid_n - male_valid_n
        frequency = (dosage - male_hom_alt_n - 0.5 * male_het_n) / valid_alleles
        maf = min(frequency, 1.0 - frequency)
        if minimum_maf <= maf <= maximum_maf:
            expected.append((index, frequency, valid_alleles))
    return expected


def check_output(
    gcta,
    work_dir,
    threads,
    action="freq-x",
    filter_arguments=(),
    include_unknown=False,
    minimum_maf=0.0,
    maximum_maf=0.5,
):
    prefix = make_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "freq",
        ["data", action, "--bfile", prefix, *filter_arguments],
        threads=threads,
    )
    rows = read_table(output.with_suffix(".frq"))
    assert rows[0] == FREQ_X_HEADER
    expected = expected_rows(include_unknown, minimum_maf, maximum_maf)
    assert len(rows) == len(expected) + 1
    for fields, (index, frequency, valid_alleles) in zip(rows[1:], expected, strict=False):
        assert fields[:5] == ["23", f"rs{index}", str(1000 + index), "A", "G"]
        assert math.isclose(float(fields[5]), frequency, rel_tol=1e-6, abs_tol=1e-6)
        assert fields[6] == str(valid_alleles)
    return output.with_suffix(".frq")


def expected_sum_counts(markers, sexes):
    expected = []
    for marker in markers:
        counts = []
        for sex in (1, 2):
            values = [value for value, sample_sex in zip(marker, sexes, strict=False) if sample_sex == sex]
            counts.extend(
                [
                    values.count(2),
                    values.count(1),
                    values.count(0),
                    values.count(None),
                ]
            )
        expected.append(counts)
    return expected


def assert_sum_rows(rows, markers, sexes, label, indices=None):
    assert rows[0] == SUM_HEADER
    if indices is None:
        indices = range(len(markers))
    expected = expected_sum_counts(markers, sexes)
    assert len(rows) == len(expected) + 1, f"{label}: got {len(rows) - 1} markers, expected {len(expected)}"
    male_total = sum(1 for sex in sexes if sex == 1)
    female_total = sum(1 for sex in sexes if sex == 2)
    for fields, index, expected_counts in zip(rows[1:], indices, expected, strict=False):
        assert fields[:5] == ["23", f"rs{index}", str(1000 + index), "A", "G"]
        observed = [int(value) for value in fields[5:]]
        assert all(count >= 0 for count in observed[4:]), f"{label} rs{index}: negative female counts {observed[4:]}"
        assert observed == expected_counts, f"{label} rs{index}: got {observed}, expected {expected_counts}"
        assert sum(observed[:4]) == male_total, (
            f"{label} rs{index}: male counts {observed[:4]} sum to {male_total} mismatch"
        )
        assert sum(observed[4:]) == female_total, (
            f"{label} rs{index}: female counts {observed[4:]} sum to {female_total} mismatch"
        )


def check_sum_output(gcta, work_dir, threads):
    prefix = make_fixture(work_dir)
    output = run_gcta(
        gcta,
        work_dir,
        "sum",
        ["data", "sum-geno-x", "--bfile", prefix],
        threads=threads,
    )
    assert_sum_rows(read_table(output.with_suffix(".sum")), MARKERS, SEXES, f"sum threads={threads}")
    return output.with_suffix(".sum")


def check_sum_empty(gcta, work_dir, threads):
    prefix = make_fixture(work_dir)
    freq = run_gcta(
        gcta,
        work_dir / "runs",
        f"freq_empty_t{threads}",
        ["data", "freq-x", "--bfile", prefix, "--max-maf", 0.1],
        threads=threads,
    )
    typed = run_gcta(
        gcta,
        work_dir / "runs",
        f"sum_empty_typed_t{threads}",
        ["data", "sum-geno-x", "--bfile", prefix, "--max-maf", 0.1],
        threads=threads,
    )
    raw = run_gcta(
        gcta,
        work_dir / "runs",
        f"sum_empty_raw_t{threads}",
        ["--bfile", prefix, "--max-maf", 0.1, "--sum-geno-x"],
        threads=threads,
    )
    assert read_table(freq.with_suffix(".frq")) == [FREQ_X_HEADER]
    assert read_table(typed.with_suffix(".sum")) == [SUM_HEADER]
    assert read_table(raw.with_suffix(".sum")) == [SUM_HEADER]
    assert typed.with_suffix(".sum").read_bytes() == raw.with_suffix(".sum").read_bytes()
    assert "Saved 0 SNPs." in Path(f"{typed}.log").read_text(encoding="utf-8")
    return typed.with_suffix(".sum").read_bytes()


def build_sexes(kept_count, num_unknown):
    # Runs of three mix males and females inside 32-sample genotype words.
    sexes = [1 if (index // 3) % 2 == 0 else 2 for index in range(kept_count)]
    for offset in range(num_unknown):
        sexes.insert((offset * (kept_count + 1)) // max(num_unknown, 1), 0)
    return sexes


def make_sum_markers(sexes, marker_count, with_missing, seed):
    rng = random.Random(seed)
    markers = []
    for marker_index in range(marker_count):
        row = []
        for sample_index, sex in enumerate(sexes):
            if not with_missing:
                value = (sample_index * 5 + marker_index * 7) % 3
            elif marker_index == 0 and sex == 1:
                value = None
            elif marker_index == 1 and sex == 2:
                value = 2
            elif rng.random() < 0.25:
                value = None
            else:
                value = rng.choice((0, 1, 2))
            row.append(value)
        markers.append(row)
    return markers


def check_sum_layout(gcta, work_dir, label, kept_count, num_unknown, seed):
    sexes = build_sexes(kept_count, num_unknown)
    assert sum(1 for sex in sexes if sex in (1, 2)) == kept_count
    for with_missing in (True, False):
        variant = "missing" if with_missing else "complete"
        case_dir = Path(work_dir) / f"{label}_{variant}"
        markers = make_sum_markers(sexes, 16, with_missing, seed)
        prefix = write_x_plink(case_dir, "x", markers, sexes)

        # Interleave thread counts and repeat runs so heap and thread state vary.
        baseline_bytes = None
        for run_index, threads in enumerate((4, 1, 4, 1)):
            output = run_gcta(
                gcta,
                case_dir / "runs",
                f"{variant}_{run_index}_t{threads}",
                ["data", "sum-geno-x", "--bfile", prefix],
                threads=threads,
            )
            sum_path = output.with_suffix(".sum")
            raw = sum_path.read_bytes()
            assert_sum_rows(read_table(sum_path), markers, sexes, f"{label}/{variant} run {run_index} t{threads}")
            if baseline_bytes is None:
                baseline_bytes = raw
            else:
                assert raw == baseline_bytes, (
                    f"{label}/{variant}: output changed on run {run_index} (threads={threads})"
                )

        # Summing by sex is invariant to the order samples appear in the input.
        permutation = list(range(len(sexes)))
        random.Random(seed + 1).shuffle(permutation)
        permuted_markers = [[row[index] for index in permutation] for row in markers]
        permuted_sexes = [sexes[index] for index in permutation]
        permuted_prefix = write_x_plink(case_dir / "permuted", "x", permuted_markers, permuted_sexes)
        permuted_output = run_gcta(
            gcta,
            case_dir / "permuted_runs",
            f"{variant}_permuted",
            ["data", "sum-geno-x", "--bfile", permuted_prefix],
            threads=4,
        )
        permuted_sum = permuted_output.with_suffix(".sum")
        assert permuted_sum.read_bytes() == baseline_bytes, f"{label}/{variant}: sample permutation changed .sum"
        assert_sum_rows(read_table(permuted_sum), permuted_markers, permuted_sexes, f"{label}/{variant} permuted")


# The MAF filter of sum-geno-x sizes its table through Geno::freq64_x, which
# expands the 64-sample male bitmap over 32-sample genotype words: 100 samples
# take four genotype words from two mask words, and the males of the second
# genotype word are the ones a mis-strided expansion mislabels. Males carry one
# allele and females two, so 50 + 100 = 150 alleles fix every frequency.
MAF_FILTER_SEXES = [1] * 50 + [2] * 50
MAF_FILTER_THRESHOLD = 0.3


def make_maf_filter_marker(male_carriers, female_alleles, male_missing=(), female_missing=(), male_hets=()):
    """One X-chromosome marker over MAF_FILTER_SEXES.

    Male carriers are homozygous A1 at the given male positions, male_hets are
    heterozygous male calls. Female A1 alleles are spread over homozygous
    carriers from the tenth female on, plus one heterozygous carrier for an odd
    count, so the allele count follows from the counts alone.
    """
    row = []
    for index, sex in enumerate(MAF_FILTER_SEXES):
        if index in male_missing or index in female_missing:
            row.append(None)
        elif sex == 1:
            row.append(2 if index in male_carriers else (1 if index in male_hets else 0))
        else:
            position = index - 60
            if 0 <= position < female_alleles // 2:
                row.append(2)
            elif position == female_alleles // 2 and female_alleles % 2:
                row.append(1)
            else:
                row.append(0)
    return row


def x_frequency(marker, sexes=MAF_FILTER_SEXES):
    """Independent X-chromosome A1 frequency: a male counts one allele."""
    dosage = 0.0
    valid_n = male_valid_n = male_hom_alt_n = male_het_n = 0
    for value, sex in zip(marker, sexes, strict=False):
        if value is None:
            continue
        valid_n += 1
        dosage += value
        if sex == 1:
            male_valid_n += 1
            male_hom_alt_n += int(value == 2)
            male_het_n += int(value == 1)
    valid_alleles = 2 * valid_n - male_valid_n
    return (dosage - male_hom_alt_n - 0.5 * male_het_n) / valid_alleles


def check_sum_geno_x_maf_filter(gcta, work_dir, threads):
    # The carriers sit in both mask words. The first two markers are below the
    # threshold (0 and 40/150); the next four are above it (50/150, 70/150, the
    # 100/150 of the high-frequency side and 50/135 with missing calls). The
    # last one has 39/150 when its eighteen heterozygous males count half an
    # allele each, as freq-x counts them, and 48/150 when they count one.
    markers = [
        make_maf_filter_marker((), 0),
        make_maf_filter_marker(set(range(32, 50)) | {0, 1}, 20),
        make_maf_filter_marker(set(range(25)), 25),
        make_maf_filter_marker(set(range(35)), 35),
        make_maf_filter_marker(set(range(14, 49)), 65),
        make_maf_filter_marker(set(range(25)), 25, set(range(25, 30)), set(range(95, 100))),
        make_maf_filter_marker(set(range(10)), 20, male_hets=set(range(32, 50))),
    ]
    kept = [
        index
        for index, marker in enumerate(markers)
        if MAF_FILTER_THRESHOLD <= min(x_frequency(marker), 1.0 - x_frequency(marker)) <= 0.5
    ]
    assert kept == [2, 3, 4, 5], kept
    prefix = write_x_plink(work_dir, "x", markers, MAF_FILTER_SEXES)
    output = run_gcta(
        gcta,
        work_dir / "runs",
        f"sum_geno_x_t{threads}",
        ["data", "sum-geno-x", "--bfile", prefix, "--maf", MAF_FILTER_THRESHOLD],
        threads=threads,
    )
    rows = read_table(output.with_suffix(".sum"))
    assert [fields[1] for fields in rows[1:]] == [f"rs{index}" for index in kept], (
        f"threads={threads}: kept {[fields[1] for fields in rows[1:]]}"
    )
    assert_sum_rows(
        rows, [markers[index] for index in kept], MAF_FILTER_SEXES, f"maf filter threads={threads}", indices=kept
    )
    return output.with_suffix(".sum").read_bytes()


# MAF 0 markers in both allele directions exercise the inclusive lower bound,
# where filter_maf previously used strict > and dropped monomorphic markers.
# Exact 0.3 and 0.4 MAFs pin both inclusive bounds against the freq-x oracle.
MAF_BOUNDARY_MARKERS = [
    make_maf_filter_marker((), 0),
    [2] * len(MAF_FILTER_SEXES),
    make_maf_filter_marker(set(range(10)), 20),
    make_maf_filter_marker(set(range(25)), 20),
    make_maf_filter_marker(set(range(25)), 25),
    make_maf_filter_marker(set(range(30)), 30),
    make_maf_filter_marker(set(range(35)), 35),
]
MAF_BOUNDARY_CASES = (
    ("maf_zero", ("--maf", 0), 0.0, 0.5),
    ("maf_zero_max", ("--maf", 0, "--max-maf", 0.4), 0.0, 0.4),
    ("maf_exact", ("--maf", 0.3), 0.3, 0.5),
    ("max_maf_exact", ("--max-maf", 0.3), 0.0, 0.3),
)


def check_sum_geno_x_maf_boundaries(gcta, work_dir, threads):
    frequencies = [x_frequency(marker) for marker in MAF_BOUNDARY_MARKERS]
    mafs = [min(frequency, 1.0 - frequency) for frequency in frequencies]
    assert mafs == [0.0, 0.0, 0.2, 0.3, 1.0 / 3.0, 0.4, 7.0 / 15.0], mafs
    prefix = write_x_plink(work_dir, "x", MAF_BOUNDARY_MARKERS, MAF_FILTER_SEXES)
    outputs = []
    for name, filter_arguments, minimum_maf, maximum_maf in MAF_BOUNDARY_CASES:
        kept = [index for index, maf in enumerate(mafs) if minimum_maf <= maf <= maximum_maf]
        freq_output = run_gcta(
            gcta,
            work_dir / "runs",
            f"freq_{name}_t{threads}",
            ["data", "freq-x", "--bfile", prefix, *filter_arguments],
            threads=threads,
        )
        sum_output = run_gcta(
            gcta,
            work_dir / "runs",
            f"sum_{name}_t{threads}",
            ["data", "sum-geno-x", "--bfile", prefix, *filter_arguments],
            threads=threads,
        )
        freq_rows = read_table(freq_output.with_suffix(".frq"))
        assert freq_rows[0] == FREQ_X_HEADER
        sum_path = sum_output.with_suffix(".sum")
        sum_rows = read_table(sum_path)
        expected_snps = [f"rs{index}" for index in kept]
        freq_snps = [fields[1] for fields in freq_rows[1:]]
        sum_snps = [fields[1] for fields in sum_rows[1:]]
        assert freq_snps == expected_snps, f"{name} threads={threads}: freq-x kept {freq_snps}"
        assert sum_snps == expected_snps, f"{name} threads={threads}: sum-geno-x kept {sum_snps}"
        assert_sum_rows(
            sum_rows,
            [MAF_BOUNDARY_MARKERS[index] for index in kept],
            MAF_FILTER_SEXES,
            f"maf boundary {name} threads={threads}",
            indices=kept,
        )
        outputs.append(sum_path.read_bytes())
    return tuple(outputs)


def main():
    parser = argparse.ArgumentParser(description="GCTA X-chromosome frequency regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument(
        "--scenario",
        required=True,
        choices=("output", "maf", "max_maf", "frequency_max_maf", "sum_geno", "sum_geno_x_maf", "no_x"),
    )
    args = parser.parse_args()
    work = Path(args.work)

    configurations = {
        "output": {},
        "maf": {"filter_arguments": ("--maf", 0.4), "minimum_maf": 0.4},
        "max_maf": {"filter_arguments": ("--max-maf", 0.3), "maximum_maf": 0.3},
        "frequency_max_maf": {
            "action": "freq",
            "filter_arguments": ("--max-maf", 0.45),
            "include_unknown": True,
            "maximum_maf": 0.45,
        },
    }
    if args.scenario == "sum_geno":
        # sum-geno-x keeps its PLINK-only input: the BGEN spelling is a
        # typed usage rejection (the reference's BGEN product is wrong).
        bgen_prefix = work / "input" / "sum_bgen"
        write_bgen(bgen_prefix, MARKERS)
        expect_rejection(
            args.gcta,
            work / "rejections",
            "sum_geno_x_bgen_rejected",
            [
                "data",
                "sum-geno-x",
                "--bgen",
                bgen_prefix.with_suffix(".bgen"),
                "--sample",
                bgen_prefix.with_suffix(".sample"),
                "--out",
                "sum_geno_x_bgen_rejected",
            ],
        )
        single = check_sum_output(args.gcta, work / "single", 1)
        multi = check_sum_output(args.gcta, work / "multi", 4)
        assert single.read_bytes() == multi.read_bytes()
        empty_single = check_sum_empty(args.gcta, work / "empty_single", 1)
        empty_multi = check_sum_empty(args.gcta, work / "empty_multi", 4)
        assert empty_single == empty_multi, "empty sum-geno-x output changed with the thread count"
        # Kept sample counts of 33 and 64 exercise the two-word boundary where
        # the 64-bit male bitmap is narrower than the 32-sample genotype words;
        # 130 exercises multiple full words plus partial-word tails.
        for index, (kept_count, num_unknown) in enumerate(((33, 5), (64, 4), (130, 7))):
            check_sum_layout(args.gcta, work / "layouts", f"kept{kept_count}", kept_count, num_unknown, 1009 + index)
    elif args.scenario == "sum_geno_x_maf":
        single = check_sum_geno_x_maf_filter(args.gcta, work / "single", 1)
        multi = check_sum_geno_x_maf_filter(args.gcta, work / "multi", 4)
        assert single == multi, "sum-geno-x --maf changed the kept SNPs with the thread count"
        boundary_single = check_sum_geno_x_maf_boundaries(args.gcta, work / "boundary_single", 1)
        boundary_multi = check_sum_geno_x_maf_boundaries(args.gcta, work / "boundary_multi", 4)
        assert boundary_single == boundary_multi, "sum-geno-x boundary MAF output changed with the thread count"
    elif args.scenario != "no_x":
        single = check_output(args.gcta, work / "single", 1, **configurations[args.scenario])
        multi = check_output(args.gcta, work / "multi", 4, **configurations[args.scenario])
        assert single.read_bytes() == multi.read_bytes()
    else:
        prefix = Path(args.data).resolve() / "gcta_legacy" / "toy"
        expect_error(
            args.gcta,
            work,
            "no_x",
            ["data", "freq-x", "--bfile", prefix, "--out", work / "result"],
        )
    print(f"Passed X-chromosome frequency scenario: {args.scenario}")


if __name__ == "__main__":
    main()
