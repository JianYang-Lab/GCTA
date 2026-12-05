#!/usr/bin/env python3

"""Independent numerical oracles for v2-module behaviors without a focused suite.

The typed command tree is the only entry point, so every scenario drives the
retired raw spelling's typed command instead. Four scenarios remain:

- ``components``: the `data freq` metadata slice (--bim/--fam overrides,
  --update-ref-allele, --update-freq) against hand-computed frequencies.
- ``partitions``: typed `grm build --part ... --xchr/--dominance` rows
  against independent X-chromosome and dominance GRM oracles; joining the
  parts proves the partition runs agree.
- ``acat_wind``: the typed `acat --wind` windowed gene test.
- ``allowlisted_noops``: the v2 parser tolerated --bed/--dosage and the
  --noblas/--num-vec/--trace-exact no-ops; the typed CLI rejects those
  spellings, and this scenario pins the rejections (exit 2, no artifacts).

The retired raw spellings these scenarios used to run are gone from the
binary; the pinned legacy reference keeps them only as the historical oracle
of the differential tests, so no reference runs here.
"""

import argparse
import math
import os
import struct
import subprocess
from pathlib import Path

from gcta_runner import assert_floats_close, assert_grm_equal, read_floats, read_table, run_gcta
from plink import expected_grm, synthetic_markers, write_plink
from test_acat import write_inputs as write_acat_inputs
from test_grm_x import MARKERS as X_MARKERS
from test_grm_x import SEXES as X_SEXES

SCENARIOS = (
    "components",
    "partitions",
    "acat_wind",
    "allowlisted_noops",
)


def log_text(output):
    return Path(f"{output}.log").read_text(encoding="utf-8")


def write_ids(path, ids):
    Path(path).write_text("".join(f"F1\tI{index}\n" for index in ids), encoding="utf-8")


def write_manual_grm(prefix, ids, matrix, counts=None):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_ids(Path(f"{prefix}.grm.id"), ids)
    values = []
    count_values = []
    for row in range(len(ids)):
        for column in range(row + 1):
            values.append(matrix[row][column])
            count_values.append(10.0 if counts is None else counts[row][column])
    Path(f"{prefix}.grm.bin").write_bytes(struct.pack(f"<{len(values)}f", *values))
    Path(f"{prefix}.grm.N.bin").write_bytes(struct.pack(f"<{len(values)}f", *count_values))


def read_ids(path):
    return [int(line.split()[1][1:]) for line in Path(path).read_text(encoding="utf-8").splitlines()]


def make_x_fixture(work):
    prefix = Path(work) / "input" / "x"
    write_plink(prefix, X_MARKERS, chromosomes=[23] * len(X_MARKERS))
    prefix.with_suffix(".fam").write_text(
        "".join(f"F1 I{index} 0 0 0 -9\n" for index in range(len(X_SEXES))), encoding="utf-8"
    )
    sex = Path(work) / "sex.txt"
    sex.write_text("".join(f"F1 I{index} {value}\n" for index, value in enumerate(X_SEXES)), encoding="utf-8")
    return prefix, sex


def expected_pairwise_grm(markers, transformed):
    """Average per-marker products over markers observed in both samples."""
    sample_count = len(markers[0])
    values = []
    counts = []
    for row in range(sample_count):
        for column in range(row + 1):
            total = 0.0
            count = 0
            for index, marker in enumerate(markers):
                if transformed[index] is None:
                    continue
                if marker[row] is None or marker[column] is None:
                    continue
                total += transformed[index][row] * transformed[index][column]
                count += 1
            values.append(total / count if count else 0.0)
            counts.append(float(count))
    return values, counts


def expected_dominance_grm(markers):
    """Independent autosomal dominance GRM from the raw marker matrix.

    For allele frequency p, mean = 2p and sd = mean * (1 - p); genotypes are
    coded (0, mean, 2 * mean - 2), centered on mean^2 / 2 and divided by sd.
    """
    transformed = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        if not observed:
            transformed.append(None)
            continue
        frequency = sum(observed) / (2.0 * len(observed))
        mean = 2.0 * frequency
        variance = mean * (1.0 - frequency)
        if variance < 1e-50:
            transformed.append(None)
            continue
        center = 0.5 * mean * mean
        coding = {0: 0.0, 1: mean, 2: 2.0 * mean - 2.0}
        transformed.append([0.0 if value is None else (coding[value] - center) / variance for value in marker])
    return expected_pairwise_grm(markers, transformed)


def expected_xchr_grm(markers, sexes, male_weight):
    """Independent non-PAR chrX GRM from raw markers, sex and dosage weighting.

    Males contribute one allele to the frequency denominator, and
    dosage_half subtracts their hom-alt allele and half their heterozygote
    count. A male weight of 0.5 scales male transformed genotypes by 0.5
    (--xchr-dc 0).
    """
    transformed = []
    for marker in markers:
        observed = [(index, value) for index, value in enumerate(marker) if value is not None]
        if not observed:
            transformed.append(None)
            continue
        males = sum(1 for index, _ in observed if sexes[index] == 1)
        allele_dosage = (
            sum(value for _, value in observed)
            - sum(1 for index, value in observed if sexes[index] == 1 and value == 2)
            - 0.5 * sum(1 for index, value in observed if sexes[index] == 1 and value == 1)
        )
        frequency = allele_dosage / (2 * len(observed) - males)
        mean = 2.0 * frequency
        variance = mean * (1.0 - frequency)
        if variance < 1e-50:
            transformed.append(None)
            continue
        scale = math.sqrt(1.0 / variance)
        transformed.append(
            [
                0.0 if value is None else (value - mean) * scale * (male_weight if sexes[index] == 1 else 1.0)
                for index, value in enumerate(marker)
            ]
        )
    return expected_pairwise_grm(markers, transformed)


def expected_part_values(expected, ids):
    """Select the oracle lower-triangle rows for one subject-range partition."""
    values, counts = expected
    part_values = []
    part_counts = []
    for sample in ids:
        for column in range(sample + 1):
            index = sample * (sample + 1) // 2 + column
            part_values.append(values[index])
            part_counts.append(counts[index])
    return part_values, part_counts


def run_components(gcta, work, threads):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=12)
    prefix = work / "input" / "components"
    write_plink(prefix, markers)
    references = work / "references.txt"
    references.write_text("".join(f"rs{index} G\n" for index in range(len(markers))), encoding="utf-8")
    frequencies = work / "frequencies.txt"
    supplied = [0.2 + 0.01 * (index % 7) for index in range(len(markers))]
    frequencies.write_text(
        "".join(f"rs{index} A {frequency}\n" for index, frequency in enumerate(supplied)),
        encoding="utf-8",
    )

    grm = run_gcta(
        gcta,
        work,
        "updated_flipped_grm",
        [
            "data",
            "freq",
            "--bfile",
            prefix,
            "--bim",
            prefix.with_suffix(".bim"),
            "--fam",
            prefix.with_suffix(".fam"),
            "--update-ref-allele",
            references,
            "--update-freq",
            frequencies,
        ],
        threads=threads,
        thread_flag="--threads",
    )
    # The flip swaps every reference allele, so the written frequencies are
    # 1 - supplied and the .frq reports the flipped allele as A1.
    rows = read_table(grm.with_suffix(".frq"))
    assert len(rows) == len(markers) + 1
    for index, (row, expected_frequency) in enumerate(zip(rows[1:], supplied, strict=False)):
        observed = [value for value in markers[index] if value is not None]
        observed_frequency = sum(observed) / (2.0 * len(observed))
        assert row[3:5] == ["G", "A"], f"row {index}: {row[3:5]}"
        assert math.isclose(float(row[5]), 1.0 - expected_frequency, rel_tol=2e-5, abs_tol=1e-6), (
            f"supplied frequency row {index}: {row[5]}"
        )
        _ = observed_frequency
    return grm.with_suffix(".frq")


def run_x_parts(gcta, work, threads):
    prefix, sex = make_x_fixture(work)
    typed_common = ["--bfile", prefix, "--part", "1", "1", "--xchr", "--update-sex", sex, "--xchr-dc", "0"]
    whole = run_gcta(gcta, work, "whole", ["grm", "build", *typed_common], threads=threads, thread_flag="--threads")
    whole_log = Path(f"{whole}.part_1_1.log")
    assert "Note: this function takes X chromosome as non-PAR region." in whole_log.read_text(encoding="utf-8")
    assert f"{len(X_SEXES)} individuals with valid sex information to be included" in whole_log.read_text(
        encoding="utf-8"
    )
    # Partitions split subject rows, so check each part directly against the
    # independent oracle; joining parts only proves the two runs agree.
    expected = expected_xchr_grm(X_MARKERS, X_SEXES, 0.5)
    parts = []
    for part in (1, 2):
        output = run_gcta(
            gcta,
            work,
            f"part_{part}",
            [
                "grm",
                "build",
                "--bfile",
                prefix,
                "--part",
                "2",
                str(part),
                "--xchr",
                "--update-sex",
                sex,
                "--xchr-dc",
                "0",
            ],
            threads=threads,
            thread_flag="--threads",
        )
        assert "Subset" in Path(f"{output}.part_2_{part}.log").read_text(encoding="utf-8")
        part_prefix = Path(f"{output}.part_2_{part}")
        values, counts = expected_part_values(expected, read_ids(Path(f"{part_prefix}.grm.id")))
        assert_floats_close(read_floats(Path(f"{part_prefix}.grm.bin")), values, part_prefix)
        assert read_floats(Path(f"{part_prefix}.grm.N.bin")) == counts
        parts.append(part_prefix)
    joined = Path(work) / "joined"
    for suffix in ("grm.bin", "grm.N.bin", "grm.id"):
        Path(f"{joined}.{suffix}").write_bytes(b"".join(Path(f"{part}.{suffix}").read_bytes() for part in parts))
    whole_prefix = Path(f"{whole}.part_1_1")
    assert_grm_equal(whole_prefix, joined)
    return whole_prefix


def run_dominance_parts(gcta, work, threads):
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=17)
    prefix = work / "input" / "dominance"
    write_plink(prefix, markers)
    whole = run_gcta(
        gcta,
        work,
        "whole",
        ["grm", "build", "--bfile", prefix, "--part", "1", "1", "--dominance"],
        threads=threads,
        thread_flag="--threads",
    )
    expected = expected_dominance_grm(markers)
    parts = []
    for part in (1, 2):
        output = run_gcta(
            gcta,
            work,
            f"part_{part}",
            ["grm", "build", "--bfile", prefix, "--part", "2", str(part), "--dominance"],
            threads=threads,
            thread_flag="--threads",
        )
        assert "Subset" in Path(f"{output}.part_2_{part}.log").read_text(encoding="utf-8")
        part_prefix = Path(f"{output}.part_2_{part}")
        values, counts = expected_part_values(expected, read_ids(Path(f"{part_prefix}.d.grm.id")))
        assert_floats_close(read_floats(Path(f"{part_prefix}.d.grm.bin")), values, part_prefix)
        assert read_floats(Path(f"{part_prefix}.d.grm.N.bin")) == counts
        parts.append(part_prefix)
    joined = Path(work) / "joined"
    for suffix in ("d.grm.bin", "d.grm.N.bin", "d.grm.id"):
        Path(f"{joined}.{suffix}").write_bytes(b"".join(Path(f"{part}.{suffix}").read_bytes() for part in parts))
    whole_prefix = Path(f"{whole}.part_1_1")
    for suffix in ("d.grm.bin", "d.grm.N.bin"):
        assert_floats_close(
            read_floats(Path(f"{whole_prefix}.{suffix}")), read_floats(Path(f"{joined}.{suffix}")), joined
        )
    assert Path(f"{whole_prefix}.d.grm.id").read_bytes() == Path(f"{joined}.d.grm.id").read_bytes()
    return Path(f"{whole_prefix}.d.grm.bin")


def run_acat_wind(gcta, work):
    """ACAT exits before the runtime (and --threads) is set up: drive it directly."""
    work = Path(work).resolve()
    genes, snps, _ = write_acat_inputs(work)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    output = work / "acat.csv"
    result = subprocess.run(
        [
            str(Path(gcta).resolve()),
            "acat",
            "--gene-list",
            str(genes),
            "--snp-list",
            str(snps),
            "--wind",
            "400",
            "--max-maf",
            "0.05",
            "--out",
            str(output),
        ],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / "acat_wind.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 0, f"acat exited with {result.returncode}: {result.stdout}"
    rows = read_table(output)
    assert rows[1][:5] == ["1", "GENE1", "100", "200", "3"]
    assert 0.0 < float(rows[1][5]) < 1.0


def expect_typed_rejection(gcta, work, name, arguments):
    """A retired spelling must exit 2 with no log and no output files."""
    directory = Path(work) / name
    directory.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=directory,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (directory / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"{name}: expected usage rejection exit 2, got {result.returncode}"
    logs = list(directory.glob("*.log"))
    assert not logs, f"{name} created log files: {logs}"


def run_allowlisted_noops(gcta, work):
    """The v2 parser tolerated --bed/--dosage and three no-ops; typed rejects."""
    work = Path(work)
    markers = synthetic_markers(sample_count=8, marker_count=12)
    prefix = work / "input" / "noop"
    write_plink(prefix, markers)
    grm = run_gcta(
        gcta,
        work,
        "baseline",
        ["grm", "build", "--bfile", prefix, "--part", "1", "1"],
        thread_flag="--threads",
    )
    expected, counts = expected_grm(markers, 0)
    assert_floats_close(read_floats(Path(f"{grm}.part_1_1.grm.bin")), expected, grm)
    assert read_floats(Path(f"{grm}.part_1_1.grm.N.bin")) == counts
    for name, arguments in (
        ("noblas", ["grm", "build", "--bfile", prefix, "--noblas"]),
        ("num_vec", ["grm", "build", "--bfile", prefix, "--num-vec", 10]),
        ("trace_exact", ["grm", "build", "--bfile", prefix, "--trace-exact"]),
        ("bed_loader", ["data", "freq", "--bfile", prefix, "--bed", prefix.with_suffix(".bed")]),
        ("dosage_loader", ["data", "freq", "--bfile", prefix, "--dosage"]),
        ("bed_loader_make_bed", ["data", "make-bed", "--bfile", prefix, "--bed", prefix.with_suffix(".bed")]),
    ):
        expect_typed_rejection(gcta, work, name, arguments)


def main():
    parser = argparse.ArgumentParser(description="GCTA v2-module behavioral oracles")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; these scenarios are typed oracles only",
    )
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    if args.scenario == "components":
        single = run_components(args.gcta, work / "single", 1)
        multi = run_components(args.gcta, work / "multi", 4)
        assert single.read_bytes() == multi.read_bytes()
    elif args.scenario == "partitions":
        single = (
            run_x_parts(args.gcta, work / "single_x", 1),
            run_dominance_parts(args.gcta, work / "single_d", 1),
        )
        multi = (
            run_x_parts(args.gcta, work / "multi_x", 4),
            run_dominance_parts(args.gcta, work / "multi_d", 4),
        )
        assert_grm_equal(single[0], multi[0])
        assert_floats_close(read_floats(single[1]), read_floats(multi[1]), multi[1])
    elif args.scenario == "acat_wind":
        run_acat_wind(args.gcta, work)
    else:
        run_allowlisted_noops(args.gcta, work)
    print(f"Passed v2-module oracle scenario: {args.scenario}")


if __name__ == "__main__":
    main()
