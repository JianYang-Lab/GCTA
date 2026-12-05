#!/usr/bin/env python3

"""Genotype filtering against the typed `data freq` and `grm build` commands.

The retired raw `--freq`/`--make-grm` triggers are gone from the binary; the
typed commands keep every shared filter (MAF bounds, chromosome, autosome
count, --remove/--exclude). The original GRM runs were the bare `--make-grm`
trigger — the v2 BLAS builder, not the `GRMConstructionWorkflow` — so every
GRM row goes through `grm build --part 1 1` and keeps its artifacts under the
`.part_1_1` stem. Two typed capability notes drive the GRM side:

- `grm build` takes a single `--chr` value, so a chromosome range is built as
  one v2 run per chromosome and joined with the exact count-weighted merge
  (per-pair marker sums and counts are additive over disjoint marker sets of
  the same samples).
- `--autosome-num` selects the v2 BLAS builder, which requires --part,
  --sparse-cutoff or BGEN/PGEN input; `--part 1 1` keeps the dense binary
  artifacts.

Every frequency and GRM value is checked against the independent oracle.
"""

import argparse
import math
import os
import struct
from pathlib import Path

from gcta_runner import assert_floats_close, assert_grm_equal, read_floats, read_table, run_gcta
from plink import expected_grm, write_plink

MARKERS = [
    [0, 0, 0, 0, 2, 2, 2, 2],
    [0, 0, 0, 0, 0, 0, 2, 2],
    [0, 0, 0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 1, 1, 2, 2],
    [2, 2, 2, 2, 0, 0, 0, 0],
    [None, None, 0, 0, 0, 0, 1, 2],
    [0, 1, 2, 0, 1, 2, 0, 1],
    [0, 0, 0, 0, 0, 0, 0, 0],
]
CHROMOSOMES = [1, 1, 1, 2, 2, 3, 3, 1]
SCENARIOS = (
    "maf",
    "max_maf",
    "chr",
    "chr_range",
    "autosome",
    "autosome_num",
    "remove",
    "exclude",
    "combined",
)
REMOVED_SAMPLES = {0, 7}


def marker_frequency(marker):
    observed = [value for value in marker if value is not None]
    frequency = sum(observed) / (2.0 * len(observed))
    return frequency, min(frequency, 1.0 - frequency), 2 * len(observed)


def scenario_configuration(scenario, work_dir):
    arguments = []
    marker_indices = set(range(len(MARKERS)))
    sample_indices = list(range(len(MARKERS[0])))
    minimum_maf = 0.0
    maximum_maf = 0.5
    filter_maf = False
    if scenario == "maf":
        arguments = ["--maf", 0.2]
        minimum_maf = 0.2
        filter_maf = True
    elif scenario == "max_maf":
        arguments = ["--max-maf", 0.3]
        maximum_maf = 0.3
        filter_maf = True
    elif scenario == "chr":
        arguments = ["--chr", 2]
        marker_indices = {index for index in marker_indices if CHROMOSOMES[index] == 2}
    elif scenario == "chr_range":
        arguments = ["--chr", 1, 2]
        marker_indices = {index for index in marker_indices if CHROMOSOMES[index] in (1, 2)}
    elif scenario == "autosome":
        arguments = ["--autosome"]
        marker_indices = {index for index in marker_indices if CHROMOSOMES[index] <= 22}
    elif scenario == "autosome_num":
        arguments = ["--autosome-num", 23]
    elif scenario == "remove":
        remove = work_dir / "remove.txt"
        remove.write_text("".join(f"F1 I{index}\n" for index in sorted(REMOVED_SAMPLES)), encoding="utf-8")
        arguments = ["--remove", remove]
        sample_indices = [index for index in sample_indices if index not in REMOVED_SAMPLES]
    elif scenario == "exclude":
        exclude = work_dir / "exclude.txt"
        exclude.write_text("rs1\nrs5\n", encoding="utf-8")
        arguments = ["--exclude", exclude]
        marker_indices -= {1, 5}
    elif scenario == "combined":
        exclude = work_dir / "combined_exclude.txt"
        exclude.write_text("rs1\n", encoding="utf-8")
        remove = work_dir / "combined_remove.txt"
        remove.write_text("".join(f"F1 I{index}\n" for index in sorted(REMOVED_SAMPLES)), encoding="utf-8")
        arguments = ["--chr", 1, 2, "--exclude", exclude, "--remove", remove, "--maf", 0.2]
        marker_indices = {index for index in marker_indices if CHROMOSOMES[index] in (1, 2)}
        marker_indices -= {1}
        sample_indices = [index for index in sample_indices if index not in REMOVED_SAMPLES]
        minimum_maf = 0.2
        filter_maf = True

    markers = [[MARKERS[index][sample] for sample in sample_indices] for index in sorted(marker_indices)]
    if filter_maf:
        selected = [
            (index, marker)
            for index, marker in zip(sorted(marker_indices), markers, strict=False)
            if minimum_maf <= marker_frequency(marker)[1] <= maximum_maf
        ]
        marker_indices = {index for index, _ in selected}
        markers = [marker for _, marker in selected]
    return arguments, sorted(marker_indices), sample_indices, markers


def chr_values_in(arguments):
    """The chromosome list of a scenario's `--chr` spelling."""
    if "--chr" not in arguments:
        return []
    index = arguments.index("--chr")
    values = []
    for value in arguments[index + 1 :]:
        if isinstance(value, str) and value.startswith("--"):
            break
        values.append(int(value))
    return values


def join_grm_runs(parts, joined):
    """Exact count-weighted join of per-chromosome GRMs: per-pair marker sums
    and counts are additive over disjoint marker sets of the same samples,
    so the joined values are (sum_c count_c * value_c) / sum_c count_c."""
    for suffix in ("grm.id", "grm.N.bin", "grm.bin"):
        part_paths = [Path(f"{part}.{suffix}") for part in parts]
        if suffix == "grm.id":
            for path in part_paths[1:]:
                assert path.read_bytes() == part_paths[0].read_bytes(), "Sample IDs differ between chromosomes"
            Path(f"{joined}.{suffix}").write_bytes(part_paths[0].read_bytes())
            continue
        if suffix == "grm.N.bin":
            merged = [sum(pair) for pair in zip(*(read_floats(path) for path in part_paths), strict=False)]
        else:
            counts = [read_floats(Path(f"{part}.grm.N.bin")) for part in parts]
            values = [read_floats(path) for path in part_paths]
            merged = []
            for pair_values, pair_counts in zip(zip(*values, strict=False), zip(*counts, strict=False), strict=False):
                total = sum(pair_counts)
                contribution = sum(count * value for count, value in zip(pair_counts, pair_values, strict=False))
                merged.append(contribution / total if total else 0.0)
        with Path(f"{joined}.{suffix}").open("wb") as stream:
            stream.write(struct.pack(f"<{len(merged)}f", *merged))


def build_grm(gcta, work_dir, prefix, arguments, threads):
    """The scenario GRM as one typed prefix.

    The original runs were bare `--make-grm` — the v2 BLAS builder — so the
    row goes through `grm build --part 1 1`. A single `--chr` value is native
    to the typed command; a chromosome range is built as one v2 run per
    chromosome because `grm build` rejects multiple values, then joined."""
    values = chr_values_in(arguments)
    if len(values) < 2:
        output = run_gcta(
            gcta, work_dir, "grm", ["grm", "build", "--bfile", prefix, *arguments, "--part", "1", "1"], threads=threads
        )
        return Path(f"{output}.part_1_1")
    index = arguments.index("--chr")
    parts = []
    for value in values:
        scoped = [*arguments[:index], "--chr", value, *arguments[index + 1 + len(values) :]]
        part = run_gcta(
            gcta,
            work_dir,
            f"grm_chr_{value}",
            ["grm", "build", "--bfile", prefix, *scoped, "--part", "1", "1"],
            threads=threads,
        )
        parts.append(Path(f"{part}.part_1_1"))
    joined = Path(work_dir) / "joined"
    join_grm_runs(parts, joined)
    return joined


def check_frequency(path, marker_indices, sample_indices):
    rows = read_table(path)
    assert rows[0] == ["CHR", "SNP", "POS", "A1", "A2", "AF", "NCHROBS"]
    assert len(rows) == len(marker_indices) + 1
    for fields, index in zip(rows[1:], marker_indices, strict=False):
        marker = [MARKERS[index][sample] for sample in sample_indices]
        frequency, _, chromosome_count = marker_frequency(marker)
        assert fields[:5] == [str(CHROMOSOMES[index]), f"rs{index}", str(1000 + index), "A", "G"]
        assert math.isclose(float(fields[5]), frequency, rel_tol=0.0, abs_tol=1e-6)
        assert fields[6] == str(chromosome_count)


def check_scenario(gcta, work_dir, scenario, threads):
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = Path(work_dir.parent) / "input" / "filters"
    arguments, marker_indices, sample_indices, markers = scenario_configuration(scenario, work_dir)
    frequency = run_gcta(
        gcta,
        work_dir,
        "frequency",
        ["data", "freq", "--bfile", prefix, *arguments],
        threads=threads,
    )
    check_frequency(frequency.with_suffix(".frq"), marker_indices, sample_indices)

    grm = build_grm(gcta, work_dir, prefix, arguments, threads)
    expected_values, expected_counts = expected_grm(
        [
            marker
            for index, marker in zip(marker_indices, markers, strict=False)
            if CHROMOSOMES[index] <= (23 if scenario == "autosome_num" else 22)
        ],
        0,
    )
    assert_floats_close(read_floats(f"{grm}.grm.bin"), expected_values, f"{grm}.grm.bin")
    assert read_floats(f"{grm}.grm.N.bin") == expected_counts
    expected_ids = "".join(f"F1\tI{index}\n" for index in sample_indices)
    assert Path(f"{grm}.grm.id").read_text(encoding="utf-8") == expected_ids
    return frequency.with_suffix(".frq"), grm


def main():
    parser = argparse.ArgumentParser(description="GCTA genotype filtering regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the filtering oracles are typed-only",
    )
    args = parser.parse_args()
    global CHROMOSOMES
    if args.scenario in ("autosome", "autosome_num"):
        CHROMOSOMES = CHROMOSOMES.copy()
        CHROMOSOMES[6] = 23
    work = Path(args.work)
    write_plink(work / "input" / "filters", MARKERS, CHROMOSOMES)
    fam = work / "input" / "filters.fam"
    fam.write_text(
        "".join(
            f"{fields[0]} {fields[1]} 0 0 2 -9\n"
            for fields in (line.split() for line in fam.read_text(encoding="utf-8").splitlines())
        ),
        encoding="utf-8",
    )

    single_frequency, single_grm = check_scenario(args.gcta, work / "single", args.scenario, 1)
    multi_frequency, multi_grm = check_scenario(args.gcta, work / "multi", args.scenario, 4)
    assert single_frequency.read_bytes() == multi_frequency.read_bytes()
    assert_grm_equal(single_grm, multi_grm)
    print(f"Passed genotype filtering scenario: {args.scenario}")


if __name__ == "__main__":
    main()
