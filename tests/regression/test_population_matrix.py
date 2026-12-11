#!/usr/bin/env python3

"""Population-analysis edge cases: multi-population Fst, PAA alleles, HapMap distances."""

import argparse
import math
from pathlib import Path

from gcta_runner import read_table, run_gcta
from legacy_fixtures import expected_paa, make_basic_fixture
from plink import write_plink
from test_errors import expect_error

SCENARIOS = ("fst_three_populations", "paa_allele_table", "distance_edges")
GROUPS = ["A", "A", "A", "A", "B", "B", "B", "B", "C", "C", "C", "C"]
MARKERS = [
    [0, 1, 2, 0, 2, 2, 0, 1, 0, 0, 1, 2],
    [2, 2, 0, 1, 2, 0, 1, 0, 2, 1, 0, 1],
    [0, 0, 0, 0, 2, 2, 2, 2, 0, 1, 2, 1],
    [None, 1, 2, None, 0, 2, 1, None, 1, 2, None, 0],
    [0, 2, 1, 0, 2, 1, 0, 2, 1, 0, 2, 1],
]


def expected_fst(population_frequencies, weights):
    count = len(population_frequencies)
    n_bar = sum(weights) / count
    n_bar_total = n_bar * count
    n_c = (n_bar_total - sum(weight * weight for weight in weights) / n_bar_total) / (count - 1.0)
    p_bar = (
        sum(frequency * weight for frequency, weight in zip(population_frequencies, weights, strict=False))
        / n_bar_total
    )
    s_sq = sum(
        weight * (frequency - p_bar) ** 2 for frequency, weight in zip(population_frequencies, weights, strict=False)
    ) / ((count - 1.0) * n_bar)
    h_bar = (
        sum(
            2.0 * frequency * (1.0 - frequency) * weight
            for frequency, weight in zip(population_frequencies, weights, strict=False)
        )
        / n_bar_total
    )
    d_buf = p_bar * (1.0 - p_bar) - (count - 1.0) * s_sq / count
    among = (n_bar / n_c) * (s_sq - (d_buf - 0.25 * h_bar) / (n_bar - 1.0))
    within = (n_bar / (n_bar - 1.0)) * (d_buf - (2 * n_bar - 1.0) * h_bar / (4 * n_bar))
    heterozygosity = 0.5 * h_bar
    return among / (among + within + heterozygosity)


def scenario_fst_three_populations(gcta, work):
    work = Path(work)
    prefix = work / "input" / "populations"
    write_plink(prefix, MARKERS)
    subpopu = work / "subpopu.txt"
    subpopu.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
        encoding="utf-8",
    )
    output = run_gcta(gcta, work, "fst", ["fst", "--sub-popu", subpopu, "--bfile", prefix])
    rows = read_table(f"{output}.fst")
    assert rows[0] == [
        "Chr",
        "SNP",
        "bp",
        "refA",
        "freq_A(n=4)",
        "freq_B(n=4)",
        "freq_C(n=4)",
        "Fst",
    ]
    assert len(rows) == len(MARKERS) + 1
    for marker_index, (fields, marker) in enumerate(zip(rows[1:], MARKERS, strict=False)):
        frequencies = [float(fields[column]) for column in (4, 5, 6)]
        if all(value is not None for value in marker):
            for group_index, group in enumerate(("A", "B", "C")):
                observed = [marker[index] for index in range(len(marker)) if GROUPS[index] == group]
                assert math.isclose(
                    frequencies[group_index],
                    sum(observed) / (2.0 * len(observed)),
                    rel_tol=2e-6,
                    abs_tol=2e-6,
                )
        expected = expected_fst(frequencies, [4.0, 4.0, 4.0])
        assert math.isclose(float(fields[7]), expected, rel_tol=2e-5, abs_tol=1e-6), (
            f"Fst mismatch for rs{marker_index}"
        )

    # Unknown and "." ancestral entries are skipped, and group labels must exist.
    missing_groups = work / "missing_groups.txt"
    missing_groups.write_text("F1 I0 Z\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "unknown_group",
        ["fst", "--sub-popu", missing_groups, "--bfile", prefix, "--out", work / "unknown_group"],
    )
    console = (work / "unknown_group.console").read_text(encoding="utf-8")
    assert "not enough" in console.lower() or "sub-population" in console.lower() or "population" in console.lower()


def scenario_paa_allele_table(gcta, work):
    work = Path(work)
    prefix, markers = make_basic_fixture(work)
    ancestral = ["A" if index % 2 else "G" for index in range(len(markers))]
    ancestral_file = work / "input" / "ancestral.txt"
    lines = [f"rs{index} {allele}" for index, allele in enumerate(ancestral)]
    lines.append("rsUnknown A")
    lines.append("rs0 .")
    lines.append(f"rs1 {ancestral[1]}")
    ancestral_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    output = run_gcta(gcta, work, "paa", ["paa", ancestral_file, "--bfile", prefix])
    rows = read_table(f"{output}.paa")
    expected = expected_paa(markers, ancestral)
    assert len(rows) == len(markers[0]) + 1
    for sample, (row, reference) in enumerate(zip(rows[1:], expected, strict=False)):
        assert row[:2] == ["F1", f"I{sample}"]
        for column, value in enumerate(reference):
            assert math.isclose(float(row[column + 2]), value, rel_tol=2e-6, abs_tol=2e-6)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    known = sum(
        1
        for line in lines
        if line.split()[0].startswith("rs") and line.split()[0][2:].isdigit() and line.split()[1] != "."
    )
    assert f"Ancestral alleles for {known} SNPs are included" in console

    # The typed paa validates the ancestral file at parse time: exit 2
    # without a log instead of the legacy runtime failure.
    expect_error(
        gcta,
        work,
        "missing_ancestral",
        ["paa", work / "absent.txt", "--bfile", prefix, "--out", work / "missing_ancestral"],
    )
    console = (work / "missing_ancestral.console").read_text(encoding="utf-8")
    assert "ancestral-file: File does not exist" in console


def scenario_distance_edges(gcta, work):
    work = Path(work)
    prefix, _ = make_basic_fixture(work)
    # Duplicated SNP IDs and unusual map separators exercise the BIM reader and splitFields.
    # rsChrom2 sits before the first map entry of its chromosome and
    # rsChrom2b beyond the last one.
    prefix.with_suffix(".bim").write_text(
        "1 rsDup 0 100 A G\n1 rsDup 0 200 C T\n1 rsMid 0 500 A C\n"
        "2 rsChrom2a 0 10 T G\n2 rsChrom2 0 25 T G\n2 rsChrom2b 0 120 T G\n",
        encoding="utf-8",
    )
    map_prefix = work / "input" / "map_"
    (work / "input").mkdir(exist_ok=True)
    Path(f"{map_prefix}1_CEU_b36.txt").write_text(
        "Position,Rate(cM/Mb);Map(cM)\n0;2,0\n100 4 0.1\n400\t6\t0.2\n",
        encoding="utf-8",
    )
    Path(f"{map_prefix}2_CEU_b36.txt").write_text(
        "Position Rate Map\n50 10 0\n100 20 0.5\n",
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "distance",
        ["hapmap-distance", map_prefix, "--bfile", prefix, "--autosome-num", "2"],
    )
    rows = read_table(f"{output}.genetdst")
    assert [row[:2] for row in rows] == [
        ["1", "rsDup"],
        ["1", "rsDup_2"],
        ["1", "rsMid"],
        ["2", "rsChrom2a"],
        ["2", "rsChrom2"],
        ["2", "rsChrom2b"],
    ]
    assert rows[0][4:] == ["A", "G"]
    # bp * cM/Mb over the intervals (100 bp at rate 4), the position
    # difference where a marker lies beyond the last entry, and the first
    # interval's rate before the first entry; all in cM.
    assert [float(row[2]) for row in rows] == [0.0, 4e-4, 3e-4, 0.0, 1.5e-4, 9.5e-05]

    missing_prefix = work / "input" / "partial_"
    Path(f"{missing_prefix}1_CEU_b36.txt").write_text("0 2 0\n100 3 0.1\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "missing_map",
        [
            "hapmap-distance",
            missing_prefix,
            "--bfile",
            prefix,
            "--autosome-num",
            "2",
            "--out",
            work / "missing_map",
        ],
    )
    console = (work / "missing_map.console").read_text(encoding="utf-8")
    assert f"cannot open the HAPMAP genetic map file {missing_prefix}2_CEU_b36.txt." in console


def main():
    parser = argparse.ArgumentParser(description="GCTA population matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {
        "fst_three_populations": scenario_fst_three_populations,
        "paa_allele_table": scenario_paa_allele_table,
        "distance_edges": scenario_distance_edges,
    }[args.scenario](args.gcta, work)
    print(f"Passed population matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
