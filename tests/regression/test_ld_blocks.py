#!/usr/bin/env python3

import argparse
from pathlib import Path

from gcta_runner import assert_floats_close, read_table, run_gcta
from plink import synthetic_markers, write_plink
from test_legacy_commands import correlation

SCENARIOS = ("large_split", "dominance_split")
MARKER_COUNT = 10001
CHECK_INDICES = (0, 5000, 10000)


def check(gcta, work, threads):
    markers = synthetic_markers(sample_count=8, marker_count=MARKER_COUNT)
    prefix = Path(work) / "input" / "large"
    write_plink(prefix, markers)
    selected = Path(work) / "input" / "set.txt"
    selected.write_text("".join(f"rs{index}\n" for index in CHECK_INDICES), encoding="utf-8")
    file_list = Path(work) / "input" / "sets.txt"
    file_list.write_text(f"{selected}\n", encoding="utf-8")
    arguments = ["--bfile", prefix, "--ld-wind", 20000]
    single = run_gcta(gcta, work, "single", [*arguments, "--ld-score"], threads=threads, timeout=120)
    multi = run_gcta(
        gcta,
        work,
        "multi",
        [*arguments, "--ld-score-multi", file_list],
        threads=threads,
        timeout=120,
    )
    single_rows = [row for row in read_table(single.with_suffix(".score.ld")) if row]
    multi_rows = [row for row in read_table(multi.with_suffix(".multi_score.ld")) if row]
    assert len(single_rows) == len(multi_rows) == MARKER_COUNT + 1
    for index in CHECK_INDICES:
        frequency = sum(markers[index]) / (2.0 * len(markers[index]))
        other = [other for other in CHECK_INDICES if other != index]
        correlations = [correlation(markers[index], markers[other]) for other in other]
        rsq = [value * value for value in correlations]
        single_rsq = [
            correlation(markers[index], markers[other]) ** 2 for other in range(MARKER_COUNT) if other != index
        ]
        single_row = single_rows[index + 1]
        assert single_row[:3] == [f"rs{index}", "1", str(1000 + index)]
        assert_floats_close([float(single_row[3])], [min(frequency, 1.0 - frequency)], single)
        assert_floats_close(
            [float(single_row[4]), float(single_row[5]), float(single_row[6])],
            [sum(single_rsq) / len(single_rsq), float(len(single_rsq)), max(single_rsq)],
            single,
        )
        multi_row = multi_rows[index + 1]
        assert multi_row[:3] == single_row[:3]
        assert_floats_close([float(multi_row[3])], [min(frequency, 1.0 - frequency)], multi)
        assert_floats_close(
            [float(multi_row[4]), float(multi_row[5]), float(multi_row[6])],
            [sum(rsq) / len(rsq), float(len(rsq)), max(rsq)],
            multi,
        )
    return single, multi


def dominance_columns(markers, indices):
    columns = []
    for index in indices:
        marker = markers[index]
        mean = sum(marker) / len(marker)
        variance = mean * (1.0 - 0.5 * mean)
        scale = 0.0 if abs(variance) < 1e-50 else 1.0 / variance
        column = []
        for value in marker:
            if value is None:
                column.append(0.0)
                continue
            if value < 0.5:
                coded = 0.0
            elif value < 1.5:
                coded = mean
            else:
                coded = 2.0 * mean - 2.0
            column.append((coded - 0.5 * mean * mean) * scale)
        columns.append(column)
    return columns


def dominance_rsq(first, second):
    dot = sum(first_value * second_value for first_value, second_value in zip(first, second, strict=False))
    first_norm = sum(value * value for value in first)
    second_norm = sum(value * value for value in second)
    if first_norm < 1e-30 or second_norm < 1e-30:
        return 0.0
    return dot * dot / (first_norm * second_norm)


def check_dominance(gcta, work, threads):
    markers = synthetic_markers(sample_count=8, marker_count=MARKER_COUNT)
    prefix = Path(work) / "input" / "large"
    write_plink(prefix, markers)
    selected = Path(work) / "input" / "set.txt"
    selected.write_text("".join(f"rs{index}\n" for index in CHECK_INDICES), encoding="utf-8")
    file_list = Path(work) / "input" / "sets.txt"
    file_list.write_text(f"{selected}\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "dominance",
        ["--bfile", prefix, "--ld-wind", 20000, "--ld-score-multi", file_list, "--dominance"],
        threads=threads,
        timeout=120,
    )
    rows = [row for row in read_table(output.with_suffix(".d.multi_score.ld")) if row]
    assert len(rows) == MARKER_COUNT + 1
    columns = dominance_columns(markers, CHECK_INDICES)
    for position, index in enumerate(CHECK_INDICES):
        other_positions = [other for other in range(len(CHECK_INDICES)) if other != position]
        rsq = [dominance_rsq(columns[position], columns[other]) for other in other_positions]
        row = rows[index + 1]
        assert row[:3] == [f"rs{index}", "1", str(1000 + index)]
        assert_floats_close(
            [float(row[4]), float(row[5]), float(row[6])],
            [sum(rsq) / len(rsq), float(len(rsq)), max(rsq)],
            output,
        )
    return output


def main():
    parser = argparse.ArgumentParser(description="GCTA large-block LD regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    if args.scenario == "dominance_split":
        single = check_dominance(args.gcta, Path(args.work) / "single", 1)
        multi = check_dominance(args.gcta, Path(args.work) / "multi", 4)
        assert (
            single.with_suffix(".d.multi_score.ld").read_bytes() == multi.with_suffix(".d.multi_score.ld").read_bytes()
        )
    else:
        single = check(args.gcta, Path(args.work) / "single", 1)
        multi = check(args.gcta, Path(args.work) / "multi", 4)
        assert single[0].with_suffix(".score.ld").read_bytes() == multi[0].with_suffix(".score.ld").read_bytes()
        assert (
            single[1].with_suffix(".multi_score.ld").read_bytes()
            == multi[1].with_suffix(".multi_score.ld").read_bytes()
        )
    print(f"Passed large-block LD regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
