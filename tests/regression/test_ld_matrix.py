#!/usr/bin/env python3

"""LD score/max/multi-score edge cases on the typed `ld` command tree.

The focused LD suites use compact single-block fixtures.  These scenarios
spread markers across many 10 Mb windows so the secondary (overlap) block
accumulation runs for mean LD score, multi-set LD score, maximum r2 and the
dominance-coded variants. The retired raw spellings run on the pinned legacy
reference binary when one is configured via --reference or
GCTA_LEGACY_REFERENCE and their primary artifacts must match byte for byte;
a numeric `.ld` table that differs after the exact compare falls back to a
whole-table numeric compare at written precision. Without a reference the legacy side is
skipped with a notice. The raw --ld-step trigger had no consumer and is not
carried over.
"""

import argparse
import math
import os
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

_REFERENCE = None

SCENARIOS = ("spread_secondary", "ld_errors")
SAMPLE_COUNT = 20
MARKER_COUNT = 30


def spread_markers():
    return [
        [(sample * 7 + marker * 3 + sample * marker) % 3 for sample in range(SAMPLE_COUNT)]
        for marker in range(MARKER_COUNT)
    ]


def make_fixture(work):
    work = Path(work)
    markers = spread_markers()
    prefix = work / "input" / "spread"
    write_plink(prefix, markers)
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {1000 + 1000000 * index} A G\n" for index in range(MARKER_COUNT)),
        encoding="utf-8",
    )
    set_a = work / "set_a.txt"
    set_b = work / "set_b.txt"
    set_a.write_text("".join(f"rs{index}\n" for index in range(0, MARKER_COUNT, 2)), encoding="utf-8")
    set_b.write_text("".join(f"rs{index}\n" for index in range(1, MARKER_COUNT, 2)), encoding="utf-8")
    set_list = work / "sets.txt"
    set_list.write_text(f"{set_a}\n{set_b}\n", encoding="utf-8")
    return prefix, markers, set_list, set_a, set_b


def assert_artifact_matches(actual, expected):
    """Exact bytes first, then a whole-table numeric compare at written precision."""
    actual = Path(actual)
    expected = Path(expected)
    if actual.read_bytes() == expected.read_bytes():
        return
    # Vector-ISA rounding can move the last printed digit of a derived LD
    # statistic; binary artifacts are never compared through this fallback.
    assert_tables_close(actual, expected, rel_tol=5e-6, abs_tol=1e-6)


def check_score_rows(output, markers, dominance=False):
    suffix = ".d.score.ld" if dominance else ".score.ld"
    rows = [row for row in read_table(output.with_suffix(suffix)) if row]
    assert rows[0] == ["SNP", "chr", "bp", "MAF", "mean_rsq", "snp_num", "max_rsq", "ldscore"]
    assert len(rows) == len(markers) + 1
    for index, row in enumerate(rows[1:]):
        assert row[:3] == [f"rs{index}", "1", str(1000 + 1000000 * index)]
        mean_rsq = float(row[4])
        snp_count = float(row[5])
        max_rsq = float(row[6])
        assert math.isfinite(mean_rsq) and mean_rsq <= 1.0
        assert snp_count >= 0.0
        assert math.isclose(float(row[7]), 1.0 + mean_rsq * snp_count, rel_tol=2e-6, abs_tol=2e-6)
        assert max_rsq >= mean_rsq - 1e-6 or snp_count == 0.0


def scenario_spread_secondary(gcta, work):
    work = Path(work)
    prefix, markers, set_list, _, _ = make_fixture(work)
    for name, raw_extra, typed_extra in (
        ("score", ("--ld-score",), ()),
        ("score_adj", ("--ld-score", "--ld-score-adj"), ("--adjust",)),
        ("score_dominance", ("--ld-score", "--dominance"), ("--dominance",)),
    ):
        if _REFERENCE:
            run_gcta(
                _REFERENCE,
                work,
                f"{name}_legacy",
                ["--bfile", prefix, *raw_extra, "--ld-wind", 10000],
                timeout=300,
            )
        output = run_gcta(
            gcta,
            work,
            name,
            ["ld", "score", "--bfile", prefix, *typed_extra, "--window-kb", 10000],
            timeout=300,
            thread_flag="--threads",
        )
        if _REFERENCE:
            suffix = ".d.score.ld" if name == "score_dominance" else ".score.ld"
            assert_artifact_matches(Path(f"{output}{suffix}"), Path(f"{work / f'{name}_legacy'}{suffix}"))
        check_score_rows(output, markers, dominance=name == "score_dominance")
        log = Path(f"{output}.log").read_text(encoding="utf-8")
        assert "overlap of" in log

    if _REFERENCE:
        run_gcta(
            _REFERENCE,
            work,
            "multi_legacy",
            ["--bfile", prefix, "--ld-score-multi", set_list, "--ld-wind", 10000],
            timeout=300,
        )
    output = run_gcta(
        gcta,
        work,
        "multi",
        ["ld", "score-multi", set_list, "--bfile", prefix, "--window-kb", 10000],
        timeout=300,
        thread_flag="--threads",
    )
    if _REFERENCE:
        assert_artifact_matches(Path(f"{output}.multi_score.ld"), Path(f"{work / 'multi_legacy'}.multi_score.ld"))
    rows = [row for row in read_table(output.with_suffix(".multi_score.ld")) if row]
    assert len(rows) == len(markers) + 1
    for index, row in enumerate(rows[1:]):
        assert row[:3] == [f"rs{index}", "1", str(1000 + 1000000 * index)]
        # Two sets of three values each: mean, count, max for every set.
        assert len(row) == 10
        for set_index in range(2):
            mean_rsq = float(row[4 + 3 * set_index])
            count = float(row[5 + 3 * set_index])
            maximum = float(row[6 + 3 * set_index])
            assert 0.0 <= mean_rsq <= 1.0
            assert count >= 0.0
            assert maximum >= mean_rsq - 1e-6 or count == 0.0

    if _REFERENCE:
        run_gcta(
            _REFERENCE,
            work,
            "max_legacy",
            ["--bfile", prefix, "--ld-max-rsq", "--ld-wind", 10000],
            timeout=300,
        )
    output = run_gcta(
        gcta,
        work,
        "max",
        ["ld", "max-rsq", "--bfile", prefix, "--window-kb", 10000],
        timeout=300,
        thread_flag="--threads",
    )
    if _REFERENCE:
        assert_artifact_matches(Path(f"{output}.max_rsq.ld"), Path(f"{work / 'max_legacy'}.max_rsq.ld"))
    rows = [row for row in read_table(output.with_suffix(".max_rsq.ld")) if row]
    assert len(rows) == len(markers) + 1
    for index, row in enumerate(rows[1:]):
        assert row[0] == f"rs{index}"
        assert 0.0 <= float(row[2]) <= 1.0
        if float(row[2]) > 0.0:
            assert row[3].startswith("rs")
        else:
            assert row[3].startswith("rs") or row[3] == "NA"

    if _REFERENCE:
        run_gcta(
            _REFERENCE,
            work,
            "max_dominance_legacy",
            ["--bfile", prefix, "--ld-max-rsq", "--dominance", "--ld-wind", 10000],
            timeout=300,
        )
    output = run_gcta(
        gcta,
        work,
        "max_dominance",
        ["ld", "max-rsq", "--bfile", prefix, "--dominance", "--window-kb", 10000],
        timeout=300,
        thread_flag="--threads",
    )
    if _REFERENCE:
        assert_artifact_matches(Path(f"{output}.d.max_rsq.ld"), Path(f"{work / 'max_dominance_legacy'}.d.max_rsq.ld"))
    rows = [row for row in read_table(output.with_suffix(".d.max_rsq.ld")) if row]
    assert len(rows) == len(markers) + 1


def scenario_ld_errors(gcta, work):
    work = Path(work)
    prefix, markers, set_list, set_a, set_b = make_fixture(work)
    empty_sets = work / "empty_sets.txt"
    empty_sets.write_text("", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "empty_sets",
        ["ld", "score-multi", empty_sets, "--bfile", prefix, "--out", work / "empty_sets"],
    )
    console = (work / "empty_sets.console").read_text(encoding="utf-8")
    assert f"no filename found in [{empty_sets}]." in console

    expect_error(
        gcta,
        work,
        "missing_sets",
        ["ld", "score-multi", work / "absent.txt", "--bfile", prefix, "--out", work / "missing_sets"],
    )
    console = (work / "missing_sets.console").read_text(encoding="utf-8")
    # The typed positional is an existing-file option, so the absent list is a
    # parse-time rejection instead of the runtime open failure.
    assert "does not exist" in console

    missing_member = work / "missing_member.txt"
    missing_member.write_text(f"{set_a}\n{work / 'absent_set.txt'}\n", encoding="utf-8")
    expect_error(
        gcta,
        work,
        "missing_member",
        ["ld", "score-multi", missing_member, "--bfile", prefix, "--out", work / "missing_member"],
    )
    console = (work / "missing_member.console").read_text(encoding="utf-8")
    assert "to read." in console

    malformed = work / "malformed.score.ld"
    malformed.write_text(
        "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore\nrs0 1 1000 0.5 0.1 5\nrs1 1 2000 0.5 0.1 5 0.2 1.5\n",
        encoding="utf-8",
    )
    expect_error(
        gcta,
        work,
        "malformed_region",
        ["ld", "score-region", "10", "--score-file", malformed, "--out", work / "malformed_region"],
    )
    console = (work / "malformed_region.console").read_text(encoding="utf-8")
    assert f"in the file [{malformed}]." in console

    blocked = work / "blocked"
    blocked.mkdir(exist_ok=True)
    (work / "blocked.zld").mkdir(exist_ok=True)
    expect_error(
        gcta,
        work,
        "unwritable_matrix",
        ["ld", "matrix", "--bfile", prefix, "--out", blocked],
    )
    console = (work / "unwritable_matrix.console").read_text(encoding="utf-8")
    assert "can't open" in console and "for writing." in console


def main():
    parser = argparse.ArgumentParser(description="GCTA LD matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "enables the legacy-side artifact comparison, skipped with a notice otherwise",
    )
    args = parser.parse_args()
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work).resolve()
    {"spread_secondary": scenario_spread_secondary, "ld_errors": scenario_ld_errors}[args.scenario](args.gcta, work)
    print(f"Passed LD matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
