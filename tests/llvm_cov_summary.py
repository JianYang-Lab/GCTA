#!/usr/bin/env python3
"""Convert an llvm-cov export into the gcovr summary schema.

The macOS coverage gate cannot run gcovr: Apple Clang writes LLVM source-based
profiles instead of gcov counters. This converter keeps the report directory and
tests/audit_coverage.py unchanged by writing the gcovr summary JSON and a text
report from `llvm-cov export`, and by enforcing the same total line-coverage
floor that the gcovr invocation enforces on Linux.
"""

import argparse
import json
import sys
from pathlib import Path

# gcovr is invoked with --filter for these two trees; the same filter keeps
# third-party and test sources out of the macOS report.
INCLUDED_TREES = ("src", "include")

# gcovr's JSON summary schema version, so consumers see the same document.
SUMMARY_FORMAT_VERSION = "0.6"


def percent(covered, total):
    """Return a gcovr-style percentage, or None when there is nothing to count."""
    if total == 0:
        return None
    return round(100.0 * covered / total, 1)


def relative_source(filename, source_root):
    """Return the source-relative path of a mapped file, or None outside the trees."""
    try:
        relative = Path(filename).resolve().relative_to(source_root)
    except ValueError:
        return None
    if not relative.parts or relative.parts[0] not in INCLUDED_TREES:
        return None
    return relative.as_posix()


def statistics(line_total, line_covered, branch_total, branch_covered, function_total, function_covered):
    """Build one gcovr statistics block from the raw counts."""
    return {
        "line_total": line_total,
        "line_covered": line_covered,
        "line_percent": percent(line_covered, line_total),
        "function_total": function_total,
        "function_covered": function_covered,
        "function_percent": percent(function_covered, function_total),
        "branch_total": branch_total,
        "branch_covered": branch_covered,
        "branch_percent": percent(branch_covered, branch_total),
    }


def collect_files(report, source_root):
    """Aggregate llvm-cov's per-file summaries into source-relative totals."""
    if report.get("type") != "llvm.coverage.json.export":
        raise SystemExit("not an llvm-cov export: the top-level type is not llvm.coverage.json.export")
    files = {}
    for data in report.get("data", []):
        for entry in data.get("files", []):
            filename = relative_source(entry["filename"], source_root)
            if filename is None:
                continue
            counts = files.setdefault(filename, [0, 0, 0, 0, 0, 0])
            summary = entry["summary"]
            counts[0] += summary["lines"]["count"]
            counts[1] += summary["lines"]["covered"]
            counts[2] += summary.get("branches", {}).get("count", 0)
            counts[3] += summary.get("branches", {}).get("covered", 0)
            counts[4] += summary.get("functions", {}).get("count", 0)
            counts[5] += summary.get("functions", {}).get("covered", 0)
    return files


def write_summary(path, files, source_root):
    """Write the gcovr --json-summary document."""
    entries = []
    totals = [0, 0, 0, 0, 0, 0]
    for filename in sorted(files):
        counts = files[filename]
        for index in range(len(totals)):
            totals[index] += counts[index]
        entry = {"filename": filename}
        entry.update(statistics(*counts))
        entries.append(entry)
    summary = {
        "root": str(source_root),
        "gcovr/summary_format_version": SUMMARY_FORMAT_VERSION,
        "files": entries,
    }
    summary.update(statistics(*totals))
    path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return totals


def coverage_text(covered, total):
    """Format one percentage for the text report."""
    value = percent(covered, total)
    return "   n/a" if value is None else f"{value:5.1f}%"


def write_text(path, files, source_root, totals):
    """Write a gcovr-style text report; llvm-cov has no per-line detail here."""
    name_width = max([len(filename) for filename in files] + [len("File")])
    lines = [
        "-" * (name_width + 43),
        "LLVM source-based coverage report".center(name_width + 43).rstrip(),
        f"Directory: {source_root}",
        "-" * (name_width + 43),
        f"{'File':<{name_width}}  {'Lines':>7}  {'Miss':>7}  {'Cover':>6}  {'Branch':>6}",
        "-" * (name_width + 43),
    ]
    for filename in sorted(files):
        line_total, line_covered, branch_total, branch_covered, _, _ = files[filename]
        lines.append(
            f"{filename:<{name_width}}  {line_total:>7}  {line_total - line_covered:>7}  "
            f"{coverage_text(line_covered, line_total)}  {coverage_text(branch_covered, branch_total)}"
        )
    line_total, line_covered, branch_total, branch_covered, _, _ = totals
    lines.extend(
        [
            "-" * (name_width + 43),
            f"{'TOTAL':<{name_width}}  {line_total:>7}  {line_total - line_covered:>7}  "
            f"{coverage_text(line_covered, line_total)}  {coverage_text(branch_covered, branch_total)}",
            "-" * (name_width + 43),
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", required=True, type=Path, help="llvm-cov export JSON")
    parser.add_argument("--summary", required=True, type=Path, help="gcovr summary JSON to write")
    parser.add_argument("--txt", required=True, type=Path, help="text report to write")
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--fail-under-line", type=float, default=0.0)
    args = parser.parse_args()

    source_root = args.source.resolve()
    files = collect_files(json.loads(args.export.read_text(encoding="utf-8")), source_root)
    if not files:
        raise SystemExit(f"no source files under {', '.join(INCLUDED_TREES)}/ were found in {args.export}")
    totals = write_summary(args.summary, files, source_root)
    write_text(args.txt, files, source_root, totals)

    line_total, line_covered, branch_total, branch_covered, _, _ = totals
    line_percent = percent(line_covered, line_total)
    branch_percent = percent(branch_covered, branch_total)
    # gcovr compares the exact ratio, not the rounded percentage it prints.
    line_ratio = 0.0 if line_total == 0 else 100.0 * line_covered / line_total
    print(f"lines: {line_percent:.1f}% ({line_covered} out of {line_total})")
    print(
        f"branches: {'n/a' if branch_percent is None else f'{branch_percent:.1f}%'} "
        f"({branch_covered} out of {branch_total})"
    )
    if line_ratio < args.fail_under_line:
        print(
            f"ERROR: total line coverage {line_ratio:.1f}% is below {args.fail_under_line:.1f}%",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
