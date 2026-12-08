#!/usr/bin/env python3
"""Enforce per-file line coverage and the total branch coverage floor.

Reads the gcovr summary JSON produced by tests/run_coverage.sh and fails when
any source file drops below the per-file line-coverage floor or when the total
branch coverage drops below the configured floor.
"""

import argparse
import json
import sys
from pathlib import Path

SOURCE_ROOT = Path(__file__).resolve().parent.parent

# Documented gcov artifacts that cannot be covered by any test.
EXEMPT_FILES = {
    "include/data/individual/ReferenceData.h": (
        "the abstract base's deleting destructor has no callable definition; the uncovered line is a gcov artifact"
    ),
}


def normalized_filename(filename, source_root):
    """Return a source-relative POSIX path for gcovr's relative or absolute names."""
    path = Path(filename.replace("\\", "/"))
    if path.is_absolute():
        try:
            path = path.resolve().relative_to(source_root.resolve())
        except ValueError:
            return path.as_posix()
    return path.as_posix().removeprefix("./")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", required=True, help="gcovr --json-summary output")
    parser.add_argument("--source", type=Path, default=SOURCE_ROOT, help="repository root used to relativize paths")
    parser.add_argument("--min-file-line", type=float, default=90.0)
    parser.add_argument("--min-branch", type=float, default=0.0)
    args = parser.parse_args()

    report = json.loads(Path(args.summary).read_text(encoding="utf-8"))
    failures = []
    for entry in report.get("files", []):
        total = entry.get("line_total", 0)
        if total == 0:
            continue
        filename = normalized_filename(entry["filename"], args.source)
        if filename in EXEMPT_FILES:
            print(f"coverage exemption: {filename}: {EXEMPT_FILES[filename]}")
            continue
        percent = entry.get("line_percent")
        if percent is not None and percent < args.min_file_line:
            failures.append(
                f"{filename}: line coverage {percent:.1f}% "
                f"({entry['line_covered']}/{total}) is below {args.min_file_line:.1f}%"
            )

    branch_percent = report.get("branch_percent")
    if branch_percent is not None and branch_percent < args.min_branch:
        failures.append(f"total branch coverage {branch_percent:.1f}% is below {args.min_branch:.1f}%")

    for failure in failures:
        print(failure)
    if failures:
        return 1

    print(
        f"Coverage gate passed: every file has line coverage >= {args.min_file_line:.1f}%, "
        f"total branch coverage {branch_percent:.1f}% >= {args.min_branch:.1f}%"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
