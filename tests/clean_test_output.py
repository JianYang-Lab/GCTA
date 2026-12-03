#!/usr/bin/env python3
"""Remove the output directories of passed tests.

Reads the LastTest.log of a CTest build directory and deletes the per-test
work directories under <build>/tests/output for every test that passed.
Failed tests keep their output for debugging, and directories that belong to
no test in the log are reported (and removed with --remove-unknown).
"""

import argparse
import re
import shutil
import sys
from pathlib import Path

TESTING = re.compile(r"^\s*\d+/\d+\s+Testing:\s+(\S+)")
RESULT = re.compile(r"^\s*(Test Passed\.|Test Failed\.|\*\*\*Failed|\*\*\*Timeout|\*\*\*Not Run|Test Not Run)")


def parse_results(log):
    results = {}
    current = None
    for line in log.splitlines():
        match = TESTING.match(line)
        if match:
            current = match.group(1)
            continue
        if current is not None:
            match = RESULT.match(line)
            if match:
                results[current] = match.group(1).startswith("Test Passed")
                current = None
    return results


def directory_size(path):
    return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, help="CTest build directory")
    parser.add_argument(
        "--remove-unknown",
        action="store_true",
        help="also remove output directories that belong to no test in the log",
    )
    args = parser.parse_args()

    build = Path(args.build).resolve()
    log_path = build / "Testing" / "Temporary" / "LastTest.log"
    output_root = build / "tests" / "output"
    if not log_path.is_file():
        print(f"No CTest log at {log_path}; run ctest first", file=sys.stderr)
        return 1
    if not output_root.is_dir():
        print("No test output directory; nothing to clean")
        return 0

    results = parse_results(log_path.read_text(encoding="utf-8", errors="replace"))
    if not results:
        print(f"No test results parsed from {log_path}", file=sys.stderr)
        return 1

    removed = 0
    freed = 0
    for name, passed in results.items():
        directory = output_root / name
        if passed and directory.is_dir():
            freed += directory_size(directory)
            shutil.rmtree(directory)
            removed += 1

    known = set(results)
    unknown = [item for item in output_root.iterdir() if item.name not in known]
    if unknown:
        if args.remove_unknown:
            for item in unknown:
                freed += directory_size(item) if item.is_dir() else item.stat().st_size
                shutil.rmtree(item) if item.is_dir() else item.unlink()
                removed += 1
        else:
            print(
                f"{len(unknown)} output directories belong to no test in the log; "
                "rerun with --remove-unknown to delete them"
            )

    failed = [name for name, passed in results.items() if not passed]
    print(
        f"Removed the output of {removed} passed tests ({freed / 1e6:.0f} MB); "
        f"kept the output of {len(failed)} failed tests"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
