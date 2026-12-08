#!/usr/bin/env python3

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

COVERED_EVIDENCE = {"independent_oracle", "format_decode", "error_path", "characterization"}
IMPLEMENTATION_STATUSES = {"noop", "unsupported"}


def parsed_flags(source):
    ledger = json.loads((source / "tests/cli_ledger.json").read_text(encoding="utf-8"))
    v2 = set()
    legacy = set()
    bare_legacy = set()
    for flag, entry in ledger["flags"].items():
        parsers = entry["parsers"]
        if "legacy" in parsers:
            legacy.add(flag)
            if entry.get("zero_arity"):
                bare_legacy.add(flag)
        if "v2" in parsers:
            v2.add(flag)
    return v2, legacy, bare_legacy


def shadow_test_directory(build):
    """Create a CTest directory that reuses the real tests without touching its log.

    ctest writes Testing/Temporary/LastTest.log and CTestCostData.txt next to
    the CTestTestfile.cmake it loads, even for --show-only and --output-log.
    Running a nested selection in the build tree would therefore truncate the
    log of the outer ctest run that is executing this audit. The shadow file
    includes the real tests directory by absolute path, so every test keeps its
    normal command and work directory while the bookkeeping stays in a unique
    shadow directory.
    """
    work = build / "tests" / "output" / "cli.ledger.coverage"
    work.mkdir(parents=True, exist_ok=True)
    shadow = Path(tempfile.mkdtemp(prefix="ctest-shadow-", dir=work))
    tests_directory = (build / "tests").as_posix().replace('"', '\\"')
    (shadow / "CTestTestfile.cmake").write_text(f'subdirs("{tests_directory}")\n', encoding="utf-8")
    return shadow


def available_tests(build):
    shadow = shadow_test_directory(build)
    try:
        result = subprocess.run(
            ["ctest", "--test-dir", str(shadow), "--show-only=json-v1"],
            check=True,
            stdout=subprocess.PIPE,
            text=True,
        )
    finally:
        shutil.rmtree(shadow, ignore_errors=True)
    return {test["name"] for test in json.loads(result.stdout)["tests"]}


def audit(source, build):
    ledger_path = source / "tests/cli_ledger.json"
    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    v2, legacy, bare_legacy = parsed_flags(source)
    union = v2 | legacy
    assert len(v2) == ledger["m1"]["expected_v2_unique_flags"], "Unexpected v2 flag count"
    assert len(legacy) == ledger["m1"]["expected_legacy_unique_flags"], "Unexpected legacy flag count"
    assert len(union) == ledger["m1"]["expected_union_flags"], "Unexpected union flag count"
    assert bare_legacy <= legacy, f"zero-arity markers on non-legacy flags: {sorted(bare_legacy - legacy)}"
    legacy_mains = set(ledger["m1"]["legacy_main_flags"])
    assert legacy_mains <= legacy, f"Unknown legacy main flags: {sorted(legacy_mains - legacy)}"

    errors = []
    tests = available_tests(build) if build else set()
    entries = ledger["flags"]
    for flag in sorted(union):
        entry = entries[flag]
        expected_parsers = sorted(parser for parser, flags in (("legacy", legacy), ("v2", v2)) if flag in flags)
        if sorted(entry["parsers"]) != expected_parsers:
            errors.append(f"{flag}: parser paths {entry['parsers']} != {expected_parsers}")
        m1 = flag in v2 or flag in legacy_mains
        expected_scope = "M1" if m1 else "M2"
        if entry["scope"] != expected_scope:
            errors.append(f"{flag}: scope {entry['scope']} != {expected_scope}")
        status = entry["status"]
        if m1 and status not in ("covered", "excluded"):
            errors.append(f"{flag}: M1 status is {status}")
        if not m1 and status not in ("covered", "excluded"):
            errors.append(f"{flag}: M2 is incomplete; status is {status}")
        if status == "covered":
            if not entry.get("tests"):
                errors.append(f"{flag}: covered without a ctest mapping")
            if entry.get("evidence") not in COVERED_EVIDENCE:
                errors.append(f"{flag}: invalid evidence {entry.get('evidence')}")
            if not entry.get("details"):
                errors.append(f"{flag}: missing observable-behavior details")
            if not entry.get("dispatch"):
                errors.append(f"{flag}: missing dispatch evidence")
            if not entry.get("threads"):
                errors.append(f"{flag}: missing threading evidence")
            error_tests = entry.get("error_tests")
            if error_tests is None and not entry.get("error_path_none"):
                errors.append(f"{flag}: covered without error_tests or an error_path_none reason")
            error_tests = error_tests or []
            if entry.get("error_path_none") and flag not in bare_legacy:
                errors.append(f"{flag}: error_path_none is only allowed for bare boolean flags")
            if not entry.get("error_path_none") and len(set(entry.get("tests", [])) | set(error_tests)) < 2:
                errors.append(f"{flag}: needs a valid-path and an error-path test")
            if build:
                for test in error_tests:
                    if test not in tests:
                        errors.append(f"{flag}: mapped error ctest does not exist: {test}")
        if status == "excluded" and not entry.get("details"):
            errors.append(f"{flag}: exclusion lacks attempted paths and required conditions")
        implementation = entry.get("implementation_status")
        if implementation is not None:
            if implementation not in IMPLEMENTATION_STATUSES:
                errors.append(f"{flag}: unknown implementation status {implementation}")
            if status != "covered":
                errors.append(f"{flag}: implementation status requires covered status")
            details = entry.get("details", "").lower()
            if implementation == "noop":
                if entry.get("evidence") != "characterization":
                    errors.append(f"{flag}: no-op must use characterization evidence")
                if not any(marker in details for marker in ("no-op", "noop", "consume", "not implemented")):
                    errors.append(f"{flag}: no-op details must state the missing effect")
            elif implementation == "unsupported":
                if entry.get("evidence") not in ("error_path", "characterization"):
                    errors.append(f"{flag}: unsupported must use error_path or characterization evidence")
                if "unsupported" not in details and "no active" not in details:
                    errors.append(f"{flag}: unsupported details must state the limitation")
        if build:
            for test in entry.get("tests", []):
                if test not in tests:
                    errors.append(f"{flag}: mapped ctest does not exist: {test}")
    if errors:
        raise AssertionError("CLI ledger audit failed:\n" + "\n".join(errors))
    return ledger


def run_covered(build, ledger):
    mapped = sorted(
        {test for entry in ledger["flags"].values() if entry["status"] == "covered" for test in entry["tests"]}
    )
    assert mapped, "No covered tests mapped"
    expression = "^(" + "|".join(re.escape(test) for test in mapped) + ")$"
    shadow = shadow_test_directory(build)
    log_path = shadow / "LastTest.log"
    result = subprocess.run(
        [
            "ctest",
            "--test-dir",
            str(shadow),
            "--output-on-failure",
            "--no-tests=error",
            "--output-log",
            str(log_path),
            "-j4",
            "-R",
            expression,
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    print(result.stdout, end="")
    if result.returncode:
        raise AssertionError(f"Covered ctest command failed with exit code {result.returncode}; log: {log_path}")
    if "Not Run" in result.stdout or "***Skipped" in result.stdout:
        raise AssertionError(f"A covered ctest was skipped or not run; log: {log_path}")
    shutil.rmtree(shadow, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(description="Audit and execute the M1 CLI coverage ledger")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    ledger = audit(args.source.resolve(), args.build.resolve())
    if args.run:
        run_covered(args.build.resolve(), ledger)
    counts = {status: 0 for status in ("covered", "deferred", "excluded")}
    for entry in ledger["flags"].values():
        counts[entry["status"]] += 1
    implementation = Counter(entry.get("implementation_status", "verified") for entry in ledger["flags"].values())
    print(f"CLI ledger passed: {len(ledger['flags'])} flags; {counts}; implementation={dict(implementation)}")


if __name__ == "__main__":
    try:
        main()
    except (AssertionError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
