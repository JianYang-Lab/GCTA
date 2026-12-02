#!/usr/bin/env python3

"""Run existing regression scenarios against two GCTA binaries and diff outputs."""

import argparse
import ast
import fnmatch
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path


class HarnessError(Exception):
    pass


def read_json(path):
    try:
        with Path(path).open(encoding="utf-8") as stream:
            return json.load(stream)
    except (OSError, json.JSONDecodeError) as error:
        raise HarnessError(f"Cannot read JSON configuration {path}: {error}") from error


def script_literals(path):
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    except (OSError, SyntaxError) as error:
        raise HarnessError(f"Cannot parse scenario script {path}: {error}") from error
    return {node.value for node in ast.walk(tree) if isinstance(node, ast.Constant) and isinstance(node.value, str)}


def validate_configuration(config, repository):
    if config.get("schema") != 1:
        raise HarnessError("legacy differential configuration must have schema = 1")
    if config.get("reference_commit") != "2357c4a":
        raise HarnessError("legacy differential reference_commit must be 2357c4a")

    ledger_path = repository / config.get("ledger", "tests/cli_ledger.json")
    ledger = read_json(ledger_path)
    main_flags = ledger.get("m1", {}).get("legacy_main_flags")
    if not isinstance(main_flags, list) or len(main_flags) != len(set(main_flags)):
        raise HarnessError(f"Invalid or duplicate m1.legacy_main_flags in {ledger_path}")
    expected_count = config.get("expected_main_flag_count")
    if len(main_flags) != expected_count:
        raise HarnessError(f"Ledger has {len(main_flags)} legacy main flags; configuration requires {expected_count}")

    exclusion_rules = config.get("exclusion_rules", {})
    for name, rule in exclusion_rules.items():
        if not rule.get("patterns") or not rule.get("reason"):
            raise HarnessError(f"Exclusion rule {name!r} needs patterns and a reason")

    scenarios = {}
    covered = set()
    regression_dir = Path(__file__).resolve().parent
    for entry in config.get("scenarios", []):
        name = entry.get("name")
        if not name or not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            raise HarnessError(f"Invalid scenario name: {name!r}")
        if name in scenarios:
            raise HarnessError(f"Duplicate scenario: {name}")
        scenarios[name] = entry

        flags = entry.get("legacy_flags", [])
        if not flags:
            raise HarnessError(f"Scenario {name} has no legacy_flags")
        unknown = set(flags) - set(main_flags)
        if unknown:
            raise HarnessError(f"Scenario {name} maps non-main flags: {sorted(unknown)}")
        covered.update(flags)

        script = (regression_dir / entry.get("script", "")).resolve()
        if regression_dir not in script.parents or not script.is_file():
            raise HarnessError(f"Scenario {name} script is outside {regression_dir} or missing: {script}")
        literals = script_literals(script)
        missing_literals = [flag for flag in flags if flag not in literals]
        if missing_literals:
            raise HarnessError(
                f"Scenario {name} does not contain exact CLI literals in {script.name}: " + ", ".join(missing_literals)
            )
        if not entry.get("scenario"):
            raise HarnessError(f"Scenario {name} has no underlying scenario argument")
        if not entry.get("outputs"):
            raise HarnessError(f"Scenario {name} declares no primary outputs")
        for rule in entry.get("exclusions", []):
            if rule not in exclusion_rules:
                raise HarnessError(f"Scenario {name} uses unknown exclusion rule {rule!r}")
        normalization = entry.get("normalization")
        if normalization not in (None, "eigenvector-sign"):
            raise HarnessError(f"Scenario {name} has unsupported normalization {normalization!r}")

        thread_mode = entry.get("thread_mode", "paired")
        if thread_mode not in ("paired", "shared-final-output"):
            raise HarnessError(f"Scenario {name} has invalid thread_mode {thread_mode!r}")
        if thread_mode == "shared-final-output" and not entry.get("thread_note"):
            raise HarnessError(f"Scenario {name} must explain shared-final-output thread coverage")

        blocked = entry.get("blocked")
        if blocked:
            required = ("reason", "command", "log", "attempted", "required_inputs")
            missing = [field for field in required if not blocked.get(field)]
            if missing:
                raise HarnessError(f"Blocked scenario {name} lacks: {', '.join(missing)}")
        preload = entry.get("requires_preload")
        if preload:
            required = ("symbol", "purpose", "evidence")
            missing = [field for field in required if not preload.get(field)]
            if missing:
                raise HarnessError(f"Preload scenario {name} lacks: {', '.join(missing)}")
            if preload["symbol"] != "_ZNSt13random_device9_M_getvalEv":
                raise HarnessError(f"Unsupported preload symbol in scenario {name}")

    missing = set(main_flags) - covered
    extra = covered - set(main_flags)
    if missing or extra:
        raise HarnessError(f"Legacy flag coverage is incomplete: missing={sorted(missing)}, unknown={sorted(extra)}")
    return scenarios, exclusion_rules, main_flags


def resolve_binary(value, label):
    try:
        path = Path(value).expanduser().resolve(strict=True)
    except OSError as error:
        raise HarnessError(f"Cannot resolve {label} binary {value}: {error}") from error
    if not path.is_file() or not os.access(path, os.X_OK):
        raise HarnessError(f"{label} binary is not an executable file: {path}")
    return path


def resolve_distinct_binaries(old_value, new_value):
    old = resolve_binary(old_value, "old")
    new = resolve_binary(new_value, "new")
    if old == new or os.path.samefile(old, new):
        raise HarnessError(f"Refusing to compare identical old/new binaries: {old}")
    return old, new


def matches(relative, patterns):
    return any(fnmatch.fnmatchcase(relative, pattern) for pattern in patterns)


def excluded_patterns(entry, exclusion_rules):
    patterns = []
    for name in entry.get("exclusions", []):
        patterns.extend(exclusion_rules[name]["patterns"])
    return patterns


def discover_outputs(root, entry, exclusion_rules):
    output_patterns = entry["outputs"]
    exclusions = excluded_patterns(entry, exclusion_rules)
    found = {}
    for path in root.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(root).as_posix()
        if matches(relative, output_patterns) and not matches(relative, exclusions):
            found[relative] = path
    return found


def thread_location(relative):
    parts = relative.split("/")
    locations = []
    for index, part in enumerate(parts):
        if part in ("single", "threads_1"):
            locations.append((index, 1))
        elif part in ("multi", "threads_4"):
            locations.append((index, 4))
    return parts, locations


def audit_thread_coverage(relative_paths, entry):
    groups = {}
    unthreaded = []
    for relative in relative_paths:
        parts, locations = thread_location(relative)
        if not locations:
            unthreaded.append(relative)
            continue
        if len(locations) != 1:
            raise HarnessError(f"Ambiguous thread markers in output path: {relative}")
        index, threads = locations[0]
        key_parts = list(parts)
        key_parts[index] = "{threads}"
        groups.setdefault("/".join(key_parts), set()).add(threads)

    incomplete = {key: sorted(values) for key, values in groups.items() if values != {1, 4}}
    mode = entry.get("thread_mode", "paired")
    if incomplete:
        raise HarnessError(f"Outputs without a corresponding 1/4-thread counterpart: {incomplete}")
    if mode == "paired" and not any(values == {1, 4} for values in groups.values()):
        raise HarnessError(
            "No paired 1/4-thread primary artifacts found; declare shared-final-output "
            "explicitly if the existing scenario cannot retain both thread outputs"
        )
    return {
        "mode": mode,
        "note": entry.get("thread_note"),
        "paired_artifacts": sum(values == {1, 4} for values in groups.values()),
        "unthreaded_artifacts": sorted(unthreaded),
    }


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def first_difference(old, new):
    for index, (left, right) in enumerate(zip(old, new, strict=False)):
        if left != right:
            return index
    if len(old) != len(new):
        return min(len(old), len(new))
    return None


def gzip_header_length(data):
    if len(data) < 18 or data[:2] != b"\x1f\x8b" or data[2] != 8:
        raise ValueError("not a single-deflate gzip stream")
    flags = data[3]
    if flags & 0xE0:
        raise ValueError("gzip reserved flags are set")
    position = 10
    if flags & 0x04:
        if position + 2 > len(data):
            raise ValueError("truncated gzip extra field")
        length = int.from_bytes(data[position : position + 2], "little")
        position += 2 + length
    for flag in (0x08, 0x10):
        if flags & flag:
            end = data.find(b"\0", position)
            if end < 0:
                raise ValueError("unterminated gzip header string")
            position = end + 1
    if flags & 0x02:
        position += 2
    if position > len(data) - 8:
        raise ValueError("truncated gzip header")
    return position


def mismatch_result(relative, old, new, kind):
    return {
        "artifact": relative,
        "status": "mismatch",
        "kind": kind,
        "old_size": len(old),
        "new_size": len(new),
        "old_sha256": sha256(old),
        "new_sha256": sha256(new),
        "first_difference": first_difference(old, new),
    }


def compare_eigenvectors(relative, old_path, new_path):
    old_text = old_path.read_text(encoding="utf-8")
    new_text = new_path.read_text(encoding="utf-8")
    base = {
        "artifact": relative,
        "old_size": len(old_text.encode()),
        "new_size": len(new_text.encode()),
        "old_sha256": sha256(old_text.encode()),
        "new_sha256": sha256(new_text.encode()),
        "raw_first_difference": first_difference(old_text.encode(), new_text.encode()),
    }
    if old_text == new_text:
        return {**base, "status": "exact", "kind": "bytes"}
    old_lines = old_text.splitlines()
    new_lines = new_text.splitlines()
    if len(old_lines) != len(new_lines):
        return {**base, "status": "mismatch", "kind": "eigenvector-row-count"}
    flipped = set()
    for line_number, (old_line, new_line) in enumerate(zip(old_lines, new_lines, strict=False), start=1):
        old_fields = old_line.split()
        new_fields = new_line.split()
        if len(old_fields) != len(new_fields) or len(old_fields) < 2:
            return {**base, "status": "mismatch", "kind": "eigenvector-column-count", "line": line_number}
        if old_fields[:2] != new_fields[:2]:
            return {**base, "status": "mismatch", "kind": "eigenvector-id", "line": line_number}
        for column, (old_value, new_value) in enumerate(zip(old_fields[2:], new_fields[2:], strict=False), start=1):
            old_absolute = old_value[1:] if old_value.startswith("-") else old_value
            new_absolute = new_value[1:] if new_value.startswith("-") else new_value
            if old_absolute != new_absolute:
                return {
                    **base,
                    "status": "mismatch",
                    "kind": "eigenvector-numeric",
                    "line": line_number,
                    "column": column,
                    "old_value": old_value,
                    "new_value": new_value,
                }
            if old_value != new_value:
                flipped.add(column)
    return {
        **base,
        "status": "exact-after-sign-normalization",
        "kind": "eigenvector-sign",
        "normalization": {
            "fields": "exact absolute numeric text; IDs, row/column counts and eigenvalues are not normalized",
            "flipped_columns": sorted(flipped),
        },
    }


def compare_artifact(relative, old_path, new_path, normalization=None):
    if normalization == "eigenvector-sign" and relative.endswith(".eigenvec"):
        return compare_eigenvectors(relative, old_path, new_path)

    old = old_path.read_bytes()
    new = new_path.read_bytes()
    base = {
        "artifact": relative,
        "old_size": len(old),
        "new_size": len(new),
        "old_sha256": sha256(old),
        "new_sha256": sha256(new),
    }
    if old_path.suffix != ".gz" and new_path.suffix != ".gz":
        if old == new:
            return {**base, "status": "exact", "kind": "bytes"}
        return mismatch_result(relative, old, new, "bytes")

    try:
        old_content = gzip.decompress(old)
        new_content = gzip.decompress(new)
    except (OSError, EOFError) as error:
        return {**base, "status": "mismatch", "kind": "gzip-decode", "error": str(error)}
    content_equal = old_content == new_content
    content = {
        **base,
        "decompressed_old_size": len(old_content),
        "decompressed_new_size": len(new_content),
        "decompressed_old_sha256": sha256(old_content),
        "decompressed_new_sha256": sha256(new_content),
        "decompressed_exact": content_equal,
    }
    if not content_equal:
        return {
            **content,
            "status": "mismatch",
            "kind": "gzip-content",
            "decompressed_first_difference": first_difference(old_content, new_content),
        }
    if old == new:
        return {**content, "status": "exact", "kind": "gzip-bytes-and-content"}

    try:
        old_header_length = gzip_header_length(old)
        new_header_length = gzip_header_length(new)
    except ValueError as error:
        return {**content, "status": "mismatch", "kind": "gzip-header", "error": str(error)}
    old_header = old[:old_header_length]
    new_header = new[:new_header_length]
    if old_header != new_header and old[old_header_length:] == new[new_header_length:]:
        return {
            **content,
            "status": "exact-after-header-normalization",
            "kind": "gzip-header-only",
            "normalization": {
                "fields": "gzip header bytes only; deflate payload and trailer remain byte-exact",
                "old_header_hex": old_header.hex(),
                "new_header_hex": new_header.hex(),
            },
        }
    return {
        **content,
        "status": "mismatch",
        "kind": "gzip-compressed-bytes",
        "note": "Decompressed content matches, but differences are not confined to the gzip header",
    }


def run_script(script, scenario, binary, data, work, timeout, preload=None):
    console = work / "harness.console"
    command = [
        sys.executable,
        str(script),
        "--gcta",
        str(binary),
        "--data",
        str(data),
        "--work",
        str(work),
        "--scenario",
        scenario,
    ]
    environment = os.environ.copy()
    environment.update(
        {
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONHASHSEED": "0",
            "OMP_DYNAMIC": "FALSE",
            "MKL_DYNAMIC": "FALSE",
            "LC_ALL": "C",
            "LANG": "C",
            "TZ": "UTC",
        }
    )
    if preload:
        environment["LD_PRELOAD"] = str(preload) + (
            ":" + environment["LD_PRELOAD"] if environment.get("LD_PRELOAD") else ""
        )
    started = time.monotonic()
    timed_out = False
    with console.open("w", encoding="utf-8") as stream:
        try:
            result = subprocess.run(
                command,
                cwd=work,
                env=environment,
                stdout=stream,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=timeout,
                check=False,
            )
            returncode = result.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
            returncode = 124
            stream.write(f"\nHarness timeout after {timeout} seconds\n")
    return {
        "command": command,
        "returncode": returncode,
        "timed_out": timed_out,
        "seconds": round(time.monotonic() - started, 3),
        "console": str(console),
    }


def prepare_side(path):
    if path.exists() and any(path.iterdir()):
        raise HarnessError(f"Refusing to reuse non-empty scenario work directory: {path}")
    path.mkdir(parents=True, exist_ok=True)


def compare_scenario(entry, old, new, data, work, timeout, exclusion_rules, preload=None):
    if entry.get("requires_preload") and preload is None:
        return {
            "name": entry["name"],
            "legacy_flags": entry["legacy_flags"],
            "status": "blocked",
            "blocked": entry["requires_preload"],
        }
    case_work = work / entry["name"]
    old_work = case_work / "old"
    new_work = case_work / "new"
    prepare_side(old_work)
    prepare_side(new_work)
    script = Path(__file__).resolve().parent / entry["script"]

    scenario_preload = preload if entry.get("requires_preload") else None
    old_run = run_script(script, entry["scenario"], old, data, old_work, timeout, scenario_preload)
    new_run = run_script(script, entry["scenario"], new, data, new_work, timeout, scenario_preload)
    record = {
        "name": entry["name"],
        "legacy_flags": entry["legacy_flags"],
        "script": entry["script"],
        "scenario": entry["scenario"],
        "old": old_run,
        "new": new_run,
    }
    if scenario_preload:
        record["preload"] = binary_record(scenario_preload)
        record["preload_evidence"] = entry["requires_preload"]
    if old_run["returncode"] or new_run["returncode"]:
        record.update(
            {
                "status": "failed",
                "error": "Underlying scenario failed; inspect old/new harness.console files",
            }
        )
        return record

    try:
        old_outputs = discover_outputs(old_work, entry, exclusion_rules)
        new_outputs = discover_outputs(new_work, entry, exclusion_rules)
        if not old_outputs and not new_outputs:
            raise HarnessError("No declared primary output artifacts were produced")
        old_names = set(old_outputs)
        new_names = set(new_outputs)
        if old_names != new_names:
            raise HarnessError(
                "Declared artifact sets differ: "
                f"old-only={sorted(old_names - new_names)}, "
                f"new-only={sorted(new_names - old_names)}"
            )
        thread_coverage = audit_thread_coverage(sorted(old_names), entry)
        artifacts = [
            compare_artifact(relative, old_outputs[relative], new_outputs[relative], entry.get("normalization"))
            for relative in sorted(old_names)
        ]
        mismatches = [item for item in artifacts if item["status"] == "mismatch"]
        normalizations = [item for item in artifacts if item["status"] == "exact-after-header-normalization"]
        sign_normalizations = [item for item in artifacts if item["status"] == "exact-after-sign-normalization"]
        record.update(
            {
                "status": "failed" if mismatches else "passed",
                "thread_coverage": thread_coverage,
                "artifacts": artifacts,
                "artifact_count": len(artifacts),
                "gzip_header_normalizations": normalizations,
                "sign_normalizations": sign_normalizations,
            }
        )
        if mismatches:
            record["error"] = f"{len(mismatches)} primary artifact(s) differ"
    except (HarnessError, OSError) as error:
        record.update({"status": "failed", "error": str(error)})
    return record


def selected_entries(scenarios, requested):
    if not requested:
        return list(scenarios.values())
    unknown = [name for name in requested if name not in scenarios]
    if unknown:
        raise HarnessError(f"Unknown scenario(s): {', '.join(unknown)}")
    return [scenarios[name] for name in dict.fromkeys(requested)]


def print_listing(entries, main_flag_count):
    for entry in entries:
        flags = ", ".join(entry["legacy_flags"])
        if entry.get("blocked"):
            print(f"BLOCKED {entry['name']}: {flags}")
            print(f"  reason: {entry['blocked']['reason']}")
            print(f"  evidence: {entry['blocked']['log']}")
        elif entry.get("requires_preload"):
            print(f"PRELOAD {entry['name']}: {flags}")
            print(f"  evidence: {entry['requires_preload']['evidence']}")
        else:
            print(f"READY   {entry['name']}: {flags}")
            print(f"  run: {entry['script']} --scenario {entry['scenario']}")
    print(f"Coverage validated: {main_flag_count}/{main_flag_count} legacy main flags covered or blocked")


def binary_record(path):
    data = path.read_bytes()
    return {"path": str(path), "sha256": sha256(data), "size": len(data)}


def main():
    repository = Path(__file__).resolve().parents[2]
    default_config = repository / "tests" / "legacy_differential.json"
    parser = argparse.ArgumentParser(
        description="Differentially compare primary artifacts from existing old/new GCTA scenarios"
    )
    parser.add_argument("--old-gcta", help="executable for the reference build")
    parser.add_argument("--new-gcta", help="executable for the candidate build")
    parser.add_argument("--data", help="regression data directory (default: tests/data)")
    parser.add_argument("--work", help="fresh parent directory for isolated old/new runs")
    parser.add_argument(
        "--scenario",
        action="append",
        default=[],
        help="manifest scenario name; repeat to select multiple scenarios (default: all)",
    )
    parser.add_argument("--list", action="store_true", dest="list_only", help="list and validate scenarios")
    parser.add_argument("--preload", help="test-only LD_PRELOAD library for scenarios that declare requires_preload")
    parser.add_argument("--config", default=str(default_config), help=argparse.SUPPRESS)
    parser.add_argument("--timeout", type=int, default=1800, help="seconds per old/new scenario process")
    args = parser.parse_args()

    try:
        config_path = Path(args.config).resolve()
        config = read_json(config_path)
        scenarios, exclusion_rules, main_flags = validate_configuration(config, repository)
        entries = selected_entries(scenarios, args.scenario)
        if args.list_only:
            print_listing(entries, len(main_flags))
            return 0
        if not args.old_gcta or not args.new_gcta or not args.work:
            raise HarnessError("--old-gcta, --new-gcta, and --work are required unless --list is used")
        if args.timeout <= 0:
            raise HarnessError("--timeout must be positive")
        old, new = resolve_distinct_binaries(args.old_gcta, args.new_gcta)
        preload = None
        if args.preload:
            try:
                preload = Path(args.preload).expanduser().resolve(strict=True)
            except OSError as error:
                raise HarnessError(f"Cannot resolve preload library {args.preload}: {error}") from error
            if not preload.is_file():
                raise HarnessError(f"Preload path is not a file: {preload}")
        data = Path(args.data).expanduser().resolve() if args.data else repository / "tests" / "data"
        if not data.is_dir():
            raise HarnessError(f"Regression data directory does not exist: {data}")
        work = Path(args.work).expanduser().resolve()
        work.mkdir(parents=True, exist_ok=True)

        report = {
            "schema": 1,
            "reference_commit": config["reference_commit"],
            "old": binary_record(old),
            "new": binary_record(new),
            "preload": binary_record(preload) if preload else None,
            "data": str(data),
            "comparison": config["comparison"],
            "coverage": {
                "legacy_main_flags": len(main_flags),
                "covered_or_blocked": len(main_flags),
                "selected_scenarios": [entry["name"] for entry in entries],
            },
            "scenarios": [],
        }
        failed = False
        for entry in entries:
            blocked = entry.get("blocked")
            if blocked:
                print(f"BLOCKED {entry['name']}: {blocked['reason']}", flush=True)
                report["scenarios"].append(
                    {
                        "name": entry["name"],
                        "legacy_flags": entry["legacy_flags"],
                        "status": "blocked",
                        "blocked": blocked,
                    }
                )
                continue
            print(f"RUN     {entry['name']}", flush=True)
            record = compare_scenario(entry, old, new, data, work, args.timeout, exclusion_rules, preload)
            report["scenarios"].append(record)
            if record["status"] == "passed":
                normalizations = len(record["gzip_header_normalizations"])
                sign_normalizations = len(record["sign_normalizations"])
                print(
                    f"PASS    {entry['name']}: {record['artifact_count']} artifacts, "
                    f"{record['thread_coverage']['paired_artifacts']} 1/4-thread pairs, "
                    f"{normalizations} gzip-header normalizations, "
                    f"{sign_normalizations} eigenvector-sign normalizations",
                    flush=True,
                )
            elif record["status"] == "blocked":
                print(f"BLOCKED {entry['name']}: {record['blocked']['purpose']}", flush=True)
            else:
                failed = True
                print(f"FAIL    {entry['name']}: {record['error']}", flush=True)
            (work / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

        blocked_count = sum(item["status"] == "blocked" for item in report["scenarios"])
        failed_count = sum(item["status"] == "failed" for item in report["scenarios"])
        passed_count = sum(item["status"] == "passed" for item in report["scenarios"])
        report["summary"] = {
            "passed": passed_count,
            "failed": failed_count,
            "blocked": blocked_count,
        }
        report["status"] = "failed" if failed else "passed-with-blocked" if blocked_count else "passed"
        (work / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"Report: {work / 'report.json'} ({report['status']})")
        return 1 if failed else 0
    except HarnessError as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    sys.exit(main())
