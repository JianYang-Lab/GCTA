#!/usr/bin/env python3
"""Audit the new-CLI capability ledger for the COJO redesign slice.

The ledger (tests/cli_capability_ledger.json) is the machine-readable companion
of docs/development/cli_redesign/cojo.md: the four cojo actions, the mapping of
every COJO legacy flag, the shared option slice, the key legacy interactions,
and the existing oracle ctests that pin the underlying behavior. The audit
reuses the parser inventory and ctest inventory of audit_cli_ledger.py so both
ledgers share one source of truth. Status "spec-only" requires the spec to
declare its unimplemented state; status "migration" additionally requires the
spec to declare the migration entry point and the ledger to list real
implementation ctests that exist in the ctest inventory.
"""

import argparse
import json
import sys
from pathlib import Path

from audit_cli_ledger import available_tests, parsed_flags

LEDGER_PATH = Path("tests/cli_capability_ledger.json")
SPEC_PATH = Path("docs/development/cli_redesign/cojo.md")
COMMANDS = ("select", "joint", "cond", "sblup")
POSITIONAL_COMMANDS = {"cond": "snp-list", "sblup": "lambda"}
REQUIRED_OPTIONS = ("--out", "--summary-file")
SHARED_OPTIONS = frozenset(
    (
        "--autosome",
        "--bfile",
        "--chr",
        "--exclude",
        "--extract",
        "--keep",
        "--maf",
        "--max-maf",
        "--mbfile",
        "--out",
        "--remove",
        "--threads",
        "--update-freq",
        "--update-ref-allele",
    )
)
COJO_FLAG_PREFIX = "--cojo"
COJO_FAMILY_EXTRA_FLAGS = ("--restrict-output-pC",)
EXPECTED_LEGACY_FLAG_COUNT = 15
FLAG_KINDS = frozenset(("rename", "command_alias", "noop"))
REQUIRED_INTERACTIONS = frozenset(
    (
        "cond+sblup",
        "gc+sblup",
        "joint+backward",
        "joint+cond",
        "restrict+joint",
        "restrict+sblup",
        "top+backward",
        "top+p",
    )
)


def command_option_universe(ledger):
    """Every option name the new COJO CLI can accept, plus the required and shared slices."""
    universe = set(SHARED_OPTIONS) | set(REQUIRED_OPTIONS)
    for command in ledger["commands"].values():
        universe |= set(command.get("options", {}))
    return universe


def audit_commands(ledger, errors):
    commands = ledger.get("commands")
    if not isinstance(commands, dict) or set(commands) != set(COMMANDS):
        errors.append(f"commands must be exactly {sorted(COMMANDS)}, got {sorted(commands or {})}")
        return
    for name, command in sorted(commands.items()):
        if command.get("required_options") != list(REQUIRED_OPTIONS):
            errors.append(f"{name}: required_options must be {list(REQUIRED_OPTIONS)}")
        positional = command.get("positional")
        if name in POSITIONAL_COMMANDS:
            if not isinstance(positional, dict) or positional.get("name") != POSITIONAL_COMMANDS[name]:
                errors.append(f"{name}: positional must name '{POSITIONAL_COMMANDS[name]}'")
            elif not positional.get("config"):
                errors.append(f"{name}: positional lacks its typed config mapping")
        elif positional is not None:
            errors.append(f"{name}: takes no positional argument but declares one")
        options = command.get("options")
        if not isinstance(options, dict) or not options:
            errors.append(f"{name}: options table is missing")
            options = {}
        for option, entry in sorted(options.items()):
            if not option.startswith("--"):
                errors.append(f"{name}: option '{option}' is not lower-kebab-case long form")
            if "default" not in entry:
                errors.append(f"{name}: {option} has no default (use null for unset)")
            if not any(key in entry for key in ("range", "values", "value_range")):
                errors.append(f"{name}: {option} needs a range, values or value_range")
            if not entry.get("config"):
                errors.append(f"{name}: {option} lacks its typed config mapping")
            for conditional in entry.get("conditional_ranges", []):
                if any(condition not in options for condition in conditional.get("when", {})):
                    errors.append(f"{name}: {option} conditional range has an unknown condition")
                if not conditional.get("range") or not conditional.get("reason"):
                    errors.append(f"{name}: {option} conditional range needs range and reason")
        for option in command.get("rejected_options", []):
            if option in options:
                errors.append(f"{name}: {option} is both accepted and rejected")
        for conflict in command.get("conditional_conflicts", []):
            for option in conflict.get("when", {}):
                if option not in options:
                    errors.append(f"{name}: conditional conflict keys unknown option {option}")
            for option in conflict.get("rejects", []):
                if option not in options:
                    errors.append(f"{name}: conditional conflict rejects unknown option {option}")
        for exclusion in command.get("mutually_exclusive", []):
            listed = exclusion.get("options", [])
            if len(listed) < 2 or any(option not in options for option in listed):
                errors.append(f"{name}: mutually_exclusive must list two accepted options, got {listed}")
        artifacts = command.get("artifacts")
        if not isinstance(artifacts, list) or not artifacts:
            errors.append(f"{name}: artifacts are missing")
        else:
            for artifact in artifacts:
                if not artifact.get("suffix") or not artifact.get("condition"):
                    errors.append(f"{name}: artifact needs suffix and condition: {artifact}")
        if not command.get("oracle_tests"):
            errors.append(f"{name}: no oracle ctest mapping")


def audit_legacy_flags(source, ledger, errors):
    _, legacy, _ = parsed_flags(source)
    expected = {flag for flag in legacy if flag.startswith(COJO_FLAG_PREFIX)} | set(COJO_FAMILY_EXTRA_FLAGS)
    entries = ledger.get("legacy_flags")
    if not isinstance(entries, dict):
        errors.append("legacy_flags must be an object")
        return
    actual = set(entries)
    if actual != expected:
        errors.append(
            f"COJO legacy flag mismatch; missing={sorted(expected - actual)}, stale={sorted(actual - expected)}"
        )
    if len(entries) != EXPECTED_LEGACY_FLAG_COUNT:
        errors.append(f"expected {EXPECTED_LEGACY_FLAG_COUNT} COJO legacy flags, ledger has {len(entries)}")
    universe = command_option_universe(ledger)
    for flag, entry in sorted(entries.items()):
        kind = entry.get("kind")
        if kind not in FLAG_KINDS:
            errors.append(f"{flag}: unknown kind {kind}")
            continue
        mapped = entry.get("commands")
        if not isinstance(mapped, list) or any(command not in COMMANDS for command in mapped):
            errors.append(f"{flag}: commands must be a subset of {list(COMMANDS)}")
            continue
        if kind == "noop":
            if mapped:
                errors.append(f"{flag}: noop must not map to commands")
            if not entry.get("reason"):
                errors.append(f"{flag}: noop lacks its reason")
            continue
        if not mapped:
            errors.append(f"{flag}: {kind} must map to at least one command")
            continue
        new_cli = entry.get("new_cli", "")
        target = new_cli.split()[0] if new_cli else ""
        if not target:
            errors.append(f"{flag}: {kind} lacks its new_cli spelling")
        elif target == "cojo":
            if kind != "command_alias" or not new_cli.startswith(f"cojo {mapped[0]}"):
                errors.append(f"{flag}: command_alias must spell 'cojo <command>'")
        elif target not in universe:
            errors.append(f"{flag}: new_cli target {target} is not a new-CLI option")
        else:
            for command in mapped:
                command_entry = ledger["commands"][command]
                reachable = set(command_entry.get("options", {})) | set(command_entry.get("required_options", []))
                if target not in reachable and target not in SHARED_OPTIONS:
                    errors.append(f"{flag}: {target} is not accepted by command {command}")


def audit_interactions(ledger, errors):
    entries = ledger.get("interactions")
    if not isinstance(entries, list):
        errors.append("interactions must be a list")
        return
    ids = [entry.get("id") for entry in entries]
    if len(ids) != len(set(ids)):
        errors.append("interaction ids are not unique")
    missing = REQUIRED_INTERACTIONS - set(ids)
    if missing:
        errors.append(f"missing required interactions: {sorted(missing)}")
    for entry in entries:
        identifier = entry.get("id")
        if not entry.get("legacy") or not entry.get("resolution"):
            errors.append(f"{identifier}: interaction needs legacy behavior and new-CLI resolution")
        tests = entry.get("oracle_tests")
        note = entry.get("coverage_note")
        if not isinstance(tests, list) or (not tests and not note):
            errors.append(f"{identifier}: interaction needs oracle_tests or a coverage_note")


def audit_references(ledger, tests, errors):
    referenced = set()
    for name, command in ledger.get("commands", {}).items():
        for test in command.get("oracle_tests", []):
            referenced.add((name, test))
    for entry in ledger.get("interactions", []):
        for test in entry.get("oracle_tests", []):
            referenced.add((entry.get("id"), test))
    for test in ledger.get("error_oracle_tests", []):
        referenced.add(("error_oracle_tests", test))
    for owner, test in sorted(referenced):
        if test not in tests:
            errors.append(f"{owner}: mapped oracle ctest does not exist: {test}")


def audit_spec(source, ledger, tests, errors):
    status = ledger.get("status")
    if status not in ("spec-only", "migration"):
        errors.append("status must be spec-only or migration")
    spec = source / ledger.get("spec", "")
    if not spec.is_file():
        errors.append(f"spec file is missing: {ledger.get('spec')}")
        return
    text = spec.read_text(encoding="utf-8")
    if status == "spec-only":
        if "specification only" not in text:
            errors.append("spec does not declare its spec-only status")
    else:
        implementation = ledger.get("implementation_tests")
        if not isinstance(implementation, list) or not implementation:
            errors.append("migration status needs a non-empty implementation_tests list")
        else:
            for test in implementation:
                if test not in tests:
                    errors.append(f"implementation ctest does not exist: {test}")
        if "migration" not in text:
            errors.append("spec does not declare its migration status")
    for command in COMMANDS:
        if f"cojo {command}" not in text:
            errors.append(f"spec does not mention the command 'cojo {command}'")


def audit(source, build):
    ledger = json.loads((source / LEDGER_PATH).read_text(encoding="utf-8"))
    if ledger.get("schema_version") != 1:
        errors = [f"schema_version must be 1, got {ledger.get('schema_version')}"]
    else:
        errors = []
        tests = available_tests(build)
        audit_spec(source, ledger, tests, errors)
        input_rule = ledger.get("input_rule", {})
        if sorted(input_rule.get("exactly_one", [])) != sorted(("--bfile", "--mbfile")):
            errors.append("input_rule.exactly_one must be --bfile/--mbfile")
        if set(ledger.get("shared_options", [])) != set(SHARED_OPTIONS):
            errors.append(
                f"shared_options must be exactly {sorted(SHARED_OPTIONS)}, "
                f"got {sorted(ledger.get('shared_options', []))}"
            )
        audit_commands(ledger, errors)
        audit_legacy_flags(source, ledger, errors)
        audit_interactions(ledger, errors)
        audit_references(ledger, tests, errors)
        qc = ledger.get("qc_artifacts")
        if not isinstance(qc, list) or len(qc) != 2 or any(not item.get("condition") for item in qc):
            errors.append("qc_artifacts must list both .badsnps and .freq.badsnps with conditions")
        else:
            suffixes = {item.get("suffix") for item in qc}
            if suffixes != {".badsnps", ".freq.badsnps"}:
                errors.append(f"qc_artifacts suffixes must be .badsnps/.freq.badsnps, got {sorted(suffixes)}")
    if errors:
        raise AssertionError("COJO capability ledger audit failed:\n" + "\n".join(errors))
    return ledger


def main():
    parser = argparse.ArgumentParser(description="Audit the new-CLI COJO capability ledger")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    args = parser.parse_args()
    ledger = audit(args.source.resolve(), args.build.resolve())
    flags = ledger["legacy_flags"]
    kinds = {}
    for entry in flags.values():
        kinds[entry["kind"]] = kinds.get(entry["kind"], 0) + 1
    tests = sorted(
        {test for command in ledger["commands"].values() for test in command["oracle_tests"]}
        | {test for entry in ledger["interactions"] for test in entry["oracle_tests"]}
        | set(ledger.get("error_oracle_tests", []))
    )
    print(
        f"COJO capability ledger passed: {len(ledger['commands'])} commands, {len(flags)} legacy flags "
        f"({kinds}), {len(ledger['interactions'])} interactions, {len(tests)} oracle ctests, "
        f"{len(ledger.get('implementation_tests', []))} implementation ctests, "
        f"status={ledger['status']}"
    )


if __name__ == "__main__":
    try:
        main()
    except (AssertionError, KeyError, ValueError) as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
