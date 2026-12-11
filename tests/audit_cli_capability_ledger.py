#!/usr/bin/env python3
"""Audit the new-CLI capability ledger for every CLI action family.

The ledger (tests/cli_capability_ledger.json) is the machine-readable companion
of the family specification docs/adr/0003-typed-cli-family-specifications.md,
which several families may share: every entry under `families` declares its
commands, the mapping of its legacy flags, the shared option slice, the key legacy
interactions, and the existing oracle ctests that pin the underlying behavior,
plus the audit metadata (command root, legacy flag expectations, required
interactions) that keeps this auditor family-agnostic. A command may override
its target `spelling` for actionless or multi-root families and use
`positionals` when it takes more than one argument; an empty `exactly_one` list
represents commands without an exclusive input pair.
The audit reuses the parser inventory and ctest inventory of
audit_cli_ledger.py so all ledgers share one source of truth. Status
"spec-only" requires the spec to declare its unimplemented state; statuses
"migration" and "implemented" additionally require the spec to declare their
status and the family to list real implementation ctests that exist in the
ctest inventory.

Legacy flags consumed through a shared slice (for example --grm/--mgrm reading
or the sample filters) may belong to several families. Such a family lists
them in `shared_legacy_flags` with the new-CLI option each legacy spelling
maps to and the role it plays; exactly-one ownership stays reserved for
`legacy_flags`, so a shared flag is either claimed by one owner family (the
entry names it in `owner`) or claimed by none yet (a later slice adopts it).

Some runtime capabilities are mounted by every family that registers the
shared next runtime slice and belong to no single family: the top-level
`shared_runtime_flags` object names each such parser flag, the families that
carry it and the oracle ctests that pin the behavior. Such an entry must not
duplicate a family-exclusive `legacy_flags` claim. The audit also closes the
inventory: the union of the family `legacy_flags` and `shared_legacy_flags`
sets plus `shared_runtime_flags` must cover every flag of the combined
v2/legacy parser catalogue exactly, so no parser spelling is silently
unreferenced and no ledger entry names a flag that no parser accepts.

Most families use the legacy-driver flag catalogue. A family implemented by the
v2 modules instead declares `legacy_flag_catalog: "v2"`; its exclusive and
shared flags are then checked against the opaque v2 declarations without
changing the catalogue used by the older families.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

from audit_cli_ledger import available_tests, parsed_flags

LEDGER_PATH = Path("tests/cli_capability_ledger.json")
STATUS_MARKERS = {"spec-only": "specification only", "migration": "migration", "implemented": "implemented"}
IMPLEMENTED_STATUSES = ("migration", "implemented")
FLAG_KINDS = frozenset(("rename", "command_alias", "noop", "composed", "unsupported"))


def command_option_universe(family):
    """Every option name the family's new CLI can accept, plus the required and shared slices."""
    universe = set(family.get("input_rule", {}).get("required_options", []))
    universe |= set(family.get("shared_options", []))
    for command in family.get("commands", {}).values():
        universe |= set(command.get("options", {}))
    return universe


def audit_input_rule(name, family, errors):
    input_rule = family.get("input_rule")
    if not isinstance(input_rule, dict):
        errors.append(f"{name}: input_rule must be an object")
        return {}
    shared = set(family.get("shared_options", []))
    accepted = shared | {
        option for command in family.get("commands", {}).values() for option in command.get("options", {})
    }
    options = input_rule.get("exactly_one", [])
    if not isinstance(options, list):
        errors.append(f"{name}: input_rule.exactly_one must be a list")
    for option in options or []:
        if option not in accepted:
            errors.append(f"{name}: input_rule.exactly_one option {option} is not a new-CLI option")
    options = input_rule.get("required_options")
    if not isinstance(options, list) or not options:
        errors.append(f"{name}: input_rule.required_options must be a non-empty list")
    for option in options or []:
        if not option.startswith("--"):
            errors.append(f"{name}: input_rule.required_options option '{option}' is not lower-kebab-case long form")
    return input_rule


def audit_shared_options(name, family, errors):
    shared = family.get("shared_options")
    if not isinstance(shared, list) or not shared:
        errors.append(f"{name}: shared_options must be a non-empty list")
        return set()
    if len(set(shared)) != len(shared):
        errors.append(f"{name}: shared_options contains duplicates")
    for option in shared:
        if not option.startswith("--"):
            errors.append(f"{name}: shared option '{option}' is not lower-kebab-case long form")
    return set(shared)


def audit_commands(name, family, errors):
    commands = family.get("commands")
    if not isinstance(commands, dict) or not commands:
        errors.append(f"{name}: commands must be a non-empty object")
        return
    input_rule = audit_input_rule(name, family, errors)
    audit_shared_options(name, family, errors)
    required = input_rule.get("required_options")
    for cname, command in sorted(commands.items()):
        if command.get("required_options") != required:
            errors.append(f"{name}: {cname}: required_options must match input_rule.required_options")
        if "positional" in command and "positionals" in command:
            errors.append(f"{name}: {cname}: positional and positionals are mutually exclusive")
        if "positionals" in command and not isinstance(command["positionals"], list):
            errors.append(f"{name}: {cname}: positionals must be a list")
        for positional in command_positionals(command):
            if not isinstance(positional, dict) or not positional.get("name"):
                errors.append(f"{name}: {cname}: every positional must name its argument")
            elif not positional.get("config"):
                errors.append(f"{name}: {cname}: positional {positional.get('name')} lacks its typed config mapping")
        options = command.get("options")
        if not isinstance(options, dict):
            errors.append(f"{name}: {cname}: options table must be an object")
            options = {}
        # An empty table is a fully shared-option command: every accepted
        # option belongs to shared_options or the required options.
        for option, entry in sorted(options.items()):
            if not option.startswith("--"):
                errors.append(f"{name}: {cname}: option '{option}' is not lower-kebab-case long form")
            if "default" not in entry:
                errors.append(f"{name}: {cname}: {option} has no default (use null for unset)")
            if not any(key in entry for key in ("range", "values", "value_range")):
                errors.append(f"{name}: {cname}: {option} needs a range, values or value_range")
            if not entry.get("config"):
                errors.append(f"{name}: {cname}: {option} lacks its typed config mapping")
            for conditional in entry.get("conditional_ranges", []):
                if any(condition not in options for condition in conditional.get("when", {})):
                    errors.append(f"{name}: {cname}: {option} conditional range has an unknown condition")
                if not conditional.get("range") or not conditional.get("reason"):
                    errors.append(f"{name}: {cname}: {option} conditional range needs range and reason")
        for option in command.get("rejected_options", []):
            if option in options:
                errors.append(f"{name}: {cname}: {option} is both accepted and rejected")
        for conflict in command.get("conditional_conflicts", []):
            for option in conflict.get("when", {}):
                if option not in options:
                    errors.append(f"{name}: {cname}: conditional conflict keys unknown option {option}")
            for option in conflict.get("rejects", []):
                if option not in options:
                    errors.append(f"{name}: {cname}: conditional conflict rejects unknown option {option}")
            for option in conflict.get("requires", []):
                if option not in options:
                    errors.append(f"{name}: {cname}: conditional conflict requires unknown option {option}")
        for exclusion in command.get("mutually_exclusive", []):
            listed = exclusion.get("options", [])
            if len(listed) < 2 or any(option not in options for option in listed):
                errors.append(f"{name}: {cname}: mutually_exclusive must list two accepted options, got {listed}")
        artifacts = command.get("artifacts")
        if not isinstance(artifacts, list) or not artifacts:
            errors.append(f"{name}: {cname}: artifacts are missing")
        else:
            for artifact in artifacts:
                if not artifact.get("suffix") or not artifact.get("condition"):
                    errors.append(f"{name}: {cname}: artifact needs suffix and condition: {artifact}")
        if not command.get("oracle_tests"):
            errors.append(f"{name}: {cname}: no oracle ctest mapping")


def command_positionals(command):
    """Normalize the legacy single-positional spelling and the multi-positional form."""
    if "positionals" in command:
        positionals = command["positionals"]
        return positionals if isinstance(positionals, list) else []
    positional = command.get("positional")
    return [positional] if positional is not None else []


def command_spelling(family, name, command):
    """Target command spelling; overrides and actionless commands use the family root."""
    if command.get("spelling"):
        return command["spelling"]
    root = family.get("command_root", "")
    return root if command.get("actionless", False) else f"{root} {name}".strip()


def audit_legacy_flags(name, family, legacy, errors):
    # A family either matches its legacy flags by prefix or, when the shared
    # prefix would over-claim (for example --make-grm also matches the part,
    # wt and sparse triggers of other slices), lists the exact flag set in
    # legacy_flag_extras with an empty prefix list.
    prefixes = family.get("legacy_flag_prefixes")
    if not isinstance(prefixes, list):
        errors.append(f"{name}: legacy_flag_prefixes must be a list")
        prefixes = []
    extras = family.get("legacy_flag_extras")
    if not isinstance(extras, list):
        errors.append(f"{name}: legacy_flag_extras must be a list")
        extras = []
    if not prefixes and not extras:
        errors.append(f"{name}: one of legacy_flag_prefixes and legacy_flag_extras must be non-empty")
    expected = expected_legacy_flags(family, legacy)
    entries = family.get("legacy_flags")
    if not isinstance(entries, dict):
        errors.append(f"{name}: legacy_flags must be an object")
        return
    actual = set(entries)
    if actual != expected:
        errors.append(
            f"{name}: legacy flag mismatch; missing={sorted(expected - actual)}, stale={sorted(actual - expected)}"
        )
    expected_count = family.get("expected_legacy_flag_count")
    if not isinstance(expected_count, int) or isinstance(expected_count, bool):
        errors.append(f"{name}: expected_legacy_flag_count must be an integer")
    elif len(entries) != expected_count:
        errors.append(f"{name}: expected {expected_count} legacy flags, ledger has {len(entries)}")
    universe = command_option_universe(family)
    shared = set(family.get("shared_options", []))
    commands = family.get("commands", {})
    for flag, entry in sorted(entries.items()):
        kind = entry.get("kind")
        if kind not in FLAG_KINDS:
            errors.append(f"{name}: {flag}: unknown kind {kind}")
            continue
        mapped = entry.get("commands")
        if not isinstance(mapped, list) or any(command not in commands for command in mapped):
            errors.append(f"{name}: {flag}: commands must be a subset of the family commands")
            continue
        if kind in ("noop", "unsupported"):
            if mapped:
                errors.append(f"{name}: {flag}: {kind} must not map to commands")
            if not entry.get("reason"):
                errors.append(f"{name}: {flag}: {kind} lacks its reason")
            continue
        if not mapped:
            errors.append(f"{name}: {flag}: {kind} must map to at least one command")
            continue
        if kind == "composed" and not entry.get("reason"):
            errors.append(f"{name}: {flag}: composed lacks its reason")
        new_cli = entry.get("new_cli", "")
        target = new_cli.split()[0] if new_cli else ""
        if not target:
            errors.append(f"{name}: {flag}: {kind} lacks its new_cli spelling")
        elif kind == "command_alias":
            expected = command_spelling(family, mapped[0], commands[mapped[0]])
            if not new_cli.startswith(expected):
                errors.append(f"{name}: {flag}: command_alias must spell '{expected}'")
        elif kind == "composed":
            reachable = {
                command: set(commands[command].get("options", {}))
                | set(commands[command].get("required_options", []))
                | shared
                for command in mapped
            }
            for token in new_cli.split():
                if token.startswith("--") and any(token not in options for options in reachable.values()):
                    errors.append(f"{name}: {flag}: composed option {token} is not accepted by every mapped command")
        elif target not in universe:
            errors.append(f"{name}: {flag}: new_cli target {target} is not a new-CLI option")
        else:
            for command in mapped:
                command_entry = commands[command]
                reachable = set(command_entry.get("options", {})) | set(command_entry.get("required_options", []))
                if target not in reachable and target not in shared:
                    errors.append(f"{name}: {flag}: {target} is not accepted by command {command}")


def expected_legacy_flags(family, legacy):
    """The legacy flag set a family claims: prefix matches plus the exact extras."""
    prefixes = family.get("legacy_flag_prefixes") or []
    extras = family.get("legacy_flag_extras") or []
    return {flag for flag in legacy if flag.startswith(tuple(prefixes))} | set(extras)


def family_flag_catalog(family, legacy, v2):
    """Select this family's declaration catalogue without widening other families."""
    catalog = family.get("legacy_flag_catalog", "legacy")
    if catalog == "legacy":
        return legacy
    if catalog == "v2" and v2 is not None:
        return v2
    raise ValueError(f"unknown or unavailable legacy flag catalogue: {catalog}")


def audit_shared_legacy_flags(name, family, legacy, families, errors, v2=None):
    """Audit the flags a family consumes through a shared slice.

    Shared flags do not take part in the exactly-one ownership audit: they are
    consumed by several families through the same slice, and each entry only
    records the new-CLI mapping and, when one exists, the family that claims
    the flag exclusively.
    """
    shared = family.get("shared_legacy_flags")
    if shared is None:
        return
    declarations = legacy
    if not isinstance(shared, dict):
        errors.append(f"{name}: shared_legacy_flags must be an object")
        return
    universe = command_option_universe(family)
    for flag, entry in sorted(shared.items()):
        # Shared slices may consume retired spellings from either parser
        # catalogue: a flag the v2 parser owned can still map onto a family
        # whose exclusive claims use the legacy catalogue.
        if flag not in legacy and flag not in (v2 or set()):
            errors.append(f"{name}: shared_legacy_flags {flag} is not a parser flag")
            continue
        if not isinstance(entry, dict) or not entry.get("new_cli") or not entry.get("role"):
            errors.append(f"{name}: shared_legacy_flags {flag} needs a new_cli spelling and a shared role")
            continue
        target = entry["new_cli"].split()[0] if entry["new_cli"] else ""
        if not target.startswith("--") or target not in universe:
            errors.append(f"{name}: shared_legacy_flags {flag} maps to {target}, not a new-CLI option of this family")
        owner = entry.get("owner")
        if owner is not None:
            owner_family = families.get(owner)
            if not isinstance(owner_family, dict):
                errors.append(f"{name}: shared_legacy_flags {flag} names unknown owner {owner}")
                continue
            owner_catalog = family_flag_catalog(owner_family, declarations, v2)
            if flag not in expected_legacy_flags(owner_family, owner_catalog):
                errors.append(f"{name}: shared_legacy_flags {flag} names owner {owner}, which does not claim it")


def audit_flag_ownership(families, legacy, errors, v2=None):
    """No legacy flag may be claimed by two families."""
    owners = {}
    for name, family in sorted(families.items()):
        if not isinstance(family, dict):
            continue
        catalog = family_flag_catalog(family, legacy, v2)
        for flag in sorted(expected_legacy_flags(family, catalog)):
            owners.setdefault(flag, []).append(name)
    for flag, claiming in sorted(owners.items()):
        if len(claiming) > 1:
            errors.append(f"legacy flag {flag} is claimed by multiple families: {', '.join(claiming)}")


def audit_shared_runtime_flags(ledger, families, legacy, v2, union_flags, tests, errors):
    """Audit the top-level runtime capabilities shared by every runtime family.

    A flag registered by the shared next runtime slice of every family that
    mounts it (for example --verbose) belongs to no single family catalogue,
    so the ledger records it top level: the parser spelling, the new-CLI
    mapping, the families that carry it and the oracle ctests that pin the
    behavior. Entries must not duplicate a family-exclusive legacy_flags
    claim. Returns the covered flags for the inventory audit.
    """
    entries = ledger.get("shared_runtime_flags")
    if not isinstance(entries, dict) or not entries:
        errors.append("shared_runtime_flags must be a non-empty object")
        return set()
    covered = set()
    for flag, entry in sorted(entries.items()):
        covered.add(flag)
        if flag not in union_flags:
            errors.append(f"shared_runtime_flags {flag} is not a parser flag")
        if not isinstance(entry, dict):
            errors.append(f"shared_runtime_flags {flag}: entry must be an object")
            continue
        if not str(entry.get("new_cli", "")).startswith("--"):
            errors.append(f"shared_runtime_flags {flag} needs a --spelled new_cli mapping")
        if not entry.get("role"):
            errors.append(f"shared_runtime_flags {flag} needs its shared role")
        mapped = entry.get("families")
        if not isinstance(mapped, list) or not mapped:
            errors.append(f"shared_runtime_flags {flag}: families must be a non-empty list")
        else:
            for name in mapped:
                if name not in families:
                    errors.append(f"shared_runtime_flags {flag}: unknown family {name}")
        oracle = entry.get("oracle_tests")
        if not isinstance(oracle, list) or not oracle:
            errors.append(f"shared_runtime_flags {flag}: oracle_tests must be a non-empty list")
        else:
            for test in oracle:
                if test not in tests:
                    errors.append(f"shared_runtime_flags {flag}: mapped oracle ctest does not exist: {test}")
        for name, family in sorted(families.items()):
            if not isinstance(family, dict):
                continue
            catalog = family_flag_catalog(family, legacy, v2)
            if flag in expected_legacy_flags(family, catalog):
                errors.append(f"shared_runtime_flags {flag} duplicates the exclusive claim of family {name}")
    return covered


def audit_flag_coverage(families, legacy, v2, union_flags, shared_runtime, errors):
    """The family ledgers plus the shared runtime flags must cover the parser inventory exactly."""
    covered = set(shared_runtime)
    for family in families.values():
        if not isinstance(family, dict):
            continue
        catalog = family_flag_catalog(family, legacy, v2)
        covered |= expected_legacy_flags(family, catalog)
        shared = family.get("shared_legacy_flags")
        if isinstance(shared, dict):
            covered |= set(shared)
    missing = sorted(union_flags - covered)
    stale = sorted(covered - union_flags)
    if missing:
        errors.append(f"{len(missing)} parser flags are referenced by no family ledger: {missing}")
    if stale:
        errors.append(f"{len(stale)} ledger flag references are not parser flags: {stale}")


def audit_interactions(name, family, errors):
    entries = family.get("interactions")
    if not isinstance(entries, list):
        errors.append(f"{name}: interactions must be a list")
        return
    ids = [entry.get("id") for entry in entries]
    if len(ids) != len(set(ids)):
        errors.append(f"{name}: interaction ids are not unique")
    required = family.get("required_interactions")
    if not isinstance(required, list):
        errors.append(f"{name}: required_interactions must be a list")
    else:
        missing = set(required) - set(ids)
        if missing:
            errors.append(f"{name}: missing required interactions: {sorted(missing)}")
    for entry in entries:
        identifier = entry.get("id")
        if not entry.get("legacy") or not entry.get("resolution"):
            errors.append(f"{name}: {identifier}: interaction needs legacy behavior and new-CLI resolution")
        tests = entry.get("oracle_tests")
        note = entry.get("coverage_note")
        if not isinstance(tests, list) or (not tests and not note):
            errors.append(f"{name}: {identifier}: interaction needs oracle_tests or a coverage_note")


def audit_references(name, family, tests, errors):
    referenced = set()
    for cname, command in family.get("commands", {}).items():
        for test in command.get("oracle_tests", []):
            referenced.add((cname, test))
    for entry in family.get("interactions", []):
        for test in entry.get("oracle_tests", []):
            referenced.add((entry.get("id"), test))
    error_tests = family.get("error_oracle_tests", [])
    if not isinstance(error_tests, list):
        errors.append(f"{name}: error_oracle_tests must be a list")
        error_tests = []
    for test in error_tests:
        referenced.add(("error_oracle_tests", test))
    for owner, test in sorted(referenced):
        if test not in tests:
            errors.append(f"{name}: {owner}: mapped oracle ctest does not exist: {test}")


def audit_qc_artifacts(name, family, errors):
    qc = family.get("qc_artifacts")
    if qc is None:
        return
    if not isinstance(qc, list) or not qc:
        errors.append(f"{name}: qc_artifacts must be a non-empty list when present")
        return
    suffixes = set()
    for artifact in qc:
        if not isinstance(artifact, dict) or not artifact.get("suffix") or not artifact.get("condition"):
            errors.append(f"{name}: qc artifact needs suffix and condition: {artifact}")
        elif artifact["suffix"] in suffixes:
            errors.append(f"{name}: duplicate qc artifact suffix {artifact['suffix']}")
        suffixes.add(artifact.get("suffix") if isinstance(artifact, dict) else None)


def audit_spec(source, name, family, tests, errors):
    status = family.get("status")
    if status not in STATUS_MARKERS:
        errors.append(f"{name}: status must be one of {sorted(STATUS_MARKERS)}, got {status}")
    command_root = family.get("command_root")
    if not isinstance(command_root, str) or not command_root or " " in command_root:
        errors.append(f"{name}: command_root must be a single word, got {command_root}")
    spec_path = family.get("spec")
    if not isinstance(spec_path, str) or not spec_path:
        errors.append(f"{name}: spec must name the family's spec document")
        return
    spec = source / spec_path
    if not spec.is_file():
        errors.append(f"{name}: spec file is missing: {spec_path}")
        return
    text = spec.read_text(encoding="utf-8")
    if status in STATUS_MARKERS and STATUS_MARKERS[status] not in text:
        errors.append(f"{name}: spec does not declare its {status} status")
    implementation = family.get("implementation_tests")
    if status in IMPLEMENTED_STATUSES and (not isinstance(implementation, list) or not implementation):
        errors.append(f"{name}: {status} status needs a non-empty implementation_tests list")
    if isinstance(implementation, list):
        for test in implementation:
            if test not in tests:
                errors.append(f"{name}: implementation ctest does not exist: {test}")
    commands = family.get("commands", {})
    if isinstance(command_root, str) and isinstance(commands, dict):
        for cname, command in commands.items():
            spelling = command_spelling(family, cname, command)
            for positional in command_positionals(command):
                if isinstance(positional, dict) and positional.get("name"):
                    argument = positional["name"]
                    spelling = f"{spelling} [{argument}]" if positional.get("optional") else f"{spelling} <{argument}>"
            if spelling not in text:
                errors.append(f"{name}: spec does not mention the command '{spelling}'")


def audit_family(source, name, family, legacy, tests, errors):
    audit_spec(source, name, family, tests, errors)
    audit_commands(name, family, errors)
    audit_legacy_flags(name, family, legacy, errors)
    audit_interactions(name, family, errors)
    audit_references(name, family, tests, errors)
    audit_qc_artifacts(name, family, errors)


def audit(source, build):
    ledger = json.loads((source / LEDGER_PATH).read_text(encoding="utf-8"))
    errors = []
    if ledger.get("schema_version") != 2:
        errors.append(f"schema_version must be 2, got {ledger.get('schema_version')}")
    families = ledger.get("families")
    if not isinstance(families, dict) or not families:
        errors.append("ledger must carry a non-empty top-level families object")
    if errors:
        raise AssertionError("CLI capability ledger audit failed:\n" + "\n".join(errors))
    tests = available_tests(build)
    v2, legacy, _ = parsed_flags(source)
    union_flags = v2 | legacy
    audit_flag_ownership(families, legacy, errors, v2)
    for name, family in families.items():
        if not isinstance(family, dict):
            errors.append(f"{name}: family must be an object")
            continue
        catalog = family_flag_catalog(family, legacy, v2)
        audit_shared_legacy_flags(name, family, legacy, families, errors, v2)
        audit_family(source, name, family, catalog, tests, errors)
    shared_runtime = audit_shared_runtime_flags(ledger, families, legacy, v2, union_flags, tests, errors)
    audit_flag_coverage(families, legacy, v2, union_flags, shared_runtime, errors)
    if errors:
        raise AssertionError("CLI capability ledger audit failed:\n" + "\n".join(errors))
    return ledger


def family_summary(family):
    flags = family["legacy_flags"]
    kinds = {}
    for entry in flags.values():
        kinds[entry["kind"]] = kinds.get(entry["kind"], 0) + 1
    oracle_tests = sorted(
        {test for command in family["commands"].values() for test in command["oracle_tests"]}
        | {test for entry in family["interactions"] for test in entry["oracle_tests"]}
        | set(family.get("error_oracle_tests", []))
    )
    return {
        "commands": len(family["commands"]),
        "legacy_flags": len(flags),
        "interactions": len(family["interactions"]),
        "oracle_tests": len(oracle_tests),
        "implementation_tests": len(family.get("implementation_tests", [])),
        "kinds": kinds,
    }


def main():
    parser = argparse.ArgumentParser(description="Audit the new-CLI capability ledger")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    args = parser.parse_args()
    ledger = audit(args.source.resolve(), args.build.resolve())
    totals = {"commands": 0, "legacy_flags": 0, "interactions": 0, "oracle_tests": 0, "implementation_tests": 0}
    for name, family in ledger["families"].items():
        summary = family_summary(family)
        for key in totals:
            totals[key] += summary[key]
        print(
            f"{name} family passed: status={family['status']}, {summary['commands']} commands, "
            f"{summary['legacy_flags']} legacy flags ({summary['kinds']}), {summary['interactions']} interactions, "
            f"{summary['oracle_tests']} oracle ctests, {summary['implementation_tests']} implementation ctests"
        )
    print(
        f"Capability ledger passed: {len(ledger['families'])} families, {totals['commands']} commands, "
        f"{totals['legacy_flags']} legacy flags, {len(ledger.get('shared_runtime_flags', {}))} shared runtime flags, "
        f"{totals['interactions']} interactions, "
        f"{totals['oracle_tests']} oracle ctests, {totals['implementation_tests']} implementation ctests"
    )


if __name__ == "__main__":
    try:
        main()
    except (AssertionError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
