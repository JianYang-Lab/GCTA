#!/usr/bin/env python3
"""Check that direct project includes are covered by transitive target links."""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*"([^"]+)"')
TARGET_LINK_RE = re.compile(r"\btarget_link_libraries\s*\(")

HEADER_OWNERS = {
    "analysis/mendelian_randomization/MRAnalysis.h": {"mroptions", "mtcojo", "gsmr"},
}

# These headers also provide macros, templates, or type aliases that do not
# require their implementation library. Only out-of-line symbol uses do.
HEADER_LINK_SYMBOLS = {
    "infra/numeric_backend.h": ("numeric_backend::",),
    "infra/matrix_inverse.h": ("matrix_operations::",),
    "analysis/grm/SparseGRM.h": ("read_sparse_grm",),
    "analysis/he/HERegression.h": ("he_regression::run", "he_regression::open_grm_inputs"),
}


def target_link_bodies(text):
    for match in TARGET_LINK_RE.finditer(text):
        depth = 1
        index = match.end()
        while index < len(text) and depth:
            if text[index] == "(":
                depth += 1
            elif text[index] == ")":
                depth -= 1
            index += 1
        if depth:
            raise ValueError("unterminated target_link_libraries call")
        body = text[match.end() : index - 1]
        body = re.sub(r"(?m)#.*$", "", body)
        yield body


def source_targets(source):
    library_sources = sorted((source / "src").rglob("*.cpp"))
    library_sources = [path for path in library_sources if path.name != "main.cpp"]
    library_sources.append(source / "src/analysis/fastbat/acat.c")

    targets = {}
    for path in library_sources:
        target = path.stem.lower()
        if target in targets.values():
            raise ValueError(f"duplicate per-source target name: {target}")
        targets[path] = target
    targets[source / "src/main.cpp"] = "gcta64"
    return targets


def header_owners(source, targets):
    sources_by_stem = defaultdict(list)
    for path, target in targets.items():
        if target != "gcta64":
            sources_by_stem[path.stem].append(target)

    owners = {}
    headers = sorted((source / "include").rglob("*.h")) + sorted((source / "include").rglob("*.hpp"))
    for path in headers:
        relative = path.relative_to(source / "include").as_posix()
        if relative in HEADER_OWNERS:
            owners[relative] = HEADER_OWNERS[relative]
            continue
        candidates = sorted(set(sources_by_stem.get(path.stem, [])))
        if len(candidates) > 1:
            raise ValueError(f"ambiguous implementation targets for {relative}: {candidates}")
        if candidates:
            owners[relative] = {candidates[0]}
    return owners, headers


def project_cmake_files(source):
    # The link graph may be split between the root and extracted modules.
    # Scan every project-owned CMake file; third_party and build trees are
    # excluded by construction.
    cmake_files = [source / "CMakeLists.txt"]
    cmake_files.extend(sorted((source / "cmake").glob("*.cmake")))
    cmake_files.extend(sorted(path for path in (source / "src").rglob("CMakeLists.txt")))
    return cmake_files


def direct_links(source, targets):
    library_targets = {target for target in targets.values() if target != "gcta64"}
    project_targets = library_targets | {"gcta64"}
    links = {target: set() for target in project_targets}
    for path in project_cmake_files(source):
        cmake = path.read_text(encoding="utf-8")
        for body in target_link_bodies(cmake):
            tokens = [token for token in re.split(r"[\s;]+", body.strip()) if token]
            if not tokens or tokens[0] not in project_targets:
                continue
            links[tokens[0]].update(token for token in tokens[1:] if token in project_targets)
    links["gcta64"].update(library_targets)
    return links


def link_closure(target, links):
    seen = set()
    pending = list(links[target])
    while pending:
        dependency = pending.pop()
        if dependency in seen:
            continue
        seen.add(dependency)
        pending.extend(links[dependency] - seen)
    return seen


def audit(source):
    targets = source_targets(source)
    owners, headers = header_owners(source, targets)
    links = direct_links(source, targets)
    closures = {target: link_closure(target, links) for target in links}
    violations = []

    for path, target in targets.items():
        text = path.read_text(encoding="utf-8")
        for line_number, line in enumerate(text.splitlines(), start=1):
            match = INCLUDE_RE.match(line)
            if not match:
                continue
            include = match.group(1)
            header = source / "include" / include
            if not header.is_file():
                continue
            required_symbols = HEADER_LINK_SYMBOLS.get(include)
            if required_symbols and not any(symbol in text for symbol in required_symbols):
                continue
            required_targets = owners.get(include)
            if not required_targets or target in required_targets:
                continue
            if required_targets.isdisjoint(closures[target]):
                violations.append((path, line_number, target, include, sorted(required_targets)))
    return violations, len(targets), len(headers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    args = parser.parse_args()
    source = args.source.resolve()
    violations, target_count, header_count = audit(source)
    for path, line_number, target, include, required_targets in violations:
        print(
            f"{path.relative_to(source)}:{line_number}: target '{target}' includes '{include}', "
            f"but its link closure contains none of: {', '.join(required_targets)}",
            file=sys.stderr,
        )
    if violations:
        print(f"Include dependency audit failed: {len(violations)} violation(s)", file=sys.stderr)
        return 1
    print(f"Include dependency audit passed: {target_count} translation units, {header_count} headers")
    return 0


if __name__ == "__main__":
    sys.exit(main())
