#!/usr/bin/env python3
"""Check that direct project includes are covered by transitive target links.

Source paths map to the architecture-owned module targets by directory,
family, workflow membership, the six legacy per-source targets and the
linalg layer -- not by basename. The declared link graph is read from every
project-owned CMake file, including the real gcta64 composition, so
main.cpp is checked like any other translation unit.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*"([^"]+)"')
TARGET_LINK_RE = re.compile(r"\btarget_link_libraries\s*\(")

# Headers whose only same-stem sources live in more than one module, or
# whose implementation is split across sources, state their owner here.
HEADER_OWNERS = {
    "analysis/mendelian_randomization/MRAnalysis.h": {"gcta_analysis_mendelian_randomization"},
}

# These headers also provide macros, templates, or type aliases that do not
# require their implementation library. Only out-of-line symbol uses do.
HEADER_LINK_SYMBOLS = {
    # BlasIndex is an alias and potrf/potri/getrf/getri/geqrf/ormqr/gemv/gemm_call/syrk_call
    # are inline wrappers of the selected backend.
    "infra/numeric_backend.h": ("numeric_backend::dsyrk", "numeric_backend::dgemm", "numeric_backend::initialize"),
    "infra/matrix_inverse.h": ("matrix_operations::",),
    "analysis/grm/SparseGRM.h": ("read_sparse_grm",),
    "analysis/he/HERegression.h": ("he_regression::run", "he_regression::open_grm_inputs"),
}

# The per-source legacy targets kept out of the folded modules.
LEGACY_SOURCES = {
    "src/data/individual/GenotypeData.cpp": "genotypedata",
    "src/data/individual/GenotypeGRM.cpp": "genotypegrm",
    "src/data/individual/GenotypeMKL.cpp": "genotypemkl",
    "src/data/individual/GenotypeSummary.cpp": "genotypesummary",
    "src/data/individual/Geno.cpp": "geno",
    "src/data/individual/ReferenceData.cpp": "referencedata",
}

ANALYSIS_FAMILIES = (
    "cojo",
    "eqtl",
    "fastbat",
    "fastgwa",
    "grm",
    "he",
    "ld",
    "mendelian_randomization",
    "mlma",
    "pca",
    "population",
    "reml",
    "simulation",
)

# Workflow sources live in their family directories but compile into
# gcta_workflows. Keep in sync with src/analysis/CMakeLists.txt.
WORKFLOW_SOURCES = {
    "src/analysis/cojo/COJOWorkflow.cpp",
    "src/analysis/fastbat/MBATWorkflow.cpp",
    "src/analysis/fastbat/SBATWorkflow.cpp",
    "src/analysis/grm/GRMConstructionWorkflow.cpp",
    "src/analysis/grm/GRMWorkflow.cpp",
    "src/analysis/ld/LDWorkflow.cpp",
    "src/analysis/mlma/MLMAWorkflow.cpp",
    "src/analysis/pca/PCAdjustWorkflow.cpp",
    "src/analysis/pca/PCProjectWorkflow.cpp",
    "src/analysis/population/PopulationWorkflow.cpp",
    "src/analysis/reml/BivariateREMLWorkflow.cpp",
    "src/analysis/reml/SNPBLUPWorkflow.cpp",
    "src/analysis/reml/UnivariateREMLWorkflow.cpp",
    "src/analysis/simulation/GWASSimulationWorkflow.cpp",
}

LINALG_OPERATORS = {"src/linalg/BatchCG.cpp", "src/linalg/CovariateProjector.cpp"}


def module_for_source(relative):
    if relative == "src/main.cpp":
        return "gcta64"
    if relative in LEGACY_SOURCES:
        return LEGACY_SOURCES[relative]
    if relative in WORKFLOW_SOURCES:
        return "gcta_workflows"
    if relative in LINALG_OPERATORS:
        return "gcta_linalg"
    if relative.startswith("src/linalg/"):
        return "gcta_linalg_cpu"
    if relative.startswith("src/infra/"):
        return "gcta_infra"
    if relative.startswith("src/analysis/stat/"):
        return "gcta_stat"
    if relative.startswith("src/data/"):
        return "gcta_data"
    if relative.startswith("src/cli/"):
        return "gcta_cli"
    if relative.startswith("src/analysis/"):
        family = relative.split("/")[2]
        if family in ANALYSIS_FAMILIES:
            return f"gcta_analysis_{family}"
    raise ValueError(f"source not mapped to a module target: {relative}")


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
    library_sources = sorted(path for path in (source / "src").rglob("*") if path.suffix in (".cpp", ".c"))

    targets = {}
    for path in library_sources:
        targets[path] = module_for_source(path.relative_to(source).as_posix())
    return targets


def header_owners(source, targets):
    modules_by_stem = defaultdict(set)
    for path, module in targets.items():
        if module != "gcta64":
            modules_by_stem[path.stem].add(module)

    owners = {}
    headers = sorted((source / "include").rglob("*.h")) + sorted((source / "include").rglob("*.hpp"))
    for path in headers:
        relative = path.relative_to(source / "include").as_posix()
        if relative in HEADER_OWNERS:
            owners[relative] = HEADER_OWNERS[relative]
            continue
        candidates = modules_by_stem.get(path.stem)
        if candidates and len(candidates) > 1:
            raise ValueError(f"ambiguous implementation modules for {relative}: {sorted(candidates)}")
        if candidates:
            owners[relative] = candidates
    return owners, headers


def project_cmake_files(source):
    # The link graph lives in the root composition, the shared cmake modules
    # and the per-module src/**/CMakeLists.txt files. Third-party and build
    # trees are excluded by construction.
    cmake_files = [source / "CMakeLists.txt"]
    cmake_files.extend(sorted((source / "cmake").glob("*.cmake")))
    cmake_files.extend(sorted(path for path in (source / "src").rglob("CMakeLists.txt")))
    return cmake_files


def direct_links(source, targets):
    project_targets = set(targets.values())
    links = {target: set() for target in project_targets}
    for path in project_cmake_files(source):
        cmake = path.read_text(encoding="utf-8")
        for body in target_link_bodies(cmake):
            tokens = [token for token in re.split(r"[\s;]+", body.strip()) if token]
            if not tokens or tokens[0] not in project_targets:
                continue
            links[tokens[0]].update(token for token in tokens[1:] if token in project_targets)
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
    try:
        violations, target_count, header_count = audit(source)
    except ValueError as error:
        print(f"Include dependency audit failed: {error}", file=sys.stderr)
        return 1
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
