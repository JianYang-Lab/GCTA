#!/usr/bin/env python3
"""Check that direct project includes are covered by transitive target links.

Source paths map to the architecture-owned module targets by directory,
family, workflow membership, the six legacy per-source targets and the
linalg layer -- not by basename. The declared link graph is read from every
project-owned CMake file, including the real gcta composition, so
main.cpp is checked like any other translation unit.

Calls into the inline wrappers of the math backend are held to the same
standard: the translation unit's target must link gcta::math_abi, which
carries the backend's headers, definitions and library.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*"([^"]+)"')
TARGET_LINK_RE = re.compile(r"\btarget_link_libraries\s*\(")
MODULE_CALL_RE = re.compile(r"^\s*gcta_add_module\(\s*(\w+)", re.MULTILINE)
FOREACH_RE = re.compile(r"^\s*foreach\(\s*(\w+)\s+([^)]*)\)", re.MULTILINE)

# Headers whose only same-stem sources live in more than one module, or
# whose implementation is split across sources, state their owner here.
HEADER_OWNERS = {
    "analysis/mendelian_randomization/MRAnalysis.h": {"gcta_analysis_mendelian_randomization"},
}

# The link seam of the math backend (cmake/GCTAPlatform.cmake) and the
# module helper whose targets link it.
MATH_ABI = "gcta::math_abi"
MODULE_HELPER = "gcta_add_module"

# The inline wrappers of infra/numeric_backend.h call the selected backend's
# BLAS/LAPACK routines directly. A translation unit that calls one needs what
# gcta::math_abi carries, not gcta_infra, whose archive holds only the
# out-of-line entry points. The wrappers also arrive through other headers,
# so the calls are read from the translation unit, not from an include line.
INLINE_BACKEND_SYMBOLS = (
    "numeric_backend::potrf",
    "numeric_backend::potri",
    "numeric_backend::getrf",
    "numeric_backend::getri",
    "numeric_backend::geqrf",
    "numeric_backend::ormqr",
    "numeric_backend::syevd",
    "numeric_backend::syevd_2stage",
    "numeric_backend::syevd_float",
    "numeric_backend::syevd_2stage_float",
    "numeric_backend::gemv",
    "numeric_backend::gemm_call",
    "numeric_backend::syrk_call",
    "numeric_backend::cast_double_to_float",
    "numeric_backend::ScopedSingleThreadBlas",
)

# These headers also provide macros, templates, or type aliases that do not
# require their implementation library. Only out-of-line symbol uses do.
HEADER_LINK_SYMBOLS = {
    # BlasIndex is an alias and the INLINE_BACKEND_SYMBOLS wrappers are inline,
    # so only the entry points of gcta_infra tie a caller to that archive.
    "infra/numeric_backend.h": (
        "numeric_backend::dsyrk",
        "numeric_backend::dgemm",
        "numeric_backend::initialize",
        "numeric_backend::set_num_threads",
    ),
    "infra/matrix_inverse.h": ("matrix_operations::", "square_matrix_inverse"),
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

LINALG_OPERATORS = {
    "src/linalg/BackendDispatch.cpp",
    "src/linalg/BatchCG.cpp",
    "src/linalg/CovariateProjector.cpp",
}


def module_for_source(relative):
    if relative == "src/main.cpp":
        return "gcta"
    if relative in LEGACY_SOURCES:
        return LEGACY_SOURCES[relative]
    if relative in WORKFLOW_SOURCES:
        return "gcta_workflows"
    if relative in LINALG_OPERATORS:
        return "gcta_linalg"
    if relative.startswith("src/linalg/backends/cuda/"):
        return "gcta_linalg_cuda"
    if relative.startswith("src/linalg/backends/metal/"):
        return "gcta_linalg_metal"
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


def function_body(text, name):
    """The body of the CMake function <name>, or None when it is not defined."""
    match = re.search(rf"^\s*function\(\s*{name}\b[^)]*\)(.*?)^\s*endfunction\(\s*\)", text, re.DOTALL | re.MULTILINE)
    return match.group(1) if match else None


def foreach_lists(text):
    """Map each foreach() variable of a CMake file to its literal list."""
    lists = {}
    for match in FOREACH_RE.finditer(text):
        items = [item for item in re.split(r"[\s;]+", match.group(2).strip()) if item]
        if items and items[0] != "IN" and all("$" not in item for item in items):
            lists[match.group(1)] = items
    return lists


def source_targets(source):
    library_sources = sorted(
        path for path in (source / "src").rglob("*") if path.suffix in (".cpp", ".c", ".cu", ".mm")
    )

    targets = {}
    for path in library_sources:
        targets[path] = module_for_source(path.relative_to(source).as_posix())
    return targets


def header_owners(source, targets):
    modules_by_stem = defaultdict(set)
    for path, module in targets.items():
        if module != "gcta":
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


def math_abi_targets(source):
    """The targets that compile their sources against gcta::math_abi.

    Every module gets it from gcta_add_module, whose definition must still
    link it. The other targets name it in their own target_link_libraries
    call, where the target may be the variable of a foreach() loop over a
    literal list, as for the linalg pair.
    """
    targets = set()
    for path in project_cmake_files(source):
        cmake = path.read_text(encoding="utf-8")
        helper = function_body(cmake, MODULE_HELPER)
        if helper is not None:
            if not any(MATH_ABI in body.split() for body in target_link_bodies(helper)):
                raise ValueError(f"{MODULE_HELPER} no longer links {MATH_ABI}")
            cmake = cmake.replace(helper, "")
        targets.update(MODULE_CALL_RE.findall(cmake))
        lists = foreach_lists(cmake)
        for body in target_link_bodies(cmake):
            tokens = [token for token in re.split(r"[\s;]+", body.strip()) if token]
            if MATH_ABI not in tokens:
                continue
            variable = re.fullmatch(r"\$\{(\w+)\}", tokens[0])
            if variable:
                names = lists.get(variable.group(1))
                if names is None:
                    raise ValueError(f"cannot resolve the target '{tokens[0]}' that links {MATH_ABI} in {path.name}")
            else:
                names = [tokens[0]]
            targets.update(names)
    return targets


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
    math_abi = math_abi_targets(source)
    violations = []

    for path, target in targets.items():
        relative = path.relative_to(source)
        text = path.read_text(encoding="utf-8")
        wrapper = next((symbol for symbol in INLINE_BACKEND_SYMBOLS if symbol in text), None)
        if wrapper and target not in math_abi:
            violations.append(
                (
                    relative,
                    text.count("\n", 0, text.index(wrapper)) + 1,
                    f"target '{target}' calls {wrapper}, but does not link {MATH_ABI}, "
                    "which carries the backend's headers, definitions and library",
                )
            )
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
                violations.append(
                    (
                        relative,
                        line_number,
                        f"target '{target}' includes '{include}', but its link closure contains none of: "
                        f"{', '.join(required_targets)}",
                    )
                )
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
    for relative, line_number, message in violations:
        print(f"{relative}:{line_number}: {message}", file=sys.stderr)
    if violations:
        print(f"Include dependency audit failed: {len(violations)} violation(s)", file=sys.stderr)
        return 1
    print(f"Include dependency audit passed: {target_count} translation units, {header_count} headers")
    return 0


if __name__ == "__main__":
    sys.exit(main())
