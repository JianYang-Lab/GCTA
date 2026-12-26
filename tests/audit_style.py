#!/usr/bin/env python3
"""Check the repository-wide style rules that clang-format and ruff do not cover."""

import argparse
import os
import pathlib
import re
import subprocess
import sys

CXX_SUFFIXES = (".c", ".cc", ".cpp", ".h", ".hpp")
HEADER_SUFFIXES = (".h", ".hpp")

STD_HEADERS = set(
    """
    algorithm any array atomic barrier bit bitset charconv chrono codecvt compare complex
    concepts condition_variable coroutine deque exception execution expected filesystem format
    forward_list fstream functional future initializer_list iomanip ios iosfwd iostream istream
    iterator latch limits list locale map memory memory_resource mutex new numbers numeric
    optional ostream queue random ranges ratio regex scoped_allocator semaphore set
    shared_mutex source_location span sstream stack stdexcept streambuf string string_view
    strstream syncstream system_error thread tuple type_traits typeindex typeinfo unordered_map
    unordered_set utility valarray variant vector version
    """.split()
)
C_HEADERS = set(
    """
    assert.h ctype.h errno.h float.h limits.h locale.h math.h setjmp.h signal.h stdarg.h
    stddef.h stdint.h stdio.h stdlib.h string.h time.h uchar.h wchar.h wctype.h inttypes.h
    stdbool.h stdalign.h stdnoreturn.h iso646.h
    """.split()
)
CXX_C_HEADERS = {
    "cassert": "assert.h",
    "cctype": "ctype.h",
    "cerrno": "errno.h",
    "cfloat": "float.h",
    "climits": "limits.h",
    "clocale": "locale.h",
    "cmath": "math.h",
    "csetjmp": "setjmp.h",
    "csignal": "signal.h",
    "cstdarg": "stdarg.h",
    "cstddef": "stddef.h",
    "cstdint": "stdint.h",
    "cstdio": "stdio.h",
    "cstdlib": "stdlib.h",
    "cstring": "string.h",
    "ctime": "time.h",
    "cuchar": "uchar.h",
    "cwchar": "wchar.h",
    "cwctype": "wctype.h",
    "cinttypes": "inttypes.h",
}
SYSTEM_HEADER_RE = re.compile(
    r"^(sys/[^/]+\.h|mach/[^/]+\.h|unistd\.h|fcntl\.h|dlfcn\.h|malloc\.h|cpuid\.h|io\.h|intrin\.h|"
    r"x86intrin\.h|arm_neon\.h|corecrt_math_defines\.h|windows\.h|pthread\.h|sched\.h)$"
)
INCLUDE_RE = re.compile(r'^(\s*)#\s*include\s*([<"])([^>"]+)([>"])(\s*//.*)?$')
THIRD_PARTY_PREFIXES = (
    "Eigen/",
    "Foundation/",
    "Metal/",
    "MetalPerformanceShaders/",
    "Sparse/",
    "boost/",
    "third_party/",
    "gsl/",
    "pgenlib",
    "pgenlib_ffi",
    "mkl_",
)
THIRD_PARTY_HEADERS = {
    "zlib.h",
    "zconf.h",
    "zstd.h",
    "sqlite3.h",
    "omp.h",
    "mkl.h",
    "cblas.h",
    "cblas_new.h",
    "clapack.h",
    "f77blas.h",
    "dcdflib.h",
    "lapack.h",
    "lapacke.h",
    "thread_api.h",
    "vDSP.h",
    "pgenlib_ffi_support.h",
    "cuda_runtime.h",
    "cublas_v2.h",
    "cusolverDn.h",
}
MKL_ORDER_PREINCLUDES = {"infra/numeric_backend.h", "infra/fortran_blas.h"}
# Specific (first, second) include pairs whose order a regression deliberately
# reverses: package consumers without -fopenmp may put <omp.h> before the header.
INCLUDE_ORDER_EXCEPTIONS = {("omp.h", "infra/numeric_backend.h")}
# The compiler's architecture macros, in the spellings of GCC, Clang and MSVC,
# for the two families the project distinguishes.
COMPILER_ARCHITECTURE_MACROS = (
    "__x86_64__",
    "__x86_64",
    "__amd64__",
    "__amd64",
    "_M_X64",
    "__i386__",
    "__i386",
    "_M_IX86",
    "_X86_",
    "__aarch64__",
    "__arm64__",
    "_M_ARM64EC",
    "_M_ARM64",
    "__arm__",
)
# Operating-system macros, the macros that select a math library and the
# compiler's architecture macros have no place in the shared platform code:
# CMake selects one implementation per axis value from the axis directories,
# and the architecture is a fact of the build, not an axis. The architecture
# header may only define GCTA_CPU_x86 (the legacy callers under src/analysis
# still test it), use its own GCTA_ARCH_* detection macros and test the
# compiler's macros through defined(); testing a CPU macro there would be a
# selection like anywhere else.
PLATFORM_MACRO_RE = re.compile(
    r"\b(__APPLE__|__MACH__|__linux__|__linux|__unix__|_WIN32|_WIN64|WIN32|"
    r"GCTA_CPU_x86|GCTA_CPU_ARM|GCTA_ARCH_\w+|EIGEN_USE_MKL_ALL|EIGEN_USE_BLAS|EIGEN_USE_MKL|"
    r"(?P<compiler_architecture>" + "|".join(COMPILER_ARCHITECTURE_MACROS) + r"))\b"
)
PLATFORM_ROOTS = ("src/infra/", "include/infra/", "src/linalg/", "include/linalg/")
# Test sources carry no preprocessor conditional at all: CMake selects the
# tests per platform and backend (tests/CMakeLists.txt), so a check that only
# one of them compiles is a test of that platform or backend under
# tests/platform/ or tests/backend/.
CONDITIONAL_DIRECTIVE_RE = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b")
AXIS_DIRECTORY_RE = re.compile(
    r"^(src/infra/os/[^/]+/|src/infra/backends/[^/]+/|include/infra/backends/[^/]+/|src/linalg/backends/[^/]+/)"
)
ARCHITECTURE_HEADER = "include/infra/architecture.h"
ARCHITECTURE_MACRO_RE = re.compile(r"\bGCTA_ARCH_\w+\b")
CPU_DEFINITION_RE = re.compile(r"^\s*#\s*define\s+GCTA_CPU_(x86|ARM)\b")
# defined(<compiler architecture macro>): the only use the architecture header
# makes of them.
ARCHITECTURE_TEST_RE = re.compile(r"\bdefined\s*\(\s*(?:" + "|".join(COMPILER_ARCHITECTURE_MACROS) + r")\s*\)")


def run_git(args):
    try:
        result = subprocess.run(["git", *args], capture_output=True, text=True, check=False)
    except OSError:
        return None
    if result.returncode != 0:
        return None
    return [line for line in result.stdout.splitlines() if line]


def tracked_files(paths, suffixes):
    files = run_git(["ls-files", "--", *paths])
    if files is None:
        files = []
        for base in paths:
            root = pathlib.Path(base)
            if root.is_file():
                files.append(str(root))
            elif root.is_dir():
                files.extend(str(path) for path in root.rglob("*") if path.is_file())
    return [path for path in files if path.endswith(suffixes) and not path.startswith(("third_party/", "build/"))]


def strip_cpp(text):
    """Blank out comments and string/character literals, preserving line count."""
    lines = []
    in_block = False
    for line in text.splitlines():
        out = []
        i = 0
        while i < len(line):
            if in_block:
                end = line.find("*/", i)
                if end < 0:
                    out.append(" " * (len(line) - i))
                    i = len(line)
                else:
                    out.append(" " * (end + 2 - i))
                    i = end + 2
                    in_block = False
                continue
            if line.startswith("//", i):
                out.append(" " * (len(line) - i))
                break
            if line.startswith("/*", i):
                in_block = True
                out.append("  ")
                i += 2
                continue
            char = line[i]
            if char in "\"'":
                quote = char
                j = i + 1
                while j < len(line):
                    if line[j] == "\\":
                        j += 2
                        continue
                    if line[j] == quote:
                        j += 1
                        break
                    j += 1
                out.append(" " * (j - i))
                i = j
                continue
            out.append(char)
            i += 1
        lines.append("".join(out))
    return lines


def brace_scope(lines):
    """Yield the scope active before each line: 'class', 'other' or None."""
    stack = []
    pending_class = False
    scopes = []
    for line in lines:
        scopes.append(stack[-1] if stack else None)
        if re.search(r"\b(class|struct|union)\b[^;]*$", line):
            pending_class = True
        for _index, char in enumerate(line):
            if char == ";":
                pending_class = False
            elif char == "{":
                stack.append("class" if pending_class else "other")
                pending_class = False
            elif char == "}":
                if stack:
                    stack.pop()
    return scopes


VIOLATIONS = 0


def report(path, line, message):
    global VIOLATIONS
    VIOLATIONS += 1
    print(f"{path}:{line}: {message}")


def check_clang_format(root, clang_format):
    files = tracked_files(["src", "include", "tests"], CXX_SUFFIXES)
    batch_size = 64
    for start in range(0, len(files), batch_size):
        batch = files[start : start + batch_size]
        result = subprocess.run(
            [clang_format, "--dry-run", "--Werror", "--style=file", *batch],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode == 0:
            continue
        matched = False
        for line in (result.stdout + result.stderr).splitlines():
            match = re.match(r"^(.*?):(\d+):\d+: (?:error|warning): (.*?)(?: \[-W.*\])?$", line)
            if match:
                report(match.group(1), match.group(2), match.group(3))
                matched = True
        if not matched:
            report("clang-format", 1, result.stderr.strip() or "clang-format failed")


def python_files():
    files = run_git(["ls-files", "--", "*.py"])
    if files is None:
        files = [
            str(path)
            for path in pathlib.Path(".").rglob("*.py")
            if not str(path).startswith(("third_party/", "build/", ".git/"))
        ]
    return [path for path in files if not path.startswith(("third_party/", "build/"))]


def check_ruff(root, ruff):
    files = python_files()
    if not files:
        return
    result = subprocess.run(
        [ruff, "format", "--check", *files],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        lines = (result.stdout + result.stderr).splitlines()
        matched = False
        for index, line in enumerate(lines):
            match = re.match(r"^Would reformat: (.+)$", line)
            if match:
                report(match.group(1), 1, "would be reformatted by ruff format")
                matched = True
                continue
            # Current ruff names the file only in the location line that follows
            # its heading: "unformatted: File would be reformatted" for a file
            # to reformat, "io:" or "invalid-syntax:" for a file it cannot read.
            match = re.match(r"^\s*--> (.*?):(\d+):\d+$", line)
            if match:
                heading = lines[index - 1] if index else ""
                if heading.startswith("unformatted: "):
                    heading = "would be reformatted by ruff format"
                report(match.group(1), match.group(2), heading or "ruff format failed")
                matched = True
        if not matched:
            report("ruff", 1, "\n".join(lines).strip() or "ruff format failed")
    result = subprocess.run(
        [ruff, "check", "--output-format", "concise", *files],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        lines = (result.stdout + result.stderr).splitlines()
        matched = False
        for line in lines:
            match = re.match(r"^(.*?):(\d+):\d+: (\w+) (.*)$", line)
            if match:
                report(match.group(1), match.group(2), f"{match.group(3)} {match.group(4)}")
                matched = True
        if not matched:
            report("ruff", 1, "\n".join(lines).strip() or "ruff check failed")


def check_pragma_omp(files):
    for path in files:
        lines = pathlib.Path(path).read_text(errors="replace").splitlines()
        for index, line in enumerate(lines):
            if not re.match(r"^\s*#\s*pragma\s+omp\b", line):
                continue
            if line != line.rstrip():
                report(path, index + 1, "trailing whitespace on #pragma omp")
            indent = re.match(r"^(\s*)", line).group(1)
            next_index = index + 1
            while next_index < len(lines) and not lines[next_index].strip():
                next_index += 1
            if next_index < len(lines):
                next_indent = re.match(r"^(\s*)", lines[next_index]).group(1)
                if next_indent != indent:
                    report(path, index + 1, "#pragma omp is not aligned with the following code")


def check_include_guards(files):
    for path in files:
        lines = pathlib.Path(path).read_text(errors="replace").splitlines()
        pragma_once = sum(1 for line in lines if re.match(r"^\s*#\s*pragma\s+once\b", line))
        if pragma_once != 1:
            report(path, 1, f"expected exactly one #pragma once, found {pragma_once}")
        for index, line in enumerate(lines):
            match = re.match(r"^\s*#\s*ifndef\s+([A-Za-z_]\w*_H(?:PP)?)\s*$", line)
            if not match:
                continue
            for following in lines[index + 1 : index + 4]:
                if re.match(r"^\s*#\s*define\s+" + re.escape(match.group(1)) + r"\s*$", following):
                    report(path, index + 1, "include guard uses #ifndef/#define instead of #pragma once")
                    break


def check_using_declarations(files):
    for path in files:
        text = pathlib.Path(path).read_text(errors="replace")
        lines = strip_cpp(text)
        for index, line in enumerate(lines, 1):
            for match in re.finditer(r"\busing\s+(namespace\s+\w+|(?:std|Eigen|boost)::[\w:]+)\s*;", line):
                report(path, index, f"using declaration is not allowed: {match.group(0).strip()}")


def check_leading_underscore_members(files):
    for path in files:
        lines = strip_cpp(pathlib.Path(path).read_text(errors="replace"))
        scopes = brace_scope(lines)
        for index, (line, scope) in enumerate(zip(lines, scopes, strict=False), 1):
            if scope != "class" or "(" in line:
                continue
            match = re.search(r"(?<![\w:])_[A-Za-z]\w*", line)
            if match:
                report(path, index, f"data member has a leading underscore: {match.group(0)}")


TYPE_PATTERN = (
    r"(?:const\s+)?(?:unsigned\s+|signed\s+)?"
    r"(?:int|double|float|bool|char|long|short|auto"
    r"|u?int\d+_t|size_t"
    r"|std::[A-Za-z_]\w*(?:\s*<[^{};]*>)?"
    r"|Eigen::[A-Za-z_]\w*(?:\s*<[^{};]*>)?"
    r"|(?:Vector|Matrix|Sparse)(?:\s*<[^{};]*>)?)"
)
DECLARATION_RE = re.compile(
    r"^\s*" + TYPE_PATTERN + r"(?=\s|[&*])\s*(?:const\s+)?[&*]*\s*([A-Za-z])\b(?=\s*[=;,){\[]|$)"
)
COMMA_DECLARATOR_RE = re.compile(r",\s*(?:const\s+)?([A-Za-z])\b(?=\s*[=;,)]|\s*$)")
SUFFIX_DECLARATION_RE = re.compile(
    r"^\s*" + TYPE_PATTERN + r"(?=\s|[&*])\s*(?:const\s+)?[&*]*\s*([A-Za-z]\w*_)(?=\s*[=;,){\[]|$)"
)


def declaration_segments(line):
    """Split a line at statement, block and parameter boundaries."""
    segments = [(0, "statement")]
    parens = 0
    angles = 0
    for index, char in enumerate(line):
        if char == "<":
            angles += 1
        elif char == ">":
            angles = max(0, angles - 1)
        elif char == "(":
            parens += 1
            segments.append((index + 1, "parameter"))
        elif char == ")":
            parens = max(0, parens - 1)
        elif char == "," and parens > 0 and angles == 0:
            segments.append((index + 1, "parameter"))
        elif char in "{};":
            segments.append((index + 1, "statement"))
    return segments


def check_names(files):
    for path in files:
        lines = strip_cpp(pathlib.Path(path).read_text(errors="replace"))
        scopes = brace_scope(lines)
        for index, (line, scope) in enumerate(zip(lines, scopes, strict=False), 1):
            match = re.search(r"\b(temp|tmp)(?:_\d+|\d+)?\b", line)
            if match:
                report(path, index, f"temporary name is not allowed: {match.group(0)}")
            for start, _kind in declaration_segments(line):
                match = DECLARATION_RE.match(line[start:])
                if not match:
                    if scope != "class":
                        match = SUFFIX_DECLARATION_RE.match(line[start:])
                        if match:
                            report_underscore_suffix(path, index)
                    continue
                name = match.group(1)
                if name not in ("i", "j", "k"):
                    report(path, index, f"single-letter declaration is not allowed: {name}")
            # Second and later declarators of a comma list (`int k = i, l = 0`
            # or a for-init clause); commas inside call arguments are uses.
            if line.lstrip().startswith("#"):
                continue
            for_init = None
            for_match = re.search(r"\bfor\s*\(", line)
            if for_match:
                semi = line.find(";", for_match.end())
                for_init = (for_match.end(), semi if semi >= 0 else len(line))
            depth = 0
            for pos, char in enumerate(line):
                if char == "(":
                    depth += 1
                    continue
                if char == ")":
                    depth = max(0, depth - 1)
                    continue
                if char != ",":
                    continue
                in_for_init = for_init is not None and for_init[0] <= pos < for_init[1]
                if depth != 0 and not (in_for_init and depth == 1):
                    continue
                match = COMMA_DECLARATOR_RE.match(line, pos)
                if match:
                    name = match.group(1)
                    if name not in ("i", "j", "k"):
                        report(path, index, f"single-letter declaration is not allowed: {name}")


def report_underscore_suffix(path, line):
    report(
        path,
        line,
        "local variable or parameter ends with an underscore; the suffix is reserved for data members",
    )


def check_loop_condition_casts(files):
    for path in files:
        text = "\n".join(strip_cpp(pathlib.Path(path).read_text(errors="replace")))
        for match in re.finditer(r"\bfor\s*\(", text):
            header_start = match.end()
            depth = 1
            index = header_start
            while index < len(text) and depth:
                if text[index] == "(":
                    depth += 1
                elif text[index] == ")":
                    depth -= 1
                index += 1
            if depth:
                continue
            header = text[header_start : index - 1]
            segments = []
            segment_start = 0
            depth = 0
            for position, char in enumerate(header):
                if char == "(":
                    depth += 1
                elif char == ")":
                    depth -= 1
                elif char == ";" and depth == 0:
                    segments.append(header[segment_start:position])
                    segment_start = position + 1
            segments.append(header[segment_start:])
            if len(segments) < 3:
                continue
            if re.search(r"\bstatic_cast\s*<", segments[1]):
                line = text.count("\n", 0, match.start()) + 1
                report(
                    path,
                    line,
                    "loop condition must not contain a static_cast; hoist the bound into a named count",
                )


def is_third_party(header):
    if header.startswith(THIRD_PARTY_PREFIXES) or header in THIRD_PARTY_HEADERS:
        return True
    if header in CXX_C_HEADERS or header in STD_HEADERS or header in C_HEADERS:
        return False
    if SYSTEM_HEADER_RE.match(header):
        return False
    if header.startswith(("analysis/", "cli/", "data/", "infra/")):
        return False
    return True


def include_group(header, own):
    if own and header == own:
        return 0
    if header.startswith("analysis/"):
        return 1
    if header.startswith("cli/"):
        return 2
    if header.startswith("data/"):
        return 3
    if header.startswith("infra/"):
        return 4
    if is_third_party(header):
        return 5
    return 6


def own_header(path):
    if path.startswith("src/") and path.endswith(".cpp"):
        relative = path[len("src/") : -len(".cpp")] + ".h"
        if pathlib.Path("include", relative).exists():
            return relative
    return None


def check_file_names(files):
    for path in files:
        if not path.startswith(("src/", "include/")):
            continue
        stem = pathlib.Path(path).stem
        if not stem[:1].islower():
            continue
        if path.startswith(("src/infra/", "include/infra/")):
            continue
        if stem in {"main", "acat"}:
            continue
        if path.startswith("tests/") and stem.endswith("_test"):
            continue
        report(path, 1, f"naming rule: lowercase file stem '{stem}' is not an allowed utility file")


def check_platform_macros(files):
    for path in files:
        if not path.startswith(PLATFORM_ROOTS) or AXIS_DIRECTORY_RE.match(path):
            continue
        lines = strip_cpp(pathlib.Path(path).read_text(errors="replace"))
        for index, line in enumerate(lines, 1):
            if path == ARCHITECTURE_HEADER:
                # The header that detects the architecture: blank out what it
                # is allowed to contain, then check what remains like any file.
                line = ARCHITECTURE_TEST_RE.sub("defined()", line)
                line = CPU_DEFINITION_RE.sub("#define", line)
                line = ARCHITECTURE_MACRO_RE.sub("architecture", line)
            match = PLATFORM_MACRO_RE.search(line)
            if not match:
                continue
            if match.group("compiler_architecture"):
                report(
                    path,
                    index,
                    f"{match.group(1)} tests the CPU architecture outside {ARCHITECTURE_HEADER}, "
                    "the one header that detects it (docs/development/dev.md)",
                )
            else:
                report(
                    path,
                    index,
                    f"{match.group(1)} selects a platform axis outside the axis directories; "
                    "CMake selects the implementation (docs/development/dev.md)",
                )


def check_test_conditionals(files):
    for path in files:
        if not path.startswith("tests/"):
            continue
        for index, line in enumerate(strip_cpp(pathlib.Path(path).read_text(errors="replace")), 1):
            if CONDITIONAL_DIRECTIVE_RE.match(line):
                report(
                    path,
                    index,
                    "conditional compilation is not allowed in a test; CMake selects the source per "
                    "platform and backend (docs/development/dev.md)",
                )


def check_include_groups(files):
    for path in files:
        lines = pathlib.Path(path).read_text(errors="replace").splitlines()
        own = own_header(path)
        depth = 0
        includes = []
        for index, line in enumerate(lines):
            stripped = line.strip()
            if re.match(r"#\s*(if|ifdef|ifndef)\b", stripped):
                depth += 1
                continue
            if re.match(r"#\s*endif\b", stripped):
                depth -= 1
                continue
            if re.match(r"#\s*(else|elif)\b", stripped):
                continue
            match = INCLUDE_RE.match(line)
            if match and depth == 0:
                includes.append((index, match.group(3), include_group(match.group(3), own)))
        if own and any(header == own for _, header, _ in includes):
            first = next(
                (
                    (index, header)
                    for index, header, _ in includes
                    if header == own or header not in MKL_ORDER_PREINCLUDES
                ),
                None,
            )
            if first and first[1] != own:
                report(path, first[0] + 1, f"own header {own} must come first, found {first[1]}")
        for (first_index, first_header, first_group), (second_index, second_header, second_group) in zip(
            includes, includes[1:], strict=False
        ):
            if second_group < first_group:
                if first_header in MKL_ORDER_PREINCLUDES and second_group == 0:
                    continue
                if (first_header, second_header) in INCLUDE_ORDER_EXCEPTIONS:
                    continue
                report(
                    path,
                    second_index + 1,
                    f"{second_header} (group {second_group}) follows {first_header} (group {first_group})",
                )
            elif second_group > first_group:
                between = lines[first_index + 1 : second_index]
                if any(INCLUDE_RE.match(line) for line in between):
                    report(path, second_index + 1, "includes from different groups are interleaved")
                elif sum(1 for line in between if not line.strip()) != 1:
                    report(path, second_index + 1, "include groups must be separated by exactly one blank line")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default=".", help="repository root")
    parser.add_argument("--clang-format", default="clang-format")
    parser.add_argument("--ruff", default="ruff")
    args = parser.parse_args()
    root = pathlib.Path(args.source).resolve()
    os.chdir(root)
    cxx_files = tracked_files(["src", "include", "tests"], CXX_SUFFIXES)
    header_files = [path for path in cxx_files if path.endswith(HEADER_SUFFIXES)]

    check_clang_format(root, args.clang_format)
    check_ruff(root, args.ruff)
    check_pragma_omp(cxx_files)
    check_include_guards(header_files)
    check_using_declarations(cxx_files)
    check_leading_underscore_members(header_files)
    check_names(cxx_files)
    check_loop_condition_casts(cxx_files)
    check_file_names(cxx_files)
    check_platform_macros(cxx_files)
    check_test_conditionals(cxx_files)
    check_include_groups(cxx_files)
    return 1 if VIOLATIONS else 0


if __name__ == "__main__":
    sys.exit(main())
