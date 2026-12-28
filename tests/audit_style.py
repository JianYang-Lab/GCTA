#!/usr/bin/env python3
"""Check the repository-wide style rules that clang-format and ruff do not cover."""

import argparse
import contextlib
import io
import os
import pathlib
import re
import subprocess
import sys
import tempfile

CXX_SUFFIXES = (".c", ".cc", ".cpp", ".h", ".hpp")
HEADER_SUFFIXES = (".h", ".hpp")
# Dedicated suffix set for the platform/architecture/SIMD audit ONLY. It covers
# Metal/CUDA sources, C++ variants and fragment headers so arch code cannot hide
# behind an extension, without pulling .mm/.cu/.inc files into clang-format,
# include-group or naming checks.
ARCH_AUDIT_SUFFIXES = (
    ".c",
    ".cc",
    ".cpp",
    ".cxx",
    ".c++",
    ".m",
    ".mm",
    ".cu",
    ".cuh",
    ".h",
    ".hh",
    ".hpp",
    ".hxx",
    ".h++",
    ".inc",
    ".inl",
    ".ipp",
    ".tpp",
)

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
# Matched on comment-stripped lines (literals preserved), so trailing
# /* comments */ cannot hide an intrinsic header include.
INCLUDE_COMMENT_FREE_RE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)([>"])\s*$')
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
# Fixed CPU-family, endianness and special legacy spellings from GCC, Clang and
# MSVC, complemented below by compiler target-feature macro families. Raw
# compiler target macros are tested only in include/infra/architecture.h.
COMPILER_ARCHITECTURE_MACROS = (
    "__x86_64__",
    "__x86_64",
    "__amd64__",
    "__amd64",
    "_M_X64",
    "_M_AMD64",
    "__i386__",
    "__i386",
    "_M_IX86",
    "_M_IX86_FP",
    "_X86_",
    "__aarch64__",
    "__arm64__",
    "__arm64",
    "_M_ARM64EC",
    "_M_ARM64",
    "__arm__",
    "_M_ARM",
    "__ARM_NEON",
    "__ARM_NEON__",
    "__ARM_FEATURE_CRYPTO",
    "__SSE4_1",  # legacy get_ss_evar() spelling, without trailing underscores
    "__BYTE_ORDER__",
)

# Compiler target-feature macro families (inner regex alternatives, all using
# non-capturing groups and reserved compiler-macro namespaces). These cover the
# whole AVX/AVX512, SSE, AMX, FMA, BMI, ARM_FEATURE_ etc. families rather than a
# name-by-name list that misses new ISA subsets such as __AVX512BW__ or __FMA__.
_COMPILER_TARGET_FAMILIES = (
    r"__AVX\w*__",
    r"__AMX\w*__",
    r"__(?:SSSE|SSE)\w*__",
    r"__MMX\w*__",
    r"__FMA\w*__",
    r"__BMI\w*__",
    r"__POPCNT\w*__",
    r"__LZCNT\w*__",
    r"__XSAVE\w*__",
    r"__3dNOW\w*__",
    r"__PCLMUL\w*__",
    r"__VAES\w*__",
    r"__AES\w*__",
    r"__SHA\w*__",
    r"__MOVDIR\w*__",
    r"__CET\w*__",
    r"__(?:ABM|TBM|XOP|PREFETCHW|ADX|GFNI|RDPID|RDRND|RDSEED|MOVBE|CLWB|CLFLUSHOPT"
    r"|WBNOINVD|FSGSBASE|INVPCID|PCOMMIT|PKU|OSPKE|IBT|SHSTK|LWP|MWAITX|PTWRITE"
    r"|UINTR|SM3|SM4)__",
    r"__ARM_NEON\w*",
    r"__ARM_FEATURE_\w+",
    r"__ARM_ARCH\w*",
    r"__ARM_FP\w*",
    r"__AARCH64\w*",
    r"__ORDER_\w+_ENDIAN__",
)
_EXPLICIT_ARCH_PATTERN = "|".join(sorted(COMPILER_ARCHITECTURE_MACROS, key=len, reverse=True))
_RAW_TARGET_PATTERN = "(?:" + _EXPLICIT_ARCH_PATTERN + "|" + "|".join(_COMPILER_TARGET_FAMILIES) + ")"
RAW_COMPILER_TARGET_RE = re.compile(r"\b" + _RAW_TARGET_PATTERN + r"\b")

# OS and math-library macros select implementations from the OS/backend axis
# directories (or the combination table), never in shared infra/linalg code.
OS_MATH_MACRO_RE = re.compile(
    r"\b(__APPLE__|__MACH__|__linux__|__linux|__unix__|_WIN32|_WIN64|WIN32|"
    r"EIGEN_USE_MKL_ALL|EIGEN_USE_BLAS|EIGEN_USE_MKL)\b"
)
# Project CPU/ISA feature macros (0/1 macros from architecture.h). On
# preprocessor directive lines they are macro conditions/definitions/aliases;
# outside preprocessor lines ordinary C++ identifiers such as a variable named
# GCTA_CPU_count are not treated as macros.
ARCH_FEATURE_MACRO_RE = re.compile(r"\bGCTA_(?:ARCH|CPU|SIMD|ISA)_\w+\b")
ARCH_DIRECTIVE_MACRO_RE = re.compile(r"\b(?:GCTA_(?:ARCH|CPU|SIMD|ISA)_\w+|" + _RAW_TARGET_PATTERN + r")\b")

PLATFORM_ROOTS = ("src/infra/", "include/infra/", "src/linalg/", "include/linalg/")
CONDITIONAL_DIRECTIVE_RE = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b")
AXIS_DIRECTORY_RE = re.compile(
    r"^(src/infra/os/[^/]+/|src/infra/backends/[^/]+/|include/infra/backends/[^/]+/|src/linalg/backends/[^/]+/)"
)
ARCHITECTURE_HEADER = "include/infra/architecture.h"
ARCH_SOURCE_DIR = "src/infra/arch"
ARCH_SOURCE_ROOT = "src/infra/arch/"
ARCH_CMAKE_FILE = "src/infra/CMakeLists.txt"
ARCH_CMAKE_LIST_VAR = "gcta_arch_sources"
ARCH_MODULE_TARGET = "gcta_infra"
ARCH_LITERAL_SOURCE_RE = re.compile(r"^arch/[A-Za-z0-9_]+\.cpp$")
ARCH_CMAKE_REF_RE = re.compile(r"(?:\binfra/arch/|\barch/[A-Za-z0-9_]+\.cpp\b)")

# In architecture.h raw compiler target macros (plus __linux__/_WIN64/_MSC_VER
# platform/compiler tags used by ISA guards) are allowed via defined(...), not as
# bare tokens; bare endian values are allowed for the endianness comparison.
ARCHITECTURE_TEST_RE = re.compile(r"\bdefined\s*\(\s*(?:" + _RAW_TARGET_PATTERN + r"|__linux__|_WIN64|_MSC_VER)\s*\)")
HAS_ATTRIBUTE_TEST_RE = re.compile(r"\b__has_attribute\s*\(\s*target(?:_clones)?\s*\)")
ARCH_ENDIAN_VALUE_RE = re.compile(r"\b(?:__BYTE_ORDER__|__ORDER_LITTLE_ENDIAN__)\b")

SIMD_HEADER_RE = re.compile(r"(?:[a-z0-9_]*intrin|arm_neon|arm_sve|arm_sme|riscv_vector|mm_malloc)\.h")
_NEON_LANE = r"(?:u(?:8|16|32|64)|s(?:8|16|32|64)|p(?:8|16|64|128)|f(?:16|32|64)|bf16|b(?:8|16|32|64)|mfp?8)"
# One combined construct pattern so a source line yields at most one SIMD/ISA
# construct report (keeping exact line-level expectations unambiguous). NEON
# intrinsic names require a real NEON lane-type suffix before `(`: verified to
# cover every v* intrinsic in Clang's <arm_neon.h> while not matching vget()/vadd().
_SIMD_ISA_PATTERNS = (
    r"\b_mm(?:64|128|256|512)?_[A-Za-z0-9_]+\s*\(",
    r"\b__builtin_(?:ia32|neon|arm)_\w+\s*\(",
    r"\b_(?:tzcnt|lzcnt|blsr|blsmsk|blsi|andn|rorx|sarx|shlx|shrx|mulx|pdep|pext|addcarry|subborrow)"
    r"_u(?:32|64)\s*\(",
    r"\b_{1,2}popcnt(?:16|32|64)?\s*\(",
    r"\b_BitScan\w*\s*\(",
    r"\b(?:poly(?:8|16|64)|poly\d+x\d+(?:x[234])?|(?:u?int|float|bfloat)\d+x\d+(?:x[234])?)_t\b",
    r"\b__m(?:64|128|256|512)(?:d|i|h|bf16)?\b|\b__mmask(?:8|16|32|64)\b",
    r"\bv[A-Za-z0-9_]*_" + _NEON_LANE + r"(?:_(?:" + _NEON_LANE + r"|fpm))*(?:_x[234])?\s*\(",
    r"\b__attribute__\s*\(\s*\([^)]*?\btarget(?:_clones)?\s*\(",
    r"\[\[\s*(?:gnu::)?target(?:_clones)?\s*\(",
    r"^\s*#\s*pragma\s+(?:(?:GCC|clang|intel)\s+(?:target|attribute)\b|target\b)",
    r"\btarget_clones\b",
    r"\b__attribute__\s*\(\s*\([^)]*?\b_*vector_size_*\s*\(",
    r"\[\[\s*(?:gnu::)?_*vector_size_*\s*\(",
)
SIMD_INTRINSIC_RE = re.compile("(?:" + "|".join(_SIMD_ISA_PATTERNS) + ")")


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


def strip_comments(text):
    """Blank out comments only, preserving literals and line count."""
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
                out.append(line[i:j])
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


def cmake_command_calls(clean_text, command):
    """Yield (call_line, inner_body, body_offset) for each command(...) call.

    clean_text must already have comments stripped (line count preserved).
    """
    pattern = re.compile(r"\b" + re.escape(command) + r"\s*\(")
    for match in pattern.finditer(clean_text):
        open_paren = clean_text.index("(", match.start())
        depth = 0
        index = open_paren
        while index < len(clean_text):
            if clean_text[index] == "(":
                depth += 1
            elif clean_text[index] == ")":
                depth -= 1
                if depth == 0:
                    break
            index += 1
        if depth != 0:
            continue
        body = clean_text[open_paren + 1 : index]
        call_line = clean_text.count("\n", 0, match.start()) + 1
        yield call_line, body, open_paren + 1


def body_tokens_with_lines(clean_text, body, body_offset):
    """Split a CMake command body into (token, 1-based file line) pairs."""
    tokens = []
    cursor = 0
    for token in body.split():
        pos = body.index(token, cursor)
        cursor = pos + len(token)
        line = clean_text.count("\n", 0, body_offset + pos) + 1
        tokens.append((token, line))
    return tokens


def project_cmake_files(root):
    """Project-owned CMake files (excluding third_party and build trees)."""
    files = []
    for candidate in (root / "CMakeLists.txt", root / "linalg" / "CMakeLists.txt"):
        if candidate.is_file():
            files.append(candidate)
    cmake_dir = root / "cmake"
    if cmake_dir.is_dir():
        for name in sorted(os.listdir(cmake_dir)):
            if name.endswith(".cmake") and (cmake_dir / name).is_file():
                files.append(cmake_dir / name)
    src_dir = root / "src"
    if src_dir.is_dir():
        for dirpath, dirnames, filenames in os.walk(src_dir):
            dirnames[:] = sorted(d for d in dirnames if not d.startswith("."))
            for name in sorted(filenames):
                if name == "CMakeLists.txt":
                    files.append(pathlib.Path(dirpath) / name)
    return files


def resolve_arch_kernel_sources(root):
    """Resolve ISA-kernel permission from the explicit CMake list and disk.

    Returns (allowed_source_paths, violations) where allowed_source_paths is the
    set of repo-relative src/infra/arch/*.cpp paths that are both listed literally
    in gcta_arch_sources in src/infra/CMakeLists.txt, compiled into gcta_infra via
    ${gcta_arch_sources}, and present on disk. Also returns extra on-disk files
    under src/infra/arch/ that must be line-audited even when absent from `files`.
    """
    root = pathlib.Path(root)
    violations = []
    listed_sources = set()
    listed_lines = {}

    cmake_path = root / ARCH_CMAKE_FILE
    if not cmake_path.is_file():
        return set(), [(ARCH_CMAKE_FILE, 1, f"missing {ARCH_CMAKE_FILE}, the owner of arch kernel sources")], []

    cmake_text = cmake_path.read_text(encoding="utf-8")
    clean = re.sub(r"(?m)#.*$", "", cmake_text)

    axis_calls = []
    for call_line, body, body_offset in cmake_command_calls(clean, "gcta_axis_sources"):
        tokens = body_tokens_with_lines(clean, body, body_offset)
        if tokens and tokens[0][0] == ARCH_CMAKE_LIST_VAR:
            axis_calls.append((call_line, body, body_offset, tokens))

    if len(axis_calls) != 1:
        line = axis_calls[0][0] if axis_calls else 1
        violations.append(
            (
                ARCH_CMAKE_FILE,
                line,
                f"expected exactly one gcta_axis_sources({ARCH_CMAKE_LIST_VAR} ...) explicit arch list",
            )
        )
    else:
        call_line, _body, _offset, tokens = axis_calls[0]
        if len(tokens) < 3 or tokens[1][0] not in ('"${CMAKE_CURRENT_SOURCE_DIR}"', "${CMAKE_CURRENT_SOURCE_DIR}"):
            violations.append(
                (
                    ARCH_CMAKE_FILE,
                    call_line,
                    f"gcta_axis_sources({ARCH_CMAKE_LIST_VAR} ...) must use "
                    "${CMAKE_CURRENT_SOURCE_DIR} as base directory",
                )
            )
        for token, token_line in tokens[2:]:
            if not ARCH_LITERAL_SOURCE_RE.fullmatch(token):
                violations.append(
                    (
                        ARCH_CMAKE_FILE,
                        token_line,
                        f"{ARCH_CMAKE_LIST_VAR} entry '{token}' must be a literal arch/<name>.cpp path "
                        "(no variables, globs, subdirectories or non-cpp files)",
                    )
                )
                continue
            rel_source = f"src/infra/{token}"
            if rel_source in listed_sources:
                violations.append(
                    (ARCH_CMAKE_FILE, token_line, f"duplicate arch source '{token}' in {ARCH_CMAKE_LIST_VAR}")
                )
                continue
            listed_sources.add(rel_source)
            listed_lines[rel_source] = token_line

    module_calls = []
    for call_line, body, body_offset in cmake_command_calls(clean, "gcta_add_module"):
        tokens = body_tokens_with_lines(clean, body, body_offset)
        if tokens and tokens[0][0] == ARCH_MODULE_TARGET:
            module_calls.append((call_line, tokens))

    if len(module_calls) != 1:
        line = module_calls[0][0] if module_calls else 1
        violations.append(
            (
                ARCH_CMAKE_FILE,
                line,
                f"expected exactly one gcta_add_module({ARCH_MODULE_TARGET} ...) target for arch kernels",
            )
        )
    else:
        call_line, tokens = module_calls[0]
        var_tokens = [(token, line) for token, line in tokens if token == "${" + ARCH_CMAKE_LIST_VAR + "}"]
        if len(var_tokens) != 1:
            violations.append(
                (
                    ARCH_CMAKE_FILE,
                    call_line,
                    f"gcta_add_module({ARCH_MODULE_TARGET} ...) must include ${{{ARCH_CMAKE_LIST_VAR}}} "
                    f"exactly once (found {len(var_tokens)})",
                )
            )
        for token, token_line in tokens:
            if token != "${" + ARCH_CMAKE_LIST_VAR + "}" and "arch/" in token:
                violations.append(
                    (
                        ARCH_CMAKE_FILE,
                        token_line,
                        f"arch kernel '{token}' must enter {ARCH_MODULE_TARGET} only via ${{{ARCH_CMAKE_LIST_VAR}}}",
                    )
                )

    disk_all_files = set()
    disk_cpp_files = set()
    arch_dir = root / ARCH_SOURCE_DIR
    if arch_dir.is_dir():
        for dirpath, _dirnames, filenames in os.walk(arch_dir):
            for name in filenames:
                full = pathlib.Path(dirpath) / name
                if full.is_file():
                    rel = full.relative_to(root).as_posix()
                    disk_all_files.add(rel)
                    if name.endswith(".cpp"):
                        disk_cpp_files.add(rel)

    for source in sorted(listed_sources):
        if not (root / source).is_file():
            violations.append(
                (ARCH_CMAKE_FILE, listed_lines[source], f"listed arch source '{source}' is missing on disk")
            )
    for source in sorted(disk_cpp_files - listed_sources):
        violations.append(
            (
                source,
                1,
                f"arch source '{source}' is not in the explicit {ARCH_CMAKE_LIST_VAR} list in {ARCH_CMAKE_FILE}",
            )
        )

    for cmake_file in project_cmake_files(root):
        rel_cmake = cmake_file.relative_to(root).as_posix()
        if rel_cmake == ARCH_CMAKE_FILE:
            continue
        text = cmake_file.read_text(encoding="utf-8")
        clean_cmake = re.sub(r"(?m)#.*$", "", text)
        for line_no, line in enumerate(clean_cmake.splitlines(), 1):
            if ARCH_CMAKE_REF_RE.search(line):
                violations.append(
                    (
                        rel_cmake,
                        line_no,
                        "arch kernels must be compiled only through src/infra/CMakeLists.txt into "
                        f"{ARCH_MODULE_TARGET}",
                    )
                )

    allowed_sources = {source for source in listed_sources if (root / source).is_file()}
    extra_disk_files = sorted(disk_all_files)
    return allowed_sources, violations, extra_disk_files


def report_arch_macro(path, line_number, macro):
    if macro.startswith("GCTA_"):
        report(
            path,
            line_number,
            f"{macro} tests a project CPU/SIMD/ISA feature macro outside preprocessor-permitted "
            f"arch kernels; only CMake-listed {ARCH_SOURCE_ROOT}*.cpp kernels may consume "
            f"{ARCHITECTURE_HEADER} feature macros (docs/development/dev.md)",
        )
    else:
        report(
            path,
            line_number,
            f"{macro} tests a compiler CPU/SIMD/ISA/endianness macro outside {ARCHITECTURE_HEADER}, "
            "the one header that detects them (docs/development/dev.md)",
        )


def check_platform_macros(files, source_root=None):
    root = pathlib.Path(source_root).resolve() if source_root is not None else pathlib.Path.cwd().resolve()
    allowed_sources, cmake_violations, disk_arch_files = resolve_arch_kernel_sources(root)
    for path, line_no, message in cmake_violations:
        report(path, line_no, message)

    files = list(files)
    file_set = set(files)
    check_paths = list(dict.fromkeys(files + [p for p in disk_arch_files if p not in file_set]))
    for path in check_paths:
        if not path.startswith(("src/", "include/")):
            continue
        if path.endswith(("CMakeLists.txt", ".cmake")):
            continue
        text = (root / path).read_text(errors="replace")
        code_lines = strip_cpp(text)
        comment_lines = strip_comments(text)
        arch_header = path == ARCHITECTURE_HEADER
        arch_source = path in allowed_sources
        axis_dir = bool(AXIS_DIRECTORY_RE.match(path))
        platform_root = path.startswith(PLATFORM_ROOTS)

        for index, (comment_line, line) in enumerate(zip(comment_lines, code_lines, strict=False), 1):
            include_match = INCLUDE_COMMENT_FREE_RE.match(comment_line)
            if include_match:
                header = include_match.group(2)
                if header.endswith(".cpp"):
                    report(
                        path,
                        index,
                        f"textual inclusion of translation unit '{header}' is not allowed; link the owning "
                        f"target ({ARCH_MODULE_TARGET} for {ARCH_SOURCE_ROOT} kernels) instead",
                    )
                if not arch_source:
                    header_name = pathlib.PurePosixPath(header).name
                    if SIMD_HEADER_RE.fullmatch(header_name):
                        report(
                            path,
                            index,
                            f"{header} includes SIMD/intrinsic header code outside CMake-listed "
                            f"{ARCH_SOURCE_ROOT}*.cpp kernels; move it to an arch kernel "
                            "(docs/development/dev.md)",
                        )

            if arch_header:
                normalized = ARCHITECTURE_TEST_RE.sub("defined()", line)
                normalized = HAS_ATTRIBUTE_TEST_RE.sub("attribute_test", normalized)
                normalized = ARCH_ENDIAN_VALUE_RE.sub("endian_macro", normalized)
                normalized = ARCH_FEATURE_MACRO_RE.sub("arch_feature", normalized)
                raw_match = ARCH_DIRECTIVE_MACRO_RE.search(normalized)
                if raw_match:
                    report(
                        path,
                        index,
                        f"{raw_match.group(0)} in {ARCHITECTURE_HEADER} is a raw target macro outside "
                        "defined(); test compiler target macros via defined() here",
                    )
                os_math_match = OS_MATH_MACRO_RE.search(normalized)
                if os_math_match:
                    report(
                        path,
                        index,
                        f"{os_math_match.group(0)} selects an OS or math backend in {ARCHITECTURE_HEADER}; "
                        "architecture detection must not select OS/math backends",
                    )
                intrinsic_match = SIMD_INTRINSIC_RE.search(normalized)
                if intrinsic_match:
                    report(
                        path,
                        index,
                        f"{intrinsic_match.group(0).strip()} uses SIMD/intrinsic/attribute code in "
                        f"{ARCHITECTURE_HEADER}, which may only define feature macros",
                    )
                continue

            if arch_source:
                raw_match = RAW_COMPILER_TARGET_RE.search(line)
                if raw_match:
                    report(
                        path,
                        index,
                        f"{raw_match.group(0)} repeats raw compiler target detection in {ARCH_SOURCE_ROOT}; "
                        f"use the feature macros from {ARCHITECTURE_HEADER}",
                    )
                os_math_match = OS_MATH_MACRO_RE.search(line)
                if os_math_match:
                    report(
                        path,
                        index,
                        f"{os_math_match.group(0)} selects an OS or math backend in {ARCH_SOURCE_ROOT}; "
                        "arch kernels branch only on architecture.h feature macros",
                    )
                continue

            is_directive = line.lstrip().startswith("#")
            arch_macro = ARCH_DIRECTIVE_MACRO_RE if is_directive else RAW_COMPILER_TARGET_RE
            arch_match = arch_macro.search(line)
            if arch_match:
                report_arch_macro(path, index, arch_match.group(0))

            if platform_root and not axis_dir:
                os_math_match = OS_MATH_MACRO_RE.search(line)
                if os_math_match:
                    report(
                        path,
                        index,
                        f"{os_math_match.group(0)} selects a platform axis outside the axis directories; "
                        "CMake selects the implementation (docs/development/dev.md)",
                    )

            intrinsic_match = SIMD_INTRINSIC_RE.search(line)
            if intrinsic_match:
                report(
                    path,
                    index,
                    f"{intrinsic_match.group(0).strip()} uses SIMD/ISA intrinsic, type, target attribute "
                    f"or pragma code outside CMake-listed {ARCH_SOURCE_ROOT}*.cpp kernels; move it to an "
                    "arch kernel (docs/development/dev.md)",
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


DEFAULT_SELF_TEST_CMAKE = (
    'gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}"\n'
    "    arch/bed_decode.cpp\n"
    "    arch/bit_ops.cpp)\n"
    "\n"
    "gcta_add_module(gcta_infra SOURCES\n"
    "    ${gcta_arch_sources}\n"
    "    system_info.cpp)\n"
)


def run_self_tests(root):
    """Plant violations and negatives in isolated trees; check exact lines."""
    global VIOLATIONS

    failures = []
    cases_run = 0
    arch_dir = "src/infra/arch/"

    def write_file(base, rel_path, content):
        target = pathlib.Path(base) / rel_path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")

    def run_case(
        label,
        entries,
        extra_expected=(),
        extra_disk=None,
        default_cmake=True,
        default_arch_files=True,
    ):
        global VIOLATIONS

        nonlocal cases_run
        cases_run += 1
        extra_disk = dict(extra_disk or {})
        with tempfile.TemporaryDirectory(prefix=f"gcta-audit-case-{cases_run}-") as tmp:
            expected = []
            for rel_path, snippets in entries.items():
                lines = []
                for line_no, (line_text, expected_flag) in enumerate(snippets, 1):
                    lines.append(line_text)
                    for _ in range(int(expected_flag)):
                        expected.append((rel_path, line_no))
                content = ("\n".join(lines) + "\n") if lines else ""
                write_file(tmp, rel_path, content)

            if default_cmake and ARCH_CMAKE_FILE not in extra_disk:
                write_file(tmp, ARCH_CMAKE_FILE, DEFAULT_SELF_TEST_CMAKE)
            if default_arch_files:
                for name in ("bed_decode.cpp", "bit_ops.cpp"):
                    rel = f"{arch_dir}{name}"
                    if rel not in entries and rel not in extra_disk:
                        write_file(tmp, rel, "")

            for rel_path, content in extra_disk.items():
                write_file(tmp, rel_path, content)

            expected.extend(extra_expected)
            files_arg = [rel for rel in entries if not rel.endswith(("CMakeLists.txt", ".cmake"))]

            prev_violations = VIOLATIONS
            buffer = io.StringIO()
            try:
                VIOLATIONS = 0
                with contextlib.redirect_stdout(buffer):
                    check_platform_macros(files_arg, source_root=tmp)
                count = VIOLATIONS
            finally:
                VIOLATIONS = prev_violations

            output = buffer.getvalue()
            got = []
            for line in output.splitlines():
                match = re.match(r"^(.*):(\d+): ", line)
                if match:
                    got.append((match.group(1), int(match.group(2))))
            if count != len(got) or sorted(got) != sorted(expected):
                failures.append(
                    f"{label}: expected {len(expected)} reports, got {count}\n"
                    f"missing: {sorted(set(expected) - set(got))}\n"
                    f"unexpected: {sorted(set(got) - set(expected))}\n{output}"
                )

    def flagged(line_texts):
        return [(line_text, True) for line_text in line_texts]

    def clean(line_texts):
        return [(line_text, False) for line_text in line_texts]

    raw_lines = [f"#if defined({macro})" for macro in COMPILER_ARCHITECTURE_MACROS]
    raw_entries = {
        rel_path: flagged(raw_lines)
        for rel_path in (
            "include/infra/planted.h",
            "src/infra/planted.cpp",
            "include/linalg/planted.h",
            "src/linalg/planted.cpp",
            "include/analysis/grm/planted.h",
            "src/analysis/grm/planted.cpp",
            "include/data/individual/planted.h",
            "src/data/individual/formats/BedFile.cpp",
            "src/data/individual/Geno.cpp",
            "src/cli/planted.cpp",
            "src/infra/os/linux/planted_raw.cpp",
            "src/infra/backends/mkl/planted_raw.cpp",
            "src/linalg/backends/cpu/planted_raw.cpp",
        )
    }
    raw_entries[f"{arch_dir}bit_ops.cpp"] = flagged(raw_lines)
    run_case("explicit raw compiler macros rejected outside architecture.h including arch kernels", raw_entries)

    family_macros = [
        "__AVX512BW__",
        "__AVX512DQ__",
        "__AVX512VL__",
        "__AVX512VBMI__",
        "__AVX10_1__",
        "__FMA__",
        "__FMA4__",
        "__PCLMUL__",
        "__AES__",
        "__GFNI__",
        "__SHA512__",
        "__AMX_TILE__",
        "__AMX_INT8__",
        "__LZCNT__",
        "__ADX__",
        "__MOVBE__",
        "__ARM_FEATURE_DOTPROD",
        "__ARM_FEATURE_SVE",
        "__ARM_ARCH_8_2A",
        "__AARCH64EL__",
        "__ORDER_PDP_ENDIAN__",
        "_M_IX86_FP",
        "_M_AMD64",
    ]
    family_defined = [f"#if defined({macro})" for macro in family_macros]
    family_entries = {
        rel_path: flagged(family_defined)
        for rel_path in (
            "src/analysis/planted_family.cpp",
            "src/data/planted_family.cpp",
            "include/infra/planted_family.h",
            "include/analysis/planted_family.h",
            "src/cli/planted_family.cpp",
        )
    }
    family_entries[f"{arch_dir}bit_ops.cpp"] = flagged(family_defined)
    run_case(
        "target feature macro families (__AVX512BW__, __FMA__, ARM_FEATURE, ...) caught everywhere", family_entries
    )
    run_case(
        "arch kernels also reject bare family macros on non-preprocessor lines",
        {f"{arch_dir}bit_ops.cpp": flagged(["int a = __FMA__;", "int b = __AVX512BW__;"])},
    )
    run_case(
        "family macros caught in non-preprocessor expressions outside architecture.h too",
        {"src/data/planted_bare.cpp": flagged(["int a = __FMA__;", "int b = __AVX512BW__;"])},
    )
    run_case(
        "architecture.h allows defined(family macro) but rejects bare family macro tokens and ISA code",
        {
            ARCHITECTURE_HEADER: [
                ("#if defined(__AVX512BW__)", False),
                ("#if defined(__FMA__) || defined(__ARM_FEATURE_SVE)", False),
                ("#if defined(_MSC_VER)", False),
                ("#if __AVX512BW__", True),
                ("#if __FMA__", True),
                ("int raw_value = __FMA__;", True),
                ("#if defined(__APPLE__)", True),
                ("#if __linux__", True),
                ("#if EIGEN_USE_MKL_ALL", True),
                ("#include <arm_neon.h>", True),
                ("#include <intrin.h>", True),
                ("out_value = vmull_p64(p, p);", True),
                ('__attribute__((target("avx2")))', True),
                ("__attribute__((vector_size(16)))", True),
                ('#pragma GCC target("avx2")', True),
                ("out_value = _tzcnt_u64(1ULL);", True),
                ("out_value = __popcnt64(1ULL);", True),
                ("#if __has_attribute(target_clones)", False),
                ("#if __has_attribute(target)", False),
                ("#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__", False),
                ("#if defined(__linux__) && GCTA_CPU_x86 && defined(__has_attribute)", False),
            ]
        },
    )

    feature_lines = [
        "#if GCTA_CPU_x86",
        "#ifdef GCTA_CPU_ARM",
        "#ifndef GCTA_ARCH_ARM64",
        "#elif defined(GCTA_CPU_x86)",
        "#if defined(GCTA_SIMD_NEON_CRYPTO)",
        "#if GCTA_ISA_POPCNT_CLONES",
        "#define MY_ALIAS GCTA_SIMD_AVX2",
        "#undef GCTA_CPU_ARM",
        "#if GCTA_CPU_LITTLE_ENDIAN",
    ]
    feature_entries = {
        rel_path: flagged(feature_lines)
        for rel_path in (
            "include/planted.h",
            "include/infra/bit_ops.h",
            "include/analysis/grm/planted.h",
            "include/data/individual/planted.h",
            "src/infra/planted.cpp",
            "src/linalg/planted.cpp",
            "src/analysis/grm/GRM.cpp",
            "src/data/individual/Geno.cpp",
            "src/data/individual/formats/BedFile.cpp",
            "src/cli/planted.cpp",
            "src/infra/os/linux/planted_feature.cpp",
            "src/infra/backends/mkl/planted_feature.cpp",
            "src/infra/arch/planted_header.h",
        )
    }
    run_case("GCTA CPU/ARCH/SIMD/ISA feature macros rejected on preprocessor lines outside kernels", feature_entries)

    variable_lines = [
        "int GCTA_CPU_x86 = 0;",
        "int GCTA_CPU_count = 1;",
        "const bool GCTA_CPU_local_flag = true;",
        "int GCTA_ARCH_local = 2;",
        "int GCTA_SIMD_local = 3;",
        "int GCTA_ISA_local = 4;",
        "out_value = GCTA_CPU_count + GCTA_CPU_x86;",
        "void use_mode(int GCTA_CPU_mode);",
    ]
    run_case(
        "ordinary C++ variables named GCTA_CPU_* etc are not macros, while #if with them is checked",
        {
            "src/analysis/vars.cpp": clean(variable_lines) + flagged(["#if GCTA_CPU_count", "#ifdef GCTA_SIMD_local"]),
            "include/data/vars.h": clean(variable_lines),
            "include/infra/vars.h": clean(variable_lines),
            f"{arch_dir}bit_ops.cpp": clean(variable_lines),
        },
    )

    simd_lines = [
        "#include <arm_neon.h>",
        "#include <immintrin.h>",
        "#include <immintrin.h> /* comment */",
        "#include <immintrin.h> /* multi word */ // trailing",
        "#include <intrin.h>",
        "#include <emmintrin.h>",
        "#include <x86intrin.h>",
        "#include <avx2intrin.h>",
        "#include <avx512fintrin.h>",
        '#include "arm_neon.h"/*inline*/',
        "poly64_t planted_p;",
        "poly8x16_t planted_pv;",
        "poly64x2_t planted_p64v;",
        "uint8x16_t planted_u8;",
        "uint64x2_t planted_u64;",
        "uint32x4_t planted_u32;",
        "int16x8_t planted_s16;",
        "uint8x16x4_t planted_u8x4;",
        "float32x4_t planted_f32;",
        "float64x2_t planted_f64;",
        "bfloat16x8_t planted_bf16;",
        "__m64 planted_m64;",
        "__m128 planted_m128;",
        "__m256i planted_m256i;",
        "__m512d planted_m512d;",
        "__mmask32 planted_mask;",
        "out_value = vdupq_n_u8(0);",
        "out_value = vmull_p64(p, p);",
        "out_value = vld1q_u8(ptr);",
        "vst1q_u32(ptr, v);",
        "out_value = vpaddq_u8(a, b);",
        "out_value = vreinterpretq_u8_u64(a);",
        "out_value = vaddq_p128(a, b);",
        "out_value = vcombine_bf16(a, b);",
        "out_value = vdup_n_bf16(1);",
        "out_value = vget_lane_u64(v, 0);",
        "out_value = vshrq_n_u8(a, 1);",
        "out_value = vsriq_n_u8(a, b, 1);",
        "out_value = vsliq_n_u8(a, b, 1);",
        "out_value = vuzp1q_u8(a, b);",
        "out_value = _mm256_add_ps(a, b);",
        "out_value = _mm512_loadu_si512(ptr);",
        "out_value = _pdep_u64(1, 3);",
        "out_value = _pext_u32(1, 3);",
        "out_value = _tzcnt_u64(1ULL);",
        "out_value = _tzcnt_u32(1U);",
        "out_value = _lzcnt_u64(1ULL);",
        "out_value = _blsr_u64(1ULL);",
        "out_value = __popcnt64(1ULL);",
        "out_value = __popcnt(1U);",
        "_BitScanForward64(&bits, 1);",
        "out_value = __builtin_ia32_pdep_di(1, 2);",
        "out_value = __builtin_neon_vdupq_n_u8(0);",
        '__attribute__((target("avx2")))',
        '__attribute__((target_clones("default", "popcnt")))',
        '__attribute__((used, target("bmi2")))',
        '[[gnu::target("avx2")]]',
        "__attribute__((vector_size(16)))",
        "__attribute__((__vector_size__(32)))",
        "[[gnu::vector_size(16)]]",
        '#pragma GCC target("avx2")',
        '#pragma GCC target ("avx2")',
        '#pragma target("avx2")',
        "#pragma clang attribute push",
        "out_value = clean_control_value;",
    ]
    simd_snippets = [(line_text, i < len(simd_lines) - 1) for i, line_text in enumerate(simd_lines)]
    simd_entries = {
        rel_path: list(simd_snippets)
        for rel_path in (
            "src/analysis/grm/planted_simd.cpp",
            "src/data/individual/formats/planted_simd.cpp",
            "include/infra/planted_simd.h",
            "include/analysis/planted_simd.h",
            "include/data/planted_simd.h",
            "src/infra/planted_simd.cpp",
            "src/linalg/planted_simd.cpp",
            "src/cli/planted_simd.cpp",
            f"{arch_dir}planted_simd.h",
            "src/infra/os/macos/planted_simd.cpp",
        )
    }
    run_case(
        "SIMD/ISA headers, types, intrinsics, target attrs, pragmas and vector_size rejected outside arch .cpp",
        simd_entries,
    )
    run_case(
        "CMake-listed arch .cpp kernels may use GCTA feature macros and all SIMD/ISA constructs",
        {f"{arch_dir}bit_ops.cpp": clean(feature_lines + simd_lines[:-1])},
    )
    run_case(
        "unlisted arch .cpp file is NOT an allowed kernel and is reported by CMake-list audit",
        {f"{arch_dir}unlisted.cpp": flagged(simd_lines[:-1])},
        extra_expected=[(f"{arch_dir}unlisted.cpp", 1)],
    )

    cpp_include_lines = [
        '#include "../../infra/arch/bit_ops.cpp"',
        '#include "infra/arch/bit_ops.cpp" /* trailing */',
        "#include <src/infra/arch/bit_ops.cpp>",
        '#include "other_kernel.cpp"',
    ]
    run_case(
        "textual .cpp inclusion is rejected in normal files, headers and arch kernels alike",
        {
            "src/analysis/grm/GRM.cpp": flagged(cpp_include_lines),
            "include/analysis/planted_inc.h": flagged(cpp_include_lines),
            f"{arch_dir}bit_ops.cpp": flagged(cpp_include_lines),
        },
    )

    comment_and_literal_lines = [
        "// #include <arm_neon.h> __ARM_NEON vdupq_n_u8(0)",
        "/*",
        "#include <immintrin.h>",
        "#include <arm_neon.h>",
        "#if defined(__AVX2__) target_clones",
        "*/",
        'const char* text_value = "#include <immintrin.h> /* comment */ __AVX2__ vdupq_n_u8(0)";',
        'const char* other_text = "uint8x16_t target_clones _tzcnt_u64(1)";',
        "out_value = vget(x);",
        "vadd(a, b);",
        "vget();",
        "vadd();",
        "out_value = obj.vget();",
        "out_value = obj.vadd(a, b);",
        "out_value = myvaddq_u32(a, b);",
        "out_value = vaddq_custom_t(a, b);",
        "out_value = target(3);",
        "out_value = obj.target(3);",
        "out_value = matrix.vector_size();",
        "int vector_size = 4;",
        "out_value = popcount(x);",
        "out_value = my_popcnt(3);",
        "int my__ARM_NEON__value = 0;",
        "int my__AVX2__var = 0;",
        "int uint8x16_t_extra = 0;",
        "int poly64_t_value = 0;",
        "#include <cstdint>",
    ]
    run_case(
        "comments, literals and ordinary vget/vadd/target/vector_size/popcount identifiers not flagged",
        {
            "src/data/individual/formats/BedFile.cpp": clean(comment_and_literal_lines),
            "src/infra/planted_falsepos.cpp": clean(comment_and_literal_lines),
            f"{arch_dir}bit_ops.cpp": clean(comment_and_literal_lines),
            ARCHITECTURE_HEADER: clean(comment_and_literal_lines[:6] + comment_and_literal_lines[8:]),
        },
    )

    suffix_violation_lines = [
        "#include <immintrin.h> /* suffix */",
        "#if defined(__AVX512BW__)",
    ]
    suffix_entries = {}
    for suffix in (".mm", ".cu", ".cuh", ".hxx", ".cxx", ".inc", ".ipp", ".inl", ".c++", ".h++"):
        for base_dir in ("src/analysis/planted", "include/data/planted", "src/linalg/backends/cuda/planted"):
            suffix_entries[f"{base_dir}/sample{suffix}"] = flagged(suffix_violation_lines)
    run_case("dedicated arch-audit suffix set checks .mm/.cu/.cuh/.hxx/.cxx/.inc fragments", suffix_entries)
    for suffix in (".mm", ".cu", ".cuh", ".hxx", ".cxx", ".inc"):
        if suffix not in ARCH_AUDIT_SUFFIXES or suffix in CXX_SUFFIXES:
            failures.append(f"suffix {suffix} must be in ARCH_AUDIT_SUFFIXES and absent from CXX_SUFFIXES")
    if CXX_SUFFIXES != (".c", ".cc", ".cpp", ".h", ".hpp"):
        failures.append(f"CXX_SUFFIXES changed unexpectedly: {CXX_SUFFIXES}")

    os_math_lines = ["#if defined(__linux__)", "#ifdef _WIN32", "#if EIGEN_USE_BLAS"]
    run_case(
        "OS/math macros still rejected in shared infra/linalg and in arch kernels",
        {
            "src/infra/planted_os.cpp": flagged(os_math_lines),
            "include/infra/planted_os.h": flagged(os_math_lines),
            "src/linalg/planted_os.cpp": flagged(os_math_lines),
            f"{arch_dir}bit_ops.cpp": flagged(os_math_lines),
        },
    )
    run_case(
        "OS/math macros retain documented scope in axis dirs, analysis and data",
        {
            "src/infra/os/linux/planted_os_ok.cpp": clean(os_math_lines[:2]),
            "src/infra/backends/mkl/planted_math_ok.cpp": clean(os_math_lines[2:]),
            "src/data/individual/planted_os_ok.cpp": clean(os_math_lines[:2]),
            "src/analysis/grm/planted_os_ok.cpp": clean(os_math_lines[:2]),
        },
    )

    run_case(
        "CMake missing owner file is an audit violation",
        {},
        default_cmake=False,
        default_arch_files=False,
        extra_expected=[(ARCH_CMAKE_FILE, 1)],
    )
    run_case(
        "unlisted arch .cpp on disk not passed in files is discovered and rejected",
        {},
        extra_disk={f"{arch_dir}unlisted.cpp": "int clean_value = 1;\n"},
        extra_expected=[(f"{arch_dir}unlisted.cpp", 1)],
    )
    run_case(
        "unlisted arch .cpp gets both CMake-list and intrinsic violations",
        {},
        extra_disk={f"{arch_dir}unlisted.cpp": "out_value = vmull_p64(p, p);\n"},
        extra_expected=[(f"{arch_dir}unlisted.cpp", 1), (f"{arch_dir}unlisted.cpp", 1)],
    )

    for bad_entry in ("${EXTRA_ARCH_SOURCES}", "arch/*.cpp"):
        custom_cmake = (
            'gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}"\n'
            "    arch/bed_decode.cpp\n"
            f"    {bad_entry}\n"
            ")\n\n"
            "gcta_add_module(gcta_infra SOURCES\n"
            "    ${gcta_arch_sources}\n"
            ")\n"
        )
        run_case(
            f"CMake arch list rejects non-literal entry {bad_entry}",
            {},
            extra_disk={
                ARCH_CMAKE_FILE: custom_cmake,
                f"{arch_dir}bed_decode.cpp": "",
            },
            default_cmake=False,
            default_arch_files=False,
            extra_expected=[(ARCH_CMAKE_FILE, 3)],
        )

    module_missing_var_cmake = (
        'gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}"\n'
        "    arch/bed_decode.cpp)\n"
        "\n"
        "gcta_add_module(gcta_infra SOURCES\n"
        "    system_info.cpp)\n"
    )
    run_case(
        "CMake arch list must actually be linked into gcta_infra SOURCES",
        {},
        extra_disk={
            ARCH_CMAKE_FILE: module_missing_var_cmake,
            f"{arch_dir}bed_decode.cpp": "",
        },
        default_cmake=False,
        default_arch_files=False,
        extra_expected=[(ARCH_CMAKE_FILE, 4)],
    )

    module_direct_list_cmake = (
        'gcta_axis_sources(gcta_arch_sources "${CMAKE_CURRENT_SOURCE_DIR}"\n'
        "    arch/bed_decode.cpp)\n"
        "\n"
        "gcta_add_module(gcta_infra SOURCES\n"
        "    ${gcta_arch_sources}\n"
        "    arch/extra.cpp)\n"
    )
    run_case(
        "CMake module must not list extra arch/*.cpp outside the audited list variable",
        {},
        extra_disk={
            ARCH_CMAKE_FILE: module_direct_list_cmake,
            f"{arch_dir}bed_decode.cpp": "",
        },
        default_cmake=False,
        default_arch_files=False,
        extra_expected=[(ARCH_CMAKE_FILE, 6)],
    )

    run_case(
        "listed arch source missing on disk is reported at its exact list line",
        {},
        extra_disk={f"{arch_dir}bit_ops.cpp": ""},
        default_arch_files=False,
        extra_expected=[(ARCH_CMAKE_FILE, 2)],
    )

    run_case(
        "other CMake files cannot compile arch/*.cpp sources outside gcta_infra list",
        {},
        extra_disk={
            "src/analysis/grm/CMakeLists.txt": (
                "# comment arch/ignored.cpp mentioning infra/arch/\n"
                "add_library(sneaky STATIC ../infra/arch/bit_ops.cpp)\n"
            )
        },
        extra_expected=[("src/analysis/grm/CMakeLists.txt", 2)],
    )

    header_path = pathlib.Path(root) / ARCHITECTURE_HEADER
    real_header_lines = header_path.read_text(encoding="utf-8").splitlines()
    run_case(
        "repository architecture.h passes its own detection rules", {ARCHITECTURE_HEADER: clean(real_header_lines)}
    )

    real_arch_files = sorted(
        f"{ARCH_SOURCE_ROOT}{name}"
        for name in os.listdir(pathlib.Path(root) / ARCH_SOURCE_DIR)
        if name.endswith(".cpp")
    )
    prev_violations = VIOLATIONS
    cases_run += 1
    try:
        VIOLATIONS = 0
        with contextlib.redirect_stdout(io.StringIO()):
            check_platform_macros([ARCHITECTURE_HEADER] + real_arch_files, source_root=pathlib.Path(root))
        real_count = VIOLATIONS
    finally:
        VIOLATIONS = prev_violations
    if real_count != 0:
        failures.append(f"real repository arch kernels, architecture.h and CMake list produced {real_count} violations")

    if failures:
        for failure in failures:
            print(f"self-test failure: {failure}", file=sys.stderr)
        return 1
    print(f"style audit platform/SIMD self-test passed ({cases_run} cases)")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default=".", help="repository root")
    parser.add_argument("--clang-format", default="clang-format")
    parser.add_argument("--ruff", default="ruff")
    parser.add_argument("--self-test", action="store_true", help="run only the platform/SIMD audit self-tests")
    args = parser.parse_args()
    root = pathlib.Path(args.source).resolve()
    if args.self_test:
        return run_self_tests(root)
    os.chdir(root)
    if run_self_tests(root):
        return 1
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
    arch_audit_files = tracked_files(["src", "include"], ARCH_AUDIT_SUFFIXES)
    check_platform_macros(arch_audit_files, source_root=root)
    check_test_conditionals(cxx_files)
    check_include_groups(cxx_files)
    return 1 if VIOLATIONS else 0


if __name__ == "__main__":
    sys.exit(main())
