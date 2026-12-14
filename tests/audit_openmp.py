#!/usr/bin/env python3
"""Check that compiled project translation units with OpenMP pragmas get -fopenmp.

The compile database decides what the build actually compiles, so a default
configuration does not require the sources of an optional backend and a CUDA
configuration checks its host translation units too. Comments and literals are
stripped before the pragma scan so prose and commented-out directives do not
count. Apple's "-Xpreprocessor -fopenmp" is recognized by its -fopenmp token.
"""

import argparse
import json
import os
import re
import shlex
import sys
from pathlib import Path

SOURCE_SUFFIXES = {".c", ".C", ".cc", ".cpp", ".cxx", ".mm"}
PRAGMA_RE = re.compile(r"^\s*#\s*pragma\s+omp\b", re.MULTILINE)
OPENMP_FLAG_RE = re.compile(r"^(?:-fopenmp(?:=|$)|/openmp$)", re.IGNORECASE)


def strip_comments(text):
    """Replace comments and string/character literals with spaces, keeping lines."""
    result = []
    state = "code"
    quote = ""
    index = 0
    while index < len(text):
        char = text[index]
        following = text[index + 1] if index + 1 < len(text) else ""
        if state == "code":
            if char == "/" and following == "/":
                state = "line"
                result.append("  ")
                index += 2
            elif char == "/" and following == "*":
                state = "block"
                result.append("  ")
                index += 2
            elif char in ('"', "'"):
                state = "literal"
                quote = char
                result.append(" ")
                index += 1
            else:
                result.append(char)
                index += 1
        elif state == "line":
            result.append("\n" if char == "\n" else " ")
            if char == "\n":
                state = "code"
            index += 1
        elif state == "block":
            if char == "*" and following == "/":
                result.append("  ")
                state = "code"
                index += 2
            else:
                result.append("\n" if char == "\n" else " ")
                index += 1
        else:
            if char == "\\" and following:
                result.append("\n" if following == "\n" else "  ")
                index += 2
            elif char == quote:
                result.append(" ")
                state = "code"
                index += 1
            elif char == "\n":
                result.append("\n")
                state = "code"
                index += 1
            else:
                result.append(" ")
                index += 1
    return "".join(result)


def load_database(build):
    path = build / "compile_commands.json"
    if not path.is_file():
        raise ValueError(f"compile database not found: {path}")
    try:
        entries = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        raise ValueError(f"cannot read compile database {path}: {error}") from error
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"compile database {path} is not a non-empty JSON list")
    return entries


def resolve_source(entry, index):
    file_name = entry.get("file")
    if not isinstance(file_name, str) or not file_name:
        raise ValueError(f"compile database entry {index} has no 'file'")
    path = Path(file_name)
    if not path.is_absolute():
        directory = entry.get("directory")
        if not isinstance(directory, str) or not directory:
            raise ValueError(f"compile database entry {index} has a relative 'file' without 'directory'")
        path = Path(directory) / path
    return path.resolve()


def entry_tokens(entry, index):
    arguments = entry.get("arguments")
    if arguments is not None:
        if not isinstance(arguments, list) or not arguments or not all(isinstance(arg, str) for arg in arguments):
            raise ValueError(f"compile database entry {index} has malformed 'arguments'")
        return arguments
    command = entry.get("command")
    if not isinstance(command, str) or not command.strip():
        raise ValueError(f"compile database entry {index} has neither 'arguments' nor a command")
    try:
        return shlex.split(command, posix=os.name != "nt")
    except ValueError as error:
        raise ValueError(f"compile database entry {index} has an unparsable command: {error}") from error


def has_openmp_flag(tokens):
    return any(OPENMP_FLAG_RE.match(token) for token in tokens)


def audit(source, build):
    entries = load_database(build)
    compiled = {}
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f"compile database entry {index} is not an object")
        path = resolve_source(entry, index)
        try:
            relative = path.relative_to(source / "src")
        except ValueError:
            continue
        if path.suffix not in SOURCE_SUFFIXES:
            continue
        if not path.is_file():
            raise ValueError(f"compile database entry {index} names a missing source: {path}")
        compiled.setdefault(path, []).append((relative, entry_tokens(entry, index), index))
    if not compiled:
        raise ValueError("compile database contains no project C/C++ translation units under src/")

    violations = []
    pragma_count = 0
    for path, compilations in sorted(compiled.items()):
        text = path.read_text(encoding="utf-8", errors="replace")
        if not PRAGMA_RE.search(strip_comments(text)):
            continue
        pragma_count += 1
        for relative, tokens, index in compilations:
            if not has_openmp_flag(tokens):
                violations.append((relative, index))
    return violations, pragma_count, len(compiled)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    args = parser.parse_args()
    source = args.source.resolve()
    build = args.build.resolve()
    try:
        violations, pragma_count, compiled_count = audit(source, build)
    except (OSError, ValueError) as error:
        print(f"OpenMP audit failed: {error}", file=sys.stderr)
        return 1
    for relative, index in violations:
        print(f"{relative}: compile database entry {index} compiles '#pragma omp' without -fopenmp", file=sys.stderr)
    if violations:
        print(f"OpenMP audit failed: {len(violations)} OpenMP translation unit(s) lack -fopenmp", file=sys.stderr)
        return 1
    print(
        f"OpenMP audit passed: {pragma_count} OpenMP translation unit(s) "
        f"among {compiled_count} project translation units"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
