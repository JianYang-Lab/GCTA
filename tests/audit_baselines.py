#!/usr/bin/env python3
"""Verify regression baselines against tests/baselines/manifest.json.

Every baseline file is listed under "files" (the shared, platform-neutral
baseline) or lives in a platform override directory such as darwin/. The
"sha256" map records the content hash of each file so a silently edited or
truncated baseline fails the audit instead of only surfacing as a numeric
mismatch in a slow regression test.
"""

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

CHECKSUM_HINT = "refresh it with `python3 tests/audit_baselines.py --write`"
SHA256_BLOCK = re.compile(r'^  "sha256": \{\n.*?^  \}', re.MULTILINE | re.DOTALL)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def baseline_root(source):
    return source / "tests" / "baselines"


def baseline_files(root):
    return {
        path.relative_to(root).as_posix() for path in root.rglob("*") if path.is_file() and path.name != "manifest.json"
    }


def render_checksums(checksums):
    lines = ['  "sha256": {']
    items = sorted(checksums.items())
    for index, (name, digest) in enumerate(items):
        comma = "," if index + 1 < len(items) else ""
        lines.append(f"    {json.dumps(name)}: {json.dumps(digest)}{comma}")
    lines.append("  }")
    return "\n".join(lines)


def write_checksums(manifest_path, checksums):
    """Replace only the sha256 block so unrelated manifest formatting is preserved."""
    text = manifest_path.read_text(encoding="utf-8")
    block = render_checksums(checksums)
    if SHA256_BLOCK.search(text):
        text = SHA256_BLOCK.sub(block, text, count=1)
    else:
        body = text.rstrip()
        assert body.endswith("}"), f"Invalid manifest: {manifest_path}"
        body = body[:-1].rstrip()
        separator = "" if body.endswith("{") else ","
        text = f"{body}{separator}\n{block}\n}}\n"
    manifest_path.write_text(text, encoding="utf-8")


def validate(root, manifest):
    errors = []
    declared = manifest.get("files", [])
    checksums = manifest.get("sha256", {})
    on_disk = baseline_files(root)

    duplicates = sorted({name for name in declared if declared.count(name) > 1})
    for name in duplicates:
        errors.append(f"duplicate entry in files: {name}")
    if not isinstance(checksums, dict) or not checksums:
        errors.append(f"manifest.json has no sha256 map; {CHECKSUM_HINT}")
        return errors, on_disk

    for name in declared:
        if name not in on_disk:
            errors.append(f"listed baseline is missing: {name}")
        if name not in checksums:
            errors.append(f"baseline has no sha256 entry: {name}")

    shared = {name for name in on_disk if "/" not in name}
    for name in sorted(shared - set(declared)):
        errors.append(f"shared baseline is not listed in files: {name}")
    for name in sorted(on_disk - shared):
        if not name.startswith("darwin/"):
            errors.append(f"unexpected baseline directory: {name}")
            continue
        shared_name = name.removeprefix("darwin/")
        if shared_name not in declared:
            errors.append(f"platform override has no shared baseline in files: {name}")

    for name in sorted(set(checksums) - on_disk):
        errors.append(f"sha256 entry has no baseline file: {name}")
    for name in sorted(on_disk - set(checksums)):
        errors.append(f"baseline has no sha256 entry: {name}")
    for name in sorted(on_disk & set(checksums)):
        actual = sha256(root / name)
        if actual != checksums[name]:
            errors.append(f"checksum mismatch: {name}: expected {checksums[name]}, got {actual}")

    return errors, on_disk


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--write", action="store_true", help="rewrite the sha256 map from the files on disk")
    args = parser.parse_args()

    root = baseline_root(args.source.resolve())
    manifest_path = root / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    if args.write:
        on_disk = baseline_files(root)
        checksums = {name: sha256(root / name) for name in sorted(on_disk)}
        write_checksums(manifest_path, checksums)
        manifest["sha256"] = checksums
        print(f"Wrote {len(on_disk)} baseline checksums to {manifest_path}")

    errors, on_disk = validate(root, manifest)
    for error in errors:
        print(error, file=sys.stderr)
    if errors:
        return 1
    print(f"Verified {len(on_disk)} baseline files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
