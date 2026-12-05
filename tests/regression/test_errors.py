#!/usr/bin/env python3

"""I/O error regression tests against the typed command tree.

The typed `grm build`/`ld` commands keep the workflow diagnostics: runtime
analysis failures exit 1 with a log, typed option validation fails with a
usage error. The retired raw-spelling scenarios (the legacy option-parser
banner and the raw --freq/--maf diagnostic matrix) are gone with the raw
interface.
"""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

SCENARIOS = (
    "missing_input",
    "truncated_bed",
    "unwritable_output",
    "grm_short_write",
    "ld_invalid_window",
    "ld_file_sparse",
)


def expect_error(gcta, work_dir, name, arguments, threads=1):
    work_dir.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["MKL_NUM_THREADS"] = str(threads)
    command = [str(Path(gcta).resolve()), *map(str, arguments), "--threads", str(threads)]
    try:
        result = subprocess.run(
            command,
            cwd=work_dir,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=30,
            check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise AssertionError(f"GCTA did not fail within 30 seconds: {name}") from error
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode != 0, f"Invalid input unexpectedly succeeded: {name}"
    assert "error" in result.stdout.lower(), f"Missing error diagnostic: {name}"


def prepare_bed(data_dir, work_dir, scenario):
    source = Path(data_dir) / "gcta_legacy" / "toy"
    prefix = Path(work_dir) / "input" / "toy"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".bim", ".fam"):
        shutil.copyfile(Path(f"{source}{suffix}"), Path(f"{prefix}{suffix}"))
    data = Path(f"{source}.bed").read_bytes()[:4]
    Path(f"{prefix}.bed").write_bytes(data)
    return prefix


def main():
    parser = argparse.ArgumentParser(description="GCTA I/O error regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    output = work / "result"
    if args.scenario == "missing_input":
        prefix = work / "absent" / "missing"
        arguments = ["grm", "build", "--bfile", prefix, "--out", output]
    elif args.scenario == "ld_invalid_window":
        prefix = Path(args.data) / "gcta_legacy" / "toy"
        arguments = ["ld", "matrix", "--bfile", prefix, "--window-kb", "invalid", "--out", output]
    elif args.scenario == "ld_file_sparse":
        work.mkdir(parents=True, exist_ok=True)
        score = work / "sparse.score.ld"
        score.write_text(
            "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
            "rs0 1 1000 0.2 0.1 1 0.1 1.1\n"
            "rs1 1 20000 0.3 0.1 1 0.1 1.2\n"
            "rs2 1 40000 0.4 0.1 1 0.1 1.3\n",
            encoding="utf-8",
        )
        arguments = ["ld", "score-region", "10", "--score-file", score, "--out", output]
    elif args.scenario == "unwritable_output":
        prefix = Path(args.data) / "gcta_legacy" / "toy"
        arguments = ["grm", "build", "--bfile", prefix, "--out", work / "absent" / "result"]
    elif args.scenario == "grm_short_write":
        if not Path("/dev/full").exists():
            print("SKIP: /dev/full is unavailable")
            return
        work.mkdir(parents=True, exist_ok=True)
        for suffix in (".part_1_1.grm.bin", ".part_1_1.grm.N.bin"):
            link = Path(f"{output}{suffix}")
            if link.exists() or link.is_symlink():
                link.unlink()
            link.symlink_to("/dev/full")
        prefix = Path(args.data).resolve() / "gcta_legacy" / "test"
        arguments = ["grm", "build", "--bfile", prefix, "--part", "1", "1", "--out", output]
    else:
        prefix = prepare_bed(args.data, work, args.scenario)
        arguments = ["grm", "build", "--bfile", prefix, "--out", output]
    expect_error(args.gcta, work, args.scenario, arguments)
    if args.scenario == "ld_file_sparse":
        console = (work / f"{args.scenario}.console").read_text(encoding="utf-8")
        assert "at least 3 SNPs" in console, "Missing sparse-region diagnostic"
    print(f"Passed I/O error regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
