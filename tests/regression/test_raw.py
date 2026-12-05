#!/usr/bin/env python3

"""Raw Illumina conversion against the typed `data raw-illumina` command.

The retired raw `--raw-files/--raw-summary` spellings are gone from the
binary: the typed command takes the file list and the SNP summary as
positional arguments and keeps the `.ped`/`.map` artifacts, checked here
against an independent expected-content oracle. The pinned legacy reference,
when configured, replays the retired raw spelling as the historical oracle
of the differential. Raw-spelling leftovers are pinned only as entry
contract negatives: exit 2 with no log and no artifacts.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta
from test_errors import expect_error

GENOTYPES = [
    [("A", "G", 0.95), ("C", "T", 0.69), ("A", "A", 0.70)],
    [("G", "G", 0.80), ("C", "C", 0.90), ("G", "G", 0.60)],
]


def write_raw(path, version, sample, mismatch=False):
    version = "1.1.9" if version == "old" else "2.0.0"
    header = ["[Header]"] * 11
    header[1] = f"[Header] Version {version}"
    header[4] = "Total SNPs 3"
    rows = []
    for index, (a1, a2, gencall) in enumerate(GENOTYPES[sample]):
        snp = f"rs{index}"
        if version == "1.1.9":
            rows.append(f"{snp} I{sample} {a1} {a2} 0 0 0 0 {gencall}\n")
        else:
            rows.append(f"{snp} I{sample} F{sample} {gencall} 0 0 {a1} {a2}\n")
    if mismatch:
        rows[:2] = [rows[1], rows[0]]
    Path(path).write_text("\n".join(header) + "\n" + "".join(rows), encoding="utf-8")


def make_fixture(work_dir, version, mismatch=False):
    work_dir = Path(work_dir)
    raw_dir = work_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    raw_files = []
    for sample in range(2):
        raw_file = raw_dir / f"sample{sample}.txt"
        write_raw(raw_file, version, sample, mismatch and sample == 0)
        raw_files.append(raw_file)
    file_list = work_dir / "files.txt"
    file_list.write_text("".join(f"{path}\n" for path in raw_files), encoding="utf-8")
    summary = work_dir / "summary.txt"
    summary.write_text(
        "Index SNP CHR BP\n0 rs0 1 1000\n1 rs1 1 2000\n2 rs2 1 3000\n",
        encoding="utf-8",
    )
    return file_list, summary


def expected_ped(version):
    lines = []
    for sample, markers in enumerate(GENOTYPES):
        fid = f"I{sample}" if version == "old" else f"F{sample}"
        alleles = []
        for a1, a2, gencall in markers:
            if gencall < 0.7:
                alleles.extend(("0", "0"))
            else:
                alleles.extend((a1, a2))
        lines.append(f"{fid} I{sample} -9 -9 -9 -9 " + " ".join(alleles) + " \n")
    return "".join(lines)


def run_conversion(gcta, work_dir, version, threads, reference=None):
    file_list, summary = make_fixture(work_dir, version)
    output = run_gcta(
        gcta,
        work_dir,
        "raw",
        ["data", "raw-illumina", file_list, summary],
        threads=threads,
    )
    assert output.with_suffix(".ped").read_text(encoding="utf-8") == expected_ped(version)
    assert output.with_suffix(".map").read_text(encoding="utf-8") == (
        "1\trs0\t0\t1000\n1\trs1\t0\t2000\n1\trs2\t0\t3000\n"
    )
    if reference:
        legacy = run_gcta(
            reference,
            work_dir,
            "raw_legacy",
            ["--raw-files", file_list, "--raw-summary", summary],
            threads=threads,
        )
        assert output.with_suffix(".ped").read_bytes() == legacy.with_suffix(".ped").read_bytes(), (
            "Typed ped differs from the pinned reference run"
        )
        assert output.with_suffix(".map").read_bytes() == legacy.with_suffix(".map").read_bytes(), (
            "Typed map differs from the pinned reference run"
        )
    else:
        print("SKIP: raw_legacy_reference: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    return output


def conversion_products(directory):
    return sorted(
        path.name for path in Path(directory).iterdir() if path.is_file() and path.suffix not in (".log", ".console")
    )


def expect_usage_error(gcta, work, name, arguments):
    """A typed entry-contract rejection: exit 2 before any log or data read,
    leaving no artifacts beside the console capture."""
    case = Path(work) / "routing" / name
    case.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=case,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (case / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
    logs = list(case.glob("*.log"))
    assert not logs, f"{name} created log files: {logs}"
    assert not conversion_products(case), f"Unexpected conversion artifacts: {conversion_products(case)}"


def main():
    parser = argparse.ArgumentParser(description="GCTA raw genotype conversion regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("modern", "old", "mismatch"))
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spelling for the "
        "historical ped/map differential; when omitted, that comparison is skipped with an explicit notice",
    )
    args = parser.parse_args()
    if args.scenario == "mismatch":
        work = Path(args.work)
        file_list, summary = make_fixture(work, "modern", mismatch=True)
        output = work / "mismatch"
        expect_error(
            args.gcta,
            work,
            "mismatch",
            ["data", "raw-illumina", file_list, summary, "--out", output],
        )
        console = (work / "mismatch.console").read_text(encoding="utf-8")
        assert "Has the order of the SNPs been changed?" in console
        # Retired-spelling leftovers are entry contract negatives now: the
        # typed parser rejects them with exit 2, no log and no artifacts.
        expect_usage_error(args.gcta, work, "missing_summary", ["data", "raw-illumina", file_list])
        expect_usage_error(
            args.gcta,
            work,
            "invalid_after_raw",
            ["data", "raw-illumina", file_list, summary, "--bogus-option"],
        )
        expect_usage_error(args.gcta, work, "bfile2_conflict", ["--bfile2", work / "unused"])
        expect_usage_error(args.gcta, work, "summary_alone", ["data", "raw-illumina", summary])
    else:
        single = run_conversion(args.gcta, Path(args.work) / "single", args.scenario, 1, args.reference)
        multi = run_conversion(args.gcta, Path(args.work) / "multi", args.scenario, 4, args.reference)
        assert single.with_suffix(".ped").read_bytes() == multi.with_suffix(".ped").read_bytes()
        assert single.with_suffix(".map").read_bytes() == multi.with_suffix(".map").read_bytes()
    print(f"Passed raw genotype regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
