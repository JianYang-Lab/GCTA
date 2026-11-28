#!/usr/bin/env python3

import argparse
import os
from pathlib import Path
import shutil
import subprocess

SCENARIOS = (
    "missing_input",
    "bad_magic",
    "truncated_bed",
    "unwritable_output",
    "grm_short_write",
    "legacy_invalid_option",
    "ld_invalid_window",
    "ld_file_sparse",
    "geno_options",
)


def expect_error(gcta, work_dir, name, arguments, threads=1):
    work_dir.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["MKL_NUM_THREADS"] = str(threads)
    command = [str(Path(gcta).resolve()), *map(str, arguments), "--thread-num", str(threads)]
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
    data = Path(f"{source}.bed").read_bytes()
    if scenario == "bad_magic":
        data = b"\x00" + data[1:]
    else:
        data = data[:4]
    Path(f"{prefix}.bed").write_bytes(data)
    return prefix


def check_geno_options(gcta, data_dir, work_dir):
    data_dir = Path(data_dir).resolve()
    work_dir = Path(work_dir).resolve()
    prefix = data_dir / "gcta_legacy" / "toy"

    x_prefix = work_dir / "fixtures" / "x" / "toy"
    x_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".bed", ".bim", ".fam"):
        shutil.copyfile(prefix.with_suffix(suffix), x_prefix.with_suffix(suffix))
    x_bim = x_prefix.with_suffix(".bim")
    x_bim.write_text(
        "".join(
            "23 " + " ".join(line.split()[1:]) + "\n"
            for line in x_bim.read_text(encoding="utf-8").splitlines()
        ),
        encoding="utf-8",
    )
    truncated_prefix = prepare_bed(data_dir, work_dir / "fixtures" / "truncated", "truncated_bed")

    cases = (
        {
            "name": "bfile_multiple",
            "arguments": ["--bfile", prefix, "otherprefix", "--freq"],
            "returncode": 0,
            "diagnostics": (
                "Warning: There are multiple --bfile. Only the first item will be used in the analysis.",
                "Warning: Marker: multiple --bfile, using the first one only",
                "Warning: Geno: multiple --bfile, use the first one only",
            ),
            "v2": True,
        },
        {
            "name": "maf_invalid",
            "arguments": ["--bfile", prefix, "--freq", "--maf", "bad"],
            "returncode": 1,
            "diagnostics": ("Error: invalid value for --maf",),
            "v2": False,
        },
        {
            "name": "maf_out_of_range",
            "arguments": ["--bfile", prefix, "--freq", "--maf", "-0.1"],
            "returncode": 1,
            "diagnostics": ("Error: value specified for--maf can't be smaller than 0 or larger than 0.5",),
            "v2": False,
        },
        {
            "name": "maf_zero",
            "arguments": ["--bfile", prefix, "--freq", "--maf", "0"],
            "returncode": 0,
            "diagnostics": (),
            "v2": True,
        },
        {
            "name": "maf_multiple",
            "arguments": ["--bfile", prefix, "--freq", "--maf", "0.1", "0.2"],
            "returncode": 1,
            "diagnostics": ("Error: GCTA does not support multiple values for --maf currently",),
            "v2": False,
        },
        {
            "name": "max_maf_out_of_range",
            "arguments": ["--bfile", prefix, "--freq", "--max-maf", "0.6"],
            "returncode": 1,
            "diagnostics": (
                "Error: the value specified for --max-maf can't be smaller than 0 or larger than 0.5",
            ),
            "v2": False,
        },
        {
            "name": "max_maf_multiple",
            "arguments": ["--bfile", prefix, "--freq", "--max-maf", "0.1", "0.2"],
            "returncode": 1,
            "diagnostics": ("Error:  GCTA does not support multiple values for --maf currently ",),
            "v2": False,
        },
        {
            "name": "maf_contradictory",
            "arguments": ["--bfile", prefix, "--freq", "--maf", "0.4", "--max-maf", "0.3"],
            "returncode": 1,
            "diagnostics": (
                "Error: value specified for --max-maf can't be smaller than that for --min-maf",
            ),
            "v2": False,
        },
        {
            "name": "geno_zero",
            "arguments": ["--bfile", prefix, "--freq", "--geno", "0"],
            "returncode": 0,
            "diagnostics": (),
            "v2": True,
        },
        {
            "name": "hard_call_thresh_invalid",
            "arguments": ["--bfile", prefix, "--freq", "--hard-call-thresh", "bad"],
            "returncode": 1,
            "diagnostics": ("Error: invalid value in --hard-call-thresh",),
            "v2": False,
        },
        {
            "name": "hard_call_thresh_multiple",
            "arguments": ["--freq", "--hard-call-thresh", "0.1", "0.2"],
            "returncode": 1,
            "diagnostics": ("Error:  GCTA does not support multiple values for --hard-call-thresh currently.",),
            "v2": False,
        },
        {
            "name": "freq_with_parameter",
            "arguments": ["--bfile", prefix, "--freq", "0.1"],
            "returncode": 0,
            "diagnostics": (
                "Warning: --freq should not be followed by any parameter, if you want to calculate the allele "
                "frequencies in founders only, please specify by --founders option",
            ),
            "v2": True,
        },
        {
            "name": "freqx_with_parameter",
            "arguments": ["--bfile", x_prefix, "--freqx", "0.1"],
            "returncode": 0,
            "diagnostics": (
                "Warning: --freq should not be followed by any other parameter, if you want to calculate the allele "
                "frequencies in founders only, please specify by --founders option",
            ),
            "v2": True,
        },
        {
            "name": "recodet_invalid",
            "arguments": ["--bfile", prefix, "--recodet", "nope"],
            "returncode": 1,
            "diagnostics": ("Error: can't recognize recode method: nope",),
            "v2": False,
        },
        {
            "name": "truncated_bed_make_bed",
            "arguments": ["--bfile", truncated_prefix, "--make-bed"],
            "returncode": 1,
            "diagnostics": (f"Error: error in reading data from [{truncated_prefix}.bed].",),
            "v2": True,
        },
    )

    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    failures = []
    for case in cases:
        name = case["name"]
        case_work = work_dir / name
        case_work.mkdir(parents=True, exist_ok=True)
        output = case_work / "result"
        command = [
            str(Path(gcta).resolve()),
            *map(str, case["arguments"]),
            "--out",
            str(output),
            "--thread-num",
            "1",
        ]
        try:
            result = subprocess.run(
                command,
                cwd=case_work,
                env=environment,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=30,
                check=False,
            )
        except subprocess.TimeoutExpired as error:
            raise AssertionError(f"GCTA did not finish within 30 seconds: {name}") from error
        (case_work / f"{name}.console").write_text(result.stdout, encoding="utf-8")

        case_failures = []
        if result.returncode != case["returncode"]:
            case_failures.append(f"exit code {result.returncode} != {case['returncode']}")
        diagnostics = tuple(
            line for line in result.stdout.splitlines() if line.startswith(("Warning:", "Error:"))
        )
        if diagnostics != case["diagnostics"]:
            case_failures.append(f"diagnostics {diagnostics!r} != {case['diagnostics']!r}")
        if "Accepted options:" in result.stdout:
            case_failures.append("unexpected legacy parser fallback")
        if case["v2"] and "Options:" not in result.stdout:
            case_failures.append("missing v2 option listing")
        if case["returncode"] == 0 and result.returncode == 0 and not output.with_suffix(".frq").is_file():
            case_failures.append("missing allele-frequency output")
        if case_failures:
            failures.append(f"{name}: " + "; ".join(case_failures))
        else:
            print(f"Passed Geno option case: {name}")

    assert not failures, "Geno option validation failures:\n" + "\n".join(failures)


def main():
    parser = argparse.ArgumentParser(description="GCTA I/O error regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    output = work / "result"
    if args.scenario == "geno_options":
        check_geno_options(args.gcta, args.data, work)
        print(f"Passed Geno option regression scenario: {args.scenario}")
        return
    if args.scenario == "missing_input":
        prefix = work / "absent" / "missing"
        arguments = ["--bfile", prefix, "--make-grm", "--out", output]
    elif args.scenario == "legacy_invalid_option":
        arguments = ["--reml", "--reml-alg", 3, "--out", output]
    elif args.scenario == "ld_invalid_window":
        prefix = Path(args.data) / "gcta_legacy" / "toy"
        arguments = ["--bfile", prefix, "--ld-matrix", "--ld-wind", "invalid", "--out", output]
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
        arguments = ["--ld-file", score, "--ld-score-region", 10, "--out", output]
    elif args.scenario == "unwritable_output":
        prefix = Path(args.data) / "gcta_legacy" / "toy"
        arguments = ["--bfile", prefix, "--make-grm", "--out", work / "absent" / "result"]
    elif args.scenario == "grm_short_write":
        if not Path("/dev/full").exists():
            print("SKIP: /dev/full is unavailable")
            return
        work.mkdir(parents=True, exist_ok=True)
        for suffix in (".grm.bin", ".grm.N.bin"):
            link = Path(f"{output}{suffix}")
            if link.exists() or link.is_symlink():
                link.unlink()
            link.symlink_to("/dev/full")
        prefix = Path(args.data).resolve() / "gcta_legacy" / "test"
        arguments = ["--bfile", prefix, "--make-grm", "--out", output]
    else:
        prefix = prepare_bed(args.data, work, args.scenario)
        arguments = ["--bfile", prefix, "--make-grm", "--out", output]
    expect_error(args.gcta, work, args.scenario, arguments)
    if args.scenario == "legacy_invalid_option":
        console = (work / f"{args.scenario}.console").read_text(encoding="utf-8")
        assert "Accepted options:" in console, "The legacy option parser was not entered"
    elif args.scenario == "ld_file_sparse":
        console = (work / f"{args.scenario}.console").read_text(encoding="utf-8")
        assert "at least 3 SNPs" in console, "Missing sparse-region diagnostic"
    print(f"Passed I/O error regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
