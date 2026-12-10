#!/usr/bin/env python3

"""Multi-file input regression through the typed grm and data commands.

`grm build` accepts `--mbfile`, `--mbgen` and `--mpfile` lists; `data
make-bed` carries the multi-PLINK list. The bare --make-grm was the v2
full-sample builder, so the `--mbfile` GRM rides `grm build --mbfile --part
1 1` (artifacts suffixed `.part_1_1`) while BGEN/PGEN sources select the
same builder automatically and stay unsuffixed; every GRM is checked against
an independent formula, the converted fileset against the concatenated
fixtures. The deliberate gaps stay rejections: multi-file make-bed exists
for `--mbfile` only, so `--mbgen`/`--mpfile` sources are usage errors on
`data make-bed` and `data sum-geno-x` (the pinned reference's products for
those combinations are corrupt or empty).
"""

import argparse
import math
import os
import subprocess
from pathlib import Path

from bgen import write_bgen
from gcta_runner import assert_floats_close, assert_grm_equal, read_floats, run_gcta
from pgen import write_pgen
from plink import expected_grm, synthetic_markers, write_plink

MARKERS = synthetic_markers(sample_count=8, marker_count=8)
PARTITIONS = (MARKERS[:3], MARKERS[3:])


def expect_rejection(gcta, work, name, arguments):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    command = [str(Path(gcta).resolve()), *map(str, arguments)]
    result = subprocess.run(
        command,
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 2, f"{name}: expected usage rejection exit 2, got {result.returncode}:\n{result.stdout}"
    assert not (work / f"{name}.log").exists(), f"{name}: usage rejection created a log file"
    assert "Accepted options:" not in result.stdout, f"{name}: unexpected legacy fallback"


def make_fixture(work_dir, scenario):
    work_dir = Path(work_dir)
    prefixes = []
    for index, markers in enumerate(PARTITIONS):
        prefix = work_dir / "input" / f"part{index}"
        if scenario == "mbfile":
            write_plink(prefix, markers)
        elif scenario == "mbgen":
            write_bgen(prefix, markers)
        else:
            write_pgen(prefix, markers)
        prefixes.append(prefix)
    list_path = work_dir / "files.txt"
    if scenario == "mbgen":
        list_path.write_text("".join(f"{prefix.with_suffix('.bgen')}\n" for prefix in prefixes), encoding="utf-8")
    else:
        list_path.write_text("".join(f"{prefix}\n" for prefix in prefixes), encoding="utf-8")
    return prefixes, list_path


def check_make_bed(gcta, work_dir, prefixes, list_path, threads):
    output = run_gcta(
        gcta,
        work_dir,
        "converted",
        ["data", "make-bed", "--mbfile", list_path],
        threads=threads,
    )
    expected = Path(work_dir) / "input" / "expected"
    write_plink(expected, MARKERS)
    assert output.with_suffix(".bed").read_bytes() == expected.with_suffix(".bed").read_bytes()
    expected_bim = "".join(
        "\t".join(line.split()) + "\n"
        for prefix in prefixes
        for line in prefix.with_suffix(".bim").read_text(encoding="utf-8").splitlines()
    )
    assert output.with_suffix(".bim").read_text(encoding="utf-8") == expected_bim
    expected_fam = "".join(f"F1\tI{index}\t0\t0\t0\tnan\n" for index in range(len(MARKERS[0])))
    assert output.with_suffix(".fam").read_text(encoding="utf-8") == expected_fam
    return output


def main():
    parser = argparse.ArgumentParser(description="GCTA multi-file input regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=("mbfile", "mbgen", "mpfile"))
    args = parser.parse_args()
    if args.scenario == "mbgen":
        valid_marker_count = sum(min(marker) != max(marker) for marker in MARKERS)
        expected_values = []
        for row in range(len(MARKERS[0])):
            for column in range(row + 1):
                total = 0.0
                for marker in MARKERS:
                    mean = sum(marker) / len(marker)
                    variance = sum((value - mean) ** 2 for value in marker) / (len(marker) - 1)
                    scale = math.sqrt(1.0 / variance) if variance > 1e-50 else 0.0
                    total += (marker[row] - mean) * (marker[column] - mean) * scale * scale
                expected_values.append(total / valid_marker_count)
        expected_counts = [float(valid_marker_count)] * 36
    else:
        expected_values, expected_counts = expected_grm(MARKERS, 0)
    outputs = []
    converted = []
    for threads in (1, 4):
        work = Path(args.work) / f"threads_{threads}"
        prefixes, list_path = make_fixture(work, args.scenario)
        arguments = ["grm", "build", f"--{args.scenario}", list_path]
        if args.scenario == "mbfile":
            # The bare --make-grm is the v2 full-sample builder; --part 1 1
            # keeps that route for the PLINK list and suffixes the artifacts.
            # BGEN/PGEN sources select the same builder automatically and
            # write unsuffixed artifacts.
            arguments.extend(("--part", 1, 1))
        if args.scenario == "mbgen":
            arguments.extend(("--sample", prefixes[0].with_suffix(".sample")))
        output = run_gcta(args.gcta, work, "grm", arguments, threads=threads)
        grm_prefix = f"{output}.part_1_1" if args.scenario == "mbfile" else str(output)
        assert_floats_close(read_floats(Path(f"{grm_prefix}.grm.bin")), expected_values, output)
        assert read_floats(Path(f"{grm_prefix}.grm.N.bin")) == expected_counts
        outputs.append(grm_prefix)
        if args.scenario == "mbfile":
            converted.append(check_make_bed(args.gcta, work, prefixes, list_path, threads))
    assert_grm_equal(*outputs)
    if args.scenario == "mbfile":
        for suffix in (".bed", ".bim", ".fam"):
            assert converted[0].with_suffix(suffix).read_bytes() == converted[1].with_suffix(suffix).read_bytes()
    else:
        # make-bed has no multi-file BGEN/PGEN form and sum-geno-x has no
        # multi-file probability source: both stay usage rejections.
        sample = (Path(args.work) / "threads_1" / "input" / "part0").with_suffix(".sample")
        if args.scenario == "mbgen":
            reject_arguments = ["--mbgen", list_path, "--sample", sample]
        else:
            reject_arguments = ["--mpfile", list_path]
        expect_rejection(
            args.gcta,
            Path(args.work) / "rejections",
            f"make_bed_{args.scenario}_rejected",
            ["data", "make-bed", *reject_arguments, "--out", "make_bed_rejected"],
        )
        expect_rejection(
            args.gcta,
            Path(args.work) / "rejections",
            f"sum_geno_x_{args.scenario}_rejected",
            ["data", "sum-geno-x", *reject_arguments, "--out", "sum_geno_x_rejected"],
        )
    print(f"Passed multi-file regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
