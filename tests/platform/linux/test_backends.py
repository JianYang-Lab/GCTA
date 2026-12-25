#!/usr/bin/env python3

"""Numerical backend selection against the typed `grm build` command.

The retired raw `--make-grm --make-grm-alg` spelling is gone from the binary;
the typed `grm build --algorithm` run keeps the MKL/OpenBLAS runtime backend
switch (Linux only), the invalid-backend runtime error, and the
unavailable-library error. Every GRM is checked against the independent
VanRaden/Yang oracle.
"""

import argparse
import ctypes.util
import os
import platform
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "regression"))
from gcta_runner import assert_compute_device_line, assert_floats_close, read_floats, run_gcta
from plink import expected_grm, synthetic_markers, write_plink
from test_errors import expect_error


def main():
    parser = argparse.ArgumentParser(description="GCTA numerical backend regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", default="grm", choices=("grm",))
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="accepted for uniform typed-test interfaces; the backend oracle is typed-only",
    )
    args = parser.parse_args()
    if platform.system() != "Linux":
        print("SKIP: runtime backend selection is currently implemented on Linux")
        return
    markers = synthetic_markers()
    for backend in ("mkl", "openblas"):
        if backend == "openblas" and not ctypes.util.find_library("openblaso"):
            print("SKIP: OpenBLAS is unavailable")
            continue
        for threads in (1, 4):
            for algorithm in (0, 1):
                work = Path(args.work) / backend / f"threads_{threads}" / f"algorithm_{algorithm}"
                prefix = work / "input" / "synthetic"
                sample_ids = write_plink(prefix, markers)
                os.environ["GCTA_NUMERIC_BACKEND"] = backend
                output = run_gcta(
                    args.gcta,
                    work,
                    "grm",
                    ["grm", "build", "--bfile", prefix, "--algorithm", algorithm, "--part", "1", "1"],
                    threads=threads,
                )
                expected, counts = expected_grm(markers, algorithm)
                output = Path(f"{output}.part_1_1")
                assert_floats_close(read_floats(Path(f"{output}.grm.bin")), expected, output)
                assert read_floats(Path(f"{output}.grm.N.bin")) == counts
                expected_ids = "".join(f"{fid}\t{iid}\n" for fid, iid in sample_ids)
                assert Path(f"{output}.grm.id").read_text(encoding="utf-8") == expected_ids
                log = Path(f"{output}.log").read_text(encoding="utf-8")
                assert f"GRM BLAS backend: {backend.upper()}" in log
                assert_compute_device_line(f"{output}.log", device="cpu")
                assert "Error:" not in log
    os.environ["GCTA_NUMERIC_BACKEND"] = "invalid"
    invalid_work = Path(args.work) / "invalid"
    expect_error(
        args.gcta,
        invalid_work,
        "invalid_backend",
        ["grm", "build", "--bfile", prefix, "--out", invalid_work / "result"],
    )
    # The "OpenBLAS unavailable" diagnostic needs a host without libopenblaso;
    # the preloaded shim hides the library from dlopen instead, appended after
    # any sanitizer runtime already in LD_PRELOAD.
    shim = os.environ.get("GCTA_TEST_DLOPEN_OPENBLAS_UNAVAILABLE_LIBRARY")
    if not shim:
        print("SKIP: the dlopen shim is not configured")
        return
    os.environ["GCTA_NUMERIC_BACKEND"] = "openblas"
    existing_preload = os.environ.get("LD_PRELOAD")
    os.environ["LD_PRELOAD"] = (f"{existing_preload}:" if existing_preload else "") + shim
    unavailable_work = Path(args.work) / "unavailable"
    expect_error(
        args.gcta,
        unavailable_work,
        "openblas_unavailable",
        ["grm", "build", "--bfile", prefix, "--out", unavailable_work / "result"],
    )
    console = (unavailable_work / "openblas_unavailable.console").read_text(encoding="utf-8")
    assert "OpenBLAS was requested but libopenblaso with dsyrk/dgemm is unavailable." in console, console
    print("Passed numerical backend regression scenario: grm")


if __name__ == "__main__":
    main()
