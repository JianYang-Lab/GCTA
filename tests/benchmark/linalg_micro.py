#!/usr/bin/env python3
"""Micro-benchmark driver for the linalg kernels.

Spawns the EXCLUDE_FROM_ALL linalg_benchmark executable once per measured run
through the shared measure() helper of run.py, so warmup, repeats and the
wall-clock capture stay external to the measured process. The driver records
operator, precision, backend, device id, operator repeat count, dimensions,
threads, repeat count, platform, CPU, source commit/dirty state, the binary SHA
and per-run elapsed/user/system/RSS plus median/min/max, and asserts that the
printed checksum stays identical across runs. Never registered with CTest:
timing must not gate commits.
"""

import argparse
import json
import platform
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run import ALLOCATOR_ENVIRONMENT, cpu_model, measure, sha256, source_state

OPERATORS = ("gemm", "folded_apply")
PRECISIONS = ("float", "double")
BACKENDS = ("cpu", "cuda", "metal")
CHECKPOINT_RE = re.compile(r"checksum=(\S+)")


def checksum_of(console_path):
    """Read the checksum the measured executable printed on its console."""
    match = CHECKPOINT_RE.search(console_path.read_text(encoding="utf-8"))
    assert match, f"benchmark printed no checksum; see {console_path}"
    return float(match.group(1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", required=True, help="path to the linalg_benchmark executable")
    parser.add_argument("--work", required=True)
    parser.add_argument("--operator", nargs="+", choices=OPERATORS, default=list(OPERATORS))
    parser.add_argument("--precision", nargs="+", choices=PRECISIONS, default=list(PRECISIONS))
    parser.add_argument("--backend", nargs="+", choices=BACKENDS, default=["cpu"])
    parser.add_argument("--device-id", type=int, default=0)
    parser.add_argument("--operator-repeats", type=int, default=1)
    parser.add_argument("--rows", type=int, default=1024)
    parser.add_argument("--inner", type=int, default=1024)
    parser.add_argument("--cols", type=int, default=256)
    parser.add_argument("--threads", nargs="+", type=int, default=(1, 4))
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--cpu-affinity", default=None)
    args = parser.parse_args()
    assert args.repeat > 0 and all(thread > 0 for thread in args.threads)
    assert args.device_id >= 0 and args.operator_repeats > 0
    assert args.rows > 0 and args.inner > 0 and args.cols > 0
    cpus = None
    if args.cpu_affinity is not None:
        cpus = [int(cpu) for cpu in args.cpu_affinity.split(",") if cpu]
        assert len(cpus) >= max(args.threads)
    benchmark = Path(args.benchmark).resolve()
    work = Path(args.work).resolve()
    source_commit, source_dirty = source_state()
    results = {
        "benchmark": str(benchmark),
        "binary_sha256": sha256(benchmark),
        "source_commit": source_commit,
        "source_dirty": source_dirty,
        "platform": platform.platform(),
        "cpu": cpu_model(),
        "rows": args.rows,
        "inner": args.inner,
        "cols": args.cols,
        "backends": args.backend,
        "device_id": args.device_id,
        "operator_repeats": args.operator_repeats,
        "repeat": args.repeat,
        "cpu_affinity": args.cpu_affinity,
        "allocator_environment": ALLOCATOR_ENVIRONMENT,
        "measurements": {},
    }
    for backend in args.backend:
        for operator in args.operator:
            for precision in args.precision:
                for threads in args.threads:
                    label = f"{backend}_{operator}_{precision}_threads_{threads}"
                    combo_work = work / label
                    command = [
                        benchmark,
                        "--operator",
                        operator,
                        "--precision",
                        precision,
                        "--backend",
                        backend,
                        "--device-id",
                        args.device_id,
                        "--rows",
                        args.rows,
                        "--inner",
                        args.inner,
                        "--cols",
                        args.cols,
                        "--context-threads",
                        threads,
                        "--repeats",
                        args.operator_repeats,
                    ]
                    measure(command, combo_work, "warmup", threads, cpus)
                    reference_checksum = checksum_of(combo_work / "warmup.console")
                    measurements = []
                    for run_index in range(args.repeat):
                        measurements.append(measure(command, combo_work, f"run_{run_index}", threads, cpus))
                        run_checksum = checksum_of(combo_work / f"run_{run_index}.console")
                        assert run_checksum == reference_checksum, (
                            f"checksum changed between identical runs: {reference_checksum} -> {run_checksum}"
                        )
                    elapsed = [measurement["elapsed_seconds"] for measurement in measurements]
                    results["measurements"][label] = {
                        "operator": operator,
                        "precision": precision,
                        "backend": backend,
                        "device_id": args.device_id,
                        "operator_repeats": args.operator_repeats,
                        "threads": threads,
                        "checksum": reference_checksum,
                        "runs": measurements,
                        "median_elapsed_seconds": statistics.median(elapsed),
                        "min_elapsed_seconds": min(elapsed),
                        "max_elapsed_seconds": max(elapsed),
                    }
                    print(
                        f"{label}: median={statistics.median(elapsed):.6f}s "
                        f"range={min(elapsed):.6f}-{max(elapsed):.6f}s, "
                        f"peak RSS={max(item['max_rss_kb'] for item in measurements)} KiB, "
                        f"checksum={reference_checksum:.9g}"
                    )
    results_path = work / "linalg_micro.json"
    results_path.parent.mkdir(parents=True, exist_ok=True)
    results_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Saved raw benchmark measurements to {results_path}")


if __name__ == "__main__":
    main()
