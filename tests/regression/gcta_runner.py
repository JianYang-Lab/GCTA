import math
import os
import re
import struct
import subprocess
import sys
from pathlib import Path


def remind_baseline_checksums():
    print(
        "Baselines updated; refresh tests/baselines/manifest.json from the repository root with: "
        "python3 tests/audit_baselines.py --write"
    )


def baseline_path(data_dir, name, write=False):
    """Locate a regression baseline.

    Results that legitimately differ between BLAS/LAPACK implementations
    get a per-platform override under baselines/<sys.platform>/. Everything
    else keeps using the shared baseline. With write=True the platform
    override is returned so updating on one platform never rewrites
    another platform's baseline.
    """
    shared = Path(data_dir).parent / "baselines" / name
    if sys.platform == "linux":
        return shared
    override = shared.parent / sys.platform / name
    if write:
        override.parent.mkdir(parents=True, exist_ok=True)
        return override
    return override if override.exists() else shared


def preload_library(path):
    """Append a test-only interposition library to the preload variable.

    run_gcta copies this environment into every gcta child process. macOS has
    no LD_PRELOAD: dyld applies the shim only when DYLD_INSERT_LIBRARIES
    names it. The library is appended rather than substituted so that a
    sanitizer runtime, which must stay first, keeps its position.
    """
    variable = "DYLD_INSERT_LIBRARIES" if sys.platform == "darwin" else "LD_PRELOAD"
    existing = os.environ.get(variable)
    os.environ[variable] = (f"{existing}:" if existing else "") + path


def run_gcta(gcta, work_dir, name, arguments, threads=1, timeout=120, thread_flag="--threads"):
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    output = work_dir / name
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["MKL_DYNAMIC"] = "FALSE"
    # Accelerate, the BLAS of the macOS build, reads neither OMP_NUM_THREADS
    # nor MKL_NUM_THREADS: this is what keeps it within the thread count.
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    command = [
        str(Path(gcta).resolve()),
        *(str(argument.resolve() if isinstance(argument, Path) else argument) for argument in arguments),
        "--out",
        str(output),
        thread_flag,
        str(threads),
    ]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
        check=False,
    )
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 0, (
        f"GCTA failed with exit code {result.returncode}: {' '.join(command)}\n{result.stdout}"
    )
    return output


def read_floats(path):
    data = Path(path).read_bytes()
    assert len(data) % 4 == 0, f"Invalid float file size: {path}"
    return [item[0] for item in struct.iter_unpack("<f", data)]


def assert_floats_close(actual, expected, path, rel_tol=2e-6, abs_tol=2e-6):
    assert len(actual) == len(expected), f"Element count mismatch for {path}: {len(actual)} != {len(expected)}"
    for index, (observed, reference) in enumerate(zip(actual, expected, strict=False)):
        assert math.isfinite(observed), f"Non-finite value at {path}[{index}]: {observed}"
        assert math.isclose(observed, reference, rel_tol=rel_tol, abs_tol=abs_tol), (
            f"Value mismatch at {path}[{index}]: {observed} != {reference}"
        )


def read_table(path):
    return [line.split() for line in Path(path).read_text(encoding="utf-8").splitlines()]


def assert_tables_close(actual, expected, rel_tol=2e-5, abs_tol=1e-6):
    actual_rows = read_table(actual)
    expected_rows = read_table(expected)
    assert len(actual_rows) == len(expected_rows), (
        f"Row count mismatch for {actual}: {len(actual_rows)} != {len(expected_rows)}"
    )
    for row_index, (actual_row, expected_row) in enumerate(zip(actual_rows, expected_rows, strict=False)):
        assert len(actual_row) == len(expected_row), f"Column count mismatch at {actual}:{row_index + 1}"
        for column_index, (observed, reference) in enumerate(zip(actual_row, expected_row, strict=False)):
            if observed == reference:
                continue
            try:
                observed_number = float(observed)
                reference_number = float(reference)
            except ValueError as error:
                raise AssertionError(
                    f"Text mismatch at {actual}:{row_index + 1}:{column_index + 1}: {observed} != {reference}"
                ) from error
            if math.isnan(observed_number) and math.isnan(reference_number):
                continue
            assert math.isclose(observed_number, reference_number, rel_tol=rel_tol, abs_tol=abs_tol), (
                f"Value mismatch at {actual}:{row_index + 1}:{column_index + 1}: {observed} != {reference}"
            )


def assert_grm_equal(first, second, rel_tol=2e-6, abs_tol=2e-6):
    first = Path(first)
    second = Path(second)
    for suffix in ("grm.bin", "grm.N.bin"):
        first_path = Path(f"{first}.{suffix}")
        second_path = Path(f"{second}.{suffix}")
        first_data = first_path.read_bytes()
        second_data = second_path.read_bytes()
        if first_data == second_data:
            continue
        assert suffix == "grm.bin", f"Count mismatch: {first_path}"
        assert_floats_close(read_floats(first_path), read_floats(second_path), first_path, rel_tol, abs_tol)
    assert Path(f"{first}.grm.id").read_bytes() == Path(f"{second}.grm.id").read_bytes()


def assert_compute_device_line(log_path, device="cpu", gpu_id=None):
    """Assert exactly one well-formed Compute device: line, or none for device=None."""
    device_lines = [
        line for line in Path(log_path).read_text(encoding="utf-8").splitlines() if line.startswith("Compute device:")
    ]
    if device is None:
        assert not device_lines, f"Unexpected Compute device line in {log_path}: {device_lines}"
        return
    assert len(device_lines) == 1, f"Expected one Compute device line in {log_path}, got {device_lines}"
    if device == "cpu":
        pattern = r"Compute device: cpu \(.+\)"
    else:
        gpu_part = r"\d+" if gpu_id is None else str(gpu_id)
        pattern = rf"Compute device: {re.escape(device)} \(gpu-id {gpu_part}: .+\)"
    assert re.fullmatch(pattern, device_lines[0]), f"Malformed Compute device line in {log_path}: {device_lines[0]!r}"


def assert_compute_device_from_arguments(log_path, arguments):
    """Assert the Compute device line selected by typed-command arguments."""
    device = arguments[arguments.index("--device") + 1] if "--device" in arguments else "cpu"
    gpu_id = int(arguments[arguments.index("--gpu-id") + 1]) if "--gpu-id" in arguments else None
    assert_compute_device_line(log_path, device=device, gpu_id=gpu_id)
