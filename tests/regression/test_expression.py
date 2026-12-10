#!/usr/bin/env python3

"""Expression (ERM) and eCOJO regression on the typed command tree.

`gcta64 erm` carries the standardized/centered/individual algorithms and gz
output; `gcta64 ecojo select|blup` carries the selection and BLUP analyses.
The ERM and eCOJO products keep their independent formulas; file-content and
write failures keep the workflow diagnostics at runtime, while out-of-range
algorithm values are parse-time usage rejections.
"""

import argparse
import gzip
import math
import os
import subprocess
from pathlib import Path

from gcta_runner import assert_floats_close, assert_grm_equal, assert_tables_close, read_floats, read_table, run_gcta
from test_errors import expect_error

PROBE_DATA = [
    [1.0, 2.0, None, 4.0],
    [2.0, 0.0, 3.0, None],
    [3.0, 1.0, 2.0, 2.0],
    [4.0, 3.0, 1.0, 0.0],
    [5.0, 2.0, 0.0, 1.0],
]


def write_expression(path, data=PROBE_DATA):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = "FID IID " + " ".join(f"P{index}" for index in range(len(data[0]))) + "\n"
    path.write_text(
        header
        + "".join(
            f"F{index} I{index} " + " ".join("-9" if value is None else str(value) for value in row) + "\n"
            for index, row in enumerate(data)
        ),
        encoding="utf-8",
    )


def expected_erm(algorithm, data=PROBE_DATA):
    sample_count = len(data)
    probe_count = len(data[0])
    transformed = [[0.0] * probe_count for _ in range(sample_count)]
    variances = [0.0] * probe_count
    if algorithm < 2:
        for probe in range(probe_count):
            observed = [row[probe] for row in data if row[probe] is not None]
            mean = sum(observed) / len(observed)
            centered = [(row[probe] - mean) if row[probe] is not None else 0.0 for row in data]
            scale = math.sqrt(sum(value * value for value in centered) / (len(observed) - 1))
            for sample in range(sample_count):
                transformed[sample][probe] = centered[sample] / scale if algorithm == 0 else centered[sample]
            variances[probe] = sum(value * value for value in centered) / (len(observed) - 1)
    else:
        for sample, row in enumerate(data):
            observed = [value for value in row if value is not None]
            mean = sum(observed) / len(observed)
            transformed[sample] = [(value - mean) if value is not None else 0.0 for value in row]

    raw = []
    denominators = []
    diagonal = []
    for row in range(sample_count):
        for column in range(row + 1):
            common = [
                probe
                for probe in range(probe_count)
                if data[row][probe] is not None and data[column][probe] is not None
            ]
            numerator = sum(transformed[row][probe] * transformed[column][probe] for probe in common)
            if algorithm == 0:
                denominator = float(len(common))
            elif algorithm == 1:
                denominator = sum(variances[probe] for probe in common)
            else:
                row_ssx = sum(transformed[row][probe] ** 2 for probe in common)
                column_ssx = sum(transformed[column][probe] ** 2 for probe in common)
                denominator = math.sqrt(row_ssx * column_ssx)
            raw.append(numerator / denominator if denominator > 0.0 else 0.0)
            denominators.append(denominator)
            if row == column:
                diagonal.append(raw[-1])
    scale = sum(diagonal) / sample_count
    return [value / scale for value in raw], denominators


def run_erm(gcta, work_dir, scenario, threads, data=PROBE_DATA):
    expression = Path(work_dir) / "input" / "expression.txt"
    write_expression(expression, data)
    algorithm = {"erm_std": 0, "erm_center": 1, "erm_individual": 2}[scenario]
    option = [] if algorithm == 0 else ["--algorithm", str(algorithm + 1)]
    arguments = ["erm", "--efile", expression, *option]
    output = run_gcta(gcta, work_dir, "erm", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    prefix = Path(f"{output}.E")
    expected, expected_denominators = expected_erm(algorithm, data)
    assert_floats_close(read_floats(Path(f"{prefix}.grm.bin")), expected, prefix)
    assert_floats_close(read_floats(Path(f"{prefix}.grm.N.bin")), expected_denominators, prefix)
    ids = Path(f"{prefix}.grm.id").read_text(encoding="utf-8").splitlines()
    assert ids == [f"F{index}\tI{index}" for index in range(len(data))]
    return prefix


def run_erm_gz(gcta, work_dir, threads, data=PROBE_DATA):
    expression = Path(work_dir) / "input" / "expression.txt"
    write_expression(expression, data)
    arguments = ["erm", "--efile", expression, "--output-format", "gz"]
    output = run_gcta(gcta, work_dir, "erm", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    result = Path(f"{output}.E.grm.gz")
    expected, expected_denominators = expected_erm(0, data)
    with gzip.open(result, "rt", encoding="utf-8") as stream:
        rows = [line.split() for line in stream.read().splitlines()]
    assert len(rows) == len(expected)
    index = 0
    for row in range(len(data)):
        for column in range(row + 1):
            assert rows[index][:2] == [str(row + 1), str(column + 1)]
            assert math.isclose(float(rows[index][2]), expected_denominators[index], rel_tol=2e-5, abs_tol=1e-6)
            assert math.isclose(float(rows[index][3]), expected[index], rel_tol=2e-5, abs_tol=1e-6)
            index += 1
    ids = Path(f"{output}.E.grm.id").read_text(encoding="utf-8").splitlines()
    assert ids == [f"F{index}\tI{index}" for index in range(len(data))]
    return result


def run_erm_shared_missing(gcta, work_dir):
    data = [
        [1.0, 2.0, None, 4.0],
        [2.0, None, None, 1.0],
        [3.0, 1.0, None, 2.0],
        [4.0, None, 1.0, None],
        [5.0, 2.0, 0.0, None],
    ]
    work_dir = Path(work_dir)
    for scenario in ("erm_std", "erm_center", "erm_individual"):
        single = run_erm(gcta, work_dir / scenario / "single", scenario, 1, data)
        multi = run_erm(gcta, work_dir / scenario / "multi", scenario, 4, data)
        assert_grm_equal(single, multi)
    single = run_erm_gz(gcta, work_dir / "erm_gz" / "single", 1, data)
    multi = run_erm_gz(gcta, work_dir / "erm_gz" / "multi", 4, data)
    with gzip.open(single, "rt", encoding="utf-8") as stream:
        single_text = stream.read()
    with gzip.open(multi, "rt", encoding="utf-8") as stream:
        multi_text = stream.read()
    assert single_text == multi_text


def expect_rejection(gcta, work, name, arguments):
    """A typed parse rejection: exit 2, no log, no legacy fallback banner."""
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


def expect_duplicate_probe(gcta, work_dir):
    expression = Path(work_dir) / "input" / "duplicate.txt"
    expression.parent.mkdir(parents=True, exist_ok=True)
    expression.write_text("FID IID P0 P0\nF0 I0 1 2\n", encoding="utf-8")
    output = Path(work_dir) / "duplicate"
    expect_error(gcta, Path(work_dir), "duplicate", ["erm", "--efile", expression, "--out", output])
    console = (Path(work_dir) / "duplicate.console").read_text(encoding="utf-8")
    assert "duplicated probe names found" in console


def expect_duplicate_sample(gcta, work_dir):
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "duplicate.txt"
    expression.parent.mkdir(parents=True, exist_ok=True)
    expression.write_text("FID IID P0\nF0 I0 1\nF0 I0 2\n", encoding="utf-8")
    output = work_dir / "duplicate"
    expect_error(gcta, work_dir, "duplicate", ["erm", "--efile", expression, "--out", output])
    console = (work_dir / "duplicate.console").read_text(encoding="utf-8")
    assert 'Duplicate individual ID found: "F0\tI0".' in console
    assert "Accepted options:" not in console


def expect_invalid_erm_algorithm(gcta, work_dir):
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "expression.txt"
    write_expression(expression)
    output = work_dir / "invalid"
    # Out-of-range algorithm values fail the typed validation before any
    # data is read: exit 2 without a log.
    expect_rejection(
        gcta,
        work_dir,
        "invalid",
        ["erm", "--efile", expression, "--algorithm", "invalid", "--out", output],
    )
    console = (work_dir / "invalid.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console


def expect_erm_gz_io_error(gcta, work_dir):
    if not Path("/dev/full").exists():
        print("SKIP: /dev/full is unavailable")
        return
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "expression.txt"
    write_expression(expression)
    output = work_dir / "full"
    result = Path(f"{output}.E.grm.gz")
    if result.is_symlink():
        result.unlink()
    result.symlink_to("/dev/full")
    arguments = ["erm", "--efile", expression, "--output-format", "gz", "--out", output]
    expect_error(gcta, work_dir, "full", arguments)
    console = (work_dir / "full.console").read_text(encoding="utf-8")
    assert f"Error: failed to close [{result}]." in console
    assert "Accepted options:" not in console


ECOJO_DATA = [
    [1.0, 0.5],
    [0.0, 1.0],
    [-1.0, -0.5],
    [0.0, -1.0],
]
ECOJO_Z = [30.0, 30.0]
ECOJO_N = [100.0, 100.0]
ECOJO_LAMBDA = 0.5


def ecojo_correlation():
    centered = []
    for probe in range(2):
        values = [row[probe] for row in ECOJO_DATA]
        mean = sum(values) / len(values)
        centered.append([value - mean for value in values])
    numerator = sum(left * right for left, right in zip(centered[0], centered[1], strict=False))
    denominator = math.sqrt(sum(value * value for value in centered[0]) * sum(value * value for value in centered[1]))
    return numerator / denominator


def write_ecojo_summary(path, z_values=ECOJO_Z, n_values=ECOJO_N):
    Path(path).write_text(
        "Probe z N\n" + "".join(f"P{index} {z_value} {n_values[index]}\n" for index, z_value in enumerate(z_values)),
        encoding="utf-8",
    )


def write_ecojo_fixture(work_dir):
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "ecojo.txt"
    write_expression(expression, ECOJO_DATA)
    summary = work_dir / "ecojo.ma"
    write_ecojo_summary(summary)
    correlation = work_dir / "ecojo.cor"
    r_value = ecojo_correlation()
    correlation.write_text(f"P0 P1\n1 {r_value}\n{r_value} 1\n", encoding="utf-8")
    return expression, summary, correlation


def solve_2x2(matrix, vector):
    determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    return [
        (matrix[1][1] * vector[0] - matrix[0][1] * vector[1]) / determinant,
        (matrix[0][0] * vector[1] - matrix[1][0] * vector[0]) / determinant,
    ]


def ecojo_marginals(z_values=ECOJO_Z, n_values=ECOJO_N):
    betas = []
    se = []
    for z_value, n_value in zip(z_values, n_values, strict=False):
        scale = math.sqrt(z_value * z_value + n_value)
        if scale < 1e-30:
            betas.append(0.0)
            se.append(-1.0)
        else:
            betas.append(z_value / scale)
            se.append(1.0 / scale)
    return betas, se


def check_ecojo_blup(result, expected_b, expected_se, expected_blup, z_values=ECOJO_Z, n_values=ECOJO_N):
    rows = read_table(result)
    assert rows[0] == ["Probe", "b", "se", "z", "n", "b_blup"]
    assert len(rows) == len(expected_b) + 1
    for index, row in enumerate(rows[1:]):
        assert row[0] == f"P{index}"
        assert math.isclose(float(row[1]), expected_b[index], rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[2]), expected_se[index], rel_tol=2e-5, abs_tol=1e-6)
        assert row[3] == str(int(z_values[index]))
        assert row[4] == str(int(n_values[index]))
        assert math.isclose(float(row[5]), expected_blup[index], rel_tol=2e-5, abs_tol=1e-6)


def check_ecojo_selection(result, expected):
    rows = read_table(result)
    assert rows[0] == ["Probe", "b", "se", "z", "n", "bJ", "bJ_se", "zJ", "pJ"]
    assert len(rows) == len(expected) + 1
    for row, values in zip(rows[1:], expected, strict=False):
        probe, beta, se, z_value, n_value, expected_bj, expected_sej = values
        assert row[0] == probe
        assert math.isclose(float(row[1]), beta, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[2]), se, rel_tol=2e-5, abs_tol=1e-6)
        assert row[3] == str(int(z_value))
        assert row[4] == str(int(n_value))
        expected_zj = expected_bj / expected_sej
        expected_p = math.erfc(abs(expected_zj) / math.sqrt(2.0))
        assert math.isclose(float(row[5]), expected_bj, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[6]), expected_sej, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[7]), expected_zj, rel_tol=2e-5, abs_tol=1e-6)
        assert math.isclose(float(row[8]), expected_p, rel_tol=2e-5, abs_tol=1e-100)


def run_ecojo_select(gcta, work_dir, threads, collinear=None):
    expression, summary, _ = write_ecojo_fixture(work_dir)
    arguments = ["ecojo", "select", summary, "--efile", expression]
    if collinear is not None:
        arguments.extend(("--collinearity", collinear))
    output = run_gcta(gcta, work_dir, "select", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    result = Path(f"{output}.slct.ecojo")
    betas, se = ecojo_marginals()
    r_value = ecojo_correlation()
    correlation = [[1.0, r_value], [r_value, 1.0]]
    selected = [0] if collinear is not None else [0, 1]
    expected_bj = [betas[0]] if collinear is not None else solve_2x2(correlation, betas)
    inverse_diagonal = 1.0 if collinear is not None else 1.0 / (1.0 - r_value * r_value)
    expected = [
        (
            f"P{index}",
            betas[index],
            se[index],
            ECOJO_Z[index],
            ECOJO_N[index],
            expected_bj[position],
            math.sqrt(inverse_diagonal / ECOJO_N[index]),
        )
        for position, index in enumerate(selected)
    ]
    check_ecojo_selection(result, expected)
    return result


def run_ecojo_blup(gcta, work_dir, threads):
    expression, summary, correlation = write_ecojo_fixture(work_dir)
    outputs = []
    for name, option, data in (
        ("blup_file", "--efile", expression),
        ("blup_cor", "--e-cor", correlation),
    ):
        arguments = ["ecojo", "blup", summary, option, data, ECOJO_LAMBDA]
        output = run_gcta(gcta, work_dir, name, arguments, threads=threads)
        assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
        outputs.append(Path(f"{output}.blup.ecojo"))
    betas, se = ecojo_marginals()
    r_value = ecojo_correlation()
    diagonal = 1.0 + 2.0 * (1.0 / ECOJO_LAMBDA - 1.0) / (sum(ECOJO_N) / 2.0)
    expected_blup = solve_2x2([[diagonal, r_value], [r_value, diagonal]], betas)
    for result in outputs:
        check_ecojo_blup(result, betas, se, expected_blup)
    assert_tables_close(*outputs)
    return outputs[0]


def run_ecojo_single_signal(gcta, work_dir, threads):
    expression, summary, _ = write_ecojo_fixture(work_dir)
    z_values = [9, 0]
    n_values = [100, 100]
    write_ecojo_summary(summary, z_values, n_values)
    arguments = ["ecojo", "select", summary, "--efile", expression]
    output = run_gcta(gcta, work_dir, "single_signal", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    result = Path(f"{output}.slct.ecojo")
    betas, se = ecojo_marginals(z_values, n_values)
    check_ecojo_selection(result, [("P0", betas[0], se[0], 9, 100, betas[0], 0.1)])
    return result


def run_ecojo_backward(gcta, work_dir, threads):
    expression, summary, _ = write_ecojo_fixture(work_dir)
    z_values = [30, 30]
    n_values = [1, 100]
    write_ecojo_summary(summary, z_values, n_values)
    arguments = ["ecojo", "select", summary, "--efile", expression, "--p-cutoff", 0.01]
    output = run_gcta(gcta, work_dir, "backward", arguments, threads=threads)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console
    assert "Performing backward elimination..." in console
    result = Path(f"{output}.slct.ecojo")
    betas, se = ecojo_marginals(z_values, n_values)
    check_ecojo_selection(result, [("P1", betas[1], se[1], 30, 100, betas[1], 0.1)])
    return result


def run_ecojo_many_signals(gcta, work_dir, threads):
    data = [
        [1, 1, 1, 1, 1, 1],
        [-1, 1, -1, 1, -1, 1],
        [1, -1, -1, 1, 1, -1],
        [-1, -1, 1, 1, -1, -1],
        [1, 1, 1, -1, -1, -1],
        [-1, 1, -1, -1, 1, -1],
        [1, -1, -1, -1, -1, 1],
        [-1, -1, 1, -1, 1, 1],
    ]
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "ecojo.txt"
    write_expression(expression, data)
    z_values = [30] * 6
    n_values = [100] * 6
    summary = work_dir / "ecojo.ma"
    write_ecojo_summary(summary, z_values, n_values)
    arguments = ["ecojo", "select", summary, "--efile", expression]
    output = run_gcta(gcta, work_dir, "many_signals", arguments, threads=threads)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console
    assert "5 associated probes have been selected." in console
    result = Path(f"{output}.slct.ecojo")
    betas, se = ecojo_marginals(z_values, n_values)
    expected = [(f"P{index}", betas[index], se[index], 30, 100, betas[index], 0.1) for index in range(6)]
    check_ecojo_selection(result, expected)
    return result


def run_ecojo_collinear_skip(gcta, work_dir, threads):
    data = [
        [1.0, -0.9, 1.0],
        [1.0, -1.1, -1.0],
        [-1.0, 0.9, -1.0],
        [-1.0, 1.1, 1.0],
    ]
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "ecojo.txt"
    write_expression(expression, data)
    z_values = [30] * 3
    n_values = [100] * 3
    summary = work_dir / "ecojo.ma"
    write_ecojo_summary(summary, z_values, n_values)
    arguments = [
        "ecojo",
        "select",
        summary,
        "--efile",
        expression,
        "--collinearity",
        0.9,
    ]
    output = run_gcta(gcta, work_dir, "collinear_skip", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    result = Path(f"{output}.slct.ecojo")
    betas, se = ecojo_marginals(z_values, n_values)
    expected = [(f"P{index}", betas[index], se[index], 30, 100, betas[index], 0.1) for index in (0, 2)]
    check_ecojo_selection(result, expected)
    return result


def run_ecojo_blup_zero(gcta, work_dir, threads):
    expression, summary, _ = write_ecojo_fixture(work_dir)
    z_values = [0, 30]
    n_values = [0, 100]
    write_ecojo_summary(summary, z_values, n_values)
    arguments = ["ecojo", "blup", summary, "--efile", expression, ECOJO_LAMBDA]
    output = run_gcta(gcta, work_dir, "blup_zero", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    result = Path(f"{output}.blup.ecojo")
    betas, se = ecojo_marginals(z_values, n_values)
    diagonal = 1.0 + 2.0 * (1.0 / ECOJO_LAMBDA - 1.0) / (sum(n_values) / 2.0)
    r_value = ecojo_correlation()
    expected_blup = solve_2x2([[diagonal, r_value], [r_value, diagonal]], betas)
    check_ecojo_blup(result, betas, se, expected_blup, z_values, n_values)
    assert read_table(result)[1][1:5] == ["0", "-1", "0", "0"]
    return result


def run_ecojo_blup_lu(gcta, work_dir, threads):
    _, summary, correlation = write_ecojo_fixture(work_dir)
    correlation.write_text("P0 P1\n1 2\n2 1\n", encoding="utf-8")
    arguments = ["ecojo", "blup", summary, "--e-cor", correlation, ECOJO_LAMBDA]
    output = run_gcta(gcta, work_dir, "blup_lu", arguments, threads=threads)
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console
    assert "Note: no solution to LDLT decomposition. Switching to LU decomposition." in console
    result = Path(f"{output}.blup.ecojo")
    betas, se = ecojo_marginals()
    diagonal = 1.0 + 2.0 * (1.0 / ECOJO_LAMBDA - 1.0) / (sum(ECOJO_N) / 2.0)
    expected_blup = solve_2x2([[diagonal, 2.0], [2.0, diagonal]], betas)
    check_ecojo_blup(result, betas, se, expected_blup)
    return result


def expect_ecojo_too_many(gcta, work_dir):
    work_dir = Path(work_dir)
    expression = work_dir / "input" / "ecojo.txt"
    write_expression(expression, [[1.0]])
    summary = work_dir / "ecojo.ma"
    write_ecojo_summary(summary, [30], [100])
    output = work_dir / "too_many"
    arguments = ["ecojo", "select", summary, "--efile", expression, "--out", output]
    expect_error(gcta, work_dir, "too_many", arguments)
    console = (work_dir / "too_many.console").read_text(encoding="utf-8")
    assert (
        "too many probes. The number of probes in a joint analysis should not be larger than the sample size."
        in console
    )
    assert "Accepted options:" not in console


def expect_ecojo_output_errors(gcta, work_dir):
    work_dir = Path(work_dir)
    for action, action_name in (("slct", "select"), ("blup", "blup")):
        case_work = work_dir / action
        expression, summary, _ = write_ecojo_fixture(case_work)
        output = case_work / "output"
        result = Path(f"{output}.{action}.ecojo")
        result.mkdir(parents=True, exist_ok=True)
        arguments = ["ecojo", action_name, summary]
        if action == "slct":
            arguments.append("--efile")
            arguments.append(expression)
        else:
            arguments.extend(("--efile", expression, ECOJO_LAMBDA))
        expect_error(gcta, case_work, action, [*arguments, "--out", output])
        console = (case_work / f"{action}.console").read_text(encoding="utf-8")
        assert f"Error: cannot open file [{result}] to write." in console
        assert "Accepted options:" not in console


def run_ecojo_no_signal(gcta, work_dir, threads):
    expression, summary, _ = write_ecojo_fixture(work_dir)
    summary.write_text("Probe z N\nP0 0 100\nP1 0 100\n", encoding="utf-8")
    arguments = ["ecojo", "select", summary, "--efile", expression]
    output = run_gcta(gcta, work_dir, "no_signal", arguments, threads=threads)
    assert "Accepted options:" not in Path(f"{output}.console").read_text(encoding="utf-8")
    assert not Path(f"{output}.slct.ecojo").exists()
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "No probe has been selected." in console


def main():
    parser = argparse.ArgumentParser(description="GCTA expression workflow regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument(
        "--scenario",
        required=True,
        choices=(
            "erm_std",
            "erm_center",
            "erm_individual",
            "erm_gz",
            "erm_shared_missing",
            "erm_invalid_algorithm",
            "erm_gz_io_error",
            "duplicate_probe",
            "duplicate_sample",
            "ecojo_select",
            "ecojo_blup",
            "ecojo_no_signal",
            "ecojo_collinear",
            "ecojo_single_signal",
            "ecojo_backward",
            "ecojo_many_signals",
            "ecojo_collinear_skip",
            "ecojo_blup_zero",
            "ecojo_blup_lu",
            "ecojo_too_many",
            "ecojo_output_errors",
        ),
    )
    args = parser.parse_args()
    error_runners = {
        "duplicate_probe": expect_duplicate_probe,
        "duplicate_sample": expect_duplicate_sample,
        "erm_invalid_algorithm": expect_invalid_erm_algorithm,
        "erm_gz_io_error": expect_erm_gz_io_error,
        "ecojo_too_many": expect_ecojo_too_many,
        "ecojo_output_errors": expect_ecojo_output_errors,
    }
    if args.scenario in error_runners:
        error_runners[args.scenario](args.gcta, args.work)
    elif args.scenario == "erm_shared_missing":
        run_erm_shared_missing(args.gcta, args.work)
    elif args.scenario == "erm_gz":
        single = run_erm_gz(args.gcta, Path(args.work) / "single", 1)
        multi = run_erm_gz(args.gcta, Path(args.work) / "multi", 4)
        with gzip.open(single, "rt", encoding="utf-8") as stream:
            single_text = stream.read()
        with gzip.open(multi, "rt", encoding="utf-8") as stream:
            multi_text = stream.read()
        assert single_text == multi_text
    elif args.scenario.startswith("erm_"):
        single = run_erm(args.gcta, Path(args.work) / "single", args.scenario, 1)
        multi = run_erm(args.gcta, Path(args.work) / "multi", args.scenario, 4)
        assert_grm_equal(single, multi)
    elif args.scenario == "ecojo_no_signal":
        run_ecojo_no_signal(args.gcta, Path(args.work) / "single", 1)
        run_ecojo_no_signal(args.gcta, Path(args.work) / "multi", 4)
    else:
        runners = {
            "ecojo_select": run_ecojo_select,
            "ecojo_collinear": lambda *args: run_ecojo_select(*args, collinear=0.1),
            "ecojo_blup": run_ecojo_blup,
            "ecojo_single_signal": run_ecojo_single_signal,
            "ecojo_backward": run_ecojo_backward,
            "ecojo_many_signals": run_ecojo_many_signals,
            "ecojo_collinear_skip": run_ecojo_collinear_skip,
            "ecojo_blup_zero": run_ecojo_blup_zero,
            "ecojo_blup_lu": run_ecojo_blup_lu,
        }
        runner = runners[args.scenario]
        single = runner(args.gcta, Path(args.work) / "single", 1)
        multi = runner(args.gcta, Path(args.work) / "multi", 4)
        assert_tables_close(single, multi)
    print(f"Passed expression regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
