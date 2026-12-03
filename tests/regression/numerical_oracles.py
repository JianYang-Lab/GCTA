"""Independent numerical oracles for regression scenarios.

The helpers in this module are plain Python restatements of linear algebra and
data-file decoding.  They never call GCTA and never import its code; scenarios
compare GCTA output against these values.
"""

import math
import struct
from pathlib import Path


def read_float_values(path):
    data = Path(path).read_bytes()
    assert len(data) % 4 == 0, f"Invalid float file size: {path}"
    return [item[0] for item in struct.iter_unpack("<f", data)]


def read_grm_ids(prefix):
    rows = [line.split() for line in Path(f"{prefix}.grm.id").read_text(encoding="utf-8").splitlines() if line]
    assert rows, f"Empty GRM id file for {prefix}"
    return [(fields[0], fields[1]) for fields in rows]


def read_dense_grm(prefix):
    """Read a lower-triangle .grm.bin file into a symmetric matrix."""
    ids = read_grm_ids(prefix)
    sample_count = len(ids)
    values = read_float_values(f"{prefix}.grm.bin")
    assert len(values) == sample_count * (sample_count + 1) // 2, f"Unexpected GRM size for {prefix}"
    matrix = [[0.0] * sample_count for _ in range(sample_count)]
    index = 0
    for row in range(sample_count):
        for column in range(row + 1):
            matrix[row][column] = matrix[column][row] = values[index]
            index += 1
    return ids, matrix


def read_grm_counts(prefix, sample_count):
    values = read_float_values(f"{prefix}.grm.N.bin")
    assert len(values) == sample_count * (sample_count + 1) // 2
    counts = [[0.0] * sample_count for _ in range(sample_count)]
    index = 0
    for row in range(sample_count):
        for column in range(row + 1):
            counts[row][column] = counts[column][row] = values[index]
            index += 1
    return counts


def read_sparse_grm(prefix):
    """Read a text .grm.sp file into a dense matrix; absent pairs stay zero."""
    ids = read_grm_ids(prefix)
    sample_count = len(ids)
    matrix = [[0.0] * sample_count for _ in range(sample_count)]
    lines = Path(f"{prefix}.grm.sp").read_text(encoding="utf-8").splitlines()
    assert lines, f"Empty sparse GRM for {prefix}"
    for line in lines:
        row, column, value = line.split()
        row = int(row)
        column = int(column)
        matrix[row][column] = matrix[column][row] = float(value)
    return ids, matrix


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=False))


def matrix_dot(left, right):
    size = len(right)
    return [sum(left[row][index] * right[index] for index in range(size)) for row in range(len(left))]


def cholesky(matrix):
    size = len(matrix)
    lower = [[0.0] * size for _ in range(size)]
    for row in range(size):
        for column in range(row + 1):
            value = matrix[row][column] - sum(lower[row][index] * lower[column][index] for index in range(column))
            if row == column:
                assert value > 0.0, "Matrix is not positive definite."
                lower[row][column] = math.sqrt(value)
            else:
                lower[row][column] = value / lower[column][column]
    return lower


def solve_lower(lower, rhs):
    size = len(lower)
    solution = [0.0] * size
    for row in range(size):
        solution[row] = (rhs[row] - sum(lower[row][index] * solution[index] for index in range(row))) / lower[row][row]
    return solution


def solve_upper(upper, rhs):
    size = len(upper)
    solution = [0.0] * size
    for row in range(size - 1, -1, -1):
        solution[row] = (rhs[row] - sum(upper[index][row] * solution[index] for index in range(row + 1, size))) / upper[
            row
        ][row]
    return solution


def invert_spd(matrix, lower=None):
    size = len(matrix)
    if lower is None:
        lower = cholesky(matrix)
    inverse = [[0.0] * size for _ in range(size)]
    for column in range(size):
        unit = [1.0 if row == column else 0.0 for row in range(size)]
        forward = solve_lower(lower, unit)
        solution = solve_upper(lower, forward)
        for row in range(size):
            inverse[row][column] = solution[row]
    return inverse


def logdet_spd(matrix):
    lower = cholesky(matrix)
    return 2.0 * sum(math.log(lower[index][index]) for index in range(len(matrix)))


def quadratic(matrix, left, right):
    return dot(left, matrix_dot(matrix, right))


def jacobi_eigh(matrix, sweeps=100):
    """Jacobi eigendecomposition of a symmetric matrix.

    Returns eigenvalues in ascending order and eigenvectors as columns.
    """
    size = len(matrix)
    a = [row[:] for row in matrix]
    vectors = [[1.0 if row == column else 0.0 for column in range(size)] for row in range(size)]
    for _ in range(sweeps):
        off_diagonal = 0.0
        for row in range(size):
            for column in range(row + 1, size):
                off_diagonal += a[row][column] * a[row][column]
        if math.sqrt(off_diagonal) < 1e-14:
            break
        for first in range(size - 1):
            for second in range(first + 1, size):
                if abs(a[first][second]) < 1e-18:
                    continue
                theta = (a[second][second] - a[first][first]) / (2.0 * a[first][second])
                sign = 1.0 if theta >= 0.0 else -1.0
                tangent = sign / (abs(theta) + math.sqrt(theta * theta + 1.0))
                cosine = 1.0 / math.sqrt(tangent * tangent + 1.0)
                sine = tangent * cosine
                for index in range(size):
                    left = a[index][first]
                    right = a[index][second]
                    a[index][first] = cosine * left - sine * right
                    a[index][second] = sine * left + cosine * right
                for index in range(size):
                    left = a[first][index]
                    right = a[second][index]
                    a[first][index] = cosine * left - sine * right
                    a[second][index] = sine * left + cosine * right
                for index in range(size):
                    left = vectors[index][first]
                    right = vectors[index][second]
                    vectors[index][first] = cosine * left - sine * right
                    vectors[index][second] = sine * left + cosine * right
    order = sorted(range(size), key=lambda index: a[index][index])
    eigenvalues = [a[index][index] for index in order]
    eigenvectors = [[vectors[row][index] for index in order] for row in range(size)]
    return eigenvalues, eigenvectors


def read_hsq(path):
    values = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) < 2:
            continue
        try:
            values[fields[0]] = float(fields[1])
        except ValueError:
            continue
    return values


def standardize_genotypes(markers):
    """Center by the reference allele frequency and scale by the genetic SD."""
    standardized = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mean = sum(observed) / len(observed)
        variance = mean * (1.0 - 0.5 * mean)
        scale = 0.0 if abs(variance) < 1e-50 else 1.0 / math.sqrt(variance)
        standardized.append([0.0 if value is None else (value - mean) * scale for value in marker])
    return standardized


def pairwise_rsq(markers):
    """Exact squared Pearson correlation from centered genotype dosages."""
    standardized = [[0.0 if value is None else value for value in marker] for marker in markers]
    centered = []
    for marker in standardized:
        mean = sum(marker) / len(marker)
        centered.append([value - mean for value in marker])
    result = [[0.0] * len(markers) for _ in markers]
    for first in range(len(markers)):
        for second in range(first + 1, len(markers)):
            numerator = dot(centered[first], centered[second])
            denominator = math.sqrt(dot(centered[first], centered[first]) * dot(centered[second], centered[second]))
            value = 0.0 if denominator == 0.0 else (numerator / denominator) ** 2
            result[first][second] = result[second][first] = value
    return result
