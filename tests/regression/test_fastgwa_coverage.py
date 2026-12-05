#!/usr/bin/env python3

import argparse
import math
import random
import re
import struct
from pathlib import Path

from gcta_runner import assert_tables_close, read_table, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_fastgwa_2df import write_envir

SCENARIOS = (
    "he_envir_grid",
    "rare_variant_spa",
    "binary_glmm_diagnostics",
    "envir_model_sandwich",
    "envir_model_nosandwich",
    "nonsignificant_vg_fallback",
    "covariate_sanitation",
)
SEED = 12345


def log_text(output):
    return Path(f"{output}.log").read_text(encoding="utf-8")


def assert_v2(output, marker):
    log = log_text(output)
    assert marker in log, f"Missing diagnostic {marker!r}: {output}.log"
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "Accepted options:" not in console, f"Unexpected legacy fallback: {output}"


def assert_close(actual, expected, label, rel_tol=2e-5, abs_tol=1e-6):
    assert math.isfinite(actual), f"Non-finite value for {label}: {actual}"
    assert math.isfinite(expected), f"Non-finite oracle for {label}: {expected}"
    assert math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol), f"{label}: {actual} != {expected}"


def make_family_fixture(work, sample_count=64, marker_count=257, case_fraction=0.5):
    markers, chromosomes = family_markers(sample_count=sample_count, marker_count=marker_count)
    prefix = Path(work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers, case_fraction=case_fraction)
    return prefix, pheno, qcovar, markers, chromosomes


def make_sparse(gcta, work, prefix, threads):
    return run_gcta(
        gcta,
        work,
        "sparse",
        ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05],
        threads=threads,
        thread_flag="--threads",
    )


def solve_linear(matrix, rhs):
    size = len(rhs)
    augmented = [list(matrix[row]) + [rhs[row]] for row in range(size)]
    for column in range(size):
        pivot = max(range(column, size), key=lambda row: abs(augmented[row][column]))
        assert abs(augmented[pivot][column]) > 1e-12, "Singular independent oracle"
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        for row in range(column + 1, size):
            factor = augmented[row][column] / divisor
            for item in range(column, size + 1):
                augmented[row][item] -= factor * augmented[column][item]
    result = [0.0] * size
    for row in reversed(range(size)):
        value = augmented[row][size] - sum(augmented[row][column] * result[column] for column in range(row + 1, size))
        result[row] = value / augmented[row][row]
    return result


def residualize(values, design):
    columns = list(zip(*design, strict=False))
    count = len(columns)
    gram = [
        [
            sum(
                left_value * column_value
                for left_value, column_value in zip(columns[row], columns[column], strict=False)
            )
            for column in range(count)
        ]
        for row in range(count)
    ]
    cross = [
        sum(left_value * right_value for left_value, right_value in zip(column, values, strict=False))
        for column in columns
    ]
    coefficients = solve_linear(gram, cross)
    fitted = [sum(row[j] * coefficients[j] for j in range(count)) for row in design]
    return [value - fit for value, fit in zip(values, fitted, strict=False)]


def read_columns(path, column):
    return [float(line.split()[column]) for line in Path(path).read_text().splitlines()]


def conditioned_phenotype(pheno, qcovar, envir=None):
    values = read_columns(pheno, 2)
    first = read_columns(qcovar, 2)
    second = read_columns(qcovar, 3)
    design = [[first[index], second[index], 1.0] for index in range(len(values))]
    if envir is not None:
        environment = read_columns(envir, 2)
        for index in range(len(values)):
            design[index].insert(2, environment[index])
    residual = residualize(values, design)
    mean = sum(residual) / len(residual)
    return [value - mean for value in residual]


def read_sparse_grm(prefix):
    ids = Path(f"{prefix}.grm.id").read_text(encoding="utf-8").splitlines()
    matrix = [[0.0] * len(ids) for _ in ids]
    for row, column, value in read_table(Path(f"{prefix}.grm.sp")):
        row = int(row)
        column = int(column)
        value = float(value)
        matrix[row][column] = value
        matrix[column][row] = value
    return matrix


def independent_he(fam, phenotype):
    count = len(phenotype)
    size = count * count
    lhs01 = lhs11 = rhs0 = rhs1 = ssy = 0.0
    for row in range(1, count):
        for column in range(row):
            relatedness = fam[row][column]
            cross_product = phenotype[row] * phenotype[column]
            lhs01 += relatedness
            lhs11 += relatedness * relatedness
            rhs0 += cross_product
            rhs1 += relatedness * cross_product
            ssy += cross_product * cross_product
    determinant = size * lhs11 - lhs01 * lhs01
    assert abs(determinant) > 1e-12, "Singular HE oracle"
    inverse00 = lhs11 / determinant
    inverse01 = -lhs01 / determinant
    inverse11 = size / determinant
    intercept = inverse00 * rhs0 + inverse01 * rhs1
    vg = inverse01 * rhs0 + inverse11 * rhs1
    sse = (ssy - intercept * rhs0 - vg * rhs1) / (size - 2)
    variance = sse * inverse11
    assert variance > 0.0, "Non-positive HE sampling variance"
    pvalue = math.erfc(math.sqrt(vg * vg / variance / 2.0))
    return vg, pvalue


def parse_he_grid(output, grid_size):
    pattern = re.compile(r"^Hyperparameter = ([^,]+), Vg = ([^,]+), P = (\S+)")
    estimates = []
    for line in log_text(output).splitlines():
        match = pattern.match(line)
        if match:
            estimates.append(tuple(float(value) for value in match.groups()))
    assert len(estimates) == grid_size, f"Incomplete HE grid at {output}: {estimates}"
    return estimates


def run_he_envir_grid(gcta, work, threads):
    prefix, pheno, qcovar, markers, _ = make_family_fixture(work)
    envir = write_envir(prefix, len(markers[0]))
    sparse = make_sparse(gcta, work, prefix, threads)
    output = run_gcta(
        gcta,
        work,
        "he",
        [
            "fastgwa",
            "mlm",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--optimal-rho",
            "--no-sandwich",
            "--grid-size",
            3,
            "--est-vg",
            "HE",
            "--force-gwa",
            "--seed",
            SEED,
        ],
        threads=threads,
    )
    assert_v2(output, "Estimating the genetic variance (Vg) by grid search")
    assert_v2(output, "Performing fastGWA-GE mixed model association analysis")

    phenotype = conditioned_phenotype(pheno, qcovar, envir)
    fam = read_sparse_grm(sparse)
    environment = read_columns(envir, 2)
    mean = sum(environment) / len(environment)
    centered = [value - mean for value in environment]
    scale = math.sqrt(sum(value * value for value in centered) / (len(centered) - 1))
    environment = [value / scale for value in centered]
    expected = []
    for _index, rho in enumerate((0.0, 0.5, 1.0)):
        grid_fam = [[0.0] * len(fam) for _ in fam]
        for row in range(1, len(fam)):
            for column in range(row):
                grid_fam[row][column] = (
                    rho * fam[row][column] + (1.0 - rho) * environment[row] * fam[row][column] * environment[column]
                )
        vg, pvalue = independent_he(grid_fam, phenotype)
        expected.append((rho, vg, pvalue))

    actual = parse_he_grid(output, 3)
    for index, (rho, vg, pvalue) in enumerate(expected):
        assert_close(actual[index][0], rho, f"grid rho {index}", abs_tol=1e-8)
        assert_close(actual[index][1], vg, f"grid Vg {index}", abs_tol=2e-5)
        assert_close(actual[index][2], pvalue, f"grid P {index}", abs_tol=2e-5)
    optimal = min(range(len(expected)), key=lambda index: expected[index][2])
    optimal_rho = float(Path(f"{output}.fastGWA.optimalrho").read_text())
    assert_close(optimal_rho, expected[optimal][0], "optimal rho", abs_tol=1e-8)
    rows = read_table(Path(f"{output}.fastGWA"))
    assert "BETA_G_by_E" in rows[0] and "P_2df" in rows[0]
    assert len(rows) > 2
    return Path(f"{output}.fastGWA"), Path(f"{output}.fastGWA.optimalrho")


def check_he_envir_grid(gcta, work):
    outputs = [run_he_envir_grid(gcta, Path(work) / f"threads_{threads}", threads) for threads in (1, 4)]
    for index in range(2):
        assert_tables_close(outputs[0][index], outputs[1][index])


def make_rare_fixture(work):
    sample_count = 64
    markers, chromosomes = family_markers(sample_count=sample_count, marker_count=2049)
    prefix = Path(work) / "input" / "family"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    pheno, qcovar = write_family_phenotypes(prefix, markers)
    quantitative = read_columns(pheno, 2)
    carriers = sorted(range(sample_count), key=quantitative.__getitem__, reverse=True)[:6]
    noncarriers = sorted(range(sample_count), key=quantitative.__getitem__)[:2]
    rare = [0] * sample_count
    for rank, sample in enumerate(carriers):
        rare[sample] = 2 if rank % 2 == 0 else 1
    for sample in noncarriers:
        rare[sample] = None
    markers[7] = rare
    write_plink(prefix, markers, chromosomes)
    return prefix, pheno, qcovar, markers


def chi_square_1_sf(value):
    return math.erfc(math.sqrt(value / 2.0)) if value > 0.0 else 1.0


def check_spa_output(text, binary, rare_marker):
    rows = read_table(Path(f"{text}.fastGWA"))
    assert rows[0] == [
        "CHR",
        "SNP",
        "POS",
        "A1",
        "A2",
        "N",
        "AF1",
        "T",
        "SE_T",
        "P_noSPA",
        "BETA",
        "SE",
        "P",
        "CONVERGE",
    ]
    snpinfo = read_table(Path(f"{binary}.fastGWA.snpinfo"))
    assert len(rows) == len(snpinfo)
    record = struct.Struct("<fffddI")
    data = Path(f"{binary}.fastGWA.bin").read_bytes()
    assert len(data) == (len(rows) - 1) * record.size
    found_rare = False
    for row, metadata, values in zip(rows[1:], snpinfo[1:], record.iter_unpack(data), strict=False):
        assert row[:5] == metadata
        af, beta, se, p_null, p_adjusted, count = values
        assert count == int(row[5])
        assert_close(af, float(row[6]), f"{row[1]} AF")
        assert_close(beta, float(row[10]), f"{row[1]} beta")
        assert_close(se, float(row[11]), f"{row[1]} SE")
        assert_close(p_null, float(row[9]), f"{row[1]} null P", abs_tol=1e-12)
        assert_close(p_adjusted, float(row[12]), f"{row[1]} SPA P", abs_tol=1e-12)
        score = float(row[7])
        score_se = float(row[8])
        assert score_se > 0.0
        assert_close(float(row[10]), score / (score_se * score_se), f"{row[1]} score beta")
        if row[1] == rare_marker:
            found_rare = True
            z_squared = (score / score_se) ** 2
            assert z_squared > 4.0, f"Rare variant did not enter SPA: {row}"
            assert_close(float(row[9]), chi_square_1_sf(z_squared), "rare null P", rel_tol=3e-4, abs_tol=1e-12)
            assert 0.0 < float(row[12]) < 1.0
            assert not math.isclose(float(row[9]), float(row[12]), rel_tol=1e-5, abs_tol=1e-15), (
                f"Rare-variant SPA did not adjust the tail probability: {row}"
            )
            assert row[13] == "1", f"Rare-variant SPA did not converge: {row}"
    assert found_rare, f"Missing rare variant {rare_marker}"


def run_rare_variant_spa(gcta, work, threads):
    prefix, pheno, qcovar, markers = make_rare_fixture(work)
    carrier_count = sum(value is not None and value > 0 for value in markers[7])
    assert 0 < carrier_count / len(markers[7]) < 0.5
    sparse = make_sparse(gcta, work, prefix, threads)
    arguments = [
        "fastgwa",
        "binary",
        "--bfile",
        prefix,
        "--grm-sparse",
        sparse,
        "--pheno",
        pheno,
        "--qcovar",
        qcovar,
        "--mpheno",
        2,
        "--cv-threshold",
        0.2,
        "--tao-start",
        0.01,
        "--seed",
        SEED,
    ]
    text = run_gcta(gcta, work, "text", arguments, threads=threads)
    binary = run_gcta(gcta, work, "binary", [*arguments, "--save-bin"], threads=threads)
    assert_v2(text, "Performing fastGWA generalized linear mixed model association analysis")
    check_spa_output(text, binary, "rs7")
    return Path(f"{text}.fastGWA"), Path(f"{binary}.fastGWA.bin")


def check_rare_variant_spa(gcta, work):
    outputs = [run_rare_variant_spa(gcta, Path(work) / f"threads_{threads}", threads) for threads in (1, 4)]
    assert_tables_close(outputs[0][0], outputs[1][0])
    assert outputs[0][1].read_bytes() == outputs[1][1].read_bytes()


def parse_reml_detail(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    assert lines[0] == "index\tlogL\tVg\tVe"
    blocks = [[]]
    for line in lines[1:]:
        if line == "----------------------------":
            blocks.append([])
        else:
            fields = line.split()
            assert len(fields) == 3, f"Malformed binary REML detail row: {line}"
            blocks[-1].append((int(fields[0]), float(fields[1]), float(fields[2])))
    if not blocks[-1]:
        blocks.pop()
    assert len(blocks) >= 7
    first = blocks[0]
    assert len(first) == 801, f"First binary REML grid has {len(first)} rather than 801 points"
    assert first[0][0] == 0 and first[0][2] == 0.0
    step = first[-1][2] / 800.0
    assert step > 0.0
    for expected_index, (index, log_likelihood, vg) in enumerate(first):
        assert index == expected_index
        assert math.isfinite(log_likelihood)
        assert_close(vg, expected_index * step, f"binary REML grid point {index}", abs_tol=2e-6)
    assert all(math.isfinite(row[1]) and math.isfinite(row[2]) for block in blocks for row in block)
    return blocks


def run_binary_glmm_diagnostics(gcta, work, threads):
    prefix, pheno, _, markers, _ = make_family_fixture(work, marker_count=2049, case_fraction=0.4)
    sparse = make_sparse(gcta, work, prefix, threads)
    output = run_gcta(
        gcta,
        work,
        "binary",
        [
            "fastgwa",
            "binary",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--mpheno",
            2,
            "--reml-detail",
            "--tao-start",
            0.01,
            "--cv-threshold",
            0.2,
            "--seed",
            SEED,
        ],
        threads=threads,
    )
    assert_v2(output, "Performing fastGWA generalized linear mixed model association analysis")
    log = log_text(output)
    assert "Upper boundary detail:" in log
    initial_variance_match = re.search(r"Initial Var\(Y\): (\S+)", log)
    initial_tao_match = re.search(r"Initializing with tao: ([^,]+),", log)
    assert initial_variance_match and initial_tao_match
    initial_variance = float(initial_variance_match.group(1))
    initial_tao = float(initial_tao_match.group(1))
    binary = read_columns(pheno, 3)
    prevalence = sum(binary) / len(binary)
    intercept = math.log(prevalence / (1.0 - prevalence))
    working = [intercept + (value - prevalence) / (prevalence * (1.0 - prevalence)) for value in binary]
    mean = sum(working) / len(working)
    expected_variance = sum((value - mean) ** 2 for value in working) / (len(working) - 1)
    assert_close(initial_variance, expected_variance, "initial binary working variance", abs_tol=2e-5)
    assert_close(initial_tao, 0.01 * expected_variance, "--tao-start initialization", abs_tol=2e-5)
    detail = Path(f"{output}.fastGWA.reml")
    parse_reml_detail(detail)
    rows = read_table(Path(f"{output}.fastGWA"))
    assert rows[0][-1] == "CONVERGE"
    assert len(rows) - 1 == len(markers) - 2  # Exclude the two monomorphic markers.
    return Path(f"{output}.fastGWA"), detail


def check_binary_glmm_diagnostics(gcta, work):
    outputs = [run_binary_glmm_diagnostics(gcta, Path(work) / f"threads_{threads}", threads) for threads in (1, 4)]
    assert_tables_close(outputs[0][0], outputs[1][0])
    assert_tables_close(outputs[0][1], outputs[1][1])


def reversed_plink(source, destination, markers, chromosomes):
    write_plink(destination, [list(reversed(marker)) for marker in markers], chromosomes)
    fam = Path(source).with_suffix(".fam").read_text(encoding="utf-8").splitlines()
    Path(destination).with_suffix(".fam").write_text("".join(f"{line}\n" for line in reversed(fam)), encoding="utf-8")


def run_envir_model_roundtrip(gcta, work, threads, sandwich):
    prefix, pheno, qcovar, markers, chromosomes = make_family_fixture(work)
    envir = write_envir(prefix, len(markers[0]))
    sparse = make_sparse(gcta, work, prefix, threads)
    estimator = [] if sandwich else ["--no-sandwich"]

    def arguments(genotype_prefix):
        return [
            "fastgwa",
            "mlm",
            "--bfile",
            genotype_prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--envir",
            envir,
            "--joint-covar",
            "--ge",
            0.4,
            0.6,
            "--seed",
            SEED,
            *estimator,
        ]

    direct = run_gcta(gcta, work, "direct", arguments(prefix), threads=threads)
    model = run_gcta(gcta, work, "model", [*arguments(prefix), "--model-only"], threads=threads)
    assert Path(f"{model}.fastGWA.mdl.bin").read_bytes()[:4] == b"fGWA"
    assert Path(f"{model}.fastGWA.mdl.id").stat().st_size > 0
    reversed_prefix = Path(work) / "input" / "family_reversed"
    reversed_plink(prefix, reversed_prefix, markers, chromosomes)
    direct_reversed = run_gcta(gcta, work, "direct_reversed", arguments(reversed_prefix), threads=threads)
    loaded = run_gcta(
        gcta,
        work,
        "loaded",
        [
            "fastgwa",
            "load-model",
            Path(f"{model}.fastGWA"),
            "--bfile",
            reversed_prefix,
            *estimator,
        ],
        threads=threads,
    )
    method = "model-robust (sandwich)" if sandwich else "model-based"
    marker = f"Performing fastGWA-GE mixed model association analysis using {method} variance estimator"
    assert_v2(direct, marker)
    assert_v2(loaded, marker)
    assert "loading the environment variable" in log_text(loaded)
    paths = [Path(f"{item}.fastGWA") for item in (direct, direct_reversed, loaded)]
    for path in paths[1:]:
        assert_tables_close(paths[0], path)
    return paths


def check_envir_model_roundtrip(gcta, work, sandwich):
    outputs = [
        run_envir_model_roundtrip(gcta, Path(work) / f"threads_{threads}", threads, sandwich) for threads in (1, 4)
    ]
    for index in range(3):
        assert_tables_close(outputs[0][index], outputs[1][index])


def write_independent_phenotype(path):
    rng = random.Random(20261122)
    rows = [line.split() for line in Path(path).read_text(encoding="utf-8").splitlines()]
    Path(path).write_text(
        "".join(f"{row[0]}\t{row[1]}\t{rng.gauss(0.0, 1.0):.17g}\t{row[3]}\n" for row in rows),
        encoding="utf-8",
    )


def run_nonsignificant_vg_fallback(gcta, work, threads):
    prefix, pheno, qcovar, _, _ = make_family_fixture(work)
    write_independent_phenotype(pheno)
    sparse = make_sparse(gcta, work, prefix, threads)
    mixed = [
        "fastgwa",
        "exact",
        "--bfile",
        prefix,
        "--grm-sparse",
        sparse,
        "--pheno",
        pheno,
        "--qcovar",
        qcovar,
        "--est-vg",
        "HE",
        "--seed",
        SEED,
    ]
    direct = run_gcta(gcta, work, "direct", mixed, threads=threads)
    assert_v2(direct, "the estimate of Vg is not statistically significant")
    assert_v2(direct, "Performing fastGWA linear regression analysis")
    saved = run_gcta(gcta, work, "saved", [*mixed, "--save-inv"], threads=threads)
    inverse_prefix = Path(f"{saved}.fastGWA")
    assert Path(f"{inverse_prefix}.grm.id").read_text(encoding="utf-8") == "--fastGWA\n"
    assert not Path(f"{inverse_prefix}.grm.inv").exists()
    loaded = run_gcta(
        gcta,
        work,
        "loaded",
        [*mixed, "--load-inv", inverse_prefix],
        threads=threads,
    )
    assert_v2(loaded, "Performing simple regression via removing --grm-sparse instead")
    linear = run_gcta(
        gcta,
        work,
        "linear",
        [
            "fastgwa",
            "lr",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--seed",
            SEED,
        ],
        threads=threads,
    )
    paths = [Path(f"{item}.fastGWA") for item in (direct, loaded, linear)]
    for path in paths[1:]:
        assert_tables_close(paths[0], path)
    relative = run_gcta(
        gcta,
        work,
        "relative",
        [*mixed, "--rel-only"],
        threads=threads,
    )
    assert_v2(relative, "Using related pairs only.")
    assert_v2(relative, "the estimate of Vg is not statistically significant")
    assert_v2(relative, "Performing fastGWA linear regression analysis")
    relative_path = Path(f"{relative}.fastGWA")
    assert_tables_close(relative_path, paths[2])
    return [*paths, relative_path]


def check_nonsignificant_vg_fallback(gcta, work):
    outputs = [run_nonsignificant_vg_fallback(gcta, Path(work) / f"threads_{threads}", threads) for threads in (1, 4)]
    for index in range(4):
        assert_tables_close(outputs[0][index], outputs[1][index])


def write_dirty_qcovar(clean, dirty):
    rows = [line.split() for line in Path(clean).read_text(encoding="utf-8").splitlines()]
    Path(dirty).write_text(
        "".join(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t3.25\t{2.0 * float(row[2]):.17g}\n" for row in rows),
        encoding="utf-8",
    )


def check_lr_oracle(path, markers, pheno, qcovar):
    rows = read_table(path)
    phenotype = conditioned_phenotype(pheno, qcovar)
    ssy = sum(value * value for value in phenotype)
    degrees_freedom = len(phenotype) - 2
    expected_indices = []
    for marker_index, marker in enumerate(markers):
        observed = [value for value in marker if value is not None]
        if not observed or min(observed) == max(observed):
            continue
        mean = sum(observed) / len(observed)
        maf = min(mean / 2.0, 1.0 - mean / 2.0)
        if maf < 0.0001 or len(observed) / len(marker) < 0.9:
            continue
        expected_indices.append(marker_index)
    assert len(rows) == len(expected_indices) + 1
    for row, marker_index in zip(rows[1:], expected_indices, strict=False):
        marker = markers[marker_index]
        observed = [value for value in marker if value is not None]
        mean = sum(observed) / len(observed)
        genotype = [float(value) - mean if value is not None else 0.0 for value in marker]
        xx = sum(value * value for value in genotype)
        xy = sum(
            genotype_value * phenotype_value
            for genotype_value, phenotype_value in zip(genotype, phenotype, strict=False)
        )
        beta = xy / xx
        se = math.sqrt((ssy - beta * xy) / degrees_freedom / xx)
        pvalue = chi_square_1_sf((beta / se) ** 2)
        label = row[1]
        assert label == f"rs{marker_index}"
        assert int(row[5]) == len(observed)
        assert_close(float(row[6]), mean / 2.0, f"{label} AF")
        assert_close(float(row[7]), beta, f"{label} beta", abs_tol=2e-5)
        assert_close(float(row[8]), se, f"{label} SE", abs_tol=2e-5)
        assert_close(float(row[9]), pvalue, f"{label} P", rel_tol=3e-4, abs_tol=1e-10)


def run_covariate_sanitation(gcta, work, threads):
    prefix, pheno, clean, markers, _ = make_family_fixture(work)
    dirty = Path(work) / "dirty.qcovar"
    write_dirty_qcovar(clean, dirty)
    outputs = []
    for name, qcovar in (("clean", clean), ("dirty", dirty)):
        output = run_gcta(
            gcta,
            work,
            name,
            [
                "fastgwa",
                "lr",
                "--bfile",
                prefix,
                "--pheno",
                pheno,
                "--qcovar",
                qcovar,
                "--seed",
                SEED,
            ],
            threads=threads,
        )
        assert_v2(output, "Performing fastGWA linear regression analysis")
        outputs.append(Path(f"{output}.fastGWA"))
    assert "1 duplicated covariates are removed." in log_text(Path(work) / "dirty")
    assert "Highly correlated columns are found in the covariate matrix." in log_text(Path(work) / "dirty")
    assert "Highly correlated columns" not in log_text(Path(work) / "clean")
    assert_tables_close(outputs[0], outputs[1])
    check_lr_oracle(outputs[1], markers, pheno, clean)
    return outputs


def check_covariate_sanitation(gcta, work):
    outputs = [run_covariate_sanitation(gcta, Path(work) / f"threads_{threads}", threads) for threads in (1, 4)]
    for index in range(2):
        assert_tables_close(outputs[0][index], outputs[1][index])


def main():
    parser = argparse.ArgumentParser(description="Focused fastGWA numerical and fallback regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "he_envir_grid":
        check_he_envir_grid(args.gcta, work)
    elif args.scenario == "rare_variant_spa":
        check_rare_variant_spa(args.gcta, work)
    elif args.scenario == "binary_glmm_diagnostics":
        check_binary_glmm_diagnostics(args.gcta, work)
    elif args.scenario in ("envir_model_sandwich", "envir_model_nosandwich"):
        check_envir_model_roundtrip(args.gcta, work, args.scenario == "envir_model_sandwich")
    elif args.scenario == "nonsignificant_vg_fallback":
        check_nonsignificant_vg_fallback(args.gcta, work)
    else:
        check_covariate_sanitation(args.gcta, work)
    print(f"Passed focused fastGWA regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
