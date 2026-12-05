#!/usr/bin/env python3

import argparse
import struct
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_errors import expect_error
from test_fastgwa_2df import write_envir

SCENARIOS = ("option_errors", "inverse_errors", "model_linear_errors", "model_binary_errors")


def make_fixture(work, marker_count=257):
    markers, chromosomes = family_markers(sample_count=64, marker_count=marker_count)
    prefix = Path(work) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers)
    return prefix, pheno, qcovar


def make_sparse(gcta, work, prefix, threads=1):
    return run_gcta(
        gcta,
        work,
        "sparse",
        ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05],
        threads=threads,
    )


def expect_v2_error(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    try:
        expect_error(gcta, work, name, arguments)
    finally:
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "Accepted options:" not in console, f"Unexpected legacy fallback: {name}"
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r} for {name}:\n{console}"


def check_option_errors(gcta, work, threads):
    work = Path(work)
    prefix, pheno, qcovar = make_fixture(work)
    sparse = make_sparse(gcta, work, prefix, threads)
    model = run_gcta(
        gcta,
        work,
        "linear_model",
        [
            "fastgwa",
            "lr",
            "--bfile",
            prefix,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--model-only",
        ],
        threads=threads,
    )
    model_prefix = Path(f"{model}.fastGWA")

    missing_id = work / "models" / "missing_id"
    missing_binary = work / "models" / "missing_binary"
    missing_binary.parent.mkdir(parents=True, exist_ok=True)
    missing_binary.with_suffix(".mdl.id").write_text(
        Path(f"{model_prefix}.mdl.id").read_text(encoding="utf-8"), encoding="utf-8"
    )
    bad_covariate = work / "input" / "different.qcovar"
    bad_covariate.write_text("F9\tI999\t1\t2\n", encoding="utf-8")
    phenotype_rows = Path(pheno).read_text(encoding="utf-8").splitlines()
    constant_phenotype = work / "input" / "constant.phen"
    constant_phenotype.write_text(
        "".join(f"{row.split()[0]}\t{row.split()[1]}\t1.0\n" for row in phenotype_rows),
        encoding="utf-8",
    )
    environment = write_envir(prefix, 64)

    common = ["--bfile", prefix, "--pheno", pheno]
    cases = (
        (
            "no_genetic_data",
            ["fastgwa", "lr", "--pheno", pheno],
            "Exactly 1 option from [--bfile,--mbfile,--bgen,--mbgen,--pfile,--bpfile,--mpfile,--mbpfile] is required",
        ),
        (
            "no_phenotype",
            ["fastgwa", "lr", "--bfile", prefix],
            "--pheno is required",
        ),
        (
            "no_overlapping_covariate",
            ["fastgwa", "lr", "--bfile", prefix, "--pheno", pheno, "--qcovar", bad_covariate],
            "no overlapping individual with non-missing data to be included from the covariate file(s).",
        ),
        (
            "constant_phenotype",
            ["fastgwa", "lr", "--bfile", prefix, "--pheno", constant_phenotype],
            "the Vp is below 1e-5.",
        ),
        ("mlm_without_grm", ["fastgwa", "mlm", *common], "--grm-sparse is required"),
        (
            "binary_without_grm",
            ["fastgwa", "binary", *common, "--mpheno", 2],
            "--grm-sparse is required",
        ),
        (
            "exact_without_grm",
            ["fastgwa", "exact", *common],
            "--grm-sparse is required",
        ),
        (
            "linear_with_grm",
            ["fastgwa", "lr", *common, "--grm-sparse", sparse],
            "The following arguments were not expected: --grm-sparse",
        ),
        (
            "grm_sparse_multiple",
            ["fastgwa", "mlm", *common, "--grm-sparse", sparse, sparse],
            "The following argument was not expected:",
        ),
        (
            "interaction_pair",
            ["fastgwa", "mlm", *common, "--grm-sparse", sparse, "--ge", 0.5],
            "--ge: At least 2 required but received 1",
        ),
        (
            "residual_without_grammar",
            ["fastgwa", "lr", *common, "--save-residual"],
            "The following argument was not expected: --save-residual",
        ),
        (
            "load_inverse_multiple",
            ["fastgwa", "mlm", *common, "--grm-sparse", sparse, "--load-inv", "a", "b"],
            "The following argument was not expected: b",
        ),
        (
            "load_model_multiple",
            ["fastgwa", "load-model", "a", "b", "--bfile", prefix],
            "The following argument was not expected: b",
        ),
        (
            "load_model_missing_id",
            ["fastgwa", "load-model", missing_id, "--bfile", prefix],
            "can't read",
        ),
        (
            "load_model_missing_binary",
            ["fastgwa", "load-model", missing_binary, "--bfile", prefix],
            "can't read the model binary file.",
        ),
        (
            "model_only_with_load",
            ["fastgwa", "load-model", model_prefix, "--bfile", prefix, "--model-only"],
            "The following argument was not expected: --model-only",
        ),
        (
            "set_list_missing",
            [
                "fastgwa",
                "load-model",
                model_prefix,
                "--bfile",
                prefix,
                "--set-list",
                work / "missing.genes",
                "--burden",
            ],
            "File does not exist",
        ),
        (
            "burden_without_set_list",
            ["fastgwa", "load-model", model_prefix, "--bfile", prefix, "--burden"],
            "set based test requires to load the set list by the --set-list flag.",
        ),
        (
            "unknown_vg_method",
            ["fastgwa", "mlm", *common, "--grm-sparse", sparse, "--est-vg", "BOGUS"],
            "BOGUS not in {REML,HE,MCREML}",
        ),
        (
            "environment_unknown_vg_method",
            [
                "fastgwa",
                "mlm",
                *common,
                "--grm-sparse",
                sparse,
                "--envir",
                environment,
                "--est-vg",
                "BOGUS",
            ],
            "BOGUS not in {REML,HE,MCREML}",
        ),
        (
            "environment_mcreml",
            [
                "fastgwa",
                "mlm",
                *common,
                "--grm-sparse",
                sparse,
                "--envir",
                environment,
                "--est-vg",
                "MCREML",
            ],
            "Unknown method to estimate the Vg",
        ),
    )
    for name, arguments, diagnostic in cases:
        expect_v2_error(gcta, work / "errors", name, [*arguments, "--out", work / "errors" / name], diagnostic)

    blocked_outputs = (("binary_is_directory", ".fastGWA.bin", ["fastgwa", "lr", "--save-bin"]),)
    for name, suffix, options in blocked_outputs:
        prefix_out = work / "blocked" / name
        blocked = Path(f"{prefix_out}{suffix}")
        blocked.parent.mkdir(parents=True, exist_ok=True)
        blocked.mkdir(exist_ok=True)
        expect_v2_error(
            gcta,
            work / "errors",
            name,
            [*options, "--bfile", prefix, "--pheno", pheno, "--out", prefix_out],
            "can't open",
        )

    assert Path(f"{model_prefix}.mdl.bin").exists()
    assert missing_binary.with_suffix(".mdl.id").exists()
    return prefix, pheno, qcovar


def check_inverse_errors(gcta, work, threads):
    work = Path(work)
    prefix, pheno, _ = make_fixture(work)
    sparse = make_sparse(gcta, work, prefix, threads)
    saved = run_gcta(
        gcta,
        work,
        "saved",
        [
            "fastgwa",
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--est-vg",
            "HE",
            "--force-gwa",
            "--save-inv",
            "--seed",
            12345,
        ],
        threads=threads,
    )
    source = Path(f"{saved}.fastGWA")
    assert Path(f"{source}.grm.id").exists()
    assert Path(f"{source}.grm.id").read_text(encoding="utf-8").splitlines()[0] != "--fastGWA"
    assert Path(f"{source}.grm.inv").exists()

    cases = []
    missing_id = work / "inverse" / "missing_id"
    missing_id.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{missing_id}.grm.inv").write_bytes(Path(f"{source}.grm.inv").read_bytes())
    cases.append(("missing_id", missing_id, "can't read file"))

    bad_id = work / "inverse" / "bad_id"
    lines = Path(f"{source}.grm.id").read_text(encoding="utf-8").splitlines()
    Path(f"{bad_id}.grm.id").write_text(
        "".join(f"{'F9 I999' if index == 2 else line}\n" for index, line in enumerate(lines)),
        encoding="utf-8",
    )
    Path(f"{bad_id}.grm.inv").write_bytes(Path(f"{source}.grm.inv").read_bytes())
    cases.append(("bad_id", bad_id, "sample IDs are not same from line 3"))

    short_id = work / "inverse" / "short_id"
    Path(f"{short_id}.grm.id").write_text("".join(f"{line}\n" for line in lines[:-1]), encoding="utf-8")
    Path(f"{short_id}.grm.inv").write_bytes(Path(f"{source}.grm.inv").read_bytes())
    cases.append(("short_id", short_id, "the file is empty or lines are not consistent"))

    missing_inverse = work / "inverse" / "missing_inverse"
    Path(f"{missing_inverse}.grm.id").write_bytes(Path(f"{source}.grm.id").read_bytes())
    cases.append(("missing_inverse", missing_inverse, "can't open the file."))

    truncated = work / "inverse" / "truncated"
    Path(f"{truncated}.grm.id").write_bytes(Path(f"{source}.grm.id").read_bytes())
    Path(f"{truncated}.grm.inv").write_bytes(Path(f"{source}.grm.inv").read_bytes()[:-1])
    cases.append(("truncated", truncated, "can't read file in pos"))

    for name, inverse, diagnostic in cases:
        expect_v2_error(
            gcta,
            work / "errors",
            name,
            [
                "fastgwa",
                "exact",
                "--bfile",
                prefix,
                "--grm-sparse",
                sparse,
                "--pheno",
                pheno,
                "--load-inv",
                inverse,
                "--seed",
                12345,
                "--out",
                work / "errors" / name,
            ],
            diagnostic,
        )
    return source


def read_model_header(path):
    data = Path(path).read_bytes()
    assert data[:4] == b"fGWA", path
    assert struct.unpack_from("<I", data, 8)[0] > 0
    return {
        "data": data,
        "num_individuals": struct.unpack_from("<I", data, 8)[0],
        "phenotype_start": struct.unpack_from("<Q", data, 16)[0],
        "covariate_flag": data[24] != 0,
        "covariate_start": struct.unpack_from("<Q", data, 32)[0],
        "covariate_columns": struct.unpack_from("<I", data, 40)[0],
        "inverse_start": struct.unpack_from("<Q", data, 48)[0],
        "has_environment": data[72] != 0,
        "environment_start": struct.unpack_from("<Q", data, 88)[0],
    }


def write_model_case(directory, name, model_prefix, data, id_text=None):
    target = Path(directory) / name
    target.parent.mkdir(parents=True, exist_ok=True)
    source_id = Path(f"{model_prefix}.mdl.id").read_text(encoding="utf-8")
    target.with_suffix(".mdl.id").write_text(id_text if id_text is not None else source_id, encoding="utf-8")
    if data is not None:
        target.with_suffix(".mdl.bin").write_bytes(data)
    return target


def check_linear_model_errors(gcta, work, threads):
    work = Path(work)
    prefix, pheno, qcovar = make_fixture(work)
    envir = write_envir(prefix, 64)
    sparse = make_sparse(gcta, work, prefix, threads)
    linear = run_gcta(
        gcta,
        work,
        "linear",
        ["fastgwa", "lr", "--bfile", prefix, "--pheno", pheno, "--qcovar", qcovar, "--joint-covar", "--model-only"],
        threads=threads,
    )
    linear_prefix = Path(f"{linear}.fastGWA")
    header = read_model_header(f"{linear_prefix}.mdl.bin")
    data = header["data"]
    covariate_size = header["covariate_columns"] * header["num_individuals"] * 8
    phenotype_start = header["phenotype_start"]
    covariate_start = header["covariate_start"]

    bad_individuals = bytearray(data)
    struct.pack_into("<I", bad_individuals, 8, header["num_individuals"] - 1)
    bad_magic = bytearray(data)
    bad_magic[0:5] = b"BAD!!"
    cases = (
        ("short_header", data[:40], None, "can't read header"),
        ("bad_magic", bytes(bad_magic), None, "incorrect header"),
        ("bad_individuals", bytes(bad_individuals), None, "the sample IDs in the saved model is different"),
        (
            "extra_identifier",
            data,
            Path(f"{linear_prefix}.mdl.id").read_text(encoding="utf-8") + "F1\tI999\n",
            "Some sample IDs in the saved model file do not exist in genotype file!",
        ),
        ("short_phenotype", data[: phenotype_start + 10], None, "failed to read phenotype"),
        ("short_covariates", data[: covariate_start + 10], None, "failed to read covariates"),
        ("short_pseudoinverse", data[: covariate_start + covariate_size + 10], None, "failed to read covariates"),
    )
    for name, content, id_text, diagnostic in cases:
        target = write_model_case(work / "models", name, linear_prefix, content, id_text)
        expect_v2_error(
            gcta,
            work / "errors",
            f"linear_{name}",
            ["fastgwa", "load-model", target, "--bfile", prefix, "--out", work / "errors" / f"linear_{name}"],
            diagnostic,
        )

    blocked_model = work / "blocked_model"
    Path(f"{blocked_model}.fastGWA.mdl.bin").mkdir(parents=True, exist_ok=True)
    expect_v2_error(
        gcta,
        work / "errors",
        "linear_blocked_model",
        ["fastgwa", "lr", "--bfile", prefix, "--pheno", pheno, "--model-only", "--out", blocked_model],
        "can't open",
    )

    environment = run_gcta(
        gcta,
        work,
        "environment",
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
            "--joint-covar",
            "--model-only",
            "--seed",
            12345,
        ],
        threads=threads,
    )
    environment_prefix = Path(f"{environment}.fastGWA")
    environment_header = read_model_header(f"{environment_prefix}.mdl.bin")
    assert environment_header["has_environment"]
    short_environment = environment_header["data"][: environment_header["environment_start"] + 10]
    target = write_model_case(work / "models", "short_environment", environment_prefix, short_environment)
    expect_v2_error(
        gcta,
        work / "errors",
        "linear_short_environment",
        ["fastgwa", "load-model", target, "--bfile", prefix, "--out", work / "errors" / "linear_short_environment"],
        "failed to read the environment variable",
    )

    exact = run_gcta(
        gcta,
        work,
        "exact",
        [
            "fastgwa",
            "exact",
            "--bfile",
            prefix,
            "--grm-sparse",
            sparse,
            "--pheno",
            pheno,
            "--model-only",
            "--seed",
            12345,
        ],
        threads=threads,
    )
    exact_prefix = Path(f"{exact}.fastGWA")
    exact_header = read_model_header(f"{exact_prefix}.mdl.bin")
    assert exact_header["inverse_start"] > 0
    short_inverse = exact_header["data"][: exact_header["inverse_start"] + 4]
    target = write_model_case(work / "models", "short_inverse", exact_prefix, short_inverse)
    expect_v2_error(
        gcta,
        work / "errors",
        "linear_short_inverse",
        ["fastgwa", "load-model", target, "--bfile", prefix, "--out", work / "errors" / "linear_short_inverse"],
        "failed to read the V inverse",
    )
    return linear_prefix


def read_binary_model(data):
    assert data[:4] == b"fGLM", "binary model magic differs"
    return {
        "num_individuals": struct.unpack_from("<I", data, 5)[0],
        "covariate_columns": struct.unpack_from("<I", data, 9)[0],
        "covariate_flag": data[13] != 0,
        "tao": struct.unpack_from("<d", data, 14)[0],
        "grammar_gamma": struct.unpack_from("<d", data, 22)[0],
    }


def check_binary_model_errors(gcta, work, threads):
    work = Path(work)
    prefix, pheno, qcovar = make_fixture(work, marker_count=2049)
    sparse = make_sparse(gcta, work, prefix, threads)
    binary = run_gcta(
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
            "--qcovar",
            qcovar,
            "--joint-covar",
            "--mpheno",
            2,
            "--model-only",
            "--c-inf",
            "--c-inf-no-filter",
            "--tao-start",
            0.01,
            "--cv-threshold",
            0.2,
            "--seed",
            12345,
        ],
        threads=threads,
    )
    binary_prefix = Path(f"{binary}.fastGWA")
    model_file = Path(f"{binary_prefix}.mdl.bin2")
    data = model_file.read_bytes()
    header = read_binary_model(data)
    assert header["num_individuals"] == 64
    assert header["covariate_flag"]
    assert 0.0 < header["tao"] < 10.0
    assert header["grammar_gamma"] > 0.0
    confidence = Path(f"{binary_prefix}.cinf")
    assert confidence.read_text(encoding="utf-8").splitlines() == ["CHR\tSNP\tPOS\tA1\tA2\tcinf"]

    unfiltered = run_gcta(
        gcta,
        work,
        "binary_unfiltered",
        ["fastgwa", "load-model", binary_prefix, "--bfile", prefix, "--nofilter"],
        threads=threads,
    )
    unfiltered_rows = read_table(f"{unfiltered}.fastGWA")
    assert unfiltered_rows[0][0:5] == ["CHR", "SNP", "POS", "A1", "A2"]
    assert len(unfiltered_rows) == 2050
    assert any("NA" in row for row in unfiltered_rows[1:])

    marker_size = header["num_individuals"] * 8
    offset = 30
    bad_individuals = bytearray(data)
    struct.pack_into("<I", bad_individuals, 5, header["num_individuals"] - 1)
    bad_magic = bytearray(data)
    bad_magic[0:5] = b"BAD!!"
    cases = (
        ("missing_binary", None, "can't read the model binary file."),
        ("short_magic", data[:3], "can't read magic number."),
        ("bad_magic", bytes(bad_magic), "wrong header"),
        ("short_individuals", data[:7], "can't read sample size."),
        ("bad_individuals", bytes(bad_individuals), "incorrect number of individuals"),
        ("short_covariates", data[:11], "can't read number of covariates"),
        ("short_covariate_flag", data[:13], "can't read covariate flag"),
        ("short_tao", data[:18], "can't find tao value"),
        ("short_gamma", data[:25], "can't find c_inf"),
        ("short_mu", data[: offset + 10], "failed to read mu."),
        ("short_phenotype", data[: offset + marker_size + 10], "failed to read phenotype."),
        ("short_covariate_values", data[: offset + marker_size * 2 + 10], "failed to read covariates"),
        ("short_pseudoinverse", data[: offset + marker_size * 3 + 10], "failed to read covariates"),
    )
    for name, content, diagnostic in cases:
        target = work / "models" / f"binary_{name}"
        target.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{target}.mdl.id").write_bytes(Path(f"{binary_prefix}.mdl.id").read_bytes())
        if content is not None:
            Path(f"{target}.mdl.bin2").write_bytes(content)
        expect_v2_error(
            gcta,
            work / "errors",
            f"binary_{name}",
            ["fastgwa", "load-model", target, "--bfile", prefix, "--out", work / "errors" / f"binary_{name}"],
            diagnostic,
        )
    return binary_prefix


def main():
    parser = argparse.ArgumentParser(description="GCTA fastGWA variant and model error regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    if args.scenario == "option_errors":
        check_option_errors(args.gcta, work, 1)
    elif args.scenario == "inverse_errors":
        check_inverse_errors(args.gcta, work, 1)
    elif args.scenario == "model_linear_errors":
        check_linear_model_errors(args.gcta, work, 1)
    else:
        check_binary_model_errors(args.gcta, work, 1)
    print(f"Passed fastGWA variant regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
