#!/usr/bin/env python3

import argparse
import gzip
import math
import struct
from pathlib import Path
from statistics import NormalDist

from gcta_runner import assert_grm_equal, read_floats, read_table
from test_dosage import write_fixture as write_dosage_fixture
from test_errors import expect_error
from test_legacy_commands import (
    LD_MARKERS,
    assert_close,
    make_basic_fixture,
    make_family_grm,
    run_legacy,
)
from test_simu import make_fixture as make_simu_fixture

SCENARIOS = (
    "filters",
    "grm_controls",
    "ld_controls",
    "reml_controls",
    "reml_inputs",
    "bivar_controls",
    "mlma_controls",
    "simu_controls",
    "dosage_controls",
    "misc_controls",
)


def expected_freq_rows(markers, marker_indices, sample_indices=None, references=None):
    if sample_indices is None:
        sample_indices = range(len(markers[0]))
    expected = []
    for index in marker_indices:
        observed = [markers[index][sample] for sample in sample_indices if markers[index][sample] is not None]
        frequency = sum(observed) / (2.0 * len(observed))
        reference = references[index] if references is not None else "A"
        if reference == "G":
            frequency = 1.0 - frequency
        expected.append((f"rs{index}", reference, frequency))
    return expected


def assert_frequencies(output, expected):
    rows = read_table(output.with_suffix(".freq"))
    assert len(rows) == len(expected)
    for fields, (snp, reference, frequency) in zip(rows, expected, strict=False):
        assert len(fields) == 3
        assert fields[:2] == [snp, reference]
        assert math.isclose(float(fields[2]), frequency, rel_tol=1e-12, abs_tol=1e-12), (
            output,
            snp,
            fields[2],
            frequency,
        )


def run_freq_case(gcta, work, name, prefix, extra, expected, threads):
    output = run_legacy(
        gcta,
        work,
        name,
        ["--bfile", prefix, "--freq-v1", *extra],
        threads,
        "Writing allele frequencies",
    )
    assert_frequencies(output, expected)
    return Path(output.with_suffix(".freq"))


def scenario_filters(gcta, work, threads):
    prefix, markers = make_basic_fixture(work)
    positions = [1000 + index * 5000 for index in range(len(markers))]
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {positions[index]} A G\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    work = Path(work)
    all_indices = list(range(len(markers)))
    kept_samples = [1, 2, 5, 7]
    removed_samples = [0, 3, 6]
    retained_samples = [index for index in range(len(markers[0])) if index not in removed_samples]
    keep = work / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in kept_samples), encoding="utf-8")
    remove = work / "remove.txt"
    remove.write_text("".join(f"F1 I{index}\n" for index in removed_samples), encoding="utf-8")
    exclude = work / "exclude.txt"
    exclude.write_text("rs2\nrs7\n", encoding="utf-8")

    frequencies = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        frequencies.append(sum(observed) / (2.0 * len(observed)))
    minor_frequencies = [min(value, 1.0 - value) for value in frequencies]
    maf_indices = [index for index in all_indices if minor_frequencies[index] > 0.2]
    max_maf_indices = [index for index in all_indices if minor_frequencies[index] <= 0.3]
    assert 0 < len(maf_indices) < len(markers)
    assert 0 < len(max_maf_indices) < len(markers)

    supplied = [0.125 + 0.0625 * (index % 6) for index in all_indices]
    update_freq = work / "update.freq"
    update_freq.write_text(
        "".join(f"rs{index} {'A' if index % 2 == 0 else 'G'} {supplied[index]}\n" for index in all_indices),
        encoding="utf-8",
    )
    references = ["A" if index % 2 == 0 else "G" for index in all_indices]
    update_ref = work / "update_ref.txt"
    update_ref.write_text(
        "".join(f"rs{index} {references[index]}\n" for index in all_indices),
        encoding="utf-8",
    )

    cases = (
        ("extract-snp", ["--extract-snp", "rs3"], expected_freq_rows(markers, [3])),
        (
            "exclude-snp",
            ["--exclude-snp", "rs3"],
            expected_freq_rows(markers, [index for index in all_indices if index != 3]),
        ),
        ("extract-region-snp", ["--extract-region-snp", "rs3", 2], expected_freq_rows(markers, [3])),
        ("extract-region-bp", ["--extract-region-bp", 1, positions[3], 2], expected_freq_rows(markers, [3])),
        (
            "exclude-region-snp",
            ["--exclude-region-snp", "rs3", 2],
            expected_freq_rows(markers, [index for index in all_indices if index != 3]),
        ),
        (
            "exclude-region-bp",
            ["--exclude-region-bp", 1, positions[3], 2],
            expected_freq_rows(markers, [index for index in all_indices if index != 3]),
        ),
        ("maf", ["--maf", 0.2], expected_freq_rows(markers, maf_indices)),
        ("max-maf", ["--max-maf", 0.3], expected_freq_rows(markers, max_maf_indices)),
        ("keep", ["--keep", keep], expected_freq_rows(markers, all_indices, kept_samples)),
        ("remove", ["--remove", remove], expected_freq_rows(markers, all_indices, retained_samples)),
        (
            "exclude",
            ["--exclude", exclude],
            expected_freq_rows(markers, [index for index in all_indices if index not in (2, 7)]),
        ),
        (
            "update-freq",
            ["--update-freq", update_freq],
            [
                (f"rs{index}", "A", supplied[index] if index % 2 == 0 else 1.0 - supplied[index])
                for index in all_indices
            ],
        ),
        (
            "update-ref-allele",
            ["--update-ref-allele", update_ref],
            expected_freq_rows(markers, all_indices, references=references),
        ),
    )
    results = []
    for name, extra, expected in cases:
        outputs = []
        for threads in (1, 4):
            outputs.append(
                run_freq_case(gcta, work / name / f"threads_{threads}", "freq", prefix, extra, expected, threads)
            )
        assert outputs[0].read_bytes() == outputs[1].read_bytes()
        results.append(outputs[0])
    return results


def eigen_values(output):
    return [float(value) for value in Path(f"{output}.eigenval").read_text().splitlines()]


def assert_eigen_equal(first, second):
    values = eigen_values(first)
    reference = eigen_values(second)
    assert len(values) == len(reference)
    assert all(
        math.isclose(observed, expected, rel_tol=2e-4, abs_tol=2e-6)
        for observed, expected in zip(values, reference, strict=False)
    )


def scenario_grm_controls(gcta, work, threads):
    prefix, _ = make_basic_fixture(work)
    source = run_legacy(gcta, work, "source", ["--bfile", prefix, "--make-grm-v1"], threads, "GRM")
    outputs = []

    dominance = run_legacy(
        gcta, work, "dominance", ["--bfile", prefix, "--make-grm-v1", "--dominance"], threads, "--dominance"
    )
    direct_dominance = run_legacy(
        gcta, work, "direct_dominance", ["--bfile", prefix, "--make-grm-d-v1"], threads, "GRM of"
    )
    assert Path(f"{dominance}.d.grm.bin").read_bytes() == Path(f"{direct_dominance}.d.grm.bin").read_bytes()
    assert Path(f"{dominance}.d.grm.N.bin").read_bytes() == Path(f"{direct_dominance}.d.grm.N.bin").read_bytes()
    outputs.append(Path(f"{dominance}.d.grm.bin"))

    adjusted = run_legacy(
        gcta, work, "adjusted", ["--grm", source, "--make-grm", "--grm-adj", 0.05], threads, "--grm-adj"
    )
    assert read_floats(Path(f"{adjusted}.grm.bin")) != read_floats(Path(f"{source}.grm.bin"))
    outputs.append(Path(f"{adjusted}.grm.bin"))

    high_ld = run_legacy(
        gcta, work, "high_ld", ["--bfile", prefix, "--make-grm-v1", "--rm-high-ld", 0.8], threads, "--rm-high-ld"
    )
    assert all(math.isfinite(value) for value in read_floats(Path(f"{high_ld}.grm.bin")))
    outputs.append(Path(f"{high_ld}.grm.bin"))

    cutoff = run_legacy(
        gcta,
        work,
        "cutoff",
        ["--grm", source, "--make-grm", "--grm-cutoff", 0.5, "--save-ram"],
        threads,
        "Pruning the GRM",
    )
    cutoff_alias = run_legacy(
        gcta,
        work,
        "cutoff_alias",
        ["--grm", source, "--make-grm", "--grm-cutoff-v1", 0.5, "--save-ram"],
        threads,
        "Pruning the GRM",
    )
    assert Path(f"{cutoff}.grm.id").read_bytes() == Path(f"{cutoff_alias}.grm.id").read_bytes()
    assert Path(f"{cutoff}.grm.bin").read_bytes() == Path(f"{cutoff_alias}.grm.bin").read_bytes()
    outputs.append(Path(f"{cutoff_alias}.grm.bin"))

    binary_pca = run_legacy(
        gcta, work, "binary_pca", ["--grm-bin", source, "--pca", 2], threads, "Performing principal component analysis"
    )
    baseline_pca = run_legacy(
        gcta, work, "baseline_pca", ["--grm", source, "--pca", 2], threads, "Performing principal component analysis"
    )
    assert_eigen_equal(binary_pca, baseline_pca)
    outputs.append(Path(f"{binary_pca}.eigenval"))

    compressed = run_legacy(gcta, work, "compressed", ["--bfile", prefix, "--make-grm-gz"], threads, "GRM")
    gz_pca = run_legacy(
        gcta, work, "gz_pca", ["--grm-gz", compressed, "--pca", 2], threads, "Performing principal component analysis"
    )
    assert_eigen_equal(gz_pca, baseline_pca)
    outputs.append(Path(f"{gz_pca}.eigenval"))

    binary_list = Path(work) / "binary_grms.txt"
    binary_list.write_text(f"{source}\n", encoding="utf-8")
    mgrm_bin = run_legacy(
        gcta,
        work,
        "mgrm_bin",
        ["--mgrm-bin", binary_list, "--pca", 2],
        threads,
        "Performing principal component analysis",
    )
    assert_eigen_equal(mgrm_bin, baseline_pca)
    outputs.append(Path(f"{mgrm_bin}.eigenval"))

    gz_list = Path(work) / "gz_grms.txt"
    gz_list.write_text(f"{compressed}\n", encoding="utf-8")
    mgrm_gz = run_legacy(
        gcta, work, "mgrm_gz", ["--mgrm-gz", gz_list, "--pca", 2], threads, "Performing principal component analysis"
    )
    assert_eigen_equal(mgrm_gz, baseline_pca)
    outputs.append(Path(f"{mgrm_gz}.eigenval"))

    prune_default = run_legacy(
        gcta,
        work,
        "prune_default",
        ["--bfile", prefix, "--ld-pruning", 0.5, "--ld-wind", 1],
        threads,
        "Pruning SNPs for LD",
    )
    prune_alias = run_legacy(
        gcta,
        work,
        "prune_alias",
        ["--bfile", prefix, "--ld-pruning", 0.5, "--make-grm-wt-wind", 1],
        1,
        "Pruning SNPs for LD",
    )
    assert Path(f"{prune_default}.prune.in").read_bytes() == Path(f"{prune_alias}.prune.in").read_bytes()
    outputs.append(Path(f"{prune_alias}.prune.in"))
    return outputs


def scenario_ld_controls(gcta, work, threads):
    prefix = Path(work) / "input" / "ld"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    from plink import write_plink

    write_plink(prefix, LD_MARKERS)
    target = Path(work) / "target.txt"
    target.write_text("rs0\n", encoding="utf-8")
    outputs = []

    base = run_legacy(
        gcta, work, "base", ["--bfile", prefix, "--ld", target, "--ld-wind", 1000], threads, "Estimating LD structure"
    )
    step = run_legacy(
        gcta,
        work,
        "step",
        ["--bfile", prefix, "--ld", target, "--ld-wind", 1000, "--ld-step", 1],
        1,
        "Estimating LD structure",
    )
    assert Path(f"{step}.rsq.ld").exists() and Path(f"{base}.rsq.ld").exists()
    outputs.append(Path(f"{step}.rsq.ld"))

    include_target = run_legacy(
        gcta,
        work,
        "include_target",
        ["--bfile", prefix, "--ld", target, "--ld-wind", 1000, "--ld-i"],
        1,
        "Estimating LD structure",
    )
    assert "rs0" in Path(f"{include_target}.snp.ld").read_text().split()
    assert "rs0" not in Path(f"{base}.snp.ld").read_text().split()
    outputs.append(Path(f"{include_target}.snp.ld"))

    prune_default = run_legacy(
        gcta,
        work,
        "prune_default",
        ["--bfile", prefix, "--ld-pruning", 0.5, "--ld-wind", 1000],
        threads,
        "Pruning SNPs for LD",
    )
    prune_alias = run_legacy(
        gcta,
        work,
        "prune_alias",
        ["--bfile", prefix, "--ld-pruning", 0.5, "--ld-pruning-wind", 1000],
        1,
        "Pruning SNPs for LD",
    )
    assert Path(f"{prune_default}.prune.in").read_bytes() == Path(f"{prune_alias}.prune.in").read_bytes()
    outputs.append(Path(f"{prune_alias}.prune.in"))

    score = run_legacy(
        gcta, work, "score", ["--bfile", prefix, "--ld-score", "--ld-wind", 1000], threads, "Calculating LD score"
    )
    score_filtered = run_legacy(
        gcta,
        work,
        "score_filtered",
        ["--bfile", prefix, "--ld-score", "--ld-wind", 1000, "--ld-rsq-cutoff", 0.9],
        1,
        "Calculating LD score",
    )
    score_adjusted = run_legacy(
        gcta,
        work,
        "score_adjusted",
        ["--bfile", prefix, "--ld-score", "--ld-wind", 1000, "--ld-score-adj"],
        1,
        "Calculating LD score",
    )
    for path in (f"{score}.score.ld", f"{score_filtered}.score.ld", f"{score_adjusted}.score.ld"):
        rows = [row for row in read_table(path) if row]
        assert rows and all(math.isfinite(float(value)) for row in rows[1:] for value in row[3:7])
    outputs.extend((Path(f"{score_filtered}.score.ld"), Path(f"{score_adjusted}.score.ld")))

    return outputs


def read_hsq_values(path):
    values = {}
    for row in read_table(path):
        if len(row) < 2:
            continue
        try:
            values[row[0]] = float(row[1])
        except ValueError:
            pass
    return values


def make_indefinite_reml_fixture(work, sample_count=16, diagonal=None):
    prefix = Path(work) / "input" / "indefinite"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if diagonal is None:
        diagonal = [-0.1, -0.2, 100.0] + [1e-20] * (sample_count - 3)
    assert len(diagonal) == sample_count
    with Path(f"{prefix}.grm.bin").open("wb") as stream:
        for row in range(sample_count):
            for column in range(row + 1):
                stream.write(struct.pack("<f", diagonal[row] if row == column else 0.0))
    with Path(f"{prefix}.grm.N.bin").open("wb") as stream:
        for row in range(sample_count):
            for _ in range(row + 1):
                stream.write(struct.pack("<f", 1000.0))
    Path(f"{prefix}.grm.id").write_text("".join(f"F1 I{index}\n" for index in range(sample_count)), encoding="utf-8")
    pheno = Path(work) / "one.phen"
    pheno.write_text(
        "".join(f"F1 I{index} {(index % 5) - 2 + 0.1 * index}\n" for index in range(sample_count)),
        encoding="utf-8",
    )
    return prefix, pheno


def scenario_reml_controls(gcta, work, threads):
    grm, pheno = make_family_grm(gcta, work, sample_count=64, marker_count=201)
    base = ["--grm", grm, "--pheno", pheno, "--reml", "--reml-priors", 0.5]
    variants = (
        ("force-converge", ["--reml-no-lrt", "--reml-force-converge"]),
        ("allow-no-converge", ["--reml-no-lrt", "--reml-allow-no-converge"]),
        ("amzvc", ["--reml-no-lrt", "--reml-amzvc"]),
        ("bending", ["--reml-no-lrt", "--reml-bending"]),
        ("bendV", ["--reml-no-lrt", "--reml-bendV"]),
        ("diag-one", ["--reml-no-lrt", "--reml-diag-one"]),
        ("diag-adj", ["--reml-no-lrt", "--reml-diagV-adj", 1]),
        ("diag-mul", ["--reml-no-lrt", "--reml-diag-mul", 0.05]),
        ("inv-mtd", ["--reml-no-lrt", "--reml-inv-mtd", 1]),
        ("pred-rand", ["--reml-no-lrt", "--reml-pred-rand"]),
        ("est-fix-varcov", ["--reml-est-fix-varcov"]),
        ("priors-var", ["--reml-no-lrt", "--reml-priors-var", 0.5, 0.5]),
        ("fixed-var", ["--reml-no-lrt", "--reml-fixed-var", 0.5, 0.5]),
        ("lrt", ["--reml-lrt", 1]),
        ("fisher-scoring", ["--reml-no-lrt", "--reml-alg", 1]),
        ("em", ["--reml-no-lrt", "--reml-alg", 2]),
        ("inv-lu", ["--reml-no-lrt", "--reml-inv-mtd", 2]),
        ("force-converge-short", ["--reml-no-lrt", "--reml-force-converge", "--reml-maxit", 2]),
        ("allow-no-converge-short", ["--reml-no-lrt", "--reml-allow-no-converge", "--reml-maxit", 2]),
    )
    outputs = []
    for name, flags in variants:
        case = Path(work) / name
        maxit = [] if "--reml-maxit" in flags else ["--reml-maxit", 100]
        output = run_legacy(gcta, case, "reml", [*base, *maxit, *flags], threads, "Analysis finished")
        hsq = Path(f"{output}.hsq")
        assert hsq.exists(), name
        values = read_hsq_values(hsq)
        assert values["n"] == 64
        assert all(math.isfinite(values[key]) for key in ("V(G)", "V(e)", "Vp", "V(G)/Vp", "logL"))
        assert_close(values["V(G)"] + values["V(e)"], values["Vp"], f"{name} variance sum")
        assert_close(values["V(G)"] / values["Vp"], values["V(G)/Vp"], f"{name} heritability")
        log = Path(f"{output}.log").read_text(encoding="utf-8")
        if name in ("force-converge-short", "allow-no-converge-short"):
            assert "Warning: Log-likelihood not converged. Results are not reliable." in log
        elif name == "fisher-scoring":
            assert "Running Fisher-scoring REML algorithm" in log
        elif name == "em":
            assert "Running EM-REML algorithm" in log
        outputs.append(hsq)

    expect_error(
        gcta,
        work,
        "unconverged",
        [*base, "--reml-no-lrt", "--reml-maxit", 2, "--out", Path(work) / "unconverged_result"],
    )
    assert "Log-likelihood not converged (stop after 2 iteractions)" in Path(work / "unconverged.console").read_text(
        encoding="utf-8"
    )

    even = Path(work) / "even.snplist"
    even.write_text("".join(f"rs{index}\n" for index in range(0, 201, 2)), encoding="utf-8")
    second = run_legacy(
        gcta,
        Path(work) / "multigrm_input",
        "even",
        ["--bfile", Path(pheno).with_suffix(""), "--extract", even, "--make-grm-v1"],
        threads,
        "GRM",
    )
    grm_list = Path(work) / "reml_grms.txt"
    grm_list.write_text(f"{grm}\n{second}\n", encoding="utf-8")
    multigrm = run_legacy(
        gcta,
        Path(work) / "multigrm",
        "reml",
        [
            "--mgrm",
            grm_list,
            "--pheno",
            pheno,
            "--reml",
            "--reml-priors",
            0.25,
            0.25,
            "--reml-maxit",
            100,
        ],
        threads,
        "Log-likelihood ratio converged",
    )
    multigrm_hsq = Path(f"{multigrm}.hsq")
    values = read_hsq_values(multigrm_hsq)
    assert values["n"] == 64
    assert all(math.isfinite(values[key]) for key in ("V(G1)", "V(G2)", "V(e)", "Vp", "logL"))
    assert_close(values["V(G1)"] + values["V(G2)"] + values["V(e)"], values["Vp"], "multi-GRM variance sum")
    for component in ("V(G1)", "V(G2)"):
        assert_close(values[component] / values["Vp"], values[f"{component}/Vp"], f"{component} heritability")
    sum_row = next(row for row in read_table(multigrm_hsq) if row[:3] == ["Sum", "of", "V(G)/Vp"])
    assert_close(float(sum_row[3]), (values["V(G1)"] + values["V(G2)"]) / values["Vp"], "summed heritability")
    outputs.append(multigrm_hsq)

    expect_error(
        gcta,
        work,
        "multigrm_prior_count",
        [
            "--mgrm",
            grm_list,
            "--pheno",
            pheno,
            "--reml",
            "--reml-priors-var",
            0.2,
            "--out",
            Path(work) / "multigrm_prior_count_result",
        ],
    )
    assert "At least 2 prior values should be specified" in Path(work / "multigrm_prior_count.console").read_text(
        encoding="utf-8"
    )

    special_grm, special_pheno = make_indefinite_reml_fixture(Path(work) / "inverse")
    special_cases = (
        (
            "active-bending",
            ["--reml-bending", "--reml-fixed-var", 1, 1],
            "Bending the 1th GRM completed.",
            1.0,
        ),
        (
            "diagonal-fallback",
            ["--reml-diagV-adj", 1, "--reml-fixed-var", 1, 0, "--reml-force-converge"],
            "A small positive value is added to the diagonals.",
            0.0,
        ),
        (
            "bending-fallback",
            ["--reml-diagV-adj", 2, "--reml-fixed-var", 1, 0, "--reml-force-converge"],
            'Switching to the "bending" approach to invert V.',
            0.0,
        ),
    )
    for name, flags, diagnostic, residual in special_cases:
        output = run_legacy(
            gcta,
            Path(work) / name,
            "reml",
            ["--grm", special_grm, "--pheno", special_pheno, "--reml", "--reml-no-lrt", *flags],
            threads,
            "Analysis finished",
        )
        hsq = Path(f"{output}.hsq")
        values = read_hsq_values(hsq)
        assert values["n"] == 16
        assert all(math.isfinite(values[key]) for key in ("V(G)", "V(e)", "Vp", "V(G)/Vp", "logL"))
        assert_close(values["V(G)"], 1.0, f"{name} fixed genetic variance")
        assert_close(values["V(e)"], residual, f"{name} fixed residual variance")
        assert_close(values["Vp"], 1.0 + residual, f"{name} phenotypic variance")
        assert diagnostic in Path(f"{output}.log").read_text(encoding="utf-8")
        outputs.append(hsq)
    return outputs


def scenario_reml_inputs(gcta, work, threads):
    grm, pheno = make_family_grm(gcta, work, sample_count=64, marker_count=201)
    phenotypes = [line.split() for line in Path(pheno).read_text(encoding="utf-8").splitlines()]
    discrete = Path(work) / "gxe.txt"
    discrete.write_text(
        "".join(f"{row[0]} {row[1]} {'A' if index % 2 else 'B'}\n" for index, row in enumerate(phenotypes)),
        encoding="utf-8",
    )
    quantitative = Path(work) / "gxqe.txt"
    quantitative.write_text(
        "".join(f"{row[0]} {row[1]} {(index % 7 - 3) / 3.0}\n" for index, row in enumerate(phenotypes)),
        encoding="utf-8",
    )
    weights = Path(work) / "weights.txt"
    weights.write_text("".join(f"{row[0]} {row[1]} 1.0\n" for row in phenotypes), encoding="utf-8")
    qcovar = Path(pheno).with_suffix(".qcovar")
    variants = (
        ("prevalence", ["--reml-priors", 0.5, "--mpheno", 2, "--prevalence", 0.1]),
        ("cvblup", ["--reml-priors", 0.5, "--cvblup"]),
        ("gxe", ["--reml-priors", 0.5, 0.5, "--gxe", discrete]),
        ("gxqe", ["--reml-priors", 0.5, 0.5, "--gxqe", quantitative]),
        ("res-diag", ["--reml-priors", 0.5, "--reml-res-diag", weights]),
        (
            "covariates",
            ["--reml-priors", 0.5, "--qcovar", qcovar, "--covar", discrete, "--reml-est-fix"],
        ),
    )
    base = ["--grm", grm, "--pheno", pheno, "--reml", "--reml-maxit", 100, "--reml-no-lrt"]
    outputs = []
    for name, flags in variants:
        case = Path(work) / name
        output = run_legacy(gcta, case, "reml", [*base, *flags], threads, "Analysis finished")
        hsq = Path(f"{output}.hsq")
        assert hsq.exists() and hsq.stat().st_size > 0, name
        assert any(
            math.isfinite(float(row[1])) for row in read_table(hsq) if len(row) > 1 and row[0] in ("V(G)", "V(G)/Vp")
        )
        if name == "covariates":
            rows = read_table(hsq)
            fixed_start = rows.index(["Fix_eff", "SE"])
            fixed_rows = rows[fixed_start + 1 :]
            assert len(fixed_rows) == 4
            assert all(math.isfinite(float(value)) for row in fixed_rows for value in row)
            log = Path(f"{output}.log").read_text(encoding="utf-8")
            assert "2 quantitative variable(s) included as covariate(s)." in log
            assert "1 discrete variable(s) included as covariate(s)." in log
        outputs.append(hsq)
    return outputs


def scenario_bivar_controls(gcta, work, threads):
    from test_bivar import make_fixture as make_bivar_fixture

    grm, pheno = make_bivar_fixture(work, gcta)
    phenotypes = [line.split() for line in Path(pheno).read_text(encoding="utf-8").splitlines()]
    discrete = Path(work) / "bivar.covar"
    discrete.write_text(
        "".join(f"{row[0]} {row[1]} {'A' if index % 2 else 'B'}\n" for index, row in enumerate(phenotypes)),
        encoding="utf-8",
    )
    qcovar = Path(work) / "input" / "family.qcovar"
    common = ["--grm", grm, "--pheno", pheno, "--reml-bivar", "--reml-maxit", 100]
    variants = (
        ("baseline", ["--reml-no-lrt"]),
        ("no-constrain", ["--reml-no-lrt", "--reml-bivar-no-constrain"]),
        ("nocove", ["--reml-no-lrt", "--reml-bivar-nocove"]),
        ("prevalence", ["--reml-no-lrt", "--reml-bivar-prevalence", 0.1, 0.1]),
        ("lrt-rg", ["--reml-bivar-lrt-rg", 0]),
        ("covariates", ["--reml-no-lrt", "--qcovar", qcovar, "--covar", discrete]),
        ("priors", ["--reml-no-lrt", "--reml-priors", 0.4, 0.4, 0.1, 0, 0, 0]),
        ("priors-var", ["--reml-no-lrt", "--reml-priors-var", 0.4, 0.4, 0.1, 0.6, 0.6, 0.1]),
        ("fisher-scoring", ["--reml-no-lrt", "--reml-alg", 1]),
    )
    outputs = []
    for name, flags in variants:
        output = run_legacy(
            gcta, Path(work) / name, "bivar", [*common, *flags], threads, "Log-likelihood ratio converged"
        )
        hsq = Path(f"{output}.hsq")
        values = read_hsq_values(hsq)
        assert values["n"] == 256
        assert -1.5 <= values["rG"] <= 1.5
        assert math.isfinite(values["logL"])
        for trait in (1, 2):
            assert_close(
                values[f"V(G)_tr{trait}"] + values[f"V(e)_tr{trait}"],
                values[f"Vp_tr{trait}"],
                f"{name} trait {trait} variance sum",
            )
            assert_close(
                values[f"V(G)_tr{trait}"] / values[f"Vp_tr{trait}"],
                values[f"V(G)/Vp_tr{trait}"],
                f"{name} trait {trait} heritability",
            )
        log = Path(f"{output}.log").read_text(encoding="utf-8")
        if name == "covariates":
            assert "2 quantitative variable(s) included as covariate(s)." in log
            assert "1 discrete variable(s) included as covariate(s)." in log
        elif name in ("priors", "priors-var"):
            assert "Prior values of variance components:" in log
        elif name == "fisher-scoring":
            assert "Running Fisher-scoring REML algorithm" in log
        outputs.append(hsq)

    disjoint_pheno = Path(work) / "disjoint.phen"
    disjoint_rows = []
    for index, fields in enumerate(phenotypes):
        fields = fields.copy()
        if index < len(phenotypes) // 2:
            fields[3] = "NA"
        else:
            fields[2] = "NA"
        disjoint_rows.append("\t".join(fields) + "\n")
    disjoint_pheno.write_text("".join(disjoint_rows), encoding="utf-8")
    disjoint = run_legacy(
        gcta,
        Path(work) / "disjoint",
        "bivar",
        ["--grm", grm, "--pheno", disjoint_pheno, "--reml-bivar", "--reml-maxit", 100, "--reml-no-lrt"],
        threads,
        "Log-likelihood ratio converged",
    )
    disjoint_hsq = Path(f"{disjoint}.hsq")
    values = read_hsq_values(disjoint_hsq)
    assert values["n"] == 128
    assert "C(e)_tr12" not in values
    assert "no individuals were measured for both traits" in Path(f"{disjoint}.log").read_text(encoding="utf-8")
    assert math.isfinite(values["logL"])
    outputs.append(disjoint_hsq)

    binary_pheno = Path(work) / "binary.phen"
    thresholds = []
    for column in (2, 3):
        ordered = sorted(float(row[column]) for row in phenotypes)
        thresholds.append((ordered[len(ordered) // 2 - 1] + ordered[len(ordered) // 2]) / 2.0)
    binary_pheno.write_text(
        "".join(
            f"{row[0]} {row[1]} {int(float(row[2]) > thresholds[0])} {int(float(row[3]) > thresholds[1])}\n"
            for row in phenotypes
        ),
        encoding="utf-8",
    )
    binary = run_legacy(
        gcta,
        Path(work) / "binary_prevalence",
        "bivar",
        [
            "--grm",
            grm,
            "--pheno",
            binary_pheno,
            "--reml-bivar",
            "--reml-no-lrt",
            "--reml-fixed-var",
            0.3,
            0.3,
            0.1,
            0.7,
            0.7,
            0.1,
            "--reml-bivar-prevalence",
            0.1,
            "--reml-force-converge",
        ],
        threads,
        "the model is evaluated at fixed variance components",
    )
    binary_hsq = Path(f"{binary}.hsq")
    values = read_hsq_values(binary_hsq)
    assert values["n"] == 256
    quantile = NormalDist().inv_cdf(0.9)
    density = NormalDist().pdf(quantile)
    liability_factor = (0.1 * 0.9 / (density * density)) * (0.1 * 0.9 / (0.5 * 0.5))
    for trait in (1, 2):
        assert_close(values[f"V(G)/Vp_tr{trait}"], 0.3, f"binary trait {trait} observed-scale heritability")
        assert_close(
            values[f"V(G)/Vp_tr{trait}_L"],
            0.3 * liability_factor,
            f"binary trait {trait} liability-scale heritability",
        )
    outputs.append(binary_hsq)

    source_prefix = Path(work) / "input" / "family"
    even = Path(work) / "bivar_even.snplist"
    even.write_text(
        "".join(line.split()[1] + "\n" for line in source_prefix.with_suffix(".bim").read_text().splitlines()[::2]),
        encoding="utf-8",
    )
    second = run_legacy(
        gcta,
        Path(work) / "multigrm_input",
        "even",
        ["--bfile", source_prefix, "--extract", even, "--make-grm-v1"],
        threads,
        "GRM",
    )
    grm_list = Path(work) / "bivar_grms.txt"
    grm_list.write_text(f"{grm}\n{second}\n", encoding="utf-8")
    multigrm = run_legacy(
        gcta,
        Path(work) / "multigrm",
        "bivar",
        [
            "--mgrm",
            grm_list,
            "--pheno",
            pheno,
            "--reml-bivar",
            1,
            2,
            "--reml-no-lrt",
            "--reml-fixed-var",
            0.3,
            0.3,
            0.05,
            0.2,
            0.2,
            0.02,
            0.5,
            0.5,
            0.05,
        ],
        threads,
        "the model is evaluated at fixed variance components",
    )
    multigrm_hsq = Path(f"{multigrm}.hsq")
    values = read_hsq_values(multigrm_hsq)
    assert values["n"] == 256
    for trait in (1, 2):
        assert_close(
            values[f"V(G1)_tr{trait}"] + values[f"V(G2)_tr{trait}"] + values[f"V(e)_tr{trait}"],
            values[f"Vp_tr{trait}"],
            f"bivariate multi-GRM trait {trait} variance sum",
        )
        for component in ("V(G1)", "V(G2)"):
            assert_close(
                values[f"{component}_tr{trait}"] / values[f"Vp_tr{trait}"],
                values[f"{component}/Vp_tr{trait}"],
                f"bivariate multi-GRM {component} trait {trait} heritability",
            )
    assert_close(values["rG1"], 0.05 / 0.3, "first multi-GRM genetic correlation")
    assert_close(values["rG2"], 0.02 / 0.2, "second multi-GRM genetic correlation")
    assert math.isfinite(values["logL"])
    outputs.append(multigrm_hsq)

    multigrm_lrt_rg = run_legacy(
        gcta,
        Path(work) / "multigrm_lrt_rg",
        "bivar",
        [
            "--mgrm",
            grm_list,
            "--pheno",
            pheno,
            "--reml-bivar",
            1,
            2,
            "--reml-maxit",
            100,
            "--reml-force-converge",
            "--reml-bivar-lrt-rg",
            0.4,
            0.3,
        ],
        threads,
        "genetic correlations being fixed at",
    )
    multigrm_lrt_rg_hsq = Path(f"{multigrm_lrt_rg}.hsq")
    values = read_hsq_values(multigrm_lrt_rg_hsq)
    assert values["n"] == 256
    assert math.isfinite(values["logL0"])
    assert math.isfinite(values["LRT"])
    assert values["LRT"] >= 0.0
    assert values["df"] == 2.0
    assert_close(
        values["LRT"],
        2.0 * (values["logL"] - values["logL0"]),
        "multi-GRM fixed-rG LRT",
        rel_tol=1e-3,
        abs_tol=1e-3,
    )
    for index in (1, 2):
        assert -1.0 - 1e-3 <= values[f"rG{index}"] <= 1.0 + 1e-3
        variance1 = values[f"V(G{index})_tr1"]
        variance2 = values[f"V(G{index})_tr2"]
        covariance = values[f"C(G{index})_tr12"]
        if variance1 > 1e-9 and variance2 > 1e-9:
            assert_close(
                values[f"rG{index}"],
                covariance / math.sqrt(variance1 * variance2),
                f"multi-GRM rG{index} from variance components",
                rel_tol=1e-3,
                abs_tol=1e-3,
            )
    log = Path(f"{multigrm_lrt_rg}.log").read_text(encoding="utf-8")
    assert "genetic correlations being fixed at 0.40000\t0.30000" in log
    outputs.append(multigrm_lrt_rg_hsq)

    expect_error(
        gcta,
        work,
        "multigrm_bad_priors",
        [
            "--mgrm",
            grm_list,
            "--pheno",
            pheno,
            "--reml-bivar",
            1,
            2,
            "--reml-priors",
            0.8,
            0.5,
            0,
            0.8,
            0.5,
            0,
            0,
            0,
            0,
            "--out",
            Path(work) / "multigrm_bad_priors_result",
        ],
    )
    assert "The sum of all prior values for trait 1 should not exceed 1.0" in Path(
        work / "multigrm_bad_priors.console"
    ).read_text(encoding="utf-8")

    special_grm, special_pheno = make_indefinite_reml_fixture(
        Path(work) / "inverse", diagonal=[-0.1, -0.2] + [1.0] * 14
    )
    special_rows = [line.split() for line in special_pheno.read_text(encoding="utf-8").splitlines()]
    special_two = Path(work) / "inverse" / "two.phen"
    special_two.write_text(
        "".join(
            f"{row[0]} {row[1]} {row[2]} {((index * 3) % 7) - 3 - 0.2 * index}\n"
            for index, row in enumerate(special_rows)
        ),
        encoding="utf-8",
    )
    inverse = run_legacy(
        gcta,
        Path(work) / "inverse_fallback",
        "bivar",
        [
            "--grm",
            special_grm,
            "--pheno",
            special_two,
            "--reml-bivar",
            "--reml-no-lrt",
            "--reml-fixed-var",
            1,
            1,
            0.1,
            0,
            0,
            0,
            "--reml-force-converge",
        ],
        threads,
        "the model is evaluated at fixed variance components",
    )
    inverse_hsq = Path(f"{inverse}.hsq")
    values = read_hsq_values(inverse_hsq)
    assert values["n"] == 32
    assert_close(values["V(G)_tr1"], 1.0, "bivariate fallback trait 1 genetic variance")
    assert_close(values["V(G)_tr2"], 1.0, "bivariate fallback trait 2 genetic variance")
    assert_close(values["rG"], 0.1, "bivariate fallback genetic correlation")
    assert math.isfinite(values["logL"])
    outputs.append(inverse_hsq)

    expect_error(
        gcta,
        work,
        "same_trait",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--reml-bivar",
            1,
            1,
            "--out",
            Path(work) / "same_trait_result",
        ],
    )
    assert "--reml-bivar. Invalid input parameters." in Path(work / "same_trait.console").read_text(encoding="utf-8")
    return outputs


def scenario_mlma_controls(gcta, work, threads):
    grm, pheno = make_family_grm(gcta, work, sample_count=64, marker_count=201)
    qcovar = Path(grm).with_suffix(".qcovar")
    if not qcovar.exists():
        qcovar = Path(pheno).with_suffix(".qcovar")
    source_prefix = Path(pheno).with_suffix("")
    extract = Path(work) / "subset.snplist"
    extract.write_text("".join(f"rs{index}\n" for index in range(0, 201, 2)), encoding="utf-8")
    subset_grm = run_legacy(
        gcta, work, "subset_grm", ["--bfile", source_prefix, "--extract", extract, "--make-grm-v1"], threads, "GRM"
    )
    base = [
        "--bfile",
        source_prefix,
        "--grm",
        grm,
        "--pheno",
        pheno,
        "--mlma",
        "--reml-priors",
        0.5,
        "--reml-maxit",
        100,
    ]
    variants = (
        ("baseline", []),
        ("no-adj", ["--mlma-no-adj-covar"]),
        ("no-preadj", ["--mlma-no-preadj-covar"]),
        ("subtract", ["--mlma-subtract-grm", subset_grm]),
    )
    outputs = []
    for name, flags in variants:
        arguments = [*base, *flags]
        output = run_legacy(gcta, Path(work) / name, "mlma", arguments, threads, "Running association tests")
        rows = [row for row in read_table(Path(f"{output}.mlma")) if row]
        assert len(rows) == 202
        assert all(math.isfinite(float(row[8])) for row in rows[1:] if 0.0 < float(row[5]) < 1.0)
        outputs.append(Path(f"{output}.mlma"))
    assert [row[1] for row in read_table(outputs[1])[1:]] == [row[1] for row in read_table(outputs[0])[1:]]
    return outputs


def scenario_simu_controls(gcta, work, threads):
    prefix, qtl = make_simu_fixture(work)
    output = run_legacy(
        gcta,
        work,
        "simu",
        [
            "--bfile",
            prefix,
            "--simu-qt",
            "--simu-rep",
            1,
            "--simu-hsq",
            0.5,
            "--simu-causal-loci",
            qtl,
            "--simu-seed",
            12345,
            "--simu-eff-mod",
            1,
            "--simu-embayesb",
            "--simu-ouput-causal",
        ],
        threads,
        "Simulating",
    )
    par_rows = read_table(Path(f"{output}.par"))
    phen_rows = read_table(Path(f"{output}.emb"))
    assert par_rows[0] == ["QTL", "RefAllele", "Frequency", "Effect"]
    assert [row[0] for row in par_rows[1:]] == ["rs1", "rs2"]
    assert all(math.isfinite(float(row[3])) for row in par_rows[1:])
    assert len(phen_rows) >= 128
    assert all(math.isfinite(float(value)) for row in phen_rows for value in row[1:])
    return Path(f"{output}.par")


def scenario_dosage_controls(gcta, work, threads):
    dose, info = write_dosage_fixture(work, "mach")
    baseline = run_legacy(gcta, work, "mach", ["--dosage-mach", dose, info, "--make-grm"], threads, "GRM")
    compressed = Path(f"{dose}.gz")
    with gzip.open(compressed, "wt", encoding="utf-8") as stream:
        stream.write(Path(dose).read_text(encoding="utf-8"))
    gz = run_legacy(gcta, work, "mach_gz", ["--dosage-mach-gz", compressed, info, "--make-grm"], threads, "GRM")
    assert_grm_equal(baseline, gz)

    info_rows = Path(info).read_text(encoding="utf-8").splitlines()
    fields = info_rows[1].split()
    fields[-1] = "0.5"
    info_rows[1] = " ".join(fields)
    filtered_info = Path(work) / "filtered.info"
    filtered_info.write_text("\n".join(info_rows) + "\n", encoding="utf-8")
    filtered = run_legacy(
        gcta,
        work,
        "filtered",
        ["--dosage-mach", dose, filtered_info, "--imput-rsq", 0.8, "--make-grm"],
        threads,
        "GRM",
    )
    assert "After filtering for imputation Rsq > 0.8, there are 3 SNPs" in Path(f"{filtered}.log").read_text(
        encoding="utf-8"
    )

    updated_info = Path(work) / "updated_rsq.txt"
    updated_info.write_text("".join(f"rs{index} 0.95\n" for index in range(4)), encoding="utf-8")
    updated = run_legacy(
        gcta,
        work,
        "updated",
        ["--dosage-mach", dose, filtered_info, "--update-imput-rsq", updated_info, "--make-grm"],
        threads,
        "GRM",
    )
    assert all(math.isfinite(value) for value in read_floats(Path(f"{updated}.grm.bin")))
    return Path(f"{gz}.grm.bin"), Path(f"{filtered}.grm.bin"), Path(f"{updated}.grm.bin")


def scenario_misc_controls(gcta, work, threads):
    prefix, _ = make_basic_fixture(work)
    expect_error(
        gcta,
        work,
        "bfile2_without_bfile",
        ["--bfile2", prefix, "--freq-v1", "--out", Path(work) / "result"],
    )
    assert "the option --bfile2 should always go with the option --bfile" in Path(
        work / "bfile2_without_bfile.console"
    ).read_text(encoding="utf-8")
    freq = run_legacy(gcta, work, "freq", ["--bfile", prefix, "--freq-v1"], threads, "Calculating allele frequencies")
    ssq = run_legacy(
        gcta, work, "ssq", ["--bfile", prefix, "--freq-v1", "--ssq"], threads, "Calculating allele frequencies"
    )
    assert Path(f"{ssq}.freq").exists()
    assert Path(f"{ssq}.freq").read_text() == Path(f"{freq}.freq").read_text()
    return Path(f"{ssq}.freq")


def main():
    parser = argparse.ArgumentParser(description="Legacy modifier regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    scenarios = {
        "filters": scenario_filters,
        "grm_controls": scenario_grm_controls,
        "ld_controls": scenario_ld_controls,
        "reml_controls": scenario_reml_controls,
        "reml_inputs": scenario_reml_inputs,
        "bivar_controls": scenario_bivar_controls,
        "mlma_controls": scenario_mlma_controls,
        "simu_controls": scenario_simu_controls,
        "dosage_controls": scenario_dosage_controls,
        "misc_controls": scenario_misc_controls,
    }
    if args.scenario not in scenarios:
        raise NotImplementedError(args.scenario)
    single = scenarios[args.scenario](args.gcta, work / "single", 1)
    multi = scenarios[args.scenario](args.gcta, work / "multi", 4)
    if isinstance(single, Path):
        single = (single,)
    if isinstance(multi, Path):
        multi = (multi,)
    for first, second in zip(single, multi, strict=False):
        assert Path(first).read_bytes() == Path(second).read_bytes(), (first, second)
    print(f"Passed legacy modifier scenario: {args.scenario}")


if __name__ == "__main__":
    main()
