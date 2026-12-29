#!/usr/bin/env python3

"""Differential tests for the typed `reml` command tree.

Every univariate and bivariate scenario runs the legacy raw-flag invocation
and the `gcta reml <action> ...` invocation of the same analysis,
comparing the primary artifacts byte for byte (.hsq, plus .indi.blp/
.indi.cvblp when the scenario requests them). Logs and console output are not
compared: the new entry point does not reproduce the legacy banner or option
echo. The errors scenario pins the parse contract: help exits 0, usage errors
exit 2 without creating a log file, and runtime analysis failures keep exit 1
with a log.
"""

import argparse
import math
import os
import struct
from pathlib import Path

from gcta_runner import assert_compute_device_from_arguments, assert_compute_device_line, run_gcta
from test_new_cojo_cli import run_next
from test_reml_matrix import make_fixture, make_subsets, write_sex, write_subset_lists, write_two_trait

_REFERENCE = None

SCENARIOS = (
    "univariate",
    "bivariate",
    "errors",
)

HSQ = (".hsq",)


def check_pair(
    gcta, work, name, old_arguments, new_arguments, suffixes=HSQ, threads=1, action="univariate", reference=None
):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        ["reml", action, *new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        for suffix in suffixes:
            old_bytes = Path(f"{old_prefix}{suffix}").read_bytes()
            new_bytes = Path(f"{new_prefix}{suffix}").read_bytes()
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"

    assert_compute_device_from_arguments(f"{new_prefix}.log", new_arguments)
    print(f"Passed typed reml {action} equivalence: {name}")


def make_disjoint_covariates(work, grm):
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    covar = Path(work) / "input" / "groups.txt"
    covar.write_text(
        "".join(f"{fid} {iid} {'A' if index % 2 else 'B'}\n" for index, (fid, iid) in enumerate(ids)),
        encoding="utf-8",
    )
    return covar


def make_weights(work, grm):
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    weights = Path(work) / "input" / "weights.txt"
    weights.write_text("".join(f"{fid} {iid} 1.0\n" for fid, iid in ids), encoding="utf-8")
    return weights


def make_binary_pheno(work, pheno):
    rows = [line.split() for line in Path(pheno).read_text(encoding="utf-8").splitlines()]
    binary = Path(work) / "input" / "binary.phen"
    binary.write_text(
        "".join(f"{row[0]}\t{row[1]}\t{1 if float(row[2]) > 0 else 0}\n" for row in rows),
        encoding="utf-8",
    )
    return binary


def make_binary_two_trait(work, pheno):
    rows = [line.split() for line in Path(pheno).read_text(encoding="utf-8").splitlines()]
    binary = Path(work) / "input" / "binary_two.phen"
    binary.write_text(
        "".join(
            f"{row[0]}\t{row[1]}\t{1 if float(row[2]) > 0 else 0}\t{1 if float(row[3]) > 0 else 0}\n" for row in rows
        ),
        encoding="utf-8",
    )
    return binary


def read_packed_grm(grm):
    """Read the float32 lower triangle of a .grm.bin/.grm.N.bin pair as symmetric matrices."""
    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    count = len(ids)
    values = struct.unpack(f"<{count * (count + 1) // 2}f", Path(f"{grm}.grm.bin").read_bytes())
    counts = struct.unpack(f"<{count * (count + 1) // 2}f", Path(f"{grm}.grm.N.bin").read_bytes())
    matrix = [[0.0] * count for _ in range(count)]
    pair_counts = [[0.0] * count for _ in range(count)]
    k = 0
    for i in range(count):
        for j in range(i + 1):
            matrix[i][j] = matrix[j][i] = values[k]
            pair_counts[i][j] = pair_counts[j][i] = counts[k]
            k += 1
    return ids, matrix, pair_counts


def write_symmetric_adjusted_grm(grm, output, factor, selected):
    """Evaluate the sampling-error adjustment symmetrically on `selected` individuals.

    Independent of GRMManipulation.cpp.
    """
    ids, matrix, counts = read_packed_grm(grm)
    sel = [i for i, key in enumerate(ids) if tuple(key) in selected]
    n = len(sel)
    diag_mean = sum(matrix[i][i] for i in sel) / n
    off_mean = sum(matrix[i][j] for i in sel for j in sel if j < i) / (0.5 * n * (n - 1))
    diag_var = sum((matrix[i][i] - diag_mean) ** 2 for i in sel) / (n - 1)
    off_var = sum((matrix[i][j] - off_mean) ** 2 for i in sel for j in sel if j < i) / (0.5 * n * (n - 1) - 1)
    packed = []
    for i in range(len(ids)):
        for j in range(i + 1):
            value = matrix[i][j]
            if i in sel and j in sel:
                if i == j:
                    if value > 0:
                        value = 1.0 + (1.0 - (factor + 1.0 / counts[i][i]) / diag_var) * (value - 1.0)
                elif counts[i][j] > 0:
                    value *= 1.0 - (factor + 1.0 / counts[i][j]) / off_var
            packed.append(value)
    Path(f"{output}.grm.id").parent.mkdir(parents=True, exist_ok=True)
    Path(f"{output}.grm.bin").write_bytes(struct.pack(f"<{len(packed)}f", *packed))
    Path(f"{output}.grm.N.bin").write_bytes(Path(f"{grm}.grm.N.bin").read_bytes())
    Path(f"{output}.grm.id").write_bytes(Path(f"{grm}.grm.id").read_bytes())
    return output


def write_symmetric_compensated_grm(grm, sex_file, output, mode):
    """Scale the full symmetric GRM for the sex codes, independently of GRMManipulation.cpp."""
    ids, matrix, _ = read_packed_grm(grm)
    sex = {}
    for line in Path(sex_file).read_text(encoding="utf-8").splitlines():
        fid, iid, code = line.split()
        sex[(fid, iid)] = int(code)
    first_scale, second_scale = (2.0, math.sqrt(2.0)) if mode == 1 else (0.5, math.sqrt(0.5))
    packed = []
    for i in range(len(ids)):
        for j in range(i + 1):
            product = sex[tuple(ids[i])] * sex[tuple(ids[j])]
            value = matrix[i][j]
            if product == 1:
                value *= first_scale
            elif product == 2:
                value *= second_scale
            packed.append(value)
    Path(f"{output}.grm.bin").write_bytes(struct.pack(f"<{len(packed)}f", *packed))
    Path(f"{output}.grm.N.bin").write_bytes(Path(f"{grm}.grm.N.bin").read_bytes())
    Path(f"{output}.grm.id").write_bytes(Path(f"{grm}.grm.id").read_bytes())
    return output


def assert_hsq_close(actual_path, expected_path, rel_tol=1e-4, abs_tol=1e-4):
    def rows(path):
        table = {}
        for line in Path(path).read_text(encoding="utf-8").splitlines()[1:]:
            fields = line.split("\t")
            if len(fields) >= 3:
                table[fields[0]] = (float(fields[1]), float(fields[2]))
        return table

    actual = rows(actual_path)
    expected = rows(expected_path)
    assert actual.keys() == expected.keys(), f"row mismatch: {actual_path} vs {expected_path}"
    for name in expected:
        for value_a, value_b in zip(actual[name], expected[name], strict=True):
            # The pre-adjusted GRM goes through float32 file storage, while the
            # in-place path adjusts in double; compare well below the 6-digit output.
            assert math.isclose(value_a, value_b, rel_tol=rel_tol, abs_tol=abs_tol), (
                f"{name}: {value_a} != {value_b} in {actual_path} vs {expected_path}"
            )


def check_bivariate_adjustment_oracle(gcta, work, grm, sex, keep, remove):
    """Bivariate REML reads both triangles of the GRM. The pinned reference
    adjusted and compensated only the lower triangle, so instead of a byte
    comparison with it, the typed symmetric results are compared with the same
    GRM adjusted or compensated in Python before the run."""
    ids, matrix, counts = read_packed_grm(grm)
    keys = [tuple(key) for key in ids]
    keep_ids = {tuple(line.split()[:2]) for line in Path(keep).read_text(encoding="utf-8").splitlines()}
    remove_ids = {tuple(line.split()[:2]) for line in Path(remove).read_text(encoding="utf-8").splitlines()}
    selected = {key for key in keys if key in keep_ids} - remove_ids
    sel = [i for i, key in enumerate(keys) if key in selected]
    n = len(sel)
    off_mean = sum(matrix[sel[a]][sel[b]] for a in range(n) for b in range(a)) / (0.5 * n * (n - 1))
    off_var = sum((matrix[sel[a]][sel[b]] - off_mean) ** 2 for a in range(n) for b in range(a)) / (
        0.5 * n * (n - 1) - 1
    )
    headroom = min(
        off_var - 1.0 / counts[sel[a]][sel[b]] for a in range(n) for b in range(a) if counts[sel[a]][sel[b]] > 0
    )
    assert headroom > 0, "the fixture needs positive off-diagonal headroom for --grm-adj"
    factor = 0.5 * headroom
    adjusted = write_symmetric_adjusted_grm(grm, work / "input" / "oracle_adj", factor, selected)

    # The typed fixture's two traits are perfectly correlated (rG = 1 in the
    # default run), so scaling the GRM hits the information-matrix boundary.
    # Give the oracle two non-collinear traits and no force-converge flags.
    state = 12345

    def next_uniform():
        nonlocal state
        state = (1103515245 * state + 12345) % (2**31)
        return state / (2**31) - 0.5

    ids = [line.split()[:2] for line in Path(f"{grm}.grm.id").read_text(encoding="utf-8").splitlines()]
    pheno_rows = []
    for fid, iid in ids:
        trait1 = next_uniform()
        trait2 = 0.5 * trait1 + next_uniform()
        pheno_rows.append(f"{fid}\t{iid}\t{trait1:.8f}\t{trait2:.8f}\n")
    oracle_pheno = work / "input" / "oracle_two.phen"
    oracle_pheno.write_text("".join(pheno_rows), encoding="utf-8")

    # adjust indexes the kept entries, so the filter lists can stay on both runs.
    in_place = run_gcta(
        gcta,
        work,
        "bivar_adj_sym",
        [
            "reml",
            "bivariate",
            "--grm",
            grm,
            "--pheno",
            oracle_pheno,
            "--keep",
            keep,
            "--remove",
            remove,
            "--grm-adj",
            factor,
        ],
        thread_flag="--threads",
    )
    precomputed = run_gcta(
        gcta,
        work,
        "bivar_adj_sym_oracle",
        ["reml", "bivariate", "--grm", adjusted, "--pheno", oracle_pheno, "--keep", keep, "--remove", remove],
        thread_flag="--threads",
    )
    assert_hsq_close(f"{in_place}.hsq", f"{precomputed}.hsq")

    # dosage_compensate keeps the reference's positional indexing (K26), which
    # agrees with the kept entries only on the unfiltered sample set.
    for mode in (0, 1):
        compensated = write_symmetric_compensated_grm(grm, sex, work / "input" / f"oracle_dc{mode}", mode)
        in_place = run_gcta(
            gcta,
            work,
            f"bivar_dc{mode}_sym",
            ["reml", "bivariate", "--grm", grm, "--pheno", oracle_pheno, "--update-sex", sex, "--dc", mode],
            thread_flag="--threads",
        )
        precomputed = run_gcta(
            gcta,
            work,
            f"bivar_dc{mode}_sym_oracle",
            ["reml", "bivariate", "--grm", compensated, "--pheno", oracle_pheno],
            thread_flag="--threads",
        )
        assert_hsq_close(f"{in_place}.hsq", f"{precomputed}.hsq")
    print("Passed bivariate REML symmetric adjustment/compensation oracle")


def check_bivariate(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    two_trait = write_two_trait(pheno, Path(work) / "input" / "two.phen")
    qcovar = prefix.with_suffix(".qcovar")
    keep, remove = write_subset_lists(work, grm)
    sex = write_sex(work, grm)
    covar = make_disjoint_covariates(work, grm)
    binary = make_binary_two_trait(work, pheno)
    _, _, mgrm = make_subsets(gcta, work, prefix)

    # Defaults: the trait positions are omitted, which the legacy trigger
    # spells as bare --reml-bivar. The short fixture needs the non-convergence
    # handling, exactly like the legacy bivariate oracles.
    check_pair(
        gcta,
        work,
        "default",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        threads=4,
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "explicit_traits",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "1",
            "2",
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )

    # The multi-GRM list; the likelihood-ratio test has no bivariate fields on
    # either path, so no LRT spelling is needed.
    check_pair(
        gcta,
        work,
        "mgrm",
        [
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        threads=4,
        action="bivariate",
    )

    # Shared solver and inversion policy.
    check_pair(
        gcta,
        work,
        "solver_inversion",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-alg",
            2,
            "--reml-inv-mtd",
            2,
            "--reml-diagV-adj",
            1,
            "--reml-diag-mul",
            0.05,
            "--reml-amzvc",
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--algorithm",
            2,
            "--inversion",
            2,
            "--diag-adj",
            1,
            "--diag-mul",
            0.05,
            "--amzvc",
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "priors",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-priors-var",
            0.4,
            0.4,
            0.1,
            0.6,
            0.6,
            0.1,
            "--reml-force-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--priors-var",
            0.4,
            0.4,
            0.1,
            0.6,
            0.6,
            0.1,
            "--force-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )

    # The bivariate prevalence: one value covers both traits, two values fill
    # them separately. The traits are case/control so the liability transform
    # engages, at fixed components like the legacy prevalence oracle.
    check_pair(
        gcta,
        work,
        "prevalence_one",
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--reml-bivar",
            1,
            2,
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
            "--reml-maxit",
            100,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--fixed-var",
            0.3,
            0.3,
            0.1,
            0.7,
            0.7,
            0.1,
            "--prevalence",
            0.1,
            "--force-converge",
            "--maxit",
            100,
        ],
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "prevalence_two",
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--reml-bivar",
            1,
            2,
            "--reml-fixed-var",
            0.3,
            0.3,
            0.1,
            0.7,
            0.7,
            0.1,
            "--reml-bivar-prevalence",
            0.1,
            0.4,
            "--reml-force-converge",
            "--reml-maxit",
            100,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--fixed-var",
            0.3,
            0.3,
            0.1,
            0.7,
            0.7,
            0.1,
            "--prevalence",
            0.1,
            0.4,
            "--force-converge",
            "--maxit",
            100,
        ],
        threads=4,
        action="bivariate",
    )

    # The bivariate-specific modifiers.
    check_pair(
        gcta,
        work,
        "nocove",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-bivar-nocove",
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--ignore-residual-covariance",
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )
    # The zero and non-zero representatives of the fixed correlation. The
    # legacy 'all zero or all non-zero' check never fired, so both spellings
    # are plain fixed-correlation runs on either path.
    check_pair(
        gcta,
        work,
        "fixed_rg_zero",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-bivar-lrt-rg",
            0,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--fixed-correlation",
            0,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "fixed_rg_nonzero",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-bivar-lrt-rg",
            0.5,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--fixed-correlation",
            0.5,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )
    check_pair(
        gcta,
        work,
        "no_correlation_constrain",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-bivar-no-constrain",
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--no-correlation-constrain",
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )
    # Two fixed correlations over the multi-GRM list exercise the per-GRM
    # truncation path; only current old/new equivalence is required here, the
    # pinned reference predates the fixed-correlation bounds fix.
    check_pair(
        gcta,
        work,
        "mgrm_fixed_rg",
        [
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-bivar-lrt-rg",
            0.4,
            0.3,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--mgrm",
            mgrm,
            "--pheno",
            two_trait,
            "--fixed-correlation",
            0.4,
            0.3,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        action="bivariate",
    )

    # Shared GRM manipulation steps, sample filters and covariates. --grm-adj
    # and --dc are excluded here: the reference applied them only to the lower
    # triangle, so the typed symmetric results use the Python oracle below.
    check_pair(
        gcta,
        work,
        "filters_covar",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--reml-bivar",
            1,
            2,
            "--reml-force-converge",
            "--reml-allow-no-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--force-converge",
            "--allow-no-converge",
            "--maxit",
            20,
        ],
        threads=4,
        action="bivariate",
    )
    check_bivariate_adjustment_oracle(gcta, work, grm, sex, keep, remove)

    # Prediction output; the optional artifact is compared as well. --cvblup
    # has no differential: the legacy bivariate cross-validation run segfaults
    # in reml_inversion::invert_v on the current binary (pre-existing, also on
    # the 256-sample fixture), so no legacy artifacts exist to compare.
    check_pair(
        gcta,
        work,
        "pred_rand",
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-pred-rand",
            "--reml-force-converge",
            "--reml-maxit",
            20,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            two_trait,
            "--pred-rand",
            "--force-converge",
            "--maxit",
            20,
        ],
        suffixes=(".hsq", ".indi.blp"),
        action="bivariate",
    )

    # The gz GRM spelling maps onto --grm with --input-format gz.
    gz_prefix = run_gcta(
        gcta,
        work,
        "bivar_grm_gz",
        ["grm", "build", "--bfile", prefix, "--output-format", "gz"],
        thread_flag="--threads",
    )
    check_pair(
        gcta,
        work,
        "grm_gz",
        [
            "--grm-gz",
            gz_prefix,
            "--pheno",
            two_trait,
            "--reml-bivar",
            1,
            2,
            "--reml-maxit",
            20,
            "--reml-force-converge",
        ],
        [
            "--grm",
            gz_prefix,
            "--input-format",
            "gz",
            "--pheno",
            two_trait,
            "--maxit",
            20,
            "--force-converge",
        ],
        action="bivariate",
    )


def check_univariate(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    qcovar = prefix.with_suffix(".qcovar")
    keep, remove = write_subset_lists(work, grm)
    sex = write_sex(work, grm)
    covar = make_disjoint_covariates(work, grm)
    weights = make_weights(work, grm)
    binary = make_binary_pheno(work, pheno)
    _, _, mgrm = make_subsets(gcta, work, prefix)

    # Defaults: single GRM, likelihood-ratio test on, binary input, 4 threads.
    check_pair(
        gcta,
        work,
        "default",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--maxit", 100],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "no_lrt",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 100],
    )

    # The multi-GRM default turns the likelihood-ratio test off; --lrt
    # re-enables it with an explicit component list.
    check_pair(
        gcta,
        work,
        "mgrm",
        ["--mgrm", mgrm, "--pheno", pheno, "--reml", "--reml-maxit", 100],
        ["--mgrm", mgrm, "--pheno", pheno, "--maxit", 100],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "mgrm_lrt",
        ["--mgrm", mgrm, "--pheno", pheno, "--reml", "--reml-lrt", 1, "--reml-maxit", 100],
        ["--mgrm", mgrm, "--pheno", pheno, "--lrt", 1, "--maxit", 100],
    )

    # Solver algorithms and iteration handling.
    check_pair(
        gcta,
        work,
        "algorithm_fisher",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-alg", 1, "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--algorithm", 1, "--maxit", 100],
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "algorithm_em",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-alg", 2, "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--algorithm", 2, "--maxit", 100],
    )
    check_pair(
        gcta,
        work,
        "maxit_short",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--reml",
            "--reml-no-lrt",
            "--reml-maxit",
            2,
            "--reml-force-converge",
            "--reml-allow-no-converge",
        ],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 2, "--force-converge", "--allow-no-converge"],
    )

    # Inversion and diagonal handling.
    check_pair(
        gcta,
        work,
        "inversion_diag",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--reml",
            "--reml-no-lrt",
            "--reml-inv-mtd",
            2,
            "--reml-diagV-adj",
            1,
            "--reml-diag-mul",
            0.05,
            "--reml-diag-one",
            "--reml-amzvc",
            "--reml-maxit",
            100,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--no-lrt",
            "--inversion",
            2,
            "--diag-adj",
            1,
            "--diag-mul",
            0.05,
            "--diag-one",
            "--amzvc",
            "--maxit",
            100,
        ],
    )
    check_pair(
        gcta,
        work,
        "bending",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-bending", "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--bending", "--maxit", 100],
    )

    # Priors of the proportions and of the variance components.
    check_pair(
        gcta,
        work,
        "priors",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-priors", 0.5, "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--priors", 0.5, "--maxit", 100],
    )
    check_pair(
        gcta,
        work,
        "priors_var",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--reml",
            "--reml-no-lrt",
            "--reml-priors-var",
            0.3,
            0.3,
            "--reml-maxit",
            100,
        ],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--priors-var", 0.3, 0.3, "--maxit", 100],
    )

    # Prediction outputs; the optional artifacts are compared as well.
    check_pair(
        gcta,
        work,
        "pred_rand",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100, "--reml-pred-rand"],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 100, "--pred-rand"],
        suffixes=(".hsq", ".indi.blp"),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "cvblup",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100, "--cvblup"],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 100, "--cvblup"],
        suffixes=(".hsq", ".indi.cvblp"),
    )

    # Fixed-effect estimation; --est-fix-varcov implies --est-fix.
    check_pair(
        gcta,
        work,
        "est_fix",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100, "--reml-est-fix"],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 100, "--est-fix"],
    )
    check_pair(
        gcta,
        work,
        "est_fix_varcov",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100, "--reml-est-fix-varcov"],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--maxit", 100, "--est-fix-varcov"],
    )

    # Liability-scale prevalence on a binary trait, at fixed components.
    check_pair(
        gcta,
        work,
        "prevalence",
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--reml",
            "--reml-no-lrt",
            "--reml-fixed-var",
            0.5,
            0.5,
            "--prevalence",
            0.2,
            "--reml-force-converge",
            "--reml-maxit",
            100,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            binary,
            "--no-lrt",
            "--fixed-var",
            0.5,
            0.5,
            "--prevalence",
            0.2,
            "--force-converge",
            "--maxit",
            100,
        ],
    )

    # Shared GRM manipulation steps and sample filters.
    check_pair(
        gcta,
        work,
        "filters",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--grm-adj",
            0.5,
            "--dc",
            0,
            "--reml",
            "--reml-maxit",
            100,
        ],
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--grm-cutoff",
            0.9,
            "--grm-adj",
            0.5,
            "--dc",
            0,
            "--maxit",
            100,
        ],
        threads=4,
    )

    # Covariates and environmental interactions.
    check_pair(
        gcta,
        work,
        "covariates",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--qcovar",
            qcovar,
            "--covar",
            covar,
            "--reml",
            "--reml-no-lrt",
            "--reml-maxit",
            100,
        ],
        ["--grm", grm, "--pheno", pheno, "--qcovar", qcovar, "--covar", covar, "--no-lrt", "--maxit", 100],
    )
    check_pair(
        gcta,
        work,
        "gxe",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-priors", 0.5, 0.5, "--gxe", covar],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--priors", 0.5, 0.5, "--gxe", covar],
    )
    check_pair(
        gcta,
        work,
        "gxqe",
        [
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--reml",
            "--reml-no-lrt",
            "--reml-priors",
            0.3,
            0.3,
            0.3,
            "--gxqe",
            qcovar,
        ],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--priors", 0.3, 0.3, 0.3, "--gxqe", qcovar],
    )
    check_pair(
        gcta,
        work,
        "res_diag",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-priors", 0.5, "--reml-res-diag", weights],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--priors", 0.5, "--res-diag", weights],
    )

    # The gz GRM spelling maps onto --grm with --input-format gz.
    gz_prefix = run_gcta(
        gcta, work, "grm_gz", ["grm", "build", "--bfile", prefix, "--output-format", "gz"], thread_flag="--threads"
    )
    check_pair(
        gcta,
        work,
        "grm_gz",
        ["--grm-gz", gz_prefix, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-maxit", 100],
        ["--grm", gz_prefix, "--input-format", "gz", "--pheno", pheno, "--no-lrt", "--maxit", 100],
    )

    check_pair(
        gcta,
        work,
        "within_family",
        ["--grm", grm, "--pheno", pheno, "--reml", "--reml-no-lrt", "--reml-wfam", "--reml-maxit", 100],
        ["--grm", grm, "--pheno", pheno, "--no-lrt", "--within-family", "--maxit", 100],
    )

    # The null model: the documented legacy `--reml --pheno <file>` without a
    # GRM fits y = Xb + e. The sample filters, covariates, residual weights,
    # prevalence and fixed-effect estimates keep their effect.
    check_pair(gcta, work, "null_model", ["--pheno", pheno, "--reml"], ["--pheno", pheno], threads=4)
    check_pair(
        gcta,
        work,
        "null_model_keep",
        ["--pheno", pheno, "--keep", keep, "--reml"],
        ["--pheno", pheno, "--keep", keep],
    )
    check_pair(
        gcta,
        work,
        "null_model_covariates",
        ["--pheno", pheno, "--qcovar", qcovar, "--covar", covar, "--reml"],
        ["--pheno", pheno, "--qcovar", qcovar, "--covar", covar],
    )
    check_pair(
        gcta,
        work,
        "null_model_est_fix",
        ["--pheno", pheno, "--reml", "--reml-est-fix", "--reml-est-fix-varcov"],
        ["--pheno", pheno, "--est-fix-varcov"],
    )
    check_pair(
        gcta,
        work,
        "null_model_weights",
        ["--pheno", pheno, "--reml", "--reml-res-diag", weights],
        ["--pheno", pheno, "--res-diag", weights],
    )
    check_pair(
        gcta,
        work,
        "null_model_case_control",
        ["--pheno", binary, "--reml", "--prevalence", 0.1],
        ["--pheno", binary, "--prevalence", 0.1],
    )


def check_errors(gcta, work):
    prefix, pheno, grm = make_fixture(gcta, work)
    sex = write_sex(work, grm)

    reml = ["reml"]

    help_code = run_next(gcta, work, "help_univariate", [*reml, "univariate", "--help"])
    assert help_code == 0, f"univariate --help: expected exit 0, got {help_code}"
    assert not (work / "univariate.log").exists(), "univariate --help must not create a log"
    assert (work / "help_univariate.console").read_text(encoding="utf-8"), "univariate --help printed nothing"
    help_code = run_next(gcta, work, "help_root", [*reml, "--help"])
    assert help_code == 0, f"reml --help: expected exit 0, got {help_code}"

    def expect_error(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*reml, *arguments])
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", ["univariate", "--grm", grm, "--pheno", pheno])
    expect_error("missing_pheno", ["univariate", "--grm", grm, "--out", "missing_pheno"])
    # The null model needs no GRM, but nothing can act on a GRM that is absent.
    null_model = ["univariate", "--pheno", pheno]
    expect_error("null_model_cutoff", [*null_model, "--out", "null_model_cutoff", "--grm-cutoff", 0.05])
    expect_error("null_model_adj", [*null_model, "--out", "null_model_adj", "--grm-adj", 0])
    expect_error("null_model_dc", [*null_model, "--out", "null_model_dc", "--dc", "1", "--update-sex", sex])
    expect_error("null_model_sex", [*null_model, "--out", "null_model_sex", "--update-sex", sex])
    expect_error("null_model_input_format", [*null_model, "--out", "null_model_input_format", "--input-format", "gz"])
    expect_error("null_model_pred_rand", [*null_model, "--out", "null_model_pred_rand", "--pred-rand"])
    expect_error("null_model_cvblup", [*null_model, "--out", "null_model_cvblup", "--cvblup"])
    expect_error("null_model_lrt", [*null_model, "--out", "null_model_lrt", "--lrt", 1])
    expect_error("null_model_no_lrt", [*null_model, "--out", "null_model_no_lrt", "--no-lrt"])
    expect_error("null_model_within_family", [*null_model, "--out", "null_model_within_family", "--within-family"])
    console = (work / "null_model_cutoff.console").read_text(encoding="utf-8")
    assert "--grm-cutoff requires a GRM input" in console, console
    expect_error(
        "both_grm_inputs",
        ["univariate", "--grm", grm, "--mgrm", grm, "--pheno", pheno, "--out", "both_grm_inputs"],
    )
    expect_error("no_action", [])
    expect_error("unknown_action", ["trivariate", "--grm", grm, "--pheno", pheno, "--out", "unknown_action"])
    expect_error(
        "unknown_option",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "unknown_option", "--nope"],
    )
    expect_error(
        "legacy_trigger_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_trigger_rejected", "--reml"],
    )
    expect_error(
        "legacy_bivariate_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_bivariate_rejected", "--reml-bivar", 1, 2],
    )
    expect_error(
        "legacy_detail_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_detail_rejected", "--reml-detail"],
    )
    expect_error(
        "legacy_bendv_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_bendv_rejected", "--reml-bendV"],
    )
    expect_error(
        "legacy_blup_snp_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "legacy_blup_snp_rejected", "--blup-snp", "x.txt"],
    )
    expect_error(
        "genotype_input_rejected",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "genotype_input_rejected", "--bfile", prefix],
    )
    expect_error(
        "algorithm_out_of_range",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "algorithm_out_of_range", "--algorithm", 3],
    )
    expect_error(
        "maxit_out_of_range",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "maxit_out_of_range", "--maxit", 10001],
    )
    expect_error(
        "maxit_nan",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "maxit_nan", "--maxit", "nan"],
    )
    expect_error(
        "dc_out_of_range", ["univariate", "--grm", grm, "--pheno", pheno, "--out", "dc_out_of_range", "--dc", 2]
    )
    expect_error(
        "dc_without_sex",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "dc_without_sex", "--dc", 1],
    )
    expect_error(
        "priors_var_with_fixed_var",
        [
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "priors_var_with_fixed_var",
            "--priors-var",
            0.5,
            0.5,
            "--fixed-var",
            1,
            1,
        ],
    )
    expect_error(
        "no_lrt_with_lrt",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "no_lrt_with_lrt", "--no-lrt", "--lrt", 1],
    )
    expect_error(
        "pred_rand_with_cvblup",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "pred_rand_with_cvblup", "--pred-rand", "--cvblup"],
    )
    expect_error("lrt_zero", ["univariate", "--grm", grm, "--pheno", pheno, "--out", "lrt_zero", "--lrt", 0])
    expect_error(
        "grm_cutoff_nan",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "grm_cutoff_nan", "--grm-cutoff", "nan"],
    )
    expect_error(
        "grm_cutoff_out_of_range",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "grm_cutoff_out_of_range", "--grm-cutoff", 2.5],
    )
    expect_error(
        "grm_adj_out_of_range",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "grm_adj_out_of_range", "--grm-adj", 1.5],
    )
    expect_error(
        "grm_adj_nan",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "grm_adj_nan", "--grm-adj", "nan"],
    )
    expect_error(
        "priors_nan",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "priors_nan", "--priors", "nan"],
    )
    expect_error(
        "priors_above_one",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "priors_above_one", "--priors", 1.5],
    )
    expect_error(
        "prevalence_zero",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "prevalence_zero", "--prevalence", 0],
    )
    expect_error(
        "prevalence_one",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "prevalence_one", "--prevalence", 1],
    )
    expect_error(
        "input_format_unknown",
        [
            "univariate",
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "input_format_unknown",
            "--input-format",
            "text",
        ],
    )
    expect_error(
        "inversion_out_of_range",
        ["univariate", "--grm", grm, "--pheno", pheno, "--out", "inversion_out_of_range", "--inversion", 6],
    )
    expect_error("mpheno_zero", ["univariate", "--grm", grm, "--pheno", pheno, "--out", "mpheno_zero", "--mpheno", 0])
    expect_error(
        "threads_zero", ["univariate", "--grm", grm, "--pheno", pheno, "--out", "threads_zero", "--threads", 0]
    )

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    def expect_runtime_error(name, arguments, diagnostic):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*reml, *arguments])
        assert code == 1, f"{name}: expected runtime error exit 1, got {code}"
        assert Path(f"{output}.log").exists(), f"{name}: runtime error did not create the log"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console

    expect_runtime_error(
        "runtime_missing_grm",
        ["univariate", "--grm", Path(work) / "missing", "--pheno", pheno, "--out", "runtime_missing_grm"],
        "cannot open the file",
    )

    # A device that cannot run is rejected before the REML output exists: the
    # failed run leaves the log and no .hsq. On a build with a usable CUDA
    # device the run succeeds and writes the .hsq.
    device_out = work / "runtime_device_cuda"
    code = run_next(
        gcta,
        work,
        "runtime_device_cuda",
        [*reml, "univariate", "--grm", grm, "--pheno", pheno, "--out", device_out, "--device", "cuda"],
    )
    if code != 0:
        assert code == 1, f"runtime error: expected exit 1, got {code}"
        assert Path(f"{device_out}.log").exists(), "the rejected device did not create the log"
        assert_compute_device_line(f"{device_out}.log", device=None)
        assert not Path(f"{device_out}.hsq").exists(), "the rejected device left a .hsq behind"

    disjoint = Path(work) / "input" / "disjoint.phen"
    disjoint.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\n" for index in range(64)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "runtime_disjoint_samples",
        ["univariate", "--grm", grm, "--pheno", disjoint, "--out", "runtime_disjoint_samples"],
        "no individual is in common among the input files.",
    )

    # The bivariate action shares the parse contract: help exits 0 without a
    # log, usage errors exit 2 without a log, runtime failures exit 1 with a
    # log and the legacy diagnostic.
    bivariate = ["bivariate"]

    help_code = run_next(gcta, work, "help_bivariate", [*reml, *bivariate, "--help"])
    assert help_code == 0, f"bivariate --help: expected exit 0, got {help_code}"
    assert not (work / "bivariate.log").exists(), "bivariate --help must not create a log"
    assert (work / "help_bivariate.console").read_text(encoding="utf-8"), "bivariate --help printed nothing"

    def expect_bivariate_error(name, arguments):
        output = Path(work) / name
        code = run_next(gcta, work, name, [*reml, *arguments])
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_bivariate_error("bivariate_missing_out", [*bivariate, "--grm", grm, "--pheno", pheno])
    expect_bivariate_error("bivariate_missing_pheno", [*bivariate, "--grm", grm, "--out", "bivariate_missing_pheno"])
    # Only the univariate command fits the null model; the legacy bivariate
    # run without a GRM crashed, so the bivariate input stays required.
    expect_bivariate_error("bivariate_missing_grm", [*bivariate, "--pheno", pheno, "--out", "bivariate_missing_grm"])
    expect_bivariate_error(
        "bivariate_single_trait", [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_single_trait", "2"]
    )
    expect_bivariate_error(
        "bivariate_same_traits", [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_same_traits", 2, 2]
    )
    expect_bivariate_error(
        "bivariate_zero_trait", [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_zero_trait", 0, 2]
    )
    # The raw legacy bivariate spelling shares the positional trait rules and
    # reports the parse-time diagnostics without opening a log.
    for name, traits, diagnostic in (
        ("legacy_bivariate_one_trait", ["2"], "bivariate takes two trait positions, or none for traits 1 and 2"),
        ("legacy_bivariate_same_traits", ["2", "2"], "the two bivariate trait positions must be different"),
        ("legacy_bivariate_zero_trait", ["0", "2"], "bivariate trait positions must be integers >= 1"),
        ("legacy_bivariate_negative_trait", ["-1", "2"], "bivariate trait positions must be integers >= 1"),
    ):
        output = Path(work) / name
        code = run_next(
            gcta,
            work,
            name,
            ["--grm", str(grm), "--pheno", str(pheno), "--reml-bivar", *traits, "--out", str(output)],
        )
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"
        assert not Path(f"{output}.hsq").exists(), f"{name}: usage error wrote an output file"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert diagnostic in console, console
    expect_bivariate_error(
        "bivariate_prevalence_nan",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_prevalence_nan", "--prevalence", "nan"],
    )
    expect_bivariate_error(
        "bivariate_prevalence_above_range",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_prevalence_above_range", "--prevalence", 1.5],
    )
    expect_bivariate_error(
        "bivariate_fixed_correlation_out_of_range",
        [
            *bivariate,
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "bivariate_fixed_correlation_out_of_range",
            "--fixed-correlation",
            1.5,
        ],
    )
    expect_bivariate_error(
        "bivariate_no_lrt_rejected",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_no_lrt_rejected", "--no-lrt"],
    )
    expect_bivariate_error(
        "bivariate_mpheno_rejected",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_mpheno_rejected", "--mpheno", 2],
    )
    expect_bivariate_error(
        "bivariate_legacy_trigger_rejected",
        [
            *bivariate,
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "bivariate_legacy_trigger_rejected",
            "--reml-bivar",
            1,
            2,
        ],
    )
    expect_bivariate_error(
        "bivariate_dc_without_sex",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_dc_without_sex", "--dc", 1],
    )
    expect_bivariate_error(
        "bivariate_pred_rand_with_cvblup",
        [
            *bivariate,
            "--grm",
            grm,
            "--pheno",
            pheno,
            "--out",
            "bivariate_pred_rand_with_cvblup",
            "--pred-rand",
            "--cvblup",
        ],
    )
    # The bivariate workflow has no cross-validation step; legacy disabled
    # the option with a warning and the pinned reference segfaulted on it.
    expect_bivariate_error(
        "bivariate_cvblup",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_cvblup", "--cvblup"],
    )
    expect_bivariate_error(
        "bivariate_unknown_option",
        [*bivariate, "--grm", grm, "--pheno", pheno, "--out", "bivariate_unknown_option", "--nope"],
    )

    disjoint_two = Path(work) / "input" / "disjoint_two.phen"
    disjoint_two.write_text(
        "".join(f"OTHER\tJ{index}\t{index / 7.0}\t{index / 11.0}\n" for index in range(64)),
        encoding="utf-8",
    )
    expect_runtime_error(
        "bivariate_runtime_disjoint_samples",
        [*bivariate, "--grm", grm, "--pheno", disjoint_two, "--out", "bivariate_runtime_disjoint_samples"],
        "no individuals are in common among the input files.",
    )
    # An artifact that cannot be created ends the run instead of leaving no
    # file behind: a directory sits at each artifact path.
    for name, arguments, artifact in (
        ("runtime_unwritable_blp", ["univariate", "--grm", grm, "--pheno", pheno, "--pred-rand"], ".indi.blp"),
        ("runtime_unwritable_cvblp", ["univariate", "--grm", grm, "--pheno", pheno, "--cvblup"], ".indi.cvblp"),
    ):
        Path(work).joinpath(f"{name}{artifact}").mkdir(parents=True, exist_ok=True)
        expect_runtime_error(name, [*arguments, "--out", name], "cannot open the file [")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI REML differential matrix")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "when omitted the legacy-side comparisons are skipped with an explicit notice",
    )
    args = parser.parse_args()
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work) / args.scenario
    work.mkdir(parents=True, exist_ok=True)

    checks = {
        "univariate": check_univariate,
        "bivariate": check_bivariate,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI REML scenario: {args.scenario}")


if __name__ == "__main__":
    main()
