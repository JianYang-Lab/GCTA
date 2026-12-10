"""Shared genotype/summary fixtures kept from the retired legacy suites.

The legacy differential scripts were deleted with the raw interface; the
typed tests still need their independent fixture generators, so they live
here.
"""

import math
import random
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink

LD_MARKERS = [
    [0, 0, 0, 0, 1, 1, 2, 2],
    [0, 0, 0, 0, 1, 1, 2, 2],
    [2, 2, 2, 2, 1, 1, 0, 0],
    [0, 1, 0, 1, 0, 1, 0, 1],
]


def make_basic_fixture(work, sample_count=8, marker_count=12):
    markers = synthetic_markers(sample_count, marker_count)
    markers[1][0] = None
    prefix = Path(work) / "input" / "synthetic"
    write_plink(prefix, markers)
    return prefix, markers


def make_polymorphic_fixture(work):
    rng = random.Random(4401)
    sample_count = 8
    markers = []
    for _ in range(10):
        while True:
            marker = [rng.randrange(3) for _ in range(sample_count)]
            if len(set(marker)) == 3:
                break
        markers.append(marker)
    markers[1][0] = None
    prefix = Path(work) / "input" / "polymorphic"
    write_plink(prefix, markers)
    return prefix, markers


def normal_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def make_summary_fixture(work):
    rng = random.Random(8128)
    sample_count = 48
    marker_count = 12
    markers = []
    for _ in range(marker_count):
        while True:
            marker = [rng.randrange(3) for _ in range(sample_count)]
            if len(set(marker)) == 3:
                break
        markers.append(marker)
    phenotypes = [
        1.3 * (markers[1][sample] - 1.0) - 0.9 * (markers[4][sample] - 1.0) + rng.gauss(0.0, 0.3)
        for sample in range(sample_count)
    ]
    statistics = []
    for marker in markers:
        marker_mean = sum(marker) / sample_count
        phenotype_mean = sum(phenotypes) / sample_count
        variance = sum((value - marker_mean) ** 2 for value in marker)
        beta = (
            sum(
                (marker[sample] - marker_mean) * (phenotypes[sample] - phenotype_mean) for sample in range(sample_count)
            )
            / variance
        )
        residuals = [
            phenotypes[sample] - phenotype_mean - beta * (marker[sample] - marker_mean)
            for sample in range(sample_count)
        ]
        se = math.sqrt(sum(value * value for value in residuals) / (sample_count - 2) / variance)
        z_value = beta / se
        statistics.append(
            {
                "beta": beta,
                "se": se,
                "p": normal_pvalue(z_value),
                "freq": marker_mean / 2.0,
                "chisq": z_value * z_value,
            }
        )
    meta = Path(work) / "input.ma"
    meta.parent.mkdir(parents=True, exist_ok=True)
    meta.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(
            f"rs{index} A G {stat['freq']:.17g} {stat['beta']:.17g} {stat['se']:.17g} {stat['p']:.17g} {sample_count}\n"
            for index, stat in enumerate(statistics)
        ),
        encoding="utf-8",
    )
    prefix = Path(work) / "input" / "summary"
    write_plink(prefix, markers)
    return prefix, markers, meta, statistics


def write_snp_sets(work):
    sets = Path(work) / "sets.txt"
    sets.write_text(
        "SET1 rs1 rs2 rs2 rs3 rsMissing END\nSET2 rs4 rs5 END\nSINGLE rs9 END\nEMPTY rsMissing END\n",
        encoding="utf-8",
    )
    return sets


def write_eigen_files(work, sample_count):
    prefix = Path(work) / "pcs"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.with_suffix(".eigenval").write_text("2\n1\n", encoding="utf-8")
    prefix.with_suffix(".eigenvec").write_text(
        "".join(
            f"F1 I{index} {math.cos(index + 1):.17g} {math.sin(index + 1):.17g}\n" for index in range(sample_count)
        ),
        encoding="utf-8",
    )
    return prefix


def expected_paa(markers, ancestral):
    sample_count = len(markers[0])
    expected = []
    for sample in range(sample_count):
        counts = [0.0] * 6
        nomiss = 0
        for marker, ancestor in zip(markers, ancestral, strict=False):
            observed = [value for value in marker if value is not None]
            mu = sum(observed) / len(observed)
            value = marker[sample]
            if value is None or ancestor == ".":
                continue
            nomiss += 1
            if value == 0:
                if ancestor == "A":
                    category = 2 if mu > 1.0 else 3
                else:
                    category = 0 if mu > 1.0 else 1
            elif value == 2:
                if ancestor == "A":
                    category = 1 if mu > 1.0 else 0
                else:
                    category = 3 if mu > 1.0 else 2
            else:
                if ancestor == "A":
                    category = 5 if mu > 1.0 else 4
                else:
                    category = 4 if mu > 1.0 else 5
            counts[category] += 1.0
        expected.append([float(nomiss)] + [value / nomiss for value in counts])
    return expected


PC_ADJUST_MISSING_FREQUENCY_ERROR = (
    "there are too many SNPs without allele frequencies. Please check the GWAS summary data."
)

PC_ADJUST_FREQUENCY_ERROR = (
    "there are too many SNPs that have large difference in allele frequency. Please check the GWAS summary data."
)


def run_pc_adjust(
    gcta,
    work,
    name,
    prefix,
    pcs,
    target,
    covariate,
    threads=1,
    wind=10000,
    target_extra=None,
    additional_covariates=(),
):
    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    file_list = case / "pcadjust.txt"
    target_line = str(target.resolve())
    if target_extra is not None:
        target_line += f" {target_extra}"
    lines = [target_line, str(covariate.resolve())]
    lines.extend(str(summary.resolve()) for summary in additional_covariates)
    file_list.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return run_gcta(
        gcta,
        case,
        "pcadj",
        ["gwas-adj-pc", pcs, file_list, "--bfile", prefix, "--window-kb", wind],
        threads=threads,
        thread_flag="--threads",
    )


def run_pc_adjust_error(
    gcta,
    work,
    name,
    prefix,
    pcs,
    target,
    covariate=None,
    threads=1,
    wind=10000,
    additional_covariates=(),
):
    import os
    import subprocess

    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    file_list = case / "pcadjust.txt"
    summaries = [target]
    if covariate is not None:
        summaries.append(covariate)
    summaries.extend(additional_covariates)
    file_list.write_text("".join(f"{summary.resolve()}\n" for summary in summaries), encoding="utf-8")
    output = (case / "pcadj").resolve()
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    command = [
        str(Path(gcta).resolve()),
        "gwas-adj-pc",
        str(pcs.resolve()),
        str(file_list.resolve()),
        "--bfile",
        str(prefix.resolve()),
        "--window-kb",
        str(wind),
        "--out",
        str(output),
        "--threads",
        str(threads),
    ]
    result = subprocess.run(
        command,
        cwd=case,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (case / "pcadj.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode != 0, "Invalid PC-adjust input unexpectedly succeeded"
    return output, result.stdout
