#!/usr/bin/env python3

"""PC loading/projection edge cases on the typed `pc load`/`pc project`.

The workflow suite covers the standard loadings and projections.  These
scenarios cover ref-allele flips in the loading calculation, swapped A1/A2
alleles in a projection weight file and requesting more PCs than the loading
file provides. The retired raw spellings run on the pinned legacy reference
binary when one is configured via --reference or GCTA_LEGACY_REFERENCE and
their artifacts must match the typed run byte for byte, skipped with a notice
otherwise.
"""

import argparse
import math
import os
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

SCENARIOS = ("pc_loading_ref_allele", "project_allele_swap", "project_too_many")

_REFERENCE = None
MARKERS = [
    [0, 1, 2, 0, 1, 2, 1, 0],
    [2, 1, 0, 2, 1, 0, 2, 1],
    [0, 0, 1, 2, 2, 1, 0, 2],
    [2, 0, 1, 2, 0, 1, 2, 0],
]
SAMPLE_COUNT = len(MARKERS[0])


def make_fixture(work):
    work = Path(work)
    prefix = work / "input" / "data"
    write_plink(prefix, MARKERS)
    pcs = work / "pcs"
    pcs.with_suffix(".eigenval").write_text("2\n1\n", encoding="utf-8")
    pcs.with_suffix(".eigenvec").write_text(
        "".join(
            f"F1 I{index} {math.cos(index + 1):.17g} {math.sin(index + 1):.17g}\n" for index in range(SAMPLE_COUNT)
        ),
        encoding="utf-8",
    )
    return prefix, pcs


def write_weights(path, loadings, swapped):
    mus = []
    for marker in MARKERS:
        observed = [value for value in marker if value is not None]
        mus.append(sum(observed) / len(observed))
    lines = ["SNP\tA1\tA2\tmu\tpc1_loading\tpc2_loading"]
    for index, (first, second) in enumerate(loadings):
        allele1, allele2 = ("G", "A") if swapped else ("A", "G")
        lines.append(f"rs{index}\t{allele1}\t{allele2}\t{mus[index]:.17g}\t{first:.17g}\t{second:.17g}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return mus


def scenario_pc_loading_ref_allele(gcta, work):
    work = Path(work)
    prefix, pcs = make_fixture(work)
    reference = work / "reference.txt"
    reference.write_text("rs0 G\nrs1 G\nrs2 G\nrs3 G\n", encoding="utf-8")
    if _REFERENCE:
        run_gcta(
            _REFERENCE,
            work,
            "loading_legacy",
            ["--bfile", prefix, "--pc-loading", pcs, "--update-ref-allele", reference],
        )
    output = run_gcta(
        gcta,
        work,
        "loading",
        ["pc", "load", pcs, "--bfile", prefix, "--update-ref-allele", reference],
        thread_flag="--threads",
    )
    if _REFERENCE:
        assert Path(f"{work / 'loading_legacy'}.pcl").read_bytes() == Path(f"{output}.pcl").read_bytes(), (
            "PC loading artifact mismatch against the pinned reference"
        )
    rows = read_table(f"{output}.pcl")
    assert rows[0] == ["SNP", "A1", "A2", "mu", "pc1_loading", "pc2_loading"]
    eigenvectors = [(math.cos(index + 1), math.sin(index + 1)) for index in range(SAMPLE_COUNT)]
    eigenvalues = (2.0, 1.0)
    for marker, row in zip(MARKERS, rows[1:], strict=False):
        mu = float(row[3])
        standardized = [0.0 if value is None else (2.0 - value - mu) for value in marker]
        scale = 1.0 / math.sqrt(mu * (1.0 - 0.5 * mu))
        for pc in range(2):
            expected = (
                sum(eigenvectors[sample][pc] * standardized[sample] * scale for sample in range(SAMPLE_COUNT))
                / eigenvalues[pc]
                / len(MARKERS)
            )
            assert math.isclose(float(row[4 + pc]), expected, rel_tol=2e-6, abs_tol=2e-6)


def scenario_project_allele_swap(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    loadings = [(0.03 * (index + 1), -0.02 + 0.005 * index) for index in range(len(MARKERS))]
    weights = work / "weights"
    mus = write_weights(weights.with_suffix(".pcl"), loadings, swapped=False)
    swapped = work / "weights_swapped"
    write_weights(swapped.with_suffix(".pcl"), loadings, swapped=True)
    outputs = {}
    for name, weight_prefix in (("plain", weights), ("swapped", swapped)):
        if _REFERENCE:
            run_gcta(
                _REFERENCE,
                work,
                f"{name}_legacy",
                ["--bfile", prefix, "--project-loading", weight_prefix, "2"],
            )
        output = run_gcta(
            gcta,
            work,
            name,
            ["pc", "project", weight_prefix, "2", "--bfile", prefix],
            thread_flag="--threads",
        )
        if _REFERENCE:
            assert (
                Path(f"{work / f'{name}_legacy'}.proj.eigenvec").read_bytes()
                == Path(f"{output}.proj.eigenvec").read_bytes()
            ), f"PC projection artifact mismatch against the pinned reference for {name}"
        assert not Path(f"{output}.proj.missnp").exists(), f"{name} unexpectedly reported missing SNPs"
        rows = read_table(f"{output}.proj.eigenvec")
        assert len(rows) == SAMPLE_COUNT
        outputs[name] = rows
        for sample, row in enumerate(rows):
            assert row[:2] == ["F1", f"I{sample}"]
            for pc in range(2):
                expected = 0.0
                for marker, mu, loading in zip(MARKERS, mus, loadings, strict=False):
                    value = marker[sample]
                    if value is not None:
                        dosage = 2.0 - value if name == "swapped" else value
                        expected += (dosage - mu) / math.sqrt(mu * (1.0 - 0.5 * mu)) * loading[pc]
                assert math.isclose(float(row[2 + pc]), expected, rel_tol=2e-6, abs_tol=2e-6)
    assert outputs["plain"] != outputs["swapped"]


def scenario_project_too_many(gcta, work):
    work = Path(work)
    prefix, _ = make_fixture(work)
    loadings = [(0.03 * (index + 1), -0.02 + 0.005 * index) for index in range(len(MARKERS))]
    weights = work / "weights"
    write_weights(weights.with_suffix(".pcl"), loadings, swapped=False)
    expect_error(
        gcta,
        work,
        "too_many",
        ["pc", "project", weights, "3", "--bfile", prefix, "--out", work / "too_many"],
    )
    console = (work / "too_many.console").read_text(encoding="utf-8")
    assert "only 2 vectors of PC loadings available, thus not able to project onto 3 PCs." in console
    assert (work / "too_many.proj.eigenvec").stat().st_size == 0


def main():
    parser = argparse.ArgumentParser(description="GCTA PC loading/projection matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary carrying the retired raw spellings; "
        "enables the legacy-side artifact comparison, skipped with a notice otherwise",
    )
    args = parser.parse_args()
    global _REFERENCE
    _REFERENCE = args.reference
    work = Path(args.work).resolve()
    {
        "pc_loading_ref_allele": scenario_pc_loading_ref_allele,
        "project_allele_swap": scenario_project_allele_swap,
        "project_too_many": scenario_project_too_many,
    }[args.scenario](args.gcta, work)
    print(f"Passed PCA matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
