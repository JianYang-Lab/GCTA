#!/usr/bin/env python3

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes
from test_legacy_commands import make_basic_fixture, make_polymorphic_fixture, write_eigen_files


def compare_artifacts(new_output, old_output, suffixes):
    for suffix in suffixes:
        new_path = Path(f"{new_output}{suffix}")
        old_path = Path(f"{old_output}{suffix}")
        assert new_path.exists(), f"Subcommand did not create {new_path}"
        assert old_path.exists(), f"Legacy flags did not create {old_path}"
        assert new_path.read_bytes() == old_path.read_bytes(), (
            f"Artifact mismatch for {suffix}: {new_path} != {old_path}"
        )


def run_pair(gcta, work, label, new_arguments, old_arguments, suffixes, threads=1):
    new_output = run_gcta(gcta, Path(work) / "new" / label, label, new_arguments, threads=threads)
    old_output = run_gcta(gcta, Path(work) / "old" / label, label, old_arguments, threads=threads)
    compare_artifacts(new_output, old_output, suffixes)
    return new_output, old_output


def check_greml_bivar(gcta, work):
    work = Path(work) / "greml_bivar"
    bivar_markers, bivar_chromosomes = family_markers()
    bivar_prefix = work / "bivar_input" / "family"
    write_plink(bivar_prefix, bivar_markers, bivar_chromosomes)
    bivar_pheno, _ = write_family_phenotypes(bivar_prefix, bivar_markers)
    bivar_grm = run_gcta(gcta, work / "bivar_grm", "grm", ["--bfile", bivar_prefix, "--make-grm"])
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"greml_bivar_{threads}",
            ["greml", "bivar", "--grm", bivar_grm, "--pheno", bivar_pheno, "--reml-maxit", 100, "--reml-no-lrt"],
            ["--reml-bivar", "--grm", bivar_grm, "--pheno", bivar_pheno, "--reml-maxit", 100, "--reml-no-lrt"],
            (".hsq",),
            threads=threads,
        )


def check_pca(gcta, work):
    work = Path(work) / "pca"
    prefix, markers = make_basic_fixture(work)
    grm = run_gcta(gcta, work / "grm", "grm", ["--bfile", prefix, "--make-grm"])
    assert len(markers) > 2
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"default_{threads}",
            ["pca", "--grm", grm],
            ["--pca", "--grm", grm],
            (".eigenval", ".eigenvec"),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"count_{threads}",
            ["pca", 2, "--grm", grm],
            ["--pca", 2, "--grm", grm],
            (".eigenval", ".eigenvec"),
            threads=threads,
        )


def check_pc_loading(gcta, work):
    work = Path(work) / "pc_loading"
    prefix, markers = make_polymorphic_fixture(work)
    pcs = write_eigen_files(work, len(markers[0]))
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"threads_{threads}",
            ["pc-loading", pcs, "--bfile", prefix],
            ["--pc-loading", pcs, "--bfile", prefix],
            (".pcl",),
            threads=threads,
        )


def check_project_loading(gcta, work):
    work = Path(work) / "project_loading"
    prefix, markers = make_polymorphic_fixture(work)
    mus = []
    for marker in markers:
        observed = [value for value in marker if value is not None]
        mus.append(sum(observed) / len(observed))
    loadings = [(0.03 * (index + 1), -0.02 + 0.005 * index) for index in range(len(markers))]
    weights = work / "weights.pcl"
    weights.write_text(
        "SNP\tA1\tA2\tmu\tpc1_loading\tpc2_loading\n"
        + "".join(
            f"rs{index}\tA\tG\t{mus[index]:.17g}\t{loadings[index][0]:.17g}\t{loadings[index][1]:.17g}\n"
            for index in range(len(markers))
        )
        + "rsMissing\tA\tG\t1\t0.1\t0.1\n",
        encoding="utf-8",
    )
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"threads_{threads}",
            ["project-loading", weights.with_suffix(""), 2, "--bfile", prefix],
            ["--project-loading", weights.with_suffix(""), 2, "--bfile", prefix],
            (".proj.eigenvec", ".proj.missnp"),
            threads=threads,
        )


def expect_subcommand_error(gcta, work, name, arguments, message, usage):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    assert result.returncode == 1, f"{name} exited with {result.returncode}, expected 1:\n{result.stdout}"
    assert f"Error: {message}" in result.stdout, f"Missing diagnostic {message!r} for {name}:\n{result.stdout}"
    assert usage in result.stdout, f"Missing usage line {usage!r} for {name}:\n{result.stdout}"


def check_errors(gcta, work):
    greml_usage = "Usage: gcta64 greml [options] | greml bivar [trait1 trait2] [options]"
    cases = (
        (
            "greml_bivar_missing",
            ["greml", "bivar", 1],
            "greml bivar requires two traits",
            greml_usage,
        ),
        (
            "pca_extra",
            ["pca", 10, 20],
            "pca accepts only one number of principal components",
            "Usage: gcta64 pca [pc-count] [options]",
        ),
        (
            "pc_loading_missing",
            ["pc-loading"],
            "pc-loading requires a PC file",
            "Usage: gcta64 pc-loading <pc-file> [options]",
        ),
        (
            "project_loading_missing",
            ["project-loading", "weights"],
            "project-loading requires a PC file and a PC count",
            "Usage: gcta64 project-loading <pc-file> <pc-count> [options]",
        ),
    )
    for name, arguments, message, usage in cases:
        expect_subcommand_error(gcta, Path(work) / name, name, arguments, message, usage)


def main():
    parser = argparse.ArgumentParser(description="GCTA legacy subcommand family frontend tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", default="families", choices=("families",))
    args = parser.parse_args()
    work = Path(args.work).resolve()

    check_greml_bivar(args.gcta, work)
    check_pca(args.gcta, work)
    check_pc_loading(args.gcta, work)
    check_project_loading(args.gcta, work)
    check_errors(args.gcta, work)
    print("Passed subcommand family regression scenarios")


if __name__ == "__main__":
    main()
