#!/usr/bin/env python3

import argparse
import math
import os
import subprocess
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import synthetic_markers, write_plink
from synthetic import family_markers, write_family_phenotypes
from test_expression import ECOJO_LAMBDA, write_ecojo_fixture, write_expression
from test_fst import GROUPS
from test_fst import MARKERS as FST_MARKERS
from test_gsmr import make_fixture as make_gsmr_fixture
from test_ld_legacy import MARKERS as LD_MARKERS
from test_legacy_commands import make_basic_fixture, make_polymorphic_fixture, make_summary_fixture, write_eigen_files
from test_mtcojo import make_fixture as make_mtcojo_fixture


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


def check_he(gcta, work):
    work = Path(work) / "he"
    markers, chromosomes = family_markers(16, 20)
    prefix = work / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, _ = write_family_phenotypes(prefix, markers)
    grm = run_gcta(gcta, work / "grm", "grm", ["--bfile", prefix, "--make-grm"])

    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"univariate_{threads}",
            ["he", "--grm", grm, "--pheno", pheno, "--mpheno", 1],
            ["--HEreg", "--grm", grm, "--pheno", pheno, "--mpheno", 1],
            (".HEreg",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"bivar_default_{threads}",
            ["he", "bivar", "--grm", grm, "--pheno", pheno],
            ["--HEreg-bivar", "--grm", grm, "--pheno", pheno],
            (".HEreg",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"bivar_traits_{threads}",
            ["he", "bivar", 2, 1, "--grm", grm, "--pheno", pheno],
            ["--HEreg-bivar", 2, 1, "--grm", grm, "--pheno", pheno],
            (".HEreg",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"mlma_loco_{threads}",
            ["mlma", "loco", "--bfile", prefix, "--pheno", pheno],
            ["--mlma-loco", "--bfile", prefix, "--pheno", pheno],
            (".loco.mlma",),
            threads=threads,
        )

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


def check_gwas_adj_pc(gcta, work):
    work = Path(work) / "gwas_adj_pc"
    prefix, markers, meta, statistics = make_summary_fixture(work)
    pcs = write_eigen_files(work, 48)
    covariate = work / "covariate.ma"
    covariate.write_bytes(meta.read_bytes())
    file_list = work / "pcadjust.txt"
    file_list.write_text(f"{meta.resolve()}\n{covariate.resolve()}\n", encoding="utf-8")
    assert len(markers) == len(statistics)
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"threads_{threads}",
            ["gwas-adj-pc", pcs, file_list, "--bfile", prefix, "--gwas-adj-pc-wind", 10000],
            ["--pc-loading", pcs, "--gwas-adj-pc", file_list, "--bfile", prefix, "--gwas-adj-pc-wind", 10000],
            (".pcadj.cma",),
            threads=threads,
        )


def check_population(gcta, work):
    work = Path(work) / "population"
    prefix, markers = make_basic_fixture(work)
    ancestral = ["A" if index % 2 else "G" for index in range(len(markers))]
    ancestral_file = work / "input" / "ancestral.txt"
    ancestral_file.write_text(
        "".join(f"rs{index} {allele}\n" for index, allele in enumerate(ancestral)),
        encoding="utf-8",
    )
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"paa_{threads}",
            ["paa", ancestral_file, "--bfile", prefix],
            ["--paa", ancestral_file, "--bfile", prefix],
            (".paa",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"ibc_{threads}",
            ["ibc", "--bfile", prefix],
            ["--ibc", "--bfile", prefix],
            (".ibc",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"ibc_all_{threads}",
            ["ibc", "--bfile", prefix, "--ibc-all"],
            ["--ibc", "--bfile", prefix, "--ibc-all"],
            (".ibc",),
            threads=threads,
        )

    fst_prefix = work / "fst_input" / "populations"
    write_plink(fst_prefix, FST_MARKERS)
    subpopu = work / "subpopu.txt"
    subpopu.write_text(
        "".join(f"F1\tI{index}\t{group}\n" for index, group in enumerate(GROUPS)),
        encoding="utf-8",
    )
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"fst_{threads}",
            ["fst", "--bfile", fst_prefix, "--sub-popu", subpopu],
            ["--fst", "--bfile", fst_prefix, "--sub-popu", subpopu],
            (".fst",),
            threads=threads,
        )


def check_blup_snp(gcta, work):
    work = Path(work) / "blup_snp"
    prefix, markers = make_polymorphic_fixture(work)
    sample_count = len(markers[0])
    genetic_values = [(index - 3.5) / 3.0 + 0.2 * math.sin(index + 1) for index in range(sample_count)]
    blup_file = work / "input" / "individual.blup"
    blup_file.write_text(
        "".join(f"F1 I{index} {value:.17g} 0.1\n" for index, value in enumerate(genetic_values)),
        encoding="utf-8",
    )
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"threads_{threads}",
            ["blup-snp", blup_file, "--bfile", prefix],
            ["--blup-snp", blup_file, "--bfile", prefix],
            (".snp.blp",),
            threads=threads,
        )


def check_ld(gcta, work):
    work = Path(work) / "ld"
    prefix = work / "input" / "ld"
    write_plink(prefix, LD_MARKERS)
    target = work / "input" / "target.txt"
    target.write_text("rs1\n", encoding="utf-8")
    sets = []
    for set_index, group in enumerate(([0, 1], [2, 3])):
        filename = work / "input" / f"set{set_index}.txt"
        filename.write_text("".join(f"rs{index}\n" for index in group), encoding="utf-8")
        sets.append(filename)
    set_list = work / "input" / "sets.txt"
    set_list.write_text("".join(f"{filename}\n" for filename in sets), encoding="utf-8")

    cases = (
        ("blocks", ["blocks", target, "--bfile", prefix, "--ld-wind", 1000], [".rsq.ld", ".r.ld", ".snp.ld"]),
        ("prune", ["prune", 0.5, "--bfile", prefix, "--ld-wind", 1000], [".prune.in"]),
        ("score", ["score", "--bfile", prefix, "--ld-wind", 1000], [".score.ld"]),
        ("score_multi", ["score-multi", set_list, "--bfile", prefix, "--ld-wind", 1000], [".multi_score.ld"]),
    )
    for name, arguments, suffixes in cases:
        old_arguments = list(arguments)
        old_arguments[0] = {
            "blocks": "--ld",
            "prune": "--ld-pruning",
            "score": "--ld-score",
            "score-multi": "--ld-score-multi",
        }[arguments[0]]
        for threads in (1, 4):
            run_pair(
                gcta,
                work,
                f"{name}_{threads}",
                ["ld", *arguments],
                old_arguments,
                tuple(suffixes),
                threads=threads,
            )

    max_prefix = work / "max_input" / "ld"
    write_plink(max_prefix, synthetic_markers(40, 9))
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"max_rsq_{threads}",
            ["ld", "max-rsq", "--bfile", max_prefix, "--ld-wind", 1000],
            ["--ld-max-rsq", "--bfile", max_prefix, "--ld-wind", 1000],
            (".max_rsq.ld",),
            threads=threads,
        )

    region_markers, chromosomes = family_markers(16, 30)
    region_prefix = work / "region_input" / "family"
    write_plink(region_prefix, region_markers, chromosomes)
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"score_region_default_{threads}",
            ["ld", "score-region", "--bfile", region_prefix, "--ld-wind", 1000],
            ["--ld-score-region", "--bfile", region_prefix, "--ld-wind", 1000],
            (".score.ld",),
            threads=threads,
        )
        run_pair(
            gcta,
            work,
            f"score_region_size_{threads}",
            ["ld", "score-region", 10, "--bfile", region_prefix, "--ld-wind", 1000],
            ["--ld-score-region", 10, "--bfile", region_prefix, "--ld-wind", 1000],
            (".score.ld",),
            threads=threads,
        )


def check_mr(gcta, work):
    work = Path(work) / "mr"
    prefix, exposures, outcomes = make_gsmr_fixture(work / "gsmr")
    gsmr_options = [
        "--bfile",
        prefix,
        "--gsmr-direction",
        2,
        "--gsmr-snp-min",
        5,
        "--heidi-thresh",
        0,
        "--effect-plot",
    ]
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"gsmr_{threads}",
            ["gsmr", exposures, outcomes, *gsmr_options],
            ["--gsmr-file", exposures, outcomes, *gsmr_options],
            (".gsmr", ".eff_plot.gz"),
            threads=threads,
        )

    mtcojo_prefix, traits, bxy, reference, weights = make_mtcojo_fixture(work / "mtcojo")
    mtcojo_options = [
        "--bfile",
        mtcojo_prefix,
        "--mtcojo-bxy",
        bxy,
        "--ref-ld-chr",
        reference,
        "--w-ld-chr",
        weights,
    ]
    for threads in (1, 4):
        run_pair(
            gcta,
            work,
            f"mtcojo_{threads}",
            ["mtcojo", traits, *mtcojo_options],
            ["--mtcojo-file", traits, *mtcojo_options],
            (".mtcojo.cma",),
            threads=threads,
        )


def check_expression(gcta, work):
    work = Path(work) / "expression"
    expression, summary, correlation = write_ecojo_fixture(work / "ecojo")
    cases = (
        (
            "select",
            ["ecojo", "select", summary, "--efile", expression],
            ["--ecojo-slct", "--ecojo", summary, "--efile", expression],
            (".slct.ecojo",),
        ),
        (
            "blup",
            ["ecojo", "blup", summary, ECOJO_LAMBDA, "--efile", expression],
            ["--ecojo-blup", ECOJO_LAMBDA, "--ecojo", summary, "--efile", expression],
            (".blup.ecojo",),
        ),
        (
            "blup_correlation",
            ["ecojo", "blup", summary, ECOJO_LAMBDA, "--e-cor", correlation],
            ["--ecojo-blup", ECOJO_LAMBDA, "--ecojo", summary, "--e-cor", correlation],
            (".blup.ecojo",),
        ),
    )
    for name, new_arguments, old_arguments, suffixes in cases:
        for threads in (1, 4):
            run_pair(
                gcta,
                work,
                f"{name}_{threads}",
                new_arguments,
                old_arguments,
                suffixes,
                threads=threads,
            )

    erm_work = work / "erm"
    erm_expression = erm_work / "input" / "expression.txt"
    write_expression(erm_expression)
    for threads in (1, 4):
        run_pair(
            gcta,
            erm_work,
            f"default_{threads}",
            ["erm", erm_expression],
            ["--make-erm", "--efile", erm_expression],
            (".E.grm.bin", ".E.grm.N.bin", ".E.grm.id"),
            threads=threads,
        )
        run_pair(
            gcta,
            erm_work,
            f"algorithm_{threads}",
            ["erm", "alg", 2, erm_expression],
            ["--make-erm-alg", 2, "--efile", erm_expression],
            (".E.grm.bin", ".E.grm.N.bin", ".E.grm.id"),
            threads=threads,
        )
        run_pair(
            gcta,
            erm_work,
            f"gzip_{threads}",
            ["erm", "gz", erm_expression],
            ["--make-erm-gz", "--efile", erm_expression],
            (".E.grm.gz", ".E.grm.id"),
            threads=threads,
        )


def check_simulation(gcta, work):
    work = Path(work) / "simulation"
    markers, chromosomes = family_markers(48, 20)
    prefix = work / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    qtl = work / "qtl.txt"
    qtl.write_text("rs1 0.2\nrs2 -0.1\n", encoding="utf-8")

    qt_common = [
        "--bfile",
        prefix,
        "--simu-rep",
        2,
        "--simu-hsq",
        0.5,
        "--simu-causal-loci",
        qtl,
        "--simu-seed",
        12345,
    ]
    cc_common = [
        "--bfile",
        prefix,
        "--simu-k",
        0.5,
        "--simu-hsq",
        0.5,
        "--simu-causal-loci",
        qtl,
        "--simu-seed",
        12345,
    ]
    for threads in (1, 4):
        for name, new_arguments, old_arguments in (
            ("qt", ["simu", "qt", *qt_common], ["--simu-qt", *qt_common]),
            ("cc", ["simu", "cc", 20, 20, *cc_common], ["--simu-cc", 20, 20, *cc_common]),
        ):
            new_output, old_output = run_pair(
                gcta,
                work,
                f"{name}_{threads}",
                new_arguments,
                old_arguments,
                (".par", ".phen"),
                threads=threads,
            )
            # Both seeded runs must reproduce the simulated values byte for byte.
            repeat_output = run_gcta(
                gcta,
                work,
                f"{name}_{threads}_repeat",
                new_arguments,
                threads=threads,
            )
            for suffix in (".par", ".phen"):
                assert Path(f"{new_output}{suffix}").read_bytes() == Path(f"{repeat_output}{suffix}").read_bytes()
            new_rows = read_table(Path(f"{new_output}.phen"))
            old_rows = read_table(Path(f"{old_output}.phen"))
            assert len(new_rows) == len(old_rows)
            assert [row[:2] for row in new_rows] == [row[:2] for row in old_rows]
            assert all(len(row) == len(reference) for row, reference in zip(new_rows, old_rows, strict=True))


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


LD_USAGE = (
    "Usage: gcta64 ld blocks <snplist> [options] | ld prune <rsq> [options] | "
    "ld score [options] | ld score-multi <set-list> [options] | "
    "ld score-region [size] [options] | ld max-rsq [options]"
)
LD_REQUIRED = (
    "ld requires a subcommand: blocks <snplist>, prune <rsq>, score, "
    "score-multi <set-list>, score-region [size] or max-rsq"
)
ERM_USAGE = (
    "Usage: gcta64 erm <expression-file> [options] | "
    "erm gz <expression-file> [options] | "
    "erm alg <1|2|3> <expression-file> [options]"
)


def check_errors(gcta, work):
    cases = (
        (
            "greml_bivar_missing",
            ["greml", "bivar", 1],
            "greml bivar requires two traits",
            "Usage: gcta64 greml [options] | greml bivar [trait1 trait2] [options]",
        ),
        (
            "mlma_loco_positional",
            ["mlma", "loco", "stray"],
            "mlma loco does not take positional arguments",
            "Usage: gcta64 mlma [options] | mlma loco [options]",
        ),
        (
            "he_unknown",
            ["he", "explode"],
            "unknown he subcommand 'explode'",
            "Usage: gcta64 he [options] | he bivar [trait1 trait2] [options]",
        ),
        (
            "he_bivar_missing",
            ["he", "bivar", 1],
            "he bivar requires two traits",
            "Usage: gcta64 he [options] | he bivar [trait1 trait2] [options]",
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
        (
            "gwas_adj_pc_missing",
            ["gwas-adj-pc", "pcs"],
            "gwas-adj-pc requires a PC file and a summary list file",
            "Usage: gcta64 gwas-adj-pc <pc-file> <list-file> [options]",
        ),
        (
            "fst_positional",
            ["fst", "stray"],
            "fst does not take positional arguments",
            "Usage: gcta64 fst [options]",
        ),
        (
            "paa_missing",
            ["paa"],
            "paa requires an ancestral allele file",
            "Usage: gcta64 paa <ancestral-file> [options]",
        ),
        (
            "ibc_positional",
            ["ibc", "stray"],
            "ibc does not take positional arguments",
            "Usage: gcta64 ibc [options]",
        ),
        (
            "blup_snp_missing",
            ["blup-snp"],
            "blup-snp requires an individual BLUP file",
            "Usage: gcta64 blup-snp <indi-blup-file> [options]",
        ),
        ("ld_missing", ["ld"], LD_REQUIRED, LD_USAGE),
        ("ld_unknown", ["ld", "explode"], "unknown ld subcommand 'explode'", LD_USAGE),
        ("ld_prune_missing", ["ld", "prune"], "ld prune requires a pruning r2 threshold", LD_USAGE),
        (
            "gsmr_missing",
            ["gsmr"],
            "gsmr requires an exposure list and an outcome list",
            "Usage: gcta64 gsmr <exposure-list> <outcome-list> [options]",
        ),
        (
            "mtcojo_missing",
            ["mtcojo"],
            "mtcojo requires a trait list file",
            "Usage: gcta64 mtcojo <trait-list> [options]",
        ),
        (
            "ecojo_missing",
            ["ecojo"],
            "ecojo requires a subcommand: select <ma> or blup <ma> <lambda>",
            "Usage: gcta64 ecojo select <ma> [options] | ecojo blup <ma> <lambda> [options]",
        ),
        (
            "ecojo_blup_missing",
            ["ecojo", "blup", "summary.ma"],
            "ecojo blup requires a summary file and a lambda",
            "Usage: gcta64 ecojo select <ma> [options] | ecojo blup <ma> <lambda> [options]",
        ),
        (
            "erm_missing",
            ["erm"],
            "erm requires an expression file",
            ERM_USAGE,
        ),
        (
            "simu_missing",
            ["simu"],
            "simu requires a subcommand: qt or cc <cases> <controls>",
            "Usage: gcta64 simu qt [options] | simu cc <cases> <controls> [options]",
        ),
        (
            "simu_cc_missing",
            ["simu", "cc", 20],
            "simu cc requires the number of cases and controls",
            "Usage: gcta64 simu qt [options] | simu cc <cases> <controls> [options]",
        ),
    )
    for name, arguments, message, usage in cases:
        expect_subcommand_error(gcta, Path(work) / name, name, arguments, message, usage)


def main():
    parser = argparse.ArgumentParser(description="GCTA subcommand family frontend tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", default="families", choices=("families",))
    args = parser.parse_args()
    work = Path(args.work).resolve()

    check_he(args.gcta, work)
    check_pca(args.gcta, work)
    check_pc_loading(args.gcta, work)
    check_project_loading(args.gcta, work)
    check_gwas_adj_pc(args.gcta, work)
    check_population(args.gcta, work)
    check_blup_snp(args.gcta, work)
    check_ld(args.gcta, work)
    check_mr(args.gcta, work)
    check_expression(args.gcta, work)
    check_simulation(args.gcta, work)
    check_errors(args.gcta, work)
    print("Passed subcommand family regression scenarios")


if __name__ == "__main__":
    main()
