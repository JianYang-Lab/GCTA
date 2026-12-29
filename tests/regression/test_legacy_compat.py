#!/usr/bin/env python3

"""End-to-end regression tests for the legacy raw `--flag` CLI compatibility layer.

Verifies that representative legacy commands across GCTA's command families run
through the current binary without error and produce artifacts byte-identical to
the equivalent typed subcommands (and, where applicable, that default `--out`
works and invalid legacy invocations exit 2 without opening a log).
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta
from plink import synthetic_markers, write_plink

SCENARIOS = ("compat",)


def invoke_raw(gcta, work, name, arguments):
    work.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    environment["VECLIB_MAXIMUM_THREADS"] = "1"
    result = subprocess.run(
        [str(Path(gcta).resolve()), *map(str, arguments)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=120,
        check=False,
    )
    (work / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result


def assert_pair_identical(gcta, work, name, legacy_args, typed_args, suffixes, typed_suffixes=None):
    legacy_out = run_gcta(gcta, work, f"{name}_legacy", legacy_args, threads=1, thread_flag="--thread-num")
    typed_out = run_gcta(gcta, work, f"{name}_typed", typed_args, threads=1, thread_flag="--threads")
    for suffix, typed_suffix in zip(suffixes, typed_suffixes or suffixes, strict=True):
        left = Path(f"{legacy_out}{suffix}").read_bytes()
        right = Path(f"{typed_out}{typed_suffix}").read_bytes()
        assert left == right, f"{name}: mismatch on {suffix} ({legacy_out} vs {typed_out})"
    return legacy_out


def write_summary(work, bim_path, max_snps=5, step=50):
    ma = work / "input" / "summary.ma"
    lines = ["SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n"]
    rows = bim_path.read_text(encoding="utf-8").splitlines()[::step][:max_snps]
    for idx, line in enumerate(rows):
        parts = line.split()
        snp, a1, a2 = parts[1], parts[4], parts[5]
        beta = 0.15 if idx == 0 else 0.01 * ((idx % 3) - 1)
        pval = 1e-9 if idx == 0 else 0.25
        lines.append(f"{snp}\t{a1}\t{a2}\t0.3\t{beta:.4f}\t0.02\t{pval:.4g}\t500\n")
    ma.write_text("".join(lines), encoding="utf-8")
    return ma


def write_gene_list(work, bim_path, max_snps=5, step=50):
    genes = work / "input" / "genes.txt"
    rows = bim_path.read_text(encoding="utf-8").splitlines()[::step][:max_snps]
    first = rows[0].split()
    last = rows[-1].split()
    genes.write_text(f"{first[0]}\t{first[3]}\t{last[3]}\tGENE1\n", encoding="utf-8")
    return genes


def write_causal(work, bim_path):
    causal = work / "input" / "causal.txt"
    first = bim_path.read_text(encoding="utf-8").splitlines()[0].split()
    causal.write_text(f"{first[1]}\t0.5\n", encoding="utf-8")
    return causal


def write_acat_inputs(work):
    gene_list = work / "input" / "acat_genes.txt"
    snp_list = work / "input" / "acat_snps.txt"
    gene_list.write_text("1\t1000\t5000\tGENE1\n", encoding="utf-8")
    snp_list.write_text(
        "CHR\tSNP\tPOS\tA1\tA2\tN\tAF1\tT\tSE_T\tP_noSPA\tBETA\tSE\tP\n"
        "1\trs1\t2000\tA\tG\t1000\t0.005\t1.0\t0.5\t0.04\t0.1\t0.05\t0.04\n"
        "1\trs2\t3000\tA\tG\t1000\t0.008\t1.2\t0.5\t0.02\t0.1\t0.05\t0.02\n",
        encoding="utf-8",
    )
    return gene_list, snp_list


def write_groups(work, fam_path):
    groups = work / "input" / "groups.txt"
    lines = []
    for idx, line in enumerate(fam_path.read_text(encoding="utf-8").splitlines()):
        parts = line.split()
        label = "POP1" if idx % 2 == 0 else "POP2"
        lines.append(f"{parts[0]}\t{parts[1]}\t{label}\n")
    groups.write_text("".join(lines), encoding="utf-8")
    return groups


def main():
    parser = argparse.ArgumentParser(description="Legacy CLI compatibility regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()

    work = Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    # Use the bundled 1000-sample `test` PLINK dataset for analyses requiring
    # >= 10 individuals (REML, HE, fastGWA) and synthetic markers for fast
    # synthetic tests.
    real_bfile = Path(args.data).resolve() / "gcta_legacy" / "test"
    real_pheno = Path(args.data).resolve() / "gcta_legacy" / "test.phen"
    # Remove unused local pheno helper call; real_pheno covers REML/HE/fastGWA.
    bfile = work / "input" / "synthetic"
    write_plink(bfile, synthetic_markers())
    # Build summary stats and gene list from the first 5 markers of the real
    # 64-sample subset so COJO joint has well-conditioned LD without collinearity.
    ma = write_summary(work, Path(f"{real_bfile}.bim"), max_snps=5)
    genes = write_gene_list(work, Path(f"{real_bfile}.bim"), max_snps=5)
    causal = write_causal(work, Path(f"{bfile}.bim"))
    groups = write_groups(work, Path(f"{bfile}.fam"))
    acat_genes, acat_snps = write_acat_inputs(work)

    # 1. GRM build (dense + gz + sparse-cutoff) and GRM operations (PCA, prune-big-k)
    grm = assert_pair_identical(
        args.gcta,
        work,
        "grm_build",
        ["--bfile", bfile, "--make-grm", "--noblas"],
        ["grm", "build", "--bfile", bfile, "--part", 1, 1],
        (".grm.bin", ".grm.N.bin", ".grm.id"),
        typed_suffixes=(".part_1_1.grm.bin", ".part_1_1.grm.N.bin", ".part_1_1.grm.id"),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "grm_gz",
        ["--bfile", bfile, "--make-grm-gz"],
        ["grm", "build", "--bfile", bfile, "--output-format", "gz"],
        (".grm.gz", ".grm.id"),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "grm_sparse",
        ["--bfile", bfile, "--make-grm", "--sparse-cutoff", "0.05"],
        ["grm", "build", "--bfile", bfile, "--sparse-cutoff", "0.05"],
        (".grm.sp", ".grm.id"),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "grm_pca",
        ["--grm", grm, "--pca", "3"],
        ["grm", "pca", "3", "--grm", grm],
        (".eigenval", ".eigenvec"),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "grm_bigk_sparse",
        ["--grm", grm, "--make-bK-sparse", "0.05"],
        ["grm", "prune-big-k", "--grm", grm, "--threshold", "0.05", "--sparse"],
        (".grm.sp", ".grm.id"),
    )

    # 2. REML (univariate null model + with GRM + no-op --reml-bendV) and HE regression
    keep64 = work / "input" / "keep64.txt"
    with Path(f"{real_bfile}.fam").open(encoding="utf-8") as stream:
        ids = [next(stream).split()[:2] for _ in range(64)]
    keep64.write_text("".join(f"{fid}\t{iid}\n" for fid, iid in ids), encoding="utf-8")
    real_grm = run_gcta(
        args.gcta,
        work,
        "real_grm",
        ["--bfile", real_bfile, "--keep", keep64, "--make-grm"],
        threads=1,
        thread_flag="--thread-num",
    )
    real_sparse_grm = run_gcta(
        args.gcta,
        work,
        "real_sparse",
        ["--grm", real_grm, "--make-bK-sparse", "0.05"],
        threads=1,
        thread_flag="--thread-num",
    )
    assert_pair_identical(
        args.gcta,
        work,
        "reml_null",
        ["--reml", "--pheno", real_pheno, "--keep", keep64, "--reml-bendV"],
        ["reml", "univariate", "--pheno", real_pheno, "--keep", keep64],
        (".hsq",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "reml_grm",
        ["--reml", "--grm", real_grm, "--pheno", real_pheno, "--reml-maxit", "100"],
        ["reml", "univariate", "--grm", real_grm, "--pheno", real_pheno, "--maxit", "100"],
        (".hsq",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "he_uni",
        ["--HEreg", "--grm", real_grm, "--pheno", real_pheno],
        ["he", "univariate", "--grm", real_grm, "--pheno", real_pheno],
        (".HEreg",),
    )

    # 3. fastGWA LR and MLM (keep64 keeps runtime under a second)
    assert_pair_identical(
        args.gcta,
        work,
        "fastgwa_lr",
        ["--fastGWA-lr", "--bfile", real_bfile, "--keep", keep64, "--pheno", real_pheno],
        ["fastgwa", "lr", "--bfile", real_bfile, "--keep", keep64, "--pheno", real_pheno],
        (".fastGWA",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "fastgwa_mlm",
        [
            "--fastGWA-mlm",
            "--bfile",
            real_bfile,
            "--keep",
            keep64,
            "--grm-sparse",
            real_sparse_grm,
            "--pheno",
            real_pheno,
        ],
        [
            "fastgwa",
            "mlm",
            "--bfile",
            real_bfile,
            "--keep",
            keep64,
            "--grm-sparse",
            real_sparse_grm,
            "--pheno",
            real_pheno,
        ],
        (".fastGWA",),
    )

    # 4. COJO joint and fastBAT gene (pass --diff-freq 1 so synthetic frequencies match)
    assert_pair_identical(
        args.gcta,
        work,
        "cojo_joint",
        [
            "--bfile",
            real_bfile,
            "--keep",
            keep64,
            "--cojo-file",
            ma,
            "--cojo-joint",
            "--cojo-actual-geno",
            "--diff-freq",
            "1",
        ],
        ["cojo", "joint", "--bfile", real_bfile, "--keep", keep64, "--summary-file", ma, "--diff-freq", "1"],
        (".jma.cojo", ".ldr.cojo"),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "fastbat_gene",
        [
            "--bfile",
            real_bfile,
            "--keep",
            keep64,
            "--fastBAT",
            ma,
            "--fastBAT-gene-list",
            genes,
            "--fastBAT-wind",
            "10",
            "--diff-freq",
            "1",
        ],
        [
            "fastbat",
            "gene",
            ma,
            genes,
            "--bfile",
            real_bfile,
            "--keep",
            keep64,
            "--window-kb",
            "10",
            "--diff-freq",
            "1",
        ],
        (".gene.fastbat",),
    )

    # 5. ACAT (including default output filename acat_res.csv)
    acat_dir = work / "acat_default"
    acat_res = invoke_raw(
        args.gcta, acat_dir, "acat_default", ["--acat", "--gene-list", acat_genes, "--snp-list", acat_snps]
    )
    assert acat_res.returncode == 0, f"ACAT default failed:\n{acat_res.stdout}"
    assert (acat_dir / "acat_res.csv").is_file(), "ACAT default output acat_res.csv was not created"

    # 6. LD score, population (ibc/fst), data (freq/make-bed), simulation (qt)
    assert_pair_identical(
        args.gcta,
        work,
        "ld_score",
        ["--bfile", bfile, "--ld-score", "--ld-wind", "1000"],
        ["ld", "score", "--bfile", bfile, "--window-kb", "1000"],
        (".score.ld",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "pop_fst",
        ["--bfile", bfile, "--fst", "--sub-popu", groups],
        ["fst", "--bfile", bfile, "--subpopulation-file", groups],
        (".fst",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "data_freq",
        ["--bfile", bfile, "--freq"],
        ["data", "freq", "--bfile", bfile],
        (".frq",),
    )
    assert_pair_identical(
        args.gcta,
        work,
        "simu_qt",
        ["--bfile", bfile, "--simu-qt", "--simu-causal-loci", causal, "--simu-hsq", "0.5", "--simu-seed", "1234"],
        ["simu", "qt", "--bfile", bfile, "--causal", causal, "--hsq", "0.5", "--seed", "1234"],
        (".par",),
    )

    # 7. Default --out gcta when --out is omitted in legacy mode
    default_out_dir = work / "default_out"
    res = invoke_raw(args.gcta, default_out_dir, "default_out", ["--bfile", bfile, "--ibc"])
    assert res.returncode == 0, f"Default --out legacy run failed:\n{res.stdout}"
    assert (default_out_dir / "gcta.ibc").is_file(), "Default output gcta.ibc was not created"

    # 8. Obsolete / unknown legacy flags exit 2 without creating a log
    err_dir = work / "obsolete_fastgwa"
    err = invoke_raw(args.gcta, err_dir, "obsolete", ["--fastGWA", "--bfile", bfile])
    assert err.returncode == 2, f"Obsolete flag returned {err.returncode}:\n{err.stdout}"
    assert not list(err_dir.glob("*.log")), "Obsolete flag unexpectedly created a log file"

    print("Passed legacy CLI compatibility regression scenario")


if __name__ == "__main__":
    main()
