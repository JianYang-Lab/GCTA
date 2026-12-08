#!/usr/bin/env python3

import argparse
from pathlib import Path

from gcta_runner import assert_tables_close, baseline_path, remind_baseline_checksums, run_gcta
from plink import write_plink
from synthetic import family_markers, write_family_phenotypes

SCENARIOS = ("model_lr", "model_lr_reordered", "model_mlm", "model_exact", "model_glmm")


def run_roundtrip(gcta, work_dir, scenario, threads):
    markers, chromosomes = family_markers()
    prefix = Path(work_dir) / "input" / "family"
    write_plink(prefix, markers, chromosomes)
    pheno, qcovar = write_family_phenotypes(prefix, markers)
    arguments = [
        "--bfile",
        prefix,
        "--pheno",
        pheno,
        "--qcovar",
        qcovar,
        "--joint-covar",
        "--seed",
        12345,
    ]
    if scenario in ("model_mlm", "model_exact", "model_glmm"):
        sparse = run_gcta(
            gcta,
            work_dir,
            "sparse",
            ["grm", "build", "--bfile", prefix, "--sparse-cutoff", 0.05],
            threads=threads,
        )
        arguments.extend(("--grm-sparse", sparse))
    command = {
        "model_lr": ["fastgwa", "lr"],
        "model_lr_reordered": ["fastgwa", "lr"],
        "model_mlm": ["fastgwa", "mlm"],
        "model_exact": ["fastgwa", "exact"],
        "model_glmm": ["fastgwa", "binary"],
    }[scenario]
    arguments = [*command, *arguments]
    if scenario == "model_glmm":
        arguments.extend(("--mpheno", 2))
    direct = run_gcta(gcta, work_dir, "direct", arguments, threads=threads)
    model = run_gcta(gcta, work_dir, "model", [*arguments, "--model-only"], threads=threads)
    load_prefix = prefix
    if scenario == "model_lr_reordered":
        load_prefix = Path(work_dir) / "input" / "family_reversed"
        write_plink(
            load_prefix,
            [list(reversed(marker)) for marker in markers],
            chromosomes,
        )
        fam_lines = prefix.with_suffix(".fam").read_text(encoding="utf-8").splitlines()
        load_prefix.with_suffix(".fam").write_text(
            "".join(f"{line}\n" for line in reversed(fam_lines)),
            encoding="utf-8",
        )
        direct_reordered = run_gcta(
            gcta,
            work_dir,
            "direct_reordered",
            ["fastgwa", "lr", "--bfile", load_prefix, *arguments[4:]],
            threads=threads,
        )
        assert_tables_close(Path(f"{direct}.fastGWA"), Path(f"{direct_reordered}.fastGWA"))
    loaded = run_gcta(
        gcta,
        work_dir,
        "loaded",
        ["fastgwa", "load-model", Path(f"{model}.fastGWA"), "--bfile", load_prefix],
        threads=threads,
    )
    return Path(f"{direct}.fastGWA"), Path(f"{loaded}.fastGWA")


def main():
    parser = argparse.ArgumentParser(description="GCTA model roundtrip regression test")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument("--update-baselines", action="store_true")
    args = parser.parse_args()
    baseline_scenario = "model_lr" if args.scenario == "model_lr_reordered" else args.scenario
    baseline = baseline_path(args.data, f"{baseline_scenario}.fastGWA", write=args.update_baselines)
    single = run_roundtrip(args.gcta, Path(args.work) / "single", args.scenario, 1)
    if args.update_baselines:
        baseline.write_bytes(single[0].read_bytes())
        remind_baseline_checksums()
    multi = run_roundtrip(args.gcta, Path(args.work) / "multi", args.scenario, 4)
    for direct, loaded in (single, multi):
        assert_tables_close(direct, loaded)
        assert_tables_close(direct, baseline)
        assert_tables_close(loaded, baseline)
    print(f"Passed model roundtrip regression scenario: {args.scenario}")


if __name__ == "__main__":
    main()
