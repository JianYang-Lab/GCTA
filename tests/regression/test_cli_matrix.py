#!/usr/bin/env python3

"""Option-validation, warning and legacy dispatch regressions.

Each scenario drives option combinations that the focused suites do not
exercise: conflict diagnostics, suppressed-option warnings, the two-dataset
legacy path, legacy filters and the imputed-dosage filter pipeline.
"""

import argparse
from pathlib import Path

from gcta_runner import read_table, run_gcta
from plink import write_plink
from test_errors import expect_error

SCENARIOS = (
    "option_conflicts",
    "suppression_warnings",
    "legacy_filters",
    "dosage_filters",
    "two_datasets",
    "legacy_dispatch",
)

MARKERS = [
    [0, 1, 2, 0, 1, 2, 1, 0],
    [2, 1, 0, 2, 1, 0, 2, 1],
    [0, 0, 1, 2, 2, 1, 0, 2],
    [2, 0, 1, 2, 0, 1, 2, 0],
    [0, 1, 2, 0, 1, 2, 1, 0],
    [0, 2, 1, 0, 2, 1, 0, 2],
]


def make_fixture(work):
    prefix = Path(work) / "input" / "data"
    write_plink(prefix, MARKERS)
    phenotypes = Path(work) / "phenotypes.txt"
    phenotypes.write_text(
        "".join(f"F1 I{index} {0.5 * index + (index % 2)} \n" for index in range(len(MARKERS[0]))),
        encoding="utf-8",
    )
    keep = Path(work) / "keep.txt"
    keep.write_text("".join(f"F1 I{index}\n" for index in (0, 1, 2, 3, 4, 5)), encoding="utf-8")
    remove = Path(work) / "remove.txt"
    remove.write_text("F1 I0\nF1 I7\n", encoding="utf-8")
    sex = Path(work) / "sex.txt"
    sex.write_text(
        "".join(f"F1 I{index} {1 if index % 2 else 2}\n" for index in range(len(MARKERS[0]))),
        encoding="utf-8",
    )
    extract = Path(work) / "extract.txt"
    extract.write_text("rs0\nrs1\nrs2\nrs3\nrs5\n", encoding="utf-8")
    exclude = Path(work) / "exclude.txt"
    exclude.write_text("rs5\n", encoding="utf-8")
    reference = Path(work) / "reference.txt"
    reference.write_text("rs0 G\nrs1 A\nrs2 A\nrs3 G\n", encoding="utf-8")
    frequency = Path(work) / "frequencies.txt"
    frequency.write_text(
        "".join(f"rs{index} A {0.2 + 0.05 * index:.6g}\n" for index in range(len(MARKERS))),
        encoding="utf-8",
    )
    region = Path(work) / "region.txt"
    region.write_text("1 rs1\n1 rs2\n2 rs3\n", encoding="utf-8")
    return prefix, phenotypes, keep, remove, sex, extract, exclude, reference, frequency, region


def expect_failure(gcta, work, name, arguments, diagnostic):
    work = Path(work)
    expect_error(gcta, work, name, [*arguments, "--out", work / name])
    console = (work / f"{name}.console").read_text(encoding="utf-8")
    assert diagnostic in console, f"Missing diagnostic {diagnostic!r}:\n{console}"


def scenario_option_conflicts(gcta, work):
    work = Path(work)
    prefix, phenotypes, _, _, sex, _, _, _, _, _ = make_fixture(work)
    cases = (
        (
            "bfile2_without_bfile",
            ["--bfile2", prefix, "--freq-v1"],
            "the option --bfile2 should always go with the option --bfile.",
        ),
        (
            "bfile_with_grm_cutoff",
            ["--bfile", prefix, "--make-grm-v1", "--grm-cutoff", "0.1"],
            "the --grm-cutoff option is invalid when used in combination with the --bfile option.",
        ),
        (
            "dc_without_sex",
            ["--bfile", prefix, "--make-grm-v1", "--dc", "1"],
            "you need to specify the sex information for the individuals by the option --update-sex",
        ),
        (
            "prevalence_with_bivar",
            [
                "--bfile",
                prefix,
                "--reml-bivar",
                "1",
                "2",
                "--pheno",
                phenotypes,
                "--grm",
                Path(work) / "missing-grm",
                "--prevalence",
                "0.1",
            ],
            "--prevalence option is not compatible with --reml-bivar option.",
        ),
        (
            "xchr_dominance",
            ["--bfile", prefix, "--make-grm-xchr", "--make-grm-d-v1"],
            "unable to calculate the GRM for dominance effect for the X chromosome.",
        ),
        (
            "thread_conflict",
            ["--bfile", prefix, "--freq-v1", "--threads", "2"],
            "can't set the number of threads using both --thread-num and --threads",
        ),
    )
    for name, arguments, diagnostic in cases:
        expect_failure(gcta, work, name, arguments, diagnostic)

    # --dc with a sex file is accepted and exercises the dosage-compensation path.
    output = run_gcta(
        gcta,
        work,
        "dc_with_sex",
        ["--bfile", prefix, "--make-grm-v1", "--dc", "1", "--update-sex", sex],
    )
    assert Path(f"{output}.grm.bin").exists()

    console = (work / "dc_without_sex.console").read_text(encoding="utf-8")
    assert "--dc 1" in console


def scenario_suppression_warnings(gcta, work):
    work = Path(work)
    prefix, phenotypes, _, _, sex, _, _, _, _, _ = make_fixture(work)
    grm = run_gcta(gcta, work, "grm", ["--bfile", prefix, "--make-grm"])
    assert Path(f"{grm}.grm.bin").exists()
    mgrm = Path(work) / "mgrm.txt"
    mgrm.write_text(f"{grm}\n", encoding="utf-8")
    gxe = Path(work) / "gxe.txt"
    gxe.write_text("F1 I0 0.5\n", encoding="utf-8")

    output = run_gcta(
        gcta,
        work,
        "mgrm_suppression",
        ["--grm", grm, "--mgrm", mgrm, "--make-grm", "--grm-cutoff", "0.5"],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: --grm option suppressed by the --mgrm option." in log
    assert "Warning: --grm-cutoff option suppressed by the --mgrm option." in log

    output = run_gcta(gcta, work, "pca_grm_adj", ["--grm", grm, "--pca", "2", "--grm-adj", "0.5"])
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: --grm-adj option suppressed by the --pca option." in log

    output = run_gcta(
        gcta,
        work,
        "pca_dc",
        ["--grm", grm, "--pca", "2", "--dc", "1", "--update-sex", sex],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: --dosage-compen option suppressed by the --pca option." in log

    no_grm_cases = (
        ("gxe_ignored", ["--bfile", prefix, "--reml", "--pheno", phenotypes, "--gxe", gxe], "--gxe option is ignored"),
        (
            "pred_rand_ignored",
            ["--bfile", prefix, "--reml", "--pheno", phenotypes, "--reml-pred-rand"],
            "--reml-pred-rand option is ignored",
        ),
        (
            "cvblup_ignored",
            ["--bfile", prefix, "--reml", "--pheno", phenotypes, "--cvblup"],
            "--cvblup option is ignored",
        ),
    )
    for name, arguments, diagnostic in no_grm_cases:
        output = run_gcta(gcta, work, name, arguments)
        log = Path(f"{output}.log").read_text(encoding="utf-8")
        assert f"Warning: {diagnostic}" in log, f"{name}: {log}"

    output = run_gcta(
        gcta,
        work,
        "cvblup_pred_rand",
        ["--bfile", prefix, "--grm", grm, "--reml", "--pheno", phenotypes, "--cvblup", "--reml-pred-rand"],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: --reml-pred-rand options is ignored because --cvblup does more than this option" in log

    output = run_gcta(
        gcta,
        work,
        "autosome_with_chr",
        ["--bfile", prefix, "--freq-v1", "--autosome", "--chr", "1"],
    )
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: --autosome option omitted. You have specified the chromosome to analysis." in log

    expect_failure(
        gcta,
        work,
        "mlma_disabled_options",
        [
            "--bfile",
            prefix,
            "--grm",
            grm,
            "--mlma",
            "--pheno",
            phenotypes,
            "--gxe",
            gxe,
            "--update-sex",
            sex,
            "--grm-adj",
            "0.2",
            "--dc",
            "1",
            "--reml-est-fix",
            "--reml-est-fix-varcov",
            "--reml-pred-rand",
            "--reml-lrt",
            "1",
        ],
        "sample size is too small",
    )
    log = (work / "mlma_disabled_options.console").read_text(encoding="utf-8")
    for phrase in (
        "--gxe option is disabled in this analysis",
        "--update-sex option is disabled in this analysis",
        "--grm-adj option is disabled in this analysis",
        "--dc option is disabled in this analysis",
        "--reml-est-fix option is disabled in this analysis",
        "--reml-est-fix-varcov option is disabled in this analysis",
        "--reml-pred-rand option is disabled in this analysis",
        "--reml-lrt option is disabled in this analysis",
    ):
        assert phrase in log, f"Missing warning {phrase!r}: {log}"

    expect_failure(
        gcta,
        work,
        "mlma_cvblup_disabled",
        [
            "--bfile",
            prefix,
            "--grm",
            grm,
            "--mlma",
            "--pheno",
            phenotypes,
            "--cvblup",
        ],
        "sample size is too small",
    )
    log = (work / "mlma_cvblup_disabled.console").read_text(encoding="utf-8")
    assert "--cvblup option is disabled in this analysis" in log


def scenario_legacy_filters(gcta, work):
    work = Path(work)
    prefix, _, keep, remove, sex, extract, exclude, reference, frequency, region = make_fixture(work)
    output = run_gcta(
        gcta,
        work,
        "filters",
        [
            "--bfile",
            prefix,
            "--make-grm-v1",
            "--keep",
            keep,
            "--remove",
            remove,
            "--update-sex",
            sex,
            "--extract",
            extract,
            "--exclude",
            exclude,
            "--update-ref-allele",
            reference,
            "--update-freq",
            frequency,
            "--maf",
            "0.01",
            "--max-maf",
            "0.5",
            "--chr",
            "1",
        ],
        timeout=300,
    )
    assert Path(f"{output}.grm.bin").exists()
    ids = read_table(f"{output}.grm.id")
    assert len(ids) == 5  # keep 0..5, remove I0, so I1..I5 remain
    assert [row[1] for row in ids] == ["I1", "I2", "I3", "I4", "I5"]
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "individuals are kept" in log or "individuals remaining" in log

    output = run_gcta(
        gcta,
        work,
        "filters_region",
        ["--bfile", prefix, "--make-grm-v1", "--extract-region-snp", "rs1", "1"],
        timeout=300,
    )
    assert Path(f"{output}.grm.bin").exists()
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Extracting SNPs 1kb away from the SNP [rs1]" in log

    expect_failure(
        gcta,
        work,
        "filters_exclude_region",
        ["--bfile", prefix, "--make-grm-v1", "--exclude-region-snp", "rs3", "1"],
        "no SNP is retained for analysis.",
    )
    log = (work / "filters_exclude_region.console").read_text(encoding="utf-8")
    assert "Excluding SNPs 1kb away from the SNP [rs3]" in log
    assert "0 SNPs have been excluded." in log

    output = run_gcta(
        gcta,
        work,
        "extract_single_snp",
        ["--bfile", prefix, "--make-grm-v1", "--extract-snp", "rs0"],
        timeout=300,
    )
    assert Path(f"{output}.grm.bin").exists()
    output = run_gcta(
        gcta,
        work,
        "exclude_single_snp",
        ["--bfile", prefix, "--make-grm-v1", "--exclude-snp", "rs3"],
        timeout=300,
    )
    assert Path(f"{output}.grm.bin").exists()


def write_mach_dosage(prefix, groups):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    dose = prefix.with_suffix(".dose")
    info = prefix.with_suffix(".info")
    sample_count = len(groups)
    dose.write_text(
        "".join(
            f"F1:I{sample} DOSE " + " ".join(str(MARKERS[marker][sample]) for marker in range(3)) + "\n"
            for sample in range(sample_count)
        ),
        encoding="utf-8",
    )
    info.write_text(
        "SNP A1 A2 0 0 0 Rsq\n" + "".join(f"rs{index} A G 0 0 0 0.9\n" for index in range(3)),
        encoding="utf-8",
    )
    return prefix.with_suffix(".dose"), prefix.with_suffix(".info")


def scenario_dosage_filters(gcta, work):
    work = Path(work)
    prefix, _, keep, remove, sex, extract, exclude, reference, frequency, _ = make_fixture(work)
    dose, info = write_mach_dosage(Path(work) / "input" / "dosage", ["A", "B", "A", "B", "A", "B", "A", "B"])
    keep_dose = Path(work) / "keep_dose.txt"
    keep_dose.write_text("".join(f"F1:I{index} F1:I{index}\n" for index in range(6)), encoding="utf-8")
    remove_dose = Path(work) / "remove_dose.txt"
    remove_dose.write_text("F1:I0 F1:I0\n", encoding="utf-8")
    extract_dose = Path(work) / "extract_dose.txt"
    extract_dose.write_text("rs0\nrs1\nrs2\n", encoding="utf-8")
    exclude_dose = Path(work) / "exclude_dose.txt"
    exclude_dose.write_text("rs2\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "dosage_filters",
        [
            "--dosage-mach",
            dose,
            info,
            "--keep",
            keep_dose,
            "--remove",
            remove_dose,
            "--extract",
            extract_dose,
            "--exclude",
            exclude_dose,
            "--update-ref-allele",
            reference,
            "--update-freq",
            frequency,
            "--maf",
            "0.01",
            "--max-maf",
            "0.5",
            "--chr",
            "1",
            "--freq",
        ],
        timeout=300,
    )
    rows = read_table(f"{output}.freq")
    assert len(rows) == 2
    assert [row[0] for row in rows] == ["rs0", "rs1"]
    log = Path(f"{output}.log").read_text(encoding="utf-8")
    assert "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." in log


def scenario_two_datasets(gcta, work):
    work = Path(work)
    prefix, phenotypes, keep, _, sex, _, _, _, frequency, _ = make_fixture(work)
    second = Path(work) / "input" / "second"
    write_plink(second, MARKERS)
    output = run_gcta(
        gcta,
        work,
        "two",
        [
            "--bfile",
            prefix,
            "--bfile2",
            second,
            "--update-freq",
            frequency,
            "--pheno",
            phenotypes,
            "--make-grm-v1",
        ],
        timeout=300,
    )
    console = Path(f"{output}.console").read_text(encoding="utf-8")
    assert "There are two datasets specified (in PLINK binary PED format)." in console
    assert Path(f"{output}.grm.bin").exists()


def scenario_legacy_dispatch(gcta, work):
    work = Path(work)
    prefix, phenotypes, _, _, _, _, _, _, _, _ = make_fixture(work)
    set_a = work / "set_a.txt"
    set_b = work / "set_b.txt"
    set_a.write_text("rs0\nrs1\nrs2\n", encoding="utf-8")
    set_b.write_text("rs3\nrs4\n", encoding="utf-8")
    set_list = work / "sets.txt"
    set_list.write_text(f"{set_a}\n{set_b}\n", encoding="utf-8")
    output = run_gcta(
        gcta,
        work,
        "multi",
        ["--bfile", prefix, "--ld-score-multi", set_list, "--ld-wind", 1000],
        timeout=300,
    )
    assert Path(f"{output}.multi_score.ld").exists()

    meta = work / "cojo.ma"
    meta.write_text(
        "SNP A1 A2 freq b se p N\n"
        + "".join(f"rs{index} A G 0.4 0.2 0.05 0.01 200\n" for index in range(len(MARKERS))),
        encoding="utf-8",
    )
    output = run_gcta(
        gcta,
        work,
        "sblup",
        ["--bfile", prefix, "--cojo-file", meta, "--cojo-sblup", 0.5],
        timeout=300,
    )
    assert Path(f"{output}.sblup.cojo").exists()

    groups = work / "groups.txt"
    groups.write_text("".join(f"F1 I{index} {'AB'[index % 2]}\n" for index in range(len(MARKERS[0]))), encoding="utf-8")
    output = run_gcta(gcta, work, "fst", ["--bfile", prefix, "--fst", "--sub-popu", groups], timeout=300)
    assert Path(f"{output}.fst").exists()

    grm = run_gcta(gcta, work, "grm", ["--bfile", prefix, "--make-grm"], timeout=300)
    expect_failure(
        gcta,
        work,
        "mlma",
        ["--bfile", prefix, "--grm", grm, "--mlma", "--pheno", phenotypes],
        "sample size is too small",
    )
    bim = Path(f"{prefix}.bim")
    lines = bim.read_text(encoding="utf-8").splitlines()
    bim.write_text(
        "\n".join((" ".join(["2", *line.split()[1:]]) if index >= 3 else line) for index, line in enumerate(lines))
        + "\n",
        encoding="utf-8",
    )
    expect_failure(
        gcta,
        work,
        "mlma_loco",
        ["--bfile", prefix, "--grm", grm, "--mlma-loco", "--pheno", phenotypes],
        "sample size is too small",
    )


def main():
    parser = argparse.ArgumentParser(description="GCTA top-level option matrix regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data")
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    args = parser.parse_args()
    work = Path(args.work).resolve()
    {
        "option_conflicts": scenario_option_conflicts,
        "suppression_warnings": scenario_suppression_warnings,
        "legacy_filters": scenario_legacy_filters,
        "dosage_filters": scenario_dosage_filters,
        "two_datasets": scenario_two_datasets,
        "legacy_dispatch": scenario_legacy_dispatch,
    }[args.scenario](args.gcta, work)
    print(f"Passed option matrix scenario: {args.scenario}")


if __name__ == "__main__":
    main()
