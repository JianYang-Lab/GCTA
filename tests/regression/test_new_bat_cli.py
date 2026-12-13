#!/usr/bin/env python3

"""Differential tests for the typed `fastbat|mbat|acat` trees.

Every artifacts scenario runs the legacy raw-flag invocation and the
`gcta64 ...` invocation of the same BAT/ACAT analysis and compares the
primary artifacts byte for byte, with representative 1 and 4 thread pairs.
Logs and console output are not compared: the new entry point does not
reproduce the legacy banner or footer. Legacy fastBAT/mBAT read genomic
control through `--cojo-gc`, so the GC scenario compares `--cojo-gc 1` with
typed `--genomic-control 1`, whose p-value adjustment is the identity. The errors
scenario pins the parse contract: help exits 0 without a log, usage errors
exit 2 without creating a log or reading data, runtime analysis failures keep
exit 1 with the legacy log, and ACAT failures exit 1 without ever creating a
normal log.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import assert_tables_close, run_gcta
from legacy_fixtures import make_summary_fixture, write_snp_sets
from test_acat import write_inputs as write_acat_inputs
from test_new_cojo_cli import listed_snps, shifted_summary
from test_summary import make_fixture

_REFERENCE = None

SCENARIOS = (
    "artifacts",
    "errors",
)

FASTBAT_GENE_ARTIFACTS = (".gene.fastbat", ".gene.snpset")
FASTBAT_SET_ARTIFACTS = (".fastbat", ".snpset")
FASTBAT_SEGMENT_ARTIFACTS = (".seg.fastbat", ".seg.snpset")
MBAT_GENE_ARTIFACTS = (".gene.assoc.mbat", ".gene.snpset.mbat")
MBAT_SET_ARTIFACTS = (".set.assoc.mbat", ".set.snpset.mbat")


def run_next(gcta, work_dir, name, arguments, threads=1, timeout=120):
    """Runs a typed `gcta64 <family> ...` invocation and returns the exit code."""
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["MKL_DYNAMIC"] = "FALSE"
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    command = [
        str(Path(gcta).resolve()),
        *(str(argument.resolve() if isinstance(argument, Path) else argument) for argument in arguments),
    ]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
        check=False,
    )
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result.returncode


def run_acat(gcta, work_dir, name, arguments, threads=1, timeout=120):
    """Runs ACAT with its exact `--out <file>` contract.

    ACAT takes no --thread-num and its --out is the complete output file name,
    so the shared run_gcta helper (which always appends its own --out prefix)
    cannot express the invocation.
    """
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_NUM_THREADS"] = str(threads)
    environment["MKL_DYNAMIC"] = "FALSE"
    environment["VECLIB_MAXIMUM_THREADS"] = str(threads)
    command = [
        str(Path(gcta).resolve()),
        *(str(argument.resolve() if isinstance(argument, Path) else argument) for argument in arguments),
    ]
    result = subprocess.run(
        command,
        cwd=work_dir,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
        check=False,
    )
    (work_dir / f"{name}.console").write_text(result.stdout, encoding="utf-8")
    return result.returncode


def assert_artifacts_equal(old_prefix, new_prefix, suffixes, close=False, close_suffixes=()):
    """Byte-compares artifacts, falling back to numeric tables only where named.

    close keeps the historical whole-pair table comparison of the mBAT
    artifacts, whose eigensystem fix changes p-value digits. close_suffixes is
    narrower: a segment p-value near 1e-15 can pick up round-off from the
    vector reduction order, but the sibling snpset stays byte-exact.
    """
    for suffix in suffixes:
        old_path = Path(f"{old_prefix}{suffix}")
        new_path = Path(f"{new_prefix}{suffix}")
        old_bytes = old_path.read_bytes()
        new_bytes = new_path.read_bytes()
        if old_bytes == new_bytes:
            continue
        if close:
            assert_tables_close(old_path, new_path)
        elif suffix in close_suffixes:
            assert_tables_close(old_path, new_path, abs_tol=1e-12)
        else:
            assert old_bytes == new_bytes, f"Artifact mismatch for {suffix}: {old_prefix} vs {new_prefix}"


def check_pair(
    gcta, work, name, old_arguments, new_arguments, suffixes, threads=1, reference=None, close=False, close_suffixes=()
):
    reference = _REFERENCE if reference is None else reference
    old_prefix = run_gcta(reference, work, f"{name}_legacy", old_arguments, threads=threads) if reference else None
    if old_prefix is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    new_prefix = run_gcta(
        gcta,
        work,
        f"{name}_next",
        [*new_arguments],
        threads=threads,
        thread_flag="--threads",
    )
    if old_prefix:
        assert_artifacts_equal(old_prefix, new_prefix, suffixes, close, close_suffixes)

    print(f"Passed typed bat equivalence: {name}")


def check_acat_pair(gcta, work, name, modifiers):
    """Byte-compares the exact ACAT output file between legacy and typed runs at env 1/4 threads."""
    case_work = work / name
    genes, snps, _ = write_acat_inputs(case_work)
    output = case_work / f"{name}.csv"
    if _REFERENCE is None:
        print(f"SKIP: {name}: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")
    for threads in (1, 4):
        if _REFERENCE:
            legacy_code = run_acat(
                _REFERENCE,
                case_work,
                f"{name}_legacy_{threads}",
                ["--acat", "--gene-list", genes, "--snp-list", snps, *modifiers, "--out", output],
                threads=threads,
            )
            assert legacy_code == 0, f"{name}: legacy ACAT failed with exit {legacy_code}"
            legacy_bytes = output.read_bytes()
            output.unlink()
        next_code = run_next(
            gcta,
            case_work,
            f"{name}_next_{threads}",
            ["acat", "--gene-list", genes, "--snp-list", snps, *modifiers, "--out", output],
            threads=threads,
        )
        assert next_code == 0, f"{name}: typed ACAT failed with exit {next_code}"
        if _REFERENCE:
            assert output.read_bytes() == legacy_bytes, f"{name}: ACAT output differs at {threads} threads"
        else:
            assert output.read_bytes(), f"{name}: typed ACAT wrote no CSV output at {threads} threads"
        assert not Path(f"{output}.log").exists(), f"{name}: ACAT wrote a log file"
    print(f"Passed typed acat equivalence: {name}")


def check_fastbat_artifacts(gcta, work):
    prefix, meta, genes, _, _ = make_fixture(work)
    extract = work / "input" / "extracted.txt"
    extract.write_text("rs1\nrs2\nrs3\nrs4\nrs5\n", encoding="utf-8")

    shared = ["--bfile", prefix]
    legacy_shared = ["--bfile", prefix]

    check_pair(
        gcta,
        work,
        "fastbat_gene",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-gene-list", genes, "--fastBAT-write-snpset"],
        ["fastbat", "gene", meta, genes, *shared, "--write-snpset"],
        FASTBAT_GENE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "fastbat_gene_modifiers",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-gene-list",
            genes,
            "--fastBAT-wind",
            10,
            "--fastBAT-ld-cutoff",
            0.5,
            "--fastBAT-write-snpset",
        ],
        ["fastbat", "gene", meta, genes, *shared, "--window-kb", 10, "--ld-cutoff", 0.5, "--write-snpset"],
        FASTBAT_GENE_ARTIFACTS,
        threads=4,
    )
    # The legacy BAT workflows read genomic control through --cojo-gc; a value
    # of one exercises that mapping without changing the statistics.
    check_pair(
        gcta,
        work,
        "fastbat_gene_genomic_control",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-gene-list", genes, "--cojo-gc", 1],
        ["fastbat", "gene", meta, genes, *shared, "--genomic-control", 1],
        (".gene.fastbat",),
    )
    check_pair(
        gcta,
        work,
        "fastbat_gene_genomic_control_auto",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-gene-list", genes, "--cojo-gc"],
        ["fastbat", "gene", meta, genes, *shared, "--genomic-control", "auto"],
        (".gene.fastbat",),
        threads=4,
    )
    check_pair(
        gcta,
        work,
        "fastbat_gene_filters",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-gene-list", genes, "--extract", extract, "--maf", 0.05],
        ["fastbat", "gene", meta, genes, *shared, "--extract", extract, "--maf", 0.05],
        (".gene.fastbat",),
    )
    # The six legacy region/single-SNP filters reach every fastbat/mbat
    # action through the shared loader.
    check_pair(
        gcta,
        work,
        "fastbat_gene_exclude_snp",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-gene-list",
            genes,
            "--fastBAT-write-snpset",
            "--exclude-snp",
            "rs2",
        ],
        ["fastbat", "gene", meta, genes, *shared, "--write-snpset", "--exclude-snp", "rs2"],
        FASTBAT_GENE_ARTIFACTS,
    )
    check_pair(
        gcta,
        work,
        "fastbat_gene_extract_region_snp",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-gene-list",
            genes,
            "--fastBAT-write-snpset",
            "--extract-region-snp",
            "rs3",
            1,
        ],
        ["fastbat", "gene", meta, genes, *shared, "--write-snpset", "--extract-region-snp", "rs3", 1],
        FASTBAT_GENE_ARTIFACTS,
        threads=4,
    )
    assert "rs2" in retained_snps(work / "fastbat_gene_extract_region_snp_next.gene.snpset")
    assert "rs2" not in retained_snps(work / "fastbat_gene_exclude_snp_next.gene.snpset")

    # Allele and frequency mismatches each produce their own QC side effect.
    mismatch_meta = work / "mismatch.ma"
    rows = [line.split() for line in meta.read_text(encoding="utf-8").splitlines()]
    rows[1][1] = "T"
    rows[1][2] = "C"
    rows[2][3] = "0.99"
    rows.append(["rs3", "A", "G", "0.5", "0.02", "0.05", "0.01", "1000"])
    rows.append(["rs4", "A", "G", "0.5", "0.02", "0.05", "0.01", "1000"])
    mismatch_meta.write_text("\n".join(" ".join(field) for field in rows) + "\n", encoding="utf-8")
    check_pair(
        gcta,
        work,
        "fastbat_gene_mismatches",
        [*legacy_shared, "--fastBAT", mismatch_meta, "--fastBAT-gene-list", genes],
        ["fastbat", "gene", mismatch_meta, genes, *shared],
        (".gene.fastbat", ".badsnps", ".freq.badsnps"),
    )
    assert "rs1" in (work / "fastbat_gene_mismatches_next.badsnps").read_text(encoding="utf-8")
    assert "rs2" in (work / "fastbat_gene_mismatches_next.freq.badsnps").read_text(encoding="utf-8")
    set_work = work / "set"
    prefix, _, meta, _ = make_summary_fixture(set_work)
    sets = write_snp_sets(set_work)
    shared = ["--bfile", prefix]
    legacy_shared = ["--bfile", prefix]
    check_pair(
        gcta,
        set_work,
        "fastbat_set",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-set-list",
            sets,
            "--fastBAT-write-snpset",
            "--fastBAT-ld-cutoff",
            0.9,
            "--fastBAT-wind",
            50,
        ],
        ["fastbat", "set", meta, sets, *shared, "--write-snpset", "--ld-cutoff", 0.9],
        FASTBAT_SET_ARTIFACTS,
        threads=4,
    )
    check_pair(
        gcta,
        set_work,
        "fastbat_set_pruned",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-set-list", sets, "--fastBAT-ld-cutoff", 0.1],
        ["fastbat", "set", meta, sets, *shared, "--ld-cutoff", 0.1],
        (".fastbat",),
    )
    check_pair(
        gcta,
        set_work,
        "fastbat_set_exclude_snp",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-set-list",
            sets,
            "--fastBAT-write-snpset",
            "--exclude-snp",
            "rs2",
        ],
        ["fastbat", "set", meta, sets, *shared, "--write-snpset", "--exclude-snp", "rs2"],
        FASTBAT_SET_ARTIFACTS,
    )
    assert "rs2" not in retained_snps(set_work / "fastbat_set_exclude_snp_next.snpset")
    print("Passed typed fastbat artifact matrix")


def check_segment_and_mbat_artifacts(gcta, work):
    prefix, markers, meta, _ = make_summary_fixture(work)
    sets = write_snp_sets(work)

    shared = ["--bfile", prefix]
    legacy_shared = ["--bfile", prefix]

    # Segment boundaries depend on the marker positions; rewrite them like the
    # legacy segment scenario so several 10 kb segments are formed.
    positions = [1000 + 20000 * (index // 3) + index % 3 for index in range(len(markers))]
    prefix.with_suffix(".bim").write_text(
        "".join(f"1 rs{index} 0 {positions[index]} A G\n" for index in range(len(markers))),
        encoding="utf-8",
    )
    check_pair(
        gcta,
        work,
        "fastbat_segment",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-seg", 10, "--fastBAT-write-snpset"],
        ["fastbat", "segment", meta, 10, *shared, "--write-snpset"],
        FASTBAT_SEGMENT_ARTIFACTS,
        close_suffixes=(".seg.fastbat",),
    )
    check_pair(
        gcta,
        work,
        "fastbat_segment_default_size",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-seg"],
        ["fastbat", "segment", meta, *shared],
        (".seg.fastbat",),
        threads=4,
        close_suffixes=(".seg.fastbat",),
    )
    check_pair(
        gcta,
        work,
        "fastbat_segment_exclude_snp",
        [*legacy_shared, "--fastBAT", meta, "--fastBAT-seg", 10, "--fastBAT-write-snpset", "--exclude-snp", "rs2"],
        ["fastbat", "segment", meta, 10, *shared, "--write-snpset", "--exclude-snp", "rs2"],
        FASTBAT_SEGMENT_ARTIFACTS,
    )
    # rs3, rs4 and rs5 sit within one kilobase of position 21000.
    check_pair(
        gcta,
        work,
        "fastbat_segment_extract_region_bp",
        [
            *legacy_shared,
            "--fastBAT",
            meta,
            "--fastBAT-seg",
            10,
            "--fastBAT-write-snpset",
            "--extract-region-bp",
            1,
            21000,
            1,
        ],
        ["fastbat", "segment", meta, 10, *shared, "--write-snpset", "--extract-region-bp", 1, 21000, 1],
        FASTBAT_SEGMENT_ARTIFACTS,
        threads=4,
    )
    retained = retained_snps(work / "fastbat_segment_extract_region_bp_next.seg.snpset")
    assert {name for name in retained if name.startswith("rs")} == {"rs3", "rs4", "rs5"}, retained
    check_pair(
        gcta,
        work,
        "mbat_gene_exclude_snp",
        [
            *legacy_shared,
            "--mBAT-combo",
            meta,
            "--mBAT-gene-list",
            genes_from_summary(work),
            "--mBAT-write-snpset",
            "--exclude-snp",
            "rs2",
        ],
        ["mbat", "gene", meta, genes_from_summary(work), *shared, "--write-snpset", "--exclude-snp", "rs2"],
        MBAT_GENE_ARTIFACTS,
        close=True,
    )
    check_pair(
        gcta,
        work,
        "mbat_set_exclude_snp",
        [*legacy_shared, "--mBAT-combo", meta, "--mBAT-set-list", sets, "--mBAT-write-snpset", "--exclude-snp", "rs2"],
        ["mbat", "set", meta, sets, *shared, "--write-snpset", "--exclude-snp", "rs2"],
        MBAT_SET_ARTIFACTS,
        close=True,
    )
    assert "rs2" not in retained_snps(work / "mbat_gene_exclude_snp_next.gene.snpset.mbat")
    assert "rs2" not in retained_snps(work / "mbat_set_exclude_snp_next.set.snpset.mbat")

    # K13 (the all-negative mBAT eigensystem fix) changes the last digits of
    # mBAT p-values relative to the pinned reference; compare the independent
    # numeric oracle with its standard tolerance instead of forcing stale bytes.
    check_pair(
        gcta,
        work,
        "mbat_gene",
        [*legacy_shared, "--mBAT-combo", meta, "--mBAT-gene-list", genes_from_summary(work), "--mBAT-write-snpset"],
        ["mbat", "gene", meta, genes_from_summary(work), *shared, "--write-snpset"],
        MBAT_GENE_ARTIFACTS,
        close=True,
    )
    check_pair(
        gcta,
        work,
        "mbat_gene_modifiers",
        [
            *legacy_shared,
            "--mBAT-combo",
            meta,
            "--mBAT-gene-list",
            genes_from_summary(work),
            "--mBAT-svd-gamma",
            0.95,
            "--mBAT-print-all-p",
            "--fastBAT-ld-cutoff",
            0.5,
            "--mBAT-wind",
            10,
        ],
        [
            "mbat",
            "gene",
            meta,
            genes_from_summary(work),
            *shared,
            "--svd-gamma",
            0.95,
            "--print-all-p",
            "--ld-cutoff",
            0.5,
            "--window-kb",
            10,
        ],
        (".gene.assoc.mbat",),
        threads=4,
        close=True,
    )
    check_pair(
        gcta,
        work,
        "mbat_set",
        [
            *legacy_shared,
            "--mBAT-combo",
            meta,
            "--mBAT-set-list",
            sets,
            "--mBAT-write-snpset",
            "--mBAT-svd-gamma",
            0.9,
            "--cojo-gc",
            1,
        ],
        ["mbat", "set", meta, sets, *shared, "--write-snpset", "--svd-gamma", 0.9, "--genomic-control", 1],
        MBAT_SET_ARTIFACTS,
        close=True,
    )
    print("Passed typed mbat artifact matrix")


def genes_from_summary(work):
    """Gene annotation covering the whole one-chromosome summary fixture."""
    genes = work / "summary_genes.txt"
    if not genes.exists():
        genes.write_text("1 1000 3000 ALL\n", encoding="utf-8")
    return genes


def check_acat_artifacts(gcta, work):
    check_acat_pair(gcta, work, "acat_default", [])
    check_acat_pair(gcta, work, "acat_options", ["--max-maf", 0.05, "--min-mac", 20, "--wind", 10])


def check_artifacts(gcta, work):
    check_fastbat_artifacts(gcta, work / "fastbat")
    check_segment_and_mbat_artifacts(gcta, work / "mbat")
    check_acat_artifacts(gcta, work / "acat")
    check_diff_freq(gcta, work / "diff_freq")
    print("Passed typed bat equivalence matrix")


def check_diff_freq(gcta, work):
    """--diff-freq owns the summary-versus-reference frequency check of the five fastbat/mbat actions.

    The documented legacy flag is absent from the pinned reference, whose
    threshold is hard-wired to 0.2, so the non-default value has typed-only
    behavioral assertions: a SNP whose summary frequency differs from the
    reference sample by the threshold or more is dropped and listed in
    <out>.freq.badsnps, a difference strictly below the threshold passes,
    and --diff-freq 1 only rejects the extreme 0-versus-1 difference, so it
    is not a disable switch. The flag is the identity on a summary whose
    frequencies match the reference.
    """
    prefix, _, meta, _ = make_summary_fixture(work)
    sets = write_snp_sets(work)
    genes = genes_from_summary(work)
    big = shifted_summary(meta, work / "shift_big.ma", {"rs2": -0.4})
    # action: family, action word, annotation positional, primary artifacts,
    # and the --write-snpset file that names the retained SNPs.
    actions = {
        "fastbat_gene": ("fastbat", "gene", genes, (".gene.fastbat",), ".gene.snpset"),
        "fastbat_set": ("fastbat", "set", sets, (".fastbat",), ".snpset"),
        "fastbat_segment": ("fastbat", "segment", None, (".seg.fastbat",), ".seg.snpset"),
        "mbat_gene": ("mbat", "gene", genes, (".gene.assoc.mbat",), ".gene.snpset.mbat"),
        "mbat_set": ("mbat", "set", sets, (".set.assoc.mbat",), ".set.snpset.mbat"),
    }

    def run(name, action, summary, extra=()):
        family, word, annotation, _, _ = actions[action]
        positionals = [word, summary] + ([annotation] if annotation is not None else [])
        return run_gcta(
            gcta,
            work,
            name,
            [family, *positionals, "--bfile", prefix, "--write-snpset", *extra],
            thread_flag="--threads",
        )

    for action, (_, _, _, artifacts, snpset) in actions.items():
        identity = run(f"diff_freq_identity_{action}", action, meta, ["--diff-freq", 1])
        plain = run(f"diff_freq_plain_{action}", action, meta)
        for suffix in (*artifacts, snpset):
            assert Path(f"{identity}{suffix}").read_bytes() == Path(f"{plain}{suffix}").read_bytes(), (
                f"diff_freq_identity_{action}: --diff-freq 1 changed a matching summary: {suffix}"
            )

        default = run(f"diff_freq_default_{action}", action, big)
        assert "rs2" in listed_snps(f"{default}.freq.badsnps"), action
        assert "rs2" not in retained_snps(f"{default}{snpset}"), action
        at_one = run(f"diff_freq_at_one_{action}", action, big, ["--diff-freq", 1])
        assert not Path(f"{at_one}.freq.badsnps").exists(), f"{action}: --diff-freq 1 still wrote .freq.badsnps"
        assert "rs2" in retained_snps(f"{at_one}{snpset}"), action
    print("Passed typed fastbat/mbat --diff-freq behavior")


def retained_snps(snpset):
    """Last field of every row of a --write-snpset file.

    fastBAT writes its set-list format (a set name, one SNP per line, END) and
    mBAT writes gene-and-SNP rows, so the result also carries the set names;
    the callers only ask for SNP names.
    """
    return {
        fields[-1]
        for line in Path(snpset).read_text(encoding="utf-8").splitlines()
        if (fields := line.split()) and fields[-1] != "END"
    }


def check_errors(gcta, work):
    prefix, meta, genes, _, _ = make_fixture(work)
    sets = write_snp_sets(work)
    acat_work = work / "acat_inputs"
    acat_genes, acat_snps, _ = write_acat_inputs(acat_work)

    fastbat_gene = ["fastbat", "gene", meta, genes]
    fastbat_set = ["fastbat", "set", meta, sets]
    mbat_gene = ["mbat", "gene", meta, genes]
    acat = ["acat", "--gene-list", acat_genes, "--snp-list", acat_snps]

    # Help exits 0 and does not create a log.
    for name, arguments in (
        ("help_fastbat", ["fastbat", "--help"]),
        ("help_fastbat_gene", ["fastbat", "gene", "--help"]),
        ("help_mbat", ["mbat", "--help"]),
        ("help_acat", ["acat", "--help"]),
    ):
        logs_before = set(work.glob("*.log"))
        help_code = run_next(gcta, work, name, arguments)
        assert help_code == 0, f"{name}: expected exit 0, got {help_code}"
        assert set(work.glob("*.log")) == logs_before, f"{name}: help created a log"
        assert (work / f"{name}.console").read_text(encoding="utf-8"), f"{name} printed nothing"

    def expect_error(name, arguments, missing_out=False):
        output = Path(work) / name
        full_arguments = [*arguments] if missing_out else [*arguments, "--out", name]
        code = run_next(gcta, work, name, full_arguments)
        assert code == 2, f"{name}: expected usage error exit 2, got {code}"
        assert not Path(f"{output}.log").exists(), f"{name}: usage error created a log file"

    expect_error("missing_out", [*fastbat_gene, "--bfile", prefix, "--threads", 1], missing_out=True)
    expect_error("no_input", [*fastbat_gene, "--threads", 1])
    expect_error("both_inputs", [*fastbat_gene, "--bfile", prefix, "--mbfile", prefix, "--threads", 1])
    expect_error("no_action", ["fastbat", meta, genes, "--bfile", prefix, "--threads", 1])
    expect_error("unknown_action", ["fastbat", "merge", meta, genes, "--bfile", prefix, "--threads", 1])
    expect_error("missing_gene_list", ["fastbat", "gene", meta, "--bfile", prefix, "--threads", 1])
    expect_error("missing_set_list", ["fastbat", "set", meta, "--bfile", prefix, "--threads", 1])
    expect_error("gene_list_missing_on_disk", ["mbat", "gene", meta, "absent.genes", "--bfile", prefix, "--threads", 1])
    expect_error("mbat_segment", ["mbat", "segment", meta, "--bfile", prefix, "--threads", 1])
    expect_error("window_above_ceiling", [*fastbat_gene, "--bfile", prefix, "--window-kb", 1001, "--threads", 1])
    expect_error("window_negative", [*fastbat_gene, "--bfile", prefix, "--window-kb", -1, "--threads", 1])
    expect_error("size_below_floor", ["fastbat", "segment", meta, 9, "--bfile", prefix, "--threads", 1])
    expect_error("size_above_ceiling", ["fastbat", "segment", meta, 10001, "--bfile", prefix, "--threads", 1])
    expect_error("ld_cutoff_below_floor", [*fastbat_set, "--bfile", prefix, "--ld-cutoff", 0.01, "--threads", 1])
    expect_error(
        "genomic_control_out_of_range", [*mbat_gene, "--bfile", prefix, "--genomic-control", 20, "--threads", 1]
    )
    expect_error("svd_gamma_below_floor", [*mbat_gene, "--bfile", prefix, "--svd-gamma", 0.8, "--threads", 1])
    # A share of 1 or more stepped below the first column of the eigenvectors.
    expect_error("svd_gamma_at_one", [*mbat_gene, "--bfile", prefix, "--svd-gamma", 1, "--threads", 1])
    expect_error("svd_gamma_above_one", [*mbat_gene, "--bfile", prefix, "--svd-gamma", 1.5, "--threads", 1])
    expect_error("fastbat_rejects_svd_gamma", [*fastbat_gene, "--bfile", prefix, "--svd-gamma", 0.9, "--threads", 1])
    expect_error(
        "mbat_set_rejects_window", ["mbat", "set", meta, sets, "--bfile", prefix, "--window-kb", 10, "--threads", 1]
    )
    expect_error("threads_zero", [*fastbat_gene, "--bfile", prefix, "--threads", 0])
    expect_error("maf_above_half", [*fastbat_gene, "--bfile", prefix, "--maf", 0.8, "--threads", 1])
    expect_error("legacy_flag_rejected", [*fastbat_gene, "--bfile", prefix, "--fastBAT", "--threads", 1])
    expect_error("acat_rejects_bfile", [*acat, "--bfile", prefix])
    expect_error("acat_rejects_threads", [*acat, "--threads", 2])
    expect_error("acat_max_maf_above_half", [*acat, "--max-maf", 0.6])
    expect_error("acat_max_maf_zero", [*acat, "--max-maf", 0])
    expect_error("acat_min_mac_negative", [*acat, "--min-mac", -1])
    expect_error("acat_wind_negative", [*acat, "--wind", -1])
    expect_error("acat_missing_snp_list", ["acat", "--gene-list", acat_genes])
    # --diff-freq is a finite value in [0, 1] on the five fastbat/mbat actions only.
    expect_error("diff_freq_above_one", [*fastbat_gene, "--bfile", prefix, "--diff-freq", 1.5, "--threads", 1])
    expect_error("diff_freq_negative", [*mbat_gene, "--bfile", prefix, "--diff-freq", -0.1, "--threads", 1])
    expect_error("diff_freq_nan", [*fastbat_set, "--bfile", prefix, "--diff-freq", "nan", "--threads", 1])
    expect_error("diff_freq_inf", [*mbat_gene, "--bfile", prefix, "--diff-freq", "inf", "--threads", 1])
    expect_error("acat_rejects_diff_freq", [*acat, "--diff-freq", 0.1])

    # Unknown words and unknown BAT/ACAT families fail with exit 2.
    code = run_next(gcta, work, "unknown_family", ["fastbatt", "gene", meta, genes])
    assert code == 2, f"unknown family: expected exit 2, got {code}"

    # The region filters: a SNP name absent from the genotypes is a runtime
    # failure with the legacy diagnostic, and the shared window rules are
    # usage errors.
    runtime_out = Path(work) / "runtime_unknown_snp"
    code = run_next(
        gcta,
        work,
        "runtime_unknown_snp",
        [*fastbat_gene, "--bfile", prefix, "--out", runtime_out, "--extract-snp", "rsAbsent", "--threads", 1],
    )
    assert code == 1, f"runtime unknown SNP: expected exit 1, got {code}"
    console = (work / "runtime_unknown_snp.console").read_text(encoding="utf-8")
    assert "cannot find the SNP [rsAbsent]" in console, console
    # --write-snpset used to leave no file behind when the output could not
    # be created: a directory sits at each artifact path.
    for name, command, artifact in (
        ("runtime_unwritable_fastbat_snpset", fastbat_gene, ".gene.snpset"),
        ("runtime_unwritable_mbat_snpset", mbat_gene, ".gene.snpset.mbat"),
        ("runtime_unwritable_fastbat_set", fastbat_set, ".snpset"),
    ):
        output = Path(work) / name
        Path(f"{output}{artifact}").mkdir(parents=True, exist_ok=True)
        code = run_next(
            gcta, work, name, [*command, "--bfile", prefix, "--out", output, "--write-snpset", "--threads", 1]
        )
        assert code == 1, f"{name}: expected runtime exit 1, got {code}"
        console = (work / f"{name}.console").read_text(encoding="utf-8")
        assert "cannot open the file [" in console, console
    expect_error(
        "extract_snp_with_region",
        [*fastbat_gene, "--bfile", prefix, "--extract-snp", "rs1", "--extract-region-snp", "rs2", 50, "--threads", 1],
    )
    expect_error(
        "region_window_zero", [*fastbat_set, "--bfile", prefix, "--extract-region-bp", 1, 2000, 0, "--threads", 1]
    )
    expect_error(
        "region_window_above_ceiling",
        [*fastbat_gene, "--bfile", prefix, "--exclude-region-bp", 1, 2000, 100001, "--threads", 1],
    )
    expect_error(
        "region_chromosome_above_ceiling",
        [*mbat_gene, "--bfile", prefix, "--extract-region-bp", 101, 2000, 50, "--threads", 1],
    )
    expect_error(
        "region_windows_differ",
        [
            *fastbat_set,
            "--bfile",
            prefix,
            "--extract-region-snp",
            "rs1",
            50,
            "--exclude-region-bp",
            1,
            2000,
            60,
            "--threads",
            1,
        ],
    )
    expect_error("acat_rejects_extract_snp", [*acat, "--extract-snp", "rs1"])

    # Runtime analysis failures keep the legacy diagnostics and exit code 1.
    mismatched = work / "mismatched.ma"
    mismatched.write_text("SNP A1 A2 freq b se p N\nrsAbsent A G 0.3 0.1 0.01 1e-6 500\n", encoding="utf-8")
    runtime_out = Path(work) / "runtime_no_matching_snp"
    code = run_next(
        gcta,
        work,
        "runtime_no_matching_snp",
        ["fastbat", "gene", mismatched, genes, "--bfile", prefix, "--out", runtime_out, "--threads", 1],
    )
    assert code == 1, f"runtime error: expected exit 1, got {code}"
    assert Path(f"{runtime_out}.log").exists(), "runtime error did not create the log"
    console = (work / "runtime_no_matching_snp.console").read_text(encoding="utf-8")
    assert "none of the SNPs in the GWAS summary data" in console, console

    # ACAT runtime failure: an unrecognized chromosome exits 1 without the
    # normal log (ACAT prints its diagnostics to the console only).
    bad_genes = acat_work / "bad_chrom_genes.txt"
    bad_genes.write_text("M 100 200 BAD\n", encoding="utf-8")
    bad_out = acat_work / "invalid_chromosome.csv"
    bad_code = run_next(
        gcta,
        work,
        "acat_invalid_chromosome",
        ["acat", "--gene-list", bad_genes, "--snp-list", acat_snps, "--out", bad_out],
    )
    assert bad_code == 1, f"ACAT invalid chromosome: expected exit 1, got {bad_code}"
    assert not Path(f"{bad_out}.log").exists(), "ACAT runtime failure created a normal log"
    assert not bad_out.exists(), "ACAT runtime failure wrote an output file"
    console = (work / "acat_invalid_chromosome.console").read_text(encoding="utf-8")
    assert "error, chrom M not recognized." in console, console

    print("Passed typed bat error matrix")


def main():
    parser = argparse.ArgumentParser(description="GCTA new-CLI BAT/ACAT regression matrix")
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
        "artifacts": check_artifacts,
        "errors": check_errors,
    }
    checks[args.scenario](args.gcta, work)
    print(f"Passed new-CLI BAT scenario: {args.scenario}")


if __name__ == "__main__":
    main()
