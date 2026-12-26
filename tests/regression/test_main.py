#!/usr/bin/env python3

"""Typed-entry contract regression tests.

The typed command tree is the only entry point: the root help exits 0 with
the version banner but without starting an analysis or a log, and unknown
words - retired subcommand words and every raw --flag spelling - exit 2
before any parsing, leaving no artifacts. A direct typed run must still
produce the historical artifacts; when the pinned legacy reference is
configured, its raw spelling of the smoke row is compared byte for byte as
the historical oracle.
"""

import argparse
import os
import subprocess
from pathlib import Path

from gcta_runner import run_gcta

SCENARIOS = ("contract",)

EXPECTED_LEGACY_RAW_FLAGS = tuple(
    """
--HEreg --HEreg-bivar --acat --autosome --autosome-num --bfile --bgen --bim --blup-snp --bpfile
--burden --c-inf --c-inf-no-filter --cg --chr --clump-kb --clump-r2 --cojo-backward
--cojo-collinear --cojo-cond --cojo-file --cojo-forward --cojo-gc --cojo-joint --cojo-p
--cojo-sblup --cojo-slct --cojo-stepwise --cojo-top-SNPs --cojo-wind --covar --covar-maxlevel
--cutoff-detail --cv-threshold --cvblup --dc --device --diff-freq --dominance --dosage-beagle
--dosage-call --dosage-mach --dosage-mach-gz --e-cor --ecojo --ecojo-blup --ecojo-collinear
--ecojo-p --ecojo-slct --effect-plot --efile --envir --est-vg --exclude --exclude-region-bp
--exclude-region-snp --exclude-snp --extract --extract-region-bp --extract-region-snp
--extract-snp --fam --fastBAT --fastBAT-gene-list --fastBAT-ld-cutoff --fastBAT-seg
--fastBAT-set-list --fastBAT-wind --fastBAT-write-snpset --fastGWA-lr --fastGWA-mlm
--fastGWA-mlm-binary --fastGWA-mlm-exact --force-gwa --freq --freq-v1 --freqx --fst --ge
--gencall --gene-list --geno --gpu-id --grid-size --grm --grm-adj --grm-align --grm-bin
--grm-cutoff --grm-cutoff-v1 --grm-gz --grm-singleton --grm-sparse --gsmr-direction --gsmr-file
--gsmr-ld-fdr --gsmr-snp --gsmr-snp-min --gsmr-so --gsmr2-beta --gwas-adj-pc --gwas-adj-pc-wind
--gwas-thresh --gxe --gxqe --h2-limit --hapmap-genet-dst --hard-call-thresh --heidi-thresh --ibc
--ibc-all --imput-rsq --info --inv-t1 --joint-covar --keep --ld --ld-file --ld-i --ld-matrix
--ld-max-rsq --ld-pruning --ld-pruning-wind --ld-rsq-cutoff --ld-score --ld-score-adj
--ld-score-multi --ld-score-region --ld-sig --ld-wind --ldlt --llt --load-inv --load-model
--lscg --mBAT-combo --mBAT-gene-list --mBAT-print-all-p --mBAT-set-list --mBAT-svd-gamma
--mBAT-wind --mBAT-write-snpset --maf --make-bK --make-bK-sparse --make-bed --make-erm
--make-erm-alg --make-erm-gz --make-grm --make-grm-alg --make-grm-bin --make-grm-d
--make-grm-d-bin --make-grm-d-gz --make-grm-d-part --make-grm-d-v1 --make-grm-f3 --make-grm-gz
--make-grm-inbred --make-grm-inbred-bin --make-grm-inbred-gz --make-grm-part --make-grm-v1
--make-grm-wt-wind --make-grm-xchr --make-grm-xchr-bin --make-grm-xchr-gz --make-grm-xchr-part
--max-maf --mbfile --mbgen --mbpfile --mgrm --mgrm-bin --mgrm-gz --min-mac --mlma --mlma-loco
--mlma-no-adj-covar --mlma-no-preadj-covar --mlma-subtract-grm --model-only --mpfile --mpheno
--mtcojo-bxy --mtcojo-file --noSandwich --nofilter --optimal-rho --out --paa --pardiso
--pc-loading --pca --pfile --pheno --prevalence --project-loading --qcovar --r --r2 --raw-files
--raw-summary --rcovar --recode --recode-nomiss --recode-std --recodet --ref-ld-chr --rel-only
--reml --reml-alg --reml-allow-no-converge --reml-amzvc --reml-bending --reml-bivar
--reml-bivar-lrt-rg --reml-bivar-no-constrain --reml-bivar-nocove --reml-bivar-prevalence
--reml-detail --reml-diag-mul --reml-diag-one --reml-diagV-adj --reml-est-fix
--reml-est-fix-varcov --reml-fixed-var --reml-force-converge --reml-inv-mtd --reml-lrt
--reml-maxit --reml-no-constrain --reml-no-lrt --reml-pred-rand --reml-priors --reml-priors-var
--reml-res-diag --reml-wfam --remove --restrict-output-pC --rm-high-ld --sample --save-bin
--save-fastGWA-mlm-residual --save-inv --save-pheno --seed --set-list --simu-causal-loci
--simu-cc --simu-eff-mod --simu-embayesb --simu-hsq --simu-k --simu-ouput-causal --simu-qt
--simu-rep --simu-seed --snp-list --sparse-cutoff --sub-popu --subtract-grm --sum-geno-x
--tao-start --tcg --test-covar --thread-num --threads --unify-grm --update-freq
--update-imput-rsq --update-ref-allele --update-sex --verbose --w-ld-chr --wind
    """.split()
)
COMPATIBILITY_NOOP_FLAGS = (
    "--bfile2",
    "--cojo-actual-geno",
    "--gwa-no-constrain",
    "--ld-step",
    "--no-marker",
    "--noblas",
    "--num-vec",
    "--reml-bendV",
    "--save-ram",
    "--ssq",
    "--trace-exact",
)
UNSUPPORTED_LEGACY_FLAGS = (
    "--bed",
    "--clump-p1",
    "--dosage",
    "--fastGWA",
    "--fastGWA-gram",
    "--gsmr-alg",
    "--heidi-snp",
)


def invoke(gcta, work, name, arguments):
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
    return result


def expect_error(gcta, work, name, arguments, diagnostic, expected_code=None):
    result = invoke(gcta, work, name, arguments)
    if expected_code is None:
        assert result.returncode != 0, f"Invalid options unexpectedly succeeded: {name}"
    else:
        assert result.returncode == expected_code, (
            f"{name} exited with {result.returncode}, expected {expected_code}:\n{result.stdout}"
        )
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"


def expect_usage_error(gcta, work, name, arguments, diagnostic):
    """A top-level usage error: exit 2 with the version banner, but no analysis start and no log file."""
    directory = work / name
    result = invoke(gcta, directory, name, arguments)
    assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
    assert diagnostic in result.stdout, f"Missing diagnostic {diagnostic!r}:\n{result.stdout}"
    assert result.stdout.startswith("*"), f"{name} lost the version banner:\n{result.stdout}"
    assert "Analysis started" not in result.stdout, f"{name} printed the analysis banner:\n{result.stdout}"
    assert "Hostname:" not in result.stdout, f"{name} printed the analysis hostname:\n{result.stdout}"
    logs = list(directory.glob("*.log"))
    assert not logs, f"{name} created log files: {logs}"


def check_root_help(gcta, work):
    legacy_note = (
        "Legacy raw --flag invocations (e.g., 'gcta --bfile data --make-grm --out out')\n"
        "are also accepted and translated to the equivalent subcommand automatically."
    )
    raw_heading = "Legacy raw flags:\n"
    noop_heading = "Compatibility no-ops (accepted and ignored):\n"
    doc_line = "See https://yanglab.westlake.edu.cn/software/gcta/ for the full documentation.\n"
    help_outputs = []
    for name, flag in (("root_help", "--help"), ("root_help_short", "-h")):
        directory = work / name
        result = invoke(gcta, directory, name, [flag])
        assert result.returncode == 0, f"{flag}: expected exit 0, got {result.returncode}:\n{result.stdout}"
        assert "Usage: gcta <command> [options]" in result.stdout, result.stdout
        assert legacy_note in result.stdout, f"{flag} changed the legacy invocation note:\n{result.stdout}"
        help_outputs.append(result.stdout)
        note_pos = result.stdout.find(legacy_note)
        raw_pos = result.stdout.find(raw_heading)
        doc_pos = result.stdout.find(doc_line)
        assert -1 < note_pos < raw_pos < doc_pos, (
            f"{flag} legacy raw flag section is missing or out of order:\n{result.stdout}"
        )
        assert result.stdout.find(legacy_note + "\n\n" + raw_heading) == note_pos, (
            f"{flag} raw legacy flag section does not immediately follow the legacy note"
        )
        assert result.stdout.find(raw_heading, raw_pos + 1) == -1
        assert noop_heading not in result.stdout, f"{flag} still shows the compatibility no-op section"
        assert "Compatibility no-ops" not in result.stdout
        raw_body = result.stdout[raw_pos + len(raw_heading) : doc_pos]
        for line in raw_body.splitlines():
            if line:
                assert len(line) <= 80 and line.startswith("  ") and "  " not in line[2:], (
                    f"{flag} malformed legacy flag help line: {line!r}"
                )
        raw_tokens = raw_body.split()
        assert tuple(raw_tokens) == EXPECTED_LEGACY_RAW_FLAGS, f"{flag} raw legacy flag tokens differ"
        assert len(raw_tokens) == 277
        assert raw_tokens == sorted(set(raw_tokens)), f"{flag} raw flags not sorted and unique: {raw_tokens}"
        assert set(raw_tokens).isdisjoint(COMPATIBILITY_NOOP_FLAGS), (
            f"{flag} compatibility no-op flags leaked into raw help list"
        )
        assert set(raw_tokens).isdisjoint(UNSUPPORTED_LEGACY_FLAGS), (
            f"{flag} unsupported flags leaked into raw help list"
        )
        assert "\x1b" not in result.stdout, f"{flag} emitted ANSI to redirected output:\n{result.stdout!r}"
        assert "cojo select|joint" in result.stdout, result.stdout
        assert "reml univariate" in result.stdout, result.stdout
        assert "erm --efile <expression-file>" in result.stdout, result.stdout
        assert "erm gz" not in result.stdout, result.stdout
        assert "test-covar" in result.stdout, result.stdout
        assert "-V, --version" in result.stdout, result.stdout
        assert "Analysis started" not in result.stdout, f"{flag} printed the analysis banner:\n{result.stdout}"
        assert "Hostname:" not in result.stdout, f"{flag} printed the analysis hostname:\n{result.stdout}"
        assert "Genome-wide Complex Trait Analysis (GCTA)" in result.stdout, (
            f"{flag} lost the version banner:\n{result.stdout}"
        )
        logs = list(directory.glob("*.log"))
        assert not logs, f"{flag} created log files: {logs}"
    assert help_outputs[0] == help_outputs[1], "--help and -h root help output differs"


def check_version(gcta, work):
    """--version and -V print one script-friendly line, without banner or log."""
    for name, flag in (("version", "--version"), ("version_short", "-V")):
        directory = work / name
        result = invoke(gcta, directory, name, [flag])
        assert result.returncode == 0, f"{flag}: expected exit 0, got {result.returncode}:\n{result.stdout}"
        lines = result.stdout.splitlines()
        assert len(lines) == 1, f"{flag}: expected exactly one line:\n{result.stdout}"
        assert lines[0].startswith("gcta ") and len(lines[0].split()) == 2, (
            f"{flag}: unexpected version line: {lines[0]}"
        )
        assert "Genome-wide Complex Trait Analysis" not in result.stdout, f"{flag} printed the banner"
        logs = list(directory.glob("*.log"))
        assert not logs, f"{flag} created log files: {logs}"


def check_legacy_compat_smoke(gcta, work, toy, reference=None):
    """Legacy raw --flag invocations translate to typed commands and match byte-for-byte."""
    directory = work / "legacy_compat_ibc"
    legacy = run_gcta(
        gcta,
        directory,
        "ibc_legacy_compat",
        ["--bfile", toy, "--ibc"],
        threads=1,
        thread_flag="--thread-num",
    )
    typed = run_gcta(
        gcta,
        directory,
        "ibc_typed_cmp",
        ["ibc", "--bfile", toy],
        threads=1,
        thread_flag="--threads",
    )
    assert legacy.with_suffix(".ibc").read_bytes() == typed.with_suffix(".ibc").read_bytes(), (
        "Legacy-compat --ibc output differs from typed ibc output"
    )
    if reference:
        ref = run_gcta(reference, directory, "ibc_ref", ["--bfile", toy, "--ibc"], threads=1)
        assert legacy.with_suffix(".ibc").read_bytes() == ref.with_suffix(".ibc").read_bytes(), (
            "Legacy-compat --ibc output differs from pinned reference"
        )

    # Typo on a non-flag command word still gets a nearest-command suggestion.
    typo_dir = work / "typo_hint"
    result = invoke(gcta, typo_dir, "typo_hint", ["fastgaw", "lr", "--bfile", toy])
    assert result.returncode == 2, f"typo hint exited with {result.returncode}:\n{result.stdout}"
    assert "Error: unknown command 'fastgaw'" in result.stdout, result.stdout
    assert "Did you mean 'gcta fastgwa'?" in result.stdout, result.stdout
    logs = list(typo_dir.glob("*.log"))
    assert not logs, f"typo hint created log files: {logs}"


def check_typed_smoke(gcta, work, toy, reference=None):
    """A direct top-level typed run must produce the historical artifacts."""
    directory = work / "smoke_ibc"
    typed = run_gcta(
        gcta,
        directory,
        "ibc_typed",
        ["ibc", "--bfile", toy],
        threads=1,
        thread_flag="--threads",
    )
    console = typed.with_suffix(".console").read_text(encoding="utf-8")
    assert console.splitlines()[0].startswith("*"), f"the run banner must open the console:\n{console}"
    assert "Analysis started" in console, f"the run banner is missing from the console:\n{console}"
    assert "Genome-wide Complex Trait Analysis (GCTA)" in console, f"the run banner is missing:\n{console}"
    log = typed.with_suffix(".log").read_text(encoding="utf-8")
    assert "Genome-wide Complex Trait Analysis" not in log, f"the banner reached {typed}.log"
    if reference:
        raw = run_gcta(reference, directory, "ibc_raw", ["--bfile", toy, "--ibc"], threads=1)
        assert typed.with_suffix(".ibc").read_bytes() == raw.with_suffix(".ibc").read_bytes(), (
            "Typed ibc artifacts differ from the pinned reference run"
        )
    else:
        print("SKIP: typed_ibc_reference: no GCTA_LEGACY_REFERENCE; legacy-side comparison not run")


def check_thread_fallback(gcta, work, toy):
    """Without --threads a run takes OMP_NUM_THREADS; non-numeric or out-of-int values fall back to one thread."""
    for value in ("not-a-number", "3000000000"):
        name = "non_numeric_threads" if not value.isdigit() else "out_of_range_threads"
        directory = work / name
        directory.mkdir(parents=True, exist_ok=True)
        output = directory / "ibc"
        environment = os.environ.copy()
        environment["OMP_NUM_THREADS"] = value
        result = subprocess.run(
            [str(Path(gcta).resolve()), "ibc", "--bfile", str(toy), "--out", str(output)],
            cwd=directory,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=30,
            check=False,
        )
        (directory / f"{name}.console").write_text(result.stdout, encoding="utf-8")
        assert result.returncode == 0, f"OMP_NUM_THREADS={value} ended the run:\n{result.stdout}"
        assert Path(f"{output}.ibc").exists(), f"OMP_NUM_THREADS={value} left no result:\n{result.stdout}"


def main():
    parser = argparse.ArgumentParser(description="GCTA top-level option regression tests")
    parser.add_argument("--gcta", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument(
        "--reference",
        default=os.environ.get("GCTA_LEGACY_REFERENCE"),
        help="pinned legacy reference binary for the historical raw spelling of the smoke row; "
        "when omitted, that comparison is skipped with an explicit notice",
    )
    args = parser.parse_args()
    work = Path(args.work).resolve()
    toy = Path(args.data).resolve() / "gcta_legacy" / "toy"
    output = work / "result"

    check_root_help(args.gcta, work)
    check_version(args.gcta, work)
    expect_usage_error(
        args.gcta,
        work,
        "no_arguments",
        [],
        "Error: gcta requires a command; run gcta --help for the top-level commands",
    )
    expect_usage_error(args.gcta, work, "unknown_command", ["not-an-option"], "Error: unknown command 'not-an-option'")
    expect_usage_error(args.gcta, work, "retired_next", ["next"], "Error: unknown command 'next'")
    expect_usage_error(
        args.gcta,
        work,
        "retired_next_family",
        ["next", "cojo", "select"],
        "Error: unknown command 'next'",
    )
    # Retired legacy subcommand words are unknown commands now: exit 2 with
    # no artifacts (no log, no output files) beside the console capture.
    for name, word in (("greml_word", "greml"), ("make_grm_word", "make-grm"), ("pca_word", "pca")):
        expect_usage_error(args.gcta, work, name, [word], "unknown command")

    # Legacy raw --flag invocations now route through the compatibility
    # translator; verify both valid legacy execution and invalid raw-flag
    # rejections (still exit 2 before opening a log).
    check_legacy_compat_smoke(args.gcta, work, toy, args.reference)

    # Invalid raw --flag spellings must still exit 2 before opening a log.
    raw_cases = (
        ("duplicate_option", ["--freq", "--freq"]),
        ("empty_out", ["--out"]),
        ("bad_thread_num", ["--thread-num", "bad", "--out", output]),
        ("multiple_thread_num", ["--thread-num", "1", "2", "--out", output]),
        ("bad_threads", ["--threads", "bad", "--out", output]),
        ("multiple_threads", ["--threads", "1", "2", "--out", output]),
        ("multiple_mains", ["--bfile", toy, "--make-grm", "--freq", "--out", output]),
    )
    for name, arguments in raw_cases:
        directory = work / name
        result = invoke(args.gcta, directory, name, arguments)
        assert result.returncode == 2, f"{name} exited with {result.returncode}, expected 2:\n{result.stdout}"
        logs = list(directory.glob("*.log"))
        assert not logs, f"{name} created log files: {logs}"

    check_typed_smoke(args.gcta, work, toy, args.reference)
    check_thread_fallback(args.gcta, work, toy)

    print("Passed typed-entry contract regression scenario")


if __name__ == "__main__":
    main()
