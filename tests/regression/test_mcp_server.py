#!/usr/bin/env python3

"""Smoke and argv regression tests for the GCTA MCP server.

The MCP server at `mcp/server.py` drives the typed GCTA CLI
(``gcta <command> [options]``).  Raw ``--flag`` spellings are still translated
by the binary, but this MCP server emits typed commands only, so this
test has two jobs:

1. Capture the argv of every analysis tool and check it against the typed
   grammar transcribed from ``src/cli/*Cli.cpp`` and the binary's own
   ``<command> --help`` output: no retired raw flags, no unknown flags, and
   paths with spaces kept as one argv element.
2. Run representative tools end to end against the built binary so a semantic
   drift (wrong subcommand, missing option) fails even when the flag names
   look plausible.

The `mcp` package is optional for this test: when it is not installed in the
system Python, `mcp.server.fastmcp` is stubbed so the server module can be
loaded without the FastMCP runtime.
"""

import argparse
import importlib.util
import json
import shutil
import sys
import types
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SERVER_PATH = REPO_ROOT / "mcp" / "server.py"

# Raw-flag spellings of the retired CLI.  This list is independent of the one
# in server.py so a weakened server-side guard cannot hide a regression.
RETIRED_FLAGS = frozenset(
    {
        "--HEreg",
        "--HEreg-bivar",
        "--acat",
        "--bfile2",
        "--cojo-collinear",
        "--cojo-cond",
        "--cojo-file",
        "--cojo-forward",
        "--cojo-backward",
        "--cojo-gc",
        "--cojo-joint",
        "--cojo-p",
        "--cojo-slct",
        "--cojo-sblup",
        "--cojo-top-SNPs",
        "--cojo-wind",
        "--ecojo",
        "--fastBAT",
        "--fastBAT-gene-list",
        "--fastBAT-ld-cutoff",
        "--fastBAT-set-list",
        "--fastBAT-wind",
        "--fastGWA",
        "--fastGWA-lr",
        "--fastGWA-mlm",
        "--fastGWA-mlm-exact",
        "--freq",
        "--freq-v1",
        "--freqx",
        "--fst",
        "--gsmr-direction",
        "--gsmr-file",
        "--gsmr-snp-min",
        "--ld-max-rsq",
        "--ld-pruning",
        "--ld-rsq-cutoff",
        "--ld-score",
        "--ld-score-multi",
        "--ld-score-region",
        "--ld-wind",
        "--make-bed",
        "--make-erm",
        "--make-erm-alg",
        "--make-erm-gz",
        "--make-grm",
        "--make-grm-alg",
        "--make-grm-d",
        "--make-grm-gz",
        "--make-grm-inbred",
        "--make-grm-xchr",
        "--mgrm-bin",
        "--mgrm-gz",
        "--mlma",
        "--mlma-loco",
        "--mlma-no-adj-covar",
        "--mtcojo-bxy",
        "--mtcojo-file",
        "--pca",
        "--recode",
        "--recode-nomiss",
        "--recode-std",
        "--recode-transposed",
        "--reml",
        "--reml-bivar",
        "--reml-bivar-no-constrain",
        "--reml-bivar-nocove",
        "--reml-bivar-prevalence",
        "--reml-est-fix",
        "--reml-maxit",
        "--reml-no-constrain",
        "--reml-no-lrt",
        "--reml-pred-rand",
        "--reml-priors",
        "--reml-priors-var",
        "--save-ram",
        "--simu-causal-loci",
        "--simu-cc",
        "--simu-eff-mod",
        "--simu-hsq",
        "--simu-k",
        "--simu-qt",
        "--simu-rep",
        "--simu-seed",
        "--sum-geno-x",
        "--thread-num",
    }
)

# Flags accepted by each typed command, transcribed from src/cli/*Cli.cpp and
# the binary's `<command> --help`.  A tool that emits a flag outside its set
# fails here even if the flag exists on another command family.
TYPED_FLAGS = {
    ("grm", "build"): {
        "algorithm",
        "autosome",
        "autosome-num",
        "bfile",
        "bgen",
        "bpfile",
        "chr",
        "dc",
        "dominance",
        "dosage-beagle",
        "dosage-call",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "extract",
        "f3-diagonal",
        "geno",
        "hard-call-thresh",
        "imput-rsq",
        "inbred",
        "info",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "mbgen",
        "mbpfile",
        "mpfile",
        "out",
        "output-format",
        "part",
        "pfile",
        "rm-high-ld",
        "remove",
        "sample",
        "sparse-cutoff",
        "subpopulation-file",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "update-sex",
        "verbose",
        "xchr",
        "xchr-dc",
    },
    ("grm", "pca"): {
        "grm",
        "grm-cutoff",
        "input-format",
        "keep",
        "mgrm",
        "out",
        "remove",
        "threads",
        "verbose",
    },
    ("reml", "univariate"): {
        "algorithm",
        "allow-no-converge",
        "amzvc",
        "bending",
        "covar",
        "cvblup",
        "dc",
        "diag-adj",
        "diag-mul",
        "diag-one",
        "est-fix",
        "est-fix-varcov",
        "fixed-var",
        "force-converge",
        "grm",
        "grm-adj",
        "grm-cutoff",
        "gxe",
        "gxqe",
        "input-format",
        "inversion",
        "keep",
        "lrt",
        "maxit",
        "mgrm",
        "mpheno",
        "no-constrain",
        "no-lrt",
        "out",
        "pheno",
        "pred-rand",
        "prevalence",
        "priors",
        "priors-var",
        "qcovar",
        "remove",
        "res-diag",
        "threads",
        "update-sex",
        "verbose",
        "within-family",
    },
    ("reml", "bivariate"): {
        "algorithm",
        "allow-no-converge",
        "amzvc",
        "covar",
        "cvblup",
        "dc",
        "diag-adj",
        "diag-mul",
        "est-fix",
        "est-fix-varcov",
        "fixed-correlation",
        "fixed-var",
        "force-converge",
        "grm",
        "grm-adj",
        "grm-cutoff",
        "ignore-residual-covariance",
        "input-format",
        "inversion",
        "keep",
        "maxit",
        "mgrm",
        "no-constrain",
        "no-correlation-constrain",
        "out",
        "pheno",
        "pred-rand",
        "prevalence",
        "priors",
        "priors-var",
        "qcovar",
        "remove",
        "threads",
        "update-sex",
        "verbose",
    },
    ("he", "univariate"): {
        "grm",
        "keep",
        "mgrm",
        "mpheno",
        "out",
        "pheno",
        "remove",
        "threads",
        "verbose",
    },
    ("he", "bivariate"): {
        "grm",
        "keep",
        "mgrm",
        "out",
        "pheno",
        "remove",
        "threads",
        "verbose",
    },
    ("mlma", "model"): {
        "algorithm",
        "allow-no-converge",
        "amzvc",
        "autosome",
        "bfile",
        "chr",
        "covar",
        "diag-adj",
        "diag-mul",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "extract",
        "fixed-var",
        "force-converge",
        "grm",
        "imput-rsq",
        "inbred",
        "input-format",
        "inversion",
        "keep",
        "maf",
        "maxit",
        "max-maf",
        "mbfile",
        "mgrm",
        "mpheno",
        "no-adjust-covariates",
        "no-constrain",
        "out",
        "pheno",
        "priors",
        "priors-var",
        "qcovar",
        "remove",
        "subtract-grm",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
        "within-family",
    },
    ("data", "make-bed"): {
        "autosome",
        "autosome-num",
        "bfile",
        "bgen",
        "bim",
        "chr",
        "dc",
        "dosage-beagle",
        "dosage-call",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "exclude-region-bp",
        "exclude-region-snp",
        "exclude-snp",
        "extract",
        "extract-region-bp",
        "extract-region-snp",
        "extract-snp",
        "fam",
        "hard-call-thresh",
        "imput-rsq",
        "info",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "mbgen",
        "mpheno",
        "out",
        "pheno",
        "remove",
        "sample",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "update-sex",
        "verbose",
    },
    ("data", "freq"): {
        "autosome",
        "autosome-num",
        "bfile",
        "bgen",
        "bim",
        "bpfile",
        "chr",
        "dc",
        "dosage-call",
        "exclude",
        "extract",
        "fam",
        "geno",
        "hard-call-thresh",
        "info",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "mbgen",
        "mbpfile",
        "mpfile",
        "mpheno",
        "out",
        "pfile",
        "pheno",
        "remove",
        "sample",
        "threads",
        "update-freq",
        "update-ref-allele",
        "update-sex",
        "verbose",
    },
    ("fastgwa", "lr"): {
        "autosome",
        "autosome-num",
        "bfile",
        "bgen",
        "bpfile",
        "chr",
        "covar",
        "covar-maxlevel",
        "dc",
        "dosage-call",
        "envir",
        "exclude",
        "extract",
        "geno",
        "grid-size",
        "hard-call-thresh",
        "info",
        "joint-covar",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "mbgen",
        "mbpfile",
        "model-only",
        "mpfile",
        "mpheno",
        "nofilter",
        "no-sandwich",
        "optimal-rho",
        "out",
        "pfile",
        "pheno",
        "qcovar",
        "rcovar",
        "remove",
        "sample",
        "save-bin",
        "save-pheno",
        "seed",
        "test-covar",
        "threads",
        "update-freq",
        "update-ref-allele",
        "update-sex",
        "verbose",
    },
    ("fastgwa", "mlm"): {
        "autosome",
        "autosome-num",
        "bfile",
        "bgen",
        "bpfile",
        "c-inf",
        "c-inf-no-filter",
        "chr",
        "covar",
        "covar-maxlevel",
        "dc",
        "dosage-call",
        "envir",
        "est-vg",
        "exclude",
        "extract",
        "force-gwa",
        "ge",
        "geno",
        "grid-size",
        "grm-sparse",
        "h2-limit",
        "hard-call-thresh",
        "info",
        "joint-covar",
        "keep",
        "load-inv",
        "maf",
        "max-maf",
        "mbfile",
        "mbgen",
        "mbpfile",
        "model-only",
        "mpfile",
        "mpheno",
        "nofilter",
        "no-sandwich",
        "optimal-rho",
        "out",
        "pfile",
        "pheno",
        "qcovar",
        "rcovar",
        "rel-only",
        "reml-detail",
        "remove",
        "sample",
        "save-bin",
        "save-pheno",
        "save-residual",
        "seed",
        "test-covar",
        "threads",
        "update-freq",
        "update-ref-allele",
        "update-sex",
        "verbose",
    },
    ("ld", "prune"): {
        "autosome",
        "autosome-num",
        "bfile",
        "chr",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "extract",
        "imput-rsq",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("ld", "score"): {
        "adjust",
        "autosome",
        "autosome-num",
        "bfile",
        "chr",
        "dominance",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "extract",
        "imput-rsq",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "rsq-cutoff",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("simu", "qt"): {
        "autosome",
        "autosome-num",
        "bfile",
        "causal",
        "chr",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "effect-model",
        "em-bayes-b",
        "exclude",
        "extract",
        "hsq",
        "imput-rsq",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "output-causal",
        "remove",
        "rep",
        "seed",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
    },
    ("simu", "cc"): {
        "autosome",
        "autosome-num",
        "bfile",
        "causal",
        "chr",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "effect-model",
        "em-bayes-b",
        "exclude",
        "extract",
        "hsq",
        "imput-rsq",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "output-causal",
        "prevalence",
        "remove",
        "rep",
        "seed",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
    },
    ("cojo", "select"): {
        "autosome",
        "bfile",
        "chr",
        "collinearity",
        "conditional-output-p",
        "exclude",
        "extract",
        "genomic-control",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "method",
        "out",
        "p-cutoff",
        "remove",
        "summary-file",
        "threads",
        "top-snps",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("cojo", "joint"): {
        "autosome",
        "bfile",
        "chr",
        "collinearity",
        "exclude",
        "extract",
        "genomic-control",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "summary-file",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("cojo", "cond"): {
        "autosome",
        "bfile",
        "chr",
        "collinearity",
        "conditional-output-p",
        "exclude",
        "extract",
        "genomic-control",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "summary-file",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("cojo", "sblup"): {
        "autosome",
        "bfile",
        "chr",
        "exclude",
        "extract",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "summary-file",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "window-kb",
    },
    ("fastbat", "gene"): {
        "autosome",
        "bfile",
        "chr",
        "exclude",
        "extract",
        "genomic-control",
        "keep",
        "ld-cutoff",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "window-kb",
        "write-snpset",
    },
    ("fastbat", "set"): {
        "autosome",
        "bfile",
        "chr",
        "exclude",
        "extract",
        "genomic-control",
        "keep",
        "ld-cutoff",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "write-snpset",
    },
    ("gsmr",): {
        "autosome",
        "bfile",
        "chr",
        "clump-kb",
        "clump-r2",
        "diff-freq",
        "direction",
        "effect-plot",
        "exclude",
        "extract",
        "gsmr2-beta",
        "gsmr-ld-fdr",
        "gwas-thresh",
        "heidi-thresh",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "ref-ld-chr",
        "remove",
        "sample-overlap",
        "snp-min",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "w-ld-chr",
    },
    ("mtcojo",): {
        "autosome",
        "bfile",
        "bxy-file",
        "chr",
        "clump-kb",
        "clump-r2",
        "diff-freq",
        "exclude",
        "extract",
        "gsmr2-beta",
        "gsmr-ld-fdr",
        "gwas-thresh",
        "heidi-thresh",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "ref-ld-chr",
        "remove",
        "snp-min",
        "threads",
        "update-freq",
        "update-ref-allele",
        "verbose",
        "w-ld-chr",
    },
    ("fst",): {
        "autosome",
        "bfile",
        "chr",
        "dosage-beagle",
        "dosage-mach",
        "dosage-mach-gz",
        "exclude",
        "extract",
        "imput-rsq",
        "keep",
        "maf",
        "max-maf",
        "mbfile",
        "out",
        "remove",
        "sub-popu",
        "threads",
        "update-freq",
        "update-imput-rsq",
        "update-ref-allele",
        "verbose",
    },
    ("acat",): {
        "gene-list",
        "max-maf",
        "min-mac",
        "out",
        "snp-list",
        "wind",
    },
}

SUBCOMMAND_FAMILIES = {"grm", "reml", "he", "mlma", "data", "fastgwa", "ld", "simu", "fastbat", "cojo"}

# These actions share one CLI11 registration block in src/cli, so they expose
# the same flag set as the action spelled out above.
TYPED_FLAGS[("mlma", "loco")] = TYPED_FLAGS[("mlma", "model")]
TYPED_FLAGS[("fastgwa", "exact")] = TYPED_FLAGS[("fastgwa", "mlm")]
TYPED_FLAGS[("fastgwa", "binary")] = TYPED_FLAGS[("fastgwa", "mlm")]


def load_server():
    """Load server.py, stubbing mcp.server.fastmcp when the package is absent."""
    try:
        import mcp.server.fastmcp  # noqa: F401
    except ImportError:
        package = types.ModuleType("mcp")
        server = types.ModuleType("mcp.server")
        fastmcp = types.ModuleType("mcp.server.fastmcp")

        class _StubFastMCP:
            def __init__(self, name):
                self.name = name

            def tool(self):
                def register(func):
                    return func

                return register

            def run(self):
                raise AssertionError("the test must not start the MCP server")

        fastmcp.FastMCP = _StubFastMCP
        package.server = server
        server.fastmcp = fastmcp
        sys.modules["mcp"] = package
        sys.modules["mcp.server"] = server
        sys.modules["mcp.server.fastmcp"] = fastmcp

    spec = importlib.util.spec_from_file_location("gcta_mcp_server", SERVER_PATH)
    assert spec is not None and spec.loader is not None, f"cannot load {SERVER_PATH}"
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class Recorder:
    """Stand-in for the executor that records one argv and fakes success."""

    def __init__(self):
        self.calls = []

    def __call__(self, argv, work_dir=None):
        self.calls.append((list(argv), work_dir))
        return {
            "exit_code": 0,
            "stdout": "",
            "stderr": "",
            "argv": list(argv),
            "command": " ".join(argv),
            "work_dir": work_dir,
        }


def capture(server, func, *args, **kwargs):
    """Call a tool with a recording executor and return its argv."""
    recorder = Recorder()
    original = server._executor.execute
    server._executor.execute = recorder
    try:
        func(*args, **kwargs)
    finally:
        server._executor.execute = original
    assert len(recorder.calls) == 1, f"{func.__name__} made {len(recorder.calls)} calls"
    return recorder.calls[0][0]


def command_key(argv):
    assert argv, "empty argv"
    if argv[0] in SUBCOMMAND_FAMILIES:
        assert len(argv) > 1, f"missing action for {argv[0]}"
        return (argv[0], argv[1])
    return (argv[0],)


def assert_typed(argv):
    """Check one captured argv against the typed command grammar."""
    assert isinstance(argv, list), f"argv is not a list: {type(argv)}"
    assert argv and all(isinstance(token, str) and token != "" for token in argv), f"bad argv: {argv}"
    key = command_key(argv)
    allowed = TYPED_FLAGS.get(key)
    assert allowed is not None, f"unknown typed command path {key} in {argv}"
    for token in argv:
        assert token not in RETIRED_FLAGS, f"{key}: retired raw flag {token} in {argv}"
        if token.startswith("--"):
            name = token[2:]
            assert name in allowed, f"{key}: unexpected option {token} in {argv}"
    return key


def option_values(argv, flag):
    """Return every value following ``flag`` in argv."""
    values = []
    for index, token in enumerate(argv[:-1]):
        if token == flag:
            values.append(argv[index + 1])
    return values


def require_option(argv, flag, value):
    assert value in option_values(argv, flag), f"missing '{flag} {value}' in {argv}"


def assert_spaced_path(argv, path):
    assert path in argv, f"spaced path {path!r} was not kept as one argv element: {argv}"
    assert not any(path in token and token != path for token in argv), f"spaced path {path!r} was split: {argv}"


def error_of(server, func, *args, **kwargs):
    recorder = Recorder()
    original = server._executor.execute
    server._executor.execute = recorder
    try:
        payload = json.loads(func(*args, **kwargs))
    finally:
        server._executor.execute = original
    assert recorder.calls == [], f"{func.__name__} executed despite an invalid request"
    assert "error" in payload, f"expected an error payload, got {payload}"
    return payload["error"]


def test_build_args(server):
    """The helper keeps every argument separate and rejects raw spellings."""
    argv = server._build_args(
        ["grm", "build", "--bfile", "input dir/test"],
        maf=0.01,
        autosome=True,
        missing=None,
        empty="",
        disabled=False,
        threads=4,
        priors=[0.5, 0.3],
    )
    assert argv == [
        "grm",
        "build",
        "--bfile",
        "input dir/test",
        "--maf",
        "0.01",
        "--autosome",
        "--threads",
        "4",
        "--priors",
        "0.5",
        "0.3",
    ], argv
    assert server._parse_out_prefix(["--out", "out dir/grm", "--threads", "2"]) == "out dir/grm"
    assert server._parse_out_prefix(["grm", "build"]) == "gcta"
    try:
        server._build_args(["grm", "build", "--thread-num", "2"])
    except ValueError as error:
        assert "--thread-num" in str(error)
    else:
        raise AssertionError("_build_args accepted the retired --thread-num spelling")
    try:
        server._build_args(["reml", "--reml"])
    except ValueError as error:
        assert "--reml" in str(error)
    else:
        raise AssertionError("_build_args accepted the retired --reml spelling")


def test_argv_construction(server):
    """Every analysis tool emits a typed argv with spaced paths intact."""
    spaced = "/tmp/gcta mcp data/test"

    grm = capture(
        server,
        server.gcta_make_grm,
        bfile=spaced,
        out="out dir/grm",
        maf=0.01,
        max_maf=0.5,
        threads=4,
        chr_filter=2,
        autosome=True,
        extract="snp list.txt",
        exclude="exclude list.txt",
        keep="keep list.txt",
        remove="remove list.txt",
        algorithm=1,
        dominance=True,
    )
    assert assert_typed(grm) == ("grm", "build")
    assert grm[:2] == ["grm", "build"]
    require_option(grm, "--bfile", spaced)
    require_option(grm, "--out", "out dir/grm")
    require_option(grm, "--threads", "4")
    require_option(grm, "--algorithm", "1")
    require_option(grm, "--chr", "2")
    require_option(grm, "--extract", "snp list.txt")
    assert "--dominance" in grm
    assert "--autosome" in grm
    assert_spaced_path(grm, spaced)

    reml = capture(
        server,
        server.gcta_reml,
        grm="grm dir/test grm",
        pheno="pheno dir/test.phen",
        out="out dir/reml",
        qcovar="covar dir/q.txt",
        covar="covar dir/c.txt",
        mpheno=2,
        threads=3,
        priors="0.5 0.3",
        priors_var="0.4 0.6",
        maxit=50,
        prevalence=0.1,
        no_constrain=True,
        no_lrt=True,
        pred_rand=True,
        est_fix=True,
        grm_cutoff=0.05,
        gxe="env dir/e.txt",
    )
    assert assert_typed(reml) == ("reml", "univariate")
    require_option(reml, "--grm", "grm dir/test grm")
    require_option(reml, "--priors", "0.5")
    require_option(reml, "--priors-var", "0.4")
    require_option(reml, "--maxit", "50")
    require_option(reml, "--mpheno", "2")
    for flag in ("--no-constrain", "--no-lrt", "--pred-rand", "--est-fix"):
        assert flag in reml, f"missing {flag} in {reml}"
    assert_spaced_path(reml, "grm dir/test grm")

    bivariate = capture(
        server,
        server.gcta_bivariate_reml,
        grm=spaced,
        pheno="two traits.phen",
        out="out dir/bireml",
        trait1=1,
        trait2=2,
        prevalence="0.1 0.2",
        ignore_residual_covariance=True,
        no_correlation_constrain=True,
        threads=2,
    )
    assert assert_typed(bivariate) == ("reml", "bivariate")
    assert bivariate[2:4] == ["1", "2"], bivariate
    require_option(bivariate, "--prevalence", "0.1")
    assert "--ignore-residual-covariance" in bivariate
    assert "--no-correlation-constrain" in bivariate
    assert_spaced_path(bivariate, spaced)

    hereg = capture(
        server,
        server.gcta_hereg,
        grm=spaced,
        pheno="pheno dir/test.phen",
        out="out dir/he",
        mpheno=1,
        threads=2,
    )
    assert assert_typed(hereg) == ("he", "univariate")
    require_option(hereg, "--mpheno", "1")
    assert_spaced_path(hereg, spaced)

    pca = capture(server, server.gcta_pca, grm=spaced, out="out dir/pca", pcs=5, threads=2)
    assert assert_typed(pca) == ("grm", "pca")
    assert pca[2] == "5", pca
    assert_spaced_path(pca, spaced)

    mlma = capture(
        server,
        server.gcta_mlma,
        bfile=spaced,
        pheno="pheno dir/test.phen",
        out="out dir/mlma",
        grm="grm dir/snp grm",
        loco=True,
        qcovar="covar dir/q.txt",
        covar="covar dir/c.txt",
        mpheno=1,
        threads=2,
        maxit=80,
        maf=0.01,
    )
    assert assert_typed(mlma) == ("mlma", "loco")
    require_option(mlma, "--maxit", "80")
    require_option(mlma, "--grm", "grm dir/snp grm")
    assert_spaced_path(mlma, spaced)

    cojo_select = capture(
        server,
        server.gcta_cojo,
        summary_file="summary dir/gwas.ma",
        bfile=spaced,
        out="out dir/cojo",
        method="forward",
        p_cutoff=1e-6,
        window_kb=5000,
        collinearity=0.8,
        genomic_control="auto",
        conditional_output_p=0.01,
        threads=2,
    )
    assert assert_typed(cojo_select) == ("cojo", "select")
    require_option(cojo_select, "--method", "forward")
    require_option(cojo_select, "--summary-file", "summary dir/gwas.ma")
    require_option(cojo_select, "--p-cutoff", "1e-06")
    require_option(cojo_select, "--window-kb", "5000")
    require_option(cojo_select, "--genomic-control", "auto")
    assert_spaced_path(cojo_select, "summary dir/gwas.ma")

    # The typed select action rejects --top-snps together with --p-cutoff.
    cojo_top = capture(
        server,
        server.gcta_cojo,
        summary_file="gwas.ma",
        bfile=spaced,
        out="cojo_top",
        method="select",
        top_snps=10,
    )
    assert assert_typed(cojo_top) == ("cojo", "select")
    require_option(cojo_top, "--top-snps", "10")
    assert "--p-cutoff" not in cojo_top, cojo_top

    cojo_joint = capture(
        server,
        server.gcta_cojo,
        summary_file="gwas.ma",
        bfile=spaced,
        out="cojo_joint",
        method="joint",
        window_kb=1000,
    )
    assert assert_typed(cojo_joint) == ("cojo", "joint")
    assert "1e-06" not in cojo_joint

    cojo_cond = capture(
        server,
        server.gcta_cojo,
        summary_file="gwas.ma",
        bfile=spaced,
        out="cojo_cond",
        method="cond",
        cond_snplist="snp list.txt",
        conditional_output_p=0.05,
    )
    assert assert_typed(cojo_cond) == ("cojo", "cond")
    assert cojo_cond[2] == "snp list.txt", cojo_cond

    cojo_sblup = capture(
        server,
        server.gcta_cojo,
        summary_file="gwas.ma",
        bfile=spaced,
        out="cojo_sblup",
        method="sblup",
        sblup_lambda=0.5,
        window_kb=1000,
    )
    assert assert_typed(cojo_sblup) == ("cojo", "sblup")
    assert cojo_sblup[2] == "0.5", cojo_sblup
    assert "--collinearity" not in cojo_sblup

    gsmr = capture(
        server,
        server.gcta_gsmr,
        bfile=spaced,
        exposure_list="exposure list.txt",
        outcome_list="outcome list.txt",
        out="out dir/gsmr",
        direction=2,
        gsmr2_beta=True,
        snp_min=10,
        gwas_thresh=5e-8,
        clump_kb=10000,
        clump_r2=0.05,
        heidi_thresh="0.01 0.05",
        diff_freq=0.2,
        ref_ld_chr="ld dir",
        w_ld_chr="ld dir",
        sample_overlap=0,
        effect_plot=True,
        threads=2,
    )
    assert assert_typed(gsmr) == ("gsmr",)
    assert gsmr[1:3] == ["exposure list.txt", "outcome list.txt"], gsmr
    require_option(gsmr, "--direction", "2")
    require_option(gsmr, "--snp-min", "10")
    require_option(gsmr, "--heidi-thresh", "0.01")
    require_option(gsmr, "--ref-ld-chr", "ld dir")
    require_option(gsmr, "--sample-overlap", "0")
    assert_spaced_path(gsmr, "exposure list.txt")

    mtcojo = capture(
        server,
        server.gcta_mtcojo,
        bfile=spaced,
        trait_list="trait list.txt",
        ref_ld_chr="ld dir",
        w_ld_chr="ld dir",
        out="out dir/mtcojo",
        bxy_file="bxy file.txt",
        gsmr2_beta=True,
        diff_freq=0.2,
        gsmr_ld_fdr=0.05,
        threads=2,
    )
    assert assert_typed(mtcojo) == ("mtcojo",)
    assert mtcojo[1] == "trait list.txt", mtcojo
    require_option(mtcojo, "--bxy-file", "bxy file.txt")
    require_option(mtcojo, "--ref-ld-chr", "ld dir")

    fastgwa_lr = capture(
        server,
        server.gcta_fastgwa,
        bfile=spaced,
        pheno="pheno dir/test.phen",
        out="out dir/fastgwa",
        method="lr",
        qcovar="covar dir/q.txt",
        covar="covar dir/c.txt",
        mpheno=1,
        maf=0.01,
        autosome_num=22,
        threads=2,
    )
    assert assert_typed(fastgwa_lr) == ("fastgwa", "lr")
    assert "--grm-sparse" not in fastgwa_lr
    require_option(fastgwa_lr, "--autosome-num", "22")
    assert_spaced_path(fastgwa_lr, spaced)

    fastgwa_mlm = capture(
        server,
        server.gcta_fastgwa,
        bfile=spaced,
        pheno="pheno dir/test.phen",
        out="out dir/fastgwa_mlm",
        method="fastGWA-mlm",
        grm_sparse="sparse grm dir/test",
        threads=2,
    )
    assert assert_typed(fastgwa_mlm) == ("fastgwa", "mlm")
    require_option(fastgwa_mlm, "--grm-sparse", "sparse grm dir/test")

    fastbat_gene = capture(
        server,
        server.gcta_fastbat,
        bfile=spaced,
        summary_file="summary dir/gwas.ma",
        out="out dir/fastbat",
        mode="gene",
        gene_list="gene list.txt",
        window_kb=50,
        ld_cutoff=0.9,
        genomic_control="1.1",
        write_snpset=True,
        maf=0.01,
        threads=2,
    )
    assert assert_typed(fastbat_gene) == ("fastbat", "gene")
    assert fastbat_gene[2:4] == ["summary dir/gwas.ma", "gene list.txt"], fastbat_gene
    require_option(fastbat_gene, "--window-kb", "50")
    require_option(fastbat_gene, "--ld-cutoff", "0.9")
    require_option(fastbat_gene, "--genomic-control", "1.1")
    assert "--write-snpset" in fastbat_gene

    fastbat_set = capture(
        server,
        server.gcta_fastbat,
        bfile=spaced,
        summary_file="gwas.ma",
        out="fastbat_set",
        mode="set",
        set_list="set list.txt",
        ld_cutoff=0.5,
        maf=0.01,
        threads=2,
    )
    assert assert_typed(fastbat_set) == ("fastbat", "set")
    assert fastbat_set[2:4] == ["gwas.ma", "set list.txt"], fastbat_set
    assert "--window-kb" not in fastbat_set

    simu_qt = capture(
        server,
        server.gcta_simu_qt,
        bfile=spaced,
        causal="causal loci.txt",
        out="out dir/simu_qt",
        hsq=0.5,
        rep=3,
        seed=1234,
        effect_model=1,
        em_bayes_b=True,
        maf=0.01,
        threads=2,
    )
    assert assert_typed(simu_qt) == ("simu", "qt")
    require_option(simu_qt, "--causal", "causal loci.txt")
    require_option(simu_qt, "--hsq", "0.5")
    require_option(simu_qt, "--rep", "3")
    require_option(simu_qt, "--seed", "1234")
    require_option(simu_qt, "--effect-model", "1")
    assert "--em-bayes-b" in simu_qt

    simu_cc = capture(
        server,
        server.gcta_simu_cc,
        bfile=spaced,
        causal="causal loci.txt",
        cases=100,
        controls=200,
        out="out dir/simu_cc",
        hsq=0.3,
        prevalence=0.05,
        seed=1234,
        threads=2,
    )
    assert assert_typed(simu_cc) == ("simu", "cc")
    assert simu_cc[2:4] == ["100", "200"], simu_cc
    require_option(simu_cc, "--prevalence", "0.05")

    fst = capture(
        server, server.gcta_fst, bfile=spaced, sub_popu="pop ulation.txt", out="out dir/fst", threads=2, maf=0.01
    )
    assert assert_typed(fst) == ("fst",)
    require_option(fst, "--sub-popu", "pop ulation.txt")
    assert_spaced_path(fst, "pop ulation.txt")

    make_bed = capture(
        server,
        server.gcta_make_bed,
        bfile=spaced,
        out="out dir/bed",
        maf=0.05,
        max_maf=0.5,
        threads=2,
        extract="snp list.txt",
        exclude="exclude list.txt",
        keep="keep list.txt",
        remove="remove list.txt",
        chr_filter=1,
        autosome=True,
        autosome_num=22,
    )
    assert assert_typed(make_bed) == ("data", "make-bed")
    require_option(make_bed, "--chr", "1")
    require_option(make_bed, "--autosome-num", "22")
    assert "--autosome" in make_bed
    assert_spaced_path(make_bed, spaced)

    ld_pruning = capture(
        server,
        server.gcta_ld_pruning,
        bfile=spaced,
        rsq=0.2,
        out="out dir/prune",
        window_kb=1000,
        maf=0.01,
        threads=2,
    )
    assert assert_typed(ld_pruning) == ("ld", "prune")
    assert ld_pruning[2] == "0.2", ld_pruning
    require_option(ld_pruning, "--window-kb", "1000")
    assert_spaced_path(ld_pruning, spaced)

    ld_score = capture(
        server,
        server.gcta_ld_score,
        bfile=spaced,
        out="out dir/ldscore",
        window_kb=1000,
        rsq_cutoff=0.01,
        adjust=True,
        dominance=True,
        maf=0.01,
        threads=2,
    )
    assert assert_typed(ld_score) == ("ld", "score")
    require_option(ld_score, "--rsq-cutoff", "0.01")
    assert "--adjust" in ld_score
    assert "--dominance" in ld_score

    acat = capture(
        server,
        server.gcta_acat,
        gene_list="gene list.txt",
        snp_list="snp list.txt",
        out="acat results.csv",
        max_maf=0.01,
        min_mac=20,
        wind=1000,
    )
    assert assert_typed(acat) == ("acat",)
    require_option(acat, "--gene-list", "gene list.txt")
    require_option(acat, "--snp-list", "snp list.txt")
    require_option(acat, "--out", "acat results.csv")
    require_option(acat, "--wind", "1000")
    assert "--threads" not in acat

    raw = capture(
        server,
        server.gcta_run,
        args='grm build --bfile "data dir/test" --out "out dir/grm" --threads 2',
    )
    assert raw == ["grm", "build", "--bfile", "data dir/test", "--out", "out dir/grm", "--threads", "2"], raw
    assert assert_typed(raw) == ("grm", "build")

    empty = json.loads(server.gcta_run("   "))
    assert "error" in empty

    # gcta_check must exercise `gcta --help` rather than only stat the file.
    server.GCTA_BINARY_PATH = sys.executable
    server._executor.binary_path = sys.executable
    check = json.loads(server.gcta_check())
    assert check["help_command"] == f"{sys.executable} --help", check
    assert "binary_exists" in check


def test_invalid_requests(server):
    """Structurally impossible requests fail before the binary is spawned."""
    errors = [
        error_of(server, server.gcta_cojo, summary_file="gwas.ma", bfile="test", method="cond"),
        error_of(server, server.gcta_cojo, summary_file="gwas.ma", bfile="test", method="sblup"),
        error_of(server, server.gcta_cojo, summary_file="gwas.ma", bfile="test", method="nope"),
        error_of(server, server.gcta_fastgwa, bfile="test", pheno="test.phen", method="mlm"),
        error_of(server, server.gcta_fastgwa, bfile="test", pheno="test.phen", method="nope"),
        error_of(server, server.gcta_fastbat, bfile="test", summary_file="gwas.ma", mode="gene"),
        error_of(server, server.gcta_fastbat, bfile="test", summary_file="gwas.ma", mode="set"),
        error_of(server, server.gcta_fastbat, bfile="test", summary_file="gwas.ma", mode="nope"),
    ]
    assert any("cond_snplist" in error for error in errors)
    assert any("grm_sparse" in error for error in errors)


def read_result(payload):
    result = json.loads(payload)
    assert "error" not in result, result
    assert result["success"], result
    assert "--thread-num" not in result["command"], result["command"]
    return result


def test_smoke(server, gcta, data, work):
    """Run representative tools end to end against the built binary."""
    legacy = data / "gcta_legacy"
    source_prefix = legacy / "test"
    assert (source_prefix.with_suffix(".bed")).is_file(), f"missing test data under {legacy}"

    work.mkdir(parents=True, exist_ok=True)
    server.GCTA_BINARY_PATH = str(gcta)
    server.GCTA_WORK_DIR = str(work)
    server._executor.binary_path = str(gcta)
    server._executor.work_dir = str(work)
    server._executor.timeout = 600

    check = json.loads(server.gcta_check())
    assert check["binary_exists"], check
    assert check["help_exit_code"] == 0, check
    assert any("typed command tree" in line for line in check["checks"]), check

    # Spaced directories exercise the argv list end to end, not only in the
    # recorder-based tests above.
    spaced_data = work / "data dir"
    spaced_data.mkdir(exist_ok=True)
    (work / "out dir").mkdir(exist_ok=True)
    for suffix in (".bed", ".bim", ".fam", ".phen"):
        shutil.copyfile(source_prefix.with_suffix(suffix), spaced_data / f"test{suffix}")
    spaced_prefix = spaced_data / "test"

    grm = read_result(server.gcta_make_grm(bfile=str(spaced_prefix), out="out dir/grm", maf=0.05, threads=2))
    assert grm["exit_code"] == 0, grm
    assert (work / "out dir" / "grm.grm.id").is_file(), grm["output_files"]

    reml = read_result(
        server.gcta_reml(grm="out dir/grm", pheno=str(spaced_prefix) + ".phen", out="out dir/reml", threads=2)
    )
    hsq = work / "out dir" / "reml.hsq"
    assert hsq.is_file(), reml["output_files"]
    assert "V(G)/Vp" in hsq.read_text(encoding="utf-8")

    bed = read_result(
        server.gcta_make_bed(bfile=str(spaced_prefix), out="smoke_bed", maf=0.05, chr_filter=1, threads=2)
    )
    for suffix in (".bed", ".bim", ".fam"):
        assert (work / f"smoke_bed{suffix}").is_file(), bed["output_files"]

    ld_score = read_result(server.gcta_ld_score(bfile=str(spaced_prefix), out="smoke_ld", window_kb=1000, threads=2))
    assert (work / "smoke_ld.score.ld").is_file(), ld_score["output_files"]

    # shlex.split() is POSIX-style, so spell the path with forward slashes for
    # the arbitrary-argument tool.
    run_prefix = spaced_prefix.as_posix()
    freq = read_result(server.gcta_run(f'data freq --bfile "{run_prefix}" --out smoke_freq'))
    assert (work / "smoke_freq.frq").is_file(), freq["output_files"]

    # A stale typed command is rejected with exit code 2, not silently parsed.
    stale = json.loads(server.gcta_run(f'grm build --bfile "{run_prefix}" --out stale --thread-num 2'))
    assert stale["exit_code"] != 0, stale
    assert "thread-num" in (stale["stderr"] + stale["stdout"] + stale["log_content"]), stale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcta", required=True, help="gcta binary under test")
    parser.add_argument("--data", required=True, help="tests/data directory")
    parser.add_argument("--work", required=True, help="scratch working directory")
    parser.add_argument("--scenario", default="smoke", help="scenario name (only 'smoke' is used)")
    parser.add_argument("--reference", default=None, help="accepted for parity; unused")
    args = parser.parse_args()

    if args.scenario != "smoke":
        raise SystemExit(f"unknown scenario {args.scenario!r}; only 'smoke' is registered")

    gcta = Path(args.gcta).resolve()
    if not gcta.is_file():
        raise SystemExit(f"gcta binary not found: {gcta}")

    server = load_server()
    test_build_args(server)
    test_argv_construction(server)
    test_invalid_requests(server)
    test_smoke(server, gcta, Path(args.data).resolve(), Path(args.work).resolve())
    print("PASS: mcp server argv and end-to-end smoke tests")


if __name__ == "__main__":
    main()
