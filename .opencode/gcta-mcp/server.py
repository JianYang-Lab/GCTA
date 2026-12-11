#!/usr/bin/env python3
"""
MCP Server for GCTA (Genome-wide Complex Trait Analysis).

Exposes all GCTA functionality through MCP tools so that AI assistants
like Claude, Codex, and opencode can run GCTA analyses via natural language.

Every analysis tool drives the typed CLI of the current binary:

    gcta64 <command> [options]

Local tools (`gcta_help`, `gcta_list_files`, `gcta_read_file`) do not invoke
the binary, and `gcta_check` only runs `gcta64 --help`. The retired raw-flag
spelling (``gcta64 --bfile ... --make-grm ...``) is no longer accepted by the
binary, so analysis tools build a typed argv list instead of concatenating an
option string.

Usage:
    python server.py

Configuration via environment variables:
    GCTA_BINARY_PATH  Path to the GCTA binary. Defaults to
                      build/Release/gcta64 in the source tree, or ../gcta
                      relative to this script in a release package.
    GCTA_WORK_DIR     Working directory for GCTA data files
                      (default: source or release package root)
    GCTA_TIMEOUT      Execution timeout in seconds (default: 3600)
"""

import glob
import json
import os
import shlex
import subprocess
import sys

from mcp.server.fastmcp import FastMCP

# ============================================================================
# Configuration
# ============================================================================

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_PKG_ROOT = os.path.dirname(_SCRIPT_DIR)
_IS_SOURCE_TREE = os.path.basename(_PKG_ROOT) == ".opencode"
_SOURCE_ROOT = os.path.dirname(_PKG_ROOT) if _IS_SOURCE_TREE else _PKG_ROOT
_DEFAULT_BINARY = (
    os.path.join(_SOURCE_ROOT, "build", "Release", "gcta64") if _IS_SOURCE_TREE else os.path.join(_PKG_ROOT, "gcta")
)

GCTA_BINARY_PATH = os.environ.get("GCTA_BINARY_PATH", _DEFAULT_BINARY)
GCTA_WORK_DIR = os.environ.get("GCTA_WORK_DIR", _SOURCE_ROOT)
GCTA_TIMEOUT = int(os.environ.get("GCTA_TIMEOUT", "3600"))


# ============================================================================
# Execution wrapper
# ============================================================================


class GCTAExecutor:
    """Handles execution of GCTA binary via subprocess."""

    def __init__(self, binary_path, work_dir, timeout):
        self.binary_path = binary_path
        self.work_dir = work_dir
        self.timeout = timeout

    def execute(self, argv: list[str], work_dir: str = None) -> dict:
        """Execute GCTA with the given typed argv list.

        ``argv`` is the argument vector after the binary name, already split
        into one element per argument.  It is never re-split, so paths that
        contain spaces stay intact.
        """
        if not isinstance(argv, (list, tuple)):
            raise TypeError("argv must be a list of command-line arguments")
        wd = os.path.abspath(work_dir or self.work_dir)
        cmd = [self.binary_path, *argv]
        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                cwd=wd,
                timeout=self.timeout,
            )
            return {
                "exit_code": result.returncode,
                "stdout": result.stdout,
                "stderr": result.stderr,
                "argv": list(argv),
                "command": shlex.join(cmd),
                "work_dir": wd,
            }
        except subprocess.TimeoutExpired:
            return {"error": f"GCTA execution timed out after {self.timeout}s"}
        except FileNotFoundError:
            if not os.path.exists(self.binary_path):
                return {"error": f"GCTA binary not found at {self.binary_path}"}
            return {"error": f"Working directory not found: {wd}"}
        except Exception as e:
            return {"error": str(e)}


# ============================================================================
# Helper functions
# ============================================================================


def _parse_out_prefix(argv: list[str]) -> str:
    """Parse the --out value from argv; return default if absent."""
    for i, token in enumerate(argv[:-1]):
        if token == "--out":
            return argv[i + 1]
    return "gcta"


def _read_log_file(work_dir: str, out_prefix: str) -> str:
    """Read the GCTA .log file if it exists."""
    log_path = os.path.join(work_dir, out_prefix + ".log")
    if os.path.exists(log_path):
        try:
            with open(log_path, "r", errors="replace") as f:
                return f.read()
        except Exception:
            return ""
    return ""


def _list_output_files(work_dir: str, out_prefix: str) -> list:
    """List output files matching the out prefix."""
    files = []
    pattern = os.path.join(work_dir, out_prefix + "*")
    for f in sorted(glob.glob(pattern)):
        files.append(
            {
                "file": os.path.relpath(f, work_dir),
                "size_bytes": os.path.getsize(f),
            }
        )
    return files


def _format_result(exec_result: dict, work_dir: str, out_prefix: str) -> str:
    """Format the execution result as a JSON string."""
    if "error" in exec_result:
        return json.dumps({"error": exec_result["error"]}, indent=2)

    log_content = _read_log_file(work_dir, out_prefix)
    output_files = _list_output_files(work_dir, out_prefix)

    result = {
        "exit_code": exec_result["exit_code"],
        "success": exec_result["exit_code"] == 0,
        "command": exec_result["command"],
        "argv": exec_result.get("argv", []),
        "work_dir": work_dir,
        "out_prefix": out_prefix,
        "stdout": exec_result["stdout"][-5000:] if exec_result["stdout"] else "",
        "stderr": exec_result["stderr"][-5000:] if exec_result["stderr"] else "",
        "log_content": log_content[-8000:] if log_content else "",
        "output_files": output_files,
    }
    return json.dumps(result, indent=2, ensure_ascii=False)


# Raw-flag spellings of the retired CLI.  The typed command tree rejects them,
# and `_build_args` refuses to emit them so a stale tool cannot silently drift
# back to the old interface.  Command words (e.g. "make-bed") are not flags
# and are allowed.
_RETIRED_RAW_FLAGS = frozenset(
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


def _build_args(base: list[str], **kwargs) -> list[str]:
    """Build a typed GCTA argv list from a base list and keyword arguments.

    ``base`` holds the command words and required flags + values (e.g.
    ``["grm", "build", "--bfile", bfile, "--out", out]``).

    Keyword arguments whose value is:
      - ``None`` or ``""``  -> skipped
      - ``False``           -> skipped (boolean flags are added only when True)
      - ``True``            -> added as a bare flag (``--flag``)
      - a list or tuple     -> added as ``--flag value1 value2 ...``
      - any other value     -> added as ``--flag value``

    Every argument stays a separate list element, so paths with spaces are
    preserved intact.  Retired raw-flag spellings raise ``ValueError`` instead
    of reaching the binary.
    """
    argv = [str(part) for part in base]
    for key, val in kwargs.items():
        if val is None or val == "" or val is False:
            continue
        flag = "--" + key.replace("_", "-")
        if val is True:
            argv.append(flag)
        elif isinstance(val, (list, tuple)):
            argv.append(flag)
            argv.extend(str(item) for item in val)
        else:
            argv.extend([flag, str(val)])
    retired = sorted(set(argv) & _RETIRED_RAW_FLAGS)
    if retired:
        raise ValueError(f"retired raw-flag spelling(s) in typed argv: {', '.join(retired)}")
    return argv


def _values(text: str):
    """Split a whitespace-separated option value list into argv tokens."""
    tokens = text.split()
    return tokens or None


def _run_argv(argv: list[str], work_dir: str) -> str:
    """Execute one typed argv and format the result."""
    wd = os.path.abspath(work_dir or GCTA_WORK_DIR)
    out_prefix = _parse_out_prefix(argv)
    result = _executor.execute(argv, wd)
    return _format_result(result, wd, out_prefix)


# ============================================================================
# Create MCP server
# ============================================================================

mcp = FastMCP("gcta-mcp")

_executor = GCTAExecutor(
    binary_path=GCTA_BINARY_PATH,
    work_dir=GCTA_WORK_DIR,
    timeout=GCTA_TIMEOUT,
)


# ============================================================================
# Core tools
# ============================================================================


@mcp.tool()
def gcta_run(args: str, work_dir: str = "") -> str:
    """Execute GCTA with arbitrary typed command-line arguments.

    This is the most flexible tool — it gives full access to every typed
    command and option.  Pass everything that would appear after ``gcta64``
    on the command line.  The string is split with shell quoting rules, so
    wrap paths that contain spaces in quotes.

    Examples:
        args = "grm build --bfile test --out test_grm --threads 4"
        args = "reml univariate --grm test_grm --pheno test.phen --out test_reml"
        args = "mlma loco --bfile test --grm test_grm --pheno test.phen --out test_mlma"
        args = "gcta64 --help" is written as args = "--help"

    Args:
        args: Typed arguments (everything after the binary name).
        work_dir: Working directory for GCTA.  Defaults to GCTA_WORK_DIR.
                  All input/output file paths are relative to this directory.

    Returns:
        JSON with exit_code, stdout, stderr, log_content, output_files.
    """
    argv = shlex.split(args)
    if not argv:
        return json.dumps(
            {"error": "No arguments given; pass a typed command such as 'grm build --bfile test --out grm'"},
            indent=2,
        )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_help(topic: str = "all") -> str:
    """Get comprehensive documentation about the typed GCTA command tree.

    Args:
        topic: One of:
            "all"             - Overview of all analyses (default)
            "data"            - Data input, management, and filtering
            "grm"             - Genetic Relationship Matrix (GRM) construction
            "reml"            - REML / GREML variance component estimation
            "bivariate_reml"  - Bivariate REML analysis
            "hereg"           - Haseman-Elston regression
            "pca"             - Principal component analysis
            "mlma"            - Mixed linear model association (MLMA / MLMA-LOCO)
            "cojo"            - Conditional and joint analysis (COJO)
            "gsmr"            - GSMR Mendelian randomization
            "mtcojo"          - Multi-trait COJO
            "fastgwa"         - fastGWA genome-wide association
            "fastbat"         - fastBAT gene-based test
            "simulation"      - Phenotype simulation
            "ld"              - LD pruning, LD score regression
            "fst"             - Fst population differentiation
            "expression"      - Expression data analysis (erm, ecojo)
            "acat"            - ACAT gene-based test
            "options"         - Full list of all typed commands and options

    Returns:
        Documentation string for the requested topic.
    """
    docs = _get_help_docs()
    topic = topic.lower().strip()
    if topic in docs:
        return docs[topic]
    elif topic == "all":
        return docs["all"]
    else:
        available = ", ".join(sorted(docs.keys()))
        return f"Unknown topic '{topic}'. Available topics: {available}"


@mcp.tool()
def gcta_check() -> str:
    """Check if GCTA is properly configured and can be executed.

    Verifies:
      - GCTA binary exists at the configured path
      - Working directory exists and is writable
      - ``gcta64 --help`` runs and reports the typed command tree
      - Test data files are present

    Returns:
        JSON with configuration details and check results.
    """
    info = {
        "binary_path": GCTA_BINARY_PATH,
        "binary_exists": os.path.exists(GCTA_BINARY_PATH),
        "work_dir": GCTA_WORK_DIR,
        "work_dir_exists": os.path.exists(GCTA_WORK_DIR),
        "work_dir_writable": os.access(GCTA_WORK_DIR, os.W_OK) if os.path.exists(GCTA_WORK_DIR) else False,
        "timeout_seconds": GCTA_TIMEOUT,
        "help_command": f"{GCTA_BINARY_PATH} --help",
    }

    checks = []

    if not info["binary_exists"]:
        checks.append("FAIL: GCTA binary not found. Set GCTA_BINARY_PATH env var.")
    else:
        checks.append("OK: GCTA binary found.")
        help_work_dir = GCTA_WORK_DIR if os.path.isdir(GCTA_WORK_DIR) else os.getcwd()
        help_result = _executor.execute(["--help"], help_work_dir)
        if "error" in help_result:
            info["help_exit_code"] = None
            info["help_output"] = ""
            checks.append(f"FAIL: {help_result['error']}")
        else:
            help_output = (help_result["stdout"] or "") + (help_result["stderr"] or "")
            info["help_exit_code"] = help_result["exit_code"]
            info["help_output"] = help_output[-4000:]
            if help_result["exit_code"] != 0:
                checks.append(f"FAIL: 'gcta64 --help' exited with code {help_result['exit_code']}.")
            elif "Usage: gcta64 <command>" not in help_output:
                checks.append("FAIL: 'gcta64 --help' does not report the typed command tree; rebuild gcta64.")
            else:
                checks.append("OK: 'gcta64 --help' reports the typed command tree.")

    if not info["work_dir_exists"]:
        checks.append("FAIL: Working directory not found. Set GCTA_WORK_DIR env var.")
    else:
        checks.append("OK: Working directory exists.")
        if info["work_dir_writable"]:
            checks.append("OK: Working directory is writable.")
        else:
            checks.append("WARN: Working directory is not writable.")

    test_data_dir = GCTA_WORK_DIR
    test_files = ["test.bed", "test.bim", "test.fam", "test.phen"]
    missing = [f for f in test_files if not os.path.exists(os.path.join(test_data_dir, f))]
    if not missing:
        checks.append("OK: Test data files found in working directory.")
    else:
        checks.append(f"WARN: Missing test data files: {', '.join(missing)}")

    info["checks"] = checks
    return json.dumps(info, indent=2, ensure_ascii=False)


# ============================================================================
# GRM construction tools
# ============================================================================


@mcp.tool()
def gcta_make_grm(
    bfile: str,
    out: str = "gcta_grm",
    maf: float = 0.0,
    max_maf: float = 0.0,
    threads: int = 1,
    chr_filter: int = 0,
    autosome: bool = False,
    extract: str = "",
    exclude: str = "",
    keep: str = "",
    remove: str = "",
    algorithm: int = 0,
    dominance: bool = False,
    xchr: bool = False,
    inbred: bool = False,
    work_dir: str = "",
) -> str:
    """Construct a Genetic Relationship Matrix (GRM) from PLINK bed data.

    Runs ``gcta64 grm build``.  The GRM estimates pairwise genomic relatedness
    between individuals based on genome-wide SNPs and is the foundational step
    for most downstream GCTA analyses (REML, PCA, MLMA, etc.).

    Args:
        bfile: PLINK binary file prefix (e.g. "test" for test.bed/.bim/.fam).
        out: Output file prefix.  Produces {out}.grm.bin, {out}.grm.N.bin,
             {out}.grm.id.
        maf: Minor allele frequency filter (0 = no filter, typical: 0.01).
        max_maf: Maximum minor allele frequency filter (0 = no filter).
        threads: Number of CPU threads (``--threads``).
        chr_filter: Restrict to a specific chromosome (0 = no restriction).
        autosome: If True, restrict to autosomes.
        extract: File of SNP IDs to include.
        exclude: File of SNP IDs to exclude.
        keep: File of individuals to keep.
        remove: File of individuals to remove.
        algorithm: Standardization algorithm: 0 = VanRaden (default), 1 = Yang.
        dominance: If True, build the dominance relationship matrix.
        xchr: If True, build the X-chromosome GRM.
        inbred: If True, halve the diagonal for fully inbred samples.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = ["grm", "build", "--bfile", bfile, "--out", out, "--threads", str(threads)]
    if dominance:
        base.append("--dominance")
    if xchr:
        base.append("--xchr")
    if inbred:
        base.append("--inbred")
    argv = _build_args(
        base,
        algorithm=algorithm,
        maf=maf if maf > 0 else None,
        max_maf=max_maf if max_maf > 0 else None,
        chr=chr_filter if chr_filter > 0 else None,
        autosome=autosome,
        extract=extract or None,
        exclude=exclude or None,
        keep=keep or None,
        remove=remove or None,
    )
    return _run_argv(argv, work_dir)


# ============================================================================
# REML / GREML tools
# ============================================================================


@mcp.tool()
def gcta_reml(
    grm: str,
    pheno: str,
    out: str = "gcta_reml",
    qcovar: str = "",
    covar: str = "",
    mpheno: int = 1,
    threads: int = 1,
    priors: str = "",
    priors_var: str = "",
    maxit: int = 100,
    prevalence: float = -1.0,
    no_constrain: bool = False,
    no_lrt: bool = False,
    pred_rand: bool = False,
    est_fix: bool = False,
    grm_cutoff: float = -1.0,
    gxe: str = "",
    work_dir: str = "",
) -> str:
    """Run univariate REML analysis to estimate variance components (GREML).

    Runs ``gcta64 reml univariate``.  Estimates the proportion of phenotypic
    variance explained by all genome-wide SNPs (SNP-based heritability,
    h2_SNP) using Restricted Maximum Likelihood (REML).

    Args:
        grm: GRM file prefix (from gcta_make_grm).
        pheno: Phenotype file path.
        out: Output file prefix.  Produces {out}.hsq.
        qcovar: Quantitative covariate file.
        covar: Categorical covariate file.
        mpheno: Phenotype column number, 1-based (default 1).
        threads: Number of CPU threads (``--threads``).
        priors: Prior values of variance explained (space-separated).
        priors_var: Prior values of variance components (space-separated).
        maxit: Maximum REML iterations (default 100).
        prevalence: Disease prevalence for liability conversion (-1 = not used).
        no_constrain: If True, do not constrain variance components.
        no_lrt: If True, skip likelihood ratio test.
        pred_rand: If True, predict random effects (BLUP).
        est_fix: If True, estimate fixed effects.
        grm_cutoff: GRM cutoff for related pairs (-1 = no cutoff).
        gxe: GxE interaction file.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "reml",
        "univariate",
        "--grm",
        grm,
        "--pheno",
        pheno,
        "--out",
        out,
        "--threads",
        str(threads),
        "--maxit",
        str(maxit),
    ]
    argv = _build_args(
        base,
        mpheno=mpheno,
        qcovar=qcovar or None,
        covar=covar or None,
        priors=_values(priors),
        priors_var=_values(priors_var),
        prevalence=prevalence if 0 < prevalence < 1 else None,
        no_constrain=no_constrain,
        no_lrt=no_lrt,
        pred_rand=pred_rand,
        est_fix=est_fix,
        grm_cutoff=grm_cutoff if grm_cutoff >= 0 else None,
        gxe=gxe or None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_bivariate_reml(
    grm: str,
    pheno: str,
    out: str = "gcta_bireml",
    qcovar: str = "",
    covar: str = "",
    trait1: int = 1,
    trait2: int = 2,
    threads: int = 1,
    maxit: int = 100,
    prevalence: str = "",
    ignore_residual_covariance: bool = False,
    no_correlation_constrain: bool = False,
    grm_cutoff: float = -1.0,
    work_dir: str = "",
) -> str:
    """Run bivariate REML analysis to estimate genetic correlation (rg).

    Runs ``gcta64 reml bivariate <trait1> <trait2>``.  Estimates the genetic
    correlation between two traits using bivariate GREML.  Requires a phenotype
    file with at least two trait columns.

    Args:
        grm: GRM file prefix.
        pheno: Phenotype file (with at least 2 trait columns).
        out: Output prefix.  Produces {out}.hsq.
        qcovar: Quantitative covariate file.
        covar: Categorical covariate file.
        trait1: First phenotype column number, 1-based (default 1).
        trait2: Second phenotype column number, 1-based (default 2).
        threads: Number of CPU threads (``--threads``).
        maxit: Maximum REML iterations.
        prevalence: One or two disease prevalences (space-separated).
        ignore_residual_covariance: If True, drop the residual covariance.
        no_correlation_constrain: If True, drop the correlation constraint.
        grm_cutoff: GRM cutoff (-1 = no cutoff).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "reml",
        "bivariate",
        str(trait1),
        str(trait2),
        "--grm",
        grm,
        "--pheno",
        pheno,
        "--out",
        out,
        "--threads",
        str(threads),
        "--maxit",
        str(maxit),
    ]
    argv = _build_args(
        base,
        qcovar=qcovar or None,
        covar=covar or None,
        prevalence=_values(prevalence),
        ignore_residual_covariance=ignore_residual_covariance,
        no_correlation_constrain=no_correlation_constrain,
        grm_cutoff=grm_cutoff if grm_cutoff >= 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_hereg(
    grm: str,
    pheno: str,
    out: str = "gcta_hereg",
    mpheno: int = 1,
    threads: int = 1,
    keep: str = "",
    remove: str = "",
    work_dir: str = "",
) -> str:
    """Run univariate Haseman-Elston regression to estimate variance components.

    Runs ``gcta64 he univariate``.  HE regression is a method-of-moments
    estimator that is faster but less precise than REML.  The typed HE
    commands read binary GRM streams only and accept no covariate columns.

    Args:
        grm: GRM file prefix.
        pheno: Phenotype file path.
        out: Output prefix.
        mpheno: Phenotype column number, 1-based (default 1).
        threads: Number of CPU threads (``--threads``).
        keep: File of individuals to keep.
        remove: File of individuals to remove.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "he",
        "univariate",
        "--grm",
        grm,
        "--pheno",
        pheno,
        "--mpheno",
        str(mpheno),
        "--out",
        out,
        "--threads",
        str(threads),
    ]
    argv = _build_args(base, keep=keep or None, remove=remove or None)
    return _run_argv(argv, work_dir)


# ============================================================================
# PCA tools
# ============================================================================


@mcp.tool()
def gcta_pca(
    grm: str,
    out: str = "gcta_pca",
    pcs: int = 20,
    threads: int = 1,
    grm_cutoff: float = -1.0,
    work_dir: str = "",
) -> str:
    """Perform Principal Component Analysis (PCA) from a GRM.

    Runs ``gcta64 grm pca <pcs>``.  Computes principal components from the
    genetic relationship matrix to capture population structure.  Output
    eigenvalues and eigenvectors are saved in {out}.eigenval and
    {out}.eigenvec.

    Args:
        grm: GRM file prefix (from gcta_make_grm).
        out: Output file prefix.
        pcs: Number of principal components to output (default 20).
        threads: Number of CPU threads (``--threads``).
        grm_cutoff: Remove individuals above this relatedness cutoff
                    (-1 = no cutoff).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = ["grm", "pca", str(pcs), "--grm", grm, "--out", out, "--threads", str(threads)]
    argv = _build_args(base, grm_cutoff=grm_cutoff if grm_cutoff >= 0 else None)
    return _run_argv(argv, work_dir)


# ============================================================================
# Association analysis tools
# ============================================================================


@mcp.tool()
def gcta_mlma(
    bfile: str,
    pheno: str,
    out: str = "gcta_mlma",
    grm: str = "",
    loco: bool = False,
    qcovar: str = "",
    covar: str = "",
    mpheno: int = 1,
    threads: int = 1,
    maxit: int = 100,
    maf: float = 0.0,
    work_dir: str = "",
) -> str:
    """Run Mixed Linear Model Association (MLMA) analysis.

    Runs ``gcta64 mlma model`` or ``gcta64 mlma loco``.  Performs genome-wide
    association analysis using a linear mixed model that accounts for
    population structure via the GRM.

    Set ``loco=True`` to use the Leave-One-Chromosome-Out (LOCO) method, which
    is more computationally efficient for large datasets and requires at least
    two chromosomes in the data.

    Args:
        bfile: PLINK binary file prefix.
        pheno: Phenotype file path.
        out: Output file prefix.  Produces {out}.mlma (or .loco.mlma).
        grm: GRM file prefix (optional; the typed CLI builds an internal GRM
             from the genotypes when it is omitted).
        loco: If True, use MLMA-LOCO method.
        qcovar: Quantitative covariate file.
        covar: Categorical covariate file.
        mpheno: Phenotype column number, 1-based (default 1).
        threads: Number of CPU threads (``--threads``).
        maxit: Maximum REML iterations.
        maf: Minor allele frequency filter (0 = no filter).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "mlma",
        "loco" if loco else "model",
        "--bfile",
        bfile,
        "--pheno",
        pheno,
        "--out",
        out,
        "--threads",
        str(threads),
        "--maxit",
        str(maxit),
    ]
    argv = _build_args(
        base,
        grm=grm or None,
        qcovar=qcovar or None,
        covar=covar or None,
        mpheno=mpheno,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_cojo(
    summary_file: str,
    bfile: str,
    out: str = "gcta_cojo",
    method: str = "select",
    selection_method: str = "stepwise",
    p_cutoff: float = 5e-8,
    window_kb: int = 10000,
    collinearity: float = 0.9,
    cond_snplist: str = "",
    top_snps: int = 0,
    genomic_control: str = "",
    sblup_lambda: float = -1.0,
    conditional_output_p: float = -1.0,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Run Conditional and Joint (COJO) analysis of GWAS summary data.

    Runs one of the typed actions:
      ``cojo select`` | ``cojo joint`` | ``cojo cond <snp-list>`` |
      ``cojo sblup <lambda>``

    COJO performs stepwise selection, conditional analysis, or joint analysis
    of GWAS summary statistics, using an LD reference panel from PLINK bed data.

    Methods (``method``):
        "select"   - Model selection (see ``selection_method``)
        "stepwise" - Same as "select" with stepwise selection
        "forward"  - Same as "select" with forward selection
        "backward" - Same as "select" with backward selection
        "cond"     - Conditional analysis (condition on given SNPs)
        "joint"    - Joint analysis (all SNPs in one model)
        "sblup"    - SBLUP (summary-data BLUP)

    Args:
        summary_file: GWAS summary data file (.ma format) (``--summary-file``).
        bfile: PLINK binary file prefix (LD reference panel).
        out: Output file prefix.
        method: COJO action (see above).
        selection_method: Selection algorithm for the select action:
                          stepwise, forward or backward (default stepwise).
        p_cutoff: P-value threshold for selection (default 5e-8)
                  (``--p-cutoff``).
        window_kb: LD window size in Kb (default 10000) (``--window-kb``).
        collinearity: Collinearity threshold (default 0.9).
        cond_snplist: SNP list file for conditional analysis (positional
                      ``snp-list`` of ``cojo cond``).
        top_snps: Number of top SNPs to select (0 = no limit).
        genomic_control: "auto" or a finite value in [1, 10] ("" = not used).
        sblup_lambda: SHRINKAGE lambda for ``cojo sblup`` (required for sblup).
        conditional_output_p: Restrict the .cma.cojo output to p-values below
                              this threshold (-1 = no filter).
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    method = method.lower().strip()
    aliases = {
        "select": "select",
        "slct": "select",
        "stepwise": "select",
        "forward": "select",
        "backward": "select",
        "cond": "cond",
        "joint": "joint",
        "sblup": "sblup",
    }
    action = aliases.get(method)
    if action is None:
        return json.dumps(
            {"error": f"Unknown method '{method}'. Use: select, stepwise, forward, backward, cond, joint, sblup"},
            indent=2,
        )
    if method in ("forward", "backward"):
        selection_method = method

    base = ["cojo", action]
    if action == "cond":
        if not cond_snplist:
            return json.dumps({"error": "method 'cond' requires cond_snplist"}, indent=2)
        base.append(cond_snplist)
    elif action == "sblup":
        if sblup_lambda < 0:
            return json.dumps({"error": "method 'sblup' requires sblup_lambda >= 0"}, indent=2)
        base.append(str(sblup_lambda))

    base.extend(["--summary-file", summary_file, "--bfile", bfile, "--out", out, "--threads", str(threads)])

    kwargs = {
        "window_kb": window_kb,
        "maf": maf if maf > 0 else None,
    }
    if action == "select":
        if selection_method not in ("stepwise", "forward", "backward"):
            return json.dumps(
                {"error": f"Unknown selection_method '{selection_method}'. Use: stepwise, forward, backward"},
                indent=2,
            )
        kwargs.update(
            method=selection_method,
            # The typed select action rejects --top-snps together with
            # --p-cutoff; --top-snps alone forces the legacy p = 0.5 cutoff.
            p_cutoff=p_cutoff if top_snps <= 0 else None,
            collinearity=collinearity,
            top_snps=top_snps if top_snps > 0 else None,
            conditional_output_p=conditional_output_p if 0 <= conditional_output_p <= 1 else None,
            genomic_control=genomic_control or None,
        )
    elif action == "joint":
        kwargs.update(collinearity=collinearity, genomic_control=genomic_control or None)
    elif action == "cond":
        kwargs.update(
            collinearity=collinearity,
            conditional_output_p=conditional_output_p if 0 <= conditional_output_p <= 1 else None,
            genomic_control=genomic_control or None,
        )
    argv = _build_args(base, **kwargs)
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_gsmr(
    bfile: str,
    exposure_list: str,
    outcome_list: str,
    out: str = "gcta_gsmr",
    direction: int = 0,
    gsmr2_beta: bool = False,
    snp_min: int = 0,
    gwas_thresh: float = 0.0,
    clump_kb: float = 0.0,
    clump_r2: float = 0.0,
    heidi_thresh: str = "",
    diff_freq: float = 0.0,
    ref_ld_chr: str = "",
    w_ld_chr: str = "",
    sample_overlap: int = -1,
    effect_plot: bool = False,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Run GSMR (Generalized Summary-data Mendelian Randomization) analysis.

    Runs ``gcta64 gsmr <exposure-list> <outcome-list>``.  GSMR estimates the
    causal effect of an exposure on an outcome using GWAS summary data and an
    LD reference panel.

    Args:
        bfile: PLINK binary file prefix (LD reference).
        exposure_list: File listing the exposure GWAS summary files
                       (positional ``exposure-list``).
        outcome_list: File listing the outcome GWAS summary files
                      (positional ``outcome-list``).
        out: Output file prefix.
        direction: 0 = forward-GSMR, 1 = reverse-GSMR, 2 = bi-GSMR
                   (``--direction``).
        gsmr2_beta: If True, use the beta-based multi-SNP HEIDI version.
        snp_min: Minimum number of SNP instruments (0 = CLI default).
        gwas_thresh: GWAS p-value threshold (0 = CLI default).
        clump_kb: Clumping window size in Kb (0 = CLI default).
        clump_r2: Clumping r2 threshold (0 = CLI default).
        heidi_thresh: One or two HEIDI p-value thresholds (space-separated;
                      0 disables).
        diff_freq: Maximum allele-frequency difference (0 = CLI default).
        ref_ld_chr: Directory of chromosome-wise LD score files for the
                    reference sample.
        w_ld_chr: Directory of chromosome-wise LD score files for the
                  regression weights.
        sample_overlap: Sample-overlap estimator: 0 = LD score regression
                        (requires ref_ld_chr and w_ld_chr), 1 = SNP-effect
                        correlation (-1 = CLI default).
        effect_plot: If True, save the SNP instruments and effects for plots.
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "gsmr",
        exposure_list,
        outcome_list,
        "--bfile",
        bfile,
        "--out",
        out,
        "--direction",
        str(direction),
        "--threads",
        str(threads),
    ]
    argv = _build_args(
        base,
        gsmr2_beta=gsmr2_beta,
        snp_min=snp_min if snp_min > 0 else None,
        gwas_thresh=gwas_thresh if 0 < gwas_thresh < 1 else None,
        clump_kb=clump_kb if clump_kb > 0 else None,
        clump_r2=clump_r2 if clump_r2 > 0 else None,
        heidi_thresh=_values(heidi_thresh),
        diff_freq=diff_freq if diff_freq > 0 else None,
        ref_ld_chr=ref_ld_chr or None,
        w_ld_chr=w_ld_chr or None,
        sample_overlap=sample_overlap if sample_overlap >= 0 else None,
        effect_plot=effect_plot,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_mtcojo(
    bfile: str,
    trait_list: str,
    ref_ld_chr: str,
    w_ld_chr: str,
    out: str = "gcta_mtcojo",
    bxy_file: str = "",
    gsmr2_beta: bool = False,
    snp_min: int = 0,
    gwas_thresh: float = 0.0,
    clump_kb: float = 0.0,
    clump_r2: float = 0.0,
    heidi_thresh: str = "",
    diff_freq: float = 0.0,
    gsmr_ld_fdr: float = 0.0,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Run mtCOJO (Multi-trait COJO) analysis.

    Runs ``gcta64 mtcojo <trait-list>``.  mtCOJO performs conditional analysis
    across multiple traits using GWAS summary data, adjusting for the genetic
    correlation between traits.  The typed command requires the LD score
    directories (``--ref-ld-chr`` and ``--w-ld-chr``).

    Args:
        bfile: PLINK binary file prefix (LD reference).
        trait_list: File listing the target and covariate GWAS summary files
                    (positional ``trait-list``).
        ref_ld_chr: Directory of chromosome-wise LD score files for the
                    reference sample (required).
        w_ld_chr: Directory of chromosome-wise LD score files for the
                  regression weights (required).
        out: Output file prefix.
        bxy_file: File of external covariate bxy estimates (``--bxy-file``).
        gsmr2_beta: If True, use the beta-based multi-SNP HEIDI version.
        snp_min: Minimum number of SNP instruments (0 = CLI default).
        gwas_thresh: GWAS p-value threshold (0 = CLI default).
        clump_kb: Clumping window size in Kb (0 = CLI default).
        clump_r2: Clumping r2 threshold (0 = CLI default).
        heidi_thresh: One or two HEIDI p-value thresholds (space-separated;
                      0 disables).
        diff_freq: Maximum allele-frequency difference (0 = CLI default).
        gsmr_ld_fdr: FDR threshold for the LD correlation matrix
                     (0 = CLI default).
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "mtcojo",
        trait_list,
        "--bfile",
        bfile,
        "--ref-ld-chr",
        ref_ld_chr,
        "--w-ld-chr",
        w_ld_chr,
        "--out",
        out,
        "--threads",
        str(threads),
    ]
    argv = _build_args(
        base,
        bxy_file=bxy_file or None,
        gsmr2_beta=gsmr2_beta,
        snp_min=snp_min if snp_min > 0 else None,
        gwas_thresh=gwas_thresh if 0 < gwas_thresh < 1 else None,
        clump_kb=clump_kb if clump_kb > 0 else None,
        clump_r2=clump_r2 if clump_r2 > 0 else None,
        heidi_thresh=_values(heidi_thresh),
        diff_freq=diff_freq if diff_freq > 0 else None,
        gsmr_ld_fdr=gsmr_ld_fdr if 0 < gsmr_ld_fdr < 1 else None,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_fastgwa(
    bfile: str,
    pheno: str,
    out: str = "gcta_fastgwa",
    method: str = "mlm",
    grm_sparse: str = "",
    qcovar: str = "",
    covar: str = "",
    mpheno: int = 1,
    threads: int = 1,
    maf: float = 0.0,
    autosome_num: int = 22,
    work_dir: str = "",
) -> str:
    """Run fastGWA genome-wide association analysis.

    Runs one of ``gcta64 fastgwa lr|mlm|exact|binary``.  fastGWA is an
    efficient mixed-model association method that uses a sparse GRM.

    Methods (``method``):
        "lr" / "fastGWA-lr"                - linear regression (no GRM)
        "mlm" / "fastGWA-mlm"              - fastGWA-MLM (needs grm_sparse)
        "exact" / "fastGWA-mlm-exact"      - fastGWA-MLM exact (needs grm_sparse)
        "binary" / "glmm"                  - fastGWA GLMM for binary traits
                                             (needs grm_sparse)

    Args:
        bfile: PLINK binary file prefix.
        pheno: Phenotype file path.
        out: Output file prefix.
        method: fastGWA method (see above).
        grm_sparse: Sparse GRM file prefix (``--grm-sparse``); required for
                    mlm, exact and binary.
        qcovar: Quantitative covariate file.
        covar: Categorical covariate file.
        mpheno: Phenotype column number, 1-based (default 1).
        threads: Number of CPU threads (``--threads``).
        maf: Minor allele frequency filter.
        autosome_num: Number of autosomes (default 22).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    method = method.lower().strip()
    method_map = {
        "fastgwa": "mlm",
        "fastgwa-mlm": "mlm",
        "mlm": "mlm",
        "fastgwa-mlm-exact": "exact",
        "exact": "exact",
        "fastgwa-lr": "lr",
        "lr": "lr",
        "fastgwa-binary": "binary",
        "binary": "binary",
        "glmm": "binary",
    }
    action = method_map.get(method)
    if action is None:
        return json.dumps(
            {
                "error": f"Unknown method '{method}'. "
                "Use: lr, mlm, exact or binary (fastGWA-lr/fastGWA-mlm/fastGWA-mlm-exact also accepted)"
            },
            indent=2,
        )
    if action != "lr" and not grm_sparse:
        return json.dumps(
            {"error": f"fastgwa {action} requires grm_sparse (--grm-sparse); only fastgwa lr runs without a GRM"},
            indent=2,
        )

    base = [
        "fastgwa",
        action,
        "--bfile",
        bfile,
        "--pheno",
        pheno,
        "--out",
        out,
        "--threads",
        str(threads),
        "--autosome-num",
        str(autosome_num),
    ]
    argv = _build_args(
        base,
        grm_sparse=grm_sparse or None,
        qcovar=qcovar or None,
        covar=covar or None,
        mpheno=mpheno,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_fastbat(
    bfile: str,
    summary_file: str,
    out: str = "gcta_fastbat",
    mode: str = "gene",
    gene_list: str = "",
    set_list: str = "",
    window_kb: int = 50,
    ld_cutoff: float = 0.9,
    genomic_control: str = "",
    write_snpset: bool = False,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Run fastBAT gene-based or set-based association test.

    Runs ``gcta64 fastbat gene <ma> <gene-list>`` or
    ``gcta64 fastbat set <ma> <set-list>``.  fastBAT combines SNP-level
    p-values within genes or SNP sets, accounting for LD structure.

    Args:
        bfile: PLINK binary file prefix (LD reference).
        summary_file: GWAS summary data file (.ma format); the positional
                      ``ma`` argument.
        out: Output file prefix.
        mode: "gene" (default) or "set".
        gene_list: Gene annotation file (required for mode="gene"; positional
                   ``gene-list``).
        set_list: SNP set file (required for mode="set"; positional
                  ``set-list``).
        window_kb: Window size in Kb for gene boundaries (default 50;
                   gene mode only).
        ld_cutoff: LD r2 cutoff for removing correlated SNPs (default 0.9;
                   must be > 0.01).
        genomic_control: "auto" or a finite value in [1, 10] ("" = not used).
        write_snpset: If True, write the retained SNPs of every gene/set.
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    mode = mode.lower().strip()
    if mode == "gene":
        if not gene_list:
            return json.dumps({"error": "mode 'gene' requires gene_list"}, indent=2)
        base = [
            "fastbat",
            "gene",
            summary_file,
            gene_list,
            "--bfile",
            bfile,
            "--out",
            out,
            "--threads",
            str(threads),
        ]
        kwargs = {"window_kb": window_kb if window_kb > 0 else None}
    elif mode == "set":
        if not set_list:
            return json.dumps({"error": "mode 'set' requires set_list"}, indent=2)
        base = [
            "fastbat",
            "set",
            summary_file,
            set_list,
            "--bfile",
            bfile,
            "--out",
            out,
            "--threads",
            str(threads),
        ]
        kwargs = {}
    else:
        return json.dumps({"error": f"Unknown mode '{mode}'. Use: gene or set"}, indent=2)

    kwargs.update(
        ld_cutoff=ld_cutoff if ld_cutoff > 0.01 else None,
        genomic_control=genomic_control or None,
        write_snpset=write_snpset,
        maf=maf if maf > 0 else None,
    )
    argv = _build_args(base, **kwargs)
    return _run_argv(argv, work_dir)


# ============================================================================
# Simulation tools
# ============================================================================


@mcp.tool()
def gcta_simu_qt(
    bfile: str,
    causal: str,
    out: str = "gcta_simu_qt",
    hsq: float = 0.1,
    rep: int = 1,
    seed: float = -1.0,
    effect_model: int = -1,
    em_bayes_b: bool = False,
    output_causal: bool = False,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Simulate quantitative trait phenotypes based on real genotype data.

    Runs ``gcta64 simu qt``.  Uses the genotype data from PLINK bed files to
    simulate quantitative traits with a specified heritability.  Useful for
    power analysis and method evaluation.

    Args:
        bfile: PLINK binary file prefix.
        causal: File of causal loci and optional effects (``--causal``,
                required by the typed command).
        out: Output file prefix.
        hsq: Simulated heritability (default 0.1).
        rep: Number of simulation replicates (default 1).
        seed: Random seed; the typed CLI requires a value > 100
              (-1 = let GCTA choose).
        effect_model: Effect model 0 or 1 (-1 = CLI default).
        em_bayes_b: If True, write emBayesB output.
        output_causal: If True, retain causal loci in emBayesB output
                       (requires em_bayes_b).
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "simu",
        "qt",
        "--bfile",
        bfile,
        "--causal",
        causal,
        "--hsq",
        str(hsq),
        "--rep",
        str(rep),
        "--out",
        out,
        "--threads",
        str(threads),
    ]
    argv = _build_args(
        base,
        seed=seed if seed > 0 else None,
        effect_model=effect_model if effect_model >= 0 else None,
        em_bayes_b=em_bayes_b,
        output_causal=output_causal,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_simu_cc(
    bfile: str,
    causal: str,
    cases: int,
    controls: int,
    out: str = "gcta_simu_cc",
    hsq: float = 0.1,
    prevalence: float = 0.1,
    rep: int = 1,
    seed: float = -1.0,
    effect_model: int = -1,
    em_bayes_b: bool = False,
    output_causal: bool = False,
    maf: float = 0.0,
    threads: int = 1,
    work_dir: str = "",
) -> str:
    """Simulate case-control phenotypes based on real genotype data.

    Runs ``gcta64 simu cc <cases> <controls>``.  Uses genotype data from PLINK
    bed files to simulate case-control phenotypes with specified heritability
    and disease prevalence.

    Args:
        bfile: PLINK binary file prefix.
        causal: File of causal loci and optional effects (``--causal``,
                required by the typed command).
        cases: Number of cases to simulate (positional).
        controls: Number of controls to simulate (positional).
        out: Output file prefix.
        hsq: Simulated heritability (default 0.1).
        prevalence: Simulated disease prevalence (default 0.1) (``--prevalence``).
        rep: Number of simulation replicates (default 1).
        seed: Random seed; the typed CLI requires a value > 100
              (-1 = let GCTA choose).
        effect_model: Effect model 0 or 1 (-1 = CLI default).
        em_bayes_b: If True, write emBayesB output.
        output_causal: If True, retain causal loci in emBayesB output
                       (requires em_bayes_b).
        maf: Minor allele frequency filter.
        threads: Number of CPU threads (``--threads``).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "simu",
        "cc",
        str(cases),
        str(controls),
        "--bfile",
        bfile,
        "--causal",
        causal,
        "--hsq",
        str(hsq),
        "--prevalence",
        str(prevalence),
        "--rep",
        str(rep),
        "--out",
        out,
        "--threads",
        str(threads),
    ]
    argv = _build_args(
        base,
        seed=seed if seed > 0 else None,
        effect_model=effect_model if effect_model >= 0 else None,
        em_bayes_b=em_bayes_b,
        output_causal=output_causal,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


# ============================================================================
# Population genetics tools
# ============================================================================


@mcp.tool()
def gcta_fst(
    bfile: str,
    sub_popu: str,
    out: str = "gcta_fst",
    threads: int = 1,
    maf: float = 0.0,
    work_dir: str = "",
) -> str:
    """Calculate Fst (fixation index) for population differentiation analysis.

    Runs ``gcta64 fst``.  Computes pairwise Fst between the subpopulations
    defined in the sub-population file.

    Args:
        bfile: PLINK binary file prefix.
        sub_popu: Subpopulation assignment file (FID, IID, pop ID)
                  (``--subpopulation-file``; ``--sub-popu`` is its alias).
        out: Output file prefix.
        threads: Number of CPU threads (``--threads``).
        maf: Minor allele frequency filter.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = ["fst", "--bfile", bfile, "--sub-popu", sub_popu, "--out", out, "--threads", str(threads)]
    argv = _build_args(base, maf=maf if maf > 0 else None)
    return _run_argv(argv, work_dir)


# ============================================================================
# Data management tools
# ============================================================================


@mcp.tool()
def gcta_make_bed(
    bfile: str,
    out: str = "gcta_bed",
    maf: float = 0.0,
    max_maf: float = 0.0,
    threads: int = 1,
    extract: str = "",
    exclude: str = "",
    keep: str = "",
    remove: str = "",
    chr_filter: int = 0,
    autosome: bool = False,
    autosome_num: int = 22,
    work_dir: str = "",
) -> str:
    """Convert / filter genotype data and output PLINK bed format.

    Runs ``gcta64 data make-bed``.  Performs data management operations:
    SNP/individual filtering, chromosome extraction, and output in PLINK
    binary format.

    Args:
        bfile: PLINK binary file prefix (input).
        out: Output file prefix.
        maf: Minor allele frequency filter (0 = no filter).
        max_maf: Maximum minor allele frequency filter (0 = no filter).
        threads: Number of CPU threads (``--threads``).
        extract: File of SNP IDs to include.
        exclude: File of SNP IDs to exclude.
        keep: File of individuals to keep.
        remove: File of individuals to remove.
        chr_filter: Restrict to a specific chromosome (0 = no restriction).
        autosome: If True, restrict to autosomes.
        autosome_num: Number of autosomes (default 22).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "data",
        "make-bed",
        "--bfile",
        bfile,
        "--out",
        out,
        "--threads",
        str(threads),
        "--autosome-num",
        str(autosome_num),
    ]
    argv = _build_args(
        base,
        maf=maf if maf > 0 else None,
        max_maf=max_maf if max_maf > 0 else None,
        extract=extract or None,
        exclude=exclude or None,
        keep=keep or None,
        remove=remove or None,
        chr=chr_filter if chr_filter > 0 else None,
        autosome=autosome,
    )
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_ld_pruning(
    bfile: str,
    rsq: float = 0.1,
    out: str = "gcta_ld_prune",
    window_kb: float = 10000.0,
    threads: int = 1,
    maf: float = 0.0,
    work_dir: str = "",
) -> str:
    """Perform LD pruning on genotype data.

    Runs ``gcta64 ld prune <rsq>``.  Removes SNPs in high LD with each other,
    retaining a set of approximately independent SNPs.  Useful for reducing
    redundancy before downstream analyses.

    Args:
        bfile: PLINK binary file prefix.
        rsq: Pairwise LD r2 cutoff in [0.0001, 0.9999] (default 0.1); the
             positional ``rsq`` argument.
        out: Output file prefix.
        window_kb: LD window size in Kb (default 10000) (``--window-kb``).
        threads: Number of CPU threads (``--threads``).
        maf: Minor allele frequency filter.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "ld",
        "prune",
        str(rsq),
        "--bfile",
        bfile,
        "--out",
        out,
        "--window-kb",
        str(window_kb),
        "--threads",
        str(threads),
    ]
    argv = _build_args(base, maf=maf if maf > 0 else None)
    return _run_argv(argv, work_dir)


@mcp.tool()
def gcta_ld_score(
    bfile: str,
    out: str = "gcta_ld_score",
    window_kb: float = 10000.0,
    rsq_cutoff: float = -1.0,
    adjust: bool = False,
    dominance: bool = False,
    threads: int = 1,
    maf: float = 0.0,
    work_dir: str = "",
) -> str:
    """Calculate LD scores for SNPs in genotype data.

    Runs ``gcta64 ld score``.  Computes per-SNP LD scores (mean LD r2 with
    neighboring SNPs).  Used as input for LD score regression analyses.

    Args:
        bfile: PLINK binary file prefix.
        out: Output file prefix.  Produces {out}.score.ld.
        window_kb: LD window size in Kb (default 10000) (``--window-kb``).
        rsq_cutoff: Ignore SNP pairs below this r2 (-1 = no cutoff).
        adjust: If True, adjust LD scores for the sample size.
        dominance: If True, code genotypes for dominance effects.
        threads: Number of CPU threads (``--threads``).
        maf: Minor allele frequency filter.
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "ld",
        "score",
        "--bfile",
        bfile,
        "--out",
        out,
        "--window-kb",
        str(window_kb),
        "--threads",
        str(threads),
    ]
    argv = _build_args(
        base,
        rsq_cutoff=rsq_cutoff if rsq_cutoff >= 0 else None,
        adjust=adjust,
        dominance=dominance,
        maf=maf if maf > 0 else None,
    )
    return _run_argv(argv, work_dir)


# ============================================================================
# ACAT tools
# ============================================================================


@mcp.tool()
def gcta_acat(
    gene_list: str,
    snp_list: str,
    out: str = "acat_res.csv",
    max_maf: float = 0.01,
    min_mac: int = 20,
    wind: int = 0,
    work_dir: str = "",
) -> str:
    """Run ACAT (Aggregated Cauchy Association Test) gene-based test.

    Runs ``gcta64 acat``.  ACAT combines p-values from multiple SNPs within a
    gene using a Cauchy combination method, providing a gene-level association
    test.  ACAT takes no genotype input and no ``--threads`` option.

    Args:
        gene_list: Gene list file (gene -> chromosome, start, end)
                   (``--gene-list``).
        snp_list: SNP list file with p-values (``--snp-list``).
        out: Exact output CSV file name, not a prefix (default acat_res.csv).
        max_maf: Aggregate only SNPs with AF at or below this threshold
                 (default 0.01).
        min_mac: Aggregate only SNPs with at least this minor allele count
                 (default 20).
        wind: Extend every gene by this many base pairs on each side
              (default 0).
        work_dir: Working directory for GCTA.

    Returns:
        JSON with execution results, log content, and output file list.
    """
    base = [
        "acat",
        "--gene-list",
        gene_list,
        "--snp-list",
        snp_list,
        "--out",
        out,
        "--max-maf",
        str(max_maf),
        "--min-mac",
        str(min_mac),
        "--wind",
        str(wind),
    ]
    return _run_argv(_build_args(base), work_dir)


# ============================================================================
# File management tools
# ============================================================================


@mcp.tool()
def gcta_list_files(directory: str = ".", pattern: str = "*") -> str:
    """List files in a directory, optionally filtered by pattern.

    Args:
        directory: Directory path (default: current directory).
        pattern: Glob pattern (default: "*" = all files).
                 Examples: "*.log", "*.hsq", "*.grm.*", "test*"

    Returns:
        JSON with list of files and their sizes.
    """
    if not os.path.exists(directory):
        return json.dumps({"error": f"Directory not found: {directory}"}, indent=2)

    files = []
    search_pattern = os.path.join(directory, pattern)
    for f in sorted(glob.glob(search_pattern)):
        if os.path.isfile(f):
            files.append(
                {
                    "file": os.path.basename(f),
                    "path": os.path.abspath(f),
                    "size_bytes": os.path.getsize(f),
                }
            )

    return json.dumps(
        {
            "directory": os.path.abspath(directory),
            "pattern": pattern,
            "file_count": len(files),
            "files": files,
        },
        indent=2,
        ensure_ascii=False,
    )


@mcp.tool()
def gcta_read_file(filepath: str, max_lines: int = 200) -> str:
    """Read and return the content of a text file.

    Useful for inspecting GCTA output files such as .log, .hsq, .mlma,
    .ma, etc.

    Args:
        filepath: Path to the file to read.
        max_lines: Maximum number of lines to return (default 200).

    Returns:
        JSON with file content (truncated to max_lines).
    """
    if not os.path.exists(filepath):
        return json.dumps({"error": f"File not found: {filepath}"}, indent=2)

    try:
        with open(filepath, "r", errors="replace") as f:
            lines = []
            for i, line in enumerate(f):
                if i >= max_lines:
                    lines.append(f"... (truncated at {max_lines} lines)")
                    break
                lines.append(line.rstrip("\n\r"))
        return json.dumps(
            {
                "file": os.path.abspath(filepath),
                "lines_shown": len(lines),
                "content": "\n".join(lines),
            },
            indent=2,
            ensure_ascii=False,
        )
    except Exception as e:
        return json.dumps({"error": str(e)}, indent=2)


# ============================================================================
# Help documentation
# ============================================================================


def _get_help_docs() -> dict:
    """Return a dictionary of help documentation by topic."""
    return {
        "all": _help_all(),
        "data": _help_data(),
        "grm": _help_grm(),
        "reml": _help_reml(),
        "bivariate_reml": _help_bivariate_reml(),
        "hereg": _help_hereg(),
        "pca": _help_pca(),
        "mlma": _help_mlma(),
        "cojo": _help_cojo(),
        "gsmr": _help_gsmr(),
        "mtcojo": _help_mtcojo(),
        "fastgwa": _help_fastgwa(),
        "fastbat": _help_fastbat(),
        "simulation": _help_simulation(),
        "ld": _help_ld(),
        "fst": _help_fst(),
        "expression": _help_expression(),
        "acat": _help_acat(),
        "options": _help_options(),
    }


def _help_all():
    return """GCTA (Genome-wide Complex Trait Analysis) - Typed Command Overview

Every GCTA invocation uses the typed entry:

  gcta64 <command> [options]

Run `gcta64 --help` for the top-level command list and
`gcta64 <command> --help` for the options of one command.

Available analyses:

1. DATA MANAGEMENT (gcta_make_bed, gcta_run)
   - data make-bed            Write filtered PLINK binary genotypes
   - data freq / freq-v1      Allele frequencies (.frq)
   - data freq-x              X-chromosome allele frequencies
   - data recode / recode-transposed / sum-geno-x / raw-illumina

2. GRM CONSTRUCTION (gcta_make_grm)
   - grm build                Genetic Relationship Matrix (GRM)
   - grm write / convert / merge / align / prune-big-k / cutoff /
     singleton / unify / subtract

3. REML / GREML (gcta_reml)
   - reml univariate          SNP-based heritability (h2_SNP)

4. BIVARIATE REML (gcta_bivariate_reml)
   - reml bivariate <t1> <t2> Genetic correlation (rg)

5. HE REGRESSION (gcta_hereg)
   - he univariate / he bivariate

6. PCA (gcta_pca)
   - grm pca <pcs>            Principal components from a GRM
   - pc load / pc project     SNP loadings and sample projection

7. MLMA (gcta_mlma)
   - mlma model / mlma loco

8. COJO (gcta_cojo)
   - cojo select | cojo joint | cojo cond <snplist> | cojo sblup <lambda>

9. GSMR (gcta_gsmr)
   - gsmr <exposure-list> <outcome-list>

10. mtCOJO (gcta_mtcojo)
    - mtcojo <trait-list> --ref-ld-chr <dir> --w-ld-chr <dir>

11. fastGWA (gcta_fastgwa)
    - fastgwa lr | mlm | exact | binary | load-model <model-prefix>

12. fastBAT (gcta_fastbat)
    - fastbat gene <ma> <gene-list> | fastbat set <ma> <set-list> |
      fastbat segment <ma> [size]
    - mbat gene / mbat set

13. SIMULATION (gcta_simu_qt, gcta_simu_cc)
    - simu qt | simu cc <cases> <controls>

14. LD ANALYSIS (gcta_ld_pruning, gcta_ld_score)
    - ld prune <rsq> | ld score | ld score-multi <set-list> |
      ld score-region [size] | ld max-rsq | ld blocks <snplist> |
      ld matrix

15. FST (gcta_fst)
    - fst --sub-popu <file>

16. ACAT (gcta_acat)
    - acat --gene-list <file> --snp-list <file>

17. EXPRESSION DATA (gcta_run)
    - erm --efile <file> [--algorithm 1|2|3] [--output-format binary|gz]
    - ecojo select <ma> --efile <file>
    - ecojo blup <ma> <lambda> --efile|--e-cor <file>

Use gcta_help(topic) for detailed documentation on any analysis type.
Use gcta_run(args) for full typed command-line access to all GCTA options.
"""


def _help_data():
    return """GCTA Data Management (`gcta64 data <action>`)

ACTIONS:
  data make-bed                 Write PLINK binary genotypes
  data freq                     Compute allele frequencies (v2 writer)
  data freq-v1                  Write legacy allele frequencies
  data freq-x                   X-chromosome allele frequencies
  data recode                   Individual-major genotype matrix
  data recode-transposed        Marker-major genotype matrix
  data sum-geno-x               Summarize X-chromosome genotypes by sex
  data raw-illumina <file-list> <summary>
  data test-covar <template>

INPUT (exactly one source):
  --bfile <prefix>              PLINK binary PED format (.bed/.bim/.fam)
  --mbfile <file>               List of PLINK binary prefixes
  --dosage-mach <dose> <info>   MACH dosage format
  --dosage-mach-gz <dose> <info>
  --dosage-beagle <dose> <info>
  --bgen <file> --sample <file> BGEN input (supported actions only)
  --mbgen <file>                File of BGEN prefixes

FILTERING:
  --maf <val>                   Minor allele frequency filter (0-0.5)
  --max-maf <val>               Maximum MAF filter
  --chr <num> [<num>]           Restrict to one chromosome or a range
  --autosome                    Restrict to autosomes
  --autosome-num <num>          Number of autosomes (default 22)
  --extract <file>              Include only SNPs in file
  --exclude <file>              Exclude SNPs in file
  --keep <file>                 Keep only individuals in file
  --remove <file>               Remove individuals in file
  --extract-snp <snp>           Include one SNP
  --exclude-snp <snp>           Exclude one SNP
  --extract-region-snp <snp> <kb>
  --exclude-region-snp <snp> <kb>
  --extract-region-bp <chr> <bp> <kb>
  --exclude-region-bp <chr> <bp> <kb>
  --geno <val>                  Minimum per-SNP call rate
  --update-sex <file>           Update individual sexes
  --update-ref-allele <file>    Update reference alleles
  --update-freq <file>          Update allele frequencies

OUTPUT:
  --out <prefix>                Output prefix (required)
  --threads <num>               Number of threads

EXAMPLES:
  gcta_run("data make-bed --bfile test --maf 0.05 --out filtered")
  gcta_run("data make-bed --bfile test --chr 1 --out chr1")
  gcta_run("data freq --bfile test --out freq")
"""


def _help_grm():
    return """GCTA GRM Construction (`gcta64 grm <action>`)

The GRM estimates pairwise genomic relatedness between individuals based on
genome-wide SNPs.  It is the foundational step for most downstream analyses
(REML, PCA, MLMA).

BUILD:
  grm build --bfile <prefix> --out <output_prefix> [options]

OUTPUT FILES:
  {prefix}.grm.bin    - GRM binary data (lower triangle, column-major)
  {prefix}.grm.N.bin  - Number of SNPs used (same format)
  {prefix}.grm.id     - Individual IDs (FID, IID)

BUILD OPTIONS:
  --algorithm <0|1>            0 = VanRaden (default), 1 = Yang et al.
  --dominance                  Build the dominance relationship matrix
  --xchr                       Build the X-chromosome GRM
  --inbred                     Halve the diagonal for fully inbred samples
  --output-format binary|gz    GRM output format
  --autosome                   Restrict to autosomes
  --chr <num> [<num>]          Restrict to a chromosome or range
  --maf <val> / --max-maf <val>
  --extract <file> / --exclude <file>
  --keep <file> / --remove <file>
  --update-sex <file>
  --threads <num>              Number of CPU threads

The typed `grm build` has no --grm-adj or --grm-cutoff; apply them with
`grm write` on an existing GRM:
  gcta_run("grm write --grm test_grm --grm-cutoff 0.05 --out pruned_grm")

OTHER GRM ACTIONS:
  grm pca <pcs>                Principal component analysis
  grm write / grm convert      Manipulate or convert a GRM
  grm merge / grm align        Merge or align a GRM list (--mgrm <file>)
  grm prune-big-k              Zero small off-diagonal values
  grm cutoff / grm singleton   Relatedness pruning
  grm unify / grm subtract     Unify or subtract binary GRMs

EXAMPLES:
  gcta_make_grm(bfile="test", out="test_grm")
  gcta_make_grm(bfile="test", out="test_grm", maf=0.01, threads=4)
  gcta_make_grm(bfile="test", out="test_dgrm", dominance=True)
"""


def _help_reml():
    return """GCTA REML / GREML Analysis (`gcta64 reml univariate`)

REML (Restricted Maximum Likelihood) estimates the proportion of phenotypic
variance explained by all genome-wide SNPs (SNP-based heritability, h2_SNP).

BASIC COMMAND:
  reml univariate --grm <prefix> --pheno <file> --out <output_prefix>

REQUIRED INPUT:
  --pheno <file>                   Phenotype file (FID, IID, phenotype)
  --out <prefix>                   Output file prefix

GRM INPUT:
  --grm <prefix> or --mgrm <file>
      Optional for univariate: omit both to fit the null model;
      otherwise exactly one

The gcta_reml tool always passes --grm; for the null model use
gcta_run("reml univariate --pheno test.phen --out test_reml").

OUTPUT FILES:
  {prefix}.hsq         - Heritability estimates and SE
  {prefix}.log         - Analysis log

COVARIATES AND TRAIT:
  --qcovar <file>      Quantitative covariate file
  --covar <file>       Categorical (discrete) covariate file
  --mpheno <num>       Phenotype column (1-based, default 1)

SOLVER OPTIONS:
  --maxit <num>        Maximum iterations (default 100)
  --priors <vals>      Initial variance-explained proportions
  --priors-var <vals>  Initial variance components
  --fixed-var <vals>   Fix the variance components at these values
  --no-constrain       Do not constrain variance components
  --no-lrt             Skip likelihood ratio test
  --lrt <components>   Components the reduced LRT model drops
  --pred-rand          Predict random effects (BLUP)
  --est-fix            Estimate fixed effects
  --algorithm <0|1|2>  0 AI-REML, 1 Fisher-scoring, 2 EM

OTHER OPTIONS:
  --prevalence <val>   Disease prevalence for liability conversion (0, 1)
  --grm-cutoff <val>   Remove individuals above this relatedness cutoff
  --gxe <file>         Discrete environmental factors for GxE
  --gxqe <file>        Quantitative environmental factors for GxE
  --res-diag <file>    Individual weights for the residual diagonal
  --threads <num>      Number of CPU threads

EXAMPLES:
  gcta_reml(grm="test_grm", pheno="test.phen", out="test_reml")
  gcta_reml(grm="test_grm", pheno="test.phen", out="test_reml",
            qcovar="covariates.txt", covar="sex.txt")
"""


def _help_bivariate_reml():
    return """GCTA Bivariate REML Analysis (`gcta64 reml bivariate`)

Bivariate REML estimates the genetic correlation (rg) between two traits using
bivariate GREML.

BASIC COMMAND:
  reml bivariate <trait1> <trait2> --grm <prefix> --pheno <file> --out <prefix>

Trait positions are 1-based and may be omitted for traits 1 and 2.

REQUIRED INPUT:
  --grm <prefix> or --mgrm <file>  GRM input (exactly one)
  --pheno <file>                   Phenotype file (with 2+ trait columns)
  --out <prefix>                   Output file prefix

OUTPUT FILES:
  {prefix}.hsq          - Variance components and genetic correlation

OPTIONS:
  --maxit <num>         Maximum iterations
  --prevalence <k> [<k2>]  Prevalence for one or both traits
  --ignore-residual-covariance  Drop the residual covariance
  --no-correlation-constrain    Drop the correlation constraint
  --fixed-correlation <vals>    Fix the genetic correlations
  --qcovar <file>       Quantitative covariate file
  --covar <file>        Categorical covariate file
  --grm-cutoff <val>    Remove individuals above this relatedness cutoff
  --threads <num>       Number of CPU threads

EXAMPLE:
  gcta_bivariate_reml(grm="test_grm", pheno="traits.phen",
                      out="bireml", trait1=1, trait2=2)
"""


def _help_hereg():
    return """GCTA Haseman-Elston (HE) Regression (`gcta64 he`)

HE regression is a method-of-moments estimator for variance components.  It is
faster but less precise than REML.  Useful as a sanity check or when REML
fails to converge.

The typed HE commands read binary GRM streams only: no --input-format, no GRM
manipulation options, no covariate columns and no solver fields.

UNIVARIATE:
  he univariate --grm <prefix> --pheno <file> --out <prefix>

BIVARIATE:
  he bivariate <trait1> <trait2> --grm <prefix> --pheno <file> --out <prefix>

OUTPUT FILES:
  {prefix}.HEreg  - HE-CP and HE-SD estimates (bivariate: cross-trait table)

OPTIONS:
  --mpheno <num>         Phenotype column for the univariate command (1-based)
  --keep <file>          Keep only individuals in file
  --remove <file>        Remove individuals in file
  --threads <num>        Number of CPU threads

EXAMPLE:
  gcta_hereg(grm="test_grm", pheno="test.phen", out="test_he")
"""


def _help_pca():
    return """GCTA Principal Component Analysis (`gcta64 grm pca`)

PCA from the GRM captures population structure.  Output eigenvalues and
eigenvectors are saved.

BASIC COMMAND:
  grm pca <pcs> --grm <prefix> --out <prefix>

`<pcs>` is the positional number of principal components (default 20 when
omitted).

OUTPUT FILES:
  {prefix}.eigenval    - Eigenvalues (one per line)
  {prefix}.eigenvec    - Eigenvectors (FID, IID, PC1, PC2, ...)

OPTIONS:
  --grm <prefix> or --mgrm <file>  GRM input (exactly one)
  --grm-cutoff <val>   Remove individuals above this relatedness cutoff
  --keep <file> / --remove <file>
  --threads <num>      Number of CPU threads

OTHER PC COMMANDS:
  pc load <pc-file>                    SNP loadings from PCs
  pc project <project-file> <pc-count> Project samples with loadings

EXAMPLE:
  gcta_pca(grm="test_grm", out="test_pca", pcs=10)
"""


def _help_mlma():
    return """GCTA Mixed Linear Model Association (`gcta64 mlma`)

MLMA performs genome-wide association analysis using a linear mixed model that
accounts for population structure via the GRM.

ACTIONS:
  mlma model     Ordinary MLM association of every marker
  mlma loco      Leave-one-chromosome-out MLM (needs at least two chromosomes)

BASIC COMMAND:
  mlma loco --bfile <prefix> --grm <prefix> --pheno <file> --out <prefix>

REQUIRED INPUT:
  --bfile <prefix>     PLINK binary file prefix (genotype data)
  --pheno <file>       Phenotype file
  --out <prefix>       Output file prefix

OPTIONAL GRM:
  --grm <prefix> or --mgrm <file>   At most one; without it the workflow
                                    builds an internal GRM from the genotypes.
  --input-format binary|gz          GRM file format
  --subtract-grm <prefix>           Secondary GRM the primary GRM subtracts
  --inbred                          Inbred diagonal for the internal GRM

OUTPUT FILES:
  {prefix}.mlma         - Association results (Chr, SNP, BP, A1, F, BETA, SE, P)

COVARIATES AND TRAIT:
  --qcovar <file>      Quantitative covariate file
  --covar <file>       Categorical covariate file
  --mpheno <num>       Phenotype column (1-based, default 1)
  --no-adjust-covariates  Skip covariate pre-adjustment of the phenotype

OPTIONS:
  --maxit <num>        Maximum REML iterations
  --maf <val>          Minor allele frequency filter
  --threads <num>      Number of CPU threads

EXAMPLES:
  gcta_mlma(bfile="test", grm="test_grm", pheno="test.phen",
            out="test_mlma", loco=True)
  gcta_mlma(bfile="test", pheno="test.phen", out="test_mlma")
"""


def _help_cojo():
    return """GCTA Conditional and Joint (COJO) Analysis (`gcta64 cojo`)

COJO performs stepwise selection, conditional analysis, or joint analysis of
GWAS summary statistics, using an LD reference panel from PLINK bed data.

ACTIONS:
  cojo select --summary-file <file> --bfile <prefix> --out <prefix>
  cojo joint  --summary-file <file> --bfile <prefix> --out <prefix>
  cojo cond <snp-list> --summary-file <file> --bfile <prefix> --out <prefix>
  cojo sblup <lambda> --summary-file <file> --bfile <prefix> --out <prefix>

REQUIRED INPUT:
  --summary-file <file>    GWAS summary data file (.ma format)
  --bfile <prefix>         PLINK binary file prefix (LD reference panel)
  --out <prefix>           Output file prefix

GWAS SUMMARY FILE FORMAT (.ma):
  Columns: SNP A1 A2 freq b se p n
  (Header line required)

SELECT OPTIONS:
  --method stepwise|forward|backward   Selection algorithm (default stepwise)
  --p-cutoff <val>            P-value threshold (default 5e-8)
  --top-snps <num>            Keep at most this many SNPs
  --conditional-output-p <p>  Restrict .cma.cojo output to p below this value

SHARED OPTIONS (select, joint, cond):
  --collinearity <val>        Collinearity cutoff (default 0.9)
  --window-kb <kb>            LD window size in Kb (default 10000)
  --genomic-control auto|<v>  Genomic control ('auto' or a value in [1, 10])
  --maf <val>                 Minor allele frequency filter
  --threads <num>             Number of CPU threads

SBLUP OPTIONS:
  lambda                      SHRINKAGE parameter (positional)
  --window-kb <kb>

OUTPUT FILES:
  {prefix}.jma.cojo    - Joint analysis results
  {prefix}.cma.cojo    - Conditional analysis results
  {prefix}.log         - Analysis log

EXAMPLES:
  gcta_cojo(summary_file="gwas.ma", bfile="test", out="cojo_res",
            method="select")
  gcta_cojo(summary_file="gwas.ma", bfile="test", out="cojo_cond",
            method="cond", cond_snplist="cond_snps.txt")
"""


def _help_gsmr():
    return """GCTA GSMR (Generalized Summary-data Mendelian Randomization)

`gcta64 gsmr <exposure-list> <outcome-list>`

GSMR estimates the causal effect of an exposure on an outcome using GWAS
summary data and an LD reference panel.

BASIC COMMAND:
  gsmr <exposure-list> <outcome-list> --bfile <prefix> --out <prefix>

REQUIRED INPUT:
  exposure-list                File of the exposure GWAS summary data sets
  outcome-list                 File of the outcome GWAS summary data sets
  --bfile <prefix>             PLINK binary file prefix (LD reference)
  --out <prefix>               Output file prefix

OPTIONS:
  --direction <0|1|2>          0 forward, 1 reverse, 2 bidirectional
  --gsmr2-beta                 Beta-based multi-SNP HEIDI version
  --snp-min <num>              Minimum number of SNP instruments
  --gwas-thresh <val>          GWAS p-value threshold for instrument SNPs
  --clump-kb <val>             Clumping window size in kb
  --clump-r2 <val>             Clumping r2 threshold
  --heidi-thresh <v> [<v2>]    HEIDI p-value thresholds (0 disables)
  --diff-freq <val>            Allele-frequency difference threshold
  --gsmr-ld-fdr <val>          FDR threshold for the LD correlation matrix
  --ref-ld-chr <dir>           LD score directory (with --sample-overlap 0)
  --w-ld-chr <dir>             LD score weights (with --sample-overlap 0)
  --sample-overlap <0|1>       Sample-overlap estimator
  --effect-plot                Save the SNP instruments and effects
  --threads <num>              Number of CPU threads

OUTPUT FILES:
  {prefix}.gsmr         - GSMR results
  {prefix}.log          - Analysis log

EXAMPLE:
  gcta_gsmr(bfile="test", exposure_list="exposure.txt",
            outcome_list="outcome.txt", out="gsmr_res", direction=0)
"""


def _help_mtcojo():
    return """GCTA mtCOJO (Multi-trait COJO) Analysis

`gcta64 mtcojo <trait-list> --ref-ld-chr <dir> --w-ld-chr <dir>`

mtCOJO performs conditional analysis across multiple traits using GWAS summary
data, adjusting for the genetic correlation between traits.  The typed command
requires the LD score directories.

REQUIRED INPUT:
  trait-list               File of the target and covariate GWAS summary files
  --bfile <prefix>         PLINK binary file prefix (LD reference)
  --ref-ld-chr <dir>       Chromosome-wise LD score files (reference sample)
  --w-ld-chr <dir>         Chromosome-wise LD score files (regression weights)
  --out <prefix>           Output file prefix

OPTIONS:
  --bxy-file <file>        File of external covariate bxy estimates
  --gwas-thresh <val>      GWAS p-value threshold
  --clump-kb <val>         Clumping window size
  --clump-r2 <val>         Clumping r2 threshold
  --diff-freq <val>        Frequency difference threshold
  --heidi-thresh <v> [<v2>]  HEIDI-outlier threshold
  --snp-min <num>          Minimum number of SNP instruments
  --gsmr2-beta             Beta-based multi-SNP HEIDI version
  --gsmr-ld-fdr <val>      FDR threshold for the LD correlation matrix
  --maf <val>              Minor allele frequency filter
  --threads <num>          Number of CPU threads

EXAMPLE:
  gcta_mtcojo(bfile="test", trait_list="traits.txt",
              ref_ld_chr="ld/", w_ld_chr="ld/", out="mtcojo_res")
"""


def _help_fastgwa():
    return """GCTA fastGWA Analysis (`gcta64 fastgwa`)

fastGWA is an efficient mixed-model association method that uses a sparse GRM.

ACTIONS:
  fastgwa lr                  Linear regression (no GRM, fastest)
  fastgwa mlm                 fastGWA-MLM (GRAMMAR-Gamma)
  fastgwa exact               fastGWA-MLM exact test
  fastgwa binary              fastGWA GLMM for binary traits
  fastgwa load-model <prefix> Association with a saved fastGWA model

BASIC COMMAND:
  fastgwa mlm --bfile <prefix> --pheno <file> --grm-sparse <prefix> --out <prefix>

REQUIRED INPUT:
  --bfile <prefix>     PLINK binary file prefix
  --pheno <file>       Phenotype file
  --out <prefix>       Output file prefix

SPARSE GRM (mlm, exact, binary):
  --grm-sparse <prefix>   Sparse GRM file prefix

COVARIATES AND TRAIT:
  --qcovar <file>      Quantitative covariate file
  --covar <file>       Categorical covariate file
  --mpheno <num>       Phenotype column (1-based)
  --rcovar <file>      Covariates modelled together with the marker

OPTIONS:
  --maf <val>          Minor allele frequency filter
  --max-maf <val>      Maximum MAF filter
  --autosome-num <num> Number of autosomes
  --geno <val>         Missingness filter
  --threads <num>      Number of CPU threads
  --seed <num>         Random seed

OUTPUT FILES:
  {prefix}.fastGWA     - Association results
  {prefix}.log         - Analysis log

EXAMPLES:
  gcta_fastgwa(bfile="test", pheno="test.phen", out="fastgwa_lr",
               method="lr")
  gcta_fastgwa(bfile="test", pheno="test.phen", out="fastgwa_mlm",
               method="mlm", grm_sparse="test_grm_sparse")
"""


def _help_fastbat():
    return """GCTA fastBAT Gene-based / Set-based Test (`gcta64 fastbat`)

fastBAT performs gene-based or set-based association tests by combining
SNP-level p-values, accounting for LD structure.

COMMANDS:
  fastbat gene <ma> <gene-list> --bfile <prefix> --out <prefix>
  fastbat set <ma> <set-list> --bfile <prefix> --out <prefix>
  fastbat segment <ma> [size] --bfile <prefix> --out <prefix>
  mbat gene <ma> <gene-list> ... | mbat set <ma> <set-list> ...

REQUIRED INPUT:
  <ma>                         GWAS summary data file (.ma format)
  <gene-list>                  File of chr, start, end and gene name
  <set-list>                   File of named SNP sets ending with END
  --bfile <prefix>             PLINK binary file prefix (LD reference)
  --out <prefix>               Output file prefix

GWAS SUMMARY FILE FORMAT (.ma):
  Columns: SNP A1 A2 freq b se p n

OPTIONS (gene / set / segment):
  --window-kb <kb>             Gene window size in Kb (default 50; gene actions)
  --ld-cutoff <val>            Discard SNPs with LD r2 above this cutoff
  --genomic-control auto|<v>   Genomic control
  --write-snpset               Write the retained SNPs of every gene/set
  --maf <val>                  Minor allele frequency filter
  --threads <num>              Number of CPU threads

OUTPUT FILES:
  fastbat gene     {prefix}.gene.fastbat
  fastbat set      {prefix}.fastbat
  fastbat segment  {prefix}.seg.fastbat
  mbat gene        {prefix}.gene.assoc.mbat
  mbat set         {prefix}.set.assoc.mbat
  {prefix}.log     Analysis log

With --write-snpset, fastBAT adds .gene.snpset, .snpset or .seg.snpset;
mBAT adds .gene.snpset.mbat or .set.snpset.mbat.

EXAMPLE:
  gcta_fastbat(bfile="test", summary_file="gwas.ma", out="fastbat_res",
               mode="gene", gene_list="genes.txt")
"""


def _help_simulation():
    return """GCTA Phenotype Simulation (`gcta64 simu`)

GCTA simulates phenotypes based on real genotype data, useful for power
analysis and method evaluation.  The causal-loci file is required.

QUANTITATIVE TRAIT:
  simu qt --bfile <prefix> --causal <file> --hsq <h2> --out <prefix>

CASE-CONTROL:
  simu cc <cases> <controls> --bfile <prefix> --causal <file> \
--hsq <h2> --prevalence <k> --out <prefix>

OPTIONS:
  --causal <file>          File of causal loci and optional effects (required)
  --hsq <val>              Simulated heritability (default 0.1)
  --rep <num>              Number of replicates (default 1)
  --seed <val>             Random seed, must be > 100
  --effect-model <0|1>     Effect model
  --prevalence <val>       Disease prevalence (cc only, default 0.1)
  --em-bayes-b             Write emBayesB output
  --output-causal          Retain causal loci in emBayesB output
  --maf <val>              Minor allele frequency filter
  --threads <num>          Number of CPU threads

EXAMPLES:
  gcta_simu_qt(bfile="test", causal="causal.txt", out="simu_qt", hsq=0.5)
  gcta_simu_cc(bfile="test", causal="causal.txt", cases=1000,
               controls=1000, out="simu_cc", hsq=0.3, prevalence=0.05)
"""


def _help_ld():
    return """GCTA LD Analysis (`gcta64 ld <action>`)

ACTIONS:
  ld prune <rsq>               Prune SNPs by pairwise LD r2
  ld score                     Per-SNP LD scores (mean r2)
  ld score-multi <set-list>    Multi-set LD scores
  ld score-region [size]       Regional LD scores over segments
  ld max-rsq                   Maximum pairwise LD r2 of each SNP
  ld blocks <snp-list>         Estimate LD block boundaries
  ld matrix                    Write the pairwise LD matrix (.zld)

LD PRUNING:
  ld prune <rsq> --bfile <prefix> --out <prefix> [--window-kb <kb>]
  <rsq> must be in [0.0001, 0.9999].

LD SCORES:
  ld score --bfile <prefix> --out <prefix> [--window-kb <kb>]
  Produces {prefix}.score.ld.

OPTIONS:
  --window-kb <kb>       LD window size in kb (default 10000)
  --rsq-cutoff <val>     Ignore SNP pairs below this r2
  --adjust               Adjust LD scores for the sample size
  --dominance            Code genotypes for dominance effects
  --maf <val>            Minor allele frequency filter
  --threads <num>        Number of CPU threads

EXAMPLES:
  gcta_ld_pruning(bfile="test", rsq=0.1, out="pruned")
  gcta_ld_score(bfile="test", out="ldscores")
"""


def _help_fst():
    return """GCTA Fst (Fixation Index) Analysis (`gcta64 fst`)

Fst measures population differentiation.  GCTA computes pairwise Fst between
subpopulations.

BASIC COMMAND:
  fst --bfile <prefix> --subpopulation-file <file> --out <prefix>

REQUIRED INPUT:
  --bfile <prefix>       PLINK binary file prefix
  --subpopulation-file <file>
                         Subpopulation file (FID, IID, pop ID); the
                         --sub-popu spelling remains an alias
  --out <prefix>         Output file prefix

OPTIONS:
  --maf <val>            Minor allele frequency filter
  --max-maf <val>        Maximum MAF filter
  --threads <num>        Number of CPU threads

OUTPUT FILES:
  {prefix}.fst    - Fst results
  {prefix}.log    - Analysis log

EXAMPLE:
  gcta_fst(bfile="test", sub_popu="pops.txt", out="fst_res")
"""


def _help_expression():
    return """GCTA Expression Data Analysis (`gcta64 erm` / `gcta64 ecojo`)

ERM (EXPRESSION RELATIONSHIP MATRIX):
  erm --efile <file> --out <prefix> [--algorithm <1|2|3>]
      [--output-format binary|gz] [--threads <num>]

  --algorithm 1 = standardized, 2 = centered, 3 = individual.

ECOJO (EXPRESSION CONDITIONAL AND JOINT ANALYSIS):
  ecojo select <summary-file> --efile <file> --out <prefix>
      [--p-cutoff <val>] [--collinearity <val>] [--threads <num>]
  ecojo blup <summary-file> <lambda> --efile <file> --out <prefix>
      [--threads <num>]
  ecojo blup <summary-file> <lambda> --e-cor <file> --out <prefix>

  `select` requires --efile; --e-cor is only valid for `blup`.

EXAMPLE:
  gcta_run("erm --efile expr.txt --out expr_erm")
  gcta_run("ecojo select ewas.ma --efile expr.txt --out ecojo_res")
"""


def _help_acat():
    return """GCTA ACAT (Aggregated Cauchy Association Test) (`gcta64 acat`)

ACAT combines p-values from multiple SNPs within a gene using a Cauchy
combination method, providing a gene-level association test.  ACAT takes no
genotype input and no --threads option.

BASIC COMMAND:
  acat --gene-list <file> --snp-list <file> --out <file>

REQUIRED INPUT:
  --gene-list <file>     Gene list file (chr, start, end, gene)
  --snp-list <file>      Summary SNP list file with p-values
  --out <file>           Exact output CSV file name, not a prefix;
                         --out-file is an alias

OPTIONS:
  --max-maf <val>        Aggregate only SNPs with AF at or below this
                         threshold (default 0.01)
  --min-mac <num>        Minimum minor allele count (default 20)
  --window-bp <num>      Extend every gene by this many bp on each side;
                         --wind is an alias

OUTPUT FILE:
  {out}                  - ACAT gene-based test results

EXAMPLE:
  gcta_acat(gene_list="genes.txt", snp_list="snps.txt",
            out="acat_results.csv")
"""


def _help_options():
    return """GCTA Typed Command-Line Reference

TOP-LEVEL COMMANDS:
  cojo select|joint|cond <snplist>|sblup <lambda>
  grm build|convert|write|merge|align|prune-big-k|pca|cutoff|singleton|
      unify|subtract
  reml univariate | reml bivariate [trait1 trait2]
  he univariate | he bivariate [trait1 trait2]
  mlma model | mlma loco
  data make-bed|freq|freq-v1|freq-x|recode|recode-transposed|sum-geno-x|
       raw-illumina|test-covar
  fastgwa lr|mlm|exact|binary | fastgwa load-model <model-prefix>
  ld matrix|blocks <snplist>|prune <rsq>|score|score-multi <set-list>|
     score-region [size]|max-rsq
  simu qt | simu cc <cases> <controls>
  gsmr <exposure-list> <outcome-list>
  mtcojo <trait-list>
  erm --efile <file> | ecojo select|blup
  fastbat gene|set|segment | mbat gene|set | acat
  paa <ancestral-file> | ibc | fst | pc load|project | gwas-adj-pc

DATA INPUT (family-dependent):
  --bfile <prefix>           PLINK binary PED format
  --mbfile <file>            Multiple bfile list
  --dosage-mach <d> <i>      MACH dosage
  --dosage-mach-gz <d> <i>   MACH dosage (gzipped)
  --dosage-beagle <d> <i>    BEAGLE dosage
  --bgen <file> --sample <file>
  --pfile/--bpfile/--mpfile/--mbpfile <prefix>

DATA MANAGEMENT:
  --keep <file> / --remove <file>
  --extract <file> / --exclude <file>
  --chr <num> [<num>] / --autosome / --autosome-num <num>
  --maf <val> / --max-maf <val>
  --update-sex <file> / --update-freq <file> / --update-ref-allele <file>

GRM:
  --grm <prefix> / --mgrm <file> / --input-format binary|gz
  --grm-cutoff <val> / --grm-adj <val> / --dc <-1|0|1>
  grm build --algorithm <0|1> --dominance --xchr --inbred
  grm build --output-format binary|gz --rm-high-ld <val>
  grm build --part <total> <index> --sparse-cutoff [<val>]
  grm pca <pcs> / grm cutoff --grm-cutoff <val> / grm write

REML (reml univariate):
  --maxit <num> / --priors <vals> / --priors-var <vals> / --fixed-var <vals>
  --no-constrain / --no-lrt / --lrt <components> / --pred-rand / --est-fix
  --algorithm <0|1|2> / --inversion <0-5> / --diag-adj <0|1|2>
  --prevalence <val> / --gxe <file> / --gxqe <file> / --res-diag <file>

REML (reml bivariate):
  <trait1> <trait2> positionals, --prevalence <k> [<k2>],
  --ignore-residual-covariance, --no-correlation-constrain,
  --fixed-correlation <vals>

HE: he univariate|bivariate with --grm/--mgrm, --pheno, --mpheno, --out

MLMA:
  mlma model|loco --bfile <prefix> [--grm <prefix>|--mgrm <file>]
  --pheno <file> --qcovar <file> --covar <file> --mpheno <num>
  --maxit <num> --maf <val> --threads <num>

COJO:
  --summary-file <file> --bfile <prefix> --out <prefix>
  select: --method stepwise|forward|backward --p-cutoff <val>
          --top-snps <num> --conditional-output-p <p>
  cond: <snp-list> positional
  sblup: <lambda> positional
  shared: --collinearity <val> --window-kb <kb>
          --genomic-control auto|<v> --maf <val>

GSMR / mtCOJO:
  --direction <0|1|2> --gsmr2-beta --snp-min <num> --gwas-thresh <val>
  --clump-kb <val> --clump-r2 <val> --heidi-thresh <v> [<v2>]
  --diff-freq <val> --ref-ld-chr <dir> --w-ld-chr <dir> --bxy-file <file>

fastGWA:
  fastgwa lr|mlm|exact|binary --bfile --pheno --out
  --grm-sparse <prefix> (mlm/exact/binary) --qcovar --covar --mpheno
  --maf --max-maf --autosome-num <num> --threads <num>

fastBAT / mBAT:
  fastbat gene <ma> <gene-list> | fastbat set <ma> <set-list> |
  fastbat segment <ma> [size]
  --window-kb <kb> --ld-cutoff <val> --genomic-control auto|<v>
  --write-snpset --threads <num>

SIMULATION:
  simu qt --causal <file> --hsq <val> --rep <num> --seed <num>
  simu cc <cases> <controls> --causal <file> --hsq <val>
  --prevalence <val> --rep <num> --seed <num> --effect-model <0|1>

LD:
  ld prune <rsq> --bfile <prefix> --out <prefix> [--window-kb <kb>]
  ld score --bfile <prefix> --out <prefix> [--window-kb <kb>]
  --rsq-cutoff <val> --adjust --dominance

FST / ACAT:
  fst --bfile <prefix> --subpopulation-file <file> --out <prefix>
  acat --gene-list <file> --snp-list <file> --out <file>
  --max-maf <val> --min-mac <num> --window-bp <num>

THREADING:
  --threads <num>          Number of threads (replaces the retired
                           --thread-num)

OUTPUT:
  --out <prefix>           Output prefix (exact file name for acat)
"""


# ============================================================================
# Main entry point
# ============================================================================


def main():
    print("GCTA MCP Server starting...", file=sys.stderr)
    print(f"  Binary path:    {GCTA_BINARY_PATH}", file=sys.stderr)
    print(f"  Work directory: {GCTA_WORK_DIR}", file=sys.stderr)
    print(f"  Timeout:        {GCTA_TIMEOUT}s", file=sys.stderr)
    mcp.run()


if __name__ == "__main__":
    main()
