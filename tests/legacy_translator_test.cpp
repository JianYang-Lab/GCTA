// Unit tests for the legacy raw `--flag` to typed subcommand translator.
// Exercises every command family, flag rename, composed flag, default `--out`,
// no-op omission, unsupported flag rejection, and conflict diagnostics.

#include "cli/LegacyTranslator.h"

#include <algorithm>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

std::string join_argv(const std::vector<std::string>& argv) {
    std::string out;
    for (std::size_t idx = 0; idx < argv.size(); ++idx) {
        if (idx > 0) out += ' ';
        out += argv[idx];
    }
    return out;
}

cli::LegacyTranslateResult translate(const std::vector<std::string>& args) {
    std::vector<std::string> tokens = {"gcta"};
    tokens.insert(tokens.end(), args.begin(), args.end());
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::translate_legacy_argv(static_cast<int>(argv.size()), argv.data());
}

bool invoke_is_legacy(const std::vector<std::string>& args) {
    std::vector<std::string> tokens = {"gcta"};
    tokens.insert(tokens.end(), args.begin(), args.end());
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::is_legacy_flag_invocation(static_cast<int>(argv.size()), argv.data());
}

void expect_ok(const std::string& label, const std::vector<std::string>& input,
               const std::vector<std::string>& expected_tail) {
    const cli::LegacyTranslateResult res = translate(input);
    std::vector<std::string> expected = {"gcta"};
    expected.insert(expected.end(), expected_tail.begin(), expected_tail.end());
    if (!check(res.ok_, label + ": expected ok, got error: " + res.error_message_)) return;
    check(res.argv_ == expected,
          label + ": expected [" + join_argv(expected) + "], got [" + join_argv(res.argv_) + "]");
}

void expect_error(const std::string& label, const std::vector<std::string>& input,
                  const std::string& needle = "") {
    const cli::LegacyTranslateResult res = translate(input);
    if (!check(!res.ok_, label + ": expected failure, got [" + join_argv(res.argv_) + "]")) return;
    if (!needle.empty()) {
        check(res.error_message_.find(needle) != std::string::npos,
              label + ": expected '" + needle + "' in '" + res.error_message_ + "'");
    }
}

void check_detection() {
    check(!invoke_is_legacy({}), "empty args is not legacy");
    check(!invoke_is_legacy({"grm", "build"}), "typed command is not legacy");
    check(!invoke_is_legacy({"--help"}), "--help is not legacy");
    check(!invoke_is_legacy({"--version"}), "--version is not legacy");
    check(!invoke_is_legacy({"--config", "a.toml"}), "--config is not legacy");
    check(!invoke_is_legacy({"--config=a.toml"}), "--config= is not legacy");
    check(invoke_is_legacy({"--bfile", "toy", "--make-grm"}), "--bfile starts legacy");
    check(invoke_is_legacy({"--reml"}), "--reml starts legacy");
    check(!cli::is_legacy_flag_invocation(1, nullptr), "null argv is not legacy");
    check(!cli::translate_legacy_argv(1, nullptr).ok_, "null argv fails translation");
}

void check_grm_build() {
    expect_ok("grm bare make-grm", {"--bfile", "toy", "--make-grm", "--out", "o"},
              {"grm", "build", "--raw-full-sample", "--bfile", "toy", "--out", "o"});
    expect_ok("grm bare make-grm generic filter", {"--bfile", "toy", "--make-grm", "--maf", "0.1", "--out", "o"},
              {"grm", "build", "--raw-full-sample", "--bfile", "toy", "--maf", "0.1", "--out", "o"});
    expect_ok("grm bare make-grm region filter stays v1", {"--bfile", "toy", "--make-grm", "--extract-snp", "rs0", "--out", "o"},
              {"grm", "build", "--bfile", "toy", "--extract-snp", "rs0", "--out", "o"});
    expect_ok("grm bare make-grm gzip stays v1", {"--bfile", "toy", "--make-grm", "--make-grm-gz", "--out", "o"},
              {"grm", "build", "--output-format", "gz", "--bfile", "toy", "--out", "o"});
    expect_ok("grm bare make-grm sparse already v2", {"--bfile", "toy", "--make-grm", "--sparse-cutoff", "--out", "o"},
              {"grm", "build", "--bfile", "toy", "--sparse-cutoff", "--out", "o"});
    expect_ok("grm default out", {"--bfile", "toy", "--make-grm-bin"},
              {"grm", "build", "--bfile", "toy", "--out", "gcta"});
    expect_ok("grm v1 gz", {"--bfile", "toy", "--make-grm-gz", "--make-grm-alg", "1", "--out", "o"},
              {"grm", "build", "--output-format", "gz", "--bfile", "toy", "--algorithm", "1", "--out", "o"});
    expect_ok("grm dominance gz", {"--bfile", "toy", "--make-grm-d-gz", "--out", "o"},
              {"grm", "build", "--dominance", "--output-format", "gz", "--bfile", "toy", "--out", "o"});
    expect_ok("grm dominance v1", {"--bfile", "toy", "--make-grm-d-v1", "--out", "o"},
              {"grm", "build", "--dominance", "--bfile", "toy", "--out", "o"});
    expect_ok("grm dominance v2 bare", {"--bfile", "toy", "--make-grm-d", "--out", "o"},
              {"grm", "build", "--dominance", "--raw-full-sample", "--bfile", "toy", "--out", "o"});
    expect_ok("grm xchr v2 bare", {"--bfile", "toy", "--make-grm-xchr", "--update-sex", "s.txt", "--out", "o"},
              {"grm", "build", "--xchr", "--raw-full-sample", "--bfile", "toy", "--update-sex", "s.txt", "--out",
               "o"});
    expect_ok("grm xchr gz", {"--bfile", "toy", "--make-grm-xchr-gz", "--update-sex", "s.txt", "--out", "o"},
              {"grm", "build", "--xchr", "--output-format", "gz", "--bfile", "toy", "--update-sex", "s.txt",
               "--out", "o"});
    expect_ok("grm xchr part dc",
              {"--bfile", "toy", "--make-grm-xchr-part", "2", "1", "--dc", "0", "--update-sex", "s.txt",
               "--out", "o"},
              {"grm", "build", "--xchr", "--part", "2", "1", "--bfile", "toy", "--xchr-dc", "0",
               "--update-sex", "s.txt", "--out", "o"});
    expect_ok("grm bgen dc stays --dc",
              {"--bgen", "a.bgen", "--sample", "a.sample", "--make-grm-xchr", "--dc", "-1", "--out", "o"},
              {"grm", "build", "--xchr", "--bgen", "a.bgen", "--sample", "a.sample", "--dc", "-1", "--out",
               "o"});
    expect_ok("grm inbred gz", {"--bfile", "toy", "--make-grm-inbred-gz", "--out", "o"},
              {"grm", "build", "--inbred", "--output-format", "gz", "--bfile", "toy", "--out", "o"});
    expect_ok("grm inbred bin", {"--bfile", "toy", "--make-grm-inbred-bin", "--out", "o"},
              {"grm", "build", "--inbred", "--bfile", "toy", "--out", "o"});
    expect_ok("grm f3 subpopu",
              {"--bfile", "toy", "--make-grm-f3", "--sub-popu", "p.txt", "--rm-high-ld", "0.5", "--out", "o"},
              {"grm", "build", "--f3-diagonal", "--bfile", "toy", "--subpopulation-file", "p.txt",
               "--rm-high-ld", "0.5", "--out", "o"});
    expect_ok("grm part",
              {"--bfile", "toy", "--make-grm-part", "3", "2", "--thread-num", "4", "--device", "cpu", "--out",
               "o"},
              {"grm", "build", "--part", "3", "2", "--bfile", "toy", "--threads", "4", "--device", "cpu",
               "--out", "o"});
    expect_ok("grm d-part", {"--bfile", "toy", "--make-grm-d-part", "2", "1", "--out", "o"},
              {"grm", "build", "--dominance", "--part", "2", "1", "--bfile", "toy", "--out", "o"});
    expect_ok("grm sparse-cutoff bare", {"--bfile", "toy", "--make-grm", "--sparse-cutoff", "--out", "o"},
              {"grm", "build", "--bfile", "toy", "--sparse-cutoff", "--out", "o"});
    expect_ok("grm sparse-cutoff neg",
              {"--bfile", "toy", "--make-grm", "--sparse-cutoff", "-0.1", "--out", "o"},
              {"grm", "build", "--bfile", "toy", "--sparse-cutoff", "-0.1", "--out", "o"});
    expect_ok("grm missing bfile routes to grm build", {"--make-grm", "--out", "o"},
              {"grm", "build", "--raw-full-sample", "--out", "o"});
    expect_error("grm conflicting parts",
                 {"--bfile", "toy", "--make-grm-part", "2", "1", "--make-grm-d-part", "2", "1"});
    expect_error("grm part wrong arity", {"--bfile", "toy", "--make-grm-part", "2"});
    expect_error("grm flag with extra value", {"--bfile", "toy", "--make-grm", "extra"});
}

void check_grm_input() {
    expect_ok("grm pca default", {"--grm", "g", "--pca", "--out", "o"},
              {"grm", "pca", "--grm", "g", "--out", "o"});
    expect_ok("grm pca n gz", {"--grm-gz", "g", "--pca", "5", "--out", "o"},
              {"grm", "pca", "5", "--grm", "g", "--input-format", "gz", "--out", "o"});
    expect_ok("grm align", {"--mgrm-gz", "list.txt", "--grm-align", "--out", "o"},
              {"grm", "align", "--mgrm", "list.txt", "--input-format", "gz", "--out", "o"});
    expect_ok("grm unify", {"--mgrm", "list.txt", "--unify-grm", "--out", "o"},
              {"grm", "unify", "--mgrm", "list.txt", "--out", "o"});
    expect_ok("grm subtract", {"--mgrm-bin", "list.txt", "--subtract-grm", "--out", "o"},
              {"grm", "subtract", "--mgrm", "list.txt", "--out", "o"});
    expect_ok("grm singleton", {"--grm", "g", "--grm-singleton", "0.05", "--make-grm", "--out", "o"},
              {"grm", "singleton", "0.05", "--grm", "g", "--out", "o"});
    expect_ok("grm cutoff v2", {"--grm", "g", "--grm-cutoff", "0.025", "--out", "o"},
              {"grm", "cutoff", "--grm", "g", "--grm-cutoff", "0.025", "--out", "o"});
    expect_ok("grm cutoff adjustment routes write",
              {"--grm", "g", "--grm-cutoff", "0.025", "--grm-adj", "0.5", "--out", "o"},
              {"grm", "write", "--grm", "g", "--grm-cutoff", "0.025", "--grm-adj", "0.5", "--out", "o"});
    expect_ok("grm cutoff dc routes write",
              {"--grm", "g", "--grm-cutoff", "0.025", "--dc", "0", "--update-sex", "s.txt", "--out", "o"},
              {"grm", "write", "--grm", "g", "--grm-cutoff", "0.025", "--dc", "0", "--update-sex", "s.txt",
               "--out", "o"});
    expect_ok("grm cutoff gz routes write",
              {"--grm-gz", "g", "--grm-cutoff", "0.025", "--out", "o"},
              {"grm", "write", "--grm", "g", "--input-format", "gz", "--grm-cutoff", "0.025", "--out", "o"});
    expect_ok("grm cutoff mgrm routes write",
              {"--mgrm-bin", "list.txt", "--grm-cutoff", "0.025", "--out", "o"},
              {"grm", "write", "--mgrm", "list.txt", "--grm-cutoff", "0.025", "--out", "o"});
    expect_ok("grm cutoff detail",
              {"--grm", "g", "--grm-cutoff", "0.025", "--cutoff-detail", "--make-grm", "--out", "o"},
              {"grm", "cutoff", "--grm", "g", "--grm-cutoff", "0.025", "--cutoff-detail", "--out", "o"});
    expect_ok("grm write gz",
              {"--grm-bin", "g", "--grm-cutoff-v1", "0.05", "--grm-adj", "0", "--make-grm-gz", "--out", "o"},
              {"grm", "write", "--output-format", "gz", "--grm", "g", "--grm-cutoff", "0.05", "--grm-adj",
               "0", "--out", "o"});
    expect_ok("grm prune big-k dense",
              {"--grm", "g", "--make-bK", "0.05", "--save-ram", "--make-grm-gz", "--out", "o"},
              {"grm", "prune-big-k", "--threshold", "0.05", "--output-format", "gz", "--grm", "g", "--out",
               "o"});
    expect_ok("grm prune big-k custom value", {"--grm", "g", "--make-bK", "0.05", "1", "--out", "o"},
              {"grm", "prune-big-k", "--threshold", "0.05", "--set-value", "1", "--grm", "g", "--out", "o"});
    expect_ok("grm prune big-k sparse", {"--grm", "g", "--make-bK-sparse", "0.05", "--out", "o"},
              {"grm", "prune-big-k", "--threshold", "0.05", "--sparse", "--grm", "g", "--out", "o"});
    expect_ok("grm prune big-k sparse custom",
              {"--grm", "g", "--make-bK-sparse", "0.05", "0.5", "--out", "o"},
              {"grm", "prune-big-k", "--threshold", "0.05", "--sparse", "--set-value", "0.5", "--grm", "g",
               "--out", "o"});
    expect_ok("grm missing --grm routes to input", {"--pca", "--out", "o"},
              {"grm", "pca", "--out", "o"});
    expect_error("grm pca too many values", {"--grm", "g", "--pca", "5", "6"});
    expect_error("grm unify rejects gz", {"--mgrm-gz", "l", "--unify-grm"});
    expect_error("grm bigk both", {"--grm", "g", "--make-bK", "0.05", "--make-bK-sparse", "0.05"});
    expect_error("grm multiple input actions", {"--grm", "g", "--pca", "--grm-align"});
}

void check_reml_he_mlma() {
    expect_ok("reml univariate",
              {"--reml", "--grm", "g", "--pheno", "p.phen", "--reml-alg", "1", "--reml-maxit", "50",
               "--reml-priors", "0.5", "0.5", "--reml-no-constrain", "--reml-inv-mtd", "1",
               "--reml-diagV-adj", "1", "--reml-diag-mul", "0.02", "--reml-lrt", "1",
               "--reml-force-converge", "--reml-allow-no-converge", "--reml-amzvc", "--reml-bending",
               "--reml-diag-one", "--reml-pred-rand", "--reml-est-fix", "--reml-est-fix-varcov",
               "--reml-wfam", "--reml-res-diag", "w.txt", "--out", "o"},
              {"reml", "univariate", "--grm", "g", "--pheno", "p.phen", "--algorithm", "1", "--maxit", "50",
               "--priors", "0.5", "0.5", "--no-constrain", "--inversion", "1", "--diag-adj", "1",
               "--diag-mul", "0.02", "--lrt", "1", "--force-converge", "--allow-no-converge", "--amzvc",
               "--bending", "--diag-one", "--pred-rand", "--est-fix", "--est-fix-varcov", "--within-family",
               "--res-diag", "w.txt", "--out", "o"});
    expect_ok("reml implicit via no-constrain",
              {"--grm-gz", "g", "--pheno", "p.phen", "--reml-no-constrain", "--reml-priors-var", "-0.1",
               "0.9", "--reml-no-lrt", "--out", "o"},
              {"reml", "univariate", "--grm", "g", "--input-format", "gz", "--pheno", "p.phen",
               "--no-constrain", "--priors-var", "-0.1", "0.9", "--no-lrt", "--out", "o"});
    expect_ok("reml null model", {"--reml", "--pheno", "p.phen", "--reml-fixed-var", "1.0", "--out", "o"},
              {"reml", "univariate", "--pheno", "p.phen", "--fixed-var", "1.0", "--out", "o"});
    expect_ok("reml bivariate",
              {"--reml-bivar", "3", "1", "--mgrm", "m.txt", "--pheno", "p.phen", "--reml-bivar-prevalence",
               "0.1", "0.2", "--reml-bivar-nocove", "--reml-bivar-lrt-rg", "0", "--reml-bivar-no-constrain",
               "--out", "o"},
              {"reml", "bivariate", "3", "1", "--mgrm", "m.txt", "--pheno", "p.phen", "--prevalence", "0.1",
               "0.2", "--ignore-residual-covariance", "--fixed-correlation", "0",
               "--no-correlation-constrain", "--out", "o"});
    expect_error("reml both uni and bivar", {"--reml", "--reml-bivar", "--grm", "g", "--pheno", "p"});

    expect_ok("he univariate", {"--HEreg", "--grm-bin", "g", "--pheno", "p.phen", "--mpheno", "2", "--out", "o"},
              {"he", "univariate", "--grm", "g", "--pheno", "p.phen", "--mpheno", "2", "--out", "o"});
    expect_ok("he bivariate", {"--HEreg-bivar", "1", "2", "--mgrm", "m", "--pheno", "p.phen", "--out", "o"},
              {"he", "bivariate", "1", "2", "--mgrm", "m", "--pheno", "p.phen", "--out", "o"});
    expect_error("he gz rejected", {"--HEreg", "--grm-gz", "g", "--pheno", "p.phen"});
    expect_error("he both uni and bivar", {"--HEreg", "--HEreg-bivar", "--grm", "g", "--pheno", "p"});

    expect_ok("mlma model",
              {"--mlma", "--bfile", "toy", "--grm", "g", "--mlma-subtract-grm", "sub", "--pheno", "p.phen",
               "--mlma-no-adj-covar", "--mlma-no-preadj-covar", "--reml-no-constrain", "--out", "o"},
              {"mlma", "model", "--bfile", "toy", "--grm", "g", "--subtract-grm", "sub", "--pheno", "p.phen",
               "--no-adjust-covariates", "--no-constrain", "--out", "o"});
    expect_ok("mlma loco inbred",
              {"--mlma-loco", "--bfile", "toy", "--pheno", "p.phen", "--make-grm-inbred", "--reml-wfam",
               "--out", "o"},
              {"mlma", "loco", "--bfile", "toy", "--pheno", "p.phen", "--inbred", "--within-family", "--out",
               "o"});
    expect_error("mlma both", {"--mlma", "--mlma-loco", "--bfile", "toy", "--pheno", "p"});
}

void check_fastgwa_cojo_bat_acat() {
    expect_ok("fastgwa lr envir",
              {"--fastGWA-lr", "--bfile", "toy", "--pheno", "p", "--envir", "e", "--noSandwich",
               "--test-covar", "t", "--out", "o"},
              {"fastgwa", "lr", "--bfile", "toy", "--pheno", "p", "--envir", "e", "--no-sandwich",
               "--test-covar", "t", "--out", "o"});
    expect_ok("fastgwa mlm residual",
              {"--fastGWA-mlm", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p",
               "--save-fastGWA-mlm-residual", "--out", "o"},
              {"fastgwa", "mlm", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p", "--save-residual",
               "--out", "o"});
    expect_ok("fastgwa exact inverse",
              {"--fastGWA-mlm-exact", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p", "--cg",
               "--out", "o"},
              {"fastgwa", "exact", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p", "--inverse", "cg",
               "--out", "o"});
    expect_ok("fastgwa binary",
              {"--fastGWA-mlm-binary", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p", "--out", "o"},
              {"fastgwa", "binary", "--bfile", "toy", "--grm-sparse", "sp", "--pheno", "p", "--out", "o"});
    expect_ok("fastgwa load-model burden",
              {"--load-model", "mdl", "--bfile", "toy", "--burden", "--set-list", "s.txt", "--out", "o"},
              {"fastgwa", "load-model", "mdl", "--bfile", "toy", "--burden", "--set-list", "s.txt", "--out",
               "o"});
    expect_error("fastgwa two modes", {"--fastGWA-lr", "--fastGWA-mlm", "--bfile", "toy"});
    expect_error("fastgwa two inverses",
                 {"--fastGWA-mlm-exact", "--bfile", "toy", "--ldlt", "--llt"});

    expect_ok("cojo select gc auto",
              {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-slct", "--cojo-p", "5e-8", "--cojo-wind",
               "10000", "--cojo-collinear", "0.9", "--cojo-gc", "--restrict-output-pC", "0.01", "--out", "o"},
              {"cojo", "select", "--bfile", "toy", "--summary-file", "s.ma", "--p-cutoff", "5e-8",
               "--window-kb", "10000", "--collinearity", "0.9", "--genomic-control", "auto",
               "--conditional-output-p", "0.01", "--out", "o"});
    expect_ok("cojo forward top snps",
              {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-forward", "--cojo-top-SNPs", "5", "--out",
               "o"},
              {"cojo", "select", "--method", "forward", "--bfile", "toy", "--summary-file", "s.ma",
               "--top-snps", "5", "--out", "o"});
    expect_ok("cojo joint backward combo",
              {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-joint", "--cojo-backward", "--out", "o"},
              {"cojo", "select", "--method", "backward", "--bfile", "toy", "--summary-file", "s.ma", "--out",
               "o"});
    expect_ok("cojo joint gc val",
              {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-joint", "--cojo-gc", "1.2", "--out", "o"},
              {"cojo", "joint", "--bfile", "toy", "--summary-file", "s.ma", "--genomic-control", "1.2",
               "--out", "o"});
    expect_ok("cojo cond", {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-cond", "c.txt", "--out", "o"},
              {"cojo", "cond", "c.txt", "--bfile", "toy", "--summary-file", "s.ma", "--out", "o"});
    expect_ok("cojo sblup", {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-sblup", "100", "--out", "o"},
              {"cojo", "sblup", "100", "--bfile", "toy", "--summary-file", "s.ma", "--out", "o"});
    expect_error("cojo conflicting methods",
                 {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-forward", "--cojo-backward"});
    expect_error("cojo conflicting modes",
                 {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-cond", "c", "--cojo-sblup", "10"});

    expect_ok("fastbat gene",
              {"--bfile", "toy", "--fastBAT", "s.ma", "--fastBAT-gene-list", "g.list", "--fastBAT-wind",
               "50", "--fastBAT-ld-cutoff", "0.9", "--fastBAT-write-snpset", "--cojo-gc", "--out", "o"},
              {"fastbat", "gene", "s.ma", "g.list", "--bfile", "toy", "--window-kb", "50", "--ld-cutoff",
               "0.9", "--write-snpset", "--genomic-control", "auto", "--out", "o"});
    expect_ok("fastbat set",
              {"--bfile", "toy", "--fastBAT", "s.ma", "--fastBAT-set-list", "set.txt", "--out", "o"},
              {"fastbat", "set", "s.ma", "set.txt", "--bfile", "toy", "--out", "o"});
    expect_ok("fastbat seg bare", {"--bfile", "toy", "--fastBAT", "s.ma", "--fastBAT-seg", "--out", "o"},
              {"fastbat", "segment", "s.ma", "--bfile", "toy", "--out", "o"});
    expect_ok("fastbat seg size",
              {"--bfile", "toy", "--fastBAT", "s.ma", "--fastBAT-seg", "200", "--out", "o"},
              {"fastbat", "segment", "s.ma", "200", "--bfile", "toy", "--out", "o"});
    expect_ok("mbat gene",
              {"--bfile", "toy", "--mBAT-combo", "s.ma", "--mBAT-gene-list", "g.list", "--mBAT-wind", "50",
               "--mBAT-svd-gamma", "0.9", "--mBAT-write-snpset", "--mBAT-print-all-p", "--out", "o"},
              {"mbat", "gene", "s.ma", "g.list", "--bfile", "toy", "--window-kb", "50", "--svd-gamma", "0.9",
               "--write-snpset", "--print-all-p", "--out", "o"});
    expect_ok("mbat set",
              {"--bfile", "toy", "--mBAT-combo", "s.ma", "--mBAT-set-list", "set.txt", "--out", "o"},
              {"mbat", "set", "s.ma", "set.txt", "--bfile", "toy", "--out", "o"});
    expect_error("fastbat missing submode", {"--bfile", "toy", "--fastBAT", "s.ma"});
    expect_error("mbat missing submode", {"--bfile", "toy", "--mBAT-combo", "s.ma"});

    expect_ok("acat default out", {"--acat", "--gene-list", "g", "--snp-list", "s", "--wind", "10"},
              {"acat", "--gene-list", "g", "--snp-list", "s", "--wind", "10", "--out", "acat_res.csv"});
    expect_ok("acat explicit out", {"--acat", "--gene-list", "g", "--snp-list", "s", "--out", "res.csv"},
              {"acat", "--gene-list", "g", "--snp-list", "s", "--out", "res.csv"});
}

void check_ld_pop_mr_eqtl_simu_data() {
    expect_ok("ld blocks",
              {"--bfile", "toy", "--ld", "snps.txt", "--ld-wind", "1000", "--ld-sig", "0.05", "--ld-i",
               "--save-ram", "--out", "o"},
              {"ld", "blocks", "snps.txt", "--bfile", "toy", "--window-kb", "1000", "--alpha", "0.05",
               "--include-q", "--out", "o"});
    expect_ok("ld prune",
              {"--bfile", "toy", "--ld-pruning", "0.2", "--ld-pruning-wind", "500", "--out", "o"},
              {"ld", "prune", "0.2", "--bfile", "toy", "--window-kb", "500", "--out", "o"});
    expect_ok("ld score",
              {"--bfile", "toy", "--ld-score", "--make-grm-wt-wind", "1000", "--ld-rsq-cutoff", "0.01",
               "--ld-score-adj", "--out", "o"},
              {"ld", "score", "--bfile", "toy", "--window-kb", "1000", "--rsq-cutoff", "0.01", "--adjust",
               "--out", "o"});
    expect_ok("ld score multi combo",
              {"--bfile", "toy", "--ld-score", "--ld-score-multi", "sets.txt", "--out", "o"},
              {"ld", "score-multi", "sets.txt", "--bfile", "toy", "--out", "o"});
    expect_ok("ld score region",
              {"--ld-score-region", "200", "--ld-file", "s.score.ld", "--out", "o"},
              {"ld", "score-region", "200", "--score-file", "s.score.ld", "--out", "o"});
    expect_ok("ld max rsq", {"--bfile", "toy", "--ld-max-rsq", "--out", "o"},
              {"ld", "max-rsq", "--bfile", "toy", "--out", "o"});
    expect_ok("ld matrix", {"--bfile", "toy", "--ld-matrix", "--r2", "--ld-wind", "500", "--out", "o"},
              {"ld", "matrix", "--bfile", "toy", "--r2", "--window-kb", "500", "--out", "o"});
    expect_error("ld two modes", {"--bfile", "toy", "--ld-score", "--ld-matrix"});

    expect_ok("paa", {"--bfile", "toy", "--paa", "anc.txt", "--out", "o"},
              {"paa", "anc.txt", "--bfile", "toy", "--out", "o"});
    expect_ok("ibc", {"--bfile", "toy", "--ibc", "--out", "o"},
              {"ibc", "--bfile", "toy", "--out", "o"});
    expect_ok("ibc all", {"--bfile", "toy", "--ibc-all", "--out", "o"},
              {"ibc", "--all", "--bfile", "toy", "--out", "o"});
    expect_ok("fst", {"--bfile", "toy", "--fst", "--sub-popu", "g.txt", "--out", "o"},
              {"fst", "--bfile", "toy", "--subpopulation-file", "g.txt", "--out", "o"});
    expect_ok("pc load", {"--bfile", "toy", "--pc-loading", "pc", "--out", "o"},
              {"pc", "load", "pc", "--bfile", "toy", "--out", "o"});
    expect_ok("pc project", {"--bfile", "toy", "--project-loading", "pcl", "5", "--out", "o"},
              {"pc", "project", "pcl", "5", "--bfile", "toy", "--out", "o"});
    expect_ok("gwas-adj-pc",
              {"--bfile", "toy", "--pc-loading", "pc", "--gwas-adj-pc", "list.txt", "--gwas-adj-pc-wind",
               "5000", "--out", "o"},
              {"gwas-adj-pc", "pc", "list.txt", "--bfile", "toy", "--window-kb", "5000", "--out", "o"});
    expect_error("gwas-adj-pc missing pc-loading",
                 {"--bfile", "toy", "--gwas-adj-pc", "list.txt", "--out", "o"});

    expect_ok("gsmr",
              {"--bfile", "toy", "--gsmr-file", "exp.txt", "out.txt", "--gsmr-direction", "2", "--gsmr-so",
               "1", "--gsmr-snp-min", "10", "--effect-plot", "--out", "o"},
              {"gsmr", "exp.txt", "out.txt", "--bfile", "toy", "--direction", "2", "--sample-overlap", "1",
               "--snp-min", "10", "--effect-plot", "--out", "o"});
    expect_ok("mtcojo",
              {"--bfile", "toy", "--mtcojo-file", "t.txt", "--mtcojo-bxy", "b.txt", "--gsmr-snp", "5",
               "--out", "o"},
              {"mtcojo", "t.txt", "--bfile", "toy", "--bxy-file", "b.txt", "--snp-min", "5", "--out", "o"});
    expect_error("mr both", {"--bfile", "toy", "--gsmr-file", "e", "o", "--mtcojo-file", "t"});

    expect_ok("erm gz alg", {"--efile", "e.txt", "--make-erm-gz", "--make-erm-alg", "2", "--out", "o"},
              {"erm", "--efile", "e.txt", "--output-format", "gz", "--algorithm", "2", "--out", "o"});
    expect_ok("ecojo select",
              {"--efile", "e.txt", "--ecojo", "s.ma", "--ecojo-slct", "--ecojo-p", "1e-5",
               "--ecojo-collinear", "0.8", "--out", "o"},
              {"ecojo", "select", "s.ma", "--efile", "e.txt", "--p-cutoff", "1e-5", "--collinearity", "0.8",
               "--out", "o"});
    expect_ok("ecojo blup", {"--e-cor", "c.txt", "--ecojo", "s.ma", "--ecojo-blup", "0.5", "--out", "o"},
              {"ecojo", "blup", "s.ma", "0.5", "--e-cor", "c.txt", "--out", "o"});
    expect_error("ecojo missing summary", {"--efile", "e.txt", "--ecojo-slct"});

    expect_ok("simu qt",
              {"--bfile", "toy", "--simu-qt", "--simu-causal-loci", "q.txt", "--simu-rep", "3",
               "--simu-hsq", "0.5", "--simu-seed", "1234", "--simu-eff-mod", "1", "--simu-embayesb",
               "--simu-ouput-causal", "--out", "o"},
              {"simu", "qt", "--bfile", "toy", "--causal", "q.txt", "--rep", "3", "--hsq", "0.5", "--seed",
               "1234", "--effect-model", "1", "--em-bayes-b", "--output-causal", "--out", "o"});
    expect_ok("simu cc",
              {"--bfile", "toy", "--simu-cc", "50", "50", "--simu-k", "0.1", "--simu-causal-loci", "q.txt",
               "--out", "o"},
              {"simu", "cc", "50", "50", "--bfile", "toy", "--prevalence", "0.1", "--causal", "q.txt",
               "--out", "o"});
    expect_error("simu cc bad arity", {"--bfile", "toy", "--simu-cc", "50"});

    expect_ok("blup-snp", {"--bfile", "toy", "--blup-snp", "a.indi.blp", "--out", "o"},
              {"blup-snp", "a.indi.blp", "--bfile", "toy", "--out", "o"});
    expect_ok("hapmap-distance", {"--bfile", "toy", "--hapmap-genet-dst", "map_", "--out", "o"},
              {"hapmap-distance", "map_", "--bfile", "toy", "--out", "o"});

    expect_ok("data make-bed", {"--bfile", "toy", "--make-bed", "--out", "o"},
              {"data", "make-bed", "--bfile", "toy", "--out", "o"});
    expect_ok("data freq plink", {"--bfile", "toy", "--freq", "--out", "o"},
              {"data", "freq", "--bfile", "toy", "--out", "o"});
    expect_ok("data freq dosage", {"--dosage-mach", "d", "i", "--freq", "--out", "o"},
              {"data", "freq-v1", "--dosage-mach", "d", "i", "--out", "o"});
    expect_ok("data freq-v1", {"--bfile", "toy", "--freq-v1", "--out", "o"},
              {"data", "freq-v1", "--bfile", "toy", "--out", "o"});
    expect_ok("data freqx", {"--bfile", "toy", "--freqx", "--out", "o"},
              {"data", "freq-x", "--bfile", "toy", "--out", "o"});
    expect_ok("data recode nomiss", {"--bfile", "toy", "--recode-nomiss", "--out", "o"},
              {"data", "recode", "--method", "nomiss", "--bfile", "toy", "--out", "o"});
    expect_ok("data recode std", {"--bfile", "toy", "--recode-std", "--out", "o"},
              {"data", "recode", "--method", "std", "--bfile", "toy", "--out", "o"});
    expect_ok("data recodet raw", {"--bfile", "toy", "--recodet", "raw", "--out", "o"},
              {"data", "recode-transposed", "--method", "raw", "--bfile", "toy", "--out", "o"});
    expect_ok("data sum-geno-x", {"--bfile", "toy", "--sum-geno-x", "--out", "o"},
              {"data", "sum-geno-x", "--bfile", "toy", "--out", "o"});
    expect_ok("data raw illumina",
              {"--raw-files", "f.list", "--raw-summary", "s.txt", "--gencall", "0.7", "--out", "o"},
              {"data", "raw-illumina", "f.list", "s.txt", "--gencall", "0.7", "--out", "o"});
    expect_ok("data test-covar", {"--test-covar", "tpl.txt", "--covar", "c.txt", "--out", "o"},
              {"data", "test-covar", "tpl.txt", "--covar", "c.txt", "--out", "o"});
    expect_error("data raw missing summary", {"--raw-files", "f.list", "--out", "o"});
}

void check_noops_and_errors() {
    // Practical compatibility: historical no-ops are silently ignored.
    expect_ok("no-ops skipped",
              {"--bfile", "toy", "--make-grm", "--noblas", "--num-vec", "10", "--trace-exact", "--bfile2",
               "other", "--out", "o"},
              {"grm", "build", "--raw-full-sample", "--bfile", "toy", "--out", "o"});
    expect_ok("reml bendV noop skipped",
              {"--reml", "--grm", "g", "--pheno", "p", "--reml-bendV", "--out", "o"},
              {"reml", "univariate", "--grm", "g", "--pheno", "p", "--out", "o"});
    expect_ok("cojo actual geno noop skipped",
              {"--bfile", "toy", "--cojo-file", "s.ma", "--cojo-slct", "--cojo-actual-geno", "--out", "o"},
              {"cojo", "select", "--bfile", "toy", "--summary-file", "s.ma", "--out", "o"});

    // Obsolete/unsupported flags fail cleanly.
    expect_error("unsupported --fastGWA", {"--fastGWA", "--bfile", "toy"}, "obsolete");
    expect_error("unsupported --fastGWA-gram", {"--fastGWA-gram", "--bfile", "toy"}, "obsolete");
    expect_error("unsupported --gsmr-alg", {"--gsmr-alg", "0"}, "superseded");
    expect_error("unsupported --heidi-snp", {"--heidi-snp", "5"}, "superseded");
    expect_error("unsupported --clump-p1", {"--clump-p1", "1e-5"}, "superseded");
    expect_error("unsupported --bed", {"--bed", "toy.bed"}, "not a supported");
    expect_error("unsupported --dosage", {"--dosage", "a"}, "not a supported");

    // Syntax / structural errors.
    expect_error("unknown flag", {"--not-a-real-flag"}, "unknown legacy option");
    expect_error("duplicate flag", {"--freq", "--freq"}, "duplicate option");
    expect_error("no trigger", {"--bfile", "toy", "--out", "o"}, "no analysis has been launched");
    expect_error("multiple families", {"--bfile", "toy", "--make-grm", "--freq", "--out", "o"},
                 "multiple main analysis options");
    expect_error("leading positional", {"bareword"}, "must start with");
}

void check_help_flag_views() {
    const std::vector<std::string_view>& raw_flags = cli::legacy_raw_flags();
    check(raw_flags.size() == 277, "legacy raw help flag count must be 277");
    check(std::is_sorted(raw_flags.begin(), raw_flags.end()), "raw help flags must be sorted");
    check(std::adjacent_find(raw_flags.begin(), raw_flags.end()) == raw_flags.end(),
          "raw help flags must be unique");

    const std::string_view expected_noops[] = {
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
    };
    for (const std::string_view flag : expected_noops) {
        check(!std::binary_search(raw_flags.begin(), raw_flags.end(), flag),
              "no-op flag appears in raw help list: " + std::string(flag));
    }

    const std::string_view unsupported[] = {
        "--bed",
        "--clump-p1",
        "--dosage",
        "--fastGWA",
        "--fastGWA-gram",
        "--gsmr-alg",
        "--heidi-snp",
    };
    for (const std::string_view flag : unsupported) {
        check(!std::binary_search(raw_flags.begin(), raw_flags.end(), flag),
              "unsupported flag appears in raw help list: " + std::string(flag));
    }

    const std::string_view expected_raw_samples[] = {
        "--HEreg",
        "--cojo-top-SNPs",
        "--device",
        "--fastGWA-lr",
        "--gpu-id",
        "--noSandwich",
        "--reml-diagV-adj",
    };
    for (const std::string_view flag : expected_raw_samples) {
        check(std::binary_search(raw_flags.begin(), raw_flags.end(), flag),
              "expected raw help flag missing: " + std::string(flag));
    }
}

} // namespace

int main() {
    check_detection();
    check_help_flag_views();
    check_grm_build();
    check_grm_input();
    check_reml_he_mlma();
    check_fastgwa_cojo_bat_acat();
    check_ld_pop_mr_eqtl_simu_data();
    check_noops_and_errors();
    return failures == 0 ? 0 : 1;
}
