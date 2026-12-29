// Translates raw legacy GCTA `--flag` invocations into the typed subcommand
// grammar accepted by `cli::run_next`. Pure transformation: no logger, no
// thread state, no filesystem access.

#include "cli/LegacyTranslator.h"

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace cli {
namespace {

enum class LegacyFamily {
    None,
    Acat,
    FastGwa,
    Mr,
    Erm,
    Ecojo,
    Cojo,
    Bat,
    Mlma,
    Reml,
    He,
    Simulation,
    BlupSnp,
    HapmapDistance,
    PopulationPc,
    Ld,
    Data,
    Grm,
};

struct ParsedFlag {
    std::string name_;
    std::vector<std::string> values_;
};

// Map of parsed flags (preserving first-occurrence order via `order_`) plus
// quick lookup.
struct LegacyTokenMap {
    std::vector<ParsedFlag> entries_;
    std::map<std::string, std::size_t> index_;

    bool has(const std::string& flag) const {
        return index_.find(flag) != index_.end();
    }

    const std::vector<std::string>& values(const std::string& flag) const {
        static const std::vector<std::string> EMPTY;
        const auto iter = index_.find(flag);
        return iter == index_.end() ? EMPTY : entries_[iter->second].values_;
    }

    bool any_of(std::initializer_list<const char*> flags) const {
        for (const char* flag : flags) {
            if (has(flag)) return true;
        }
        return false;
    }
};

// Complete inventory of accepted legacy flags (matching the 293 flags of
// tests/cli_ledger.json plus typed runtime pass-through flags such as
// `--device` and `--gpu-id` so legacy invocations can also select GPU
// backends).
const std::set<std::string_view>& known_legacy_flags() {
    static const std::set<std::string_view> FLAGS = {
        "--HEreg",
        "--HEreg-bivar",
        "--acat",
        "--autosome",
        "--autosome-num",
        "--bed",
        "--bfile",
        "--bfile2",
        "--bgen",
        "--bim",
        "--blup-snp",
        "--bpfile",
        "--burden",
        "--c-inf",
        "--c-inf-no-filter",
        "--cg",
        "--chr",
        "--clump-kb",
        "--clump-p1",
        "--clump-r2",
        "--cojo-actual-geno",
        "--cojo-backward",
        "--cojo-collinear",
        "--cojo-cond",
        "--cojo-file",
        "--cojo-forward",
        "--cojo-gc",
        "--cojo-joint",
        "--cojo-p",
        "--cojo-sblup",
        "--cojo-slct",
        "--cojo-stepwise",
        "--cojo-top-SNPs",
        "--cojo-wind",
        "--covar",
        "--covar-maxlevel",
        "--cutoff-detail",
        "--cv-threshold",
        "--cvblup",
        "--dc",
        "--device",
        "--diff-freq",
        "--dominance",
        "--dosage",
        "--dosage-beagle",
        "--dosage-call",
        "--dosage-mach",
        "--dosage-mach-gz",
        "--e-cor",
        "--ecojo",
        "--ecojo-blup",
        "--ecojo-collinear",
        "--ecojo-p",
        "--ecojo-slct",
        "--effect-plot",
        "--efile",
        "--envir",
        "--est-vg",
        "--exclude",
        "--exclude-region-bp",
        "--exclude-region-snp",
        "--exclude-snp",
        "--extract",
        "--extract-region-bp",
        "--extract-region-snp",
        "--extract-snp",
        "--fam",
        "--fastBAT",
        "--fastBAT-gene-list",
        "--fastBAT-ld-cutoff",
        "--fastBAT-seg",
        "--fastBAT-set-list",
        "--fastBAT-wind",
        "--fastBAT-write-snpset",
        "--fastGWA",
        "--fastGWA-gram",
        "--fastGWA-lr",
        "--fastGWA-mlm",
        "--fastGWA-mlm-binary",
        "--fastGWA-mlm-exact",
        "--force-gwa",
        "--freq",
        "--freq-v1",
        "--freqx",
        "--fst",
        "--ge",
        "--gencall",
        "--gene-list",
        "--geno",
        "--gpu-id",
        "--grid-size",
        "--grm",
        "--grm-adj",
        "--grm-align",
        "--grm-bin",
        "--grm-cutoff",
        "--grm-cutoff-v1",
        "--grm-gz",
        "--grm-singleton",
        "--grm-sparse",
        "--gsmr-alg",
        "--gsmr-direction",
        "--gsmr-file",
        "--gsmr-ld-fdr",
        "--gsmr-snp",
        "--gsmr-snp-min",
        "--gsmr-so",
        "--gsmr2-beta",
        "--gwa-no-constrain",
        "--gwas-adj-pc",
        "--gwas-adj-pc-wind",
        "--gwas-thresh",
        "--gxe",
        "--gxqe",
        "--h2-limit",
        "--hapmap-genet-dst",
        "--hard-call-thresh",
        "--heidi-snp",
        "--heidi-thresh",
        "--ibc",
        "--ibc-all",
        "--imput-rsq",
        "--info",
        "--inv-t1",
        "--joint-covar",
        "--keep",
        "--ld",
        "--ld-file",
        "--ld-i",
        "--ld-matrix",
        "--ld-max-rsq",
        "--ld-pruning",
        "--ld-pruning-wind",
        "--ld-rsq-cutoff",
        "--ld-score",
        "--ld-score-adj",
        "--ld-score-multi",
        "--ld-score-region",
        "--ld-sig",
        "--ld-step",
        "--ld-wind",
        "--ldlt",
        "--llt",
        "--load-inv",
        "--load-model",
        "--lscg",
        "--mBAT-combo",
        "--mBAT-gene-list",
        "--mBAT-print-all-p",
        "--mBAT-set-list",
        "--mBAT-svd-gamma",
        "--mBAT-wind",
        "--mBAT-write-snpset",
        "--maf",
        "--make-bK",
        "--make-bK-sparse",
        "--make-bed",
        "--make-erm",
        "--make-erm-alg",
        "--make-erm-gz",
        "--make-grm",
        "--make-grm-alg",
        "--make-grm-bin",
        "--make-grm-d",
        "--make-grm-d-bin",
        "--make-grm-d-gz",
        "--make-grm-d-part",
        "--make-grm-d-v1",
        "--make-grm-f3",
        "--make-grm-gz",
        "--make-grm-inbred",
        "--make-grm-inbred-bin",
        "--make-grm-inbred-gz",
        "--make-grm-part",
        "--make-grm-v1",
        "--make-grm-wt-wind",
        "--make-grm-xchr",
        "--make-grm-xchr-bin",
        "--make-grm-xchr-gz",
        "--make-grm-xchr-part",
        "--max-maf",
        "--mbfile",
        "--mbgen",
        "--mbpfile",
        "--mgrm",
        "--mgrm-bin",
        "--mgrm-gz",
        "--min-mac",
        "--mlma",
        "--mlma-loco",
        "--mlma-no-adj-covar",
        "--mlma-no-preadj-covar",
        "--mlma-subtract-grm",
        "--model-only",
        "--mpfile",
        "--mpheno",
        "--mtcojo-bxy",
        "--mtcojo-file",
        "--no-marker",
        "--noSandwich",
        "--noblas",
        "--nofilter",
        "--num-vec",
        "--optimal-rho",
        "--out",
        "--paa",
        "--pardiso",
        "--pc-loading",
        "--pca",
        "--pfile",
        "--pheno",
        "--prevalence",
        "--project-loading",
        "--qcovar",
        "--r",
        "--r2",
        "--raw-files",
        "--raw-summary",
        "--rcovar",
        "--recode",
        "--recode-nomiss",
        "--recode-std",
        "--recodet",
        "--ref-ld-chr",
        "--rel-only",
        "--reml",
        "--reml-alg",
        "--reml-allow-no-converge",
        "--reml-amzvc",
        "--reml-bendV",
        "--reml-bending",
        "--reml-bivar",
        "--reml-bivar-lrt-rg",
        "--reml-bivar-no-constrain",
        "--reml-bivar-nocove",
        "--reml-bivar-prevalence",
        "--reml-detail",
        "--reml-diag-mul",
        "--reml-diag-one",
        "--reml-diagV-adj",
        "--reml-est-fix",
        "--reml-est-fix-varcov",
        "--reml-fixed-var",
        "--reml-force-converge",
        "--reml-inv-mtd",
        "--reml-lrt",
        "--reml-maxit",
        "--reml-no-constrain",
        "--reml-no-lrt",
        "--reml-pred-rand",
        "--reml-priors",
        "--reml-priors-var",
        "--reml-res-diag",
        "--reml-wfam",
        "--remove",
        "--restrict-output-pC",
        "--rm-high-ld",
        "--sample",
        "--save-bin",
        "--save-fastGWA-mlm-residual",
        "--save-inv",
        "--save-pheno",
        "--save-ram",
        "--seed",
        "--set-list",
        "--simu-causal-loci",
        "--simu-cc",
        "--simu-eff-mod",
        "--simu-embayesb",
        "--simu-hsq",
        "--simu-k",
        "--simu-ouput-causal",
        "--simu-qt",
        "--simu-rep",
        "--simu-seed",
        "--snp-list",
        "--sparse-cutoff",
        "--ssq",
        "--sub-popu",
        "--subtract-grm",
        "--sum-geno-x",
        "--tao-start",
        "--tcg",
        "--test-covar",
        "--thread-num",
        "--threads",
        "--trace-exact",
        "--unify-grm",
        "--update-freq",
        "--update-imput-rsq",
        "--update-ref-allele",
        "--update-sex",
        "--verbose",
        "--w-ld-chr",
        "--wind",
    };
    return FLAGS;
}

// Historical no-op flags that never changed scientific output in GCTA 1.94/1.95
// and are safely ignored in legacy compatibility mode.
bool is_noop_flag(std::string_view flag) {
    static const std::set<std::string_view> NOOPS = {
        "--bfile2",
        "--cojo-actual-geno",
        "--gwa-no-constrain",
        "--ld-step",
        "--no-marker",
        "--noblas",
        "--num-vec",
        "--reml-bendV",
        "--ssq",
        "--trace-exact",
    };
    return NOOPS.find(flag) != NOOPS.end();
}

// Obsolete flags that were already explicit runtime errors in GCTA 1.94/1.95.
std::string unsupported_flag_error(std::string_view flag) {
    if (flag == "--fastGWA") {
        return "--fastGWA is obsolete; use --fastGWA-mlm, --fastGWA-mlm-exact, --fastGWA-lr, "
               "or 'gcta fastgwa <action>'";
    }
    if (flag == "--fastGWA-gram") {
        return "--fastGWA-gram is obsolete; use --fastGWA-mlm or 'gcta fastgwa mlm'";
    }
    if (flag == "--gsmr-alg") {
        return "--gsmr-alg has been superseded by --gsmr-direction";
    }
    if (flag == "--heidi-snp") {
        return "--heidi-snp has been superseded by --gsmr-snp-min";
    }
    if (flag == "--clump-p1") {
        return "--clump-p1 has been superseded by --gwas-thresh";
    }
    if (flag == "--bed") {
        return "--bed is not a supported genotype input option; use --bfile";
    }
    if (flag == "--dosage") {
        return "--dosage is not a supported genotype input option; use --dosage-mach, "
               "--dosage-mach-gz or --dosage-beagle";
    }
    return "";
}

bool starts_with_double_dash(std::string_view token) {
    return token.size() >= 2 && token[0] == '-' && token[1] == '-';
}

LegacyTranslateResult fail(std::string message) {
    LegacyTranslateResult result;
    result.ok_ = false;
    result.error_message_ = std::move(message);
    return result;
}

bool parse_tokens(int argc, char* argv[], LegacyTokenMap& tokens, std::string& error) {
    const std::set<std::string_view>& known = known_legacy_flags();
    for (int idx = 1; idx < argc; ++idx) {
        const std::string token = argv[idx];
        if (!starts_with_double_dash(token)) {
            if (tokens.entries_.empty()) {
                error = "an option must start with \"--\": " + token;
                return false;
            }
            tokens.entries_.back().values_.push_back(token);
            continue;
        }
        if (known.find(token) == known.end()) {
            error = "unknown legacy option '" + token + "'; run 'gcta --help' for supported commands";
            return false;
        }
        const std::string unsupported = unsupported_flag_error(token);
        if (!unsupported.empty()) {
            error = unsupported;
            return false;
        }
        if (tokens.has(token)) {
            error = "duplicate option '" + token + "'";
            return false;
        }
        tokens.index_[token] = tokens.entries_.size();
        tokens.entries_.push_back({token, {}});
    }
    return true;
}

bool has_genotype_source(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--bfile", "--mbfile", "--dosage-mach", "--dosage-mach-gz", "--dosage-beagle",
                          "--bgen", "--mbgen", "--pfile", "--bpfile", "--mpfile", "--mbpfile"});
}

bool has_dosage_source(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--dosage-mach", "--dosage-mach-gz", "--dosage-beagle"});
}

bool has_grm_input(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--grm", "--grm-bin", "--grm-gz", "--mgrm", "--mgrm-bin", "--mgrm-gz"});
}

bool has_grm_build_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--make-grm", "--make-grm-v1", "--make-grm-bin", "--make-grm-gz", "--make-grm-alg",
                          "--make-grm-f3", "--make-grm-d", "--make-grm-d-v1", "--make-grm-d-bin",
                          "--make-grm-d-gz", "--make-grm-xchr", "--make-grm-xchr-bin", "--make-grm-xchr-gz",
                          "--make-grm-inbred", "--make-grm-inbred-bin", "--make-grm-inbred-gz",
                          "--make-grm-part", "--make-grm-d-part", "--make-grm-xchr-part",
                          "--sparse-cutoff"});
}

bool has_grm_input_trigger(const LegacyTokenMap& tokens) {
    if (tokens.any_of({"--pca", "--grm-align", "--unify-grm", "--subtract-grm", "--grm-singleton",
                       "--make-bK", "--make-bK-sparse"})) {
        return true;
    }
    if (has_grm_input(tokens) && !has_genotype_source(tokens)) {
        if (tokens.any_of({"--make-grm", "--make-grm-bin", "--make-grm-v1", "--make-grm-gz",
                           "--grm-cutoff", "--grm-cutoff-v1"})) {
            return true;
        }
    }
    return false;
}

bool has_reml_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--reml", "--reml-bivar", "--reml-no-constrain", "--reml-wfam"});
}

bool has_mlma_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--mlma", "--mlma-loco"});
}

bool has_fastgwa_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--fastGWA-lr", "--fastGWA-mlm", "--fastGWA-mlm-exact",
                          "--fastGWA-mlm-binary", "--load-model"});
}

bool has_cojo_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--cojo-slct", "--cojo-stepwise", "--cojo-forward", "--cojo-backward",
                          "--cojo-joint", "--cojo-cond", "--cojo-sblup", "--cojo-top-SNPs"});
}

bool has_bat_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--fastBAT", "--mBAT-combo"});
}

bool has_ld_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--ld", "--ld-pruning", "--ld-score", "--ld-score-multi", "--ld-score-region",
                          "--ld-max-rsq", "--ld-matrix"});
}

bool has_population_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--paa", "--ibc", "--ibc-all", "--fst", "--pc-loading", "--project-loading",
                          "--gwas-adj-pc"});
}

bool has_data_trigger(const LegacyTokenMap& tokens) {
    if (tokens.any_of({"--make-bed", "--freq", "--freq-v1", "--freqx", "--recode", "--recode-nomiss",
                       "--recode-std", "--recodet", "--sum-geno-x", "--raw-files"})) {
        return true;
    }
    // Standalone --test-covar runs `data test-covar`; beside fastGWA it stays a
    // fastGWA diagnostic option.
    return tokens.has("--test-covar") && !has_fastgwa_trigger(tokens);
}

bool has_erm_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--make-erm", "--make-erm-gz", "--make-erm-alg"});
}

bool has_ecojo_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--ecojo-slct", "--ecojo-blup"});
}

bool has_mr_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--gsmr-file", "--mtcojo-file"});
}

bool has_simu_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--simu-qt", "--simu-cc"});
}

bool has_he_trigger(const LegacyTokenMap& tokens) {
    return tokens.any_of({"--HEreg", "--HEreg-bivar"});
}

LegacyFamily detect_family(const LegacyTokenMap& tokens, std::string& error) {
    std::vector<LegacyFamily> matched;
    if (tokens.has("--acat")) matched.push_back(LegacyFamily::Acat);
    if (has_fastgwa_trigger(tokens)) matched.push_back(LegacyFamily::FastGwa);
    if (has_mr_trigger(tokens)) matched.push_back(LegacyFamily::Mr);
    if (has_erm_trigger(tokens)) matched.push_back(LegacyFamily::Erm);
    if (has_ecojo_trigger(tokens)) matched.push_back(LegacyFamily::Ecojo);
    if (has_cojo_trigger(tokens)) matched.push_back(LegacyFamily::Cojo);
    if (has_bat_trigger(tokens)) matched.push_back(LegacyFamily::Bat);
    if (has_mlma_trigger(tokens)) matched.push_back(LegacyFamily::Mlma);
    // --reml-no-constrain and --reml-wfam are also valid solver modifiers on
    // MLMA; only treat them as REML triggers when MLMA is not requested.
    const bool reml_explicit = tokens.any_of({"--reml", "--reml-bivar"});
    if (reml_explicit || (has_reml_trigger(tokens) && !has_mlma_trigger(tokens))) {
        matched.push_back(LegacyFamily::Reml);
    }
    if (has_he_trigger(tokens)) matched.push_back(LegacyFamily::He);
    if (has_simu_trigger(tokens)) matched.push_back(LegacyFamily::Simulation);
    if (tokens.has("--blup-snp")) matched.push_back(LegacyFamily::BlupSnp);
    if (tokens.has("--hapmap-genet-dst")) matched.push_back(LegacyFamily::HapmapDistance);
    if (has_population_trigger(tokens)) matched.push_back(LegacyFamily::PopulationPc);
    if (has_ld_trigger(tokens)) matched.push_back(LegacyFamily::Ld);
    if (has_data_trigger(tokens)) matched.push_back(LegacyFamily::Data);

    // GRM triggers: --make-grm-inbred is also a valid modifier on MLMA when no
    // GRM is supplied, and --grm-cutoff is a valid modifier on REML.
    const bool grm_only_inbred_for_mlma =
        has_mlma_trigger(tokens) &&
        !tokens.any_of({"--make-grm", "--make-grm-v1", "--make-grm-bin", "--make-grm-gz", "--make-grm-alg",
                        "--make-grm-f3", "--make-grm-d", "--make-grm-d-v1", "--make-grm-d-bin",
                        "--make-grm-d-gz", "--make-grm-xchr", "--make-grm-xchr-bin", "--make-grm-xchr-gz",
                        "--make-grm-part", "--make-grm-d-part", "--make-grm-xchr-part", "--sparse-cutoff"}) &&
        tokens.has("--make-grm-inbred") && !tokens.any_of({"--make-grm-inbred-bin", "--make-grm-inbred-gz"});

    const bool grm_build = has_genotype_source(tokens) && has_grm_build_trigger(tokens) &&
                           !grm_only_inbred_for_mlma;
    const bool grm_input =
        has_grm_input_trigger(tokens) && !reml_explicit && !has_reml_trigger(tokens) &&
        !has_he_trigger(tokens) && !has_mlma_trigger(tokens);
    // Standalone GRM triggers without genotype input (e.g., --make-grm with missing
    // --bfile, or --make-bK without --grm): still route to GRM so GrmCli reports
    // the missing required input cleanly.
    const bool grm_missing_source =
        !has_genotype_source(tokens) && !has_grm_input(tokens) &&
        (has_grm_build_trigger(tokens) ||
         tokens.any_of({"--pca", "--grm-align", "--unify-grm", "--subtract-grm", "--grm-singleton",
                        "--make-bK", "--make-bK-sparse"})) &&
        !grm_only_inbred_for_mlma;

    if (grm_build || grm_input || grm_missing_source) {
        matched.push_back(LegacyFamily::Grm);
    }

    if (matched.empty()) {
        error = "no analysis has been launched by the option(s); run 'gcta --help' for available commands";
        return LegacyFamily::None;
    }
    if (matched.size() > 1) {
        error = "multiple main analysis options cannot be combined in a single invocation";
        return LegacyFamily::None;
    }
    return matched.front();
}

void append_flag_and_values(std::vector<std::string>& out, const std::string& name,
                            const std::vector<std::string>& values) {
    out.push_back(name);
    for (const std::string& value : values) out.push_back(value);
}

// Appends common runtime/filter flags that are shared across families. Returns
// true when handled.
bool append_common_option(const ParsedFlag& entry, std::vector<std::string>& out, std::string& error) {
    if (is_noop_flag(entry.name_)) return true;
    if (entry.name_ == "--thread-num") {
        append_flag_and_values(out, "--threads", entry.values_);
        return true;
    }
    if (entry.name_ == "--threads" || entry.name_ == "--out" || entry.name_ == "--verbose" ||
        entry.name_ == "--device" || entry.name_ == "--gpu-id") {
        append_flag_and_values(out, entry.name_, entry.values_);
        return true;
    }
    (void)error;
    return false;
}

// Translates GRM input flags (--grm/--grm-bin/--grm-gz/--mgrm/--mgrm-bin/--mgrm-gz,
// --grm-cutoff-v1) into their typed equivalents. Returns true when handled.
bool append_grm_input_option(const ParsedFlag& entry, bool allow_input_format, std::vector<std::string>& out,
                             bool& gz_format_emitted) {
    if (entry.name_ == "--grm" || entry.name_ == "--grm-bin") {
        append_flag_and_values(out, "--grm", entry.values_);
        return true;
    }
    if (entry.name_ == "--mgrm" || entry.name_ == "--mgrm-bin") {
        append_flag_and_values(out, "--mgrm", entry.values_);
        return true;
    }
    if (entry.name_ == "--grm-gz") {
        append_flag_and_values(out, "--grm", entry.values_);
        if (allow_input_format && !gz_format_emitted) {
            out.push_back("--input-format");
            out.push_back("gz");
            gz_format_emitted = true;
        }
        return true;
    }
    if (entry.name_ == "--mgrm-gz") {
        append_flag_and_values(out, "--mgrm", entry.values_);
        if (allow_input_format && !gz_format_emitted) {
            out.push_back("--input-format");
            out.push_back("gz");
            gz_format_emitted = true;
        }
        return true;
    }
    if (entry.name_ == "--grm-cutoff-v1") {
        append_flag_and_values(out, "--grm-cutoff", entry.values_);
        return true;
    }
    return false;
}

// Translates REML solver modifier flags (shared by REML univariate, REML
// bivariate, and MLMA). Returns true when handled.
bool append_reml_solver_option(const ParsedFlag& entry, std::vector<std::string>& out) {
    static const std::map<std::string_view, const char*> RENAMES = {
        {"--reml-alg", "--algorithm"},
        {"--reml-maxit", "--maxit"},
        {"--reml-priors", "--priors"},
        {"--reml-priors-var", "--priors-var"},
        {"--reml-fixed-var", "--fixed-var"},
        {"--reml-no-constrain", "--no-constrain"},
        {"--reml-inv-mtd", "--inversion"},
        {"--reml-diagV-adj", "--diag-adj"},
        {"--reml-diag-mul", "--diag-mul"},
        {"--reml-no-lrt", "--no-lrt"},
        {"--reml-lrt", "--lrt"},
        {"--reml-force-converge", "--force-converge"},
        {"--reml-allow-no-converge", "--allow-no-converge"},
        {"--reml-amzvc", "--amzvc"},
        {"--reml-bending", "--bending"},
        {"--reml-diag-one", "--diag-one"},
        {"--reml-pred-rand", "--pred-rand"},
        {"--reml-est-fix", "--est-fix"},
        {"--reml-est-fix-varcov", "--est-fix-varcov"},
        {"--reml-wfam", "--within-family"},
        {"--reml-res-diag", "--res-diag"},
    };
    const auto iter = RENAMES.find(entry.name_);
    if (iter == RENAMES.end()) return false;
    append_flag_and_values(out, iter->second, entry.values_);
    return true;
}

bool append_genomic_control(const ParsedFlag& entry, std::vector<std::string>& out, std::string& error) {
    if (entry.values_.empty()) {
        out.push_back("--genomic-control");
        out.push_back("auto");
        return true;
    }
    if (entry.values_.size() == 1) {
        out.push_back("--genomic-control");
        out.push_back(entry.values_.front());
        return true;
    }
    error = "--cojo-gc takes at most one value";
    return false;
}

void append_default_out(const LegacyTokenMap& tokens, std::vector<std::string>& out,
                        const char* default_out) {
    if (!tokens.has("--out")) {
        out.push_back("--out");
        out.push_back(default_out);
    }
}

LegacyTranslateResult translate_acat(const std::string& program, const LegacyTokenMap& tokens) {
    LegacyTranslateResult result;
    result.argv_ = {program, "acat"};
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--acat") {
            if (!entry.values_.empty()) return fail("--acat does not take values");
            continue;
        }
        if (is_noop_flag(entry.name_)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "acat_res.csv");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_fastgwa(const std::string& program, const LegacyTokenMap& tokens) {
    std::string action;
    std::string model_prefix;
    int trigger_count = 0;
    auto pick = [&](const char* flag, const char* name) {
        if (tokens.has(flag)) {
            action = name;
            ++trigger_count;
        }
    };
    pick("--fastGWA-lr", "lr");
    pick("--fastGWA-mlm", "mlm");
    pick("--fastGWA-mlm-exact", "exact");
    pick("--fastGWA-mlm-binary", "binary");
    if (tokens.has("--load-model")) {
        action = "load-model";
        ++trigger_count;
        const auto& vals = tokens.values("--load-model");
        if (vals.size() != 1) return fail("--load-model requires exactly one model prefix");
        model_prefix = vals.front();
    }
    if (trigger_count != 1) {
        return fail("fastGWA accepts exactly one mode: --fastGWA-lr, --fastGWA-mlm, "
                    "--fastGWA-mlm-exact, --fastGWA-mlm-binary or --load-model");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "fastgwa", action};
    if (!model_prefix.empty()) result.argv_.push_back(model_prefix);

    static const std::map<std::string_view, const char*> INVERSE_FLAGS = {
        {"--ldlt", "ldlt"},
        {"--llt", "llt"},
        {"--cg", "cg"},
        {"--pardiso", "pardiso"},
        {"--tcg", "tcg"},
        {"--lscg", "lscg"},
        {"--inv-t1", "inv-t1"},
    };
    int inverse_count = 0;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--fastGWA-lr" || entry.name_ == "--fastGWA-mlm" ||
            entry.name_ == "--fastGWA-mlm-exact" || entry.name_ == "--fastGWA-mlm-binary" ||
            entry.name_ == "--load-model") {
            if (entry.name_ != "--load-model" && !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        const auto inv = INVERSE_FLAGS.find(entry.name_);
        if (inv != INVERSE_FLAGS.end()) {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            ++inverse_count;
            if (inverse_count > 1) return fail("multiple fastGWA V-inversion methods cannot be combined");
            result.argv_.push_back("--inverse");
            result.argv_.push_back(inv->second);
            continue;
        }
        if (entry.name_ == "--save-fastGWA-mlm-residual") {
            append_flag_and_values(result.argv_, "--save-residual", entry.values_);
            continue;
        }
        if (entry.name_ == "--noSandwich") {
            append_flag_and_values(result.argv_, "--no-sandwich", entry.values_);
            continue;
        }
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_mr(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_gsmr = tokens.has("--gsmr-file");
    const bool is_mtcojo = tokens.has("--mtcojo-file");
    if (is_gsmr && is_mtcojo) return fail("--gsmr-file and --mtcojo-file cannot be combined");

    LegacyTranslateResult result;
    if (is_gsmr) {
        const auto& vals = tokens.values("--gsmr-file");
        if (vals.size() != 2) {
            return fail("--gsmr-file requires two files: <exposure-list> <outcome-list>");
        }
        result.argv_ = {program, "gsmr", vals[0], vals[1]};
    } else {
        const auto& vals = tokens.values("--mtcojo-file");
        if (vals.size() != 1) return fail("--mtcojo-file requires one trait list file");
        result.argv_ = {program, "mtcojo", vals[0]};
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--gsmr-file" || entry.name_ == "--mtcojo-file") continue;
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--gsmr-direction") {
            append_flag_and_values(result.argv_, "--direction", entry.values_);
        } else if (entry.name_ == "--gsmr-so") {
            append_flag_and_values(result.argv_, "--sample-overlap", entry.values_);
        } else if (entry.name_ == "--gsmr-snp" || entry.name_ == "--gsmr-snp-min") {
            append_flag_and_values(result.argv_, "--snp-min", entry.values_);
        } else if (entry.name_ == "--mtcojo-bxy") {
            append_flag_and_values(result.argv_, "--bxy-file", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_erm(const std::string& program, const LegacyTokenMap& tokens) {
    LegacyTranslateResult result;
    result.argv_ = {program, "erm"};
    bool gz_emitted = false;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--make-erm") {
            if (!entry.values_.empty()) return fail("--make-erm does not take values");
            continue;
        }
        if (entry.name_ == "--make-erm-gz") {
            if (!entry.values_.empty()) return fail("--make-erm-gz does not take values");
            if (!gz_emitted) {
                result.argv_.push_back("--output-format");
                result.argv_.push_back("gz");
                gz_emitted = true;
            }
            continue;
        }
        if (entry.name_ == "--make-erm-alg") {
            append_flag_and_values(result.argv_, "--algorithm", entry.values_);
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_ecojo(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_slct = tokens.has("--ecojo-slct");
    const bool is_blup = tokens.has("--ecojo-blup");
    if (is_slct && is_blup) return fail("--ecojo-slct and --ecojo-blup cannot be combined");
    if (!tokens.has("--ecojo") || tokens.values("--ecojo").size() != 1) {
        return fail("--ecojo requires one summary file");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "ecojo", is_slct ? "select" : "blup", tokens.values("--ecojo").front()};
    if (is_blup) {
        const auto& vals = tokens.values("--ecojo-blup");
        if (vals.size() != 1) return fail("--ecojo-blup requires one lambda value");
        result.argv_.push_back(vals.front());
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--ecojo" || entry.name_ == "--ecojo-slct" || entry.name_ == "--ecojo-blup") {
            if (entry.name_ == "--ecojo-slct" && !entry.values_.empty()) {
                return fail("--ecojo-slct does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--ecojo-p") {
            append_flag_and_values(result.argv_, "--p-cutoff", entry.values_);
        } else if (entry.name_ == "--ecojo-collinear") {
            append_flag_and_values(result.argv_, "--collinearity", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_cojo(const std::string& program, const LegacyTokenMap& tokens) {
    const bool has_slct = tokens.any_of({"--cojo-slct", "--cojo-stepwise", "--cojo-forward",
                                         "--cojo-backward", "--cojo-top-SNPs"});
    const bool has_joint = tokens.has("--cojo-joint");
    const bool has_cond = tokens.has("--cojo-cond");
    const bool has_sblup = tokens.has("--cojo-sblup");

    // Preserve the documented combination `--cojo-joint --cojo-backward` -> `select --method backward`.
    const bool joint_with_backward = has_joint && tokens.has("--cojo-backward");
    const int mode_count = (has_slct ? 1 : 0) + ((has_joint && !joint_with_backward) ? 1 : 0) +
                           (has_cond ? 1 : 0) + (has_sblup ? 1 : 0);
    if (mode_count != 1) {
        return fail("COJO accepts exactly one mode: select/stepwise/forward/backward, joint, cond or sblup");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "cojo"};
    std::string select_method;
    if (has_slct) {
        result.argv_.push_back("select");
        int method_count = 0;
        if (tokens.has("--cojo-stepwise")) {
            select_method = "stepwise";
            ++method_count;
        }
        if (tokens.has("--cojo-forward")) {
            select_method = "forward";
            ++method_count;
        }
        if (tokens.has("--cojo-backward")) {
            select_method = "backward";
            ++method_count;
        }
        if (method_count > 1) {
            return fail("--cojo-stepwise, --cojo-forward and --cojo-backward are mutually exclusive");
        }
        if (!select_method.empty()) {
            result.argv_.push_back("--method");
            result.argv_.push_back(select_method);
        }
    } else if (has_joint) {
        result.argv_.push_back("joint");
    } else if (has_cond) {
        const auto& vals = tokens.values("--cojo-cond");
        if (vals.size() != 1) return fail("--cojo-cond requires one SNP list file");
        result.argv_.push_back("cond");
        result.argv_.push_back(vals.front());
    } else {
        const auto& vals = tokens.values("--cojo-sblup");
        if (vals.size() != 1) return fail("--cojo-sblup requires one lambda value");
        result.argv_.push_back("sblup");
        result.argv_.push_back(vals.front());
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--cojo-slct" || entry.name_ == "--cojo-stepwise" ||
            entry.name_ == "--cojo-forward" || entry.name_ == "--cojo-backward" ||
            entry.name_ == "--cojo-joint" || entry.name_ == "--cojo-cond" ||
            entry.name_ == "--cojo-sblup") {
            if (entry.name_ != "--cojo-cond" && entry.name_ != "--cojo-sblup" &&
                !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--cojo-file") {
            append_flag_and_values(result.argv_, "--summary-file", entry.values_);
        } else if (entry.name_ == "--cojo-p") {
            append_flag_and_values(result.argv_, "--p-cutoff", entry.values_);
        } else if (entry.name_ == "--cojo-collinear") {
            append_flag_and_values(result.argv_, "--collinearity", entry.values_);
        } else if (entry.name_ == "--cojo-wind") {
            append_flag_and_values(result.argv_, "--window-kb", entry.values_);
        } else if (entry.name_ == "--cojo-top-SNPs") {
            append_flag_and_values(result.argv_, "--top-snps", entry.values_);
        } else if (entry.name_ == "--restrict-output-pC") {
            append_flag_and_values(result.argv_, "--conditional-output-p", entry.values_);
        } else if (entry.name_ == "--cojo-gc") {
            if (!append_genomic_control(entry, result.argv_, error)) return fail(error);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_bat(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_fastbat = tokens.has("--fastBAT");
    const bool is_mbat = tokens.has("--mBAT-combo");
    if (is_fastbat && is_mbat) return fail("--fastBAT and --mBAT-combo cannot be combined");

    LegacyTranslateResult result;
    if (is_fastbat) {
        const auto& ma_vals = tokens.values("--fastBAT");
        if (ma_vals.size() != 1) return fail("--fastBAT requires one summary statistics file");
        const bool has_gene = tokens.has("--fastBAT-gene-list");
        const bool has_set = tokens.has("--fastBAT-set-list");
        const bool has_seg = tokens.has("--fastBAT-seg");
        const int mode_count = (has_gene ? 1 : 0) + (has_set ? 1 : 0) + (has_seg ? 1 : 0);
        if (mode_count != 1) {
            return fail("--fastBAT requires exactly one of --fastBAT-gene-list, "
                        "--fastBAT-set-list or --fastBAT-seg");
        }
        result.argv_ = {program, "fastbat"};
        if (has_gene) {
            const auto& vals = tokens.values("--fastBAT-gene-list");
            if (vals.size() != 1) return fail("--fastBAT-gene-list requires one gene list file");
            result.argv_.push_back("gene");
            result.argv_.push_back(ma_vals.front());
            result.argv_.push_back(vals.front());
        } else if (has_set) {
            const auto& vals = tokens.values("--fastBAT-set-list");
            if (vals.size() != 1) return fail("--fastBAT-set-list requires one SNP set list file");
            result.argv_.push_back("set");
            result.argv_.push_back(ma_vals.front());
            result.argv_.push_back(vals.front());
        } else {
            const auto& vals = tokens.values("--fastBAT-seg");
            if (vals.size() > 1) return fail("--fastBAT-seg takes at most one segment size");
            result.argv_.push_back("segment");
            result.argv_.push_back(ma_vals.front());
            if (vals.size() == 1) result.argv_.push_back(vals.front());
        }
    } else {
        const auto& ma_vals = tokens.values("--mBAT-combo");
        if (ma_vals.size() != 1) return fail("--mBAT-combo requires one summary statistics file");
        const bool has_gene = tokens.has("--mBAT-gene-list");
        const bool has_set = tokens.has("--mBAT-set-list");
        if (has_gene == has_set) {
            return fail("--mBAT-combo requires exactly one of --mBAT-gene-list or --mBAT-set-list");
        }
        result.argv_ = {program, "mbat"};
        if (has_gene) {
            const auto& vals = tokens.values("--mBAT-gene-list");
            if (vals.size() != 1) return fail("--mBAT-gene-list requires one gene list file");
            result.argv_.push_back("gene");
            result.argv_.push_back(ma_vals.front());
            result.argv_.push_back(vals.front());
        } else {
            const auto& vals = tokens.values("--mBAT-set-list");
            if (vals.size() != 1) return fail("--mBAT-set-list requires one SNP set list file");
            result.argv_.push_back("set");
            result.argv_.push_back(ma_vals.front());
            result.argv_.push_back(vals.front());
        }
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--fastBAT" || entry.name_ == "--fastBAT-gene-list" ||
            entry.name_ == "--fastBAT-set-list" || entry.name_ == "--fastBAT-seg" ||
            entry.name_ == "--mBAT-combo" || entry.name_ == "--mBAT-gene-list" ||
            entry.name_ == "--mBAT-set-list") {
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--fastBAT-wind" || entry.name_ == "--mBAT-wind") {
            append_flag_and_values(result.argv_, "--window-kb", entry.values_);
        } else if (entry.name_ == "--fastBAT-ld-cutoff") {
            append_flag_and_values(result.argv_, "--ld-cutoff", entry.values_);
        } else if (entry.name_ == "--fastBAT-write-snpset" || entry.name_ == "--mBAT-write-snpset") {
            append_flag_and_values(result.argv_, "--write-snpset", entry.values_);
        } else if (entry.name_ == "--mBAT-svd-gamma") {
            append_flag_and_values(result.argv_, "--svd-gamma", entry.values_);
        } else if (entry.name_ == "--mBAT-print-all-p") {
            append_flag_and_values(result.argv_, "--print-all-p", entry.values_);
        } else if (entry.name_ == "--cojo-gc") {
            if (!append_genomic_control(entry, result.argv_, error)) return fail(error);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_mlma(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_model = tokens.has("--mlma");
    const bool is_loco = tokens.has("--mlma-loco");
    if (is_model && is_loco) return fail("--mlma and --mlma-loco cannot be combined");

    LegacyTranslateResult result;
    result.argv_ = {program, "mlma", is_loco ? "loco" : "model"};
    bool gz_emitted = false;
    bool no_adj_emitted = false;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--mlma" || entry.name_ == "--mlma-loco") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (append_grm_input_option(entry, true, result.argv_, gz_emitted)) continue;
        if (append_reml_solver_option(entry, result.argv_)) continue;
        if (entry.name_ == "--mlma-subtract-grm") {
            append_flag_and_values(result.argv_, "--subtract-grm", entry.values_);
        } else if (entry.name_ == "--mlma-no-adj-covar" || entry.name_ == "--mlma-no-preadj-covar") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            if (!no_adj_emitted) {
                result.argv_.push_back("--no-adjust-covariates");
                no_adj_emitted = true;
            }
        } else if (entry.name_ == "--make-grm-inbred") {
            append_flag_and_values(result.argv_, "--inbred", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_reml(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_bivar = tokens.has("--reml-bivar");
    if (is_bivar && tokens.has("--reml")) return fail("--reml and --reml-bivar cannot be combined");

    LegacyTranslateResult result;
    result.argv_ = {program, "reml", is_bivar ? "bivariate" : "univariate"};
    if (is_bivar) {
        const auto& traits = tokens.values("--reml-bivar");
        for (const std::string& trait : traits) result.argv_.push_back(trait);
    }

    bool gz_emitted = false;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--reml" || entry.name_ == "--reml-bivar") {
            if (entry.name_ == "--reml" && !entry.values_.empty()) {
                return fail("--reml does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (append_grm_input_option(entry, true, result.argv_, gz_emitted)) continue;
        if (append_reml_solver_option(entry, result.argv_)) continue;
        if (entry.name_ == "--reml-bivar-prevalence") {
            append_flag_and_values(result.argv_, "--prevalence", entry.values_);
        } else if (entry.name_ == "--reml-bivar-nocove") {
            append_flag_and_values(result.argv_, "--ignore-residual-covariance", entry.values_);
        } else if (entry.name_ == "--reml-bivar-lrt-rg") {
            append_flag_and_values(result.argv_, "--fixed-correlation", entry.values_);
        } else if (entry.name_ == "--reml-bivar-no-constrain") {
            append_flag_and_values(result.argv_, "--no-correlation-constrain", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_he(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_uni = tokens.has("--HEreg");
    const bool is_bivar = tokens.has("--HEreg-bivar");
    if (is_uni && is_bivar) return fail("--HEreg and --HEreg-bivar cannot be combined");

    LegacyTranslateResult result;
    result.argv_ = {program, "he", is_bivar ? "bivariate" : "univariate"};
    if (is_bivar) {
        for (const std::string& trait : tokens.values("--HEreg-bivar")) {
            result.argv_.push_back(trait);
        }
    }

    bool gz_emitted = false;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--HEreg" || entry.name_ == "--HEreg-bivar") {
            if (entry.name_ == "--HEreg" && !entry.values_.empty()) {
                return fail("--HEreg does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--grm-gz" || entry.name_ == "--mgrm-gz") {
            return fail(entry.name_ + " is not supported for HE regression; use binary --grm or --mgrm");
        }
        if (append_grm_input_option(entry, false, result.argv_, gz_emitted)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_simulation(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_qt = tokens.has("--simu-qt");
    const bool is_cc = tokens.has("--simu-cc");
    if (is_qt && is_cc) return fail("--simu-qt and --simu-cc cannot be combined");

    LegacyTranslateResult result;
    result.argv_ = {program, "simu", is_cc ? "cc" : "qt"};
    if (is_cc) {
        const auto& vals = tokens.values("--simu-cc");
        if (vals.size() != 2) return fail("--simu-cc requires two counts: <cases> <controls>");
        result.argv_.push_back(vals[0]);
        result.argv_.push_back(vals[1]);
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--simu-qt" || entry.name_ == "--simu-cc") {
            if (entry.name_ == "--simu-qt" && !entry.values_.empty()) {
                return fail("--simu-qt does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--simu-rep") {
            append_flag_and_values(result.argv_, "--rep", entry.values_);
        } else if (entry.name_ == "--simu-hsq") {
            append_flag_and_values(result.argv_, "--hsq", entry.values_);
        } else if (entry.name_ == "--simu-k") {
            append_flag_and_values(result.argv_, "--prevalence", entry.values_);
        } else if (entry.name_ == "--simu-causal-loci") {
            append_flag_and_values(result.argv_, "--causal", entry.values_);
        } else if (entry.name_ == "--simu-seed") {
            append_flag_and_values(result.argv_, "--seed", entry.values_);
        } else if (entry.name_ == "--simu-eff-mod") {
            append_flag_and_values(result.argv_, "--effect-model", entry.values_);
        } else if (entry.name_ == "--simu-embayesb") {
            append_flag_and_values(result.argv_, "--em-bayes-b", entry.values_);
        } else if (entry.name_ == "--simu-ouput-causal") {
            append_flag_and_values(result.argv_, "--output-causal", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_blup_snp(const std::string& program, const LegacyTokenMap& tokens) {
    const auto& vals = tokens.values("--blup-snp");
    if (vals.size() != 1) return fail("--blup-snp requires one individual BLUP file");

    LegacyTranslateResult result;
    result.argv_ = {program, "blup-snp", vals.front()};
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--blup-snp") continue;
        if (append_common_option(entry, result.argv_, error)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_hapmap_distance(const std::string& program, const LegacyTokenMap& tokens) {
    const auto& vals = tokens.values("--hapmap-genet-dst");
    if (vals.size() != 1) return fail("--hapmap-genet-dst requires one HapMap map prefix");

    LegacyTranslateResult result;
    result.argv_ = {program, "hapmap-distance", vals.front()};
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--hapmap-genet-dst") continue;
        if (append_common_option(entry, result.argv_, error)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_population(const std::string& program, const LegacyTokenMap& tokens) {
    const bool has_paa = tokens.has("--paa");
    const bool has_ibc = tokens.any_of({"--ibc", "--ibc-all"});
    const bool has_fst = tokens.has("--fst");
    const bool has_proj = tokens.has("--project-loading");
    const bool has_adj = tokens.has("--gwas-adj-pc");
    const bool has_pcl = tokens.has("--pc-loading");

    // --pc-loading combined with --gwas-adj-pc supplies the first positional of
    // gwas-adj-pc rather than selecting a second action.
    const int mode_count = (has_paa ? 1 : 0) + (has_ibc ? 1 : 0) + (has_fst ? 1 : 0) +
                           (has_proj ? 1 : 0) + (has_adj ? 1 : 0) + ((has_pcl && !has_adj) ? 1 : 0);
    if (mode_count != 1) {
        return fail("population/PC analysis accepts exactly one of --paa, --ibc/--ibc-all, "
                    "--fst, --pc-loading, --project-loading or --gwas-adj-pc");
    }

    LegacyTranslateResult result;
    if (has_paa) {
        const auto& vals = tokens.values("--paa");
        if (vals.size() != 1) return fail("--paa requires one ancestral allele file");
        result.argv_ = {program, "paa", vals.front()};
    } else if (has_ibc) {
        result.argv_ = {program, "ibc"};
        if (tokens.has("--ibc-all")) result.argv_.push_back("--all");
    } else if (has_fst) {
        result.argv_ = {program, "fst"};
    } else if (has_proj) {
        const auto& vals = tokens.values("--project-loading");
        if (vals.size() != 2) return fail("--project-loading requires <project-file> <pc-count>");
        result.argv_ = {program, "pc", "project", vals[0], vals[1]};
    } else if (has_adj) {
        const auto& list_vals = tokens.values("--gwas-adj-pc");
        const auto& pc_vals = tokens.values("--pc-loading");
        if (list_vals.size() != 1) return fail("--gwas-adj-pc requires one summary list file");
        if (pc_vals.size() != 1) return fail("--gwas-adj-pc requires --pc-loading <pc-file>");
        result.argv_ = {program, "gwas-adj-pc", pc_vals.front(), list_vals.front()};
    } else {
        const auto& pc_vals = tokens.values("--pc-loading");
        if (pc_vals.size() != 1) return fail("--pc-loading requires one PC file prefix");
        result.argv_ = {program, "pc", "load", pc_vals.front()};
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--paa" || entry.name_ == "--ibc" || entry.name_ == "--ibc-all" ||
            entry.name_ == "--fst" || entry.name_ == "--pc-loading" ||
            entry.name_ == "--project-loading" || entry.name_ == "--gwas-adj-pc") {
            if ((entry.name_ == "--ibc" || entry.name_ == "--ibc-all" || entry.name_ == "--fst") &&
                !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--gwas-adj-pc-wind") {
            append_flag_and_values(result.argv_, "--window-kb", entry.values_);
        } else if (entry.name_ == "--sub-popu") {
            append_flag_and_values(result.argv_, "--subpopulation-file", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_ld(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_blocks = tokens.has("--ld");
    const bool is_prune = tokens.has("--ld-pruning");
    const bool is_score = tokens.has("--ld-score");
    const bool is_multi = tokens.has("--ld-score-multi");
    const bool is_region = tokens.has("--ld-score-region");
    const bool is_max = tokens.has("--ld-max-rsq");
    const bool is_matrix = tokens.has("--ld-matrix");

    // Legacy allowed `--ld-score --ld-score-multi <file>` where multi-set wins.
    const bool score_with_multi = is_score && is_multi;
    const int mode_count = (is_blocks ? 1 : 0) + (is_prune ? 1 : 0) +
                           ((is_score && !score_with_multi) ? 1 : 0) + (is_multi ? 1 : 0) +
                           (is_region ? 1 : 0) + (is_max ? 1 : 0) + (is_matrix ? 1 : 0);
    if (mode_count != 1) {
        return fail("LD analysis accepts exactly one of --ld, --ld-pruning, --ld-score, "
                    "--ld-score-multi, --ld-score-region, --ld-max-rsq or --ld-matrix");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "ld"};
    if (is_blocks) {
        const auto& vals = tokens.values("--ld");
        if (vals.size() != 1) return fail("--ld requires one SNP list file");
        result.argv_.push_back("blocks");
        result.argv_.push_back(vals.front());
    } else if (is_prune) {
        const auto& vals = tokens.values("--ld-pruning");
        if (vals.size() != 1) return fail("--ld-pruning requires one r^2 threshold");
        result.argv_.push_back("prune");
        result.argv_.push_back(vals.front());
    } else if (is_multi) {
        const auto& vals = tokens.values("--ld-score-multi");
        if (vals.size() != 1) return fail("--ld-score-multi requires one set list file");
        result.argv_.push_back("score-multi");
        result.argv_.push_back(vals.front());
    } else if (is_score) {
        result.argv_.push_back("score");
    } else if (is_region) {
        const auto& vals = tokens.values("--ld-score-region");
        if (vals.size() > 1) return fail("--ld-score-region takes at most one segment size");
        result.argv_.push_back("score-region");
        if (vals.size() == 1) result.argv_.push_back(vals.front());
    } else if (is_max) {
        result.argv_.push_back("max-rsq");
    } else {
        result.argv_.push_back("matrix");
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--ld" || entry.name_ == "--ld-pruning" || entry.name_ == "--ld-score" ||
            entry.name_ == "--ld-score-multi" || entry.name_ == "--ld-score-region" ||
            entry.name_ == "--ld-max-rsq" || entry.name_ == "--ld-matrix") {
            if ((entry.name_ == "--ld-score" || entry.name_ == "--ld-max-rsq" ||
                 entry.name_ == "--ld-matrix") &&
                !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--ld-wind" || entry.name_ == "--ld-pruning-wind" ||
            entry.name_ == "--make-grm-wt-wind") {
            append_flag_and_values(result.argv_, "--window-kb", entry.values_);
        } else if (entry.name_ == "--ld-sig") {
            append_flag_and_values(result.argv_, "--alpha", entry.values_);
        } else if (entry.name_ == "--ld-i") {
            append_flag_and_values(result.argv_, "--include-q", entry.values_);
        } else if (entry.name_ == "--ld-rsq-cutoff") {
            append_flag_and_values(result.argv_, "--rsq-cutoff", entry.values_);
        } else if (entry.name_ == "--ld-score-adj") {
            append_flag_and_values(result.argv_, "--adjust", entry.values_);
        } else if (entry.name_ == "--ld-file") {
            append_flag_and_values(result.argv_, "--score-file", entry.values_);
        } else if (entry.name_ == "--save-ram" && is_blocks) {
            // Historical LD blocks save-ram flag has no typed equivalent and keeps default behavior.
            continue;
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_data(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_make_bed = tokens.has("--make-bed");
    const bool is_freq = tokens.has("--freq");
    const bool is_freq_v1 = tokens.has("--freq-v1");
    const bool is_freqx = tokens.has("--freqx");
    const bool is_recode = tokens.any_of({"--recode", "--recode-nomiss", "--recode-std"});
    const bool is_recodet = tokens.has("--recodet");
    const bool is_sum_x = tokens.has("--sum-geno-x");
    const bool is_raw = tokens.has("--raw-files");
    const bool is_test_covar = tokens.has("--test-covar");

    const int mode_count = (is_make_bed ? 1 : 0) + (is_freq ? 1 : 0) + (is_freq_v1 ? 1 : 0) +
                           (is_freqx ? 1 : 0) + (is_recode ? 1 : 0) + (is_recodet ? 1 : 0) +
                           (is_sum_x ? 1 : 0) + (is_raw ? 1 : 0) + (is_test_covar ? 1 : 0);
    if (mode_count != 1) {
        return fail("data command accepts exactly one of --make-bed, --freq, --freq-v1, --freqx, "
                    "--recode*, --recodet, --sum-geno-x, --raw-files or --test-covar");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "data"};
    std::string recode_method;
    if (is_make_bed) {
        result.argv_.push_back("make-bed");
    } else if (is_freq) {
        // Legacy --freq with a dosage source ran GenotypeData::save_freq (freq-v1).
        result.argv_.push_back(has_dosage_source(tokens) ? "freq-v1" : "freq");
    } else if (is_freq_v1) {
        result.argv_.push_back("freq-v1");
    } else if (is_freqx) {
        result.argv_.push_back("freq-x");
    } else if (is_recode) {
        int recode_count = (tokens.has("--recode") ? 1 : 0) + (tokens.has("--recode-nomiss") ? 1 : 0) +
                           (tokens.has("--recode-std") ? 1 : 0);
        if (recode_count > 1) {
            return fail("--recode, --recode-nomiss and --recode-std are mutually exclusive");
        }
        result.argv_.push_back("recode");
        if (tokens.has("--recode-nomiss")) recode_method = "nomiss";
        else if (tokens.has("--recode-std")) recode_method = "std";
    } else if (is_recodet) {
        const auto& vals = tokens.values("--recodet");
        if (vals.size() > 1) return fail("--recodet takes at most one method: raw, nomiss or std");
        result.argv_.push_back("recode-transposed");
        if (vals.size() == 1) recode_method = vals.front();
    } else if (is_sum_x) {
        result.argv_.push_back("sum-geno-x");
    } else if (is_raw) {
        const auto& file_vals = tokens.values("--raw-files");
        const auto& summary_vals = tokens.values("--raw-summary");
        if (file_vals.size() != 1) return fail("--raw-files requires one report list file");
        if (summary_vals.size() != 1) return fail("--raw-files requires --raw-summary <summary-file>");
        result.argv_.push_back("raw-illumina");
        result.argv_.push_back(file_vals.front());
        result.argv_.push_back(summary_vals.front());
    } else {
        const auto& vals = tokens.values("--test-covar");
        if (vals.size() != 1) return fail("--test-covar requires one template sample file");
        result.argv_.push_back("test-covar");
        result.argv_.push_back(vals.front());
    }

    if (!recode_method.empty()) {
        result.argv_.push_back("--method");
        result.argv_.push_back(recode_method);
    }

    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--make-bed" || entry.name_ == "--freq" || entry.name_ == "--freq-v1" ||
            entry.name_ == "--freqx" || entry.name_ == "--recode" || entry.name_ == "--recode-nomiss" ||
            entry.name_ == "--recode-std" || entry.name_ == "--recodet" || entry.name_ == "--sum-geno-x" ||
            entry.name_ == "--raw-files" || entry.name_ == "--raw-summary" ||
            entry.name_ == "--test-covar") {
            if (entry.name_ != "--recodet" && entry.name_ != "--raw-files" &&
                entry.name_ != "--raw-summary" && entry.name_ != "--test-covar" &&
                !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_grm_build(const std::string& program, const LegacyTokenMap& tokens) {
    LegacyTranslateResult result;
    result.argv_ = {program, "grm", "build"};

    bool dominance = false;
    bool xchr = false;
    bool inbred = false;
    bool output_gz = false;
    bool f3_diag = false;
    std::vector<std::string> part_values;
    int part_triggers = 0;

    auto set_part = [&](const std::string& flag, const std::vector<std::string>& vals, bool dom,
                        bool is_xchr) -> std::string {
        ++part_triggers;
        if (part_triggers > 1) {
            return "can't specify --make-grm-part, --make-grm-d-part or --make-grm-xchr-part together";
        }
        if (vals.size() != 2) {
            return flag + " takes two arguments: <total-parts> <part-index>";
        }
        part_values = vals;
        if (dom) dominance = true;
        if (is_xchr) xchr = true;
        return "";
    };

    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--make-grm-d" || entry.name_ == "--make-grm-d-v1" ||
            entry.name_ == "--make-grm-d-bin" || entry.name_ == "--dominance") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            dominance = true;
        } else if (entry.name_ == "--make-grm-d-gz") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            dominance = true;
            output_gz = true;
        } else if (entry.name_ == "--make-grm-xchr" || entry.name_ == "--make-grm-xchr-bin") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            xchr = true;
        } else if (entry.name_ == "--make-grm-xchr-gz") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            xchr = true;
            output_gz = true;
        } else if (entry.name_ == "--make-grm-inbred" || entry.name_ == "--make-grm-inbred-bin") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            inbred = true;
        } else if (entry.name_ == "--make-grm-inbred-gz") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            inbred = true;
            output_gz = true;
        } else if (entry.name_ == "--make-grm-gz") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            output_gz = true;
        } else if (entry.name_ == "--make-grm-f3") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
            f3_diag = true;
        } else if (entry.name_ == "--make-grm-part") {
            const std::string err = set_part(entry.name_, entry.values_, false, false);
            if (!err.empty()) return fail(err);
        } else if (entry.name_ == "--make-grm-d-part") {
            const std::string err = set_part(entry.name_, entry.values_, true, false);
            if (!err.empty()) return fail(err);
        } else if (entry.name_ == "--make-grm-xchr-part") {
            const std::string err = set_part(entry.name_, entry.values_, false, true);
            if (!err.empty()) return fail(err);
        } else if (entry.name_ == "--make-grm" || entry.name_ == "--make-grm-v1" ||
                   entry.name_ == "--make-grm-bin") {
            if (!entry.values_.empty()) return fail(entry.name_ + " does not take values");
        }
    }

    // Bare additive, dominance and X triggers select the full-sample v2
    // builder. Options that select the older workflow keep their v1 route.
    if (dominance) result.argv_.push_back("--dominance");
    if (xchr) result.argv_.push_back("--xchr");
    if (inbred) result.argv_.push_back("--inbred");
    if (f3_diag) result.argv_.push_back("--f3-diagonal");
    if (output_gz) {
        result.argv_.push_back("--output-format");
        result.argv_.push_back("gz");
    }
    if (!part_values.empty()) {
        result.argv_.push_back("--part");
        result.argv_.push_back(part_values[0]);
        result.argv_.push_back(part_values[1]);
    }

    const bool bare_full_sample = tokens.any_of({"--make-grm", "--make-grm-d", "--make-grm-xchr"});
    const bool has_region_filter = tokens.any_of({"--extract-snp", "--exclude-snp", "--extract-region-snp",
                                                  "--exclude-region-snp", "--extract-region-bp",
                                                  "--exclude-region-bp"});
    const bool has_v1_modifier = output_gz || inbred || f3_diag || tokens.has("--sub-popu") ||
                                 tokens.has("--rm-high-ld") || has_dosage_source(tokens) || has_region_filter;
    const bool has_v2_input = tokens.any_of({"--bgen", "--mbgen", "--pfile", "--bpfile", "--mpfile", "--mbpfile"});
    if (bare_full_sample && part_values.empty() && !has_v1_modifier && !has_v2_input &&
        !tokens.has("--sparse-cutoff")) {
        result.argv_.push_back("--raw-full-sample");
    }

    const bool is_bgen = tokens.any_of({"--bgen", "--mbgen"});
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--make-grm" || entry.name_ == "--make-grm-v1" ||
            entry.name_ == "--make-grm-bin" || entry.name_ == "--make-grm-gz" ||
            entry.name_ == "--make-grm-f3" || entry.name_ == "--make-grm-d" ||
            entry.name_ == "--make-grm-d-v1" || entry.name_ == "--make-grm-d-bin" ||
            entry.name_ == "--make-grm-d-gz" || entry.name_ == "--dominance" ||
            entry.name_ == "--make-grm-xchr" || entry.name_ == "--make-grm-xchr-bin" ||
            entry.name_ == "--make-grm-xchr-gz" || entry.name_ == "--make-grm-inbred" ||
            entry.name_ == "--make-grm-inbred-bin" || entry.name_ == "--make-grm-inbred-gz" ||
            entry.name_ == "--make-grm-part" || entry.name_ == "--make-grm-d-part" ||
            entry.name_ == "--make-grm-xchr-part") {
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (entry.name_ == "--make-grm-alg") {
            append_flag_and_values(result.argv_, "--algorithm", entry.values_);
        } else if (entry.name_ == "--sub-popu") {
            append_flag_and_values(result.argv_, "--subpopulation-file", entry.values_);
        } else if (entry.name_ == "--dc" && xchr && !is_bgen) {
            append_flag_and_values(result.argv_, "--xchr-dc", entry.values_);
        } else {
            append_flag_and_values(result.argv_, entry.name_, entry.values_);
        }
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_grm_input(const std::string& program, const LegacyTokenMap& tokens) {
    const bool is_pca = tokens.has("--pca");
    const bool is_align = tokens.has("--grm-align");
    const bool is_unify = tokens.has("--unify-grm");
    const bool is_subtract = tokens.has("--subtract-grm");
    const bool is_singleton = tokens.has("--grm-singleton");
    const bool is_big_k = tokens.has("--make-bK");
    const bool is_big_k_sparse = tokens.has("--make-bK-sparse");
    const bool has_make_grm_write =
        tokens.any_of({"--make-grm", "--make-grm-bin", "--make-grm-v1", "--make-grm-gz"});
    const bool has_write_modifiers = tokens.any_of({"--grm-adj", "--dc", "--update-sex", "--grm-gz",
                                                    "--mgrm", "--mgrm-bin", "--mgrm-gz"});

    // `--grm-singleton <x>` historically paired with `--make-grm` is still singleton.
    // Cutoff with write-only modifiers also needs the full write workflow;
    // without them, pure cutoff keeps the streaming v2 route.
    const bool is_write_only =
        (has_make_grm_write || (tokens.has("--grm-cutoff") && has_write_modifiers)) && !is_singleton &&
        !is_pca && !is_align && !is_unify && !is_subtract && !is_big_k && !is_big_k_sparse;

    // Pure `--grm <prefix> --grm-cutoff <x>` (without `--make-grm*`, `--grm-adj`,
    // `--dc`, `--grm-gz`, `--mgrm*`, `--pca`) selects the streaming v2 `grm cutoff`.
    // When `--make-grm` is paired with `--grm` + `--grm-cutoff` (without gz/adj/dc/
    // mgrm/grm-cutoff-v1), check if `--cutoff-detail` is given -> `grm cutoff`,
    // otherwise `grm write` handles all legacy `--grm --grm-cutoff --make-grm` runs.
    const bool has_v2_cutoff_only =
        tokens.has("--grm-cutoff") && !is_pca && !is_align && !is_unify && !is_subtract &&
        !is_singleton && !is_big_k && !is_big_k_sparse && !is_write_only;
    const bool cutoff_detail_with_make_grm =
        is_write_only && tokens.has("--grm-cutoff") && tokens.has("--cutoff-detail");
    const bool is_cutoff = has_v2_cutoff_only || cutoff_detail_with_make_grm;

    const int mode_count = (is_pca ? 1 : 0) + (is_align ? 1 : 0) + (is_unify ? 1 : 0) +
                           (is_subtract ? 1 : 0) + (is_singleton ? 1 : 0) +
                           ((is_big_k || is_big_k_sparse) ? 1 : 0) +
                           ((is_write_only && !cutoff_detail_with_make_grm) ? 1 : 0) +
                           (is_cutoff ? 1 : 0);
    if (mode_count != 1) {
        return fail("GRM operation accepts exactly one action: --pca, --grm-align, --unify-grm, "
                    "--subtract-grm, --grm-singleton, --make-bK/--make-bK-sparse, --grm-cutoff "
                    "or --make-grm/--make-grm-gz");
    }
    if (is_big_k && is_big_k_sparse) {
        return fail("--make-bK and --make-bK-sparse cannot be combined");
    }

    LegacyTranslateResult result;
    result.argv_ = {program, "grm"};
    bool allow_input_format = true;
    bool output_gz = false;
    if (is_pca) {
        const auto& vals = tokens.values("--pca");
        if (vals.size() > 1) return fail("--pca takes at most one PC count");
        result.argv_.push_back("pca");
        if (vals.size() == 1) result.argv_.push_back(vals.front());
    } else if (is_align) {
        result.argv_.push_back("align");
    } else if (is_unify) {
        result.argv_.push_back("unify");
        allow_input_format = false;
    } else if (is_subtract) {
        result.argv_.push_back("subtract");
        allow_input_format = false;
    } else if (is_singleton) {
        const auto& vals = tokens.values("--grm-singleton");
        if (vals.size() != 1) return fail("--grm-singleton requires one relatedness cutoff");
        result.argv_.push_back("singleton");
        result.argv_.push_back(vals.front());
        allow_input_format = false;
    } else if (is_cutoff) {
        result.argv_.push_back("cutoff");
        allow_input_format = false;
    } else if (is_big_k || is_big_k_sparse) {
        const std::string flag = is_big_k_sparse ? "--make-bK-sparse" : "--make-bK";
        const auto& vals = tokens.values(flag);
        if (vals.empty() || vals.size() > 2) {
            return fail(flag + " requires one threshold and an optional replacement value");
        }
        result.argv_.push_back("prune-big-k");
        result.argv_.push_back("--threshold");
        result.argv_.push_back(vals[0]);
        if (is_big_k_sparse) result.argv_.push_back("--sparse");
        if (vals.size() == 2) {
            result.argv_.push_back("--set-value");
            result.argv_.push_back(vals[1]);
        }
        output_gz = tokens.has("--make-grm-gz");
    } else {
        result.argv_.push_back("write");
        output_gz = tokens.has("--make-grm-gz");
    }

    if (output_gz) {
        result.argv_.push_back("--output-format");
        result.argv_.push_back("gz");
    }

    bool gz_emitted = false;
    std::string error;
    for (const ParsedFlag& entry : tokens.entries_) {
        if (entry.name_ == "--pca" || entry.name_ == "--grm-align" || entry.name_ == "--unify-grm" ||
            entry.name_ == "--subtract-grm" || entry.name_ == "--grm-singleton" ||
            entry.name_ == "--make-bK" || entry.name_ == "--make-bK-sparse" ||
            entry.name_ == "--make-grm" || entry.name_ == "--make-grm-bin" ||
            entry.name_ == "--make-grm-v1" || entry.name_ == "--make-grm-gz") {
            if ((entry.name_ == "--grm-align" || entry.name_ == "--unify-grm" ||
                 entry.name_ == "--subtract-grm" || entry.name_ == "--make-grm" ||
                 entry.name_ == "--make-grm-bin" || entry.name_ == "--make-grm-v1" ||
                 entry.name_ == "--make-grm-gz") &&
                !entry.values_.empty()) {
                return fail(entry.name_ + " does not take values");
            }
            continue;
        }
        if (entry.name_ == "--save-ram" && (is_big_k || is_big_k_sparse)) {
            if (!entry.values_.empty()) return fail("--save-ram does not take values");
            continue;
        }
        if (append_common_option(entry, result.argv_, error)) continue;
        if (!allow_input_format && (entry.name_ == "--grm-gz" || entry.name_ == "--mgrm-gz")) {
            return fail(entry.name_ + " is not supported for this GRM operation; use binary GRM input");
        }
        if (append_grm_input_option(entry, allow_input_format, result.argv_, gz_emitted)) continue;
        append_flag_and_values(result.argv_, entry.name_, entry.values_);
    }
    append_default_out(tokens, result.argv_, "gcta");
    result.ok_ = true;
    return result;
}

LegacyTranslateResult translate_grm(const std::string& program, const LegacyTokenMap& tokens) {
    if (has_genotype_source(tokens)) return translate_grm_build(program, tokens);
    if (has_grm_input(tokens)) return translate_grm_input(program, tokens);
    if (tokens.any_of({"--pca", "--grm-align", "--unify-grm", "--subtract-grm", "--grm-singleton",
                       "--make-bK", "--make-bK-sparse"})) {
        return translate_grm_input(program, tokens);
    }
    return translate_grm_build(program, tokens);
}

} // namespace

bool is_legacy_flag_invocation(int argc, char* argv[]) {
    if (argc < 2 || argv == nullptr || argv[1] == nullptr) return false;
    const std::string_view first(argv[1]);
    if (!starts_with_double_dash(first)) return false;
    if (first == "--help" || first == "--version" || first == "--config" ||
        first.rfind("--config=", 0) == 0) {
        return false;
    }
    return true;
}

const std::vector<std::string_view>& legacy_raw_flags() {
    static const std::vector<std::string_view> FLAGS = [] {
        std::vector<std::string_view> flags;
        for (const std::string_view flag : known_legacy_flags()) {
            if (is_noop_flag(flag) || flag == "--save-ram" ||
                !unsupported_flag_error(flag).empty()) {
                continue;
            }
            flags.push_back(flag);
        }
        return flags;
    }();
    return FLAGS;
}

LegacyTranslateResult translate_legacy_argv(int argc, char* argv[]) {
    if (argc < 2 || argv == nullptr || argv[0] == nullptr) {
        return fail("no analysis has been launched by the option(s)");
    }
    LegacyTokenMap tokens;
    std::string error;
    if (!parse_tokens(argc, argv, tokens, error)) return fail(error);

    const LegacyFamily family = detect_family(tokens, error);
    if (family == LegacyFamily::None) return fail(error);

    const std::string program(argv[0]);
    switch (family) {
    case LegacyFamily::Acat:
        return translate_acat(program, tokens);
    case LegacyFamily::FastGwa:
        return translate_fastgwa(program, tokens);
    case LegacyFamily::Mr:
        return translate_mr(program, tokens);
    case LegacyFamily::Erm:
        return translate_erm(program, tokens);
    case LegacyFamily::Ecojo:
        return translate_ecojo(program, tokens);
    case LegacyFamily::Cojo:
        return translate_cojo(program, tokens);
    case LegacyFamily::Bat:
        return translate_bat(program, tokens);
    case LegacyFamily::Mlma:
        return translate_mlma(program, tokens);
    case LegacyFamily::Reml:
        return translate_reml(program, tokens);
    case LegacyFamily::He:
        return translate_he(program, tokens);
    case LegacyFamily::Simulation:
        return translate_simulation(program, tokens);
    case LegacyFamily::BlupSnp:
        return translate_blup_snp(program, tokens);
    case LegacyFamily::HapmapDistance:
        return translate_hapmap_distance(program, tokens);
    case LegacyFamily::PopulationPc:
        return translate_population(program, tokens);
    case LegacyFamily::Ld:
        return translate_ld(program, tokens);
    case LegacyFamily::Data:
        return translate_data(program, tokens);
    case LegacyFamily::Grm:
        return translate_grm(program, tokens);
    case LegacyFamily::None:
        break;
    }
    return fail("no analysis has been launched by the option(s)");
}

} // namespace cli
