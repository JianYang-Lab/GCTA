// Parser unit tests for the migration-period `next reml` command tree. The
// tests only exercise cli::parse_reml_command: every usage error must come
// back as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/RemlCli.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

std::vector<char*> make_argv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

cli::RemlParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_reml_command(static_cast<int>(argv.size()), argv.data());
}

// The default arguments reference the phenotype file created by TempFiles;
// the guard is constructed before any parse call, so the path is valid.
std::string pheno_text;

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path pheno_;
    std::filesystem::path qcovar_;
    std::filesystem::path covar_;
    std::filesystem::path gxqe_;
    std::filesystem::path gxe_;
    std::filesystem::path weights_;
    std::filesystem::path sex_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;

    TempFiles() : directory_(std::filesystem::path("reml_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        pheno_ = write("pheno.txt", "F1 I1 0.5\n");
        qcovar_ = write("qcovar.txt", "F1 I1 0.5\n");
        covar_ = write("covar.txt", "F1 I1 A\n");
        gxqe_ = write("gxqe.txt", "F1 I1 0.5\n");
        gxe_ = write("gxe.txt", "F1 I1 A\n");
        weights_ = write("weights.txt", "F1 I1 1.0\n");
        sex_ = write("sex.txt", "F1 I1 1\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        pheno_text = pheno_.string();
    }

    ~TempFiles() {
        std::error_code ignored;
        std::filesystem::remove_all(directory_, ignored);
    }

    std::filesystem::path write(const std::string& name, const std::string& content) {
        const std::filesystem::path path = directory_ / name;
        std::ofstream stream(path);
        stream << content;
        return path;
    }
};

std::string path_text(const std::filesystem::path& path) {
    return path.string();
}

// The default arguments reference the phenotype file created by TempFiles;
// the guard is constructed before any parse call, so the path is valid.
std::vector<std::string> base_arguments() {
    return {"reml", "univariate", "--grm", "grm", "--pheno", pheno_text, "--out", "out"};
}

std::vector<std::string> bivariate_base_arguments() {
    return {"reml", "bivariate", "--grm", "grm", "--pheno", pheno_text, "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::RemlParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults() {
    const cli::RemlParseResult result = parse(base_arguments());
    if (!check(result.should_run_, "defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::RemlCommand& command = result.command_;
    check(command.action_ == cli::RemlAction::Univariate, "defaults: wrong action");
    check(command.grm_.grm_file_ == "grm", "defaults: grm prefix");
    check(!command.grm_.multi_grm_, "defaults: single GRM");
    check(command.grm_.input_binary_, "defaults: binary GRM input");
    check(command.grm_.cutoff_ == -2.0, "defaults: grm-cutoff unset");
    check(command.grm_.adjustment_factor_ == -2.0, "defaults: grm-adj unset");
    check(command.grm_.dosage_compensation_ == -2, "defaults: dc unset");
    check(command.grm_.sex_file_.empty(), "defaults: update-sex unset");
    check(command.grm_.keep_file_.empty() && command.grm_.remove_file_.empty(),
          "defaults: keep/remove unset");
    check(command.pheno_.phenotype_file_ == pheno_text, "defaults: pheno");
    check(command.pheno_.selected_trait_ == 1, "defaults: trait 1");
    check(command.pheno_.quantitative_covariate_file_.empty(), "defaults: qcovar unset");
    check(command.pheno_.covariate_file_.empty(), "defaults: covar unset");
    check(command.solver_.algorithm_ == 0, "defaults: AI-REML algorithm");
    check(command.solver_.max_iterations_ == 100, "defaults: 100 iterations");
    check(command.solver_.prior_proportions_.empty(), "defaults: priors unset");
    check(command.solver_.prior_variances_.empty(), "defaults: priors-var unset");
    check(!command.solver_.fixed_variance_, "defaults: fixed variance off");
    check(!command.solver_.no_constraint_, "defaults: constraint on");
    check(command.solver_.inversion_method_ == 0, "defaults: inversion 0");
    check(command.solver_.diagonal_adjustment_ == 0, "defaults: diag-adj 0");
    check(command.solver_.diagonal_multiplier_ == 0.01, "defaults: diag-mul 0.01");
    check(!command.solver_.no_likelihood_ratio_test_, "defaults: single-GRM LRT on");
    check(command.solver_.reduced_component_drop_.size() == 1 && command.solver_.reduced_component_drop_[0] == 1,
          "defaults: reduced model drops component 1");
    check(!command.solver_.force_converge_ && !command.solver_.no_converge_ &&
              !command.solver_.allow_constrained_run_ && !command.solver_.bending_ &&
              !command.solver_.unit_diagonal_,
          "defaults: convergence and diagonal flags off");
    check(!command.solver_.predict_random_effects_ && !command.solver_.estimate_fixed_effects_ &&
              !command.solver_.estimate_fixed_effect_variance_ && !command.solver_.cross_validation_ &&
              !command.solver_.within_family_,
          "defaults: output flags off");
    check(command.quantitative_environment_file_.empty(), "defaults: gxqe unset");
    check(command.environment_file_.empty(), "defaults: gxe unset");
    check(command.weight_file_.empty(), "defaults: res-diag unset");
    check(command.prevalence_ == -2.0, "defaults: prevalence unset");
    check(command.runtime_.threads_ == 0, "defaults: threads follow the environment");
    check(command.runtime_.out_ == "out", "defaults: out");
}

void check_explicit_mapping(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "reml", "univariate", "--mgrm", "grms.txt", "--input-format", "gz", "--pheno",
        path_text(files.pheno_), "--mpheno", "2", "--qcovar", path_text(files.qcovar_),
        "--covar", path_text(files.covar_), "--gxqe", path_text(files.gxqe_), "--gxe",
        path_text(files.gxe_), "--res-diag", path_text(files.weights_), "--prevalence", "0.2",
        "--grm-cutoff", "0.5", "--grm-adj", "0.5", "--dc", "1", "--update-sex",
        path_text(files.sex_), "--keep", path_text(files.keep_), "--remove",
        path_text(files.remove_), "--algorithm", "2", "--maxit", "50", "--priors", "0.3", "0.3",
        "--priors-var", "0.5", "0.5", "0.5", "--no-constrain", "--inversion", "2", "--diag-adj",
        "1", "--diag-mul", "0.05", "--lrt", "1", "2", "--force-converge", "--allow-no-converge",
        "--amzvc", "--bending", "--diag-one", "--est-fix-varcov", "--within-family", "--out",
        "out", "--threads", "8"};
    const cli::RemlParseResult result = parse(arguments);
    if (!check(result.should_run_, "explicit: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::RemlCommand& command = result.command_;
    check(command.grm_.multi_grm_ && command.grm_.grm_file_ == "grms.txt", "explicit: mgrm list");
    check(!command.grm_.input_binary_, "explicit: gz input format");
    check(command.grm_.cutoff_ == 0.5, "explicit: grm-cutoff");
    check(command.grm_.adjustment_factor_ == 0.5, "explicit: grm-adj");
    check(command.grm_.dosage_compensation_ == 1, "explicit: dc");
    check(command.grm_.sex_file_ == path_text(files.sex_), "explicit: update-sex");
    check(command.grm_.keep_file_ == path_text(files.keep_), "explicit: keep");
    check(command.grm_.remove_file_ == path_text(files.remove_), "explicit: remove");
    check(command.pheno_.phenotype_file_ == path_text(files.pheno_), "explicit: pheno");
    check(command.pheno_.selected_trait_ == 2, "explicit: mpheno");
    check(command.pheno_.quantitative_covariate_file_ == path_text(files.qcovar_), "explicit: qcovar");
    check(command.pheno_.covariate_file_ == path_text(files.covar_), "explicit: covar");
    check(command.quantitative_environment_file_ == path_text(files.gxqe_), "explicit: gxqe");
    check(command.environment_file_ == path_text(files.gxe_), "explicit: gxe");
    check(command.weight_file_ == path_text(files.weights_), "explicit: res-diag");
    check(command.prevalence_ == 0.2, "explicit: prevalence");
    check(command.solver_.algorithm_ == 2, "explicit: EM algorithm");
    check(command.solver_.max_iterations_ == 50, "explicit: maxit");
    check(command.solver_.prior_proportions_.size() == 2, "explicit: priors list");
    check(command.solver_.prior_variances_.size() == 3, "explicit: priors-var list");
    check(!command.solver_.fixed_variance_, "explicit: fixed-var absent");
    check(command.solver_.no_constraint_, "explicit: no-constrain");
    check(command.solver_.inversion_method_ == 2, "explicit: inversion LU");
    check(command.solver_.diagonal_adjustment_ == 1, "explicit: diag-adj");
    check(command.solver_.diagonal_multiplier_ == 0.05, "explicit: diag-mul");
    check(!command.solver_.no_likelihood_ratio_test_, "explicit: --lrt re-enables the LRT");
    check(command.solver_.reduced_component_drop_.size() == 2 &&
              command.solver_.reduced_component_drop_[0] == 1 &&
              command.solver_.reduced_component_drop_[1] == 2,
          "explicit: lrt drop list replaces the default");
    check(command.solver_.force_converge_, "explicit: force-converge");
    check(command.solver_.no_converge_, "explicit: allow-no-converge");
    check(command.solver_.allow_constrained_run_, "explicit: amzvc");
    check(command.solver_.bending_, "explicit: bending");
    check(command.solver_.unit_diagonal_, "explicit: diag-one");
    check(command.solver_.estimate_fixed_effects_ && command.solver_.estimate_fixed_effect_variance_,
          "explicit: est-fix-varcov implies est-fix");
    check(command.solver_.within_family_, "explicit: within-family");
    check(command.runtime_.threads_ == 8, "explicit: threads");
    check(command.runtime_.out_ == "out", "explicit: out");
}

void check_resolution_rules() {
    // The multi-GRM default turns the likelihood-ratio test off; --lrt
    // re-enables it with an explicit component list.
    const cli::RemlParseResult mgrm =
        parse({"reml", "univariate", "--mgrm", "grms.txt", "--pheno", pheno_text, "--out", "out"});
    check(mgrm.should_run_ && mgrm.command_.solver_.no_likelihood_ratio_test_,
          "mgrm defaults to no likelihood-ratio test");
    check(mgrm.command_.solver_.reduced_component_drop_.size() == 1 &&
              mgrm.command_.solver_.reduced_component_drop_[0] == 1,
          "mgrm keeps the default reduced component");

    const cli::RemlParseResult mgrm_lrt =
        parse({"reml", "univariate", "--mgrm", "grms.txt", "--pheno", pheno_text, "--lrt", "2",
               "--out", "out"});
    check(mgrm_lrt.should_run_ && !mgrm_lrt.command_.solver_.no_likelihood_ratio_test_,
          "mgrm with --lrt runs the test");
    check(mgrm_lrt.command_.solver_.reduced_component_drop_.size() == 1 &&
              mgrm_lrt.command_.solver_.reduced_component_drop_[0] == 2,
          "mgrm --lrt replaces the drop list");

    const cli::RemlParseResult no_lrt =
        parse(extend(base_arguments(), {"--no-lrt"}));
    check(no_lrt.should_run_ && no_lrt.command_.solver_.no_likelihood_ratio_test_,
          "single-GRM --no-lrt disables the test");

    const cli::RemlParseResult fixed_var =
        parse(extend(base_arguments(), {"--fixed-var", "0.5", "0.5"}));
    check(fixed_var.should_run_ && fixed_var.command_.solver_.fixed_variance_ &&
              fixed_var.command_.solver_.prior_variances_.size() == 2,
          "fixed-var fixes the components at its values");

    // Negative initial variances stay accepted, as in the legacy path.
    const cli::RemlParseResult negative_priors_var =
        parse(extend(base_arguments(), {"--priors-var", "-0.5", "0.5"}));
    check(negative_priors_var.should_run_, "negative priors-var values stay accepted");

    const cli::RemlParseResult lower_prior =
        parse(extend(base_arguments(), {"--priors", "-10", "1"}));
    check(lower_prior.should_run_, "the legacy priors acceptance range [-10, 1] holds");
}

void check_non_finite_rejections() {
    expect_usage_error("grm-cutoff nan", extend(base_arguments(), {"--grm-cutoff", "nan"}));
    expect_usage_error("grm-cutoff inf", extend(base_arguments(), {"--grm-cutoff", "inf"}));
    expect_usage_error("grm-cutoff above range", extend(base_arguments(), {"--grm-cutoff", "2.5"}));
    expect_usage_error("grm-cutoff negative", extend(base_arguments(), {"--grm-cutoff", "-0.5"}));
    expect_usage_error("grm-adj nan", extend(base_arguments(), {"--grm-adj", "nan"}));
    expect_usage_error("grm-adj above range", extend(base_arguments(), {"--grm-adj", "1.5"}));
    expect_usage_error("priors nan", extend(base_arguments(), {"--priors", "nan"}));
    expect_usage_error("priors inf", extend(base_arguments(), {"--priors", "0.5", "inf"}));
    expect_usage_error("priors-var inf", extend(base_arguments(), {"--priors-var", "inf"}));
    expect_usage_error("fixed-var nan", extend(base_arguments(), {"--fixed-var", "nan"}));
    expect_usage_error("diag-mul inf", extend(base_arguments(), {"--diag-mul", "inf"}));
    expect_usage_error("prevalence nan", extend(base_arguments(), {"--prevalence", "nan"}));
    expect_usage_error("prevalence inf", extend(base_arguments(), {"--prevalence", "inf"}));
    expect_usage_error("priors above one", extend(base_arguments(), {"--priors", "1.5"}));
    expect_usage_error("priors below floor", extend(base_arguments(), {"--priors", "-11"}));
    expect_usage_error("lrt zero", extend(base_arguments(), {"--lrt", "0"}));
    expect_usage_error("lrt not a number", extend(base_arguments(), {"--lrt", "x"}));
    expect_usage_error("prevalence zero", extend(base_arguments(), {"--prevalence", "0"}));
    expect_usage_error("prevalence one", extend(base_arguments(), {"--prevalence", "1"}));
    expect_usage_error("prevalence above range", extend(base_arguments(), {"--prevalence", "1.5"}));
}

void check_usage_errors(const TempFiles& files) {
    expect_usage_error("missing out", {"reml", "univariate", "--grm", "grm", "--pheno", "pheno.txt"});
    expect_usage_error("missing pheno", {"reml", "univariate", "--grm", "grm", "--out", "out"});
    expect_usage_error("both grm inputs",
                       {"reml", "univariate", "--grm", "grm", "--mgrm", "grms.txt", "--pheno",
                        "pheno.txt", "--out", "out"});
    expect_usage_error("no action", {"reml", "--grm", "grm", "--pheno", "pheno.txt", "--out", "out"});
    expect_usage_error("unknown action",
                       {"reml", "bivariate", "--grm", "grm", "--pheno", "pheno.txt", "--out", "out"});
    expect_usage_error("unknown option", extend(base_arguments(), {"--nope"}));
    expect_usage_error("legacy trigger rejected", extend(base_arguments(), {"--reml"}));
    expect_usage_error("legacy bivariate rejected", extend(base_arguments(), {"--reml-bivar", "1", "2"}));
    expect_usage_error("legacy detail rejected", extend(base_arguments(), {"--reml-detail"}));
    expect_usage_error("legacy bendV rejected", extend(base_arguments(), {"--reml-bendV"}));
    expect_usage_error("legacy blup-snp rejected", extend(base_arguments(), {"--blup-snp", "x.txt"}));
    expect_usage_error("genotype input rejected", extend(base_arguments(), {"--bfile", "data"}));
    expect_usage_error("legacy mlma rejected", extend(base_arguments(), {"--mlma"}));
    expect_usage_error("algorithm above range", extend(base_arguments(), {"--algorithm", "3"}));
    expect_usage_error("algorithm negative", extend(base_arguments(), {"--algorithm", "-1"}));
    expect_usage_error("algorithm not a number", extend(base_arguments(), {"--algorithm", "abc"}));
    expect_usage_error("maxit zero", extend(base_arguments(), {"--maxit", "0"}));
    expect_usage_error("maxit above range", extend(base_arguments(), {"--maxit", "10001"}));
    expect_usage_error("maxit not a number", extend(base_arguments(), {"--maxit", "abc"}));
    expect_usage_error("dc above range", extend(base_arguments(), {"--dc", "2"}));
    expect_usage_error("mpheno zero", extend(base_arguments(), {"--mpheno", "0"}));
    expect_usage_error("input format unknown", extend(base_arguments(), {"--input-format", "text"}));
    expect_usage_error("inversion unknown", extend(base_arguments(), {"--inversion", "6"}));
    expect_usage_error("diag-adj unknown", extend(base_arguments(), {"--diag-adj", "3"}));
    expect_usage_error("dc without sex", extend(base_arguments(), {"--dc", "1"}));
    expect_usage_error("priors-var with fixed-var",
                       extend(base_arguments(), {"--priors-var", "0.5", "0.5", "--fixed-var", "1", "1"}));
    expect_usage_error("no-lrt with lrt", extend(base_arguments(), {"--no-lrt", "--lrt", "1"}));
    expect_usage_error("pred-rand with cvblup", extend(base_arguments(), {"--pred-rand", "--cvblup"}));
    expect_usage_error("lrt empty", extend(base_arguments(), {"--lrt"}));
    expect_usage_error("threads zero", extend(base_arguments(), {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(base_arguments(), {"--threads", "1001"}));
    expect_usage_error("missing pheno file", extend({"reml", "univariate", "--grm", "grm", "--out", "out"},
                                                    {"--pheno", "does_not_exist.txt"}));
    expect_usage_error("missing update-sex file", extend(base_arguments(), {"--update-sex", "missing.txt"}));
    expect_usage_error("positional junk", extend(base_arguments(), {"junk"}));

    // --dc with its companion and the single-flag variants stay valid.
    const cli::RemlParseResult dc_with_sex =
        parse(extend(base_arguments(), {"--dc", "0", "--update-sex", path_text(files.sex_)}));
    check(dc_with_sex.should_run_, "dc with update-sex must parse: " + dc_with_sex.error_message_);
}

void check_null_model(const TempFiles& files) {
    // The legacy --reml without --grm/--mgrm fitted the null model; the GRM
    // input is optional on the univariate command and stays empty.
    const std::vector<std::string> null_model = {"reml", "univariate", "--pheno", pheno_text, "--out", "out"};
    const cli::RemlParseResult plain = parse(null_model);
    if (check(plain.should_run_, "null model: parse unexpectedly failed: " + plain.error_message_)) {
        check(plain.command_.grm_.grm_file_.empty(), "null model: no GRM prefix");
        check(!plain.command_.grm_.multi_grm_, "null model: not a multi-GRM run");
        check(!plain.command_.solver_.no_likelihood_ratio_test_, "null model: likelihood-ratio flag unset");
    }

    // The phenotype and solver modifiers still take effect: sample filters,
    // covariates, the residual weights, fixed effects and the solver policy.
    const std::vector<std::string> with_modifiers =
        extend(null_model, {"--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
                            "--qcovar", path_text(files.qcovar_), "--covar", path_text(files.covar_),
                            "--gxqe", path_text(files.gxqe_), "--res-diag", path_text(files.weights_),
                            "--est-fix", "--prevalence", "0.01", "--algorithm", "1", "--maxit", "50"});
    const cli::RemlParseResult modifiers = parse(with_modifiers);
    check(modifiers.should_run_, "null model with modifiers must parse: " + modifiers.error_message_);
    check(modifiers.command_.grm_.keep_file_ == path_text(files.keep_), "null model: keep file recorded");

    // Nothing can prune, adjust, parameterize, test or predict from a GRM
    // that is not there: the legacy path dropped these silently.
    const std::string sex = path_text(files.sex_);
    const std::vector<std::pair<std::string, std::vector<std::string>>> dependent = {
        {"--grm-cutoff", {"--grm-cutoff", "0.05"}},
        {"--grm-adj", {"--grm-adj", "0"}},
        {"--dc", {"--dc", "1", "--update-sex", sex}},
        {"--update-sex", {"--update-sex", sex}},
        {"--input-format", {"--input-format", "gz"}},
        {"--gxe", {"--gxe", path_text(files.gxe_)}},
        {"--pred-rand", {"--pred-rand"}},
        {"--cvblup", {"--cvblup"}},
        {"--lrt", {"--lrt", "1"}},
        {"--no-lrt", {"--no-lrt"}},
        {"--bending", {"--bending"}},
        {"--diag-one", {"--diag-one"}},
        {"--within-family", {"--within-family"}},
    };
    for (const auto& [flag, extra] : dependent) {
        const cli::RemlParseResult result = parse(extend(null_model, extra));
        const std::string label = "null model with " + flag;
        check(!result.should_run_, label + ": unexpectedly parsed as a run");
        check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
        check(result.error_message_ == flag + " requires a GRM input: pass --grm or --mgrm",
              label + ": unexpected message '" + result.error_message_ + "'");
    }
}

void check_config_file(const TempFiles& files) {
    const std::filesystem::path config = files.directory_ / "reml_config.toml";
    {
        std::ofstream stream(config);
        stream << "grm = \"grm\"\n"
               << "pheno = \"" << path_text(files.pheno_) << "\"\n"
               << "out = \"config_out\"\n"
               << "threads = 2\n";
    }

    const cli::RemlParseResult after_action =
        parse({"reml", "univariate", "--config", path_text(config)});
    check(after_action.should_run_, "config after action: " + after_action.error_message_);
    check(after_action.command_.grm_.grm_file_ == "grm", "config after action: grm");
    check(after_action.command_.runtime_.out_ == "config_out", "config after action: out");
    check(after_action.command_.runtime_.threads_ == 2, "config after action: threads");

    const cli::RemlParseResult before_action =
        parse({"reml", "--config", path_text(config), "univariate"});
    check(before_action.should_run_, "config before action: " + before_action.error_message_);
    check(before_action.command_.runtime_.out_ == "config_out", "config before action: out");

    const cli::RemlParseResult overridden = parse(
        {"reml", "univariate", "--config", path_text(config), "--out", "cli_out", "--threads", "4"});
    check(overridden.should_run_, "config CLI override: " + overridden.error_message_);
    check(overridden.command_.runtime_.out_ == "cli_out", "config CLI override: out");
    check(overridden.command_.runtime_.threads_ == 4, "config CLI override: threads");
}

void check_help() {
    const cli::RemlParseResult root = parse({"reml", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("univariate") != std::string::npos, "root help: mentions the action");
    check(root.help_text_.find("--config") != std::string::npos, "root help: lists --config");

    const cli::RemlParseResult univariate = parse({"reml", "univariate", "--help"});
    check(!univariate.should_run_ && univariate.exit_code_ == 0, "univariate help: exit code 0 expected");
    check(univariate.help_text_.find("--algorithm") != std::string::npos,
          "univariate help: lists --algorithm");
    check(univariate.help_text_.find("--input-format") != std::string::npos,
          "univariate help: lists --input-format");
    check(univariate.help_text_.find("--reml") == std::string::npos,
          "univariate help: no legacy --reml spellings");

    const cli::RemlParseResult short_flag = parse({"reml", "univariate", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "univariate -h: exit code 0 expected");

    // Help short-circuits the required options, the input rule and the
    // cross-option conflicts.
    const cli::RemlParseResult bare =
        parse({"reml", "univariate", "--no-lrt", "--lrt", "1", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0,
          "help wins over cross-option conflicts: exit code 0 expected");
}

void check_bivariate_defaults() {
    const cli::RemlParseResult result = parse(bivariate_base_arguments());
    if (!check(result.should_run_, "bivariate defaults: parse unexpectedly failed: " + result.error_message_))
        return;
    const cli::RemlCommand& command = result.command_;
    check(command.action_ == cli::RemlAction::Bivariate, "bivariate defaults: wrong action");
    check(command.grm_.grm_file_ == "grm", "bivariate defaults: grm prefix");
    check(!command.grm_.multi_grm_ && command.grm_.input_binary_, "bivariate defaults: single binary GRM");
    check(command.grm_.cutoff_ == -2.0 && command.grm_.adjustment_factor_ == -2.0 &&
              command.grm_.dosage_compensation_ == -2,
          "bivariate defaults: GRM manipulation unset");
    check(command.grm_.sex_file_.empty() && command.grm_.keep_file_.empty() && command.grm_.remove_file_.empty(),
          "bivariate defaults: sample inputs unset");
    check(command.pheno_.phenotype_file_ == pheno_text, "bivariate defaults: pheno");
    check(command.pheno_.selected_trait_ == 1 && command.second_trait_ == 2,
          "bivariate defaults: traits 1 and 2");
    check(command.pheno_.quantitative_covariate_file_.empty() && command.pheno_.covariate_file_.empty(),
          "bivariate defaults: covariates unset");
    check(command.solver_.algorithm_ == 0 && command.solver_.max_iterations_ == 100,
          "bivariate defaults: AI-REML with 100 iterations");
    check(command.solver_.prior_proportions_.empty() && command.solver_.prior_variances_.empty() &&
              !command.solver_.fixed_variance_ && !command.solver_.no_constraint_,
          "bivariate defaults: priors and constraint unset");
    check(command.solver_.inversion_method_ == 0 && command.solver_.diagonal_adjustment_ == 0 &&
              command.solver_.diagonal_multiplier_ == 0.01,
          "bivariate defaults: inversion policy defaults");
    check(!command.solver_.force_converge_ && !command.solver_.no_converge_ &&
              !command.solver_.allow_constrained_run_,
          "bivariate defaults: convergence flags off");
    check(!command.solver_.predict_random_effects_ && !command.solver_.estimate_fixed_effects_ &&
              !command.solver_.estimate_fixed_effect_variance_ && !command.solver_.cross_validation_,
          "bivariate defaults: output flags off");
    check(command.prevalence_ == -2.0 && command.second_prevalence_ == -2.0,
          "bivariate defaults: prevalences unset");
    check(!command.ignore_residual_covariance_ && command.fixed_correlation_values_.empty() &&
              !command.no_correlation_constraint_,
          "bivariate defaults: bivariate modifiers off");
    check(command.runtime_.threads_ == 0, "bivariate defaults: threads follow the environment");
    check(command.runtime_.out_ == "out", "bivariate defaults: out");
}

void check_bivariate_explicit_mapping(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "reml", "bivariate", "3", "2", "--mgrm", "grms.txt", "--input-format", "gz", "--pheno",
        path_text(files.pheno_), "--qcovar", path_text(files.qcovar_), "--covar", path_text(files.covar_),
        "--prevalence", "0.1", "0.4", "--grm-cutoff", "0.5", "--grm-adj", "0.5", "--dc", "1", "--update-sex",
        path_text(files.sex_), "--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
        "--algorithm", "1", "--maxit", "20", "--priors-var", "0.5", "0.5", "--no-constrain", "--inversion",
        "2", "--diag-adj", "1", "--diag-mul", "0.05", "--force-converge", "--allow-no-converge", "--amzvc",
        "--est-fix-varcov", "--ignore-residual-covariance", "--fixed-correlation", "0.5", "-0.5",
        "--no-correlation-constrain", "--out", "out", "--threads", "4"};
    const cli::RemlParseResult result = parse(arguments);
    if (!check(result.should_run_,
               "bivariate explicit: parse unexpectedly failed: " + result.error_message_))
        return;
    const cli::RemlCommand& command = result.command_;
    check(command.action_ == cli::RemlAction::Bivariate, "bivariate explicit: wrong action");
    check(command.pheno_.selected_trait_ == 3 && command.second_trait_ == 2,
          "bivariate explicit: positional trait pair");
    check(command.grm_.multi_grm_ && command.grm_.grm_file_ == "grms.txt" && !command.grm_.input_binary_,
          "bivariate explicit: gz multi-GRM input");
    check(command.grm_.cutoff_ == 0.5 && command.grm_.adjustment_factor_ == 0.5 &&
              command.grm_.dosage_compensation_ == 1,
          "bivariate explicit: GRM manipulation");
    check(command.grm_.sex_file_ == path_text(files.sex_) &&
              command.grm_.keep_file_ == path_text(files.keep_) &&
              command.grm_.remove_file_ == path_text(files.remove_),
          "bivariate explicit: sample inputs");
    check(command.pheno_.phenotype_file_ == path_text(files.pheno_) &&
              command.pheno_.quantitative_covariate_file_ == path_text(files.qcovar_) &&
              command.pheno_.covariate_file_ == path_text(files.covar_),
          "bivariate explicit: pheno and covariates");
    check(command.prevalence_ == 0.1 && command.second_prevalence_ == 0.4,
          "bivariate explicit: two prevalences fill the traits separately");
    check(command.solver_.algorithm_ == 1 && command.solver_.max_iterations_ == 20,
          "bivariate explicit: shared solver values");
    check(command.solver_.prior_variances_.size() == 2 && !command.solver_.fixed_variance_ &&
              command.solver_.no_constraint_,
          "bivariate explicit: shared priors");
    check(command.solver_.inversion_method_ == 2 && command.solver_.diagonal_adjustment_ == 1 &&
              command.solver_.diagonal_multiplier_ == 0.05,
          "bivariate explicit: shared inversion policy");
    check(command.solver_.force_converge_ && command.solver_.no_converge_ &&
              command.solver_.allow_constrained_run_,
          "bivariate explicit: shared convergence flags");
    check(command.solver_.estimate_fixed_effects_ && command.solver_.estimate_fixed_effect_variance_,
          "bivariate explicit: est-fix-varcov implies est-fix");
    check(command.ignore_residual_covariance_, "bivariate explicit: ignore-residual-covariance");
    check(command.fixed_correlation_values_.size() == 2 && command.fixed_correlation_values_[0] == 0.5 &&
              command.fixed_correlation_values_[1] == -0.5,
          "bivariate explicit: mixed fixed-correlation list stays accepted");
    check(command.no_correlation_constraint_, "bivariate explicit: no-correlation-constrain");
    check(command.runtime_.threads_ == 4, "bivariate explicit: threads");
    check(command.runtime_.out_ == "out", "bivariate explicit: out");

    // One prevalence value covers both traits; the boundary values 0 and 1
    // stay inside the inclusive legacy bivariate range.
    const cli::RemlParseResult one_prevalence =
        parse(extend(bivariate_base_arguments(), {"--prevalence", "0.3"}));
    check(one_prevalence.should_run_ && one_prevalence.command_.prevalence_ == 0.3 &&
              one_prevalence.command_.second_prevalence_ == 0.3,
          "bivariate prevalence: one value fills both traits");
    const cli::RemlParseResult bounds =
        parse(extend(bivariate_base_arguments(), {"--prevalence", "0", "1"}));
    check(bounds.should_run_ && bounds.command_.prevalence_ == 0.0 && bounds.command_.second_prevalence_ == 1.0,
          "bivariate prevalence: the inclusive [0, 1] range holds");
}

void check_bivariate_non_finite_rejections() {
    expect_usage_error("bivariate prevalence nan",
                       extend(bivariate_base_arguments(), {"--prevalence", "nan"}));
    expect_usage_error("bivariate prevalence inf",
                       extend(bivariate_base_arguments(), {"--prevalence", "inf", "0.5"}));
    expect_usage_error("bivariate prevalence above range",
                       extend(bivariate_base_arguments(), {"--prevalence", "0.5", "1.5"}));
    expect_usage_error("bivariate fixed-correlation nan",
                       extend(bivariate_base_arguments(), {"--fixed-correlation", "nan"}));
    expect_usage_error("bivariate fixed-correlation inf",
                       extend(bivariate_base_arguments(), {"--fixed-correlation", "inf"}));
    expect_usage_error("bivariate fixed-correlation above range",
                       extend(bivariate_base_arguments(), {"--fixed-correlation", "1.5"}));
    expect_usage_error("bivariate fixed-correlation below range",
                       extend(bivariate_base_arguments(), {"--fixed-correlation", "-1.5"}));
    expect_usage_error("bivariate grm-cutoff nan",
                       extend(bivariate_base_arguments(), {"--grm-cutoff", "nan"}));
    expect_usage_error("bivariate priors inf", extend(bivariate_base_arguments(), {"--priors", "0.5", "inf"}));
    expect_usage_error("bivariate priors-var nan",
                       extend(bivariate_base_arguments(), {"--priors-var", "nan"}));
    expect_usage_error("bivariate fixed-var nan",
                       extend(bivariate_base_arguments(), {"--fixed-var", "nan"}));
    expect_usage_error("bivariate diag-mul inf", extend(bivariate_base_arguments(), {"--diag-mul", "inf"}));
}

void check_bivariate_usage_errors(const TempFiles& files) {
    expect_usage_error("bivariate missing out",
                       {"reml", "bivariate", "--grm", "grm", "--pheno", "pheno.txt"});
    expect_usage_error("bivariate missing pheno", {"reml", "bivariate", "--grm", "grm", "--out", "out"});
    expect_usage_error("bivariate no grm input",
                       {"reml", "bivariate", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("bivariate both grm inputs",
                       {"reml", "bivariate", "--grm", "grm", "--mgrm", "grms.txt", "--pheno", "pheno.txt",
                        "--out", "out"});
    // The trait positions: exactly two, integers >= 1 and different.
    expect_usage_error("bivariate one trait", extend(bivariate_base_arguments(), {"2"}));
    expect_usage_error("bivariate same traits", extend(bivariate_base_arguments(), {"2", "2"}));
    expect_usage_error("bivariate zero trait", extend(bivariate_base_arguments(), {"0", "2"}));
    expect_usage_error("bivariate negative trait", extend(bivariate_base_arguments(), {"1", "-2"}));
    expect_usage_error("bivariate trait not a number", extend(bivariate_base_arguments(), {"x", "2"}));
    expect_usage_error("bivariate three traits", extend(bivariate_base_arguments(), {"1", "2", "3"}));
    // The univariate-only options have no bivariate workflow fields and are
    // rejected as unknown, including the legacy spellings.
    expect_usage_error("bivariate no-lrt rejected", extend(bivariate_base_arguments(), {"--no-lrt"}));
    expect_usage_error("bivariate lrt rejected", extend(bivariate_base_arguments(), {"--lrt", "1"}));
    expect_usage_error("bivariate bending rejected", extend(bivariate_base_arguments(), {"--bending"}));
    expect_usage_error("bivariate diag-one rejected", extend(bivariate_base_arguments(), {"--diag-one"}));
    expect_usage_error("bivariate within-family rejected",
                       extend(bivariate_base_arguments(), {"--within-family"}));
    expect_usage_error("bivariate mpheno rejected", extend(bivariate_base_arguments(), {"--mpheno", "2"}));
    expect_usage_error("bivariate gxe rejected", extend(bivariate_base_arguments(), {"--gxe", "x.txt"}));
    expect_usage_error("bivariate gxqe rejected", extend(bivariate_base_arguments(), {"--gxqe", "x.txt"}));
    expect_usage_error("bivariate res-diag rejected", extend(bivariate_base_arguments(), {"--res-diag", "x.txt"}));
    expect_usage_error("bivariate legacy trigger rejected",
                       extend(bivariate_base_arguments(), {"--reml-bivar", "1", "2"}));
    expect_usage_error("bivariate legacy nocove rejected",
                       extend(bivariate_base_arguments(), {"--reml-bivar-nocove"}));
    // The shared solver conflicts carry over from the univariate rules.
    expect_usage_error("bivariate dc without sex", extend(bivariate_base_arguments(), {"--dc", "1"}));
    expect_usage_error("bivariate priors-var with fixed-var",
                       extend(bivariate_base_arguments(), {"--priors-var", "0.5", "0.5", "--fixed-var", "1", "1"}));
    expect_usage_error("bivariate pred-rand with cvblup",
                       extend(bivariate_base_arguments(), {"--pred-rand", "--cvblup"}));
    // The bivariate workflow has no cross-validation step; legacy disabled
    // the option with a warning and the pinned reference segfaulted on it.
    expect_usage_error("bivariate cvblup", extend(bivariate_base_arguments(), {"--cvblup"}));
    expect_usage_error("bivariate prevalence empty", extend(bivariate_base_arguments(), {"--prevalence"}));
    expect_usage_error("bivariate fixed-correlation empty",
                       extend(bivariate_base_arguments(), {"--fixed-correlation"}));
    expect_usage_error("bivariate algorithm above range",
                       extend(bivariate_base_arguments(), {"--algorithm", "3"}));
    expect_usage_error("bivariate inversion unknown", extend(bivariate_base_arguments(), {"--inversion", "6"}));

    // --dc with its companion stays valid.
    const cli::RemlParseResult dc_with_sex =
        parse(extend(bivariate_base_arguments(), {"--dc", "0", "--update-sex", path_text(files.sex_)}));
    check(dc_with_sex.should_run_, "bivariate dc with update-sex must parse: " + dc_with_sex.error_message_);

    // --device and --gpu-id rules on univariate and bivariate REML.
    const cli::RemlParseResult uni_cuda =
        parse(extend(base_arguments(), {"--device", "cuda", "--gpu-id", "1"}));
    check(uni_cuda.should_run_, "univariate cuda parses: " + uni_cuda.error_message_);
    check(uni_cuda.command_.solver_.device_ == "cuda" && uni_cuda.command_.solver_.gpu_id_ == 1,
          "univariate cuda records device and gpu_id");

    const cli::RemlParseResult bivar_cuda =
        parse(extend(bivariate_base_arguments(), {"--device", "cuda", "--gpu-id", "0"}));
    check(bivar_cuda.should_run_, "bivariate cuda parses: " + bivar_cuda.error_message_);
    check(bivar_cuda.command_.solver_.device_ == "cuda" && bivar_cuda.command_.solver_.gpu_id_ == 0,
          "bivariate cuda records device and gpu_id");

    expect_usage_error("univariate gpu-id without cuda", extend(base_arguments(), {"--gpu-id", "0"}));
    expect_usage_error("univariate cuda with within-family",
                       extend(base_arguments(), {"--device", "cuda", "--within-family"}));
    expect_usage_error("univariate cuda with LU inversion",
                       extend(base_arguments(), {"--device", "cuda", "--inversion", "2"}));
    expect_usage_error("bivariate gpu-id without cuda", extend(bivariate_base_arguments(), {"--gpu-id", "0"}));
    expect_usage_error("bivariate cuda with LU inversion",
                       extend(bivariate_base_arguments(), {"--device", "cuda", "--inversion", "2"}));
}

void check_bivariate_help() {
    const cli::RemlParseResult bivariate = parse({"reml", "bivariate", "--help"});
    check(!bivariate.should_run_ && bivariate.exit_code_ == 0, "bivariate help: exit code 0 expected");
    check(bivariate.help_text_.find("--fixed-correlation") != std::string::npos,
          "bivariate help: lists --fixed-correlation");
    check(bivariate.help_text_.find("--ignore-residual-covariance") != std::string::npos,
          "bivariate help: lists --ignore-residual-covariance");
    check(bivariate.help_text_.find("--no-correlation-constrain") != std::string::npos,
          "bivariate help: lists --no-correlation-constrain");
    check(bivariate.help_text_.find("--algorithm") != std::string::npos,
          "bivariate help: lists the shared solver options");
    check(bivariate.help_text_.find("--lrt") == std::string::npos,
          "bivariate help: no univariate-only likelihood-ratio options");
    check(bivariate.help_text_.find("--within-family") == std::string::npos,
          "bivariate help: no univariate-only within-family option");
    check(bivariate.help_text_.find("--reml") == std::string::npos,
          "bivariate help: no legacy spellings");

    const cli::RemlParseResult root = parse({"reml", "--help"});
    check(root.help_text_.find("bivariate") != std::string::npos, "root help: mentions both actions");
}

} // namespace

int main() {
    TempFiles files;
    check_defaults();
    check_explicit_mapping(files);
    check_resolution_rules();
    check_non_finite_rejections();
    check_usage_errors(files);
    check_null_model(files);
    check_config_file(files);
    check_help();
    check_bivariate_defaults();
    check_bivariate_explicit_mapping(files);
    check_bivariate_non_finite_rejections();
    check_bivariate_usage_errors(files);
    check_bivariate_help();

    if (failures != 0) {
        std::cerr << failures << " reml CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "reml CLI parser checks passed" << std::endl;
    return 0;
}
