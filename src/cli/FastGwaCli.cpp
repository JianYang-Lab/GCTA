// Parser for the typed `fastgwa` command tree. It builds a
// typed cli::FastGwaCommand with CLI11 and never serializes canonical legacy
// argv; the legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/FastGwaCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {
namespace {

std::string non_finite_list_error(const std::string& flag, const std::vector<double>& values) {
    for (const double value : values) {
        if (!std::isfinite(value)) return flag + " values must be finite numbers";
    }
    return "";
}

// The Range validators cannot see through NaN, so every explicitly given real
// is re-checked for finiteness; the message names the range the CLI11 check
// already enforces for finite inputs.
std::string non_finite_error(const CLI::Option* option, const std::string& message, double value) {
    if (option->count() > 0 && !std::isfinite(value)) return message;
    return "";
}

FastGwaInverseMethod inverse_method_value(const std::string& name) {
    if (name == "llt") return FastGwaInverseMethod::Llt;
    if (name == "cg") return FastGwaInverseMethod::Cg;
    if (name == "pardiso") return FastGwaInverseMethod::Pardiso;
    if (name == "tcg") return FastGwaInverseMethod::Tcg;
    if (name == "lscg") return FastGwaInverseMethod::Lscg;
    if (name == "inv-t1") return FastGwaInverseMethod::InvT1;
    return FastGwaInverseMethod::Ldlt;
}

FastGwaVgEstimator vg_estimator_value(const std::string& name) {
    if (name == "HE") return FastGwaVgEstimator::He;
    if (name == "MCREML") return FastGwaVgEstimator::Mcreml;
    return FastGwaVgEstimator::Reml;
}

// The input slice of every action: exactly one of the eight genotype sources,
// the BGEN sample file, the shared loader filters and the dosage-awareness
// filters of the family. The prefixes (--bfile, --pfile, --bpfile) get no
// file check; the real files (the BGEN file, the list files, the sample
// file) do.
void add_fastgwa_input_options(CLI::App& app, FastGwaCommand& command) {
    auto* source = app.add_option_group(
        "genotype input",
        "exactly one of --bfile, --mbfile, --bgen, --mbgen, --pfile, --bpfile, --mpfile or --mbpfile");
    source->add_option("--bfile", command.input_.bfile_, "PLINK binary fileset prefix");
    source->add_option("--mbfile", command.input_.mbfile_, "File of PLINK binary fileset prefixes");
    source->add_option("--bgen", command.genotype_.bgen_file_, "BGEN genotype file")
        ->check(CLI::ExistingFile);
    source->add_option("--mbgen", command.genotype_.mbgen_file_, "File of BGEN genotype files")
        ->check(CLI::ExistingFile);
    source->add_option("--pfile", command.genotype_.pfile_, "PLINK2 binary fileset prefix");
    source->add_option("--bpfile", command.genotype_.bpfile_, "PLINK binary fileset prefix");
    source->add_option("--mpfile", command.genotype_.mpfile_, "File of PLINK2 fileset prefixes")
        ->check(CLI::ExistingFile);
    source->add_option("--mbpfile", command.genotype_.mbpfile_, "File of PLINK binary fileset prefixes")
        ->check(CLI::ExistingFile);
    source->require_option(1);
    app.add_option("--sample", command.genotype_.sample_file_, "BGEN sample file")
        ->check(CLI::ExistingFile);
    add_genotype_filter_options(app, command.input_);
    add_autosome_num_option(app, command.input_);
    add_update_sex_option(app, command.input_);
    // The dosage-awareness filters; --hard-call-thresh and --dosage-call
    // only shape how the loader builds the genotype matrix from the BGEN
    // dosages (they do not convert the dosage-based association loop to hard
    // calls) and are post-checked to BGEN inputs. The legacy --filter-sex
    // spelling is not declared for raw fastGWA runs and stays rejected.
    app.add_option("--geno", command.genotype_.geno_, "Filter SNPs with a missingness rate above this value")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--info", command.genotype_.info_, "Filter SNPs below this imputation info score")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--dc", command.genotype_.dc_, "Dosage compensation: -1 equal variance, 0 none, 1 full")
        ->check(CLI::Range(-1.0, 1.0));
    app.add_option("--hard-call-thresh", command.genotype_.hard_call_thresh_,
                   "Dosage-to-hard-call threshold of the BGEN input")
        ->check(CLI::Range(0.0, 1.0));
    app.add_flag("--dosage-call", command.genotype_.dosage_call_,
                 "Call the BGEN dosages with the --hard-call-thresh rule");
    app.add_flag("--nofilter", command.genotype_.no_filter_,
                 "Keep every SNP and write NA rows instead of dropping them");
}

} // namespace

FastGwaParseResult parse_fastgwa_command(int argc, char* argv[]) {
    FastGwaParseResult result;
    FastGwaCommand& command = result.command_;
    // The max-MAF default of the family lives in the typed config (the
    // shared struct keeps the unset 0 sentinel of the other families); the
    // explicit spellings are value-checked below.
    command.input_.max_maf_ = 0.5;

    CLI::App app{"fastGWA genome-wide association analyses", "gcta64 fastgwa"};
    app.require_subcommand(1);

    auto* lr = app.add_subcommand("lr", "fastGWA linear regression association analysis");
    auto* mlm = app.add_subcommand("mlm", "fastGWA MLM association analysis (GRAMMAR-Gamma)");
    auto* exact = app.add_subcommand("exact", "fastGWA MLM association analysis (exact test)");
    auto* binary = app.add_subcommand("binary", "fastGWA GLMM association analysis of binary traits");
    auto* load_model = app.add_subcommand("load-model", "Association analysis with a saved fastGWA model");
    load_model->add_option("model-prefix", command.model_prefix_, "Prefix of the saved fastGWA model")
        ->required();

    // The runtime head and the input slice of every action.
    for (CLI::App* action : {lr, mlm, exact, binary, load_model}) {
        add_out_option(*action, command.runtime_);
        add_fastgwa_input_options(*action, command);
    }

    // The sparse-GRM input of the mixed-model actions; lr rejects the
    // spelling (the linear regression is incompatible with --grm-sparse) and
    // load-model embeds the GRM in the saved model.
    for (CLI::App* action : {mlm, exact, binary}) {
        action->add_option("--grm-sparse", command.modifiers_.grm_sparse_file_,
                           "Sparse GRM file prefix (exactly one file)")
            ->required();
    }

    // The phenotype and covariate slice of the model-building actions; the
    // load-model action embeds the phenotype and covariates.
    for (CLI::App* action : {lr, mlm, exact, binary}) {
        add_pheno_option(*action, command.pheno_);
        add_mpheno_option(*action, command.pheno_);
        add_covariate_options(*action, command.pheno_);
        action->add_option("--rcovar", command.covar_.rcovar_file_,
                           "File of covariates modelled together with the marker")
            ->check(CLI::ExistingFile);
        action->add_option("--covar-maxlevel", command.covar_.covar_maxlevel_,
                           "Maximum number of levels of a discrete covariate");
        action->add_option("--test-covar", command.covar_.test_covar_file_,
                           "Diagnostic: print the raw and mapped covariate values of the template file")
            ->check(CLI::ExistingFile);
    }

    // The fastGWA-GE environment analysis of lr/mlm; the legacy exact+envir
    // combination crashes in the pinned implementation and is not a valid mode.
    // Binary rejects it too, and load-model embeds the environment.
    for (CLI::App* action : {lr, mlm}) {
        action->add_option("--envir", command.covar_.envir_file_,
                           "File of environment variable values for the GxE 2df test")
            ->check(CLI::ExistingFile);
        action->add_option("--grid-size", command.modifiers_.grid_size_,
                           "Number of hyperparameter grid points (>= 2)");
        action->add_flag("--optimal-rho", command.modifiers_.optimal_rho_,
                         "Write the optimal GxE hyperparameter to <out>.optimalrho");
        action->add_flag("--no-sandwich", command.modifiers_.no_sandwich_,
                         "Use the model-based variance estimator instead of the sandwich one");
    }

    // The variance-component controls of the grid-search actions.
    std::string est_vg_method = "REML";
    for (CLI::App* action : {mlm, exact}) {
        action->add_option("--est-vg", est_vg_method, "Vg estimator of the grid search: REML, HE or MCREML")
            ->check(CLI::IsMember({"REML", "HE", "MCREML"}));
        action->add_option("--ge", command.modifiers_.ge_,
                           "The genetic and GxE variance proportions of the 2df test")
            ->expected(2);
        action->add_flag("--rel-only", command.modifiers_.rel_only_,
                         "Estimate the Vg from the related pairs only");
        action->add_option("--load-inv", command.modifiers_.load_inv_file_,
                           "Prefix of the saved V inverse to load instead of the REML fit");
    }
    for (CLI::App* action : {mlm, exact, binary}) {
        action->add_flag("--reml-detail", command.modifiers_.reml_detail_,
                         "Print the per-iteration REML detail");
    }

    // The GRAMMAR-Gamma tuning pair of mlm and binary.
    for (CLI::App* action : {mlm, binary}) {
        action->add_flag("--c-inf", command.modifiers_.c_inf_,
                         "Write the GRAMMAR-Gamma tuning markers to <out>.cinf");
        action->add_flag("--c-inf-no-filter", command.modifiers_.c_inf_no_filter_,
                         "Relax the marker filters of the GRAMMAR-Gamma tuning");
    }

    // The binary-model fit controls; both are value-checked after the parse
    // (cv-threshold > 0, tao-start >= 0, both finite).
    binary->add_option("--cv-threshold", command.modifiers_.cv_threshold_,
                       "Minimum coefficient of variation of a valid REML fit");
    binary->add_option("--tao-start", command.modifiers_.tao_start_,
                       "Starting tao value of the binary REML iteration");

    // The exact-test V inverse output.
    exact->add_flag("--save-inv", command.modifiers_.save_inv_,
                    "Save the V inverse of the model fit for the --load-inv step");
    // The mlm residual output; the new spelling of --save-fastGWA-mlm-residual.
    // The artifacts keep the legacy doubled suffix.
    mlm->add_flag("--save-residual", command.modifiers_.save_residual_,
                  "Save the GRAMMAR-Gamma residual and gamma (<out>.fastGWA.fastGWA.residual/.gamma)");

    // The output-trigger flags of the fitting actions, the grid-search
    // controls of mlm/exact and the V inversion of the exact fit; load-model
    // embeds them all.
    for (CLI::App* action : {lr, mlm, exact, binary}) {
        action->add_flag("--model-only", command.modifiers_.model_only_,
                         "Save the model only and skip the association step");
        action->add_flag("--save-pheno", command.modifiers_.save_pheno_,
                         "Save the analyzed phenotype residuals");
        action->add_flag("--joint-covar", command.modifiers_.joint_covar_,
                         "Test the covariates jointly with the marker");
    }
    for (CLI::App* action : {mlm, exact}) {
        action->add_flag("--force-gwa", command.modifiers_.force_gwa_,
                         "Run the association step even when the Vg estimate is negative");
        action->add_option("--h2-limit", command.modifiers_.h2_limit_,
                           "Upper limit of the variance-explained proportion in the REML fit");
    }
    std::string inverse_method = "ldlt";
    exact->add_option("--inverse", inverse_method,
                      "V inversion method: ldlt, llt, cg, pardiso, tcg, lscg or inv-t1")
        ->check(CLI::IsMember({"ldlt", "llt", "cg", "pardiso", "tcg", "lscg", "inv-t1"}));

    // The burden second step of load-model: the GLMM (.mdl.bin2) flavor
    // serves it; the linear .mdl.bin flavor does not and the runner reports
    // that explicitly. --no-sandwich is allowed on load-model: the loaded
    // GxE model embeds the environment and the spelling selects the
    // association estimator.
    load_model->add_flag("--burden", command.burden_test_,
                         "Run the set-based burden test on the loaded GLMM model");
    load_model->add_option("--set-list", command.set_list_file_, "File of gene start/end set lists")
        ->check(CLI::ExistingFile);
    load_model->add_flag("--no-sandwich", command.modifiers_.no_sandwich_,
                         "Use the model-based variance estimator instead of the sandwich one");

    // The runtime tail of every action; --seed and --save-bin are allowed on
    // load-model because the association loop reads them there.
    for (CLI::App* action : {lr, mlm, exact, binary, load_model}) {
        action->add_option("--seed", command.modifiers_.seed_, "Random seed (uint32)")
            ->check(CLI::Range(0u, 4294967295u));
        action->add_flag("--save-bin", command.modifiers_.save_bin_,
                         "Save the association results in binary format");
        add_threads_option(*action, command.runtime_);
    }

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.should_run_ = false;
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        // The help flag is inherited by every action; report the help of the
        // action that asked for it, or of the command tree itself.
        const CLI::App* helped = &app;
        for (const CLI::App* sub : {lr, mlm, exact, binary, load_model}) {
            if (sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : {lr, mlm, exact, binary, load_model}) {
        if (sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ = "fastgwa requires exactly one action: lr, mlm, exact, binary or load-model";
        return result;
    }

    command.modifiers_.inverse_ = inverse_method_value(inverse_method);
    command.modifiers_.est_vg_ = vg_estimator_value(est_vg_method);

    // Option handles of the cross-option rules; the counts tell given state
    // apart from the typed defaults. Several spellings exist on a subset of
    // the actions only, so the handles are fetched conditionally.
    const bool has_envir_options = used == lr || used == mlm;
    const CLI::Option* sample = used->get_option("--sample");
    const CLI::Option* maf = used->get_option("--maf");
    const CLI::Option* max_maf = used->get_option("--max-maf");
    const CLI::Option* geno = used->get_option("--geno");
    const CLI::Option* info = used->get_option("--info");
    const CLI::Option* dc = used->get_option("--dc");
    const CLI::Option* hard_call = used->get_option("--hard-call-thresh");
    const CLI::Option* dosage_call = used->get_option("--dosage-call");
    const CLI::Option* mpheno = used == load_model ? nullptr : used->get_option("--mpheno");
    const CLI::Option* covar_maxlevel = used == load_model ? nullptr : used->get_option("--covar-maxlevel");
    const CLI::Option* envir = has_envir_options ? used->get_option("--envir") : nullptr;
    const CLI::Option* grid_size = has_envir_options ? used->get_option("--grid-size") : nullptr;
    const CLI::Option* optimal_rho = has_envir_options ? used->get_option("--optimal-rho") : nullptr;
    const CLI::Option* no_sandwich =
        (has_envir_options || used == load_model) ? used->get_option("--no-sandwich") : nullptr;
    const CLI::Option* ge = used == mlm || used == exact ? used->get_option("--ge") : nullptr;
    const CLI::Option* cv_threshold = used == binary ? used->get_option("--cv-threshold") : nullptr;
    const CLI::Option* tao_start = used == binary ? used->get_option("--tao-start") : nullptr;
    const CLI::Option* h2_limit = used == mlm || used == exact ? used->get_option("--h2-limit") : nullptr;

    std::string error;
    // The BGEN sources need the sample file; the sample file alone cannot
    // take effect and is rejected beside the non-BGEN sources.
    const bool bgen_input = !command.genotype_.bgen_file_.empty() || !command.genotype_.mbgen_file_.empty();
    if (sample->count() > 0 && !bgen_input) {
        error = "--sample requires a BGEN input: pass --bgen <file> or --mbgen <list>";
    }
    if (error.empty() && bgen_input && sample->count() == 0) {
        error = "--bgen and --mbgen require the --sample option";
    }
    // The BGEN dosage compatibility options only take effect on a BGEN
    // input; beside the other sources they would do nothing and are
    // rejected.
    if (error.empty() && hard_call->count() > 0 && !bgen_input) {
        error = "--hard-call-thresh requires a BGEN input: pass --bgen <file> or --mbgen <list>";
    }
    if (error.empty() && dosage_call->count() > 0 && !bgen_input) {
        error = "--dosage-call requires a BGEN input: pass --bgen <file> or --mbgen <list>";
    }
    // The legacy loader behavior: an explicitly supplied
    // --maf 0 or --geno 0 injects --nofilter in the legacy path, and FastFAM
    // then writes NA rows instead of dropping the markers. Record the
    // injection without confusing it with the unset defaults.
    if (error.empty()) {
        if (maf->count() > 0 && command.input_.maf_ == 0.0) {
            command.genotype_.implicit_no_filter_ = true;
        }
        if (geno->count() > 0 && command.genotype_.geno_ == 0.0) {
            command.genotype_.implicit_no_filter_ = true;
        }
    }
    // The finiteness and value rules of every explicitly given real; the
    // Range validators cannot see through NaN.
    if (error.empty()) {
        error = non_finite_error(maf, "--maf must be a finite value in [0, 0.5]", command.input_.maf_);
    }
    if (error.empty() && max_maf->count() > 0) {
        if (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ < 0.0 ||
            command.input_.max_maf_ > 0.5) {
            error = "--max-maf must be a finite value in [0, 0.5]";
        } else if (command.input_.maf_ > command.input_.max_maf_) {
            error = "--max-maf must not be smaller than --maf";
        }
    }
    if (error.empty()) {
        error = non_finite_error(geno, "--geno must be a finite value in [0, 1]", command.genotype_.geno_);
    }
    if (error.empty()) {
        error = non_finite_error(info, "--info must be a finite value in [0, 1]", command.genotype_.info_);
    }
    if (error.empty()) {
        error = non_finite_error(dc, "--dc must be a finite value in [-1, 1]", command.genotype_.dc_);
    }
    if (error.empty()) {
        error = non_finite_error(hard_call, "--hard-call-thresh must be a finite value in [0, 1]",
                                 command.genotype_.hard_call_thresh_);
    }
    if (error.empty() && h2_limit != nullptr) {
        error = non_finite_error(h2_limit, "--h2-limit must be a finite value", command.modifiers_.h2_limit_);
    }
    if (error.empty() && ge != nullptr) {
        error = non_finite_list_error("--ge", command.modifiers_.ge_);
    }
    if (error.empty() && cv_threshold != nullptr &&
        (!std::isfinite(command.modifiers_.cv_threshold_) || command.modifiers_.cv_threshold_ <= 0.0)) {
        error = "--cv-threshold must be a finite value > 0";
    }
    if (error.empty() && tao_start != nullptr &&
        (!std::isfinite(command.modifiers_.tao_start_) || command.modifiers_.tao_start_ < 0.0)) {
        error = "--tao-start must be a finite value >= 0";
    }
    if (error.empty() && mpheno != nullptr && mpheno->count() > 0 && command.pheno_.selected_trait_ < 1) {
        error = "--mpheno must be an integer >= 1";
    }
    if (error.empty() && covar_maxlevel != nullptr && covar_maxlevel->count() > 0 &&
        command.covar_.covar_maxlevel_ < 1) {
        error = "--covar-maxlevel must be an integer >= 1";
    }
    if (error.empty() && grid_size != nullptr && grid_size->count() > 0 &&
        command.modifiers_.grid_size_ < 2) {
        error = "--grid-size must be an integer >= 2";
    }
    // The fastGWA-GE controls cannot take effect without the environment
    // file; on load-model the model embeds the environment.
    if (error.empty() && envir != nullptr) {
        if (grid_size->count() > 0 && envir->count() == 0) {
            error = "--grid-size requires the --envir option";
        } else if (optimal_rho->count() > 0 && envir->count() == 0) {
            error = "--optimal-rho requires the --envir option";
        } else if (no_sandwich->count() > 0 && envir->count() == 0) {
            error = "--no-sandwich requires the --envir option";
        }
    }
    // The burden pair: --burden needs the gene set list, mirroring the
    // FastFAM registration rule; --set-list without --burden stays allowed
    // and is consumed by the region-test machinery only with --burden.
    if (error.empty() && used == load_model) {
        if (command.burden_test_ && command.set_list_file_.empty()) {
            error = "set based test requires to load the set list by the --set-list flag.";
        }
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    if (used == mlm) {
        command.action_ = FastGwaAction::Mlm;
    } else if (used == exact) {
        command.action_ = FastGwaAction::Exact;
    } else if (used == binary) {
        command.action_ = FastGwaAction::Binary;
    } else if (used == load_model) {
        command.action_ = FastGwaAction::LoadModel;
    } else {
        command.action_ = FastGwaAction::Lr;
    }
    result.should_run_ = true;
    return result;
}

} // namespace cli
