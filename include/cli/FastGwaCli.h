#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

#include <cstdint>
#include <string>
#include <vector>

namespace cli {

// The five actions of the new CLI. Lr covers the legacy --fastGWA-lr trigger,
// Mlm the --fastGWA-mlm GRAMMAR-Gamma approximation (not the obsolete
// --fastGWA/--fastGWA-gram flags), Exact the --fastGWA-mlm-exact test,
// Binary the --fastGWA-mlm-binary GLMM of binary traits, and LoadModel the
// --load-model second step that runs the association loop on a saved model.
// The load-model action has no phenotype or analysis-mode options because the
// saved model embeds them.
enum class FastGwaAction {
    Lr,
    Mlm,
    Exact,
    Binary,
    LoadModel,
};

// The V inversion methods of the sparse-GRM fit. Every legacy method spelling
// stays accepted, so a combination whose runtime inversion fails (the exact
// unknown-method failures) remains reachable; the default mirrors FastFAM.
enum class FastGwaInverseMethod {
    Ldlt, // default
    Llt,
    Cg,
    Pardiso,
    Tcg,
    Lscg,
    InvT1,
};

// The variance-component estimators of the grid search (legacy --est-vg).
enum class FastGwaVgEstimator {
    Reml, // default
    He,
    Mcreml,
};

// Genotype sources and dosage-awareness filters of the family. The shared
// GenotypeInputOptions carries the PLINK binary pair and the keep/remove/
// marker filters; this struct adds the remaining source spellings the legacy
// fastGWA runs accept (--bgen/--mbgen with their required --sample, the
// --pfile/--bpfile fileset prefixes and the --mpfile/--mbpfile lists) plus
// the BGEN input filters. --hard-call-thresh and --dosage-call are retained
// as compatibility inputs only: the association loop always decodes BGEN
// dosages, so neither option changes its genotype matrix. They are accepted
// beside BGEN inputs only. The legacy --filter-sex spelling stays
// unregistered: the legacy option spec never declares it for raw fastGWA
// runs (it is only injected internally for the freqx/sum-geno-x flows), so
// accepting it would break the old/new differential contract.
struct FastGwaGenotypeOptions {
    std::string bgen_file_;   // --bgen, a real file
    std::string mbgen_file_;  // --mbgen, a list file
    std::string pfile_;       // --pfile, a fileset prefix
    std::string bpfile_;      // --bpfile, a fileset prefix
    std::string mpfile_;      // --mpfile, a list file
    std::string mbpfile_;     // --mbpfile, a list file
    std::string sample_file_; // --sample, required with --bgen/--mbgen

    // The BGEN input filters with the Geno defaults: missingness 1, info
    // score 0, dosage compensation -1, hard-call threshold 0.9.
    double geno_ = 1.0;
    double info_ = 0.0;
    double dc_ = -1.0;
    double hard_call_thresh_ = 0.9;
    bool dosage_call_ = false;

    // Explicit --nofilter. implicit_no_filter_ records the legacy
    // Legacy loader behavior: an explicitly supplied --maf 0 or
    // --geno 0 injects --nofilter in the legacy path, and FastFAM then
    // writes NA rows instead of dropping the markers. The runner ORs
    // no_filter_ and implicit_no_filter_ into the FastFAM no-filter state;
    // the zeros the unset defaults produce never set it.
    bool no_filter_ = false;
    bool implicit_no_filter_ = false;
};

// Covariate slice beyond the shared PhenoCovarOptions (--pheno/--mpheno/
// --qcovar/--covar): the --rcovar fit covariates, the fastGWA-GE environment
// file, the discrete-covariate level cap and the covariate test list. The
// grid/optimal-rho/sandwich controls of the environment analysis live in the
// modifier slice because they switch the estimator, not the design matrix.
struct FastGwaCovariateOptions {
    std::string rcovar_file_;
    std::string envir_file_;
    int covar_maxlevel_ = 33;
    std::string test_covar_file_;
};

// Modifier slice of the family; the defaults mirror FastFAM exactly
// (inverse ldlt, REML variance estimation, h2-limit 1.6, seed 0, rel-only
// off, cv-threshold 0.1, tao-start 0, grid-size 11). The parser leaves the
// fields of the options an action does not offer at these defaults, and the
// runner reads only the fields the selected action carries.
struct FastGwaModifierOptions {
    // Workflow switches and output triggers.
    bool model_only_ = false;    // every fitting action; stop after the model fit
    bool save_residual_ = false; // mlm only; new spelling of --save-fastGWA-mlm-residual; the
                                 // artifacts keep the legacy doubled suffix
                                 // (<out>.fastGWA.fastGWA.residual/.gamma)
    bool save_inv_ = false;      // exact only
    std::string load_inv_file_;  // mlm/exact; prefix of the saved V inverse
    bool save_bin_ = false;
    bool save_pheno_ = false;  // every fitting action
    bool joint_covar_ = false; // every fitting action
    bool force_gwa_ = false;   // mlm/exact; run the step when the Vg estimate is negative

    // The sparse GRM prefix; required on mlm/exact/binary, rejected on lr
    // (the linear regression runs without the sparse relatedness).
    std::string grm_sparse_file_;

    // REML fit and variance-component controls.
    uint32_t seed_ = 0;
    bool c_inf_ = false;                                        // mlm/binary; write the GRAMMAR-Gamma tuning table
    bool c_inf_no_filter_ = false;                              // mlm/binary; relax the tuning filters
    bool reml_detail_ = false;                                  // mlm/exact/binary; per-iteration log
    double h2_limit_ = 1.6;                                     // mlm/exact; upper limit of the explained proportion
    FastGwaVgEstimator est_vg_ = FastGwaVgEstimator::Reml;      // mlm/exact
    std::vector<double> ge_;                                    // mlm/exact; the two --ge proportions, empty when not given
    bool rel_only_ = false;                                     // mlm/exact; related pairs only in the grid search
    FastGwaInverseMethod inverse_ = FastGwaInverseMethod::Ldlt; // exact only

    // fastGWA-GE controls; on lr/mlm all three require --envir.
    // Load-model offers --no-sandwich alone: the loaded GxE model embeds the
    // environment and the spelling selects the association estimator.
    int grid_size_ = 11;
    bool optimal_rho_ = false;
    bool no_sandwich_ = false;

    // fastGWA binary-model controls.
    double cv_threshold_ = 0.1;
    double tao_start_ = 0.0;
};

// Typed configuration of one `fastgwa <action>` run. The parser fills it
// directly; the runner maps it onto the FastFAM workflow without a legacy
// argv detour. Every action accepts exactly one genotype source composed of
// the shared PLINK spellings and this family's own ones; a BGEN source needs
// --sample and --sample is rejected beside the non-BGEN sources. The MAF
// pair defaults live in the typed config like the other FastFAM defaults:
// the shared struct keeps min 0 and the parser sets max 0.5 before the
// registration binds it. The load-model action embeds the phenotype, the
// covariates, the sparse GRM, the analysis mode, the model-only switch and
// the variance/inverse controls in the saved model, so the parser does not
// register them there and those spellings are usage errors.
struct FastGwaCommand {
    FastGwaAction action_ = FastGwaAction::Lr; // set by the parser on success
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    FastGwaGenotypeOptions genotype_;
    PhenoCovarOptions pheno_;
    FastGwaCovariateOptions covar_;
    FastGwaModifierOptions modifiers_;

    // The load-model slice: the saved-model prefix and the burden second
    // step. The GLMM (.mdl.bin2) flavor serves the burden test; the linear
    // .mdl.bin flavor does not and FastFAM reports that explicitly.
    std::string model_prefix_;
    bool burden_test_ = false;  // --burden ("regiontest")
    std::string set_list_file_; // --set-list ("geneset")
};

// Result of parsing one `fastgwa` command line. should_run_ is false
// for --help (exit_code_ = 0, help_text_ set) and usage errors
// (exit_code_ = 2, error_message_ set); both come back before the log file
// is created or any data is read.
struct FastGwaParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    FastGwaCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `fastgwa <action> ...` (argv[0] is the command word, as in
// parse_fastgwa_command(argc - 1, argv + 1) for `gcta64 fastgwa ...`).
// Pure parsing: it never touches the logger, the thread state or the data
// files.
FastGwaParseResult parse_fastgwa_command(int argc, char* argv[]);

// Runs the typed `fastgwa` family. argv[1] must be "fastgwa"; help and usage
// errors return before the log file is
// created, runtime failures keep the legacy diagnostics and exit code 1.
int run_next_fastgwa(int argc, char* argv[]);

} // namespace cli
