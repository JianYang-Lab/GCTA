#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

#include <vector>

namespace cli {

// The REML actions of the new CLI. They cover the legacy --reml and
// --reml-bivar triggers; the HE regressions (--HEreg*) and the MLMA triggers
// stay legacy-only and are not part of this action.
enum class RemlAction {
    Univariate,
    Bivariate,
};

// Typed configuration of one `next reml univariate` or `next reml bivariate`
// run. The parser fills it directly; the runner maps it onto the matching
// workflow options without a legacy argv detour. Defaults match the
// scientific defaults of the workflows; runtime_ and the slices are shared
// with the other `next` families. The environment/weight inputs are
// univariate capabilities, so they live here instead of a reusable slice;
// the prevalence name is shared but the actions expose different semantics
// (one value in (0, 1) univariate, one or two values in [0, 1] bivariate).
struct RemlCommand {
    RemlAction action_ = RemlAction::Univariate;
    RuntimeOptions runtime_;
    GrmInputOptions grm_;
    PhenoCovarOptions pheno_;
    RemlSolverOptions solver_;

    // Univariate slice: the GxE environmental factors and the residual
    // diagonal weights.
    std::string quantitative_environment_file_; // --gxqe
    std::string environment_file_;              // --gxe
    std::string weight_file_;                   // --res-diag

    // Prevalence slice: the univariate value in (0, 1), or under the
    // Bivariate action the first of the one or two values in [0, 1].
    double prevalence_ = -2.0; // -2 = unset

    // Bivariate slice: the second positional trait, the second prevalence,
    // the residual-covariance switch and the fixed genetic correlations.
    int second_trait_ = 2;
    double second_prevalence_ = -2.0; // -2 = unset
    bool ignore_residual_covariance_ = false;
    std::vector<double> fixed_correlation_values_;
    bool no_correlation_constraint_ = false;
};

// Result of parsing one `next reml` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct RemlParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    RemlCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `reml <action> ...` (argv[0] is the command word, as in
// parse_reml_command(argc - 2, argv + 2) for `gcta64 next reml ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
RemlParseResult parse_reml_command(int argc, char* argv[]);

// Runs the migration-period `next reml` family. argv[1] must be "next" and
// argv[2] "reml"; help and usage errors return before the log file is
// created, runtime failures keep the legacy diagnostics and exit code 1.
int run_next_reml(int argc, char* argv[]);

} // namespace cli
