#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

namespace cli {

// The REML action of the new CLI. It covers the legacy --reml trigger only;
// the bivariate trigger (--reml-bivar), the HE regressions (--HEreg*) and the
// MLMA triggers stay legacy-only and are not part of this action.
enum class RemlAction {
    Univariate,
};

// Typed configuration of one `next reml univariate` run. The parser fills it
// directly; the runner maps it onto univariate_reml_workflow::Options without
// a legacy argv detour. Defaults match the scientific defaults of the
// workflow; runtime_ and the slices are shared with the other `next`
// families. The environment/weight inputs and the prevalence are univariate
// capabilities, so they live here instead of a reusable slice.
struct RemlCommand {
    RemlAction action_ = RemlAction::Univariate;
    RuntimeOptions runtime_;
    GrmInputOptions grm_;
    PhenoCovarOptions pheno_;
    RemlSolverOptions solver_;

    // Univariate slice: the GxE environmental factors, the residual
    // diagonal weights and the liability-scale prevalence.
    std::string quantitative_environment_file_; // --gxqe
    std::string environment_file_;              // --gxe
    std::string weight_file_;                   // --res-diag
    double prevalence_ = -2.0;                  // --prevalence; -2 = unset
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
