#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

namespace cli {

// The HE regression actions of the new CLI. They cover the legacy --HEreg and
// --HEreg-bivar triggers; MLMA and the other REML-family triggers stay
// legacy-only and are not part of this action.
enum class HeAction {
    Univariate,
    Bivariate,
};

// Typed configuration of one `next he univariate` or `next he bivariate`
// run. The parser fills it directly; the runner maps it onto
// he_analysis::Options without a legacy argv detour. The HE regressions read
// binary GRM streams only, so the GRM input is exactly one of --grm or
// --mgrm without a format spelling, and the manipulation options
// (--grm-cutoff, --grm-adj, --dc, --update-sex), the covariate columns and
// the REML solver fields are not offered; the unused slice fields keep their
// unset sentinels. The univariate action analyses trait 1 unless --mpheno
// names another column, exactly like the legacy --HEreg; the bivariate trait
// pair is positional and rejects --mpheno.
struct HeCommand {
    HeAction action_ = HeAction::Univariate;
    RuntimeOptions runtime_;
    GrmInputOptions grm_;
    PhenoCovarOptions pheno_;

    // Bivariate slice: the second positional trait; the first one is the
    // selected_trait_ of the phenotype slice.
    int second_trait_ = 2;
};

// Result of parsing one `next he` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct HeParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    HeCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `he <action> ...` (argv[0] is the command word, as in
// parse_he_command(argc - 2, argv + 2) for `gcta64 next he ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
HeParseResult parse_he_command(int argc, char* argv[]);

// Runs the migration-period `next he` family. argv[1] must be "next" and
// argv[2] "he"; help and usage errors return before the log file is created,
// runtime failures keep the legacy diagnostics and exit code 1.
int run_next_he(int argc, char* argv[]);

} // namespace cli
