#pragma once

#include "analysis/mendelian_randomization/MROptions.h"

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The two MR commands of the new CLI. gsmr covers the legacy --gsmr-file
// trigger (GSMR and bi-GSMR over exposure/outcome summary pairs) and mtcojo
// the legacy --mtcojo-file trigger (multi-trait conditional analysis over a
// target/covariate trait list).
enum class MrAction {
    Gsmr,
    Mtcojo,
};

// Typed configuration of one `next gsmr` or `next mtcojo` run. The parser
// fills it directly: options_ is the analysis-layer MROptions of the GSMR and
// MTCOJO workflows (its defaults are the scientific defaults of
// consume_common_mr_options), so the runner calls run_gsmr_analysis or
// run_mtcojo_analysis with it without a legacy argv detour. runtime_ and
// input_ are the slices shared with the other `next` families; the PLINK
// input is the LD reference panel both analyses read through the shared v2
// loader. --bxy-file (legacy --mtcojo-bxy) is mtcojo-only; --direction,
// --sample-overlap and --effect-plot (legacy --gsmr-direction, --gsmr-so and
// --effect-plot) are gsmr-only, because the mtCOJO workflow never reads them.
struct MrCommand {
    MrAction action_ = MrAction::Gsmr;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    MROptions options_;
    bool maf_given_ = false;
    bool max_maf_given_ = false;
};

// Result of parsing one `next gsmr`/`next mtcojo` command line. should_run_
// is false for --help (exit_code_ = 0, help_text_ set) and usage errors
// (exit_code_ = 2, error_message_ set); both come back before the log file
// is created or any data is read.
struct MrParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    MrCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `gsmr <exposure-list> <outcome-list> ...` or
// `mtcojo <trait-list> ...` (argv[0] is the command word, as in
// parse_mr_command(argc - 2, argv + 2) for `gcta64 next gsmr ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
MrParseResult parse_mr_command(int argc, char* argv[]);

// Runs the migration-period `next gsmr`/`next mtcojo` family. argv[1] must be
// "next" and argv[2] "gsmr" or "mtcojo"; help and usage errors return before
// the log file is created, runtime failures keep the legacy diagnostics and
// exit code 1. Implemented beside the other next runners in LegacyOptions.cpp.
int run_next_mr(int argc, char* argv[]);

} // namespace cli
