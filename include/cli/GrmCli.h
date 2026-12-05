#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The GRM build action of the new CLI. It covers the legacy --make-grm
// construction triggers only; the GRM input and manipulation roles of the
// same legacy flag family (--grm/--mgrm reading, --make-grm-part, ...) stay
// legacy-only and are not part of this action.
enum class GrmAction {
    Build,
};

// Typed configuration of one `next grm build` run. The parser fills it
// directly; the runner maps it onto GRMConstructionWorkflow::Options without
// a legacy argv detour. Defaults match the scientific defaults of
// GRMConstructionWorkflow::Options; runtime_ and input_ are the slices shared
// with the other `next` families.
struct GrmCommand {
    GrmAction action_ = GrmAction::Build;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;

    // GRM build slice, mirroring GRMConstructionWorkflow::Options.
    int algorithm_ = 0;              // 0 VanRaden, 1 Yang
    bool dominance_ = false;         // --dominance
    bool xchr_ = false;              // --xchr
    bool inbred_ = false;            // --inbred
    bool output_binary_ = true;      // --output-format binary|gz
    bool diagonal_f3_ = false;       // --f3-diagonal
    std::string subpopulation_file_; // --subpopulation-file; empty = whole sample
    double rm_high_ld_ = -1.0;       // --rm-high-ld; GenotypeData construction cutoff, -1 = unset
};

// Result of parsing one `next grm` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct GrmParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    GrmCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `grm <action> ...` (argv[0] is the command word, as in
// parse_grm_command(argc - 2, argv + 2) for `gcta64 next grm ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
GrmParseResult parse_grm_command(int argc, char* argv[]);

// Runs the migration-period `next grm` family. argv[1] must be "next" and
// argv[2] "grm"; help and usage errors return before the log file is created,
// runtime failures keep the legacy diagnostics and exit code 1.
int run_next_grm(int argc, char* argv[]);

} // namespace cli
