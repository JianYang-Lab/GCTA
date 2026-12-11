#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The four COJO actions of the new CLI. select covers the legacy
// --cojo-slct/--cojo-stepwise/--cojo-forward/--cojo-backward triggers, joint
// the --cojo-joint trigger, cond the --cojo-cond trigger and sblup the
// --cojo-sblup trigger.
enum class CojoAction {
    Select,
    Joint,
    Cond,
    Sblup,
};

// Typed configuration of one `cojo` action. The parser fills it directly;
// the runner maps it onto COJOWorkflow::Options without a legacy argv detour.
// Defaults match the scientific defaults of COJOWorkflow::Options; runtime_
// and input_ are the slices shared with the other typed families.
struct CojoCommand {
    CojoAction action_ = CojoAction::Select;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    RegionFilterOptions region_;
    std::string summary_file_;

    // COJO slice, mirroring COJOWorkflow::Options.
    int selection_algorithm_ = 0;                // 0 stepwise, 1 forward, 2 backward
    int top_snps_ = -1;                          // --top-snps; workflow forces p_cutoff_ = 0.5 when >= 0
    double p_cutoff_ = 5e-8;                     // --p-cutoff
    double collinearity_ = 0.9;                  // --collinearity
    int window_kb_ = 10000;                      // --window-kb; the runner multiplies by 1000
    double conditional_output_threshold_ = -1.0; // --conditional-output-p, -1 = no filter
    bool genomic_control_ = false;               // --genomic-control
    double genomic_control_value_ = -1.0;        // -1 = auto
    std::string given_snplist_file_;             // cond <snp-list> positional
    double sblup_lambda_ = -1.0;                 // sblup <lambda> positional

    // Summary-statistics quality control shared by every action: a SNP whose
    // allele frequency differs from the reference sample by this much or more
    // is dropped and listed in <out>.freq.badsnps.
    double frequency_threshold_ = FREQ_THRESH; // --diff-freq
};

// Result of parsing one `cojo` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct CojoParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    CojoCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `cojo <action> ...` (argv[0] is the command word, as in
// parse_cojo_command(argc - 1, argv + 1) for `gcta64 cojo ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
CojoParseResult parse_cojo_command(int argc, char* argv[]);

// Runs the typed `cojo` family. argv[1] must be "cojo"; Help and usage errors return before the
// log file is created; runtime failures keep the legacy diagnostics and exit
// code 1.
int run_next_cojo(int argc, char* argv[]);

} // namespace cli
