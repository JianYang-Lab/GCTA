#pragma once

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

// Typed configuration of one `next cojo` action. The parser fills it directly;
// the runner maps it onto COJOWorkflow::Options without a legacy argv detour.
// Defaults match the scientific defaults of COJOWorkflow::Options.
struct CojoCommand {
    CojoAction action_ = CojoAction::Select;
    std::string out_;
    std::string summary_file_;

    // Shared data-layer slice, mirroring LegacyDataOptions.
    std::string bfile_;
    std::string mbfile_;
    std::string keep_file_;
    std::string remove_file_;
    std::string extract_file_;
    std::string exclude_file_;
    int chr_ = 0; // 0 = unset
    bool autosome_ = false;
    double maf_ = 0.0;
    double max_maf_ = 0.0;
    std::string update_ref_allele_file_;
    std::string update_freq_file_;
    int threads_ = 0; // 0 = default: OMP_NUM_THREADS, otherwise 1

    // COJO slice, mirroring COJOWorkflow::Options.
    int selection_algorithm_ = 0;   // 0 stepwise, 1 forward, 2 backward
    int top_snps_ = -1;             // --top-snps; workflow forces p_cutoff_ = 0.5 when >= 0
    double p_cutoff_ = 5e-8;        // --p-cutoff
    double collinearity_ = 0.9;     // --collinearity
    int window_kb_ = 10000;         // --window-kb; the runner multiplies by 1000
    double conditional_output_threshold_ = -1.0; // --conditional-output-p, -1 = no filter
    bool genomic_control_ = false;  // --genomic-control
    double genomic_control_value_ = -1.0; // -1 = auto
    std::string given_snplist_file_; // cond <snp-list> positional
    double sblup_lambda_ = -1.0;     // sblup <lambda> positional
};

// Result of parsing one `next cojo` command line. should_run_ is false for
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
// parse_cojo_command(argc - 2, argv + 2) for `gcta64 next cojo ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
CojoParseResult parse_cojo_command(int argc, char* argv[]);

// Entry point of the migration-period `next` family. argv[1] must be "next";
// only the cojo family is implemented. Help and usage errors return before the
// log file is created; runtime failures keep the legacy diagnostics and exit
// code 1.
int run_next_cojo(int argc, char* argv[]);

} // namespace cli
