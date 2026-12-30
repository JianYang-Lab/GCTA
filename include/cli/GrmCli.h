#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

#include <string>

namespace cli {

enum class GrmAction {
    Build,
    Convert,
    Write,
    Merge,
    Align,
    PruneBigK,
    Pca,
    Cutoff,
    Singleton,
    Unify,
    Subtract,
};

// Typed configuration of one `grm` run. The parser fills it directly;
// runners map its slices onto the existing construction, manipulation and v2
// GRM operations without a legacy argv detour.
struct GrmCommand {
    GrmAction action_ = GrmAction::Build;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;
    GrmInputOptions grm_;

    // GRM build slice, mirroring GRMConstructionWorkflow::Options.
    int algorithm_ = 0;              // 0 VanRaden, 1 Yang
    bool dominance_ = false;         // --dominance
    bool xchr_ = false;              // --xchr
    bool inbred_ = false;            // --inbred
    bool output_binary_ = true;      // --output-format binary|gz
    bool diagonal_f3_ = false;       // --f3-diagonal
    std::string subpopulation_file_; // --subpopulation-file; empty = whole sample
    double rm_high_ld_ = -1.0;       // --rm-high-ld; GenotypeData construction cutoff, -1 = unset
    std::string device_ = "cpu";     // --device cpu|cuda|metal (build); cpu|cuda (pca)
    int gpu_id_ = 0;                 // --gpu-id <index>

    // V2 construction and big-K capabilities. use_v2_module_ is set by
    // explicit partition/sparse modifiers, the raw full-sample marker or
    // BGEN/PGEN input; other typed commands keep their existing workflow dispatch.
    bool use_v2_module_ = false;
    int num_parts_ = 1;
    int part_ = 1;
    bool sparse_output_ = false;
    double sparse_cutoff_ = 0.05;
    double geno_rate_ = 1.0;
    // Genotype calling and QC of the raw --dosage-call/--hard-call-thresh/
    // --info/--dc flags; consumed by the v2 BGEN reader and the GRM dosage
    // compensation modes.
    bool dosage_call_ = false;      // --dosage-call
    double hard_call_thresh_ = 0.9; // --hard-call-thresh
    double info_score_ = 0.0;       // --info
    int dos_dc_ = -1;               // --dc (-1 equal variance, 0 none, 1 full)
    int xchr_dosage_compensation_ = -1;
    bool big_k_sparse_ = false;
    bool has_big_k_value_ = false;
    double big_k_value_ = 0.0;

    double big_k_threshold_ = -1.0;
    int pc_count_ = 20;
    bool cutoff_detail_ = false;
};

// Result of parsing one `grm` command line. should_run_ is false for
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
// parse_grm_command(argc - 1, argv + 1) for `gcta grm ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
GrmParseResult parse_grm_command(int argc, char* argv[]);

// Runs the typed `grm` family. argv[1] must be "grm"; help and usage errors
// return before the log file is created,
// runtime failures keep the legacy diagnostics and exit code 1.
int run_next_grm(int argc, char* argv[]);

} // namespace cli
