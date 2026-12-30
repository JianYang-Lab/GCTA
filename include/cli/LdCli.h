#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The seven LD actions of the new CLI. blocks covers the legacy --ld trigger,
// prune the --ld-pruning trigger, score the --ld-score trigger, score-multi
// the --ld-score-multi trigger, score-region the --ld-score-region trigger,
// max-rsq the --ld-max-rsq trigger and matrix the --ld-matrix trigger; the
// old trigger spellings themselves are not registered.
enum class LdAction {
    Blocks,
    Prune,
    Score,
    ScoreMulti,
    ScoreRegion,
    MaxRsq,
    Matrix,
};

// Resolved genotype input of one `ld` action, derived by the parser from
// the raw input slices so the runner can switch on a single typed value.
// ScoreFile is the score-region-only path that reads per-SNP LD scores and no
// genotypes at all.
enum class LdInputSource {
    Bfile,
    Mbfile,
    DosageMach,
    DosageMachGz,
    DosageBeagle,
    ScoreFile,
};

// Typed configuration of one `ld` action. The parser fills it directly;
// the six LDWorkflow actions map onto LDWorkflow::Options without a legacy
// argv detour, and matrix calls the parameterized v2 LD::process_main. Window
// and segment sizes stay in kb; the runner multiplies the workflow ones by
// 1000 and passes matrix_window_kb_ through unchanged. Defaults match the
// scientific defaults of LDWorkflow::Options; runtime_, input_ and dosage_
// are the slices shared with the other typed families.
struct LdCommand {
    LdAction action_ = LdAction::Blocks;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;
    LdInputSource input_source_ = LdInputSource::Bfile;

    // LD slice, mirroring LDWorkflow::Options.
    double window_kb_ = 10000.0; // --window-kb; the runner multiplies by 1000
    double alpha_ = 0.05;        // blocks --alpha (legacy --ld-sig)
    bool include_q_ = false;     // blocks --include-q (legacy --ld-i)
    double rsq_cutoff_ = 0.0;    // --rsq-cutoff
    bool dominance_ = false;     // --dominance
    bool adjust_ = false;        // --adjust (legacy --ld-score-adj)
    double prune_rsq_ = -1.0;    // prune <rsq> positional; -1 = unset
    int segment_kb_ = 200;       // score-region [size] positional
    std::string snplist_file_;   // blocks <snp-list> positional
    std::string set_list_file_;  // score-multi <set-list> positional
    std::string score_file_;     // score-region --score-file (legacy --ld-file)

    // Matrix slice, mirroring the v2 LD module. matrix_window_kb_ is the
    // integer kb value passed straight to LD::Options; 0 selects the full
    // chromosome window. r2_ preserves the v2 r^2 selector and r_ the default
    // r selector; the parser rejects them together.
    int matrix_window_kb_ = 1000; // matrix --window-kb
    bool r_ = false;              // matrix --r
    bool r2_ = false;             // matrix --r2; the v2 LD module never reads it back
    std::string device_ = "cpu";  // matrix/score/prune --device cpu|cuda|metal
    int gpu_id_ = 0;              // matrix/score/prune --gpu-id <index>

    // Whether the shared --maf / --max-maf filters were given. Matrix needs
    // maf_given_ because v2 Geno treats explicit --maf 0 differently from
    // omission. Six-action runners can ignore these fields.
    bool maf_given_ = false;
    bool max_maf_given_ = false;
};

// Result of parsing one `ld` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct LdParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    LdCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `ld <action> ...` (argv[0] is the command word, as in
// parse_ld_command(argc - 1, argv + 1) for `gcta ld ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
LdParseResult parse_ld_command(int argc, char* argv[]);

int run_next_ld(int argc, char* argv[]);

} // namespace cli
