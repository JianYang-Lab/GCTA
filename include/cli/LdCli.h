#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The six LD actions of the new CLI. blocks covers the legacy --ld trigger,
// prune the --ld-pruning trigger, score the --ld-score trigger, score-multi
// the --ld-score-multi trigger, score-region the --ld-score-region trigger and
// max-rsq the --ld-max-rsq trigger; the old trigger spellings themselves are
// not registered.
enum class LdAction {
    Blocks,
    Prune,
    Score,
    ScoreMulti,
    ScoreRegion,
    MaxRsq,
};

// Resolved genotype input of one `next ld` action, derived by the parser from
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

// Typed configuration of one `next ld` action. The parser fills it directly;
// the runner maps it onto LDWorkflow::Options without a legacy argv detour.
// Window and segment sizes stay in kb; the runner multiplies them by 1000.
// Defaults match the scientific defaults of LDWorkflow::Options; runtime_,
// input_ and dosage_ are the slices shared with the other `next` families.
struct LdCommand {
    LdAction action_ = LdAction::Blocks;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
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
};

// Result of parsing one `next ld` command line. should_run_ is false for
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
// parse_ld_command(argc - 2, argv + 2) for `gcta64 next ld ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
LdParseResult parse_ld_command(int argc, char* argv[]);

int run_next_ld(int argc, char* argv[]);

} // namespace cli
