#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The six BAT/ACAT actions of the new CLI. The three FastBat values cover the
// legacy --fastBAT trigger in its gene, set-list and genomic-segment modes,
// the two MBat values cover the --mBAT-combo trigger in its gene and set-list
// modes, and Acat covers the standalone --acat gene-based p-value aggregation.
enum class BatAction {
    FastBatGene,
    FastBatSet,
    FastBatSegment,
    MBatGene,
    MBatSet,
    Acat,
};

// Typed configuration of one `next fastbat|mbat|acat` action. The parser fills
// it directly; the runner maps it onto SBATWorkflow::Options,
// MBATWorkflow::Options or acat_func without a legacy argv detour. Defaults
// match the scientific defaults of the legacy raw flags; runtime_ and input_
// are the slices shared with the other `next` families. The ACAT slice takes
// no genotype input, no threads, and its --out is the exact output file name
// rather than a prefix.
struct BatCommand {
    BatAction action_ = BatAction::FastBatGene;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    std::string summary_file_;         // fastbat/mbat <ma> positional
    std::string gene_annotation_file_; // fastbat/mbat gene <gene-list> positional
    std::string snpset_file_;          // fastbat/mbat set <set-list> positional
    std::string gene_list_file_;       // acat --gene-list
    std::string snp_list_file_;        // acat --snp-list

    // BAT/ACAT slice, mirroring the legacy option defaults.
    int window_kb_ = 50;                  // fastbat gene/mbat gene --window-kb; runner × 1000
    int segment_size_kb_ = 100;           // fastbat segment [size]; runner × 1000
    int window_size_ = 0;                 // acat --wind (bp)
    int min_mac_ = 20;                    // acat --min-mac
    double ld_rsq_cutoff_ = 0.9;          // --ld-cutoff (r²); the runner takes the square root
    double svd_gamma_ = 0.9;              // mbat --svd-gamma
    double genomic_control_value_ = -1.0; // -1 = auto
    double max_maf_ = 0.01;               // acat --max-maf
    bool write_snpset_ = false;           // fastbat/mbat --write-snpset
    bool genomic_control_ = false;        // fastbat/mbat --genomic-control
    bool print_all_p_ = false;            // mbat --print-all-p
};

// Result of parsing one `next fastbat|mbat|acat` command line. should_run_ is
// false for --help (exit_code_ = 0, help_text_ set) and usage errors
// (exit_code_ = 2, error_message_ set); both come back before the log file is
// created or any data is read.
struct BatParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    BatCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `fastbat|mbat|acat <action> ...` (argv[0] is the command word, as in
// parse_bat_command(argc - 2, argv + 2) for `gcta64 next fastbat ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
BatParseResult parse_bat_command(int argc, char* argv[]);

// Entry point of the migration-period `next` BAT/ACAT family. argv[1] must be
// "next" and argv[2] the family word; it is implemented next to the other next
// runners in LegacyOptions.cpp. Help and usage errors return before the log
// file is created; runtime failures keep the legacy diagnostics and exit
// code 1.
int run_next_bat(int argc, char* argv[]);

} // namespace cli
