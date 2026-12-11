#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// Typed configuration of one `blup-snp` run. The parser fills it
// directly; the runner feeds the shared genotype loaders and calls
// SNPBLUPWorkflow without a legacy argv detour, selecting the HardCalls
// operation when dosage_.dose_file_ is empty and the Dosage operation
// otherwise. runtime_, input_ and dosage_ are the slices shared with the
// other typed families.
struct BlupSnpCommand {
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;

    // BLUP slice, mirroring the legacy --blup-snp value.
    std::string indi_blup_file_; // <indi-blup-file> positional
};

// Result of parsing one `blup-snp` command line. should_run_ is false
// for --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ =
// 2, error_message_ set); both come back before the log file is created or
// any data is read.
struct BlupSnpParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    BlupSnpCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `blup-snp <indi-blup-file> ...` (argv[0] is the command word, as in
// parse_blup_snp_command(argc - 1, argv + 1) for `gcta64 blup-snp ...`).
// Pure parsing: it never touches the logger, the thread state or the data
// files.
BlupSnpParseResult parse_blup_snp_command(int argc, char* argv[]);

int run_next_blup_snp(int argc, char* argv[]);

} // namespace cli
