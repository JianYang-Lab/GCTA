#pragma once

namespace cli {

// Phase 1 of the two-stage entry switch: true when argv[1] names one of the
// typed command families ("cojo", "grm", "reml", "he", "mlma", "data",
// "fastgwa", "ld", "blup-snp", "simu", "hapmap-distance", "gsmr", "mtcojo",
// "erm", "ecojo", "paa", "ibc", "fst", "pc", "gwas-adj-pc", "fastbat",
// "mbat", "acat"); main() routes such invocations to run_next. Raw flags and
// the unmigrated legacy subcommands keep the legacy path; the migration-period
// "next" prefix is no longer an alias.
bool is_typed_family_command(int argc, char* argv[]);

// True when the word is a legacy subcommand spelling that still routes through
// the legacy translation because its family has not migrated to the typed
// entry yet ("make-grm", "greml", "pca", "pc-loading", "project-loading").
bool is_unmigrated_legacy_command(const char* command);

// Concise top-level command list of the typed entry, printed by
// `gcta64 --help`/`-h` before any log file is opened.
void print_root_help();

// Entry point of the typed command families. argv[1] names the family; the
// family router reads its action and options from argv[2:] so raw legacy
// flags stay byte-identical and untouched. Help and usage errors return
// before the log file is created; runtime failures keep the legacy
// diagnostics and exit code 1.
int run_next(int argc, char* argv[]);

} // namespace cli
