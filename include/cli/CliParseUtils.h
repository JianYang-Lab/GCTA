#pragma once

#include "cli/NextOptions.h"

#include <cstddef>
#include <string>
#include <vector>

namespace CLI {
class App;
class Option;
} // namespace CLI

namespace cli {

// Parses one family command tree and turns the CLI11 help and parse-error
// exceptions into the shared typed parse-result contract: help exits 0 with
// the help of the action that asked for it, usage errors exit 2 before any
// log or data access. Registers --config on the family app; every subcommand
// falls through to it, so the option is accepted before or after the action
// and its keys without a section apply to that action. Returns true when
// parsing succeeded and the caller should run its post-validation; false when
// the help or the usage error was handled (exit_code, help_text and
// error_message are filled in).
bool parse_app_with_help(CLI::App& app, int argc, char* argv[],
                         const std::vector<CLI::App*>& subcommands, int& exit_code,
                         std::string& help_text, std::string& error_message);

// Finds the single parsed action of a command tree. require_subcommand already
// rejects zero and multiple actions at the CLI11 layer; this strict count is
// the typed-side backstop. Returns false and fills error_message with
// family_error when the count is not one.
bool find_parsed_subcommand(const std::vector<CLI::App*>& subcommands,
                            const std::string& family_error, CLI::App*& used,
                            std::string& error_message);

// Option count of a possibly unregistered option: actions that do not expose
// a spelling report 0 so one cross-option check list covers every action.
std::size_t given_count(const CLI::App& app, const std::string& name);

// Range validators cannot see through NaN, so every explicitly given real is
// re-checked for finiteness; the message names the range the CLI11 check
// already enforces for finite inputs. The option may be null when an action
// does not register the spelling.
std::string non_finite_error(const CLI::Option* option, const std::string& message, double value);

// Finiteness re-check of one explicitly given real list.
std::string non_finite_list_error(const std::string& flag, const std::vector<double>& values);

// Shared --maf/--max-maf rules: --maf is finite in [0, 0.5], --max-maf is
// finite in (0, 0.5], and an explicit maximum may not fall below --maf.
std::string validate_maf_options(const CLI::App& app, const GenotypeInputOptions& input);

// Genomic control takes exactly one value: the 'auto' spelling or a finite
// number in [1, 10]. The parser stores the raw spelling and resolves it after
// the parse so a bare flag stays a usage error like any other missing value.
void add_genomic_control_option(CLI::App& app, std::vector<std::string>& storage);
std::string parse_genomic_control_option(const std::vector<std::string>& storage, bool& enabled,
                                         double& value);

// The imputation r^2 options only act on a MACH/MACH-gz/BEAGLE dosage source;
// without one they are a usage error instead of a silent no-op.
std::string validate_dosage_quality_options(const CLI::App& app, const DosageOptionValues& values);

// The legacy dosage readers ignore the chromosome filters and cannot serve the
// dominance coding, and the imputation r^2 options have no PLINK role; those
// combinations are usage errors instead of the legacy silent no-ops.
std::string validate_dosage_filters(const CLI::App& app, const DosageOptionValues& values);

} // namespace cli
