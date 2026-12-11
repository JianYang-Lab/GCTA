// Parser for the typed `blup-snp` command. It builds a typed
// cli::BlupSnpCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/BlupSnpCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <string>

namespace cli {

BlupSnpParseResult parse_blup_snp_command(int argc, char* argv[]) {
    BlupSnpParseResult result;
    BlupSnpCommand& command = result.command_;

    CLI::App app{"Predict SNP effects from individual BLUP solutions", "gcta64 blup-snp"};
    app.add_option("indi-blup-file", command.indi_blup_file_, "File of individual BLUP solutions")
        ->required()
        ->check(CLI::ExistingFile);
    add_out_option(app, command.runtime_);
    DosageOptionValues values;
    RegionFilterValues region_values;
    add_dosage_input_options(app, command.input_, command.dosage_, values);
    add_region_filter_options(app, command.region_, region_values);
    add_autosome_num_option(app, command.input_);
    add_update_sex_option(app, command.input_);
    add_threads_option(app, command.runtime_);

    if (!parse_app_with_help(app, argc, argv, {}, result.exit_code_, result.help_text_,
                             result.error_message_)) {
        return result;
    }

    resolve_dosage_input(values, command.dosage_);
    std::string error = resolve_region_filters(app, region_values, command.region_);
    if (error.empty() && !command.dosage_.dose_file_.empty()) {
        // The dosage reader applies the single-SNP pair only; the region
        // windows belong to the PLINK marker table.
        for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                        "--extract-region-bp", "--exclude-region-bp"}) {
            if (given_count(app, flag) > 0) {
                error = flag + " is not valid with dosage input";
                break;
            }
        }
    }
    if (error.empty()) error = validate_maf_options(app, command.input_);
    if (error.empty()) {
        error = non_finite_error(app.get_option("--imput-rsq"),
                                 "--imput-rsq must be a finite value in [0, 1]",
                                 command.dosage_.imput_rsq_);
    }
    if (error.empty()) error = validate_dosage_filters(app, values);
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli
