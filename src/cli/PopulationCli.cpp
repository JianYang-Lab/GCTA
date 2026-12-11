#include "cli/PopulationCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <limits>
#include <string>

namespace cli {
namespace {

void add_shared_options(CLI::App& app, PopulationCommand& command, RegionFilterValues& region_values,
                        bool genotype_input = true) {
    add_out_option(app, command.runtime_);
    if (genotype_input) {
        add_genotype_input_options(app, command.input_);
        add_region_filter_options(app, command.region_, region_values);
    }
    add_threads_option(app, command.runtime_);
}

} // namespace

PopulationParseResult parse_population_command(int argc, char* argv[]) {
    PopulationParseResult result;
    PopulationCommand& command = result.command_;
    DosageOptionValues dosage_values;
    RegionFilterValues region_values;
    const std::string family = argc > 0 ? argv[0] : "";
    if (family != "paa" && family != "ibc" && family != "fst" && family != "pc" &&
        family != "gwas-adj-pc") {
        result.exit_code_ = 2;
        result.error_message_ = "expected paa, ibc, fst, pc or gwas-adj-pc";
        return result;
    }

    CLI::App app{"Population genetics and principal-component analysis", "gcta64 " + family};
    CLI::App* load = nullptr;
    CLI::App* project = nullptr;
    if (family == "paa") {
        command.action_ = PopulationAction::Paa;
        app.add_option("ancestral-file", command.ancestral_allele_file_, "File of ancestral alleles")
            ->required()
            ->check(CLI::ExistingFile);
        add_shared_options(app, command, region_values);
    } else if (family == "ibc") {
        command.action_ = PopulationAction::Ibc;
        add_shared_options(app, command, region_values);
        app.add_flag("--all", command.include_all_, "Report all three inbreeding-coefficient estimators");
    } else if (family == "fst") {
        command.action_ = PopulationAction::Fst;
        add_shared_options(app, command, region_values, false);
        // The raw --fst dispatch accepted the dosage sources through the
        // shared data slice; paa/ibc did not.
        add_dosage_input_options(app, command.input_, command.dosage_, dosage_values);
        add_region_filter_options(app, command.region_, region_values);
        app.add_option("--subpopulation-file,--sub-popu", command.subpopulation_file_,
                       "File of FID, IID and subpopulation labels")
            ->required()
            ->check(CLI::ExistingFile);
    } else if (family == "gwas-adj-pc") {
        command.action_ = PopulationAction::GwasAdjustPc;
        app.add_option("pc-file", command.pc_file_, "Prefix of .eigenval and .eigenvec files")->required();
        app.add_option("list-file", command.list_file_, "List of target and PC-loading summary files")
            ->required()
            ->check(CLI::ExistingFile);
        add_shared_options(app, command, region_values);
        app.add_option("--window-kb", command.window_kb_, "Window size in Kb")
            ->check(CLI::Range(0, std::numeric_limits<int>::max()));
    } else {
        app.require_subcommand(1);
        load = app.add_subcommand("load", "Calculate SNP loadings from principal components");
        load->add_option("pc-file", command.pc_file_, "Prefix of .eigenval and .eigenvec files")->required();
        add_shared_options(*load, command, region_values);

        project = app.add_subcommand("project", "Project samples using a PC-loading file");
        project->add_option("project-file", command.project_file_, "Prefix of the .pcl loading file")->required();
        project->add_option("pc-count", command.project_n_, "Number of principal components to output")
            ->required()
            ->check(CLI::Range(1, 1000));
        add_shared_options(*project, command, region_values);
    }

    if (!parse_app_with_help(app, argc, argv, {load, project}, result.exit_code_,
                             result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = &app;
    if (family == "pc") {
        if (!find_parsed_subcommand(
                {load, project},
                "pc requires exactly one action: load <pc-file> or project <project-file> <pc-count>",
                used, result.error_message_)) {
            result.exit_code_ = 2;
            return result;
        }
        command.action_ = used == load ? PopulationAction::PcLoad : PopulationAction::PcProject;
    }

    resolve_dosage_input(dosage_values, command.dosage_);
    std::string error = resolve_region_filters(*used, region_values, command.region_);
    if (error.empty() && !command.dosage_.dose_file_.empty()) {
        // The dosage reader applies the single-SNP pair only; the region
        // windows belong to the PLINK marker table.
        for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                        "--extract-region-bp", "--exclude-region-bp"}) {
            if (given_count(*used, flag) > 0) {
                error = flag + " is not valid with dosage input";
                break;
            }
        }
    }
    // Shared dosage rules: the quality options require a dosage source, and
    // --chr/--autosome are inactive for one (like ld prune and blup-snp).
    if (error.empty()) error = validate_dosage_filters(*used, dosage_values);
    if (error.empty()) error = validate_maf_options(*used, command.input_);
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli
