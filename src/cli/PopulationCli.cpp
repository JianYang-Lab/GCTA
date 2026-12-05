#include "cli/PopulationCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>

namespace cli {
namespace {

void add_shared_options(CLI::App& app, PopulationCommand& command, bool genotype_input = true) {
    add_out_option(app, command.runtime_);
    if (genotype_input) {
        add_genotype_input_options(app, command.input_);
    }
    add_threads_option(app, command.runtime_);
}

std::string shared_float_error(CLI::App& used, const PopulationCommand& command) {
    if (used.get_option("--maf")->count() > 0 && !std::isfinite(command.input_.maf_)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (used.get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        return "--max-maf must be a finite value > 0";
    }
    return "";
}

} // namespace

PopulationParseResult parse_population_command(int argc, char* argv[]) {
    PopulationParseResult result;
    PopulationCommand& command = result.command_;
    DosageOptionValues dosage_values;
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
        add_shared_options(app, command);
    } else if (family == "ibc") {
        command.action_ = PopulationAction::Ibc;
        add_shared_options(app, command);
        app.add_flag("--all", command.include_all_, "Report all three inbreeding-coefficient estimators");
    } else if (family == "fst") {
        command.action_ = PopulationAction::Fst;
        add_shared_options(app, command, false);
        // The raw --fst dispatch accepted the dosage sources through the
        // shared data slice; paa/ibc did not.
        add_dosage_input_options(app, command.input_, command.dosage_, dosage_values);
        app.add_option("--sub-popu", command.subpopulation_file_, "File of FID, IID and subpopulation labels")
            ->required()
            ->check(CLI::ExistingFile);
    } else if (family == "gwas-adj-pc") {
        command.action_ = PopulationAction::GwasAdjustPc;
        app.add_option("pc-file", command.pc_file_, "Prefix of .eigenval and .eigenvec files")->required();
        app.add_option("list-file", command.list_file_, "List of target and PC-loading summary files")
            ->required()
            ->check(CLI::ExistingFile);
        add_shared_options(app, command);
        app.add_option("--window-kb", command.window_kb_, "Window size in Kb")
            ->check(CLI::Range(0, std::numeric_limits<int>::max()));
    } else {
        app.require_subcommand(1);
        load = app.add_subcommand("load", "Calculate SNP loadings from principal components");
        load->add_option("pc-file", command.pc_file_, "Prefix of .eigenval and .eigenvec files")->required();
        add_shared_options(*load, command);

        project = app.add_subcommand("project", "Project samples using a PC-loading file");
        project->add_option("project-file", command.project_file_, "Prefix of the .pcl loading file")->required();
        project->add_option("pc-count", command.project_n_, "Number of principal components to output")
            ->required()
            ->check(CLI::Range(1, 1000));
        add_shared_options(*project, command);
    }

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        const CLI::App* helped = &app;
        if (load != nullptr && load->get_option("--help")->count() > 0) helped = load;
        if (project != nullptr && project->get_option("--help")->count() > 0) helped = project;
        result.help_text_ = helped->help();
        return result;
    }

    CLI::App* used = &app;
    if (family == "pc") {
        if (load->parsed() == project->parsed()) {
            result.exit_code_ = 2;
            result.error_message_ = "pc requires exactly one action: load <pc-file> or project <project-file> <pc-count>";
            return result;
        }
        if (load->parsed()) {
            command.action_ = PopulationAction::PcLoad;
            used = load;
        } else {
            command.action_ = PopulationAction::PcProject;
            used = project;
        }
    }

    const std::string error = shared_float_error(*used, command);
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    resolve_dosage_input(dosage_values, command.dosage_);
    result.should_run_ = true;
    return result;
}

} // namespace cli
