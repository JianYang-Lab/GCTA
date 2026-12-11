#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

enum class PopulationAction {
    Paa,
    Ibc,
    Fst,
    PcLoad,
    PcProject,
    GwasAdjustPc,
};

struct PopulationCommand {
    PopulationAction action_ = PopulationAction::Paa;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;
    std::string ancestral_allele_file_;
    bool include_all_ = false;
    std::string subpopulation_file_;
    std::string pc_file_;
    std::string project_file_;
    int project_n_ = 0;
    std::string list_file_;
    int window_kb_ = 10000;
};

struct PopulationParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    PopulationCommand command_;
    std::string help_text_;
    std::string error_message_;
};

PopulationParseResult parse_population_command(int argc, char* argv[]);

int run_next_population(int argc, char* argv[]);

} // namespace cli
