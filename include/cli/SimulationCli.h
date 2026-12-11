#pragma once

#include "cli/NextOptions.h"

#include <string>

namespace cli {

enum class SimulationAction {
    Qt,
    Cc,
};

struct SimulationCommand {
    SimulationAction action_ = SimulationAction::Qt;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;
    std::string causal_file_;
    int case_count_ = 0;
    int control_count_ = 0;
    int replicates_ = 1;
    double heritability_ = 0.1;
    double prevalence_ = 0.1;
    double seed_ = 0.0;
    bool seed_set_ = false;
    bool output_causal_ = false;
    bool em_bayes_b_ = false;
    int effect_model_ = 0;
};

struct SimulationParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    SimulationCommand command_;
    std::string help_text_;
    std::string error_message_;
};

SimulationParseResult parse_simulation_command(int argc, char* argv[]);

int run_next_simu(int argc, char* argv[]);

} // namespace cli
