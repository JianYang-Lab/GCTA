#pragma once

#include "analysis/eqtl/ECOJO.h"
#include "analysis/eqtl/ERM.h"

#include "cli/NextOptions.h"

#include <string>

namespace cli {

// The ERM construction and the two eCOJO actions share one typed parse result,
// while their analysis configurations remain independent.
enum class EqtlAction {
    Erm,
    EcojoSelect,
    EcojoBlup,
};

struct EqtlCommand {
    EqtlAction action_ = EqtlAction::Erm;
    RuntimeOptions runtime_;
    ErmOptions erm_;
    EcojoOptions ecojo_;
};

// Help returns exit_code_ 0 and usage errors 2; neither should_run_ path
// reaches runtime setup or data loading.
struct EqtlParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    EqtlCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Pure CLI11 parsing: argv[0] is "erm" or "ecojo".
EqtlParseResult parse_eqtl_command(int argc, char* argv[]);

// Runtime wrapper implemented beside the other family runners in LegacyOptions.cpp.
int run_next_eqtl(int argc, char* argv[]);

} // namespace cli
