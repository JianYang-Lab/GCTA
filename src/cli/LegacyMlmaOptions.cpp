#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyMlmaOption(LegacyMlmaOptions& options,
                           LegacyRemlOptions& reml,
                           LegacyGeneralOptions& general,
                           const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Mlma:
        reml.remlFlag = false;
        options.mlmaFlag = true;
        general.threadFlag = true;
        LOGGER << "--mlma " << std::endl;
        break;
    case LegacyOptionId::MlmaSubtractGrm:
        options.subtractGrmFile = option.text();
        LOGGER << "--mlma-subtract-grm " << options.subtractGrmFile << std::endl;
        break;
    case LegacyOptionId::MlmaLoco:
        reml.remlFlag = false;
        options.mlmaLocoFlag = true;
        general.threadFlag = true;
        LOGGER << "--mlma-loco " << std::endl;
        break;
    case LegacyOptionId::MlmaNoAdjCovar:
        options.mlmaNoAdjCovar = true;
        LOGGER << "--mlma-no-adj-covar (use --mlma-no-preadj-covar instead)"
               << std::endl;
        break;
    case LegacyOptionId::MlmaNoPreadjCovar:
        options.mlmaNoAdjCovar = true;
        LOGGER << "--mlma-no-preadj-covar" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
