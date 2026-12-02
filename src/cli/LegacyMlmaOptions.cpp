#include "cli/LegacyOptionSpec.h"

#include "infra/Logger.h"

#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyMlmaOption(LegacyMlmaOptions &options,
                           LegacyRemlOptions &reml,
                           LegacyGeneralOptions &general,
                           const ParsedOption &option) {
    switch(static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Mlma:
        reml.remlFlag = false;
        options.mlmaFlag = true;
        general.threadFlag = true;
        LOGGER << "--mlma " << endl;
        break;
    case LegacyOptionId::MlmaSubtractGrm:
        options.subtractGrmFile = option.text();
        LOGGER << "--mlma-subtract-grm " << options.subtractGrmFile << endl;
        break;
    case LegacyOptionId::MlmaLoco:
        reml.remlFlag = false;
        options.mlmaLocoFlag = true;
        general.threadFlag = true;
        LOGGER << "--mlma-loco " << endl;
        break;
    case LegacyOptionId::MlmaNoAdjCovar:
        options.mlmaNoAdjCovar = true;
        LOGGER << "--mlma-no-adj-covar (use --mlma-no-preadj-covar instead)"
               << endl;
        break;
    case LegacyOptionId::MlmaNoPreadjCovar:
        options.mlmaNoAdjCovar = true;
        LOGGER << "--mlma-no-preadj-covar" << endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id "
                                    + std::to_string(option.id));
    }
}

}
