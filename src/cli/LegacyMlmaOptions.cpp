#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_mlma_option(LegacyMlmaOptions& options,
                              LegacyRemlOptions& reml,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::Mlma:
        reml.reml_flag_ = false;
        options.mlma_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--mlma " << std::endl;
        break;
    case LegacyOptionId::MlmaSubtractGrm:
        options.subtract_grm_file_ = option.text();
        LOGGER << "--mlma-subtract-grm " << options.subtract_grm_file_ << std::endl;
        break;
    case LegacyOptionId::MlmaLoco:
        reml.reml_flag_ = false;
        options.mlma_loco_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--mlma-loco " << std::endl;
        break;
    case LegacyOptionId::MlmaNoAdjCovar:
        options.mlma_no_adj_covar_ = true;
        LOGGER << "--mlma-no-adj-covar (use --mlma-no-preadj-covar instead)"
               << std::endl;
        break;
    case LegacyOptionId::MlmaNoPreadjCovar:
        options.mlma_no_adj_covar_ = true;
        LOGGER << "--mlma-no-preadj-covar" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
