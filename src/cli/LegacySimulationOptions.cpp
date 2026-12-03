#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/random_normal.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

LegacySimulationOptions::LegacySimulationOptions()
    : simuSeed(-RandomNormal::randSeed()) {
}

void applyLegacySimulationOption(LegacySimulationOptions& options,
                                 const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::SimuQt:
        options.simuQtFlag = true;
        LOGGER << "--simu-qt" << std::endl;
        break;
    case LegacyOptionId::SimuCc:
        options.simuCc = true;
        options.simuCaseNum = static_cast<int>(option.integer(0));
        options.simuControlNum = static_cast<int>(option.integer(1));
        LOGGER << "--simu-cc " << options.simuCaseNum << " "
               << options.simuControlNum << std::endl;
        if (options.simuCaseNum < 10) {
            LOGGER.e(0,
                     "--simu-cc, Invalid number of cases. Minimum number 10.");
        }
        if (options.simuControlNum < 10) {
            LOGGER.e(0,
                     "--simu-cc, Invalid number of controls. Minimum number 10.");
        }
        break;
    case LegacyOptionId::SimuRep:
        options.simuRep = static_cast<int>(option.integer());
        LOGGER << "--simu-rep " << options.simuRep << std::endl;
        if (options.simuRep < 1 || options.simuRep > 10000) {
            LOGGER.e(0,
                     "--simu-rep should be within the range from 1 to 10000.");
        }
        break;
    case LegacyOptionId::SimuHsq:
        options.simuH2 = option.real();
        LOGGER << "--simu-hsq " << options.simuH2 << std::endl;
        if (options.simuH2 > 1.0 || options.simuH2 < 0.0) {
            LOGGER.e(0,
                     "--simu-h2 should be within the range from 0 to 1.");
        }
        break;
    case LegacyOptionId::SimuK:
        options.simuK = option.real();
        LOGGER << "--simu-k " << options.simuK << std::endl;
        if (options.simuK > 0.5 || options.simuK < 0.0001) {
            LOGGER.e(0,
                     "--simu-K should be within the range from 0.0001 to 0.5.");
        }
        break;
    case LegacyOptionId::SimuCausalLoci:
        options.simuCausal = option.text();
        LOGGER << "--simu-causal-loci " << options.simuCausal << std::endl;
        requireFileExists(options.simuCausal);
        break;
    case LegacyOptionId::SimuEmbayesb:
        options.simuEmbFlag = true;
        LOGGER << "--simu-embayesb" << std::endl;
        break;
    case LegacyOptionId::SimuOuputCausal:
        options.simuOutputCausal = true;
        LOGGER << "--simu-output-causal" << std::endl;
        break;
    case LegacyOptionId::SimuSeed:
        options.simuSeed = option.real();
        LOGGER << "--simu-seed " << options.simuSeed << std::endl;
        if (options.simuSeed <= 100) {
            LOGGER.e(0, "--simu-seed should be >100.");
        }
        break;
    case LegacyOptionId::SimuEffMod:
        options.simuEffMod = static_cast<int>(option.integer());
        LOGGER << "--simu-eff-mod " << options.simuEffMod << std::endl;
        if (options.simuEffMod != 0 && options.simuEffMod != 1) {
            LOGGER.e(0, "--simu-eff-mod should be 0 or 1.");
        }
        break;
    case LegacyOptionId::HapmapGenetDst:
        options.hapmapGenetDst = true;
        options.hapmapGenetDstFile = option.text();
        LOGGER << "--hapmap-genet-dst " << options.hapmapGenetDstFile << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
