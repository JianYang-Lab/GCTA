#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyPopulationOption(LegacyPopulationOptions& options,
                                 LegacyGrmOptions& grm,
                                 LegacyGeneralOptions& general,
                                 const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Paa:
        options.paaFile = option.text();
        LOGGER << "--paa " << options.paaFile << std::endl;
        CommFunc::FileExist(options.paaFile);
        break;
    case LegacyOptionId::Ibc:
        grm.ibc = true;
        LOGGER << "--ibc" << std::endl;
        break;
    case LegacyOptionId::IbcAll:
        grm.ibc = grm.ibcAll = true;
        LOGGER << "--ibc-all" << std::endl;
        break;
    case LegacyOptionId::PcLoading:
        options.pclFlag = true;
        general.threadFlag = true;
        options.pcFile = option.text();
        LOGGER << "--pc-loading " << options.pcFile << std::endl;
        break;
    case LegacyOptionId::ProjectLoading:
        options.projectFlag = true;
        general.threadFlag = true;
        options.projectFile = option.text(0);
        options.projectN = static_cast<int>(option.integer(1));
        LOGGER << "--project-loading " << options.projectFile << " "
               << options.projectN << std::endl;
        if (options.projectN < 1 || options.projectN > 1e3) {
            LOGGER.e(0, "\n invalid number of PCs to output");
        }
        break;
    case LegacyOptionId::GwasAdjPc:
        options.gwasDataFlag = true;
        options.pcadjustListFile = option.text();
        LOGGER << "--gwas-adj-pc " << options.pcadjustListFile << std::endl;
        CommFunc::FileExist(options.pcadjustListFile);
        break;
    case LegacyOptionId::GwasAdjPcWind:
        options.pcAdjWindSize = static_cast<int>(option.integer());
        LOGGER << "--gwas-adj-pc-wind " << options.pcAdjWindSize << std::endl;
        break;
    case LegacyOptionId::Fst:
        options.fstFlag = true;
        LOGGER << "--fst " << std::endl;
        break;
    case LegacyOptionId::SubPopu:
        options.subpopuFile = option.text();
        LOGGER << "--sub-popu " << options.subpopuFile << std::endl;
        CommFunc::FileExist(options.subpopuFile);
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
