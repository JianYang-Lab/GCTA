#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyBatOption(LegacyBatOptions& options,
                          LegacyGeneralOptions& general,
                          const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::FastBatLdCutoff:
        options.sbatLdCutoff = std::sqrt(option.real());
        LOGGER << "--fastBAT-ld-cutoff "
               << options.sbatLdCutoff * options.sbatLdCutoff << std::endl;
        if (options.sbatLdCutoff <= 0.1) {
            LOGGER.e(0, "\n --fastBAT_ld_cutoff should be > 0.1\n");
        }
        break;
    case LegacyOptionId::FastBatWriteSnpset:
        options.sbatWriteSnpset = true;
        LOGGER << "--fastBAT-write-snpset" << std::endl;
        break;
    case LegacyOptionId::FastBat:
        options.sbatSAssocFile = option.text();
        LOGGER << "--fastBAT " << options.sbatSAssocFile << std::endl;
        CommFunc::FileExist(options.sbatSAssocFile);
        break;
    case LegacyOptionId::FastBatGeneList:
        options.sbatGAnnoFile = option.text();
        LOGGER << "--fastBAT-gene-list " << options.sbatGAnnoFile << std::endl;
        CommFunc::FileExist(options.sbatGAnnoFile);
        break;
    case LegacyOptionId::FastBatSetList:
        options.sbatSnpsetFile = option.text();
        LOGGER << "--fastBAT-set-list " << options.sbatSnpsetFile << std::endl;
        CommFunc::FileExist(options.sbatSnpsetFile);
        break;
    case LegacyOptionId::FastBatWind:
        options.sbatWind = static_cast<int>(option.integer());
        LOGGER << "--fastBAT-wind " << options.sbatWind << std::endl;
        if (options.sbatWind < 0 || options.sbatWind > 1000) {
            LOGGER.e(0,
                     "\n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n");
        }
        options.sbatWind *= 1000;
        break;
    case LegacyOptionId::FastBatSeg:
        options.sbatSegFlag = true;
        general.threadFlag = true;
        if (option.values.empty()) {
            options.sbatSegSize = 100;
        } else {
            options.sbatSegSize = static_cast<int>(option.integer());
        }
        LOGGER << "--fastBAT-seg " << options.sbatSegSize << std::endl;
        if (options.sbatSegSize < 10 || options.sbatSegSize > 10000) {
            LOGGER.e(0,
                     "\n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n");
        }
        options.sbatSegSize *= 1000;
        break;
    case LegacyOptionId::MBatSvdGamma:
        options.mbatSvdGamma = option.real();
        LOGGER << "--mBAT-svd-gamma " << options.mbatSvdGamma << std::endl;
        if (options.mbatSvdGamma <= 0.8) {
            LOGGER.e(0, "\n --mBAT-svd-gamma recommend to be 0.9\n");
        }
        break;
    case LegacyOptionId::MBatWriteSnpset:
        options.mbatWriteSnpset = true;
        LOGGER << "--mBAT-write-snpset" << std::endl;
        break;
    case LegacyOptionId::MBatPrintAllP:
        options.mbatPrintAllP = true;
        LOGGER << "--mBAT-print-all-p" << std::endl;
        break;
    case LegacyOptionId::MBatCombo:
        options.mbatSAssocFile = option.text();
        LOGGER << "--mBAT-combo " << options.mbatSAssocFile << std::endl;
        CommFunc::FileExist(options.mbatSAssocFile);
        break;
    case LegacyOptionId::MBatGeneList:
        options.mbatGAnnoFile = option.text();
        LOGGER << "--mBAT-gene-list " << options.mbatGAnnoFile << std::endl;
        CommFunc::FileExist(options.mbatGAnnoFile);
        break;
    case LegacyOptionId::MBatSetList:
        options.mbatSnpsetFile = option.text();
        LOGGER << "--mBAT-set-list " << options.mbatSnpsetFile << std::endl;
        CommFunc::FileExist(options.mbatSnpsetFile);
        break;
    case LegacyOptionId::MBatWind:
        options.mbatWind = static_cast<int>(option.integer());
        LOGGER << "--mBAT-wind " << options.mbatWind << std::endl;
        if (options.mbatWind < 0 || options.mbatWind > 1000) {
            LOGGER.e(0,
                     "\n invalid value for --mBAT-wind. Valid range: 0 ~ 1000\n");
        }
        options.mbatWind *= 1000;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
