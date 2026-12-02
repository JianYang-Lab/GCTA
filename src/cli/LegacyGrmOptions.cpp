#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyGrmOption(LegacyGrmOptions& options,
                          LegacyGeneralOptions& general,
                          const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Mgrm:
    case LegacyOptionId::MgrmBin:
        options.mGrmFlag = true;
        options.grmFile = option.text();
        LOGGER << option.flag << " " << options.grmFile << std::endl;
        break;
    case LegacyOptionId::MgrmGz:
        options.mGrmFlag = true;
        options.mGrmBinFlag = false;
        options.grmBinFlag = false;
        options.grmFile = option.text();
        LOGGER << "--mgrm-gz " << options.grmFile << std::endl;
        break;
    case LegacyOptionId::Grm:
    case LegacyOptionId::GrmBin:
        options.grmFlag = true;
        options.grmFile = option.text();
        LOGGER << option.flag << " " << options.grmFile << std::endl;
        break;
    case LegacyOptionId::GrmGz:
        options.grmFlag = true;
        options.mGrmBinFlag = false;
        options.grmBinFlag = false;
        options.grmFile = option.text();
        LOGGER << "--grm-gz " << options.grmFile << std::endl;
        break;
    case LegacyOptionId::RmHighLd:
        options.rmHighLdCutoff = option.real();
        LOGGER << "--rm-high-ld " << options.rmHighLdCutoff << std::endl;
        if (options.rmHighLdCutoff <= 0 || options.rmHighLdCutoff >= 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --rm-high-ld should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::MakeGrm:
    case LegacyOptionId::MakeGrmV1:
    case LegacyOptionId::MakeGrmBin:
        options.makeGrmFlag = true;
        general.threadFlag = true;
        LOGGER << option.flag << std::endl;
        break;
    case LegacyOptionId::MakeGrmGz:
        options.makeGrmFlag = true;
        options.grmOutBinFlag = false;
        general.threadFlag = true;
        LOGGER << "--make-grm-gz" << std::endl;
        break;
    case LegacyOptionId::MakeGrmAlg:
        options.makeGrmFlag = true;
        options.makeGrmMtd = static_cast<int>(option.integer());
        general.threadFlag = true;
        LOGGER << "--make-grm-alg " << options.makeGrmMtd << std::endl;
        if (options.makeGrmMtd < 0 || options.makeGrmMtd > 1) {
            LOGGER.e(0, "\n --make-grm-alg should be 0 or 1.\n");
        }
        break;
    case LegacyOptionId::MakeGrmF3:
        options.makeGrmFlag = true;
        options.makeGrmF3Flag = true;
        options.grmOutBinFlag = true;
        general.threadFlag = true;
        LOGGER << "--make-grm-f3" << std::endl;
        break;
    case LegacyOptionId::MakeGrmDV1:
    case LegacyOptionId::MakeGrmDBin:
        options.makeGrmFlag = true;
        options.dominanceFlag = true;
        general.threadFlag = true;
        LOGGER << option.flag << std::endl;
        break;
    case LegacyOptionId::MakeGrmDGz:
        options.makeGrmFlag = true;
        options.dominanceFlag = true;
        options.grmOutBinFlag = false;
        general.threadFlag = true;
        LOGGER << "--make-grm-d-gz" << std::endl;
        break;
    case LegacyOptionId::Dominance:
        options.dominanceFlag = true;
        general.threadFlag = true;
        LOGGER << "--dominance" << std::endl;
        break;
    case LegacyOptionId::MakeGrmXchr:
    case LegacyOptionId::MakeGrmXchrBin:
        options.makeGrmFlag = true;
        options.makeGrmXcharFlag = true;
        general.threadFlag = true;
        LOGGER << option.flag << std::endl;
        break;
    case LegacyOptionId::MakeGrmXchrGz:
        options.makeGrmFlag = true;
        options.makeGrmXcharFlag = true;
        options.grmOutBinFlag = false;
        general.threadFlag = true;
        LOGGER << "--make-grm-xchr-gz" << std::endl;
        break;
    case LegacyOptionId::MakeGrmInbred:
    case LegacyOptionId::MakeGrmInbredBin:
        options.makeGrmFlag = true;
        options.makeGrmInbredFlag = true;
        general.threadFlag = true;
        LOGGER << option.flag << std::endl;
        break;
    case LegacyOptionId::MakeGrmInbredGz:
        options.makeGrmFlag = true;
        options.grmOutBinFlag = false;
        options.makeGrmInbredFlag = true;
        general.threadFlag = true;
        LOGGER << "--make-grm-inbred-gz" << std::endl;
        break;
    case LegacyOptionId::GrmAdj:
        options.grmAdjFac = option.real();
        LOGGER << "--grm-adj " << options.grmAdjFac << std::endl;
        if (options.grmAdjFac < 0 || options.grmAdjFac > 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --grm-adj should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::Dc:
        options.dosageCompen = static_cast<int>(option.integer());
        LOGGER << "--dc " << options.dosageCompen << std::endl;
        if (options.dosageCompen != 0 && options.dosageCompen != 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --dc should be 0 or 1.\n");
        }
        break;
    case LegacyOptionId::GrmCutoff:
    case LegacyOptionId::GrmCutoffV1:
        options.grmCutoff = option.real();
        if (options.grmCutoff >= -1 && options.grmCutoff <= 2) {
            LOGGER << "--grm-cutoff" << options.grmCutoff << std::endl;
        } else {
            options.grmCutoff = -2;
        }
        break;
    case LegacyOptionId::MakeBK:
        options.bKThreshold = option.real();
        if (options.bKThreshold < 0 || options.bKThreshold > 1) {
            LOGGER.e(0, "\n --make-bK threshold should be range from 0 to 1.\n");
        } else {
            LOGGER << "--make-bK " << options.bKThreshold << std::endl;
        }
        break;
    case LegacyOptionId::Pca:
        options.pcaFlag = true;
        general.threadFlag = true;
        if (option.values.empty()) {
            options.outPcNum = 20;
        } else {
            options.outPcNum = static_cast<int>(option.integer());
        }
        LOGGER << "--pca " << options.outPcNum << std::endl;
        if (options.outPcNum < 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --pca should be positive.\n");
        }
        break;
    case LegacyOptionId::GrmAlign:
        options.alignGrmFlag = true;
        general.threadFlag = true;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
