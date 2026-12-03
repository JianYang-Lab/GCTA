#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyCojoOption(LegacyCojoOptions& options,
                           const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::CojoFile:
        options.massocFile = option.text();
        LOGGER << "--cojo-file " << options.massocFile << std::endl;
        requireFileExists(options.massocFile);
        break;
    case LegacyOptionId::CojoSlct:
    case LegacyOptionId::CojoStepwise:
        options.massocSlctFlag = true;
        options.massocMldSlctAlg = 0;
        LOGGER << option.flag << std::endl;
        break;
    case LegacyOptionId::CojoForward:
        options.massocSlctFlag = true;
        options.massocMldSlctAlg = 1;
        LOGGER << "--cojo-forward" << std::endl;
        break;
    case LegacyOptionId::CojoBackward:
        options.massocSlctFlag = true;
        options.massocMldSlctAlg = 2;
        LOGGER << "--cojo-backward" << std::endl;
        break;
    case LegacyOptionId::CojoTopSNPs:
        options.massocSlctFlag = true;
        options.massocTopSNPs = static_cast<int>(option.integer());
        LOGGER << "--cojo-top-SNPs " << options.massocTopSNPs << std::endl;
        if (options.massocTopSNPs < 1 || options.massocTopSNPs > 10000) {
            LOGGER.e(0,
                     "\n --cojo-top-SNPs should be within the range from 1 to 10000.\n");
        }
        break;
    case LegacyOptionId::CojoActualGeno:
        options.massocActualGenoFlag = false;
        LOGGER << "--cojo-actual-geno is deprecated currently." << std::endl;
        break;
    case LegacyOptionId::CojoP:
        options.massocP = option.real();
        LOGGER << "--cojo-p " << options.massocP << std::endl;
        if (options.massocP > 0.05 || options.massocP <= 0) {
            LOGGER.e(0,
                     "\n --cojo-p should be within the range from 0 to 0.05.\n");
        }
        break;
    case LegacyOptionId::RestrictOutputPC:
        options.massocOutPThresh = option.real();
        break;
    case LegacyOptionId::CojoCollinear:
        options.massocCollinear = option.real();
        LOGGER << "--cojo-collinear " << options.massocCollinear << std::endl;
        if (options.massocCollinear > 0.99 || options.massocCollinear < 0.01) {
            LOGGER.e(0,
                     "\n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n");
        }
        break;
    case LegacyOptionId::CojoWind:
        options.massocWind = static_cast<int>(option.integer());
        LOGGER << "--cojo-wind " << options.massocWind << std::endl;
        if (options.massocWind > 100000) {
            LOGGER.e(0,
                     "\n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n");
        }
        options.massocWind *= 1000;
        break;
    case LegacyOptionId::CojoJoint:
        options.massocJointFlag = true;
        LOGGER << "--cojo-joint" << std::endl;
        break;
    case LegacyOptionId::CojoCond:
        options.massocCondSnplist = option.text();
        LOGGER << "--cojo-cond " << options.massocCondSnplist << std::endl;
        break;
    case LegacyOptionId::CojoGc:
        options.massocGcFlag = true;
        if (option.values.empty()) {
            options.massocGcVal = -1;
            LOGGER << "--cojo-gc " << std::endl;
        } else {
            options.massocGcVal = option.real();
            if (options.massocGcVal < 1 || options.massocGcVal > 10) {
                LOGGER.e(0,
                         "\n invalid value specified after --cojo-gc.\n");
            }
            LOGGER << "--cojo-gc " << option.text() << std::endl;
        }
        break;
    case LegacyOptionId::CojoSblup:
        options.massocSblupFlag = true;
        options.massocSblupFac = option.real();
        LOGGER << "--cojo-sblup " << options.massocSblupFac << std::endl;
        if (options.massocSblupFac < 0) {
            LOGGER.e(0, "\n invalid value for --cojo-sblup.\n");
        }
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
