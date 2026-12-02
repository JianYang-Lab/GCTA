#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyLdOption(LegacyLdOptions& options,
                         LegacyGeneralOptions& general,
                         const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Ld:
        options.ld = true;
        options.ldFile = option.text();
        LOGGER << "--ld " << options.ldFile << std::endl;
        CommFunc::FileExist(options.ldFile);
        break;
    case LegacyOptionId::LdStep:
        options.ldSearch = true;
        options.ldStep = static_cast<int>(option.integer());
        LOGGER << "--ld-step " << options.ldStep << std::endl;
        if (options.ldStep < 1 || options.ldStep > 20) {
            LOGGER.e(0, "\n --ld-step should be within the range from 1 to 20.\n");
        }
        break;
    case LegacyOptionId::LdWind:
    case LegacyOptionId::LdPruningWind:
    case LegacyOptionId::MakeGrmWtWind:
        options.ldWind = option.real();
        LOGGER << option.flag << " " << options.ldWind << std::endl;
        options.ldWind *= 1000;
        if (options.ldWind < 1e3 || options.ldWind > 2e7) {
            LOGGER.e(0, "\n  " + option.flag + " should be 1Kb or 20Mb.\n");
        }
        break;
    case LegacyOptionId::LdSig:
        options.ldSig = option.real();
        LOGGER << "--ld-sig " << options.ldSig << std::endl;
        if (options.ldSig <= 0) {
            LOGGER.e(0, "\n --ld-sig should be > 0.\n");
        }
        break;
    case LegacyOptionId::LdI:
        options.ldI = true;
        LOGGER << "--ld-i" << std::endl;
        break;
    case LegacyOptionId::LdPruning:
        general.threadFlag = true;
        options.ldPruneRsq = option.real();
        LOGGER << "--ld-pruning " << options.ldPruneRsq << std::endl;
        if (options.ldPruneRsq < 0.0001 || options.ldPruneRsq > 0.9999) {
            LOGGER.e(0,
                     "\n --ld-pruning should be within the range from 0.0001 to 0.9999.\n");
        }
        break;
    case LegacyOptionId::LdScore:
        options.ldScoreFlag = true;
        general.threadFlag = true;
        LOGGER << "--ld-score" << std::endl;
        break;
    case LegacyOptionId::LdScoreAdj:
        options.ldscoreAdjFlag = true;
        LOGGER << "--ld-score-adj" << std::endl;
        break;
    case LegacyOptionId::LdScoreMulti:
        options.ldScoreFlag = true;
        general.threadFlag = true;
        options.ldScoreMultiFile = option.text();
        LOGGER << "--ld-score-multi " << options.ldScoreMultiFile << std::endl;
        CommFunc::FileExist(options.ldScoreMultiFile);
        break;
    case LegacyOptionId::LdRsqCutoff:
        options.ldRsqCutoff = option.real();
        LOGGER << "--ld-rsq-cutoff " << options.ldRsqCutoff << std::endl;
        if (options.ldRsqCutoff < 0.0 || options.ldRsqCutoff > 1.0) {
            LOGGER.e(0, "\n  " + option.flag + " should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::LdMaxRsq:
        options.ldMaxRsqFlag = true;
        general.threadFlag = true;
        LOGGER << "--ld-max-rsq" << std::endl;
        break;
    case LegacyOptionId::LdScoreRegion:
        options.ldMeanRsqSegFlag = true;
        general.threadFlag = true;
        if (option.values.empty()) {
            options.ldSeg = 200;
        } else {
            options.ldSeg = static_cast<int>(option.integer());
        }
        LOGGER << "--ld-score-region" << std::endl;
        if (options.ldSeg < 10) {
            LOGGER.e(0,
                     "\n the input value for --ld-score-region needs to be > 10.\n");
        }
        options.ldSeg *= 1000;
        break;
    case LegacyOptionId::LdFile:
        options.ldFile = option.text();
        LOGGER << "--ld-file " << options.ldFile << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
