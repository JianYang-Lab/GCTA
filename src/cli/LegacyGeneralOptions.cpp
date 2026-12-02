#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <omp.h>

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

LegacyGeneralOptions::LegacyGeneralOptions()
    : threadNum(omp_get_max_threads()) {
}

void applyLegacyGeneralOption(LegacyGeneralOptions& options,
                              const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::ThreadNum:
        options.threadNum = static_cast<int>(option.integer());
        LOGGER << option.flag << " " << options.threadNum << std::endl;
        if (options.threadNum < 1 || options.threadNum > 1000) {
            LOGGER.e(0, "\n  --thread-num should be from 1 to 1000.\n");
        }
        break;
    case LegacyOptionId::Threads:
        options.threadNum = static_cast<int>(option.integer());
        LOGGER << option.flag << " " << options.threadNum << std::endl;
        if (options.threadNum < 1 || options.threadNum > 1000) {
            LOGGER.e(0, "\n  --threads should be from 1 to 1000.\n");
        }
        break;
    case LegacyOptionId::RawFiles:
        options.rawFilenameFile = option.text();
        LOGGER << "--raw-files " << options.rawFilenameFile << std::endl;
        break;
    case LegacyOptionId::RawSummary:
        options.rawSummaryFile = option.text();
        LOGGER << "--raw-summary " << options.rawSummaryFile << std::endl;
        break;
    case LegacyOptionId::GenCall:
        options.gcCutoff = option.real();
        LOGGER << "--gencall " << options.gcCutoff << std::endl;
        if (options.gcCutoff < 0.0 || options.gcCutoff > 1.0) {
            LOGGER.e(0, "\n  --gencall should be within the range from 0 to 1.\n");
        }
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
