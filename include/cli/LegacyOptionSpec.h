#ifndef CLI_LEGACY_OPTION_SPEC_H
#define CLI_LEGACY_OPTION_SPEC_H

#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <string>

namespace cli {

enum class LegacyOptionId { ThreadNum, Threads, RawFiles, RawSummary, GenCall };

struct LegacyGeneralOptions {
    bool threadFlag = false;
    int threadNum;
    std::string rawFilenameFile;
    std::string rawSummaryFile;
    double gcCutoff = 0.7;

    LegacyGeneralOptions();
};

const OptionRegistry &legacyOptionRegistry();
void applyLegacyGeneralOption(LegacyGeneralOptions &options,
                              const ParsedOption &option);

}

#endif
