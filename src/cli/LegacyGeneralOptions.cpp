#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <omp.h>

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

LegacyGeneralOptions::LegacyGeneralOptions()
    : thread_num_(omp_get_max_threads()) {
}

void apply_legacy_general_option(LegacyGeneralOptions& options,
                                 const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::ThreadNum:
        options.thread_num_ = static_cast<int>(option.integer());
        LOGGER << option.flag_ << " " << options.thread_num_ << std::endl;
        if (options.thread_num_ < 1 || options.thread_num_ > 1000) {
            LOGGER.e(0, "\n  --thread-num should be from 1 to 1000.\n");
        }
        break;
    case LegacyOptionId::Threads:
        options.thread_num_ = static_cast<int>(option.integer());
        LOGGER << option.flag_ << " " << options.thread_num_ << std::endl;
        if (options.thread_num_ < 1 || options.thread_num_ > 1000) {
            LOGGER.e(0, "\n  --threads should be from 1 to 1000.\n");
        }
        break;
    case LegacyOptionId::RawFiles:
        options.raw_filename_file_ = option.text();
        LOGGER << "--raw-files " << options.raw_filename_file_ << std::endl;
        break;
    case LegacyOptionId::RawSummary:
        options.raw_summary_file_ = option.text();
        LOGGER << "--raw-summary " << options.raw_summary_file_ << std::endl;
        break;
    case LegacyOptionId::GenCall:
        options.gc_cutoff_ = option.real();
        LOGGER << "--gencall " << options.gc_cutoff_ << std::endl;
        if (options.gc_cutoff_ < 0.0 || options.gc_cutoff_ > 1.0) {
            LOGGER.e(0, "\n  --gencall should be within the range from 0 to 1.\n");
        }
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
