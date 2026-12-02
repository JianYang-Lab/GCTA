#include "cli/LegacyOptionSpec.h"

namespace cli {

const OptionRegistry &legacyOptionRegistry() {
    static const OptionRegistry registry({
        {"--thread-num",
         static_cast<cli::OptionId>(cli::LegacyOptionId::ThreadNum),
         OptionValueKind::Integer, OptionArity::One},
        {"--threads",
         static_cast<cli::OptionId>(cli::LegacyOptionId::Threads),
         OptionValueKind::Integer, OptionArity::One},
        {"--raw-files",
         static_cast<cli::OptionId>(cli::LegacyOptionId::RawFiles),
         OptionValueKind::String, OptionArity::One},
        {"--raw-summary",
         static_cast<cli::OptionId>(cli::LegacyOptionId::RawSummary),
         OptionValueKind::String, OptionArity::One},
        {"--gencall",
         static_cast<cli::OptionId>(cli::LegacyOptionId::GenCall),
         OptionValueKind::Real, OptionArity::One},
    });
    return registry;
}

}
