#pragma once

#include "cli/OptionSpec.h"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cli {

struct ParsedOption {
    OptionId id_;
    std::string flag_;
    std::vector<std::string> values_;
    // 1-based argv index of the flag itself.
    std::size_t argv_index_;

    std::int64_t integer(std::size_t index = 0) const;
    double real(std::size_t index = 0) const;
    const std::string& text(std::size_t index = 0) const;
};

enum class UnknownOptionPolicy { Error,
                                 Stop,
                                 Collect };

struct ParseResult {
    std::vector<ParsedOption> options_;
    std::optional<std::size_t> unknown_index_;
};

class OptionError : public std::runtime_error {
  public:
    OptionError(const char* message) : std::runtime_error(message) {
    }
    OptionError(const std::string& message) : std::runtime_error(message) {
    }
    OptionError(std::string&& message) : std::runtime_error(std::move(message)) {
    }
};

// Parses argv[1, argc) through the registry. By default the literal token
// "gcta" ends parsing successfully, matching the legacy command-line sentinel.
ParseResult parse_command_line(
    const OptionRegistry& registry, int argc, char* const argv[],
    UnknownOptionPolicy unknown_policy = UnknownOptionPolicy::Error,
    bool stop_at_sentinel = true);

} // namespace cli
