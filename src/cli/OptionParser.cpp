#include "cli/OptionParser.h"

#include "cli/OptionSpec.h"

#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace cli {
namespace {

constexpr std::string_view K_TERMINATOR = "gcta";

bool is_terminator(std::string_view token) {
    return token == K_TERMINATOR;
}

bool starts_with_double_dash(std::string_view token) {
    return token.substr(0, 2) == "--";
}

std::string_view without_leading_plus(std::string_view value) {
    if (!value.empty() && value.front() == '+') value.remove_prefix(1);
    return value;
}

bool parse_integer(std::string_view value, std::int64_t& parsed) {
    value = without_leading_plus(value);
    if (value.empty()) return false;
    const char* const begin = value.data();
    const char* const end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed, 10);
    return result.ec == std::errc() && result.ptr == end;
}

bool parse_real(std::string_view value, double& parsed) {
    value = without_leading_plus(value);
    if (value.empty()) return false;
    const char* const begin = value.data();
    const char* const end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed,
                                        std::chars_format::general);
    return result.ec == std::errc() && result.ptr == end;
}

[[noreturn]] void throw_missing_value(std::string_view flag) {
    throw OptionError("missing value for option \"" + std::string(flag) + "\"");
}

void collect_lookahead_values(int& index, int argc, char* const argv[],
                              std::vector<std::string>& values,
                              bool stop_at_sentinel) {
    while (index + 1 < argc && !starts_with_double_dash(argv[index + 1]) && (!stop_at_sentinel || !is_terminator(argv[index + 1]))) {
        values.emplace_back(argv[++index]);
    }
}

void validate_values(const OptionSpec& spec,
                     const std::vector<std::string>& values) {
    switch (spec.kind_) {
    case OptionValueKind::Integer:
    case OptionValueKind::IntegerList:
        for (const std::string& value : values) {
            std::int64_t parsed = 0;
            if (!parse_integer(value, parsed)) {
                throw OptionError("invalid integer value \"" + value + "\" for option \"" + std::string(spec.flag_) + "\"");
            }
        }
        break;
    case OptionValueKind::Real:
    case OptionValueKind::RealList:
        for (const std::string& value : values) {
            double parsed = 0.0;
            if (!parse_real(value, parsed)) {
                throw OptionError("invalid real value \"" + value + "\" for option \"" + std::string(spec.flag_) + "\"");
            }
            if (!std::isfinite(parsed)) {
                throw OptionError("non-finite real value \"" + value + "\" for option \"" + std::string(spec.flag_) + "\"");
            }
        }
        break;
    case OptionValueKind::Flag:
    case OptionValueKind::String:
    case OptionValueKind::StringList:
    case OptionValueKind::Opaque:
        break;
    }
}

} // namespace

const std::string& ParsedOption::text(std::size_t index) const {
    if (index >= values_.size()) {
        throw OptionError("value index " + std::to_string(index) + " out of range for option \"" + flag_ + "\"");
    }
    return values_[index];
}

std::int64_t ParsedOption::integer(std::size_t index) const {
    const std::string& value = text(index);
    std::int64_t parsed = 0;
    if (!parse_integer(value, parsed)) {
        throw OptionError("invalid integer value \"" + value + "\" for option \"" + flag_ + "\"");
    }
    return parsed;
}

double ParsedOption::real(std::size_t index) const {
    const std::string& value = text(index);
    double parsed = 0.0;
    if (!parse_real(value, parsed) || !std::isfinite(parsed)) {
        throw OptionError("invalid real value \"" + value + "\" for option \"" + flag_ + "\"");
    }
    return parsed;
}

ParseResult parse_command_line(const OptionRegistry& registry, int argc,
                               char* const argv[],
                               UnknownOptionPolicy unknown_policy,
                               bool stop_at_sentinel) {
    ParseResult result;
    int index = 1;
    while (index < argc) {
        const std::string flag(argv[index]);
        if (stop_at_sentinel && is_terminator(flag)) break;

        const OptionSpec* const spec = registry.find(flag);
        if (spec == nullptr) {
            if (unknown_policy == UnknownOptionPolicy::Stop) {
                result.unknown_index_ = static_cast<std::size_t>(index);
                break;
            }
            if (unknown_policy == UnknownOptionPolicy::Collect) {
                if (starts_with_double_dash(flag)) {
                    ParsedOption option;
                    option.id_ = -1;
                    option.flag_ = flag;
                    option.argv_index_ = static_cast<std::size_t>(index);
                    collect_lookahead_values(index, argc, argv, option.values_,
                                             stop_at_sentinel);
                    result.options_.push_back(std::move(option));
                    index++;
                    continue;
                }
                if (result.options_.empty()) {
                    throw OptionError("an option must start with \"--\": " + flag);
                }
                result.options_.back().values_.push_back(flag);
                index++;
                continue;
            }
            throw OptionError("invalid option \"" + flag + "\"");
        }

        ParsedOption option;
        option.id_ = spec->id_;
        option.flag_ = flag;
        option.argv_index_ = static_cast<std::size_t>(index);

        switch (spec->arity_) {
        case OptionArity::Zero:
            index++;
            break;
        case OptionArity::One:
            if (index + 1 >= argc) throw_missing_value(flag);
            option.values_.emplace_back(argv[index + 1]);
            index += 2;
            break;
        case OptionArity::Two:
            if (index + 2 >= argc) throw_missing_value(flag);
            option.values_.emplace_back(argv[index + 1]);
            option.values_.emplace_back(argv[index + 2]);
            index += 3;
            break;
        case OptionArity::Three:
            if (index + 3 >= argc) throw_missing_value(flag);
            option.values_.emplace_back(argv[index + 1]);
            option.values_.emplace_back(argv[index + 2]);
            option.values_.emplace_back(argv[index + 3]);
            index += 4;
            break;
        case OptionArity::OneOrMore:
            collect_lookahead_values(index, argc, argv, option.values_,
                                     stop_at_sentinel);
            if (option.values_.empty()) throw_missing_value(flag);
            index++;
            break;
        case OptionArity::OneOrTwo:
            collect_lookahead_values(index, argc, argv, option.values_,
                                     stop_at_sentinel);
            if (option.values_.empty() || option.values_.size() > 2) {
                throw OptionError("option \"" + flag + "\" expects one or two values, got " + std::to_string(option.values_.size()));
            }
            index++;
            break;
        case OptionArity::OptionalOne:
            if (index + 1 < argc && !starts_with_double_dash(argv[index + 1]) && (!stop_at_sentinel || !is_terminator(argv[index + 1]))) {
                option.values_.emplace_back(argv[++index]);
            }
            index++;
            break;
        case OptionArity::ZeroOrAtLeastTwo:
            collect_lookahead_values(index, argc, argv, option.values_,
                                     stop_at_sentinel);
            if (option.values_.size() == 1) {
                throw OptionError("option \"" + flag + "\" expects zero or at least two values, got 1");
            }
            index++;
            break;
        case OptionArity::Any:
            collect_lookahead_values(index, argc, argv, option.values_,
                                     stop_at_sentinel);
            index++;
            break;
        }

        validate_values(*spec, option.values_);
        result.options_.push_back(std::move(option));
    }
    return result;
}

} // namespace cli
