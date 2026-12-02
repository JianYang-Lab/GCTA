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

namespace cli {
namespace {

constexpr std::string_view kTerminator = "gcta";

bool isTerminator(std::string_view token) {
    return token == kTerminator;
}

bool startsWithDoubleDash(std::string_view token) {
    return token.substr(0, 2) == "--";
}

std::string_view withoutLeadingPlus(std::string_view value) {
    if(!value.empty() && value.front() == '+') value.remove_prefix(1);
    return value;
}

bool parseInteger(std::string_view value, std::int64_t &parsed) {
    value = withoutLeadingPlus(value);
    if(value.empty()) return false;
    const char *const begin = value.data();
    const char *const end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed, 10);
    return result.ec == std::errc() && result.ptr == end;
}

bool parseReal(std::string_view value, double &parsed) {
    value = withoutLeadingPlus(value);
    if(value.empty()) return false;
    const char *const begin = value.data();
    const char *const end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed,
                                        std::chars_format::general);
    return result.ec == std::errc() && result.ptr == end;
}

[[noreturn]] void throwMissingValue(std::string_view flag) {
    throw OptionError("missing value for option \"" + std::string(flag) + "\"");
}

void collectLookaheadValues(int &index, int argc, char *const argv[],
                            std::vector<std::string> &values,
                            bool stopAtSentinel) {
    while(index + 1 < argc && !startsWithDoubleDash(argv[index + 1])
          && (!stopAtSentinel || !isTerminator(argv[index + 1]))) {
        values.emplace_back(argv[++index]);
    }
}

void validateValues(const OptionSpec &spec,
                    const std::vector<std::string> &values) {
    switch(spec.kind) {
    case OptionValueKind::Integer:
    case OptionValueKind::IntegerList:
        for(const std::string &value : values) {
            std::int64_t parsed = 0;
            if(!parseInteger(value, parsed)) {
                throw OptionError("invalid integer value \"" + value
                                  + "\" for option \"" + std::string(spec.flag)
                                  + "\"");
            }
        }
        break;
    case OptionValueKind::Real:
    case OptionValueKind::RealList:
        for(const std::string &value : values) {
            double parsed = 0.0;
            if(!parseReal(value, parsed)) {
                throw OptionError("invalid real value \"" + value
                                  + "\" for option \"" + std::string(spec.flag)
                                  + "\"");
            }
            if(!std::isfinite(parsed)) {
                throw OptionError("non-finite real value \"" + value
                                  + "\" for option \"" + std::string(spec.flag)
                                  + "\"");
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

}

const std::string &ParsedOption::text(std::size_t index) const {
    if(index >= values.size()) {
        throw OptionError("value index " + std::to_string(index)
                          + " out of range for option \"" + flag + "\"");
    }
    return values[index];
}

std::int64_t ParsedOption::integer(std::size_t index) const {
    const std::string &value = text(index);
    std::int64_t parsed = 0;
    if(!parseInteger(value, parsed)) {
        throw OptionError("invalid integer value \"" + value
                          + "\" for option \"" + flag + "\"");
    }
    return parsed;
}

double ParsedOption::real(std::size_t index) const {
    const std::string &value = text(index);
    double parsed = 0.0;
    if(!parseReal(value, parsed) || !std::isfinite(parsed)) {
        throw OptionError("invalid real value \"" + value + "\" for option \""
                          + flag + "\"");
    }
    return parsed;
}

ParseResult parseCommandLine(const OptionRegistry &registry, int argc,
                             char *const argv[],
                             UnknownOptionPolicy unknownPolicy,
                             bool stopAtSentinel) {
    ParseResult result;
    int index = 1;
    while(index < argc) {
        const std::string flag(argv[index]);
        if(stopAtSentinel && isTerminator(flag)) break;

        const OptionSpec *const spec = registry.find(flag);
        if(spec == nullptr) {
            if(unknownPolicy == UnknownOptionPolicy::Stop) {
                result.unknownIndex = static_cast<std::size_t>(index);
                break;
            }
            if(unknownPolicy == UnknownOptionPolicy::Collect) {
                if(startsWithDoubleDash(flag)) {
                    ParsedOption option;
                    option.id = -1;
                    option.flag = flag;
                    option.argvIndex = static_cast<std::size_t>(index);
                    collectLookaheadValues(index, argc, argv, option.values,
                                           stopAtSentinel);
                    result.options.push_back(std::move(option));
                    index++;
                    continue;
                }
                if(result.options.empty()) {
                    throw OptionError("an option must start with \"--\": "
                                      + flag);
                }
                result.options.back().values.push_back(flag);
                index++;
                continue;
            }
            throw OptionError("invalid option \"" + flag + "\"");
        }

        ParsedOption option;
        option.id = spec->id;
        option.flag = flag;
        option.argvIndex = static_cast<std::size_t>(index);

        switch(spec->arity) {
        case OptionArity::Zero:
            index++;
            break;
        case OptionArity::One:
            if(index + 1 >= argc) throwMissingValue(flag);
            option.values.emplace_back(argv[index + 1]);
            index += 2;
            break;
        case OptionArity::Two:
            if(index + 2 >= argc) throwMissingValue(flag);
            option.values.emplace_back(argv[index + 1]);
            option.values.emplace_back(argv[index + 2]);
            index += 3;
            break;
        case OptionArity::Three:
            if(index + 3 >= argc) throwMissingValue(flag);
            option.values.emplace_back(argv[index + 1]);
            option.values.emplace_back(argv[index + 2]);
            option.values.emplace_back(argv[index + 3]);
            index += 4;
            break;
        case OptionArity::OneOrMore:
            collectLookaheadValues(index, argc, argv, option.values,
                                   stopAtSentinel);
            if(option.values.empty()) throwMissingValue(flag);
            index++;
            break;
        case OptionArity::OneOrTwo:
            collectLookaheadValues(index, argc, argv, option.values,
                                   stopAtSentinel);
            if(option.values.empty() || option.values.size() > 2) {
                throw OptionError("option \"" + flag
                                  + "\" expects one or two values, got "
                                  + std::to_string(option.values.size()));
            }
            index++;
            break;
        case OptionArity::OptionalOne:
            if(index + 1 < argc && !startsWithDoubleDash(argv[index + 1])
               && (!stopAtSentinel || !isTerminator(argv[index + 1]))) {
                option.values.emplace_back(argv[++index]);
            }
            index++;
            break;
        case OptionArity::ZeroOrAtLeastTwo:
            collectLookaheadValues(index, argc, argv, option.values,
                                   stopAtSentinel);
            if(option.values.size() == 1) {
                throw OptionError("option \"" + flag
                                  + "\" expects zero or at least two values, got 1");
            }
            index++;
            break;
        case OptionArity::Any:
            collectLookaheadValues(index, argc, argv, option.values,
                                   stopAtSentinel);
            index++;
            break;
        }

        validateValues(*spec, option.values);
        result.options.push_back(std::move(option));
    }
    return result;
}

}
