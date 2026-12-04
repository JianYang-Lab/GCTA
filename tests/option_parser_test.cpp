#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr cli::OptionId K_THREAD = 1;
constexpr cli::OptionId K_BFILE = 2;
constexpr cli::OptionId K_DOSAGE_MACH = 3;
constexpr cli::OptionId K_REML_PRIORS = 4;
constexpr cli::OptionId K_PCA = 5;
constexpr cli::OptionId K_MLMA = 6;
constexpr cli::OptionId K_EXTRACT_REGION_BP = 7;
constexpr cli::OptionId K_EXCLUDE_REGION_BP = 8;
constexpr cli::OptionId K_REML_BIVAR_PREVALENCE = 9;
constexpr cli::OptionId K_HEREG_BIVAR = 10;
constexpr cli::OptionId K_REML_BIVAR = 11;

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    failures++;
    return false;
}

cli::ParseResult parse(
    const cli::OptionRegistry& registry,
    const std::vector<std::string>& arguments,
    cli::UnknownOptionPolicy policy = cli::UnknownOptionPolicy::Error,
    bool stop_at_sentinel = true) {
    std::vector<char*> argv;
    argv.reserve(arguments.size() + 1);
    argv.push_back(const_cast<char*>("gcta64"));
    for (const std::string& argument : arguments) {
        argv.push_back(const_cast<char*>(argument.c_str()));
    }
    return cli::parse_command_line(registry, static_cast<int>(argv.size()),
                                   argv.data(), policy, stop_at_sentinel);
}

template <typename Function>
bool expect_option_error(Function function, const std::string& label,
                         const std::string& needle) {
    try {
        function();
    } catch (const cli::OptionError& error) {
        const std::string message = error.what();
        return check(message.find(needle) != std::string::npos,
                     label + " message \"" + message + "\" does not contain \"" + needle + "\"");
    } catch (const std::exception& error) {
        return check(false, label + " threw " + error.what() + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expect_option_error(Function function, const std::string& label,
                         const std::string& first_needle,
                         const std::string& second_needle) {
    try {
        function();
    } catch (const cli::OptionError& error) {
        const std::string message = error.what();
        const bool has_first = message.find(first_needle) != std::string::npos;
        const bool has_second = message.find(second_needle) != std::string::npos;
        return check(has_first && has_second,
                     label + " message \"" + message + "\" does not contain \"" + first_needle + "\" and \"" + second_needle + "\"");
    } catch (const std::exception& error) {
        return check(false, label + " threw " + error.what() + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expect_option_message(Function function, const std::string& label,
                           const std::string& expected) {
    try {
        function();
    } catch (const cli::OptionError& error) {
        return check(std::string(error.what()) == expected,
                     label + " message is \"" + error.what() + "\", expected \"" + expected + "\"");
    } catch (const std::exception& error) {
        return check(false, label + " threw " + error.what() + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expect_invalid_argument(Function function, const std::string& label) {
    try {
        function();
    } catch (const std::invalid_argument&) {
        return true;
    } catch (const std::exception& error) {
        return check(false, label + " threw " + error.what() + " instead of std::invalid_argument");
    }
    return check(false, label + " did not throw");
}

bool expect_values(const cli::ParsedOption& option,
                   const std::vector<std::string>& expected,
                   const std::string& label) {
    bool ok = check(option.values_.size() == expected.size(),
                    label + " has " + std::to_string(option.values_.size()) + " values, expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(option.values_.size(), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        ok = check(option.values_[i] == expected[i],
                   label + " value " + std::to_string(i) + " is \"" + option.values_[i] + "\", expected \"" + expected[i] + "\"") &&
             ok;
    }
    return ok;
}

void test_arity_ordering_and_aliases(const cli::OptionRegistry& registry) {
    const cli::ParseResult result =
        parse(registry, {"--thread-num", "4", "--bfile", "data",
                         "--dosage-mach", "a", "b", "--threads", "8",
                         "--mlma"});
    if (!check(result.options_.size() == 5,
               "arity: expected five parsed occurrences"))
        return;
    check(!result.unknown_index_.has_value(), "arity: unexpected unknown option");

    const cli::ParsedOption& thread_num = result.options_[0];
    check(thread_num.id_ == K_THREAD, "arity: --thread-num id");
    check(thread_num.flag_ == "--thread-num", "arity: --thread-num spelling");
    check(thread_num.argv_index_ == 1, "arity: --thread-num argv index");
    expect_values(thread_num, {"4"}, "arity: --thread-num");
    check(thread_num.integer() == 4, "arity: --thread-num integer value");

    const cli::ParsedOption& bfile = result.options_[1];
    check(bfile.id_ == K_BFILE, "arity: --bfile id");
    check(bfile.argv_index_ == 3, "arity: --bfile argv index");
    expect_values(bfile, {"data"}, "arity: --bfile");

    const cli::ParsedOption& dosage = result.options_[2];
    check(dosage.id_ == K_DOSAGE_MACH, "arity: --dosage-mach id");
    check(dosage.argv_index_ == 5, "arity: --dosage-mach argv index");
    expect_values(dosage, {"a", "b"}, "arity: --dosage-mach");

    const cli::ParsedOption& threads = result.options_[3];
    check(threads.id_ == K_THREAD, "arity: --threads shares the --thread-num id");
    check(threads.flag_ == "--threads", "arity: --threads spelling");
    check(threads.argv_index_ == 8, "arity: --threads argv index");
    check(threads.integer() == 8, "arity: --threads integer value");

    const cli::ParsedOption& mlma = result.options_[4];
    check(mlma.id_ == K_MLMA, "arity: --mlma id");
    check(mlma.argv_index_ == 10, "arity: --mlma argv index");
    check(mlma.values_.empty(), "arity: --mlma takes no values");

    check(registry.specs().size() == 12, "registry: spec count");
    check(registry.find("--threads") != nullptr && registry.find("--threads")->id_ == K_THREAD,
          "registry: alias lookup");
    check(registry.find("--missing") == nullptr,
          "registry: unknown flag lookup");
}

void test_required_values_consume_flag_like_tokens(
    const cli::OptionRegistry& registry) {
    const cli::ParseResult one = parse(registry, {"--bfile", "--mlma"});
    if (check(one.options_.size() == 1, "required one: occurrence count")) {
        expect_values(one.options_[0], {"--mlma"}, "required one");
        check(one.options_[0].id_ == K_BFILE, "required one: id");
    }

    const cli::ParseResult two =
        parse(registry, {"--dosage-mach", "--mlma", "--pca"});
    if (check(two.options_.size() == 1, "required two: occurrence count")) {
        expect_values(two.options_[0], {"--mlma", "--pca"}, "required two");
        check(two.options_[0].id_ == K_DOSAGE_MACH, "required two: id");
    }
}

void test_one_or_more(const cli::OptionRegistry& registry) {
    const cli::ParseResult result = parse(
        registry, {"--reml-priors", "0.1", "-1", "2e-3", "--mlma"});
    if (check(result.options_.size() == 2, "one-or-more: occurrence count")) {
        expect_values(result.options_[0], {"0.1", "-1", "2e-3"}, "one-or-more");
        check(result.options_[0].real(1) == -1.0,
              "one-or-more: negative value");
        check(result.options_[0].real(2) == 2e-3,
              "one-or-more: exponent value");
        check(result.options_[1].flag_ == "--mlma",
              "one-or-more: stops before the next flag");
    }

    const cli::ParseResult terminated =
        parse(registry, {"--reml-priors", "1", "gcta", "--mlma"});
    if (check(terminated.options_.size() == 1,
              "one-or-more: sentinel occurrence count")) {
        expect_values(terminated.options_[0], {"1"},
                      "one-or-more: sentinel");
    }

    expect_option_error([&] { parse(registry, {"--reml-priors"}); },
                        "one-or-more: missing at end", "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "--mlma"}); },
                        "one-or-more: missing before a flag", "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "gcta"}); },
                        "one-or-more: missing before the sentinel",
                        "--reml-priors");
}

void test_optional_one(const cli::OptionRegistry& registry) {
    const cli::ParseResult ordinary =
        parse(registry, {"--pca", "3", "--mlma"});
    if (check(ordinary.options_.size() == 2,
              "optional-one: ordinary occurrence count")) {
        expect_values(ordinary.options_[0], {"3"}, "optional-one: ordinary");
        check(ordinary.options_[0].integer() == 3,
              "optional-one: ordinary value");
        check(ordinary.options_[1].flag_ == "--mlma",
              "optional-one: parses the following flag");
    }

    const cli::ParseResult negative =
        parse(registry, {"--pca", "-3", "--mlma"});
    if (check(negative.options_.size() == 2,
              "optional-one: negative occurrence count")) {
        expect_values(negative.options_[0], {"-3"}, "optional-one: negative");
        check(negative.options_[0].integer() == -3,
              "optional-one: negative value");
    }

    const cli::ParseResult sentinel =
        parse(registry, {"--pca", "gcta", "--mlma"});
    if (check(sentinel.options_.size() == 1,
              "optional-one: sentinel occurrence count")) {
        check(sentinel.options_[0].values_.empty(),
              "optional-one: sentinel is not consumed");
    }

    const cli::ParseResult next_flag = parse(registry, {"--pca", "--mlma"});
    if (check(next_flag.options_.size() == 2,
              "optional-one: next-flag occurrence count")) {
        check(next_flag.options_[0].values_.empty(),
              "optional-one: next flag is not consumed");
        check(next_flag.options_[1].flag_ == "--mlma",
              "optional-one: next flag is parsed");
    }

    const cli::ParseResult no_value = parse(registry, {"--pca"});
    if (check(no_value.options_.size() == 1,
              "optional-one: end occurrence count")) {
        check(no_value.options_[0].values_.empty(),
              "optional-one: end leaves zero values");
    }
}

void test_three_arity(const cli::OptionRegistry& registry) {
    const cli::ParseResult result = parse(
        registry, {"--extract-region-bp", "1", "1000000", "500", "--mlma"});
    if (check(result.options_.size() == 2, "three: occurrence count")) {
        const cli::ParsedOption& region = result.options_[0];
        check(region.id_ == K_EXTRACT_REGION_BP, "three: id");
        check(region.argv_index_ == 1, "three: argv index");
        expect_values(region, {"1", "1000000", "500"}, "three");
        check(result.options_[1].flag_ == "--mlma",
              "three: next option after the values");
        check(result.options_[1].argv_index_ == 5,
              "three: next option argv index");
    }

    const cli::ParseResult unconditional = parse(
        registry,
        {"--exclude-region-bp", "--mlma", "gcta", "-2", "--bfile", "x"});
    if (check(unconditional.options_.size() == 2,
              "three: unconditional occurrence count")) {
        expect_values(unconditional.options_[0], {"--mlma", "gcta", "-2"},
                      "three: unconditional");
        check(unconditional.options_[1].flag_ == "--bfile",
              "three: parsing resumes after the values");
        check(unconditional.options_[1].argv_index_ == 5,
              "three: resumed argv index");
    }

    const cli::ParseResult at_end =
        parse(registry, {"--extract-region-bp", "1", "2", "3"});
    if (check(at_end.options_.size() == 1, "three: end occurrence count")) {
        expect_values(at_end.options_[0], {"1", "2", "3"},
                      "three: end values");
    }

    expect_option_error([&] { parse(registry, {"--extract-region-bp"}); },
                        "three: missing all values", "--extract-region-bp");
    expect_option_error(
        [&] { parse(registry, {"--extract-region-bp", "1"}); },
        "three: missing two values", "--extract-region-bp");
    expect_option_error(
        [&] {
            parse(registry,
                  {"--bfile", "x", "--extract-region-bp", "1", "2"});
        },
        "three: boundary after an earlier option", "--extract-region-bp");
}

void test_one_or_two(const cli::OptionRegistry& registry) {
    const cli::ParseResult one = parse(
        registry, {"--reml-bivar-prevalence", "-0.1", "--mlma"});
    if (check(one.options_.size() == 2,
              "one-or-two: one occurrence count")) {
        expect_values(one.options_[0], {"-0.1"}, "one-or-two: one");
        check(one.options_[0].real() == -0.1,
              "one-or-two: negative value");
        check(one.options_[1].flag_ == "--mlma",
              "one-or-two: leaves the next flag");
        check(one.options_[1].argv_index_ == 3,
              "one-or-two: next argv index");
    }

    const cli::ParseResult two = parse(
        registry,
        {"--reml-bivar-prevalence", "0.1", "0.2", "--mlma"});
    if (check(two.options_.size() == 2,
              "one-or-two: two occurrence count")) {
        expect_values(two.options_[0], {"0.1", "0.2"}, "one-or-two: two");
        check(two.options_[0].real(0) == 0.1 && two.options_[0].real(1) == 0.2,
              "one-or-two: two real values");
        check(two.options_[1].flag_ == "--mlma",
              "one-or-two: two leaves the next flag");
    }

    const cli::ParseResult one_at_end =
        parse(registry, {"--reml-bivar-prevalence", "0.1"});
    if (check(one_at_end.options_.size() == 1,
              "one-or-two: one at end occurrence count")) {
        expect_values(one_at_end.options_[0], {"0.1"},
                      "one-or-two: one at end");
    }

    const cli::ParseResult two_at_end = parse(
        registry, {"--reml-bivar-prevalence", "0.1", "0.2"});
    if (check(two_at_end.options_.size() == 1,
              "one-or-two: two at end occurrence count")) {
        expect_values(two_at_end.options_[0], {"0.1", "0.2"},
                      "one-or-two: two at end");
    }

    const cli::ParseResult sentinel = parse(
        registry, {"--reml-bivar-prevalence", "0.1", "gcta", "--mlma"});
    if (check(sentinel.options_.size() == 1,
              "one-or-two: sentinel occurrence count")) {
        expect_values(sentinel.options_[0], {"0.1"},
                      "one-or-two: sentinel value");
    }

    expect_option_error([&] { parse(registry, {"--reml-bivar-prevalence"}); },
                        "one-or-two: zero at end", "--reml-bivar-prevalence",
                        "one or two");
    expect_option_error(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "--mlma"});
        },
        "one-or-two: zero before a flag", "--reml-bivar-prevalence",
        "one or two");
    expect_option_error(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "gcta"});
        },
        "one-or-two: zero before the sentinel", "--reml-bivar-prevalence",
        "one or two");
    expect_option_error(
        [&] {
            parse(registry,
                  {"--reml-bivar-prevalence", "0.1", "0.2", "0.3",
                   "--mlma"});
        },
        "one-or-two: three before a flag", "--reml-bivar-prevalence",
        "one or two");
    expect_option_error(
        [&] {
            parse(registry,
                  {"--reml-bivar-prevalence", "0.1", "0.2", "0.3"});
        },
        "one-or-two: three at end", "--reml-bivar-prevalence",
        "one or two");
    expect_option_error(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "abc", "--mlma"});
        },
        "one-or-two: numeric validation", "abc",
        "--reml-bivar-prevalence");
}

void test_zero_or_at_least_two(const cli::OptionRegistry& registry) {
    const cli::ParseResult zero_at_end = parse(registry, {"--reml-bivar"});
    if (check(zero_at_end.options_.size() == 1,
              "zero-or-two: zero at end occurrence count")) {
        check(zero_at_end.options_[0].values_.empty(),
              "zero-or-two: zero values at end");
    }

    const cli::ParseResult zero_before_flag =
        parse(registry, {"--HEreg-bivar", "--mlma"});
    if (check(zero_before_flag.options_.size() == 2,
              "zero-or-two: zero before flag occurrence count")) {
        check(zero_before_flag.options_[0].values_.empty(),
              "zero-or-two: zero values before a flag");
        check(zero_before_flag.options_[1].flag_ == "--mlma",
              "zero-or-two: zero leaves the next flag");
        check(zero_before_flag.options_[1].argv_index_ == 2,
              "zero-or-two: zero next argv index");
    }

    const cli::ParseResult zero_before_sentinel =
        parse(registry, {"--HEreg-bivar", "gcta", "--mlma"});
    if (check(zero_before_sentinel.options_.size() == 1,
              "zero-or-two: sentinel occurrence count")) {
        check(zero_before_sentinel.options_[0].values_.empty(),
              "zero-or-two: sentinel is not consumed");
    }

    const cli::ParseResult two = parse(
        registry, {"--HEreg-bivar", "-1", "2", "--mlma"});
    if (check(two.options_.size() == 2,
              "zero-or-two: two occurrence count")) {
        expect_values(two.options_[0], {"-1", "2"}, "zero-or-two: two");
        check(two.options_[0].integer(0) == -1,
              "zero-or-two: negative value");
        check(two.options_[1].flag_ == "--mlma",
              "zero-or-two: two leaves the next flag");
    }

    const cli::ParseResult three = parse(
        registry, {"--reml-bivar", "1", "2", "3", "--mlma"});
    if (check(three.options_.size() == 2,
              "zero-or-two: three occurrence count")) {
        expect_values(three.options_[0], {"1", "2", "3"},
                      "zero-or-two: all values");
        check(three.options_[1].flag_ == "--mlma",
              "zero-or-two: three leaves the next flag");
    }

    const cli::ParseResult two_at_end =
        parse(registry, {"--HEreg-bivar", "1", "2"});
    if (check(two_at_end.options_.size() == 1,
              "zero-or-two: two at end occurrence count")) {
        expect_values(two_at_end.options_[0], {"1", "2"},
                      "zero-or-two: two at end");
    }

    expect_option_error([&] { parse(registry, {"--HEreg-bivar", "1"}); },
                        "zero-or-two: one at end", "--HEreg-bivar",
                        "zero or at least two");
    expect_option_error(
        [&] { parse(registry, {"--HEreg-bivar", "1", "--mlma"}); },
        "zero-or-two: one before a flag", "--HEreg-bivar",
        "zero or at least two");
    expect_option_error(
        [&] { parse(registry, {"--reml-bivar", "1", "gcta"}); },
        "zero-or-two: one before the sentinel", "--reml-bivar",
        "zero or at least two");
}

void test_sentinel_and_unknown_options(const cli::OptionRegistry& registry) {
    const cli::ParseResult sentinel = parse(
        registry, {"--thread-num", "2", "gcta", "--bfile", "x"});
    if (check(sentinel.options_.size() == 1,
              "sentinel: occurrence count")) {
        check(sentinel.options_[0].integer() == 2, "sentinel: preceding value");
        check(!sentinel.unknown_index_.has_value(),
              "sentinel: stops successfully");
    }

    const cli::ParseResult stopped = parse(
        registry,
        {"--thread-num", "2", "--bogus", "--bfile", "x"},
        cli::UnknownOptionPolicy::Stop);
    if (check(stopped.options_.size() == 1,
              "unknown stop: preceding options retained")) {
        check(stopped.unknown_index_.has_value() && *stopped.unknown_index_ == 3,
              "unknown stop: first unknown argv index");
    }

    const cli::ParseResult stopped_first = parse(
        registry, {"--bogus", "--thread-num"},
        cli::UnknownOptionPolicy::Stop);
    check(stopped_first.unknown_index_.has_value() && *stopped_first.unknown_index_ == 1,
          "unknown stop: index of the first token");
    check(stopped_first.options_.empty(),
          "unknown stop: later malformed tokens are not parsed");

    expect_option_message([&] { parse(registry, {"--bogus"}); },
                          "unknown error", "invalid option \"--bogus\"");
    expect_option_message([&] { parse(registry, {"--thread-num=4"}); },
                          "joined flag error",
                          "invalid option \"--thread-num=4\"");
}

void test_missing_values(const cli::OptionRegistry& registry) {
    expect_option_error([&] { parse(registry, {"--thread-num"}); },
                        "missing one at end", "--thread-num");
    expect_option_error([&] { parse(registry, {"--dosage-mach"}); },
                        "missing two at end", "--dosage-mach");
    expect_option_error([&] { parse(registry, {"--dosage-mach", "only-one"}); },
                        "missing second two value", "--dosage-mach");
    expect_option_error([&] { parse(registry, {"--reml-priors"}); },
                        "missing one-or-more at end", "--reml-priors");
    expect_option_error(
        [&] {
            parse(registry, {"--thread-num"}, cli::UnknownOptionPolicy::Stop);
        },
        "stop does not mask known malformed options", "--thread-num");
}

void test_numeric_validation(const cli::OptionRegistry& registry) {
    const cli::ParseResult plus_integer =
        parse(registry, {"--thread-num", "+7"});
    if (check(plus_integer.options_.size() == 1,
              "numeric: leading plus integer occurrence")) {
        check(plus_integer.options_[0].integer() == 7,
              "numeric: leading plus integer value");
    }

    const cli::ParseResult limits =
        parse(registry, {"--thread-num", "9223372036854775807",
                         "--thread-num", "-9223372036854775808"});
    if (check(limits.options_.size() == 2, "numeric: limit occurrence count")) {
        check(limits.options_[0].integer() == std::numeric_limits<std::int64_t>::max(),
              "numeric: maximum integer");
        check(limits.options_[1].integer() == std::numeric_limits<std::int64_t>::min(),
              "numeric: minimum integer");
    }

    const cli::ParseResult plus_real =
        parse(registry, {"--reml-priors", "+1.5", "-2.5"});
    if (check(plus_real.options_.size() == 1,
              "numeric: signed real occurrence")) {
        check(plus_real.options_[0].real(0) == 1.5,
              "numeric: leading plus real value");
        check(plus_real.options_[0].real(1) == -2.5,
              "numeric: negative real value");
    }

    expect_option_error(
        [&] { parse(registry, {"--thread-num", "9223372036854775808"}); },
        "numeric: integer overflow", "9223372036854775808", "--thread-num");
    expect_option_error(
        [&] { parse(registry, {"--thread-num", "-9223372036854775809"}); },
        "numeric: integer underflow", "-9223372036854775809", "--thread-num");
    expect_option_error([&] { parse(registry, {"--thread-num", "12abc"}); },
                        "numeric: integer trailing garbage", "12abc",
                        "--thread-num");
    expect_option_error([&] { parse(registry, {"--thread-num", "1.5"}); },
                        "numeric: integer with decimal point", "1.5",
                        "--thread-num");
    expect_option_error([&] { parse(registry, {"--thread-num", "0x10"}); },
                        "numeric: integer with hexadecimal spelling", "0x10",
                        "--thread-num");
    expect_option_error([&] { parse(registry, {"--reml-priors", "abc"}); },
                        "numeric: non-numeric real", "abc", "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "1.5x"}); },
                        "numeric: real trailing garbage", "1.5x",
                        "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "nan"}); },
                        "numeric: nan real", "nan", "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "inf"}); },
                        "numeric: infinite real", "inf", "--reml-priors");
    expect_option_error([&] { parse(registry, {"--reml-priors", "1e999"}); },
                        "numeric: real overflow", "1e999", "--reml-priors");
    expect_option_error(
        [&] { parse(registry, {"--reml-priors", "1.5", "bad"}); },
        "numeric: later list value", "bad", "--reml-priors");
    expect_option_error(
        [&] {
            parse(registry, {"--thread-num", "bad"},
                  cli::UnknownOptionPolicy::Stop);
        },
        "numeric: stop does not mask malformed values", "bad",
        "--thread-num");
}

void test_accessors_and_registry_validation() {
    const cli::ParsedOption option{
        K_BFILE, "--bfile", {"12", "1.5", "abc"}, 1};
    check(option.text() == "12", "accessor: first text");
    check(option.text(1) == "1.5", "accessor: indexed text");
    check(option.integer() == 12, "accessor: integer value");
    check(option.real(1) == 1.5, "accessor: real value");

    expect_option_error([&] { option.text(3); },
                        "accessor: text index out of range", "--bfile");
    expect_option_error([&] { option.integer(1); },
                        "accessor: integer conversion failure", "1.5");
    expect_option_error([&] { option.real(2); },
                        "accessor: real conversion failure", "abc");
    expect_option_error([&] { option.integer(3); },
                        "accessor: integer index out of range", "--bfile");

    const cli::ParsedOption empty{K_MLMA, "--mlma", {}, 1};
    expect_option_error([&] { empty.text(); },
                        "accessor: empty text access", "--mlma");

    expect_invalid_argument(
        [] {
            (void)cli::OptionRegistry(
                {{"--bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One},
                 {"--bfile", 2, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: duplicate flag");
    expect_invalid_argument(
        [] {
            (void)cli::OptionRegistry(
                {{"bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: flag without double dash");
    expect_invalid_argument(
        [] {
            (void)cli::OptionRegistry(
                {{"-bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: flag with one dash");

    const cli::OptionRegistry aliases({{"--thread-num", K_THREAD, cli::OptionValueKind::Integer,
                                        cli::OptionArity::One},
                                       {"--threads", K_THREAD, cli::OptionValueKind::Integer,
                                        cli::OptionArity::One}});
    check(aliases.specs().size() == 2, "registry: duplicate ids are allowed");
}

void test_duplicate_occurrences(const cli::OptionRegistry& registry) {
    const cli::ParseResult result = parse(
        registry, {"--thread-num", "1", "--thread-num", "2"});
    if (!check(result.options_.size() == 2,
               "duplicates: occurrence count"))
        return;
    check(result.options_[0].id_ == K_THREAD && result.options_[1].id_ == K_THREAD,
          "duplicates: shared id");
    check(result.options_[0].argv_index_ == 1 && result.options_[1].argv_index_ == 3,
          "duplicates: argv indexes");
    check(result.options_[0].integer() == 1 && result.options_[1].integer() == 2,
          "duplicates: per-occurrence values");
}

void test_any_and_opaque() {
    const cli::OptionRegistry registry({
        {"--any", 100, cli::OptionValueKind::Opaque, cli::OptionArity::Any},
        {"--next", 101, cli::OptionValueKind::Flag, cli::OptionArity::Zero},
    });

    const cli::ParseResult zero = parse(registry, {"--any", "--next"});
    if (check(zero.options_.size() == 2, "any: zero occurrence count")) {
        check(zero.options_[0].values_.empty(), "any: accepts zero values");
        check(zero.options_[1].flag_ == "--next",
              "any: zero leaves the next flag");
    }

    const cli::ParseResult at_end = parse(registry, {"--any"});
    if (check(at_end.options_.size() == 1, "any: end occurrence count")) {
        check(at_end.options_[0].values_.empty(),
              "any: accepts zero values at end");
    }

    const cli::ParseResult multiple =
        parse(registry, {"--any", "abc", "-1", "1.5", "--next"});
    if (check(multiple.options_.size() == 2,
              "any: multiple occurrence count")) {
        expect_values(multiple.options_[0], {"abc", "-1", "1.5"},
                      "any: opaque values");
        check(multiple.options_[0].text(0) == "abc",
              "any: opaque nonnumeric text");
        check(multiple.options_[1].flag_ == "--next",
              "any: multiple leaves the next flag");
    }

    const cli::ParseResult sentinel =
        parse(registry, {"--any", "abc", "gcta", "--next"});
    if (check(sentinel.options_.size() == 1,
              "any: sentinel occurrence count")) {
        expect_values(sentinel.options_[0], {"abc"}, "any: sentinel");
    }
}

void test_collect() {
    const cli::OptionRegistry& v2 = cli::v2_option_registry();

    const cli::ParseResult zero = parse(
        v2, {"--fastGWA"}, cli::UnknownOptionPolicy::Collect, false);
    if (check(zero.options_.size() == 1, "collect: zero occurrence count")) {
        check(zero.options_[0].values_.empty(),
              "collect: known Any accepts zero values");
    }

    const cli::ParseResult multiple = parse(
        v2, {"--fastGWA", "a", "-1", "gcta", "b", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if (check(multiple.options_.size() == 2,
              "collect: known multiple occurrence count")) {
        expect_values(multiple.options_[0], {"a", "-1", "gcta", "b"},
                      "collect: known values");
        expect_values(multiple.options_[1], {"x"}, "collect: following flag");
        check(multiple.options_[1].flag_ == "--out",
              "collect: following flag spelling");
        check(!multiple.unknown_index_.has_value(),
              "collect: unknown index remains unset");
    }

    const cli::ParseResult unknown = parse(
        v2, {"--future-flag", "a", "gcta", "b", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if (check(unknown.options_.size() == 2,
              "collect: unknown flag occurrence count")) {
        check(unknown.options_[0].id_ == -1, "collect: unknown flag id");
        check(unknown.options_[0].flag_ == "--future-flag",
              "collect: unknown flag spelling");
        check(unknown.options_[0].argv_index_ == 1,
              "collect: unknown flag argv index");
        expect_values(unknown.options_[0], {"a", "gcta", "b"},
                      "collect: unknown flag values");
        check(unknown.options_[1].flag_ == "--out",
              "collect: unknown flag stops before next flag");
    }

    const cli::ParseResult literal = parse(
        v2, {"--", "a", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if (check(literal.options_.size() == 2,
              "collect: literal double dash occurrence count")) {
        check(literal.options_[0].id_ == -1,
              "collect: literal double dash id");
        check(literal.options_[0].flag_ == "--",
              "collect: literal double dash spelling");
        expect_values(literal.options_[0], {"a"},
                      "collect: literal double dash values");
    }

    const cli::ParseResult duplicate = parse(
        v2, {"--out", "a", "--out", "b"},
        cli::UnknownOptionPolicy::Collect, false);
    if (check(duplicate.options_.size() == 2,
              "collect: duplicate occurrence count")) {
        check(duplicate.options_[0].flag_ == "--out" && duplicate.options_[1].flag_ == "--out",
              "collect: duplicate flags preserved");
        expect_values(duplicate.options_[0], {"a"},
                      "collect: first duplicate values");
        expect_values(duplicate.options_[1], {"b"},
                      "collect: second duplicate values");
    }

    expect_option_message(
        [&] {
            parse(v2, {"bare"}, cli::UnknownOptionPolicy::Collect, false);
        },
        "collect: first bare token",
        "an option must start with \"--\": bare");

    const cli::OptionRegistry bare_registry({
        {"--zero", 200, cli::OptionValueKind::Flag, cli::OptionArity::Zero},
        {"--any", 201, cli::OptionValueKind::Opaque, cli::OptionArity::Any},
    });
    const cli::ParseResult appended = parse(
        bare_registry, {"--zero", "tail"},
        cli::UnknownOptionPolicy::Collect, false);
    if (check(appended.options_.size() == 1,
              "collect: bare append occurrence count")) {
        expect_values(appended.options_[0], {"tail"},
                      "collect: bare token appended");
    }

    const cli::ParseResult error_sentinel = parse(
        v2, {"--fastGWA", "a", "gcta", "--out", "x"});
    if (check(error_sentinel.options_.size() == 1,
              "collect: error policy sentinel count")) {
        expect_values(error_sentinel.options_[0], {"a"},
                      "collect: error policy sentinel values");
    }

    const cli::ParseResult stop_sentinel = parse(
        v2, {"--fastGWA", "a", "gcta", "--out", "x"},
        cli::UnknownOptionPolicy::Stop);
    if (check(stop_sentinel.options_.size() == 1,
              "collect: stop policy sentinel count")) {
        expect_values(stop_sentinel.options_[0], {"a"},
                      "collect: stop policy sentinel values");
        check(!stop_sentinel.unknown_index_.has_value(),
              "collect: stop policy sentinel unknown index");
    }
}

} // namespace

int main() {
    const cli::OptionRegistry registry({
        {"--thread-num", K_THREAD, cli::OptionValueKind::Integer,
         cli::OptionArity::One},
        {"--threads", K_THREAD, cli::OptionValueKind::Integer,
         cli::OptionArity::One},
        {"--bfile", K_BFILE, cli::OptionValueKind::String,
         cli::OptionArity::One},
        {"--dosage-mach", K_DOSAGE_MACH, cli::OptionValueKind::String,
         cli::OptionArity::Two},
        {"--reml-priors", K_REML_PRIORS, cli::OptionValueKind::RealList,
         cli::OptionArity::OneOrMore},
        {"--pca", K_PCA, cli::OptionValueKind::Integer,
         cli::OptionArity::OptionalOne},
        {"--mlma", K_MLMA, cli::OptionValueKind::Flag,
         cli::OptionArity::Zero},
        {"--extract-region-bp", K_EXTRACT_REGION_BP,
         cli::OptionValueKind::StringList, cli::OptionArity::Three},
        {"--exclude-region-bp", K_EXCLUDE_REGION_BP,
         cli::OptionValueKind::StringList, cli::OptionArity::Three},
        {"--reml-bivar-prevalence", K_REML_BIVAR_PREVALENCE,
         cli::OptionValueKind::RealList, cli::OptionArity::OneOrTwo},
        {"--HEreg-bivar", K_HEREG_BIVAR, cli::OptionValueKind::IntegerList,
         cli::OptionArity::ZeroOrAtLeastTwo},
        {"--reml-bivar", K_REML_BIVAR, cli::OptionValueKind::IntegerList,
         cli::OptionArity::ZeroOrAtLeastTwo},
    });

    test_arity_ordering_and_aliases(registry);
    test_required_values_consume_flag_like_tokens(registry);
    test_one_or_more(registry);
    test_optional_one(registry);
    test_three_arity(registry);
    test_one_or_two(registry);
    test_zero_or_at_least_two(registry);
    test_sentinel_and_unknown_options(registry);
    test_missing_values(registry);
    test_numeric_validation(registry);
    test_accessors_and_registry_validation();
    test_duplicate_occurrences(registry);
    test_any_and_opaque();
    test_collect();

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option parser checks passed" << std::endl;
    return 0;
}
