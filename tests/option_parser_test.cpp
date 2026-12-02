#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr cli::OptionId kThread = 1;
constexpr cli::OptionId kBfile = 2;
constexpr cli::OptionId kDosageMach = 3;
constexpr cli::OptionId kRemlPriors = 4;
constexpr cli::OptionId kPca = 5;
constexpr cli::OptionId kMlma = 6;
constexpr cli::OptionId kExtractRegionBp = 7;
constexpr cli::OptionId kExcludeRegionBp = 8;
constexpr cli::OptionId kRemlBivarPrevalence = 9;
constexpr cli::OptionId kHeregBivar = 10;
constexpr cli::OptionId kRemlBivar = 11;

int failures = 0;

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    failures++;
    return false;
}

cli::ParseResult parse(
    const cli::OptionRegistry &registry,
    const std::vector<std::string> &arguments,
    cli::UnknownOptionPolicy policy = cli::UnknownOptionPolicy::Error,
    bool stopAtSentinel = true) {
    std::vector<char *> argv;
    argv.reserve(arguments.size() + 1);
    argv.push_back(const_cast<char *>("gcta64"));
    for(const std::string &argument : arguments) {
        argv.push_back(const_cast<char *>(argument.c_str()));
    }
    return cli::parseCommandLine(registry, static_cast<int>(argv.size()),
                                 argv.data(), policy, stopAtSentinel);
}

template <typename Function>
bool expectOptionError(Function function, const std::string &label,
                       const std::string &needle) {
    try {
        function();
    } catch(const cli::OptionError &error) {
        const std::string message = error.what();
        return check(message.find(needle) != std::string::npos,
                     label + " message \"" + message + "\" does not contain \""
                         + needle + "\"");
    } catch(const std::exception &error) {
        return check(false, label + " threw " + error.what()
                                + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expectOptionError(Function function, const std::string &label,
                       const std::string &firstNeedle,
                       const std::string &secondNeedle) {
    try {
        function();
    } catch(const cli::OptionError &error) {
        const std::string message = error.what();
        const bool hasFirst = message.find(firstNeedle) != std::string::npos;
        const bool hasSecond = message.find(secondNeedle) != std::string::npos;
        return check(hasFirst && hasSecond,
                     label + " message \"" + message + "\" does not contain \""
                         + firstNeedle + "\" and \"" + secondNeedle + "\"");
    } catch(const std::exception &error) {
        return check(false, label + " threw " + error.what()
                                + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expectOptionMessage(Function function, const std::string &label,
                         const std::string &expected) {
    try {
        function();
    } catch(const cli::OptionError &error) {
        return check(std::string(error.what()) == expected,
                     label + " message is \"" + error.what() + "\", expected \""
                         + expected + "\"");
    } catch(const std::exception &error) {
        return check(false, label + " threw " + error.what()
                                + " instead of cli::OptionError");
    }
    return check(false, label + " did not throw");
}

template <typename Function>
bool expectInvalidArgument(Function function, const std::string &label) {
    try {
        function();
    } catch(const std::invalid_argument &) {
        return true;
    } catch(const std::exception &error) {
        return check(false, label + " threw " + error.what()
                                + " instead of std::invalid_argument");
    }
    return check(false, label + " did not throw");
}

bool expectValues(const cli::ParsedOption &option,
                  const std::vector<std::string> &expected,
                  const std::string &label) {
    bool ok = check(option.values.size() == expected.size(),
                    label + " has " + std::to_string(option.values.size())
                        + " values, expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(option.values.size(), expected.size());
    for(std::size_t i = 0; i < common; i++) {
        ok = check(option.values[i] == expected[i],
                   label + " value " + std::to_string(i) + " is \""
                       + option.values[i] + "\", expected \"" + expected[i]
                       + "\"")
             && ok;
    }
    return ok;
}

void testArityOrderingAndAliases(const cli::OptionRegistry &registry) {
    const cli::ParseResult result =
        parse(registry, {"--thread-num", "4", "--bfile", "data",
                         "--dosage-mach", "a", "b", "--threads", "8",
                         "--mlma"});
    if(!check(result.options.size() == 5,
              "arity: expected five parsed occurrences"))
        return;
    check(!result.unknownIndex.has_value(), "arity: unexpected unknown option");

    const cli::ParsedOption &threadNum = result.options[0];
    check(threadNum.id == kThread, "arity: --thread-num id");
    check(threadNum.flag == "--thread-num", "arity: --thread-num spelling");
    check(threadNum.argvIndex == 1, "arity: --thread-num argv index");
    expectValues(threadNum, {"4"}, "arity: --thread-num");
    check(threadNum.integer() == 4, "arity: --thread-num integer value");

    const cli::ParsedOption &bfile = result.options[1];
    check(bfile.id == kBfile, "arity: --bfile id");
    check(bfile.argvIndex == 3, "arity: --bfile argv index");
    expectValues(bfile, {"data"}, "arity: --bfile");

    const cli::ParsedOption &dosage = result.options[2];
    check(dosage.id == kDosageMach, "arity: --dosage-mach id");
    check(dosage.argvIndex == 5, "arity: --dosage-mach argv index");
    expectValues(dosage, {"a", "b"}, "arity: --dosage-mach");

    const cli::ParsedOption &threads = result.options[3];
    check(threads.id == kThread, "arity: --threads shares the --thread-num id");
    check(threads.flag == "--threads", "arity: --threads spelling");
    check(threads.argvIndex == 8, "arity: --threads argv index");
    check(threads.integer() == 8, "arity: --threads integer value");

    const cli::ParsedOption &mlma = result.options[4];
    check(mlma.id == kMlma, "arity: --mlma id");
    check(mlma.argvIndex == 10, "arity: --mlma argv index");
    check(mlma.values.empty(), "arity: --mlma takes no values");

    check(registry.specs().size() == 12, "registry: spec count");
    check(registry.find("--threads") != nullptr
              && registry.find("--threads")->id == kThread,
          "registry: alias lookup");
    check(registry.find("--missing") == nullptr,
          "registry: unknown flag lookup");
}

void testRequiredValuesConsumeFlagLikeTokens(
    const cli::OptionRegistry &registry) {
    const cli::ParseResult one = parse(registry, {"--bfile", "--mlma"});
    if(check(one.options.size() == 1, "required one: occurrence count")) {
        expectValues(one.options[0], {"--mlma"}, "required one");
        check(one.options[0].id == kBfile, "required one: id");
    }

    const cli::ParseResult two =
        parse(registry, {"--dosage-mach", "--mlma", "--pca"});
    if(check(two.options.size() == 1, "required two: occurrence count")) {
        expectValues(two.options[0], {"--mlma", "--pca"}, "required two");
        check(two.options[0].id == kDosageMach, "required two: id");
    }
}

void testOneOrMore(const cli::OptionRegistry &registry) {
    const cli::ParseResult result = parse(
        registry, {"--reml-priors", "0.1", "-1", "2e-3", "--mlma"});
    if(check(result.options.size() == 2, "one-or-more: occurrence count")) {
        expectValues(result.options[0], {"0.1", "-1", "2e-3"}, "one-or-more");
        check(result.options[0].real(1) == -1.0,
              "one-or-more: negative value");
        check(result.options[0].real(2) == 2e-3,
              "one-or-more: exponent value");
        check(result.options[1].flag == "--mlma",
              "one-or-more: stops before the next flag");
    }

    const cli::ParseResult terminated =
        parse(registry, {"--reml-priors", "1", "gcta", "--mlma"});
    if(check(terminated.options.size() == 1,
             "one-or-more: sentinel occurrence count")) {
        expectValues(terminated.options[0], {"1"},
                     "one-or-more: sentinel");
    }

    expectOptionError([&] { parse(registry, {"--reml-priors"}); },
                      "one-or-more: missing at end", "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "--mlma"}); },
                      "one-or-more: missing before a flag", "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "gcta"}); },
                      "one-or-more: missing before the sentinel",
                      "--reml-priors");
}

void testOptionalOne(const cli::OptionRegistry &registry) {
    const cli::ParseResult ordinary =
        parse(registry, {"--pca", "3", "--mlma"});
    if(check(ordinary.options.size() == 2,
             "optional-one: ordinary occurrence count")) {
        expectValues(ordinary.options[0], {"3"}, "optional-one: ordinary");
        check(ordinary.options[0].integer() == 3,
              "optional-one: ordinary value");
        check(ordinary.options[1].flag == "--mlma",
              "optional-one: parses the following flag");
    }

    const cli::ParseResult negative =
        parse(registry, {"--pca", "-3", "--mlma"});
    if(check(negative.options.size() == 2,
             "optional-one: negative occurrence count")) {
        expectValues(negative.options[0], {"-3"}, "optional-one: negative");
        check(negative.options[0].integer() == -3,
              "optional-one: negative value");
    }

    const cli::ParseResult sentinel =
        parse(registry, {"--pca", "gcta", "--mlma"});
    if(check(sentinel.options.size() == 1,
             "optional-one: sentinel occurrence count")) {
        check(sentinel.options[0].values.empty(),
              "optional-one: sentinel is not consumed");
    }

    const cli::ParseResult nextFlag = parse(registry, {"--pca", "--mlma"});
    if(check(nextFlag.options.size() == 2,
             "optional-one: next-flag occurrence count")) {
        check(nextFlag.options[0].values.empty(),
              "optional-one: next flag is not consumed");
        check(nextFlag.options[1].flag == "--mlma",
              "optional-one: next flag is parsed");
    }

    const cli::ParseResult noValue = parse(registry, {"--pca"});
    if(check(noValue.options.size() == 1,
             "optional-one: end occurrence count")) {
        check(noValue.options[0].values.empty(),
              "optional-one: end leaves zero values");
    }
}

void testThreeArity(const cli::OptionRegistry &registry) {
    const cli::ParseResult result = parse(
        registry, {"--extract-region-bp", "1", "1000000", "500", "--mlma"});
    if(check(result.options.size() == 2, "three: occurrence count")) {
        const cli::ParsedOption &region = result.options[0];
        check(region.id == kExtractRegionBp, "three: id");
        check(region.argvIndex == 1, "three: argv index");
        expectValues(region, {"1", "1000000", "500"}, "three");
        check(result.options[1].flag == "--mlma",
              "three: next option after the values");
        check(result.options[1].argvIndex == 5,
              "three: next option argv index");
    }

    const cli::ParseResult unconditional = parse(
        registry,
        {"--exclude-region-bp", "--mlma", "gcta", "-2", "--bfile", "x"});
    if(check(unconditional.options.size() == 2,
             "three: unconditional occurrence count")) {
        expectValues(unconditional.options[0], {"--mlma", "gcta", "-2"},
                     "three: unconditional");
        check(unconditional.options[1].flag == "--bfile",
              "three: parsing resumes after the values");
        check(unconditional.options[1].argvIndex == 5,
              "three: resumed argv index");
    }

    const cli::ParseResult atEnd =
        parse(registry, {"--extract-region-bp", "1", "2", "3"});
    if(check(atEnd.options.size() == 1, "three: end occurrence count")) {
        expectValues(atEnd.options[0], {"1", "2", "3"},
                     "three: end values");
    }

    expectOptionError([&] { parse(registry, {"--extract-region-bp"}); },
                      "three: missing all values", "--extract-region-bp");
    expectOptionError(
        [&] { parse(registry, {"--extract-region-bp", "1"}); },
        "three: missing two values", "--extract-region-bp");
    expectOptionError(
        [&] {
            parse(registry,
                  {"--bfile", "x", "--extract-region-bp", "1", "2"});
        },
        "three: boundary after an earlier option", "--extract-region-bp");
}

void testOneOrTwo(const cli::OptionRegistry &registry) {
    const cli::ParseResult one = parse(
        registry, {"--reml-bivar-prevalence", "-0.1", "--mlma"});
    if(check(one.options.size() == 2,
             "one-or-two: one occurrence count")) {
        expectValues(one.options[0], {"-0.1"}, "one-or-two: one");
        check(one.options[0].real() == -0.1,
              "one-or-two: negative value");
        check(one.options[1].flag == "--mlma",
              "one-or-two: leaves the next flag");
        check(one.options[1].argvIndex == 3,
              "one-or-two: next argv index");
    }

    const cli::ParseResult two = parse(
        registry,
        {"--reml-bivar-prevalence", "0.1", "0.2", "--mlma"});
    if(check(two.options.size() == 2,
             "one-or-two: two occurrence count")) {
        expectValues(two.options[0], {"0.1", "0.2"}, "one-or-two: two");
        check(two.options[0].real(0) == 0.1
                  && two.options[0].real(1) == 0.2,
              "one-or-two: two real values");
        check(two.options[1].flag == "--mlma",
              "one-or-two: two leaves the next flag");
    }

    const cli::ParseResult oneAtEnd =
        parse(registry, {"--reml-bivar-prevalence", "0.1"});
    if(check(oneAtEnd.options.size() == 1,
             "one-or-two: one at end occurrence count")) {
        expectValues(oneAtEnd.options[0], {"0.1"},
                     "one-or-two: one at end");
    }

    const cli::ParseResult twoAtEnd = parse(
        registry, {"--reml-bivar-prevalence", "0.1", "0.2"});
    if(check(twoAtEnd.options.size() == 1,
             "one-or-two: two at end occurrence count")) {
        expectValues(twoAtEnd.options[0], {"0.1", "0.2"},
                     "one-or-two: two at end");
    }

    const cli::ParseResult sentinel = parse(
        registry, {"--reml-bivar-prevalence", "0.1", "gcta", "--mlma"});
    if(check(sentinel.options.size() == 1,
             "one-or-two: sentinel occurrence count")) {
        expectValues(sentinel.options[0], {"0.1"},
                     "one-or-two: sentinel value");
    }

    expectOptionError([&] { parse(registry, {"--reml-bivar-prevalence"}); },
                      "one-or-two: zero at end", "--reml-bivar-prevalence",
                      "one or two");
    expectOptionError(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "--mlma"});
        },
        "one-or-two: zero before a flag", "--reml-bivar-prevalence",
        "one or two");
    expectOptionError(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "gcta"});
        },
        "one-or-two: zero before the sentinel", "--reml-bivar-prevalence",
        "one or two");
    expectOptionError(
        [&] {
            parse(registry,
                  {"--reml-bivar-prevalence", "0.1", "0.2", "0.3",
                   "--mlma"});
        },
        "one-or-two: three before a flag", "--reml-bivar-prevalence",
        "one or two");
    expectOptionError(
        [&] {
            parse(registry,
                  {"--reml-bivar-prevalence", "0.1", "0.2", "0.3"});
        },
        "one-or-two: three at end", "--reml-bivar-prevalence",
        "one or two");
    expectOptionError(
        [&] {
            parse(registry, {"--reml-bivar-prevalence", "abc", "--mlma"});
        },
        "one-or-two: numeric validation", "abc",
        "--reml-bivar-prevalence");
}

void testZeroOrAtLeastTwo(const cli::OptionRegistry &registry) {
    const cli::ParseResult zeroAtEnd = parse(registry, {"--reml-bivar"});
    if(check(zeroAtEnd.options.size() == 1,
             "zero-or-two: zero at end occurrence count")) {
        check(zeroAtEnd.options[0].values.empty(),
              "zero-or-two: zero values at end");
    }

    const cli::ParseResult zeroBeforeFlag =
        parse(registry, {"--HEreg-bivar", "--mlma"});
    if(check(zeroBeforeFlag.options.size() == 2,
             "zero-or-two: zero before flag occurrence count")) {
        check(zeroBeforeFlag.options[0].values.empty(),
              "zero-or-two: zero values before a flag");
        check(zeroBeforeFlag.options[1].flag == "--mlma",
              "zero-or-two: zero leaves the next flag");
        check(zeroBeforeFlag.options[1].argvIndex == 2,
              "zero-or-two: zero next argv index");
    }

    const cli::ParseResult zeroBeforeSentinel =
        parse(registry, {"--HEreg-bivar", "gcta", "--mlma"});
    if(check(zeroBeforeSentinel.options.size() == 1,
             "zero-or-two: sentinel occurrence count")) {
        check(zeroBeforeSentinel.options[0].values.empty(),
              "zero-or-two: sentinel is not consumed");
    }

    const cli::ParseResult two = parse(
        registry, {"--HEreg-bivar", "-1", "2", "--mlma"});
    if(check(two.options.size() == 2,
             "zero-or-two: two occurrence count")) {
        expectValues(two.options[0], {"-1", "2"}, "zero-or-two: two");
        check(two.options[0].integer(0) == -1,
              "zero-or-two: negative value");
        check(two.options[1].flag == "--mlma",
              "zero-or-two: two leaves the next flag");
    }

    const cli::ParseResult three = parse(
        registry, {"--reml-bivar", "1", "2", "3", "--mlma"});
    if(check(three.options.size() == 2,
             "zero-or-two: three occurrence count")) {
        expectValues(three.options[0], {"1", "2", "3"},
                     "zero-or-two: all values");
        check(three.options[1].flag == "--mlma",
              "zero-or-two: three leaves the next flag");
    }

    const cli::ParseResult twoAtEnd =
        parse(registry, {"--HEreg-bivar", "1", "2"});
    if(check(twoAtEnd.options.size() == 1,
             "zero-or-two: two at end occurrence count")) {
        expectValues(twoAtEnd.options[0], {"1", "2"},
                     "zero-or-two: two at end");
    }

    expectOptionError([&] { parse(registry, {"--HEreg-bivar", "1"}); },
                      "zero-or-two: one at end", "--HEreg-bivar",
                      "zero or at least two");
    expectOptionError(
        [&] { parse(registry, {"--HEreg-bivar", "1", "--mlma"}); },
        "zero-or-two: one before a flag", "--HEreg-bivar",
        "zero or at least two");
    expectOptionError(
        [&] { parse(registry, {"--reml-bivar", "1", "gcta"}); },
        "zero-or-two: one before the sentinel", "--reml-bivar",
        "zero or at least two");
}

void testSentinelAndUnknownOptions(const cli::OptionRegistry &registry) {
    const cli::ParseResult sentinel = parse(
        registry, {"--thread-num", "2", "gcta", "--bfile", "x"});
    if(check(sentinel.options.size() == 1,
             "sentinel: occurrence count")) {
        check(sentinel.options[0].integer() == 2, "sentinel: preceding value");
        check(!sentinel.unknownIndex.has_value(),
              "sentinel: stops successfully");
    }

    const cli::ParseResult stopped = parse(
        registry,
        {"--thread-num", "2", "--bogus", "--bfile", "x"},
        cli::UnknownOptionPolicy::Stop);
    if(check(stopped.options.size() == 1,
             "unknown stop: preceding options retained")) {
        check(stopped.unknownIndex.has_value()
                  && *stopped.unknownIndex == 3,
              "unknown stop: first unknown argv index");
    }

    const cli::ParseResult stoppedFirst = parse(
        registry, {"--bogus", "--thread-num"},
        cli::UnknownOptionPolicy::Stop);
    check(stoppedFirst.unknownIndex.has_value()
              && *stoppedFirst.unknownIndex == 1,
          "unknown stop: index of the first token");
    check(stoppedFirst.options.empty(),
          "unknown stop: later malformed tokens are not parsed");

    expectOptionMessage([&] { parse(registry, {"--bogus"}); },
                        "unknown error", "invalid option \"--bogus\"");
    expectOptionMessage([&] { parse(registry, {"--thread-num=4"}); },
                        "joined flag error",
                        "invalid option \"--thread-num=4\"");
}

void testMissingValues(const cli::OptionRegistry &registry) {
    expectOptionError([&] { parse(registry, {"--thread-num"}); },
                      "missing one at end", "--thread-num");
    expectOptionError([&] { parse(registry, {"--dosage-mach"}); },
                      "missing two at end", "--dosage-mach");
    expectOptionError([&] { parse(registry, {"--dosage-mach", "only-one"}); },
                      "missing second two value", "--dosage-mach");
    expectOptionError([&] { parse(registry, {"--reml-priors"}); },
                      "missing one-or-more at end", "--reml-priors");
    expectOptionError(
        [&] {
            parse(registry, {"--thread-num"}, cli::UnknownOptionPolicy::Stop);
        },
        "stop does not mask known malformed options", "--thread-num");
}

void testNumericValidation(const cli::OptionRegistry &registry) {
    const cli::ParseResult plusInteger =
        parse(registry, {"--thread-num", "+7"});
    if(check(plusInteger.options.size() == 1,
             "numeric: leading plus integer occurrence")) {
        check(plusInteger.options[0].integer() == 7,
              "numeric: leading plus integer value");
    }

    const cli::ParseResult limits =
        parse(registry, {"--thread-num", "9223372036854775807",
                         "--thread-num", "-9223372036854775808"});
    if(check(limits.options.size() == 2, "numeric: limit occurrence count")) {
        check(limits.options[0].integer()
                  == std::numeric_limits<std::int64_t>::max(),
              "numeric: maximum integer");
        check(limits.options[1].integer()
                  == std::numeric_limits<std::int64_t>::min(),
              "numeric: minimum integer");
    }

    const cli::ParseResult plusReal =
        parse(registry, {"--reml-priors", "+1.5", "-2.5"});
    if(check(plusReal.options.size() == 1,
             "numeric: signed real occurrence")) {
        check(plusReal.options[0].real(0) == 1.5,
              "numeric: leading plus real value");
        check(plusReal.options[0].real(1) == -2.5,
              "numeric: negative real value");
    }

    expectOptionError(
        [&] { parse(registry, {"--thread-num", "9223372036854775808"}); },
        "numeric: integer overflow", "9223372036854775808", "--thread-num");
    expectOptionError(
        [&] { parse(registry, {"--thread-num", "-9223372036854775809"}); },
        "numeric: integer underflow", "-9223372036854775809", "--thread-num");
    expectOptionError([&] { parse(registry, {"--thread-num", "12abc"}); },
                      "numeric: integer trailing garbage", "12abc",
                      "--thread-num");
    expectOptionError([&] { parse(registry, {"--thread-num", "1.5"}); },
                      "numeric: integer with decimal point", "1.5",
                      "--thread-num");
    expectOptionError([&] { parse(registry, {"--thread-num", "0x10"}); },
                      "numeric: integer with hexadecimal spelling", "0x10",
                      "--thread-num");
    expectOptionError([&] { parse(registry, {"--reml-priors", "abc"}); },
                      "numeric: non-numeric real", "abc", "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "1.5x"}); },
                      "numeric: real trailing garbage", "1.5x",
                      "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "nan"}); },
                      "numeric: nan real", "nan", "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "inf"}); },
                      "numeric: infinite real", "inf", "--reml-priors");
    expectOptionError([&] { parse(registry, {"--reml-priors", "1e999"}); },
                      "numeric: real overflow", "1e999", "--reml-priors");
    expectOptionError(
        [&] { parse(registry, {"--reml-priors", "1.5", "bad"}); },
        "numeric: later list value", "bad", "--reml-priors");
    expectOptionError(
        [&] {
            parse(registry, {"--thread-num", "bad"},
                  cli::UnknownOptionPolicy::Stop);
        },
        "numeric: stop does not mask malformed values", "bad",
        "--thread-num");
}

void testAccessorsAndRegistryValidation() {
    const cli::ParsedOption option{
        kBfile, "--bfile", {"12", "1.5", "abc"}, 1};
    check(option.text() == "12", "accessor: first text");
    check(option.text(1) == "1.5", "accessor: indexed text");
    check(option.integer() == 12, "accessor: integer value");
    check(option.real(1) == 1.5, "accessor: real value");

    expectOptionError([&] { option.text(3); },
                      "accessor: text index out of range", "--bfile");
    expectOptionError([&] { option.integer(1); },
                      "accessor: integer conversion failure", "1.5");
    expectOptionError([&] { option.real(2); },
                      "accessor: real conversion failure", "abc");
    expectOptionError([&] { option.integer(3); },
                      "accessor: integer index out of range", "--bfile");

    const cli::ParsedOption empty{kMlma, "--mlma", {}, 1};
    expectOptionError([&] { empty.text(); },
                      "accessor: empty text access", "--mlma");

    expectInvalidArgument(
        [] {
            (void)cli::OptionRegistry(
                {{"--bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One},
                 {"--bfile", 2, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: duplicate flag");
    expectInvalidArgument(
        [] {
            (void)cli::OptionRegistry(
                {{"bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: flag without double dash");
    expectInvalidArgument(
        [] {
            (void)cli::OptionRegistry(
                {{"-bfile", 1, cli::OptionValueKind::String,
                  cli::OptionArity::One}});
        },
        "registry: flag with one dash");

    const cli::OptionRegistry aliases({
        {"--thread-num", kThread, cli::OptionValueKind::Integer,
         cli::OptionArity::One},
        {"--threads", kThread, cli::OptionValueKind::Integer,
         cli::OptionArity::One}});
    check(aliases.specs().size() == 2, "registry: duplicate ids are allowed");
}

void testDuplicateOccurrences(const cli::OptionRegistry &registry) {
    const cli::ParseResult result = parse(
        registry, {"--thread-num", "1", "--thread-num", "2"});
    if(!check(result.options.size() == 2,
              "duplicates: occurrence count"))
        return;
    check(result.options[0].id == kThread && result.options[1].id == kThread,
          "duplicates: shared id");
    check(result.options[0].argvIndex == 1
              && result.options[1].argvIndex == 3,
          "duplicates: argv indexes");
    check(result.options[0].integer() == 1
              && result.options[1].integer() == 2,
          "duplicates: per-occurrence values");
}

void testAnyAndOpaque() {
    const cli::OptionRegistry registry({
        {"--any", 100, cli::OptionValueKind::Opaque, cli::OptionArity::Any},
        {"--next", 101, cli::OptionValueKind::Flag, cli::OptionArity::Zero},
    });

    const cli::ParseResult zero = parse(registry, {"--any", "--next"});
    if(check(zero.options.size() == 2, "any: zero occurrence count")) {
        check(zero.options[0].values.empty(), "any: accepts zero values");
        check(zero.options[1].flag == "--next",
              "any: zero leaves the next flag");
    }

    const cli::ParseResult atEnd = parse(registry, {"--any"});
    if(check(atEnd.options.size() == 1, "any: end occurrence count")) {
        check(atEnd.options[0].values.empty(),
              "any: accepts zero values at end");
    }

    const cli::ParseResult multiple =
        parse(registry, {"--any", "abc", "-1", "1.5", "--next"});
    if(check(multiple.options.size() == 2,
             "any: multiple occurrence count")) {
        expectValues(multiple.options[0], {"abc", "-1", "1.5"},
                     "any: opaque values");
        check(multiple.options[0].text(0) == "abc",
              "any: opaque nonnumeric text");
        check(multiple.options[1].flag == "--next",
              "any: multiple leaves the next flag");
    }

    const cli::ParseResult sentinel =
        parse(registry, {"--any", "abc", "gcta", "--next"});
    if(check(sentinel.options.size() == 1,
             "any: sentinel occurrence count")) {
        expectValues(sentinel.options[0], {"abc"}, "any: sentinel");
    }
}

void testCollect() {
    const cli::OptionRegistry &v2 = cli::v2OptionRegistry();

    const cli::ParseResult zero = parse(
        v2, {"--fastGWA"}, cli::UnknownOptionPolicy::Collect, false);
    if(check(zero.options.size() == 1, "collect: zero occurrence count")) {
        check(zero.options[0].values.empty(),
              "collect: known Any accepts zero values");
    }

    const cli::ParseResult multiple = parse(
        v2, {"--fastGWA", "a", "-1", "gcta", "b", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if(check(multiple.options.size() == 2,
             "collect: known multiple occurrence count")) {
        expectValues(multiple.options[0], {"a", "-1", "gcta", "b"},
                     "collect: known values");
        expectValues(multiple.options[1], {"x"}, "collect: following flag");
        check(multiple.options[1].flag == "--out",
              "collect: following flag spelling");
        check(!multiple.unknownIndex.has_value(),
              "collect: unknown index remains unset");
    }

    const cli::ParseResult unknown = parse(
        v2, {"--future-flag", "a", "gcta", "b", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if(check(unknown.options.size() == 2,
             "collect: unknown flag occurrence count")) {
        check(unknown.options[0].id == -1, "collect: unknown flag id");
        check(unknown.options[0].flag == "--future-flag",
              "collect: unknown flag spelling");
        check(unknown.options[0].argvIndex == 1,
              "collect: unknown flag argv index");
        expectValues(unknown.options[0], {"a", "gcta", "b"},
                     "collect: unknown flag values");
        check(unknown.options[1].flag == "--out",
              "collect: unknown flag stops before next flag");
    }

    const cli::ParseResult literal = parse(
        v2, {"--", "a", "--out", "x"},
        cli::UnknownOptionPolicy::Collect, false);
    if(check(literal.options.size() == 2,
             "collect: literal double dash occurrence count")) {
        check(literal.options[0].id == -1,
              "collect: literal double dash id");
        check(literal.options[0].flag == "--",
              "collect: literal double dash spelling");
        expectValues(literal.options[0], {"a"},
                     "collect: literal double dash values");
    }

    const cli::ParseResult duplicate = parse(
        v2, {"--out", "a", "--out", "b"},
        cli::UnknownOptionPolicy::Collect, false);
    if(check(duplicate.options.size() == 2,
             "collect: duplicate occurrence count")) {
        check(duplicate.options[0].flag == "--out"
                  && duplicate.options[1].flag == "--out",
              "collect: duplicate flags preserved");
        expectValues(duplicate.options[0], {"a"},
                     "collect: first duplicate values");
        expectValues(duplicate.options[1], {"b"},
                     "collect: second duplicate values");
    }

    expectOptionMessage(
        [&] {
            parse(v2, {"bare"}, cli::UnknownOptionPolicy::Collect, false);
        },
        "collect: first bare token",
        "an option must start with \"--\": bare");

    const cli::OptionRegistry bareRegistry({
        {"--zero", 200, cli::OptionValueKind::Flag, cli::OptionArity::Zero},
        {"--any", 201, cli::OptionValueKind::Opaque, cli::OptionArity::Any},
    });
    const cli::ParseResult appended = parse(
        bareRegistry, {"--zero", "tail"},
        cli::UnknownOptionPolicy::Collect, false);
    if(check(appended.options.size() == 1,
             "collect: bare append occurrence count")) {
        expectValues(appended.options[0], {"tail"},
                     "collect: bare token appended");
    }

    const cli::ParseResult errorSentinel = parse(
        v2, {"--fastGWA", "a", "gcta", "--out", "x"});
    if(check(errorSentinel.options.size() == 1,
             "collect: error policy sentinel count")) {
        expectValues(errorSentinel.options[0], {"a"},
                     "collect: error policy sentinel values");
    }

    const cli::ParseResult stopSentinel = parse(
        v2, {"--fastGWA", "a", "gcta", "--out", "x"},
        cli::UnknownOptionPolicy::Stop);
    if(check(stopSentinel.options.size() == 1,
             "collect: stop policy sentinel count")) {
        expectValues(stopSentinel.options[0], {"a"},
                     "collect: stop policy sentinel values");
        check(!stopSentinel.unknownIndex.has_value(),
              "collect: stop policy sentinel unknown index");
    }
}

}

int main() {
    const cli::OptionRegistry registry({
        {"--thread-num", kThread, cli::OptionValueKind::Integer,
         cli::OptionArity::One},
        {"--threads", kThread, cli::OptionValueKind::Integer,
         cli::OptionArity::One},
        {"--bfile", kBfile, cli::OptionValueKind::String,
         cli::OptionArity::One},
        {"--dosage-mach", kDosageMach, cli::OptionValueKind::String,
         cli::OptionArity::Two},
        {"--reml-priors", kRemlPriors, cli::OptionValueKind::RealList,
         cli::OptionArity::OneOrMore},
        {"--pca", kPca, cli::OptionValueKind::Integer,
         cli::OptionArity::OptionalOne},
        {"--mlma", kMlma, cli::OptionValueKind::Flag,
         cli::OptionArity::Zero},
        {"--extract-region-bp", kExtractRegionBp,
         cli::OptionValueKind::StringList, cli::OptionArity::Three},
        {"--exclude-region-bp", kExcludeRegionBp,
         cli::OptionValueKind::StringList, cli::OptionArity::Three},
        {"--reml-bivar-prevalence", kRemlBivarPrevalence,
         cli::OptionValueKind::RealList, cli::OptionArity::OneOrTwo},
        {"--HEreg-bivar", kHeregBivar, cli::OptionValueKind::IntegerList,
         cli::OptionArity::ZeroOrAtLeastTwo},
        {"--reml-bivar", kRemlBivar, cli::OptionValueKind::IntegerList,
         cli::OptionArity::ZeroOrAtLeastTwo},
    });

    testArityOrderingAndAliases(registry);
    testRequiredValuesConsumeFlagLikeTokens(registry);
    testOneOrMore(registry);
    testOptionalOne(registry);
    testThreeArity(registry);
    testOneOrTwo(registry);
    testZeroOrAtLeastTwo(registry);
    testSentinelAndUnknownOptions(registry);
    testMissingValues(registry);
    testNumericValidation(registry);
    testAccessorsAndRegistryValidation();
    testDuplicateOccurrences(registry);
    testAnyAndOpaque();
    testCollect();

    if(failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option parser checks passed" << std::endl;
    return 0;
}
