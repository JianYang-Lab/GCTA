#include "cli/Subcommand.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionSpec.h"

#include <cstddef>
#include <string>
#include <vector>

namespace cli {
namespace {

bool startsWithDoubleDash(const std::string& token) {
    return token.size() >= 2 && token[0] == '-' && token[1] == '-';
}

struct CommandState {
    std::vector<std::string>& arguments;
    std::string& error;
    const char* positionalError;
};

bool appendOptions(int argc, char* const argv[], int index,
                   CommandState state) {
    const OptionRegistry& registry = legacyOptionRegistry();
    while (index < argc) {
        const std::string flag(argv[index]);
        if (!startsWithDoubleDash(flag)) {
            state.error = state.positionalError;
            return false;
        }
        state.arguments.push_back(flag);
        ++index;

        const OptionSpec* const spec = registry.find(flag);
        if (spec == nullptr) {
            while (index < argc && !startsWithDoubleDash(argv[index])) {
                state.arguments.emplace_back(argv[index++]);
            }
            continue;
        }

        switch (spec->arity) {
        case OptionArity::Zero:
            break;
        case OptionArity::One:
            for (int count = 0; count < 1 && index < argc; ++count) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        case OptionArity::Two:
            for (int count = 0; count < 2 && index < argc; ++count) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        case OptionArity::Three:
            for (int count = 0; count < 3 && index < argc; ++count) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        case OptionArity::OneOrMore:
        case OptionArity::ZeroOrAtLeastTwo:
        case OptionArity::Any:
            while (index < argc && !startsWithDoubleDash(argv[index])) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        case OptionArity::OneOrTwo:
            for (int count = 0; count < 2 && index < argc && !startsWithDoubleDash(argv[index]);
                 ++count) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        case OptionArity::OptionalOne:
            if (index < argc && !startsWithDoubleDash(argv[index])) {
                state.arguments.emplace_back(argv[index++]);
            }
            break;
        }
    }
    return true;
}

bool translateSimpleCommand(const char* command, const char* flag, int argc,
                            char* const argv[],
                            std::vector<std::string>& arguments,
                            std::string& error, std::string& positionalError) {
    arguments.emplace_back(argv[0]);
    arguments.emplace_back(flag);
    positionalError = std::string(command) + " does not take positional arguments";
    return appendOptions(argc, argv, 2, {arguments, error, positionalError.c_str()});
}

bool translateCojo(int argc, char* const argv[],
                   std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "cojo requires a subcommand: select, joint, cond <snplist> or sblup <lambda>";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "select" || command == "joint") {
        arguments.emplace_back(command == "select" ? "--cojo-slct" : "--cojo-joint");
        std::string positionalError = "cojo " + command + " does not take positional arguments";
        return appendOptions(argc, argv, 3,
                             {arguments, error, positionalError.c_str()});
    }
    if (command == "cond") {
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = "cojo cond requires a SNP list file";
            return false;
        }
        arguments.emplace_back("--cojo-cond");
        arguments.emplace_back(argv[3]);
        return appendOptions(argc, argv, 4,
                             {arguments, error, "cojo cond accepts only one SNP list file"});
    }
    if (command == "sblup") {
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = "cojo sblup requires a lambda";
            return false;
        }
        arguments.emplace_back("--cojo-sblup");
        arguments.emplace_back(argv[3]);
        return appendOptions(argc, argv, 4,
                             {arguments, error, "cojo sblup accepts only one lambda"});
    }

    error = "unknown cojo subcommand '" + command + "'";
    return false;
}

bool translateFastbat(int argc, char* const argv[],
                      std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "fastbat requires a subcommand: gene, set or segment";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "gene" || command == "set") {
        const bool gene = command == "gene";
        const std::string requiredError =
            gene ? "fastbat gene requires a summary file and a gene list file"
                 : "fastbat set requires a summary file and a set list file";
        if (argc < 5 || startsWithDoubleDash(argv[3]) || startsWithDoubleDash(argv[4])) {
            error = requiredError;
            return false;
        }
        arguments.emplace_back("--fastBAT");
        arguments.emplace_back(argv[3]);
        arguments.emplace_back(gene ? "--fastBAT-gene-list" : "--fastBAT-set-list");
        arguments.emplace_back(argv[4]);
        return appendOptions(argc, argv, 5,
                             {arguments, error, requiredError.c_str()});
    }
    if (command == "segment") {
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = "fastbat segment requires a summary file";
            return false;
        }
        arguments.emplace_back("--fastBAT");
        arguments.emplace_back(argv[3]);
        arguments.emplace_back("--fastBAT-seg");
        int index = 4;
        if (index < argc && !startsWithDoubleDash(argv[index])) {
            arguments.emplace_back(argv[index++]);
        }
        return appendOptions(argc, argv, index,
                             {arguments, error,
                              "fastbat segment accepts only one summary file and one optional size"});
    }

    error = "unknown fastbat subcommand '" + command + "'";
    return false;
}

} // namespace

bool translateSubcommand(int argc, char* const argv[],
                         std::vector<std::string>& arguments,
                         std::string& error) {
    arguments.clear();
    error.clear();
    if (argc < 2 || argv[1] == nullptr) {
        return true;
    }

    const std::string command(argv[1]);
    if (startsWithDoubleDash(command)) {
        return true;
    }

    if (command == "make-grm") {
        std::string positionalError;
        return translateSimpleCommand(command.c_str(), "--make-grm", argc, argv,
                                      arguments, error, positionalError);
    }
    if (command == "greml") {
        std::string positionalError;
        return translateSimpleCommand(command.c_str(), "--reml", argc, argv,
                                      arguments, error, positionalError);
    }
    if (command == "mlma") {
        std::string positionalError;
        return translateSimpleCommand(command.c_str(), "--mlma", argc, argv,
                                      arguments, error, positionalError);
    }
    if (command == "cojo") {
        return translateCojo(argc, argv, arguments, error);
    }
    if (command == "fastbat") {
        return translateFastbat(argc, argv, arguments, error);
    }
    return true;
}

} // namespace cli
