#include "cli/Subcommand.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionSpec.h"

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

bool translateGreml(int argc, char* const argv[],
                    std::vector<std::string>& arguments, std::string& error) {
    arguments.emplace_back(argv[0]);
    if (argc >= 3 && !startsWithDoubleDash(argv[2]) && std::string(argv[2]) == "bivar") {
        arguments.emplace_back("--reml-bivar");
        int index = 3;
        if (index < argc && !startsWithDoubleDash(argv[index])) {
            if (index + 1 >= argc || startsWithDoubleDash(argv[index + 1])) {
                error = "greml bivar requires two traits";
                return false;
            }
            arguments.emplace_back(argv[index++]);
            arguments.emplace_back(argv[index++]);
            if (index < argc && !startsWithDoubleDash(argv[index])) {
                error = "greml bivar accepts only two traits";
                return false;
            }
        }
        return appendOptions(argc, argv, index,
                             {arguments, error,
                              "greml bivar accepts only two traits"});
    }

    arguments.emplace_back("--reml");
    return appendOptions(argc, argv, 2,
                         {arguments, error,
                          "greml does not take positional arguments"});
}

bool translateMlma(int argc, char* const argv[],
                   std::vector<std::string>& arguments, std::string& error) {
    arguments.emplace_back(argv[0]);
    if (argc >= 3 && !startsWithDoubleDash(argv[2]) && std::string(argv[2]) == "loco") {
        arguments.emplace_back("--mlma-loco");
        return appendOptions(argc, argv, 3,
                             {arguments, error,
                              "mlma loco does not take positional arguments"});
    }

    arguments.emplace_back("--mlma");
    return appendOptions(argc, argv, 2,
                         {arguments, error,
                          "mlma does not take positional arguments"});
}

bool translateHe(int argc, char* const argv[],
                 std::vector<std::string>& arguments, std::string& error) {
    arguments.emplace_back(argv[0]);
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        arguments.emplace_back("--HEreg");
        return appendOptions(argc, argv, 2,
                             {arguments, error,
                              "he does not take positional arguments"});
    }

    const std::string command(argv[2]);
    if (command != "bivar") {
        error = "unknown he subcommand '" + command + "'";
        return false;
    }

    arguments.emplace_back("--HEreg-bivar");
    int index = 3;
    if (index < argc && !startsWithDoubleDash(argv[index])) {
        if (index + 1 >= argc || startsWithDoubleDash(argv[index + 1])) {
            error = "he bivar requires two traits";
            return false;
        }
        arguments.emplace_back(argv[index++]);
        arguments.emplace_back(argv[index++]);
        if (index < argc && !startsWithDoubleDash(argv[index])) {
            error = "he bivar accepts only two traits";
            return false;
        }
    }
    return appendOptions(argc, argv, index,
                         {arguments, error, "he bivar accepts only two traits"});
}

bool translatePca(int argc, char* const argv[],
                  std::vector<std::string>& arguments, std::string& error) {
    arguments.emplace_back(argv[0]);
    arguments.emplace_back("--pca");
    int index = 2;
    if (index < argc && !startsWithDoubleDash(argv[index])) {
        arguments.emplace_back(argv[index++]);
        if (index < argc && !startsWithDoubleDash(argv[index])) {
            error = "pca accepts only one number of principal components";
            return false;
        }
    }
    return appendOptions(argc, argv, index,
                         {arguments, error,
                          "pca accepts only one number of principal components"});
}

bool translateValueCommand(const char* flag, int valueCount,
                           const char* requiredError, const char* extraError,
                           int argc, char* const argv[],
                           std::vector<std::string>& arguments,
                           std::string& error) {
    arguments.emplace_back(argv[0]);
    arguments.emplace_back(flag);
    int index = 2;
    for (int count = 0; count < valueCount; ++count) {
        if (index >= argc || startsWithDoubleDash(argv[index])) {
            error = requiredError;
            return false;
        }
        arguments.emplace_back(argv[index++]);
    }
    return appendOptions(argc, argv, index,
                         {arguments, error, extraError});
}

bool translateGwasAdjPc(int argc, char* const argv[],
                        std::vector<std::string>& arguments,
                        std::string& error) {
    const char* const requiredError =
        "gwas-adj-pc requires a PC file and a summary list file";
    if (argc < 4 || startsWithDoubleDash(argv[2]) || startsWithDoubleDash(argv[3])) {
        error = requiredError;
        return false;
    }
    arguments.emplace_back(argv[0]);
    arguments.emplace_back("--pc-loading");
    arguments.emplace_back(argv[2]);
    arguments.emplace_back("--gwas-adj-pc");
    arguments.emplace_back(argv[3]);
    return appendOptions(
        argc, argv, 4,
        {arguments, error,
         "gwas-adj-pc accepts only one PC file and one summary list file"});
}

bool translateErm(int argc, char* const argv[],
                  std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "erm requires an expression file";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "gz") {
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = "erm gz requires an expression file";
            return false;
        }
        arguments.emplace_back("--make-erm-gz");
        arguments.emplace_back("--efile");
        arguments.emplace_back(argv[3]);
        return appendOptions(argc, argv, 4,
                             {arguments, error,
                              "erm gz accepts only one expression file"});
    }
    if (command == "alg") {
        if (argc < 5 || startsWithDoubleDash(argv[3]) || startsWithDoubleDash(argv[4])) {
            error = "erm alg requires an algorithm and an expression file";
            return false;
        }
        arguments.emplace_back("--make-erm-alg");
        arguments.emplace_back(argv[3]);
        arguments.emplace_back("--efile");
        arguments.emplace_back(argv[4]);
        return appendOptions(
            argc, argv, 5,
            {arguments, error,
             "erm alg accepts only one algorithm and one expression file"});
    }

    arguments.emplace_back("--make-erm");
    arguments.emplace_back("--efile");
    arguments.emplace_back(argv[2]);
    return appendOptions(argc, argv, 3,
                         {arguments, error,
                          "erm accepts only one expression file"});
}

bool translateEcojo(int argc, char* const argv[],
                    std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "ecojo requires a subcommand: select <ma> or blup <ma> <lambda>";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "select") {
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = "ecojo select requires a summary file";
            return false;
        }
        arguments.emplace_back("--ecojo-slct");
        arguments.emplace_back("--ecojo");
        arguments.emplace_back(argv[3]);
        return appendOptions(argc, argv, 4,
                             {arguments, error,
                              "ecojo select accepts only one summary file"});
    }
    if (command == "blup") {
        if (argc < 5 || startsWithDoubleDash(argv[3]) || startsWithDoubleDash(argv[4])) {
            error = "ecojo blup requires a summary file and a lambda";
            return false;
        }
        arguments.emplace_back("--ecojo-blup");
        arguments.emplace_back(argv[4]);
        arguments.emplace_back("--ecojo");
        arguments.emplace_back(argv[3]);
        return appendOptions(
            argc, argv, 5,
            {arguments, error,
             "ecojo blup accepts only one summary file and one lambda"});
    }

    error = "unknown ecojo subcommand '" + command + "'";
    return false;
}

bool translateLd(int argc, char* const argv[],
                 std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "ld requires a subcommand: blocks <snplist>, prune <rsq>, "
                "score, score-multi <set-list>, score-region [size] or max-rsq";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "blocks" || command == "prune" || command == "score-multi") {
        const bool blocks = command == "blocks";
        const bool prune = command == "prune";
        const char* const flag = blocks ? "--ld" : (prune ? "--ld-pruning" : "--ld-score-multi");
        const char* const requiredError =
            blocks ? "ld blocks requires a SNP list file"
                   : (prune ? "ld prune requires a pruning r2 threshold"
                            : "ld score-multi requires a set list file");
        const char* const extraError =
            blocks ? "ld blocks accepts only one SNP list file"
                   : (prune ? "ld prune accepts only one pruning r2 threshold"
                            : "ld score-multi accepts only one set list file");
        if (argc < 4 || startsWithDoubleDash(argv[3])) {
            error = requiredError;
            return false;
        }
        arguments.emplace_back(flag);
        arguments.emplace_back(argv[3]);
        return appendOptions(argc, argv, 4, {arguments, error, extraError});
    }
    if (command == "score" || command == "max-rsq") {
        const bool score = command == "score";
        arguments.emplace_back(score ? "--ld-score" : "--ld-max-rsq");
        return appendOptions(
            argc, argv, 3,
            {arguments, error,
             score ? "ld score does not take positional arguments"
                   : "ld max-rsq does not take positional arguments"});
    }
    if (command == "score-region") {
        arguments.emplace_back("--ld-score-region");
        int index = 3;
        if (index < argc && !startsWithDoubleDash(argv[index])) {
            arguments.emplace_back(argv[index++]);
        }
        return appendOptions(
            argc, argv, index,
            {arguments, error, "ld score-region accepts only one region size"});
    }

    error = "unknown ld subcommand '" + command + "'";
    return false;
}

bool translateSimu(int argc, char* const argv[],
                   std::vector<std::string>& arguments, std::string& error) {
    if (argc < 3 || startsWithDoubleDash(argv[2])) {
        error = "simu requires a subcommand: qt or cc <cases> <controls>";
        return false;
    }

    const std::string command(argv[2]);
    arguments.emplace_back(argv[0]);
    if (command == "qt") {
        arguments.emplace_back("--simu-qt");
        return appendOptions(argc, argv, 3,
                             {arguments, error,
                              "simu qt does not take positional arguments"});
    }
    if (command == "cc") {
        if (argc < 5 || startsWithDoubleDash(argv[3]) || startsWithDoubleDash(argv[4])) {
            error = "simu cc requires the number of cases and controls";
            return false;
        }
        arguments.emplace_back("--simu-cc");
        arguments.emplace_back(argv[3]);
        arguments.emplace_back(argv[4]);
        return appendOptions(
            argc, argv, 5,
            {arguments, error,
             "simu cc accepts only the number of cases and controls"});
    }

    error = "unknown simu subcommand '" + command + "'";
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
        return translateGreml(argc, argv, arguments, error);
    }
    if (command == "mlma") {
        return translateMlma(argc, argv, arguments, error);
    }
    if (command == "cojo") {
        return translateCojo(argc, argv, arguments, error);
    }
    if (command == "fastbat") {
        return translateFastbat(argc, argv, arguments, error);
    }
    if (command == "he") {
        return translateHe(argc, argv, arguments, error);
    }
    if (command == "pca") {
        return translatePca(argc, argv, arguments, error);
    }
    if (command == "pc-loading") {
        return translateValueCommand(
            "--pc-loading", 1, "pc-loading requires a PC file",
            "pc-loading accepts only one PC file", argc, argv, arguments, error);
    }
    if (command == "project-loading") {
        return translateValueCommand(
            "--project-loading", 2,
            "project-loading requires a PC file and a PC count",
            "project-loading accepts only one PC file and one PC count", argc,
            argv, arguments, error);
    }
    if (command == "gwas-adj-pc") {
        return translateGwasAdjPc(argc, argv, arguments, error);
    }
    if (command == "fst") {
        std::string positionalError;
        return translateSimpleCommand(command.c_str(), "--fst", argc, argv,
                                      arguments, error, positionalError);
    }
    if (command == "paa") {
        return translateValueCommand(
            "--paa", 1, "paa requires an ancestral allele file",
            "paa accepts only one ancestral allele file", argc, argv, arguments,
            error);
    }
    if (command == "ibc") {
        std::string positionalError;
        return translateSimpleCommand(command.c_str(), "--ibc", argc, argv,
                                      arguments, error, positionalError);
    }
    if (command == "blup-snp") {
        return translateValueCommand(
            "--blup-snp", 1, "blup-snp requires an individual BLUP file",
            "blup-snp accepts only one individual BLUP file", argc, argv,
            arguments, error);
    }
    if (command == "ld") {
        return translateLd(argc, argv, arguments, error);
    }
    if (command == "gsmr") {
        return translateValueCommand(
            "--gsmr-file", 2,
            "gsmr requires an exposure list and an outcome list",
            "gsmr accepts only one exposure list and one outcome list", argc,
            argv, arguments, error);
    }
    if (command == "mtcojo") {
        return translateValueCommand(
            "--mtcojo-file", 1, "mtcojo requires a trait list file",
            "mtcojo accepts only one trait list file", argc, argv, arguments,
            error);
    }
    if (command == "ecojo") {
        return translateEcojo(argc, argv, arguments, error);
    }
    if (command == "erm") {
        return translateErm(argc, argv, arguments, error);
    }
    if (command == "simu") {
        return translateSimu(argc, argv, arguments, error);
    }
    return true;
}

} // namespace cli
