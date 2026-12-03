#include "cli/LegacyOptionSpec.h"
#include "cli/OptionSpec.h"
#include "cli/Subcommand.h"

#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;
int cases = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

std::vector<char*> makeArgv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

struct Leaf {
    const char* label;
    std::vector<std::string> words;
    std::vector<std::string> positionals;
    std::vector<std::string> canonical;
    // Tokens that must be rejected as a stray positional after the required
    // positionals, including one optional positional where the command has one.
    std::vector<std::string> strayTokens;
    // True when the command consumes a positional, so the literal "gcta" is an
    // ordinary value rather than a sentinel.
    bool sentinelIsValue = false;
};

const std::vector<Leaf>& leaves() {
    static const std::vector<Leaf> table = {
        {"make-grm", {"make-grm"}, {}, {"--make-grm"}, {"stray"}, false},
        {"greml", {"greml"}, {}, {"--reml"}, {"stray"}, false},
        {"greml bivar",
         {"greml", "bivar"},
         {},
         {"--reml-bivar"},
         {"stray"},
         false},
        {"mlma", {"mlma"}, {}, {"--mlma"}, {"stray"}, false},
        {"mlma loco", {"mlma", "loco"}, {}, {"--mlma-loco"}, {"stray"}, false},
        {"he", {"he"}, {}, {"--HEreg"}, {"stray"}, false},
        {"he bivar",
         {"he", "bivar"},
         {},
         {"--HEreg-bivar"},
         {"stray"},
         false},
        {"pca", {"pca"}, {}, {"--pca"}, {"10", "stray"}, true},
        {"pc-loading",
         {"pc-loading"},
         {"pcs"},
         {"--pc-loading", "pcs"},
         {"pcs", "stray"},
         true},
        {"project-loading",
         {"project-loading"},
         {"weights", "2"},
         {"--project-loading", "weights", "2"},
         {"weights", "2", "stray"},
         true},
        {"gwas-adj-pc",
         {"gwas-adj-pc"},
         {"pcs", "list"},
         {"--pc-loading", "pcs", "--gwas-adj-pc", "list"},
         {"pcs", "list", "stray"},
         true},
        {"fst", {"fst"}, {}, {"--fst"}, {"stray"}, false},
        {"paa",
         {"paa"},
         {"ancestral"},
         {"--paa", "ancestral"},
         {"ancestral", "stray"},
         true},
        {"ibc", {"ibc"}, {}, {"--ibc"}, {"stray"}, false},
        {"blup-snp",
         {"blup-snp"},
         {"individual"},
         {"--blup-snp", "individual"},
         {"individual", "stray"},
         true},
        {"ld blocks",
         {"ld", "blocks"},
         {"targets"},
         {"--ld", "targets"},
         {"targets", "stray"},
         true},
        {"ld prune",
         {"ld", "prune"},
         {"0.5"},
         {"--ld-pruning", "0.5"},
         {"0.5", "stray"},
         true},
        {"ld score", {"ld", "score"}, {}, {"--ld-score"}, {"stray"}, false},
        {"ld score-multi",
         {"ld", "score-multi"},
         {"sets"},
         {"--ld-score-multi", "sets"},
         {"sets", "stray"},
         true},
        {"ld score-region",
         {"ld", "score-region"},
         {},
         {"--ld-score-region"},
         {"10", "stray"},
         true},
        {"ld max-rsq",
         {"ld", "max-rsq"},
         {},
         {"--ld-max-rsq"},
         {"stray"},
         false},
        {"gsmr",
         {"gsmr"},
         {"exposures", "outcomes"},
         {"--gsmr-file", "exposures", "outcomes"},
         {"exposures", "outcomes", "stray"},
         true},
        {"mtcojo",
         {"mtcojo"},
         {"traits"},
         {"--mtcojo-file", "traits"},
         {"traits", "stray"},
         true},
        {"ecojo select",
         {"ecojo", "select"},
         {"summary"},
         {"--ecojo-slct", "--ecojo", "summary"},
         {"summary", "stray"},
         true},
        {"ecojo blup",
         {"ecojo", "blup"},
         {"summary", "0.5"},
         {"--ecojo-blup", "0.5", "--ecojo", "summary"},
         {"summary", "0.5", "stray"},
         true},
        {"erm",
         {"erm"},
         {"expression"},
         {"--make-erm", "--efile", "expression"},
         {"expression", "stray"},
         true},
        {"erm gz",
         {"erm", "gz"},
         {"expression"},
         {"--make-erm-gz", "--efile", "expression"},
         {"expression", "stray"},
         true},
        {"erm alg",
         {"erm", "alg"},
         {"2", "expression"},
         {"--make-erm-alg", "2", "--efile", "expression"},
         {"2", "expression", "stray"},
         true},
        {"simu qt", {"simu", "qt"}, {}, {"--simu-qt"}, {"stray"}, false},
        {"simu cc",
         {"simu", "cc"},
         {"20", "30"},
         {"--simu-cc", "20", "30"},
         {"20", "30", "stray"},
         true},
        {"cojo select", {"cojo", "select"}, {}, {"--cojo-slct"}, {"stray"}, false},
        {"cojo joint",
         {"cojo", "joint"},
         {},
         {"--cojo-joint"},
         {"stray"},
         false},
        {"cojo cond",
         {"cojo", "cond"},
         {"given"},
         {"--cojo-cond", "given"},
         {"given", "stray"},
         true},
        {"cojo sblup",
         {"cojo", "sblup"},
         {"1"},
         {"--cojo-sblup", "1"},
         {"1", "stray"},
         true},
        {"fastbat gene",
         {"fastbat", "gene"},
         {"meta", "genes"},
         {"--fastBAT", "meta", "--fastBAT-gene-list", "genes"},
         {"meta", "genes", "stray"},
         true},
        {"fastbat set",
         {"fastbat", "set"},
         {"meta", "sets"},
         {"--fastBAT", "meta", "--fastBAT-set-list", "sets"},
         {"meta", "sets", "stray"},
         true},
        {"fastbat segment",
         {"fastbat", "segment"},
         {"meta"},
         {"--fastBAT", "meta", "--fastBAT-seg"},
         {"meta", "10", "stray"},
         true},
    };
    return table;
}

std::size_t valueCount(cli::OptionArity arity) {
    switch (arity) {
    case cli::OptionArity::Zero:
        return 0;
    case cli::OptionArity::One:
    case cli::OptionArity::OneOrMore:
    case cli::OptionArity::Any:
        return 1;
    case cli::OptionArity::Two:
    case cli::OptionArity::OneOrTwo:
    case cli::OptionArity::ZeroOrAtLeastTwo:
        return 2;
    case cli::OptionArity::Three:
        return 3;
    case cli::OptionArity::OptionalOne:
        return 1;
    }
    return 0;
}

std::vector<std::string> inputTokens(const std::vector<std::string>& words,
                                     const std::vector<std::string>& tail) {
    std::vector<std::string> tokens = {"gcta64"};
    tokens.insert(tokens.end(), words.begin(), words.end());
    tokens.insert(tokens.end(), tail.begin(), tail.end());
    return tokens;
}

std::vector<std::string> inputTokens(const Leaf& leaf,
                                     const std::vector<std::string>& tail) {
    std::vector<std::string> positionals = leaf.positionals;
    positionals.insert(positionals.end(), tail.begin(), tail.end());
    return inputTokens(leaf.words, positionals);
}

void replaceLast(std::vector<std::string>& tokens, const std::string& from,
                 const std::string& to) {
    for (std::size_t index = tokens.size(); index > 0; --index) {
        if (tokens[index - 1] == from) {
            tokens[index - 1] = to;
            return;
        }
    }
}

std::vector<std::string> expectedTokens(const Leaf& leaf,
                                        const std::vector<std::string>& tail) {
    std::vector<std::string> expected = {"gcta64"};
    expected.insert(expected.end(), leaf.canonical.begin(), leaf.canonical.end());
    expected.insert(expected.end(), tail.begin(), tail.end());
    return expected;
}

std::vector<std::string> directTokens(const std::vector<std::string>& head) {
    std::vector<std::string> tokens = {"gcta64"};
    tokens.insert(tokens.end(), head.begin(), head.end());
    return tokens;
}

void expectSuccess(const std::string& label,
                   const std::vector<std::string>& input,
                   const std::vector<std::string>& expected) {
    ++cases;
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = makeArgv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translateSubcommand(
        static_cast<int>(argv.size()), argv.data(), arguments, error);
    if (!check(translated, label + " unexpectedly failed: " + error)) return;
    check(error.empty(), label + " returned an error: " + error);
    if (!check(arguments == expected, label + " produced the wrong arguments")) {
        std::cerr << "  expected:";
        for (const std::string& token : expected) std::cerr << " " << token;
        std::cerr << "\n  actual:  ";
        for (const std::string& token : arguments) std::cerr << " " << token;
        std::cerr << std::endl;
    }
}

void expectError(const std::string& label,
                 const std::vector<std::string>& input) {
    ++cases;
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = makeArgv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translateSubcommand(
        static_cast<int>(argv.size()), argv.data(), arguments, error);
    check(!translated, label + " unexpectedly succeeded");
    check(!error.empty(), label + " failed without a diagnostic");
}

std::vector<std::string> flagValues(std::size_t count) {
    std::vector<std::string> values;
    for (std::size_t index = 0; index < count; ++index) {
        values.emplace_back(std::to_string(index + 1));
    }
    return values;
}

} // namespace

int main() {
    const std::vector<cli::OptionSpec>& specs = cli::allOptionSpecs();

    for (const Leaf& leaf : leaves()) {
        for (const cli::OptionSpec& spec : specs) {
            const std::string flag(spec.flag);
            std::vector<std::string> tail = {flag};
            const std::vector<std::string> values =
                flagValues(valueCount(spec.arity));
            tail.insert(tail.end(), values.begin(), values.end());
            expectSuccess(std::string("flag ") + flag + " after " + leaf.label,
                          inputTokens(leaf, tail), expectedTokens(leaf, tail));
        }

        // A bare token after the positionals is never accepted.
        expectError(std::string("bare positional after ") + leaf.label,
                    inputTokens(leaf, leaf.strayTokens));

        // The legacy sentinel is an ordinary value inside a subcommand.
        if (leaf.sentinelIsValue) {
            std::vector<std::string> sentinelPositionals = leaf.positionals;
            if (sentinelPositionals.empty()) {
                sentinelPositionals.emplace_back("gcta");
            } else {
                sentinelPositionals.back() = "gcta";
            }
            std::vector<std::string> sentinelCanonical = leaf.canonical;
            if (leaf.positionals.empty()) {
                sentinelCanonical.emplace_back("gcta");
            } else {
                replaceLast(sentinelCanonical, leaf.positionals.back(), "gcta");
            }
            expectSuccess(std::string("sentinel positional after ") + leaf.label,
                          inputTokens(leaf.words, sentinelPositionals),
                          directTokens(sentinelCanonical));
        } else {
            expectError(std::string("sentinel positional after ") + leaf.label,
                        inputTokens(leaf.words, {"gcta"}));
        }
        expectSuccess(std::string("sentinel value after ") + leaf.label,
                      inputTokens(leaf, {"--out", "gcta"}),
                      expectedTokens(leaf, {"--out", "gcta"}));
    }

    // A flag that is absent from the catalog keeps its values untouched.
    for (const Leaf& leaf : leaves()) {
        const std::vector<std::string> tail = {"--unknown-flag", "alpha", "beta"};
        expectSuccess(std::string("unknown flag after ") + leaf.label,
                      inputTokens(leaf, tail), expectedTokens(leaf, tail));
    }

    if (failures != 0) {
        std::cerr << failures << " failure(s) in " << cases << " cases"
                  << std::endl;
        return 1;
    }
    std::cout << "Passed " << cases << " subcommand matrix cases ("
              << leaves().size() << " leaves, " << specs.size() << " flags)"
              << std::endl;
    return 0;
}
