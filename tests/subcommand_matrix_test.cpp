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

std::vector<char*> make_argv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

struct Leaf {
    const char* label_;
    std::vector<std::string> words_;
    std::vector<std::string> positionals_;
    std::vector<std::string> canonical_;
    // Tokens that must be rejected as a stray positional after the required
    // positionals, including one optional positional where the command has one.
    std::vector<std::string> stray_tokens_;
    // True when the command consumes a positional, so the literal "gcta" is an
    // ordinary value rather than a sentinel.
    bool sentinel_is_value_ = false;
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

std::size_t value_count(cli::OptionArity arity) {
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

std::vector<std::string> input_tokens(const std::vector<std::string>& words,
                                      const std::vector<std::string>& tail) {
    std::vector<std::string> tokens = {"gcta64"};
    tokens.insert(tokens.end(), words.begin(), words.end());
    tokens.insert(tokens.end(), tail.begin(), tail.end());
    return tokens;
}

std::vector<std::string> input_tokens(const Leaf& leaf,
                                      const std::vector<std::string>& tail) {
    std::vector<std::string> positionals = leaf.positionals_;
    positionals.insert(positionals.end(), tail.begin(), tail.end());
    return input_tokens(leaf.words_, positionals);
}

void replace_last(std::vector<std::string>& tokens, const std::string& from,
                  const std::string& to) {
    for (std::size_t index = tokens.size(); index > 0; --index) {
        if (tokens[index - 1] == from) {
            tokens[index - 1] = to;
            return;
        }
    }
}

std::vector<std::string> expected_tokens(const Leaf& leaf,
                                         const std::vector<std::string>& tail) {
    std::vector<std::string> expected = {"gcta64"};
    expected.insert(expected.end(), leaf.canonical_.begin(), leaf.canonical_.end());
    expected.insert(expected.end(), tail.begin(), tail.end());
    return expected;
}

std::vector<std::string> direct_tokens(const std::vector<std::string>& head) {
    std::vector<std::string> tokens = {"gcta64"};
    tokens.insert(tokens.end(), head.begin(), head.end());
    return tokens;
}

void expect_success(const std::string& label,
                    const std::vector<std::string>& input,
                    const std::vector<std::string>& expected) {
    ++cases;
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = make_argv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translate_subcommand(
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

void expect_error(const std::string& label,
                  const std::vector<std::string>& input) {
    ++cases;
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = make_argv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translate_subcommand(
        static_cast<int>(argv.size()), argv.data(), arguments, error);
    check(!translated, label + " unexpectedly succeeded");
    check(!error.empty(), label + " failed without a diagnostic");
}

std::vector<std::string> flag_values(std::size_t count) {
    std::vector<std::string> values;
    for (std::size_t index = 0; index < count; ++index) {
        values.emplace_back(std::to_string(index + 1));
    }
    return values;
}

} // namespace

int main() {
    const std::vector<cli::OptionSpec>& specs = cli::all_option_specs();

    for (const Leaf& leaf : leaves()) {
        for (const cli::OptionSpec& spec : specs) {
            const std::string flag(spec.flag_);
            std::vector<std::string> tail = {flag};
            const std::vector<std::string> values =
                flag_values(value_count(spec.arity_));
            tail.insert(tail.end(), values.begin(), values.end());
            expect_success(std::string("flag ") + flag + " after " + leaf.label_,
                           input_tokens(leaf, tail), expected_tokens(leaf, tail));
        }

        // A bare token after the positionals is never accepted.
        expect_error(std::string("bare positional after ") + leaf.label_,
                     input_tokens(leaf, leaf.stray_tokens_));

        // The legacy sentinel is an ordinary value inside a subcommand.
        if (leaf.sentinel_is_value_) {
            std::vector<std::string> sentinel_positionals = leaf.positionals_;
            if (sentinel_positionals.empty()) {
                sentinel_positionals.emplace_back("gcta");
            } else {
                sentinel_positionals.back() = "gcta";
            }
            std::vector<std::string> sentinel_canonical = leaf.canonical_;
            if (leaf.positionals_.empty()) {
                sentinel_canonical.emplace_back("gcta");
            } else {
                replace_last(sentinel_canonical, leaf.positionals_.back(), "gcta");
            }
            expect_success(std::string("sentinel positional after ") + leaf.label_,
                           input_tokens(leaf.words_, sentinel_positionals),
                           direct_tokens(sentinel_canonical));
        } else {
            expect_error(std::string("sentinel positional after ") + leaf.label_,
                         input_tokens(leaf.words_, {"gcta"}));
        }
        expect_success(std::string("sentinel value after ") + leaf.label_,
                       input_tokens(leaf, {"--out", "gcta"}),
                       expected_tokens(leaf, {"--out", "gcta"}));
    }

    // A flag that is absent from the catalog keeps its values untouched.
    for (const Leaf& leaf : leaves()) {
        const std::vector<std::string> tail = {"--unknown-flag", "alpha", "beta"};
        expect_success(std::string("unknown flag after ") + leaf.label_,
                       input_tokens(leaf, tail), expected_tokens(leaf, tail));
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
