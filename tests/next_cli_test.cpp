// Unit tests for the root entry: grouped help, version line, retired-spelling
// hints and top-level command typo suggestions.

#include "cli/NextCli.h"

#include "infra/version.h"

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

void expect_contains(const std::string& text, const std::string& needle) {
    check(text.find(needle) != std::string::npos, "missing text: " + needle);
}

void expect_missing(const std::string& text, const std::string& needle) {
    check(text.find(needle) == std::string::npos, "unexpected text: " + needle);
}

std::string capture(void (*action)()) {
    std::ostringstream captured;
    std::streambuf* const previous = std::cout.rdbuf(captured.rdbuf());
    action();
    std::cout.rdbuf(previous);
    return captured.str();
}

std::string unknown_command_hint_for(const std::string& command,
                                     const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = {"gcta64"};
    tokens.insert(tokens.end(), arguments.begin(), arguments.end());
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::unknown_command_hint(command, static_cast<int>(argv.size()), argv.data());
}

void check_root_help() {
    const std::string help = capture(cli::print_root_help);
    expect_contains(help, "Usage: gcta64 <command> [options]");
    expect_contains(help, "cojo select|joint");
    expect_contains(help, "reml univariate");
    expect_contains(help, "erm --efile <expression-file>");
    expect_contains(help, "[--algorithm 1|2|3]");
    expect_contains(help, "[--output-format binary|gz]");
    expect_contains(help, "test-covar");
    expect_contains(help, "-h, --help");
    expect_contains(help, "-V, --version");
    expect_contains(help, "--config <file>");
    expect_contains(help, "INI/TOML configuration file");
    expect_contains(help, "Genotype data and relationship matrices:");
    expect_contains(help, "Association analysis:");
    expect_contains(help, "Heritability and variance components:");
    expect_contains(help, "Population genetics:");
    expect_contains(help, "Expression analysis:");
    expect_contains(help, "Mendelian randomization:");
    expect_contains(help, "Simulation:");
    expect_missing(help, "erm gz");
    expect_missing(help, "erm alg");
}

void check_version() {
    const std::string expected = std::string("gcta64 ") + GCTA_VERSION + "\n";
    check(capture(cli::print_version) == expected, "version line differs: " + expected);
}

void check_retired_flag_hints() {
    const std::string grm_hint =
        "\nHint: raw flag '--make-grm' was retired; use 'gcta64 grm build' "
        "(see 'gcta64 grm build --help').";
    check(unknown_command_hint_for("--bfile", {"--bfile", "toy", "--make-grm"}) == grm_hint,
          "retired --make-grm hint differs");
    check(unknown_command_hint_for("--make-grm", {"--make-grm"}) == grm_hint,
          "retired command-word hint differs");
    check(unknown_command_hint_for("--make-grm", {"--make-grm", "--pca"}) == grm_hint,
          "first retired command spelling should win");
    check(unknown_command_hint_for("greml", {"greml"}) ==
              "\nHint: raw flag 'greml' was retired; use 'gcta64 reml univariate' "
              "(see 'gcta64 reml univariate --help').",
          "retired greml hint differs");
    check(unknown_command_hint_for("fastBAT", {"fastBAT"}) ==
              "\nHint: raw flag 'fastBAT' was retired; use 'gcta64 fastbat gene' "
              "(see 'gcta64 fastbat gene --help').",
          "retired fastBAT hint differs");

    const std::string thread_hint = "\nHint: raw flag '--thread-num' was retired; use '--threads'.";
    check(unknown_command_hint_for("--thread-num", {"--thread-num", "1"}) == thread_hint,
          "retired --thread-num hint differs");
    check(unknown_command_hint_for("--bfile",
                                   {"--bfile", "toy", "--thread-num", "1", "--make-grm"}) ==
              grm_hint + thread_hint,
          "combined retired hints differ");
}

void check_typo_suggestions() {
    check(unknown_command_hint_for("fastgaw", {"fastgaw", "lr"}) ==
              "\nDid you mean 'gcta64 fastgwa'?",
          "fastgaw suggestion differs");
    check(unknown_command_hint_for("fastbatt", {"fastbatt", "gene"}) ==
              "\nDid you mean 'gcta64 fastbat'?",
          "fastbatt suggestion differs");
    check(unknown_command_hint_for("not-an-option", {"not-an-option"}).empty(),
          "not-an-option unexpectedly got a suggestion");
    check(unknown_command_hint_for("--out", {"--out"}).empty(),
          "raw flag unexpectedly got a typo suggestion");
    check(unknown_command_hint_for("", {""}).empty(), "empty command unexpectedly got a hint");
}

std::vector<char*> make_argv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) argv.push_back(token.data());
    return argv;
}

void check_config_without_command() {
    std::vector<std::string> tokens = {"gcta64", "--config", "cfg.toml"};
    std::vector<char*> argv = make_argv(tokens);
    check(cli::run_next(static_cast<int>(argv.size()), argv.data()) == 2,
          "--config without a command must exit 2");
}

} // namespace

int main() {
    check_root_help();
    check_version();
    check_retired_flag_hints();
    check_typo_suggestions();
    check_config_without_command();
    return failures == 0 ? 0 : 1;
}
