// Unit tests for the root entry: grouped help, version line, retired-spelling
// hints and top-level command typo suggestions.

#include "cli/LegacyTranslator.h"
#include "cli/NextCli.h"

#include "infra/version.h"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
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
    std::vector<std::string> tokens = {"gcta"};
    tokens.insert(tokens.end(), arguments.begin(), arguments.end());
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::unknown_command_hint(command, static_cast<int>(argv.size()), argv.data());
}

void check_root_help() {
    const std::string help = capture(cli::print_root_help);
    expect_contains(help, "Usage: gcta <command> [options]");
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

std::vector<std::string> split_words(const std::string& text) {
    std::istringstream input(text);
    std::vector<std::string> words;
    std::string word;
    while (input >> word) words.push_back(word);
    return words;
}

void expect_wrapped_lines(const std::string& body) {
    std::istringstream input(body);
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        check(line.size() <= 80 && line.compare(0, 2, "  ") == 0 &&
                  line.substr(2).find("  ") == std::string::npos,
              "help flag line has wrong indent, spacing or width: " + line);
    }
}

void check_root_help_flag_sections() {
    const std::string legacy_note =
        "Legacy raw --flag invocations (e.g., 'gcta --bfile data --make-grm --out out')\n"
        "are also accepted and translated to the equivalent subcommand automatically.";
    const std::string raw_heading = "Legacy raw flags:\n";
    const std::string noop_heading = "Compatibility no-ops (accepted and ignored):\n";
    const std::string doc_line =
        "See https://yanglab.westlake.edu.cn/software/gcta/ for the full documentation.\n";
    const std::string help = capture(cli::print_root_help);
    check(help == capture(cli::print_root_help), "consecutive root help outputs differ");

    const std::size_t note_pos = help.find(legacy_note);
    const std::size_t raw_pos = help.find(raw_heading);
    const std::size_t noop_pos = help.find(noop_heading);
    const std::size_t doc_pos = help.find(doc_line);
    if (!check(note_pos != std::string::npos && raw_pos != std::string::npos &&
                   noop_pos != std::string::npos && doc_pos != std::string::npos,
               "root help is missing one of the legacy sections or documentation URL")) {
        return;
    }
    check(note_pos < raw_pos && raw_pos < noop_pos && noop_pos < doc_pos,
          "legacy raw/no-op sections or documentation URL are out of order");
    const std::string note_to_raw_gap = help.substr(note_pos + legacy_note.size(), raw_pos - note_pos - legacy_note.size());
    check(note_to_raw_gap == "\n\n" || note_to_raw_gap == "\033[0m\n\n",
          "raw legacy flag section must immediately follow the legacy note");
    check(help.find(raw_heading, raw_pos + 1) == std::string::npos,
          "raw legacy flag heading appears more than once");
    check(help.find(noop_heading, noop_pos + 1) == std::string::npos,
          "compatibility no-op heading appears more than once");

    const std::string raw_body = help.substr(raw_pos + raw_heading.size(), noop_pos - raw_pos - raw_heading.size());
    const std::string noop_body = help.substr(noop_pos + noop_heading.size(), doc_pos - noop_pos - noop_heading.size());
    expect_wrapped_lines(raw_body);
    expect_wrapped_lines(noop_body);

    const std::vector<std::string> raw_tokens = split_words(raw_body);
    const std::vector<std::string> noop_tokens = split_words(noop_body);
    const std::vector<std::string_view>& raw_view = cli::legacy_raw_flags();
    const std::vector<std::string_view>& noop_view = cli::legacy_compatibility_noop_flags();
    const std::vector<std::string> expected_raw(raw_view.begin(), raw_view.end());
    const std::vector<std::string> expected_noops(noop_view.begin(), noop_view.end());
    check(raw_tokens == expected_raw, "root help raw flag tokens differ from exported view");
    check(noop_tokens == expected_noops, "root help no-op tokens differ from exported view");
    check(raw_tokens.size() == 277 && noop_tokens.size() == 11,
          "root help legacy flag section counts differ");
    check(std::find(raw_tokens.begin(), raw_tokens.end(), "--fastGWA") == raw_tokens.end() &&
              std::find(raw_tokens.begin(), raw_tokens.end(), "--fastGWA-lr") != raw_tokens.end() &&
              std::find(raw_tokens.begin(), raw_tokens.end(), "--HEreg") != raw_tokens.end() &&
              std::find(raw_tokens.begin(), raw_tokens.end(), "--dosage") == raw_tokens.end(),
          "root help exact-token check failed for special-case spellings");
}

void check_version() {
    const std::string expected = std::string("gcta ") + GCTA_VERSION + "\n";
    check(capture(cli::print_version) == expected, "version line differs: " + expected);
}

void check_retired_flag_hints() {
    const std::string grm_hint =
        "\nHint: raw flag '--make-grm' was retired; use 'gcta grm build' "
        "(see 'gcta grm build --help').";
    check(unknown_command_hint_for("--bfile", {"--bfile", "toy", "--make-grm"}) == grm_hint,
          "retired --make-grm hint differs");
    check(unknown_command_hint_for("--make-grm", {"--make-grm"}) == grm_hint,
          "retired command-word hint differs");
    check(unknown_command_hint_for("--make-grm", {"--make-grm", "--pca"}) == grm_hint,
          "first retired command spelling should win");
    check(unknown_command_hint_for("greml", {"greml"}) ==
              "\nHint: raw flag 'greml' was retired; use 'gcta reml univariate' "
              "(see 'gcta reml univariate --help').",
          "retired greml hint differs");
    check(unknown_command_hint_for("fastBAT", {"fastBAT"}) ==
              "\nHint: raw flag 'fastBAT' was retired; use 'gcta fastbat gene' "
              "(see 'gcta fastbat gene --help').",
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
              "\nDid you mean 'gcta fastgwa'?",
          "fastgaw suggestion differs");
    check(unknown_command_hint_for("fastbatt", {"fastbatt", "gene"}) ==
              "\nDid you mean 'gcta fastbat'?",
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
    std::vector<std::string> tokens = {"gcta", "--config", "cfg.toml"};
    std::vector<char*> argv = make_argv(tokens);
    check(cli::run_next(static_cast<int>(argv.size()), argv.data()) == 2,
          "--config without a command must exit 2");
}

} // namespace

int main() {
    check_root_help();
    check_root_help_flag_sections();
    check_version();
    check_retired_flag_hints();
    check_typo_suggestions();
    check_config_without_command();
    return failures == 0 ? 0 : 1;
}
