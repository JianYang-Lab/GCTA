#include "cli/EqtlCli.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;
std::string expression;
std::string correlation;
std::string summary;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
    return false;
}

cli::EqtlParseResult parse(std::vector<std::string> tokens) {
    std::vector<char*> argv;
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::parse_eqtl_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> erm_arguments() {
    return {"erm", "--efile", expression, "--out", "out"};
}

std::vector<std::string> select_arguments() {
    return {"ecojo", "select", summary, "--efile", expression, "--out", "out"};
}

std::vector<std::string> blup_arguments() {
    return {"ecojo", "blup", summary, "0.5", "--efile", expression, "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::EqtlParseResult result = parse(arguments);
    check(!result.should_run_ && result.exit_code_ == 2, label + ": expected usage exit 2");
    check(!result.error_message_.empty(), label + ": missing diagnostic");
}

void check_valid() {
    const cli::EqtlParseResult erm = parse(erm_arguments());
    if (check(erm.should_run_, "ERM defaults: " + erm.error_message_)) {
        check(erm.command_.action_ == cli::EqtlAction::Erm, "ERM action");
        check(erm.command_.erm_.algorithm_ == 1, "ERM algorithm default");
        check(erm.command_.erm_.output_binary_, "ERM binary default");
        check(erm.command_.erm_.expression_file_ == expression, "ERM expression mapping");
        check(erm.command_.runtime_.threads_ == 0, "ERM thread default");
    }
    const cli::EqtlParseResult erm_explicit = parse(extend(
        erm_arguments(), {"--algorithm", "3", "--output-format", "gz", "--threads", "4"}));
    if (check(erm_explicit.should_run_, "ERM explicit: " + erm_explicit.error_message_)) {
        check(erm_explicit.command_.erm_.algorithm_ == 3, "ERM algorithm mapping");
        check(!erm_explicit.command_.erm_.output_binary_, "ERM gz mapping");
        check(erm_explicit.command_.runtime_.threads_ == 4, "ERM thread mapping");
    }

    const cli::EqtlParseResult select = parse(select_arguments());
    if (check(select.should_run_, "select defaults: " + select.error_message_)) {
        check(select.command_.action_ == cli::EqtlAction::EcojoSelect, "select action");
        check(select.command_.ecojo_.action_ == EcojoAction::Select, "analysis select action");
        check(select.command_.ecojo_.p_cutoff_ == 5e-6, "p cutoff default");
        check(select.command_.ecojo_.collinear_ == 0.9, "collinearity default");
        check(select.command_.ecojo_.summary_file_ == summary, "summary positional");
    }
    const cli::EqtlParseResult select_explicit = parse(extend(
        select_arguments(), {"--p-cutoff", "0.01", "--collinearity", "0.95", "--threads", "4"}));
    if (check(select_explicit.should_run_, "select explicit: " + select_explicit.error_message_)) {
        check(select_explicit.command_.ecojo_.p_cutoff_ == 0.01, "p cutoff mapping");
        check(select_explicit.command_.ecojo_.collinear_ == 0.95, "collinearity mapping");
    }

    const cli::EqtlParseResult blup = parse(blup_arguments());
    if (check(blup.should_run_, "BLUP defaults: " + blup.error_message_)) {
        check(blup.command_.action_ == cli::EqtlAction::EcojoBlup, "BLUP action");
        check(blup.command_.ecojo_.action_ == EcojoAction::Blup, "analysis BLUP action");
        check(blup.command_.ecojo_.lambda_ == 0.5, "lambda positional");
    }
    const cli::EqtlParseResult correlation_blup = parse(
        {"ecojo", "blup", summary, "0.01", "--e-cor", correlation, "--out", "out"});
    check(correlation_blup.should_run_ && correlation_blup.command_.ecojo_.lambda_ == 0.01,
          "correlation BLUP: " + correlation_blup.error_message_);
}

void check_errors() {
    expect_error("ERM missing expression", {"erm", "--out", "out"});
    expect_error("ERM missing out", {"erm", "--efile", expression});
    expect_error("ERM algorithm low", extend(erm_arguments(), {"--algorithm", "0"}));
    expect_error("ERM algorithm high", extend(erm_arguments(), {"--algorithm", "4"}));
    expect_error("ERM format", extend(erm_arguments(), {"--output-format", "text"}));
    expect_error("ERM legacy trigger", extend(erm_arguments(), {"--make-erm"}));
    expect_error("ERM legacy gz trigger", extend(erm_arguments(), {"--make-erm-gz"}));
    expect_error("ERM legacy algorithm trigger", extend(erm_arguments(), {"--make-erm-alg", "2"}));
    expect_error("ERM threads", extend(erm_arguments(), {"--threads", "0"}));

    expect_error("ecojo no action", {"ecojo"});
    expect_error("ecojo unknown action", {"ecojo", "joint", summary, "--efile", expression, "--out", "out"});
    expect_error("select missing summary", {"ecojo", "select", "--efile", expression, "--out", "out"});
    expect_error("select missing expression", {"ecojo", "select", summary, "--out", "out"});
    expect_error("select correlation only", {"ecojo", "select", summary, "--e-cor", correlation, "--out", "out"});
    expect_error("both expression inputs", extend(select_arguments(), {"--e-cor", correlation}));
    expect_error("select p zero", extend(select_arguments(), {"--p-cutoff", "0"}));
    expect_error("select p high", extend(select_arguments(), {"--p-cutoff", "0.051"}));
    expect_error("select collinearity low", extend(select_arguments(), {"--collinearity", "0.009"}));
    expect_error("select collinearity high", extend(select_arguments(), {"--collinearity", "1.01"}));
    expect_error("select legacy trigger", extend(select_arguments(), {"--ecojo-slct"}));
    expect_error("select legacy summary", extend(select_arguments(), {"--ecojo", summary}));
    expect_error("select legacy p", extend(select_arguments(), {"--ecojo-p", "0.01"}));
    expect_error("select legacy collinearity", extend(select_arguments(), {"--ecojo-collinear", "0.9"}));

    expect_error("BLUP missing lambda", {"ecojo", "blup", summary, "--efile", expression, "--out", "out"});
    expect_error("BLUP lambda low", {"ecojo", "blup", summary, "0.009", "--efile", expression, "--out", "out"});
    expect_error("BLUP lambda high", {"ecojo", "blup", summary, "0.991", "--efile", expression, "--out", "out"});
    expect_error("BLUP select-only p", extend(blup_arguments(), {"--p-cutoff", "0.01"}));
    expect_error("BLUP select-only collinearity", extend(blup_arguments(), {"--collinearity", "0.9"}));
    expect_error("BLUP legacy trigger", extend(blup_arguments(), {"--ecojo-blup", "0.5"}));

    expect_error("p NaN", extend(select_arguments(), {"--p-cutoff", "nan"}));
    expect_error("p infinity", extend(select_arguments(), {"--p-cutoff", "inf"}));
    expect_error("collinearity NaN", extend(select_arguments(), {"--collinearity", "nan"}));
    expect_error("collinearity infinity", extend(select_arguments(), {"--collinearity", "inf"}));
    expect_error("p overflow", extend(select_arguments(), {"--p-cutoff", "1e999"}));
    expect_error("lambda NaN", {"ecojo", "blup", summary, "nan", "--efile", expression, "--out", "out"});
    expect_error("lambda infinity", {"ecojo", "blup", summary, "inf", "--efile", expression, "--out", "out"});
    expect_error("lambda negative infinity", {"ecojo", "blup", summary, "-inf", "--efile", expression, "--out", "out"});
    expect_error("unknown command", {"unknown", "--help"});
    expect_error("empty argv", {});
}

void check_help() {
    for (const std::vector<std::string>& arguments : {std::vector<std::string>{"erm", "--help"},
                                                      std::vector<std::string>{"ecojo", "--help"},
                                                      std::vector<std::string>{"ecojo", "select", "--help"},
                                                      std::vector<std::string>{"ecojo", "blup", "--help"}}) {
        const cli::EqtlParseResult result = parse(arguments);
        check(!result.should_run_ && result.exit_code_ == 0, "help exit 0");
        check(!result.help_text_.empty(), "help text");
    }
    const cli::EqtlParseResult root = parse({"ecojo", "-h"});
    check(root.help_text_.find("select") != std::string::npos, "ecojo select help");
    check(root.help_text_.find("blup") != std::string::npos, "ecojo BLUP help");
}

} // namespace

int main() {
    const std::filesystem::path directory = "eqtl_cli_test_files";
    std::filesystem::create_directories(directory);
    auto write = [&](const std::string& name) {
        const std::filesystem::path path = directory / name;
        std::ofstream(path) << "fixture\n";
        return path.string();
    };
    expression = write("expression.txt");
    correlation = write("correlation.txt");
    summary = write("summary.txt");

    check_valid();
    check_errors();
    check_help();
    std::filesystem::remove_all(directory);
    if (failures != 0) return 1;
    std::cout << "eQTL CLI parser checks passed\n";
    return 0;
}
