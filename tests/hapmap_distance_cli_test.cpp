#include "cli/HapmapDistanceCli.h"

#include <iostream>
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

cli::HapmapDistanceParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv;
    for (std::string& token : tokens) argv.push_back(token.data());
    return cli::parse_hapmap_distance_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> base_arguments() {
    return {"hapmap-distance", "map_", "--bfile", "data", "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::HapmapDistanceParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly runnable");
    check(result.exit_code_ == 2, label + ": expected exit 2");
    check(!result.error_message_.empty(), label + ": empty error");
    check(result.help_text_.empty(), label + ": unexpected help");
}

void check_defaults() {
    const cli::HapmapDistanceParseResult result = parse(base_arguments());
    if (!check(result.should_run_, "defaults: " + result.error_message_)) return;
    check(result.command_.map_prefix_ == "map_", "map prefix");
    check(result.command_.input_.bfile_ == "data", "bfile");
    check(result.command_.input_.autosome_num_ == 22, "autosome count default");
    check(result.command_.runtime_.out_ == "out", "out");
    check(result.command_.runtime_.threads_ == 0, "threads default");
}

void check_explicit() {
    const cli::HapmapDistanceParseResult result =
        parse(extend(base_arguments(), {"--autosome-num", "2", "--threads", "4"}));
    check(result.should_run_, "explicit: " + result.error_message_);
    check(result.command_.input_.autosome_num_ == 2, "explicit autosome count");
    check(result.command_.runtime_.threads_ == 4, "explicit threads");
}

void check_errors() {
    expect_usage_error("missing map", {"hapmap-distance", "--bfile", "data", "--out", "out"});
    expect_usage_error("missing bfile", {"hapmap-distance", "map_", "--out", "out"});
    expect_usage_error("missing out", {"hapmap-distance", "map_", "--bfile", "data"});
    expect_usage_error("extra positional", extend(base_arguments(), {"extra"}));
    expect_usage_error("autosome zero", extend(base_arguments(), {"--autosome-num", "0"}));
    expect_usage_error("autosome high", extend(base_arguments(), {"--autosome-num", "101"}));
    expect_usage_error("autosome text", extend(base_arguments(), {"--autosome-num", "abc"}));
    expect_usage_error("threads zero", extend(base_arguments(), {"--threads", "0"}));
    expect_usage_error("threads high", extend(base_arguments(), {"--threads", "1001"}));
    expect_usage_error("mbfile rejected", extend(base_arguments(), {"--mbfile", "list"}));
    expect_usage_error("dosage rejected", extend(base_arguments(), {"--dosage-mach", "dose", "info"}));
    expect_usage_error("filter rejected", extend(base_arguments(), {"--extract", "snps"}));
    expect_usage_error("legacy flag rejected", extend(base_arguments(), {"--hapmap-genet-dst", "map_"}));
}

void check_help() {
    for (const std::string& flag : {"--help", "-h"}) {
        const cli::HapmapDistanceParseResult result = parse({"hapmap-distance", flag});
        check(!result.should_run_ && result.exit_code_ == 0, "help exit 0");
        check(result.help_text_.find("map-prefix") != std::string::npos, "help mentions map prefix");
        check(result.help_text_.find("--bfile") != std::string::npos, "help mentions bfile");
    }
}

} // namespace

int main() {
    check_defaults();
    check_explicit();
    check_errors();
    check_help();
    if (failures != 0) {
        std::cerr << failures << " hapmap-distance CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "hapmap-distance CLI parser checks passed" << std::endl;
    return 0;
}
