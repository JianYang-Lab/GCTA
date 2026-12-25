// Unit tests for the command-word guards of the variance runners. The reml, he
// and blup-snp runners refuse a missing or foreign command word with exit code
// 2 before they parse, open a log or touch data; the router in NextCli.cpp
// forwards only a matching command word, so the guards are reachable through
// direct calls alone.

#include "cli/BlupSnpCli.h"
#include "cli/HeCli.h"
#include "cli/RemlCli.h"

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

using Runner = int (*)(int, char*[]);

// argv as the router passes it: the program name, then the command word.
int run_with_tokens(Runner runner, const std::vector<std::string>& tokens) {
    std::vector<std::string> mutable_tokens = tokens;
    std::vector<char*> argv;
    for (std::string& token : mutable_tokens) argv.push_back(token.data());
    return runner(static_cast<int>(argv.size()), argv.data());
}

// Both guard conditions: no command word at all, and a foreign one.
void check_guard(const std::string& label, Runner runner, const std::string& foreign_command) {
    check(run_with_tokens(runner, {"gcta"}) == 2, label + ": a missing command word must exit 2");
    check(run_with_tokens(runner, {"gcta", foreign_command}) == 2,
          label + ": a foreign command word must exit 2");
}

} // namespace

int main() {
    check_guard("reml", cli::run_next_reml, "he");
    check_guard("he", cli::run_next_he, "reml");
    check_guard("blup-snp", cli::run_next_blup_snp, "reml");

    if (failures != 0) {
        std::cerr << failures << " variance runner guard check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "variance runner guard checks passed" << std::endl;
    return 0;
}
