#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    failures++;
    return false;
}

cli::ParseResult parse(const cli::OptionRegistry& registry,
                       const std::vector<std::string>& arguments) {
    std::vector<char*> argv;
    argv.reserve(arguments.size() + 1);
    argv.push_back(const_cast<char*>("gcta64"));
    for (const std::string& argument : arguments) {
        argv.push_back(const_cast<char*>(argument.c_str()));
    }
    return cli::parse_command_line(registry, static_cast<int>(argv.size()),
                                   argv.data());
}

void test_catalog() {
    const std::vector<cli::OptionSpec>& all = cli::all_option_specs();
    check(all.size() == 293, "catalog: all spec count");

    cli::OptionRegistry combined(all);
    check(combined.specs().size() == 293, "catalog: unique flags");

    const cli::OptionRegistry& legacy = cli::legacy_option_registry();
    check(legacy.specs().size() == 178, "catalog: legacy spec count");

    const std::vector<std::string> v2_flags = cli::v2_supported_flags();
    check(v2_flags.size() == 147, "catalog: v2 flag count");

    const cli::OptionRegistry& v2 = cli::v2_option_registry();
    check(v2.specs().size() == 147, "catalog: v2 registry count");

    check(legacy.find("--bfile") != nullptr && v2.find("--bfile") != nullptr,
          "catalog: shared --bfile flag");
    check(v2.find("--fastGWA") != nullptr && legacy.find("--fastGWA") == nullptr,
          "catalog: v2-only --fastGWA flag");
    check(legacy.find("--cojo-file") != nullptr && v2.find("--cojo-file") == nullptr,
          "catalog: legacy-only --cojo-file flag");
    check(std::find(v2_flags.begin(), v2_flags.end(), "--fastGWA") != v2_flags.end(),
          "catalog: v2 flag list contains --fastGWA");

    for (const cli::OptionSpec& spec : v2.specs()) {
        check(spec.kind_ == cli::OptionValueKind::Opaque && spec.arity_ == cli::OptionArity::Any,
              "catalog: v2 spec is Opaque/Any for " + std::string(spec.flag_));
    }
}

void test_any_opaque_parsing() {
    const cli::OptionRegistry& v2 = cli::v2_option_registry();

    const cli::ParseResult empty = parse(v2, {"--fastGWA"});
    if (check(empty.options_.size() == 1, "catalog: Any zero occurrence count")) {
        check(empty.options_[0].values_.empty(),
              "catalog: Any accepts zero values");
    }

    const cli::ParseResult multiple =
        parse(v2, {"--fastGWA", "abc", "-1", "1.5", "--out", "x"});
    if (check(multiple.options_.size() == 2,
              "catalog: Any multiple occurrence count")) {
        const std::vector<std::string> expected{"abc", "-1", "1.5"};
        check(multiple.options_[0].values_ == expected,
              "catalog: Any preserves opaque values");
        check(multiple.options_[1].flag_ == "--out" && multiple.options_[1].values_ == std::vector<std::string>{"x"},
              "catalog: Any leaves the next flag");
    }

    const cli::ParseResult sentinel =
        parse(v2, {"--fastGWA", "abc", "gcta", "--out", "x"});
    if (check(sentinel.options_.size() == 1,
              "catalog: Any sentinel occurrence count")) {
        check(sentinel.options_[0].values_ == std::vector<std::string>{"abc"},
              "catalog: Any stops before the sentinel");
    }
}

} // namespace

int main() {
    test_catalog();
    test_any_opaque_parsing();

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option catalog checks passed" << std::endl;
    return 0;
}
