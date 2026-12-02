#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    failures++;
    return false;
}

cli::ParseResult parse(const cli::OptionRegistry &registry,
                       const std::vector<std::string> &arguments) {
    std::vector<char *> argv;
    argv.reserve(arguments.size() + 1);
    argv.push_back(const_cast<char *>("gcta64"));
    for(const std::string &argument : arguments) {
        argv.push_back(const_cast<char *>(argument.c_str()));
    }
    return cli::parseCommandLine(registry, static_cast<int>(argv.size()),
                                 argv.data());
}

void testCatalog() {
    const std::vector<cli::OptionSpec> &all = cli::allOptionSpecs();
    check(all.size() == 293, "catalog: all spec count");

    cli::OptionRegistry combined(all);
    check(combined.specs().size() == 293, "catalog: unique flags");

    const cli::OptionRegistry &legacy = cli::legacyOptionRegistry();
    check(legacy.specs().size() == 178, "catalog: legacy spec count");

    const std::vector<std::string> v2Flags = cli::v2SupportedFlags();
    check(v2Flags.size() == 147, "catalog: v2 flag count");

    const cli::OptionRegistry &v2 = cli::v2OptionRegistry();
    check(v2.specs().size() == 147, "catalog: v2 registry count");

    check(legacy.find("--bfile") != nullptr && v2.find("--bfile") != nullptr,
          "catalog: shared --bfile flag");
    check(v2.find("--fastGWA") != nullptr
              && legacy.find("--fastGWA") == nullptr,
          "catalog: v2-only --fastGWA flag");
    check(legacy.find("--cojo-file") != nullptr
              && v2.find("--cojo-file") == nullptr,
          "catalog: legacy-only --cojo-file flag");
    check(std::find(v2Flags.begin(), v2Flags.end(), "--fastGWA")
              != v2Flags.end(),
          "catalog: v2 flag list contains --fastGWA");

    for(const cli::OptionSpec &spec : v2.specs()) {
        check(spec.kind == cli::OptionValueKind::Opaque
                  && spec.arity == cli::OptionArity::Any,
              "catalog: v2 spec is Opaque/Any for " + std::string(spec.flag));
    }
}

void testAnyOpaqueParsing() {
    const cli::OptionRegistry &v2 = cli::v2OptionRegistry();

    const cli::ParseResult empty = parse(v2, {"--fastGWA"});
    if(check(empty.options.size() == 1, "catalog: Any zero occurrence count")) {
        check(empty.options[0].values.empty(),
              "catalog: Any accepts zero values");
    }

    const cli::ParseResult multiple =
        parse(v2, {"--fastGWA", "abc", "-1", "1.5", "--out", "x"});
    if(check(multiple.options.size() == 2,
             "catalog: Any multiple occurrence count")) {
        const std::vector<std::string> expected{"abc", "-1", "1.5"};
        check(multiple.options[0].values == expected,
              "catalog: Any preserves opaque values");
        check(multiple.options[1].flag == "--out"
                  && multiple.options[1].values == std::vector<std::string>{"x"},
              "catalog: Any leaves the next flag");
    }

    const cli::ParseResult sentinel =
        parse(v2, {"--fastGWA", "abc", "gcta", "--out", "x"});
    if(check(sentinel.options.size() == 1,
             "catalog: Any sentinel occurrence count")) {
        check(sentinel.options[0].values == std::vector<std::string>{"abc"},
              "catalog: Any stops before the sentinel");
    }
}

}

int main() {
    testCatalog();
    testAnyOpaqueParsing();

    if(failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option catalog checks passed" << std::endl;
    return 0;
}
