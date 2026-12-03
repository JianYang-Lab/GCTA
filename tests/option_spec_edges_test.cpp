#include "cli/OptionSpec.h"

#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

cli::OptionSpec makeSpec(const char* flag, cli::OptionId id) {
    return {flag, id, cli::OptionValueKind::String, cli::OptionArity::One};
}

bool hasFlag(const cli::OptionRegistry& registry, const char* flag,
             cli::OptionId id) {
    const cli::OptionSpec* spec = registry.find(flag);
    return spec != nullptr && spec->id == id;
}

void selfCopyAssign(cli::OptionRegistry& registry) {
    cli::OptionRegistry& alias = registry;
    registry = alias;
}

void selfMoveAssign(cli::OptionRegistry& registry) {
    cli::OptionRegistry& alias = registry;
    registry = std::move(alias);
}

} // namespace

int main() {
    const std::vector<cli::OptionSpec> specs{makeSpec("--alpha", 1),
                                             makeSpec("--beta", 2)};
    cli::OptionRegistry original(specs);

    cli::OptionRegistry copied(original);
    check(hasFlag(copied, "--alpha", 1) && hasFlag(copied, "--beta", 2),
          "copy construction lost flags");
    check(copied.specs().size() == 2, "copy construction changed the spec count");

    cli::OptionRegistry assigned({makeSpec("--gamma", 3)});
    assigned = original;
    check(assigned.specs().size() == 2 && hasFlag(assigned, "--beta", 2),
          "copy assignment did not replace the flags");
    check(assigned.find("--gamma") == nullptr,
          "copy assignment kept an obsolete flag");

    selfCopyAssign(assigned);
    check(assigned.specs().size() == 2 && hasFlag(assigned, "--alpha", 1),
          "self copy assignment changed the flags");

    cli::OptionRegistry movable(specs);
    cli::OptionRegistry moved(std::move(movable));
    check(moved.specs().size() == 2 && hasFlag(moved, "--alpha", 1),
          "move construction lost flags");
    check(movable.specs().empty() && movable.find("--alpha") == nullptr,
          "move construction left flags in the source");

    cli::OptionRegistry target({makeSpec("--delta", 4)});
    target = std::move(moved);
    check(target.specs().size() == 2 && hasFlag(target, "--beta", 2),
          "move assignment did not replace the flags");
    check(target.find("--delta") == nullptr,
          "move assignment kept an obsolete flag");
    check(moved.specs().empty() && moved.find("--alpha") == nullptr,
          "move assignment left flags in the source");

    selfMoveAssign(target);
    check(target.specs().size() == 2 && hasFlag(target, "--alpha", 1),
          "self move assignment changed the flags");

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option registry edge checks passed" << std::endl;
    return 0;
}
