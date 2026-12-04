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

cli::OptionSpec make_spec(const char* flag, cli::OptionId id) {
    return {flag, id, cli::OptionValueKind::String, cli::OptionArity::One};
}

bool has_flag(const cli::OptionRegistry& registry, const char* flag,
              cli::OptionId id) {
    const cli::OptionSpec* spec = registry.find(flag);
    return spec != nullptr && spec->id_ == id;
}

void self_copy_assign(cli::OptionRegistry& registry) {
    cli::OptionRegistry& alias = registry;
    registry = alias;
}

void self_move_assign(cli::OptionRegistry& registry) {
    cli::OptionRegistry& alias = registry;
    registry = std::move(alias);
}

} // namespace

int main() {
    const std::vector<cli::OptionSpec> specs{make_spec("--alpha", 1),
                                             make_spec("--beta", 2)};
    cli::OptionRegistry original(specs);

    cli::OptionRegistry copied(original);
    check(has_flag(copied, "--alpha", 1) && has_flag(copied, "--beta", 2),
          "copy construction lost flags");
    check(copied.specs().size() == 2, "copy construction changed the spec count");

    cli::OptionRegistry assigned({make_spec("--gamma", 3)});
    assigned = original;
    check(assigned.specs().size() == 2 && has_flag(assigned, "--beta", 2),
          "copy assignment did not replace the flags");
    check(assigned.find("--gamma") == nullptr,
          "copy assignment kept an obsolete flag");

    self_copy_assign(assigned);
    check(assigned.specs().size() == 2 && has_flag(assigned, "--alpha", 1),
          "self copy assignment changed the flags");

    cli::OptionRegistry movable(specs);
    cli::OptionRegistry moved(std::move(movable));
    check(moved.specs().size() == 2 && has_flag(moved, "--alpha", 1),
          "move construction lost flags");
    check(movable.specs().empty() && movable.find("--alpha") == nullptr,
          "move construction left flags in the source");

    cli::OptionRegistry target({make_spec("--delta", 4)});
    target = std::move(moved);
    check(target.specs().size() == 2 && has_flag(target, "--beta", 2),
          "move assignment did not replace the flags");
    check(target.find("--delta") == nullptr,
          "move assignment kept an obsolete flag");
    check(moved.specs().empty() && moved.find("--alpha") == nullptr,
          "move assignment left flags in the source");

    self_move_assign(target);
    check(target.specs().size() == 2 && has_flag(target, "--alpha", 1),
          "self move assignment changed the flags");

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option registry edge checks passed" << std::endl;
    return 0;
}
