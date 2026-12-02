#include "cli/OptionSpec.h"

#include <initializer_list>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace cli {

OptionRegistry::OptionRegistry(std::initializer_list<OptionSpec> specs)
    : OptionRegistry(std::vector<OptionSpec>(specs)) {
}

OptionRegistry::OptionRegistry(std::vector<OptionSpec> specs)
    : _specs(std::move(specs)) {
    rebuildIndex();
}

OptionRegistry::OptionRegistry(const OptionRegistry& other)
    : _specs(other._specs) {
    rebuildIndex();
}

OptionRegistry& OptionRegistry::operator=(const OptionRegistry& other) {
    if (this == &other) return *this;
    _specs = other._specs;
    rebuildIndex();
    return *this;
}

OptionRegistry::OptionRegistry(OptionRegistry&& other)
    : _specs(std::move(other._specs)) {
    other._byFlag.clear();
    rebuildIndex();
}

OptionRegistry& OptionRegistry::operator=(OptionRegistry&& other) {
    if (this == &other) return *this;
    _specs = std::move(other._specs);
    other._byFlag.clear();
    rebuildIndex();
    return *this;
}

void OptionRegistry::rebuildIndex() {
    _byFlag.clear();
    for (const OptionSpec& spec : _specs) {
        if (spec.flag.substr(0, 2) != "--") {
            throw std::invalid_argument("option flag \"" + std::string(spec.flag) + "\" must start with \"--\"");
        }
        if (!_byFlag.emplace(spec.flag, &spec).second) {
            throw std::invalid_argument("duplicate option flag \"" + std::string(spec.flag) + "\"");
        }
    }
}

const OptionSpec* OptionRegistry::find(std::string_view flag) const {
    const auto entry = _byFlag.find(flag);
    return entry == _byFlag.end() ? nullptr : entry->second;
}

const std::vector<OptionSpec>& OptionRegistry::specs() const {
    return _specs;
}

} // namespace cli
