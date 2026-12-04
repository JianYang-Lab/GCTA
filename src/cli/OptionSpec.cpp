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
    : specs_(std::move(specs)) {
    rebuild_index();
}

OptionRegistry::OptionRegistry(const OptionRegistry& other)
    : specs_(other.specs_) {
    rebuild_index();
}

OptionRegistry& OptionRegistry::operator=(const OptionRegistry& other) {
    if (this == &other) return *this;
    specs_ = other.specs_;
    rebuild_index();
    return *this;
}

OptionRegistry::OptionRegistry(OptionRegistry&& other)
    : specs_(std::move(other.specs_)) {
    other.by_flag_.clear();
    rebuild_index();
}

OptionRegistry& OptionRegistry::operator=(OptionRegistry&& other) {
    if (this == &other) return *this;
    specs_ = std::move(other.specs_);
    other.by_flag_.clear();
    rebuild_index();
    return *this;
}

void OptionRegistry::rebuild_index() {
    by_flag_.clear();
    for (const OptionSpec& spec : specs_) {
        if (spec.flag_.substr(0, 2) != "--") {
            throw std::invalid_argument("option flag \"" + std::string(spec.flag_) + "\" must start with \"--\"");
        }
        if (!by_flag_.emplace(spec.flag_, &spec).second) {
            throw std::invalid_argument("duplicate option flag \"" + std::string(spec.flag_) + "\"");
        }
    }
}

const OptionSpec* OptionRegistry::find(std::string_view flag) const {
    const auto entry = by_flag_.find(flag);
    return entry == by_flag_.end() ? nullptr : entry->second;
}

const std::vector<OptionSpec>& OptionRegistry::specs() const {
    return specs_;
}

} // namespace cli
