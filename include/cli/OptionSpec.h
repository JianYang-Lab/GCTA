#pragma once

#include <functional>
#include <initializer_list>
#include <map>
#include <string_view>
#include <vector>

namespace cli {

// Application-specific semantic id; aliases may share an id.
using OptionId = int;

enum class OptionValueKind {
    Flag,
    String,
    Integer,
    Real,
    StringList,
    IntegerList,
    RealList,
    Opaque
};

enum class OptionArity {
    Zero,
    One,
    Two,
    Three,
    OneOrMore,
    OneOrTwo,
    OptionalOne,
    ZeroOrAtLeastTwo,
    Any
};

struct OptionSpec {
    std::string_view flag_;
    OptionId id_;
    OptionValueKind kind_;
    OptionArity arity_;
    bool v2_ = false;
};

class OptionRegistry {
  public:
    OptionRegistry(std::initializer_list<OptionSpec> specs);
    explicit OptionRegistry(std::vector<OptionSpec> specs);
    OptionRegistry(const OptionRegistry& other);
    OptionRegistry& operator=(const OptionRegistry& other);
    OptionRegistry(OptionRegistry&& other);
    OptionRegistry& operator=(OptionRegistry&& other);

    const OptionSpec* find(std::string_view flag) const;
    const std::vector<OptionSpec>& specs() const;

  private:
    void rebuild_index();

    std::vector<OptionSpec> specs_;
    std::map<std::string_view, const OptionSpec*, std::less<>> by_flag_;
};

} // namespace cli
