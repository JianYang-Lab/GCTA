#include "analysis/mlma/MLMALOCO.h"

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool test_throwing_build() {
    int calls = 0;
    const std::string diagnostic = "builder failed";
    try {
        mlma_loco::build({1, 2}, [&](int chromosome) -> mlma_loco::Built {
            calls++;
            throw std::runtime_error(diagnostic + " for chromosome " + std::to_string(chromosome));
        });
    } catch (const std::runtime_error& error) {
        return check(calls == 1, "builder was not called once before throwing") &&
               check(std::string(error.what()) == diagnostic + " for chromosome 1",
                     "builder exception was not propagated unchanged");
    }
    return check(false, "throwing builder did not propagate an exception");
}

} // namespace

int main() {
    if (!test_throwing_build()) return 1;
    std::cout << "MLMA LOCO edge tests passed" << std::endl;
    return 0;
}
