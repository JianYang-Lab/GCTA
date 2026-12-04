#include "data/individual/SnpFilter.h"

#include <cstdlib>
#include <iostream>
#include <map>
#include <new>
#include <string>
#include <vector>

namespace {

bool fail_allocations = false;
int allocations_until_failure = -1;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Action>
bool expect_bad_alloc(const Action& action, const std::string& message) {
    fail_allocations = true;
    try {
        action();
    } catch (const std::bad_alloc&) {
        fail_allocations = false;
        return check(true, message);
    }
    fail_allocations = false;
    return check(false, message);
}

template <typename Action>
bool expect_bad_alloc_after(const Action& action, int successful_allocations, const std::string& message) {
    allocations_until_failure = successful_allocations;
    try {
        action();
    } catch (const std::bad_alloc&) {
        allocations_until_failure = -1;
        return check(true, message);
    }
    allocations_until_failure = -1;
    return check(false, message);
}

} // namespace

void* operator new(std::size_t size) {
    if (fail_allocations) throw std::bad_alloc();
    if (allocations_until_failure == 0) throw std::bad_alloc();
    if (allocations_until_failure > 0) allocations_until_failure--;
    if (void* memory = std::malloc(size)) return memory;
    throw std::bad_alloc();
}

void* operator new[](std::size_t size) {
    if (fail_allocations) throw std::bad_alloc();
    if (void* memory = std::malloc(size)) return memory;
    throw std::bad_alloc();
}

void operator delete(void* memory) noexcept {
    std::free(memory);
}

void operator delete[](void* memory) noexcept {
    std::free(memory);
}

void operator delete(void* memory, std::size_t) noexcept {
    std::free(memory);
}

void operator delete[](void* memory, std::size_t) noexcept {
    std::free(memory);
}

int main() {
    const std::map<std::string, int> names{{"rs1", 0}};
    const std::vector<double> frequencies{0.5};
    bool passed = expect_bad_alloc(
        [&] { snp_filter::filter_maf_min(names, frequencies, 0.0); },
        "minimum MAF filter did not propagate an allocation failure");
    passed = expect_bad_alloc(
                 [&] { snp_filter::filter_maf_max(names, frequencies, 0.5); },
                 "maximum MAF filter did not propagate an allocation failure") &&
             passed;

    const std::vector<int> include{0};
    const std::vector<int> chromosomes{1};
    const std::vector<int> positions{100};
    const std::vector<std::string> identifiers{"rs1"};
    passed = expect_bad_alloc(
                 [&] { snp_filter::names_in_region(include, chromosomes, positions, identifiers, 1, 100, 0); },
                 "region filter did not propagate an allocation failure") &&
             passed;
    passed = expect_bad_alloc(
                 [&] { snp_filter::filter_chr_range(names, chromosomes, 1, 1); },
                 "chromosome filter did not propagate an allocation failure") &&
             passed;

    std::map<std::string, int> selected;
    const std::vector<std::string> requested{"rs1"};
    passed = expect_bad_alloc(
                 [&] { snp_filter::filter_target_list(names, selected, requested); },
                 "target list filter did not propagate an allocation failure") &&
             passed;
    passed = expect_bad_alloc_after(
                 [&] { snp_filter::filter_target_list(names, selected, requested); }, 1,
                 "target list filter did not propagate an insertion failure") &&
             passed;
    if (!passed) return 1;
    std::cout << "SNP filter edge tests passed" << std::endl;
    return 0;
}
