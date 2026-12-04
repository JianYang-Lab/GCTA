#pragma once

#include <string>

namespace he_analysis {
// Traits are 1-based positions in the phenotype file, as in reml_input.
struct Options {
    std::string grm_file_;
    bool multi_grm_ = false;
    std::string phenotype_file_;
    std::string keep_file_;
    std::string remove_file_;
    int selected_trait_ = 1;
    int second_trait_ = 2;
    std::string output_prefix_;
};

void run_univariate(const Options& options);
void run_bivariate(const Options& options);
} // namespace he_analysis
