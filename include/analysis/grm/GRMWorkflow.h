#pragma once

#include "linalg/ExecutionContext.hpp"

#include <string>

namespace grm_workflow {
enum class Operation {
    Write,
    PruneBigK,
    Pca,
};

struct Options {
    Operation operation_ = Operation::Write;
    std::string grm_file_;
    bool multi_grm_ = false;
    std::string keep_file_;
    std::string remove_file_;
    std::string sex_file_;
    double cutoff_ = -2.0;
    double adjustment_factor_ = -2.0;
    int dosage_compensation_ = -2;
    bool input_binary_ = true;
    bool output_binary_ = true;
    double big_k_threshold_ = -1.0;
    int pc_count_ = 20;
    std::string output_prefix_;
    gcta_linalg::ExecutionContext execution_context_;
};

void run(const Options& options);
} // namespace grm_workflow
