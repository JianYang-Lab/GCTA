#pragma once

#include "linalg/ExecutionContext.hpp"

#include <functional>
#include <string>
#include <vector>

namespace ld_pruning {
std::vector<int> correlated_markers(int size, int start, const float* rsq, double cutoff);
void prune_blocks(const float* genotypes, int sample_count, int marker_count,
                  const std::vector<int>& points, const std::vector<int>& include,
                  const std::vector<int>& chromosomes, double cutoff,
                  std::vector<int>& removed,
                  const gcta_linalg::ExecutionContext& execution_context = gcta_linalg::ExecutionContext{});
void run_legacy(const float* genotypes, int sample_count, int marker_count,
                const std::vector<int>& primary_points,
                const std::vector<int>& secondary_points,
                const std::vector<int>& include,
                const std::vector<int>& chromosomes, double cutoff,
                const std::vector<std::string>& marker_names,
                const std::vector<int>& retained,
                const std::string& output_prefix,
                const std::function<void(const std::vector<std::string>&)>& remove_callback,
                const gcta_linalg::ExecutionContext& execution_context = gcta_linalg::ExecutionContext{});
} // namespace ld_pruning
