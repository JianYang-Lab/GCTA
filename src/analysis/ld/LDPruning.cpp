#include "infra/numeric_backend.h"

#include "analysis/ld/LDPruning.h"

#include "infra/Logger.h"

#include "linalg/Gemm.h"
#include "linalg/MatrixView.hpp"

#include <algorithm>
#include <fstream>
#include <functional>
#include <map>
#include <ostream>
#include <string>
#include <vector>

std::vector<int> ld_pruning::correlated_markers(int size, int start, const float* rsq, double cutoff) {
    int scratch_value = 0;
    std::vector<int> first;
    std::vector<int> second;
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < i; j++) {
            if (rsq[i * size + j] > cutoff) {
                first.push_back(i + start);
                second.push_back(j + start);
            }
        }
    }

    std::vector<int> unique_ids(first);
    unique_ids.insert(unique_ids.end(), second.begin(), second.end());
    std::stable_sort(unique_ids.begin(), unique_ids.end());
    unique_ids.erase(std::unique(unique_ids.begin(), unique_ids.end()), unique_ids.end());
    std::map<int, int> counts;
    for (int id : unique_ids) {
        scratch_value = std::count(first.begin(), first.end(), id) +
                        std::count(second.begin(), second.end(), id);
        counts.insert({id, scratch_value});
    }

    #pragma omp parallel for
    for (std::size_t i = 0; i < first.size(); i++) {
        const auto first_count = counts.find(first[i]);
        const auto second_count = counts.find(second[i]);
        if (first_count->second < second_count->second) {
            scratch_value = first[i];
            first[i] = second[i];
            second[i] = scratch_value;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}

void ld_pruning::prune_blocks(const float* genotypes, int sample_count, int marker_count,
                              const std::vector<int>& points, const std::vector<int>& include,
                              const std::vector<int>& chromosomes, double cutoff,
                              std::vector<int>& removed,
                              const gcta_linalg::ExecutionContext& execution_context) {
    const unsigned long num_indi = sample_count;
    const unsigned long num_marker = marker_count;
    for (std::size_t i = 0; i < points.size() - 1; i++) {
        if (chromosomes[include[points[i]]] != chromosomes[include[points[i + 1]]]) continue;
        const unsigned long size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;

        std::vector<float> block(num_indi * size);
        #pragma omp parallel for
        for (unsigned long j = 0; j < num_indi; j++) {
            for (unsigned long k = 0, source_idx = points[i]; k < size; k++, source_idx++) {
                block[j * size + k] = genotypes[j * num_marker + source_idx];
            }
        }

        // Row-major block (num_indi x size) is column-major B (size x num_indi),
        // so row-major rsq = block^T * block equals column-major B * B^T.
        std::vector<float> rsq(size * size);
        const gcta_linalg::ConstMatrixView<float> block_view(block.data(), static_cast<Eigen::Index>(size),
                                                             static_cast<Eigen::Index>(num_indi),
                                                             static_cast<Eigen::Index>(size));
        gcta_linalg::MatrixView<float> rsq_view(rsq.data(), static_cast<Eigen::Index>(size),
                                                static_cast<Eigen::Index>(size), static_cast<Eigen::Index>(size));
        gcta_linalg::gemm(execution_context, block_view, block_view, rsq_view, gcta_linalg::Transpose::No,
                          gcta_linalg::Transpose::Yes);
        #pragma omp parallel for
        for (unsigned long j = 0; j < size; j++) {
            for (unsigned long k = 0; k < size; k++) {
                const unsigned long index = j * size + k;
                rsq[index] /= static_cast<float>(num_indi);
                rsq[index] = rsq[index] * rsq[index];
            }
        }
        const std::vector<int> block_removed = correlated_markers(static_cast<int>(size), points[i], rsq.data(), cutoff);
        removed.insert(removed.end(), block_removed.begin(), block_removed.end());
    }
}

void ld_pruning::run_legacy(const float* genotypes, int sample_count, int marker_count,
                            const std::vector<int>& primary_points,
                            const std::vector<int>& secondary_points,
                            const std::vector<int>& include,
                            const std::vector<int>& chromosomes, double cutoff,
                            const std::vector<std::string>& marker_names,
                            const std::vector<int>& retained,
                            const std::string& output_prefix,
                            const std::function<void(const std::vector<std::string>&)>& remove_callback,
                            const gcta_linalg::ExecutionContext& execution_context) {
    const std::vector<int> original_include(include);

    LOGGER << "\nPruning SNPs for LD ..." << std::endl;
    std::vector<int> removed;
    prune_blocks(genotypes, sample_count, marker_count, primary_points, original_include,
                 chromosomes, cutoff, removed, execution_context);
    if (secondary_points.size() > 1) {
        prune_blocks(genotypes, sample_count, marker_count, secondary_points, original_include,
                     chromosomes, cutoff, removed, execution_context);
    }

    std::stable_sort(removed.begin(), removed.end());
    removed.erase(std::unique(removed.begin(), removed.end()), removed.end());

    std::vector<std::string> removed_names(removed.size());
    const unsigned long removed_count = removed.size();
    #pragma omp parallel for
    for (unsigned long i = 0; i < removed_count; i++) {
        removed_names[i] = marker_names[original_include[removed[i]]];
    }
    remove_callback(removed_names);

    const unsigned long remaining = retained.size();
    LOGGER << "After LD-pruning, " << remaining << " SNPs remain." << std::endl;

    const std::string pruned_file = output_prefix + ".prune.in";
    std::ofstream output(pruned_file.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + pruned_file + "] to write.");
    for (unsigned long i = 0; i < remaining; i++) output << marker_names[retained[i]] << std::endl;
    output << std::endl;

    LOGGER << "The list of " << remaining << " LD-pruned SNPs (pruned in) has been saved in the file [" + pruned_file + "]." << std::endl;
}
