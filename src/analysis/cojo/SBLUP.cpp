#include "infra/numeric_backend.h"

#include "analysis/cojo/SBLUP.h"

#include "infra/Logger.h"
#include "infra/sparse_solver.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

// Genome-ordered input leaves each marker's valid partners in one prefix, so a
// monotone two-pointer pass can replace the per-column tail scans. The fast
// path is valid only when positions do not decrease within a chromosome and no
// chromosome reappears after its contiguous run.
template <typename Scalar>
bool ordered_window_ends(const sblup::Input<Scalar>& input, std::vector<int>& window_end) {
    const int num_marker = static_cast<int>(input.include_.size());
    std::unordered_set<int> seen_chromosomes;
    int previous_chromosome = 0;
    int previous_position = 0;
    for (int i = 0; i < num_marker; i++) {
        const int marker = input.include_[i];
        const int chromosome = input.chromosomes_[marker];
        const int position = input.positions_[marker];
        if (i == 0) {
            seen_chromosomes.insert(chromosome);
        } else if (chromosome == previous_chromosome) {
            if (position < previous_position) return false;
        } else if (!seen_chromosomes.insert(chromosome).second) {
            return false;
        }
        previous_chromosome = chromosome;
        previous_position = position;
    }

    window_end.resize(num_marker);
    int end = 0;
    for (int i = 0; i < num_marker; i++) {
        const int marker = input.include_[i];
        const int chromosome = input.chromosomes_[marker];
        const int position = input.positions_[marker];
        if (end < i + 1) end = i + 1;
        while (end < num_marker) {
            const int partner = input.include_[end];
            if (input.chromosomes_[partner] != chromosome ||
                std::abs(input.positions_[partner] - position) >= input.window_size_) {
                break;
            }
            end++;
        }
        window_end[i] = end;
    }
    return true;
}

} // namespace

template <typename Scalar>
sblup::Vector<Scalar> sblup::estimate(const Input<Scalar>& input) {
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;

    const int num_indi = input.sample_count_;
    const int num_marker = input.include_.size();
    Vector<Scalar> genotype_score(num_marker);
    uint64_t error_count = 0;
    for (int i = 0; i < num_marker; i++) {
        genotype_score[i] = std::sqrt(input.genotype_variance_[i]) * input.reported_sample_size_[i] * input.beta_[i];
        if (input.reference_genotype_variance_[i] < 1e-10) error_count++;
    }
    if (error_count > 0) LOGGER.e(0, "there are " + std::to_string(error_count) + " SNPs with MAF=0.");

    LOGGER << "Calculating the LD correlation matrix of all the " << num_marker << " SNPs..." << std::endl;
    Sparse ld_matrix(num_marker, num_marker);
    std::vector<int> element_counts(num_marker);
    std::vector<int> window_end;
    const bool ordered = ordered_window_ends(input, window_end);
    for (int i = 0; i < num_marker; i++) {
        if (ordered) {
            element_counts[i] = window_end[i] - i;
            continue;
        }
        int count = 1;
        for (int j = i + 1; j < num_marker; j++) {
            if (input.chromosomes_[input.include_[i]] == input.chromosomes_[input.include_[j]] &&
                std::abs(input.positions_[input.include_[i]] - input.positions_[input.include_[j]]) < input.window_size_) {
                count++;
            }
        }
        element_counts[i] = count;
    }
    ld_matrix.reserve(element_counts);

    for (int i = 0; i < num_marker; i++) {
        const Vector<Scalar> x_i = input.read_standardized_(i);
        ld_matrix.insertBackUncompressed(i, i) = input.reported_sample_size_[i] + input.lambda_;
        const int end = ordered ? window_end[i] : num_marker;
        #pragma omp parallel for ordered schedule(static)
        for (int j = i + 1; j < end; j++) {
            if (!ordered) {
                const bool in_window =
                    input.chromosomes_[input.include_[i]] == input.chromosomes_[input.include_[j]] &&
                    std::abs(input.positions_[input.include_[i]] - input.positions_[input.include_[j]]) < input.window_size_;
                if (!in_window) continue;
            }
            const Vector<Scalar> x_j = input.read_standardized_(j);
            const double product = x_i.dot(x_j) / static_cast<double>(num_indi);
            const double value = product * std::min(input.nd_[i], input.nd_[j]) *
                                 std::sqrt(input.genotype_variance_[i] * input.genotype_variance_[j] / (input.reference_genotype_variance_[i] * input.reference_genotype_variance_[j]));
            #pragma omp ordered
            {
                ld_matrix.insertBackUncompressed(j, i) = value;
            }
        }
        if ((i + 1) % 1000 == 0 || (i + 1) == num_marker) LOGGER << i + 1 << " of " << num_marker << " SNPs.\r";
    }

    LOGGER << "Estimating the joint effects of all SNPs ..." << std::endl;
    Vector<Scalar> joint;
    if (!infra::sparse_spd_solve(ld_matrix, genotype_score, joint)) {
        LOGGER.e(0, "decomposition failed. The SNP correlation matrix is not positive definite.");
    }
    return joint;
}

template sblup::Vector<float> sblup::estimate<float>(const Input<float>&);
template sblup::Vector<double> sblup::estimate<double>(const Input<double>&);
