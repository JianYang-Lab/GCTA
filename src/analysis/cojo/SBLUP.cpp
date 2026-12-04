#include "infra/numeric_backend.h"

#include "analysis/cojo/SBLUP.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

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
    for (int i = 0; i < num_marker; i++) {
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
        #pragma omp parallel for ordered schedule(static)
        for (int j = i + 1; j < num_marker; j++) {
            if (input.chromosomes_[input.include_[i]] == input.chromosomes_[input.include_[j]] &&
                std::abs(input.positions_[input.include_[i]] - input.positions_[input.include_[j]]) < input.window_size_) {
                const Vector<Scalar> x_j = input.read_standardized_(j);
                const double product = x_i.dot(x_j) / static_cast<double>(num_indi);
                const double value = product * std::min(input.nd_[i], input.nd_[j]) *
                                     std::sqrt(input.genotype_variance_[i] * input.genotype_variance_[j] / (input.reference_genotype_variance_[i] * input.reference_genotype_variance_[j]));
                #pragma omp ordered
                {
                    ld_matrix.insertBackUncompressed(j, i) = value;
                }
            }
        }
        if ((i + 1) % 1000 == 0 || (i + 1) == num_marker) LOGGER << i + 1 << " of " << num_marker << " SNPs.\r";
    }

    LOGGER << "Estimating the joint effects of all SNPs ..." << std::endl;
    Eigen::SimplicialLDLT<Sparse> solver;
    solver.compute(ld_matrix);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "decomposition failed. The SNP correlation matrix is not positive definite.");
    }
    const Vector<Scalar> joint = solver.solve(genotype_score);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "solving failed. Unable to solve the BLUP equation.");
    }
    return joint;
}

template sblup::Vector<float> sblup::estimate<float>(const Input<float>&);
template sblup::Vector<double> sblup::estimate<double>(const Input<double>&);
