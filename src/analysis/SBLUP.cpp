#include "infra/cpu.h"

#include "analysis/SBLUP.h"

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
SBLUP::Vector<Scalar> SBLUP::estimate(const Input<Scalar>& input) {
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;

    const int n = input.sampleCount;
    const int m = input.include.size();
    Vector<Scalar> Xty(m);
    uint64_t errorCount = 0;
    for (int i = 0; i < m; i++) {
        Xty[i] = std::sqrt(input.MSX[i]) * input.N_o[i] * input.beta[i];
        if (input.MSX_B[i] < 1e-10) errorCount++;
    }
    if (errorCount > 0) LOGGER.e(0, "there are " + std::to_string(errorCount) + " SNPs with MAF=0.");

    LOGGER << "Calculating the LD correlation matrix of all the " << m << " SNPs..." << std::endl;
    Sparse B(m, m);
    std::vector<int> elementCounts(m);
    for (int i = 0; i < m; i++) {
        int count = 1;
        for (int j = i + 1; j < m; j++) {
            if (input.chromosomes[input.include[i]] == input.chromosomes[input.include[j]] &&
                std::abs(input.positions[input.include[i]] - input.positions[input.include[j]]) < input.windowSize) {
                count++;
            }
        }
        elementCounts[i] = count;
    }
    B.reserve(elementCounts);

    for (int i = 0; i < m; i++) {
        const Vector<Scalar> x_i = input.readStandardized(i);
        B.insertBackUncompressed(i, i) = input.N_o[i] + input.lambda;
        #pragma omp parallel for ordered schedule(static)
        for (int j = i + 1; j < m; j++) {
            if (input.chromosomes[input.include[i]] == input.chromosomes[input.include[j]] &&
                std::abs(input.positions[input.include[i]] - input.positions[input.include[j]]) < input.windowSize) {
                const Vector<Scalar> x_j = input.readStandardized(j);
                const double product = x_i.dot(x_j) / static_cast<double>(n);
                const double value = product * std::min(input.Nd[i], input.Nd[j]) *
                                     std::sqrt(input.MSX[i] * input.MSX[j] / (input.MSX_B[i] * input.MSX_B[j]));
                #pragma omp ordered
                {
                    B.insertBackUncompressed(j, i) = value;
                }
            }
        }
        if ((i + 1) % 1000 == 0 || (i + 1) == m) LOGGER << i + 1 << " of " << m << " SNPs.\r";
    }

    LOGGER << "Estimating the joint effects of all SNPs ..." << std::endl;
    Eigen::SimplicialLDLT<Sparse> solver;
    solver.compute(B);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "decomposition failed. The SNP correlation matrix is not positive definite.");
    }
    const Vector<Scalar> joint = solver.solve(Xty);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "solving failed. Unable to solve the BLUP equation.");
    }
    return joint;
}

template SBLUP::Vector<float> SBLUP::estimate<float>(const Input<float>&);
template SBLUP::Vector<double> SBLUP::estimate<double>(const Input<double>&);
