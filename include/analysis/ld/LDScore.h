#pragma once

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>

#include <functional>
#include <string>
#include <vector>

namespace ld_score {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

using MatrixReader = std::function<Eigen::MatrixXf(std::vector<int>&, bool)>;

struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& chromosomes_;
    const std::vector<int>& positions_;
    int sample_count_;
    bool adjust_;
    const MatrixReader& read_matrix_;
    gcta_linalg::ExecutionContext execution_context_ = {};
};

struct Partitions {
    std::vector<int> primary_;
    std::vector<int> secondary_;
    std::vector<int> limits_;
};

Partitions partition(const Input& input, int window_bp, int window_snp = 0);

template <typename Scalar>
void accumulate(const Input& input, const std::vector<int>& points,
                const std::vector<int>& limits, Vector<Scalar>& mean_rsq,
                Vector<Scalar>& snp_num, Vector<Scalar>& max_rsq, bool second,
                double rsq_cutoff, bool dominance);

template <typename Scalar>
void write(const Input& input, int window_size, double rsq_cutoff, bool dominance,
           const std::vector<std::string>& snp_names, const std::vector<double>& mu,
           const std::string& output_prefix);

extern template void accumulate<float>(const Input&, const std::vector<int>&,
                                       const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&, bool, double, bool);
extern template void accumulate<double>(const Input&, const std::vector<int>&,
                                        const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&, bool, double, bool);
extern template void write<float>(const Input&, int, double, bool,
                                  const std::vector<std::string>&, const std::vector<double>&, const std::string&);
extern template void write<double>(const Input&, int, double, bool,
                                   const std::vector<std::string>&, const std::vector<double>&, const std::string&);
} // namespace ld_score
