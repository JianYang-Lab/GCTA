#pragma once

#include <Eigen/Dense>

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace he_regression {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
using Reader = std::function<float()>;
using RowReader = std::function<const float*(float*, int)>;
using Finalize = std::function<void()>;

struct GrmInputs {
    int individuals_;
    std::vector<std::unique_ptr<std::ifstream>> streams_;
};

GrmInputs open_grm_inputs(const std::vector<std::string>& prefixes,
                          std::vector<std::string>& ids,
                          const std::function<int(const std::string&, std::vector<std::string>&)>& read_ids);

template <typename Scalar>
struct Input {
    const Vector<Scalar>& phenotype_;
    const std::vector<int>& grm_keep_;
    int grm_individuals_;
    const std::vector<Reader>& readers_;
    const Finalize& close_inputs_;
    const std::string& output_prefix_;
    std::vector<RowReader> row_readers_ = {};
};

template <typename Scalar>
void run(const Input<Scalar>& input);

extern template void run<float>(const Input<float>&);
extern template void run<double>(const Input<double>&);
} // namespace he_regression
