#pragma once

#include "analysis/he/HERegression.h"

#include <string>
#include <vector>

namespace he_bivariate {
template <typename Scalar>
struct Input {
    const he_regression::Vector<Scalar>& first_phenotype_;
    const he_regression::Vector<Scalar>& second_phenotype_;
    const std::vector<int>& first_grm_keep_;
    const std::vector<int>& second_grm_keep_;
    int grm_individuals_;
    const std::vector<he_regression::Reader>& readers_;
    const he_regression::Finalize& close_inputs_;
    const std::string& output_prefix_;
};

template <typename Scalar>
struct Layout {
    he_regression::Vector<Scalar> first_phenotype_;
    he_regression::Vector<Scalar> second_phenotype_;
    std::vector<int> first_grm_keep_;
    std::vector<int> second_grm_keep_;
};

template <typename Scalar>
Layout<Scalar> align_phenotypes(const std::vector<std::string>& common_ids,
                                const std::vector<std::string>& phenotype_ids,
                                const std::vector<std::vector<std::string>>& phenotype_values,
                                int selected_trait, int second_trait,
                                const std::vector<std::string>& grm_ids);

template <typename Scalar>
void run(const Input<Scalar>& input);

extern template Layout<float> align_phenotypes<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);
extern template Layout<double> align_phenotypes<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);

extern template void run<float>(const Input<float>&);
extern template void run<double>(const Input<double>&);
} // namespace he_bivariate
