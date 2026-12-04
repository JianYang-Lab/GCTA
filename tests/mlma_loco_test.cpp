#include "analysis/mlma/MLMA.h"
#include "analysis/mlma/MLMALOCO.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

using AssociationEvaluator = std::function<mlma::Result<double>(
    int, mlma::Matrix<double>, float*, unsigned long, std::vector<double>&, std::vector<double>&)>;

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool equals(const std::vector<int>& actual, const std::vector<int>& expected,
            const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size " << actual.size() << " != " << expected.size() << std::endl;
        return false;
    }
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (actual[i] == expected[i]) continue;
        std::cerr << message << ": element " << i << " " << actual[i] << " != " << expected[i] << std::endl;
        return false;
    }
    return true;
}

bool equals(const std::vector<double>& actual, const std::vector<double>& expected,
            const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size " << actual.size() << " != " << expected.size() << std::endl;
        return false;
    }
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (actual[i] == expected[i]) continue;
        std::cerr << message << ": element " << i << " " << actual[i] << " != " << expected[i] << std::endl;
        return false;
    }
    return true;
}

std::vector<float> float_marker_counts(const std::vector<unsigned long>& counts) {
    std::vector<float> result(counts.size());
    for (std::size_t i = 0; i < counts.size(); i++) result[i] = static_cast<float>(counts[i]);
    return result;
}

bool equals(const std::vector<std::string>& actual, const std::vector<std::string>& expected,
            const char* message) {
    if (actual.size() != expected.size()) {
        std::cerr << message << ": size " << actual.size() << " != " << expected.size() << std::endl;
        return false;
    }
    for (std::size_t i = 0; i < actual.size(); i++) {
        if (actual[i] == expected[i]) continue;
        std::cerr << message << ": element " << i << " " << actual[i] << " != " << expected[i] << std::endl;
        return false;
    }
    return true;
}

// Weighted leave-one-chromosome-out matrix written out without makeLocoGrm.
mlma::Matrix<double> expected_loco(const std::vector<mlma::Matrix<double>>& grms,
                                   const std::vector<float>& marker_counts, std::size_t target, const std::vector<int>& kp,
                                   unsigned long num_indi) {
    mlma::Matrix<double> result = mlma::Matrix<double>::Zero(num_indi, num_indi);
    double count = 0.0;
    for (std::size_t chromosome_index = 0; chromosome_index < grms.size(); chromosome_index++) {
        if (chromosome_index == target) continue;
        count += marker_counts[chromosome_index];
        for (unsigned long i = 0; i < num_indi; i++) {
            for (unsigned long j = 0; j < num_indi; j++) {
                result(i, j) += grms[chromosome_index](kp[i], kp[j]) * marker_counts[chromosome_index];
            }
        }
    }
    for (unsigned long i = 0; i < num_indi; i++) {
        for (unsigned long j = 0; j < num_indi; j++) result(i, j) /= count;
    }
    return result;
}

bool test_two_phase_driver() {
    const unsigned long num_indi = 5;
    const std::vector<int> chromosomes{3, 1, 2};
    const std::vector<int> kp{2, 0, 4, 1, 3};
    const std::vector<std::vector<int>> markers{{0, 1}, {2, 3, 4, 5, 6}, {7, 8, 9}};

    std::vector<std::string> calls;
    mlma_loco::State state = mlma_loco::build(chromosomes, [&](int chr) -> mlma_loco::Built {
        calls.push_back("build:" + std::to_string(chr));
        const std::size_t chromosome_index = static_cast<std::size_t>(
            std::find(chromosomes.begin(), chromosomes.end(), chr) - chromosomes.begin());
        std::unique_ptr<float[]> grm(new float[num_indi * num_indi]);
        for (unsigned long i = 0; i < num_indi; i++) {
            for (unsigned long j = 0; j < num_indi; j++) {
                const unsigned long lower = i < j ? i : j;
                const unsigned long upper = i < j ? j : i;
                grm[i * num_indi + j] = static_cast<float>(100 * (chromosome_index + 1) + lower * num_indi + upper);
            }
        }
        std::unique_ptr<float[]> genotypes(new float[num_indi * markers[chromosome_index].size()]);
        for (unsigned long i = 0; i < num_indi * markers[chromosome_index].size(); i++) {
            genotypes[i] = static_cast<float>(1000 * (chromosome_index + 1) + i);
        }
        return mlma_loco::Built{markers[chromosome_index],
                                static_cast<unsigned long>(markers[chromosome_index].size()), std::move(grm), std::move(genotypes)};
    });
    calls.emplace_back("prepare");

    if (!check(state.size() == chromosomes.size(), "build returned the wrong chromosome count")) {
        return false;
    }
    for (std::size_t chromosome_index = 0; chromosome_index < state.size(); chromosome_index++) {
        if (!check(state[chromosome_index].id_ == chromosomes[chromosome_index], "build changed the chromosome order")) return false;
        if (!equals(state[chromosome_index].built_.markers_, markers[chromosome_index], "build marker snapshot differs")) return false;
        if (!check(state[chromosome_index].built_.marker_count_ == markers[chromosome_index].size(),
                   "build marker count differs")) return false;
        if (!check(state[chromosome_index].built_.grm_ != nullptr && state[chromosome_index].built_.genotypes_ != nullptr,
                   "build did not adopt both buffers")) return false;
    }

    std::set<const void*> pointers;
    std::vector<mlma::Matrix<double>> grms(state.size());
    std::vector<const float*> saved_genotypes(state.size());
    std::vector<unsigned long> marker_counts(state.size());
    for (std::size_t chromosome_index = 0; chromosome_index < state.size(); chromosome_index++) {
        if (!check(pointers.insert(state[chromosome_index].built_.grm_.get()).second,
                   "build reused a GRM buffer")) return false;
        if (!check(pointers.insert(state[chromosome_index].built_.genotypes_.get()).second,
                   "build reused a genotype buffer")) return false;
        saved_genotypes[chromosome_index] = state[chromosome_index].built_.genotypes_.get();
        marker_counts[chromosome_index] = state[chromosome_index].built_.marker_count_;
        grms[chromosome_index].resize(num_indi, num_indi);
        for (unsigned long i = 0; i < num_indi; i++) {
            for (unsigned long j = 0; j < num_indi; j++) {
                grms[chromosome_index](i, j) = state[chromosome_index].built_.grm_[i * num_indi + j];
            }
        }
    }

    std::vector<std::string> evaluate_calls;
    std::vector<std::vector<double>> seen_proportions, seen_variances;
    std::vector<mlma::Matrix<double>> loco_matrices;
    std::vector<float*> seen_genotypes;
    std::size_t call = 0;
    std::vector<double> prior_proportions{0.6, 0.4};
    std::vector<double> prior_variances{1.5, 0.9};

    AssociationEvaluator evaluator =
        [&](int chr, mlma::Matrix<double> loco_grm, float* genotypes, unsigned long sample_count,
            std::vector<double>& proportions, std::vector<double>& variances) {
            evaluate_calls.push_back("evaluate:" + std::to_string(chr));
            seen_proportions.push_back(proportions);
            seen_variances.push_back(variances);
            loco_matrices.push_back(loco_grm);
            seen_genotypes.push_back(genotypes);
            if (!check(sample_count == num_indi, "evaluate passed the wrong sample count")) {
                return mlma::Result<double>{};
            }

            if (call == 0) {
                proportions.clear();
                variances = {3.0, 4.0};
            } else if (call == 1) {
                proportions.clear();
                variances = {5.0, 6.0};
            }
            call++;

            const unsigned long count = marker_counts[call - 1];
            mlma::Result<double> result;
            result.beta_.resize(count);
            result.se_.resize(count);
            result.pval_.resize(count);
            for (unsigned long i = 0; i < count; i++) {
                result.beta_[i] = chr * 1000.0 + i;
                result.se_[i] = chr * 10.0 + i;
                result.pval_[i] = chr * 0.25 + i;
            }
            return result;
        };
    std::vector<mlma_loco::Evaluation<double>> evaluations =
        mlma_loco::evaluate<double>(std::move(state), kp, num_indi, prior_proportions, prior_variances,
                                    evaluator);

    calls.insert(calls.end(), evaluate_calls.begin(), evaluate_calls.end());
    const std::vector<std::string> expected_calls{
        "build:3", "build:1", "build:2", "prepare", "evaluate:3", "evaluate:1", "evaluate:2"};
    if (!equals(calls, expected_calls, "driver call order differs")) return false;

    if (!check(evaluations.size() == chromosomes.size(),
               "evaluate returned the wrong chromosome count")) return false;
    const std::vector<std::vector<double>> expected_proportions{{0.6, 0.4}, {}, {}};
    const std::vector<std::vector<double>> expected_variances{{1.5, 0.9}, {3.0, 4.0}, {5.0, 6.0}};
    for (std::size_t chromosome_index = 0; chromosome_index < evaluations.size(); chromosome_index++) {
        if (!equals(seen_proportions[chromosome_index], expected_proportions[chromosome_index],
                    "evaluate proportions were not carried forward")) return false;
        if (!equals(seen_variances[chromosome_index], expected_variances[chromosome_index],
                    "evaluate variances were not carried forward")) return false;
        if (!check(seen_genotypes[chromosome_index] == saved_genotypes[chromosome_index],
                   "evaluate changed the genotype pointer")) return false;
        if (!equals(evaluations[chromosome_index].markers_, markers[chromosome_index], "evaluation marker snapshot differs"))
            return false;

        const mlma::Matrix<double> expected =
            expected_loco(grms, float_marker_counts(marker_counts), chromosome_index, kp, num_indi);
        if (!check(loco_matrices[chromosome_index].rows() == static_cast<int>(num_indi) && loco_matrices[chromosome_index].cols() == static_cast<int>(num_indi),
                   "evaluate assembled the wrong GRM size")) return false;
        for (unsigned long i = 0; i < num_indi; i++) {
            for (unsigned long j = 0; j < num_indi; j++) {
                if (std::fabs(loco_matrices[chromosome_index](i, j) - expected(i, j)) <= 1e-12) continue;
                std::cerr << "LOCO GRM differs at chromosome " << chromosome_index << " (" << i << ", " << j
                          << "): " << loco_matrices[chromosome_index](i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }

        const mlma::Result<double>& association = evaluations[chromosome_index].association_;
        if (!check(association.beta_.size() == static_cast<int>(markers[chromosome_index].size()) && association.se_.size() == static_cast<int>(markers[chromosome_index].size()) && association.pval_.size() == static_cast<int>(markers[chromosome_index].size()),
                   "evaluate returned the wrong association size")) return false;
        for (std::size_t i = 0; i < markers[chromosome_index].size(); i++) {
            const double chr = chromosomes[chromosome_index];
            if (!check(association.beta_[i] == chr * 1000.0 + i && association.se_[i] == chr * 10.0 + i && association.pval_[i] == chr * 0.25 + i,
                       "evaluate lost a distinct association")) return false;
        }
    }
    return true;
}

bool test_empty_driver() {
    bool build_called = false;
    mlma_loco::State state = mlma_loco::build({}, [&](int) {
        build_called = true;
        return mlma_loco::Built{};
    });
    if (!check(state.empty() && !build_called, "empty build did not stay empty")) return false;

    bool evaluate_called = false;
    std::vector<double> proportions{0.5};
    std::vector<double> variances{1.0};
    AssociationEvaluator evaluator = [&](int, mlma::Matrix<double>, float*, unsigned long,
                                         std::vector<double>&, std::vector<double>&) {
        evaluate_called = true;
        return mlma::Result<double>{};
    };
    std::vector<mlma_loco::Evaluation<double>> evaluations = mlma_loco::evaluate<double>(
        std::move(state), {}, 3, proportions, variances, evaluator);
    return check(evaluations.empty() && !evaluate_called, "empty evaluate did not stay empty");
}

} // namespace

int main() {
    return test_two_phase_driver() && test_empty_driver() ? 0 : 1;
}
