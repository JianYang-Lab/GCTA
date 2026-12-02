#include "analysis/mlma/MLMA.h"
#include "analysis/mlma/MLMALOCO.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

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

std::vector<float> floatMarkerCounts(const std::vector<unsigned long>& counts) {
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
MLMA::Matrix<double> expectedLoco(const std::vector<MLMA::Matrix<double>>& grms,
                                  const std::vector<float>& markerCounts, std::size_t target, const std::vector<int>& kp,
                                  unsigned long numIndi) {
    MLMA::Matrix<double> result = MLMA::Matrix<double>::Zero(numIndi, numIndi);
    double count = 0.0;
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < grms.size(); chromosomeIndex++) {
        if (chromosomeIndex == target) continue;
        count += markerCounts[chromosomeIndex];
        for (unsigned long i = 0; i < numIndi; i++) {
            for (unsigned long j = 0; j < numIndi; j++) {
                result(i, j) += grms[chromosomeIndex](kp[i], kp[j]) * markerCounts[chromosomeIndex];
            }
        }
    }
    for (unsigned long i = 0; i < numIndi; i++) {
        for (unsigned long j = 0; j < numIndi; j++) result(i, j) /= count;
    }
    return result;
}

bool testTwoPhaseDriver() {
    const unsigned long numIndi = 5;
    const std::vector<int> chromosomes{3, 1, 2};
    const std::vector<int> kp{2, 0, 4, 1, 3};
    const std::vector<std::vector<int>> markers{{0, 1}, {2, 3, 4, 5, 6}, {7, 8, 9}};

    std::vector<std::string> calls;
    MLMALOCO::State state = MLMALOCO::build(chromosomes, [&](int chr) -> MLMALOCO::Built {
        calls.push_back("build:" + std::to_string(chr));
        const std::size_t chromosomeIndex = static_cast<std::size_t>(
            std::find(chromosomes.begin(), chromosomes.end(), chr) - chromosomes.begin());
        std::unique_ptr<float[]> grm(new float[numIndi * numIndi]);
        for (unsigned long i = 0; i < numIndi; i++) {
            for (unsigned long j = 0; j < numIndi; j++) {
                const unsigned long lower = i < j ? i : j;
                const unsigned long upper = i < j ? j : i;
                grm[i * numIndi + j] = static_cast<float>(100 * (chromosomeIndex + 1) + lower * numIndi + upper);
            }
        }
        std::unique_ptr<float[]> genotypes(new float[numIndi * markers[chromosomeIndex].size()]);
        for (unsigned long i = 0; i < numIndi * markers[chromosomeIndex].size(); i++) {
            genotypes[i] = static_cast<float>(1000 * (chromosomeIndex + 1) + i);
        }
        return MLMALOCO::Built{markers[chromosomeIndex],
                               static_cast<unsigned long>(markers[chromosomeIndex].size()), std::move(grm), std::move(genotypes)};
    });
    calls.emplace_back("prepare");

    if (!check(state.size() == chromosomes.size(), "build returned the wrong chromosome count")) {
        return false;
    }
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < state.size(); chromosomeIndex++) {
        if (!check(state[chromosomeIndex].id == chromosomes[chromosomeIndex], "build changed the chromosome order")) return false;
        if (!equals(state[chromosomeIndex].built.markers, markers[chromosomeIndex], "build marker snapshot differs")) return false;
        if (!check(state[chromosomeIndex].built.markerCount == markers[chromosomeIndex].size(),
                   "build marker count differs")) return false;
        if (!check(state[chromosomeIndex].built.grm != nullptr && state[chromosomeIndex].built.genotypes != nullptr,
                   "build did not adopt both buffers")) return false;
    }

    std::set<const void*> pointers;
    std::vector<MLMA::Matrix<double>> grms(state.size());
    std::vector<const float*> savedGenotypes(state.size());
    std::vector<unsigned long> markerCounts(state.size());
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < state.size(); chromosomeIndex++) {
        if (!check(pointers.insert(state[chromosomeIndex].built.grm.get()).second,
                   "build reused a GRM buffer")) return false;
        if (!check(pointers.insert(state[chromosomeIndex].built.genotypes.get()).second,
                   "build reused a genotype buffer")) return false;
        savedGenotypes[chromosomeIndex] = state[chromosomeIndex].built.genotypes.get();
        markerCounts[chromosomeIndex] = state[chromosomeIndex].built.markerCount;
        grms[chromosomeIndex].resize(numIndi, numIndi);
        for (unsigned long i = 0; i < numIndi; i++) {
            for (unsigned long j = 0; j < numIndi; j++) {
                grms[chromosomeIndex](i, j) = state[chromosomeIndex].built.grm[i * numIndi + j];
            }
        }
    }

    std::vector<std::string> evaluateCalls;
    std::vector<std::vector<double>> seenProportions, seenVariances;
    std::vector<MLMA::Matrix<double>> locoMatrices;
    std::vector<float*> seenGenotypes;
    std::size_t call = 0;
    std::vector<double> priorProportions{0.6, 0.4};
    std::vector<double> priorVariances{1.5, 0.9};

    std::vector<MLMALOCO::Evaluation<double>> evaluations =
        MLMALOCO::evaluate<double>(std::move(state), kp, numIndi, priorProportions, priorVariances,
                                   [&](int chr, MLMA::Matrix<double> locoGrm, float* genotypes, unsigned long sampleCount,
                                       std::vector<double>& proportions, std::vector<double>& variances) {
                                       evaluateCalls.push_back("evaluate:" + std::to_string(chr));
                                       seenProportions.push_back(proportions);
                                       seenVariances.push_back(variances);
                                       locoMatrices.push_back(locoGrm);
                                       seenGenotypes.push_back(genotypes);
                                       if (!check(sampleCount == numIndi, "evaluate passed the wrong sample count")) {
                                           return MLMA::Result<double>{};
                                       }

                                       if (call == 0) {
                                           proportions.clear();
                                           variances = {3.0, 4.0};
                                       } else if (call == 1) {
                                           proportions.clear();
                                           variances = {5.0, 6.0};
                                       }
                                       call++;

                                       const unsigned long count = markerCounts[call - 1];
                                       MLMA::Result<double> result;
                                       result.beta.resize(count);
                                       result.se.resize(count);
                                       result.pval.resize(count);
                                       for (unsigned long i = 0; i < count; i++) {
                                           result.beta[i] = chr * 1000.0 + i;
                                           result.se[i] = chr * 10.0 + i;
                                           result.pval[i] = chr * 0.25 + i;
                                       }
                                       return result;
                                   });

    calls.insert(calls.end(), evaluateCalls.begin(), evaluateCalls.end());
    const std::vector<std::string> expectedCalls{
        "build:3", "build:1", "build:2", "prepare", "evaluate:3", "evaluate:1", "evaluate:2"};
    if (!equals(calls, expectedCalls, "driver call order differs")) return false;

    if (!check(evaluations.size() == chromosomes.size(),
               "evaluate returned the wrong chromosome count")) return false;
    const std::vector<std::vector<double>> expectedProportions{{0.6, 0.4}, {}, {}};
    const std::vector<std::vector<double>> expectedVariances{{1.5, 0.9}, {3.0, 4.0}, {5.0, 6.0}};
    for (std::size_t chromosomeIndex = 0; chromosomeIndex < evaluations.size(); chromosomeIndex++) {
        if (!equals(seenProportions[chromosomeIndex], expectedProportions[chromosomeIndex],
                    "evaluate proportions were not carried forward")) return false;
        if (!equals(seenVariances[chromosomeIndex], expectedVariances[chromosomeIndex],
                    "evaluate variances were not carried forward")) return false;
        if (!check(seenGenotypes[chromosomeIndex] == savedGenotypes[chromosomeIndex],
                   "evaluate changed the genotype pointer")) return false;
        if (!equals(evaluations[chromosomeIndex].markers, markers[chromosomeIndex], "evaluation marker snapshot differs"))
            return false;

        const MLMA::Matrix<double> expected =
            expectedLoco(grms, floatMarkerCounts(markerCounts), chromosomeIndex, kp, numIndi);
        if (!check(locoMatrices[chromosomeIndex].rows() == static_cast<int>(numIndi) && locoMatrices[chromosomeIndex].cols() == static_cast<int>(numIndi),
                   "evaluate assembled the wrong GRM size")) return false;
        for (unsigned long i = 0; i < numIndi; i++) {
            for (unsigned long j = 0; j < numIndi; j++) {
                if (std::fabs(locoMatrices[chromosomeIndex](i, j) - expected(i, j)) <= 1e-12) continue;
                std::cerr << "LOCO GRM differs at chromosome " << chromosomeIndex << " (" << i << ", " << j
                          << "): " << locoMatrices[chromosomeIndex](i, j) << " != " << expected(i, j) << std::endl;
                return false;
            }
        }

        const MLMA::Result<double>& association = evaluations[chromosomeIndex].association;
        if (!check(association.beta.size() == static_cast<int>(markers[chromosomeIndex].size()) && association.se.size() == static_cast<int>(markers[chromosomeIndex].size()) && association.pval.size() == static_cast<int>(markers[chromosomeIndex].size()),
                   "evaluate returned the wrong association size")) return false;
        for (std::size_t i = 0; i < markers[chromosomeIndex].size(); i++) {
            const double chr = chromosomes[chromosomeIndex];
            if (!check(association.beta[i] == chr * 1000.0 + i && association.se[i] == chr * 10.0 + i && association.pval[i] == chr * 0.25 + i,
                       "evaluate lost a distinct association")) return false;
        }
    }
    return true;
}

bool testEmptyDriver() {
    bool buildCalled = false;
    MLMALOCO::State state = MLMALOCO::build({}, [&](int) {
        buildCalled = true;
        return MLMALOCO::Built{};
    });
    if (!check(state.empty() && !buildCalled, "empty build did not stay empty")) return false;

    bool evaluateCalled = false;
    std::vector<double> proportions{0.5};
    std::vector<double> variances{1.0};
    std::vector<MLMALOCO::Evaluation<double>> evaluations = MLMALOCO::evaluate<double>(
        std::move(state), {}, 3, proportions, variances,
        [&](int, MLMA::Matrix<double>, float*, unsigned long, std::vector<double>&,
            std::vector<double>&) {
            evaluateCalled = true;
            return MLMA::Result<double>{};
        });
    return check(evaluations.empty() && !evaluateCalled, "empty evaluate did not stay empty");
}

} // namespace

int main() {
    return testTwoPhaseDriver() && testEmptyDriver() ? 0 : 1;
}
