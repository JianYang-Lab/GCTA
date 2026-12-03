// Must precede Eigen so that products use the same MKL backend as the legacy
// translation units that included gcta.h.
#include "infra/numeric_backend.h"

#include "analysis/reml/REMLUpdates.h"

#include "analysis/reml/REMLInformation.h"

#include <Eigen/Dense>

#include <vector>

namespace {

template <typename Scalar, typename Components>
void expectationMaximizationImpl(const REMLUpdates::Matrix<Scalar>& projection,
                                 const REMLUpdates::Vector<Scalar>& phenotype,
                                 const Components& components,
                                 const std::vector<int>& componentIndices,
                                 const REMLUpdates::Vector<Scalar>& previousVariance,
                                 int sampleCount,
                                 REMLUpdates::Vector<Scalar>& Py,
                                 REMLUpdates::Vector<Scalar>& updated) {
    const auto componentCount = static_cast<int>(componentIndices.size());
    REMLUpdates::Vector<Scalar> traces;
    REMLInformation::traceProducts(projection, components, componentIndices, traces);

    Py = projection * phenotype;
    REMLUpdates::Vector<Scalar> scores(componentCount);
    updated.resize(componentCount);
    #pragma omp parallel for
    for (int i = 0; i < componentCount; i++) {
        scores(i) = (Py.transpose() * components[componentIndices[i]] * Py)(0, 0);
        updated(i) = previousVariance(i) - previousVariance(i) * previousVariance(i) * (traces(i) - scores(i)) / sampleCount;
    }
}

template <typename Scalar, typename Components>
bool averageInformationImpl(const REMLUpdates::Matrix<Scalar>& projection,
                            const REMLUpdates::Vector<Scalar>& phenotype,
                            const Components& components,
                            const std::vector<int>& componentIndices,
                            const REMLUpdates::Vector<Scalar>& previousVariance,
                            double dlogL,
                            int inverseMethod,
                            REMLUpdates::Matrix<Scalar>& Hi,
                            REMLUpdates::Vector<Scalar>& Py,
                            REMLUpdates::Vector<Scalar>& updated) {
    const auto sampleCount = static_cast<int>(projection.cols());
    const auto componentCount = static_cast<int>(componentIndices.size());
    Py = projection * phenotype;

    REMLUpdates::Matrix<Scalar> APy(sampleCount, componentCount);
    #pragma omp parallel for
    for (int i = 0; i < componentCount; i++) {
        APy.col(i) = components[componentIndices[i]] * Py;
    }

    REMLUpdates::Vector<Scalar> scores(componentCount);
    Hi.resize(componentCount, componentCount);
    #pragma omp parallel for
    for (int i = 0; i < componentCount; i++) {
        scores(i) = (Py.transpose() * APy.col(i))(0, 0);
        REMLUpdates::Vector<Scalar> cvec = projection * APy.col(i);
        Hi(i, i) = (APy.col(i).transpose() * cvec)(0, 0);
        for (int j = 0; j < i; j++) {
            Hi(j, i) = Hi(i, j) = (APy.col(j).transpose() * cvec)(0, 0);
        }
    }
    Hi = static_cast<Scalar>(0.5) * Hi;

    REMLUpdates::Vector<Scalar> traces;
    REMLInformation::traceProducts(projection, components, componentIndices, traces);
    scores = -static_cast<Scalar>(0.5) * (traces - scores);

    if (!REMLInformation::invert(Hi, inverseMethod)) return false;

    const Scalar step = (dlogL > 1.0) ? static_cast<Scalar>(0.316)
                                      : static_cast<Scalar>(1.0);
    REMLUpdates::Vector<Scalar> delta = Hi * scores;
    updated = previousVariance + step * delta;
    return true;
}

template <typename Scalar, typename Components>
void fisherScoringImpl(const REMLUpdates::Matrix<Scalar>& projection,
                       const REMLUpdates::Vector<Scalar>& phenotype,
                       const Components& components,
                       const std::vector<int>& componentIndices,
                       const REMLUpdates::Matrix<Scalar>& inverseInformation,
                       REMLUpdates::Vector<Scalar>& Py,
                       REMLUpdates::Vector<Scalar>& updated) {
    const auto componentCount = static_cast<int>(componentIndices.size());
    Py = projection * phenotype;

    REMLUpdates::Vector<Scalar> scoreVector(componentCount);
    for (int i = 0; i < componentCount; i++) {
        scoreVector(i) = (Py.transpose() * components[componentIndices[i]] * Py)(0, 0);
    }
    updated = inverseInformation * scoreVector;
}

} // namespace

template <typename Scalar>
void REMLUpdates::expectationMaximization(const Matrix<Scalar>& projection,
                                          const Vector<Scalar>& phenotype,
                                          const std::vector<Matrix<Scalar>>& components,
                                          const std::vector<int>& componentIndices,
                                          const Vector<Scalar>& previousVariance,
                                          int sampleCount,
                                          Vector<Scalar>& Py,
                                          Vector<Scalar>& updated) {
    expectationMaximizationImpl(projection, phenotype, components, componentIndices,
                                previousVariance, sampleCount, Py, updated);
}

template <typename Scalar>
void REMLUpdates::expectationMaximization(const Matrix<Scalar>& projection,
                                          const Vector<Scalar>& phenotype,
                                          const Components<Scalar>& components,
                                          const std::vector<int>& componentIndices,
                                          const Vector<Scalar>& previousVariance,
                                          int sampleCount,
                                          Vector<Scalar>& Py,
                                          Vector<Scalar>& updated) {
    expectationMaximizationImpl(projection, phenotype, components, componentIndices,
                                previousVariance, sampleCount, Py, updated);
}

template <typename Scalar>
bool REMLUpdates::averageInformation(const Matrix<Scalar>& projection,
                                     const Vector<Scalar>& phenotype,
                                     const std::vector<Matrix<Scalar>>& components,
                                     const std::vector<int>& componentIndices,
                                     const Vector<Scalar>& previousVariance,
                                     double dlogL,
                                     int inverseMethod,
                                     Matrix<Scalar>& Hi,
                                     Vector<Scalar>& Py,
                                     Vector<Scalar>& updated) {
    return averageInformationImpl(projection, phenotype, components, componentIndices,
                                  previousVariance, dlogL, inverseMethod, Hi, Py, updated);
}

template <typename Scalar>
bool REMLUpdates::averageInformation(const Matrix<Scalar>& projection,
                                     const Vector<Scalar>& phenotype,
                                     const Components<Scalar>& components,
                                     const std::vector<int>& componentIndices,
                                     const Vector<Scalar>& previousVariance,
                                     double dlogL,
                                     int inverseMethod,
                                     Matrix<Scalar>& Hi,
                                     Vector<Scalar>& Py,
                                     Vector<Scalar>& updated) {
    return averageInformationImpl(projection, phenotype, components, componentIndices,
                                  previousVariance, dlogL, inverseMethod, Hi, Py, updated);
}

template <typename Scalar>
void REMLUpdates::fisherScoring(const Matrix<Scalar>& projection,
                                const Vector<Scalar>& phenotype,
                                const std::vector<Matrix<Scalar>>& components,
                                const std::vector<int>& componentIndices,
                                const Matrix<Scalar>& inverseInformation,
                                Vector<Scalar>& Py,
                                Vector<Scalar>& updated) {
    fisherScoringImpl(projection, phenotype, components, componentIndices,
                      inverseInformation, Py, updated);
}

template <typename Scalar>
void REMLUpdates::fisherScoring(const Matrix<Scalar>& projection,
                                const Vector<Scalar>& phenotype,
                                const Components<Scalar>& components,
                                const std::vector<int>& componentIndices,
                                const Matrix<Scalar>& inverseInformation,
                                Vector<Scalar>& Py,
                                Vector<Scalar>& updated) {
    fisherScoringImpl(projection, phenotype, components, componentIndices,
                      inverseInformation, Py, updated);
}

template void REMLUpdates::expectationMaximization<float>(const Matrix<float>&,
                                                          const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                          const Vector<float>&, int, Vector<float>&, Vector<float>&);
template void REMLUpdates::expectationMaximization<double>(const Matrix<double>&,
                                                           const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                           const Vector<double>&, int, Vector<double>&, Vector<double>&);

template void REMLUpdates::expectationMaximization<float>(const Matrix<float>&,
                                                          const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                          const Vector<float>&, int, Vector<float>&, Vector<float>&);
template void REMLUpdates::expectationMaximization<double>(const Matrix<double>&,
                                                           const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                           const Vector<double>&, int, Vector<double>&, Vector<double>&);

template bool REMLUpdates::averageInformation<float>(const Matrix<float>&,
                                                     const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                     const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
template bool REMLUpdates::averageInformation<double>(const Matrix<double>&,
                                                      const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                      const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

template bool REMLUpdates::averageInformation<float>(const Matrix<float>&,
                                                     const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                     const Vector<float>&, double, int, Matrix<float>&, Vector<float>&, Vector<float>&);
template bool REMLUpdates::averageInformation<double>(const Matrix<double>&,
                                                      const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                      const Vector<double>&, double, int, Matrix<double>&, Vector<double>&, Vector<double>&);

template void REMLUpdates::fisherScoring<float>(const Matrix<float>&,
                                                const Vector<float>&, const std::vector<Matrix<float>>&, const std::vector<int>&,
                                                const Matrix<float>&, Vector<float>&, Vector<float>&);
template void REMLUpdates::fisherScoring<double>(const Matrix<double>&,
                                                 const Vector<double>&, const std::vector<Matrix<double>>&, const std::vector<int>&,
                                                 const Matrix<double>&, Vector<double>&, Vector<double>&);

template void REMLUpdates::fisherScoring<float>(const Matrix<float>&,
                                                const Vector<float>&, const Components<float>&, const std::vector<int>&,
                                                const Matrix<float>&, Vector<float>&, Vector<float>&);
template void REMLUpdates::fisherScoring<double>(const Matrix<double>&,
                                                 const Vector<double>&, const Components<double>&, const std::vector<int>&,
                                                 const Matrix<double>&, Vector<double>&, Vector<double>&);
