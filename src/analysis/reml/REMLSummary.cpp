#include "analysis/reml/REMLSummary.h"

#include <algorithm>
#include <vector>

namespace {

template <typename Scalar>
double value(Scalar input) {
    // Accumulate in double for both precisions, as the legacy double locals did.
    return static_cast<double>(input);
}

} // namespace

template <typename Scalar>
REMLSummary::VpEstimates REMLSummary::calculateVp(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout& layout) {
    VpEstimates result;
    for (int i : layout.trait1) {
        result.trait1.estimate += value(varcmp[i]);
        for (int j : layout.trait1) {
            result.trait1.samplingVariance += value(information(i, j));
        }
    }
    for (int i : layout.trait2) {
        result.trait2.estimate += value(varcmp[i]);
        for (int j : layout.trait2) {
            result.trait2.samplingVariance += value(information(i, j));
        }
    }
    return result;
}

template <typename Scalar>
REMLSummary::Estimate REMLSummary::calculateHsq(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout& layout, const VpEstimates& phenotypicVarianceEstimates, int component) {
    const double componentVariance = value(varcmp[component]);
    const double componentVarianceSamplingVariance = value(information(component, component));
    double componentPhenotypicCovariance = 0.0;

    std::vector<int>::const_iterator position =
        std::find(layout.trait1.begin(), layout.trait1.end(), component);
    if (position != layout.trait1.end()) {
        for (int j : layout.trait1) componentPhenotypicCovariance += value(information(*position, j));
        const double phenotypicVariance = phenotypicVarianceEstimates.trait1.estimate, phenotypicVarianceSamplingVariance = phenotypicVarianceEstimates.trait1.samplingVariance;
        Estimate result;
        result.estimate = componentVariance / phenotypicVariance;
        result.samplingVariance = (componentVariance / phenotypicVariance) * (componentVariance / phenotypicVariance) * (componentVarianceSamplingVariance / (componentVariance * componentVariance) + phenotypicVarianceSamplingVariance / (phenotypicVariance * phenotypicVariance) - (2 * componentPhenotypicCovariance) / (componentVariance * phenotypicVariance));
        return result;
    }

    position = std::find(layout.trait2.begin(), layout.trait2.end(), component);
    if (position != layout.trait2.end()) {
        for (int j : layout.trait2) componentPhenotypicCovariance += value(information(*position, j));
        const double phenotypicVarianceTrait2 = phenotypicVarianceEstimates.trait2.estimate, phenotypicVarianceTrait2SamplingVariance = phenotypicVarianceEstimates.trait2.samplingVariance;
        Estimate result;
        result.estimate = componentVariance / phenotypicVarianceTrait2;
        result.samplingVariance = (componentVariance / phenotypicVarianceTrait2) * (componentVariance / phenotypicVarianceTrait2) * (componentVarianceSamplingVariance / (componentVariance * componentVariance) + phenotypicVarianceTrait2SamplingVariance / (phenotypicVarianceTrait2 * phenotypicVarianceTrait2) - (2 * componentPhenotypicCovariance) / (componentVariance * phenotypicVarianceTrait2));
        return result;
    }

    return Estimate{-2.0, -2.0};
}

template <typename Scalar>
REMLSummary::Estimate REMLSummary::calculateSumHsq(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout&, const VpEstimates& phenotypicVarianceEstimates) {
    const auto componentCount = static_cast<int>(varcmp.size());
    double geneticVarianceSum = 0.0, geneticVarianceSumSamplingVariance = 0.0, geneticPhenotypicCovariance = 0.0;
    for (int i = 0; i < componentCount - 1; i++) {
        geneticVarianceSum += value(varcmp[i]);
        for (int j = 0; j < componentCount - 1; j++) {
            geneticVarianceSumSamplingVariance += value(information(i, j));
        }
        for (int j = 0; j < componentCount; j++) {
            geneticPhenotypicCovariance += value(information(i, j));
        }
    }
    Estimate result;
    const double phenotypicVariance = phenotypicVarianceEstimates.trait1.estimate, phenotypicVarianceSamplingVariance = phenotypicVarianceEstimates.trait1.samplingVariance;
    result.estimate = geneticVarianceSum / phenotypicVariance;
    result.samplingVariance = (geneticVarianceSum / phenotypicVariance) * (geneticVarianceSum / phenotypicVariance) * (geneticVarianceSumSamplingVariance / (geneticVarianceSum * geneticVarianceSum) + phenotypicVarianceSamplingVariance / (phenotypicVariance * phenotypicVariance) - (2 * geneticPhenotypicCovariance) / (geneticVarianceSum * phenotypicVariance));
    return result;
}

template REMLSummary::VpEstimates REMLSummary::calculateVp<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&);
template REMLSummary::VpEstimates REMLSummary::calculateVp<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&);

template REMLSummary::Estimate REMLSummary::calculateHsq<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&,
    const VpEstimates&, int);
template REMLSummary::Estimate REMLSummary::calculateHsq<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&,
    const VpEstimates&, int);

template REMLSummary::Estimate REMLSummary::calculateSumHsq<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&,
    const VpEstimates&);
template REMLSummary::Estimate REMLSummary::calculateSumHsq<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&,
    const VpEstimates&);
