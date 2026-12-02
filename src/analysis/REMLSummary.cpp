#include "analysis/REMLSummary.h"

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
    const VarianceLayout& layout, const VpEstimates& vp, int component) {
    const double V1 = value(varcmp[component]);
    const double VarV1 = value(information(component, component));
    double Cov12 = 0.0;

    std::vector<int>::const_iterator position =
        std::find(layout.trait1.begin(), layout.trait1.end(), component);
    if (position != layout.trait1.end()) {
        for (int j : layout.trait1) Cov12 += value(information(*position, j));
        const double Vp = vp.trait1.estimate, VarVp = vp.trait1.samplingVariance;
        Estimate result;
        result.estimate = V1 / Vp;
        result.samplingVariance = (V1 / Vp) * (V1 / Vp) * (VarV1 / (V1 * V1) + VarVp / (Vp * Vp) - (2 * Cov12) / (V1 * Vp));
        return result;
    }

    position = std::find(layout.trait2.begin(), layout.trait2.end(), component);
    if (position != layout.trait2.end()) {
        for (int j : layout.trait2) Cov12 += value(information(*position, j));
        const double Vp2 = vp.trait2.estimate, VarVp2 = vp.trait2.samplingVariance;
        Estimate result;
        result.estimate = V1 / Vp2;
        result.samplingVariance = (V1 / Vp2) * (V1 / Vp2) * (VarV1 / (V1 * V1) + VarVp2 / (Vp2 * Vp2) - (2 * Cov12) / (V1 * Vp2));
        return result;
    }

    return Estimate{-2.0, -2.0};
}

template <typename Scalar>
REMLSummary::Estimate REMLSummary::calculateSumHsq(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout&, const VpEstimates& vp) {
    const auto componentCount = static_cast<int>(varcmp.size());
    double V1 = 0.0, VarV1 = 0.0, Cov12 = 0.0;
    for (int i = 0; i < componentCount - 1; i++) {
        V1 += value(varcmp[i]);
        for (int j = 0; j < componentCount - 1; j++) {
            VarV1 += value(information(i, j));
        }
        for (int j = 0; j < componentCount; j++) {
            Cov12 += value(information(i, j));
        }
    }
    Estimate result;
    const double Vp = vp.trait1.estimate, VarVp = vp.trait1.samplingVariance;
    result.estimate = V1 / Vp;
    result.samplingVariance = (V1 / Vp) * (V1 / Vp) * (VarV1 / (V1 * V1) + VarVp / (Vp * Vp) - (2 * Cov12) / (V1 * Vp));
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
