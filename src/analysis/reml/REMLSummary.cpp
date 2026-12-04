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
reml_summary::VpEstimates reml_summary::calculate_vp(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout& layout) {
    VpEstimates result;
    for (int i : layout.trait1_) {
        result.trait1_.estimate_ += value(varcmp[i]);
        for (int j : layout.trait1_) {
            result.trait1_.sampling_variance_ += value(information(i, j));
        }
    }
    for (int i : layout.trait2_) {
        result.trait2_.estimate_ += value(varcmp[i]);
        for (int j : layout.trait2_) {
            result.trait2_.sampling_variance_ += value(information(i, j));
        }
    }
    return result;
}

template <typename Scalar>
reml_summary::Estimate reml_summary::calculate_hsq(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout& layout, const VpEstimates& phenotypic_variance_estimates, int component) {
    const double component_variance = value(varcmp[component]);
    const double component_variance_sampling_variance = value(information(component, component));
    double component_phenotypic_covariance = 0.0;

    std::vector<int>::const_iterator position =
        std::find(layout.trait1_.begin(), layout.trait1_.end(), component);
    if (position != layout.trait1_.end()) {
        for (int j : layout.trait1_) component_phenotypic_covariance += value(information(*position, j));
        const double phenotypic_variance = phenotypic_variance_estimates.trait1_.estimate_, phenotypic_variance_sampling_variance = phenotypic_variance_estimates.trait1_.sampling_variance_;
        Estimate result;
        result.estimate_ = component_variance / phenotypic_variance;
        result.sampling_variance_ = (component_variance / phenotypic_variance) * (component_variance / phenotypic_variance) * (component_variance_sampling_variance / (component_variance * component_variance) + phenotypic_variance_sampling_variance / (phenotypic_variance * phenotypic_variance) - (2 * component_phenotypic_covariance) / (component_variance * phenotypic_variance));
        return result;
    }

    position = std::find(layout.trait2_.begin(), layout.trait2_.end(), component);
    if (position != layout.trait2_.end()) {
        for (int j : layout.trait2_) component_phenotypic_covariance += value(information(*position, j));
        const double phenotypic_variance_trait2 = phenotypic_variance_estimates.trait2_.estimate_, phenotypic_variance_trait2_sampling_variance = phenotypic_variance_estimates.trait2_.sampling_variance_;
        Estimate result;
        result.estimate_ = component_variance / phenotypic_variance_trait2;
        result.sampling_variance_ = (component_variance / phenotypic_variance_trait2) * (component_variance / phenotypic_variance_trait2) * (component_variance_sampling_variance / (component_variance * component_variance) + phenotypic_variance_trait2_sampling_variance / (phenotypic_variance_trait2 * phenotypic_variance_trait2) - (2 * component_phenotypic_covariance) / (component_variance * phenotypic_variance_trait2));
        return result;
    }

    return Estimate{-2.0, -2.0};
}

template <typename Scalar>
reml_summary::Estimate reml_summary::calculate_sum_hsq(
    const Vector<Scalar>& varcmp, const Matrix<Scalar>& information,
    const VarianceLayout&, const VpEstimates& phenotypic_variance_estimates) {
    const auto component_count = static_cast<int>(varcmp.size());
    double genetic_variance_sum = 0.0, genetic_variance_sum_sampling_variance = 0.0, genetic_phenotypic_covariance = 0.0;
    for (int i = 0; i < component_count - 1; i++) {
        genetic_variance_sum += value(varcmp[i]);
        for (int j = 0; j < component_count - 1; j++) {
            genetic_variance_sum_sampling_variance += value(information(i, j));
        }
        for (int j = 0; j < component_count; j++) {
            genetic_phenotypic_covariance += value(information(i, j));
        }
    }
    Estimate result;
    const double phenotypic_variance = phenotypic_variance_estimates.trait1_.estimate_, phenotypic_variance_sampling_variance = phenotypic_variance_estimates.trait1_.sampling_variance_;
    result.estimate_ = genetic_variance_sum / phenotypic_variance;
    result.sampling_variance_ = (genetic_variance_sum / phenotypic_variance) * (genetic_variance_sum / phenotypic_variance) * (genetic_variance_sum_sampling_variance / (genetic_variance_sum * genetic_variance_sum) + phenotypic_variance_sampling_variance / (phenotypic_variance * phenotypic_variance) - (2 * genetic_phenotypic_covariance) / (genetic_variance_sum * phenotypic_variance));
    return result;
}

template reml_summary::VpEstimates reml_summary::calculate_vp<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&);
template reml_summary::VpEstimates reml_summary::calculate_vp<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&);

template reml_summary::Estimate reml_summary::calculate_hsq<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&,
    const VpEstimates&, int);
template reml_summary::Estimate reml_summary::calculate_hsq<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&,
    const VpEstimates&, int);

template reml_summary::Estimate reml_summary::calculate_sum_hsq<float>(
    const Vector<float>&, const Matrix<float>&, const VarianceLayout&,
    const VpEstimates&);
template reml_summary::Estimate reml_summary::calculate_sum_hsq<double>(
    const Vector<double>&, const Matrix<double>&, const VarianceLayout&,
    const VpEstimates&);
