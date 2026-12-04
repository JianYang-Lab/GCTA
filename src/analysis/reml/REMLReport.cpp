#include "analysis/reml/REMLReport.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/stat/Distributions.h"
#include "analysis/stat/LiabilityScale.h"
#include "analysis/reml/REMLSummary.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <ios>
#include <ostream>
#include <string>
#include <vector>

namespace {

bool active(const reml_report::CaseControl& trait) {
    return trait.is_case_control_ && trait.prevalence_ > -1.0;
}

double half_chi_square_upper(std::size_t degrees_of_freedom, double statistic) {
    return 0.5 * distributions::chi_square_upper(
                     static_cast<double>(degrees_of_freedom), statistic);
}

} // namespace

template <typename Scalar>
void reml_report::write(const Input<Scalar>& input) {
    const auto component_count = static_cast<int>(input.variance_components_.size());
    const bool bivariate = input.bivariate_.has_value();

    reml_summary::Estimate sum_hsq;
    if (!bivariate && component_count > 2) {
        sum_hsq = reml_summary::calculate_sum_hsq(
            input.variance_components_, input.information_, input.variance_layout_,
            input.phenotypic_variance_);
    }

    LOGGER << "\nSummary result of REML analysis:" << std::endl;
    LOGGER << "Source\tVariance\tSE" << std::fixed << LOGGER.setprecision(6)
           << std::endl;
    for (int i = 0; i < component_count; i++) {
        LOGGER << input.variable_names_[i] << "\t" << input.variance_components_[i]
               << "\t" << std::sqrt(input.information_(i, i)) << std::endl;
    }
    if (bivariate) {
        LOGGER << "Vp_tr1\t" << input.phenotypic_variance_.trait1_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait1_.sampling_variance_) << std::endl;
        LOGGER << "Vp_tr2\t" << input.phenotypic_variance_.trait2_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait2_.sampling_variance_) << std::endl;
        const int num_trait_pairs = static_cast<int>(input.bivariate_->trait1_.size()) - 1;
        for (int i = 0, j = 0; i < num_trait_pairs;
             i++, j += 2) {
            const reml_summary::Estimate& trait1 =
                input.heritability_[input.bivariate_->trait1_[i]];
            LOGGER << input.heritability_names_[j] << "\t" << trait1.estimate_ << "\t"
                   << std::sqrt(trait1.sampling_variance_) << std::endl;
            const reml_summary::Estimate& trait2 =
                input.heritability_[input.bivariate_->trait2_[i]];
            LOGGER << input.heritability_names_[j + 1] << "\t" << trait2.estimate_
                   << "\t" << std::sqrt(trait2.sampling_variance_) << std::endl;
        }
    } else {
        LOGGER << "Vp\t" << input.phenotypic_variance_.trait1_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait1_.sampling_variance_) << std::endl;
        for (std::size_t i = 0; i < input.heritability_.size(); i++) {
            LOGGER << input.heritability_names_[i] << "\t"
                   << input.heritability_[i].estimate_ << "\t"
                   << std::sqrt(input.heritability_[i].sampling_variance_) << std::endl;
        }
        if (component_count > 2) {
            LOGGER << "\nSum of V(G)/Vp\t" << sum_hsq.estimate_ << "\t"
                   << std::sqrt(sum_hsq.sampling_variance_) << std::endl;
        }
    }

    if (active(input.trait1_) || active(input.trait2_)) {
        LOGGER << "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:"
               << std::endl;
        if (bivariate) {
            if (input.trait1_.is_case_control_) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait1_.case_proportion_
                       << " for trait #1; User-specified disease prevalence = "
                       << input.trait1_.prevalence_ << " for trait #1" << std::endl;
            }
            if (input.trait2_.is_case_control_) {
                LOGGER << "Proportion of cases in the sample = "
                       << input.trait2_.case_proportion_
                       << " for trait #2; User-specified disease prevalence = "
                       << input.trait2_.prevalence_ << " for trait #2" << std::endl;
            }
            const int num_trait_pairs = static_cast<int>(input.bivariate_->trait1_.size()) - 1;
            for (int i = 0, j = 0;
                 i < num_trait_pairs;
                 i++, j += 2) {
                if (input.trait1_.is_case_control_) {
                    const reml_summary::Estimate& trait1 =
                        input.heritability_[input.bivariate_->trait1_[i]];
                    LOGGER << input.heritability_names_[j] << "_L\t"
                           << liability_scale::transform_heritability(
                                  input.trait1_.case_proportion_,
                                  input.trait1_.prevalence_, trait1.estimate_)
                           << "\t"
                           << liability_scale::transform_heritability(
                                  input.trait1_.case_proportion_,
                                  input.trait1_.prevalence_,
                                  std::sqrt(trait1.sampling_variance_))
                           << std::endl;
                }
                if (input.trait2_.is_case_control_) {
                    const reml_summary::Estimate& trait2 =
                        input.heritability_[input.bivariate_->trait2_[i]];
                    LOGGER << input.heritability_names_[j + 1] << "_L\t"
                           << liability_scale::transform_heritability(
                                  input.trait2_.case_proportion_,
                                  input.trait2_.prevalence_, trait2.estimate_)
                           << "\t"
                           << liability_scale::transform_heritability(
                                  input.trait2_.case_proportion_,
                                  input.trait2_.prevalence_,
                                  std::sqrt(trait2.sampling_variance_))
                           << std::endl;
                }
            }
        } else {
            LOGGER << "(Proportion of cases in the sample = "
                   << input.trait1_.case_proportion_
                   << "; User-specified disease prevalence = "
                   << input.trait1_.prevalence_ << ")" << std::endl;
            for (std::size_t i = 0; i < input.heritability_.size(); i++) {
                LOGGER << input.heritability_names_[i] << "_L\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              input.heritability_[i].estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              std::sqrt(input.heritability_[i].sampling_variance_))
                       << std::endl;
            }
            if (component_count > 2) {
                LOGGER << "\nSum of V(G)_L/Vp\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_, sum_hsq.estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              std::sqrt(sum_hsq.sampling_variance_))
                       << std::endl;
            }
        }
    }

    Vector<Scalar> correlation;
    Vector<Scalar> correlation_variance;
    std::vector<std::string> correlation_names;
    if (bivariate) {
        bivariate_reml::calculate_correlation(
            input.variance_components_, input.information_, *input.bivariate_,
            correlation, correlation_variance, correlation_names);
        for (std::size_t i = 0; i < correlation_names.size(); i++) {
            LOGGER << correlation_names[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlation_variance[i]) << std::endl;
        }
    }

    if (input.print_information_) {
        LOGGER << "\nSampling variance/covariance of the estimates of variance components:"
               << std::endl;
        for (int i = 0; i < component_count; i++) {
            for (int j = 0; j < component_count; j++) {
                LOGGER << std::scientific << input.information_(i, j) << "\t";
            }
            LOGGER << std::endl;
        }
    }

    if (input.estimate_fixed_effects_) {
        LOGGER << std::endl;
        LOGGER << "Estimate" << (input.fixed_effect_covariance_.rows() > 1 ? "s" : "")
               << " of fixed effect"
               << (input.fixed_effect_covariance_.rows() > 1 ? "s" : "") << ":" << std::endl;
        LOGGER << "\nSource\tEstimate\tSE" << std::endl;
        const int num_fixed_effects = static_cast<int>(input.fixed_effect_covariance_.rows());
        for (int i = 0; i < num_fixed_effects; i++) {
            if (i == 0) LOGGER << "mean\t";
            else LOGGER << "X_" << i + 1 << "\t";
            LOGGER << std::fixed << input.fixed_effects_[i] << "\t"
                   << std::sqrt(input.fixed_effect_covariance_(i, i)) << std::endl;
        }
    }

    if (input.estimate_fixed_effect_variance_) {
        LOGGER << std::endl;
        LOGGER << "Variance-covariance matrix of the estimated fixed effect"
               << (input.fixed_effect_covariance_.rows() > 1 ? "s" : "") << ":" << std::endl;
        const int num_fixed_effects = static_cast<int>(input.fixed_effect_covariance_.rows());
        const int num_fixed_effect_columns = static_cast<int>(input.fixed_effect_covariance_.cols());
        for (int i = 0; i < num_fixed_effects;
             i++) {
            for (int j = 0; j < num_fixed_effect_columns;
                 j++) {
                LOGGER << std::fixed << input.fixed_effect_covariance_(i, j) << "\t";
            }
            LOGGER << std::endl;
        }
    }

    const std::string report_file = input.output_prefix_ + ".hsq";
    std::ofstream report(report_file.c_str());
    if (!report) LOGGER.e(0, "cannot open the file [" + report_file + "] to write.");
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    for (int i = 0; i < component_count; i++) {
        report << input.variable_names_[i] << "\t" << input.variance_components_[i]
               << "\t" << std::sqrt(input.information_(i, i)) << std::endl;
    }
    if (bivariate) {
        report << "Vp_tr1\t" << input.phenotypic_variance_.trait1_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait1_.sampling_variance_) << std::endl;
        report << "Vp_tr2\t" << input.phenotypic_variance_.trait2_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait2_.sampling_variance_) << std::endl;
        const int num_trait_pairs = static_cast<int>(input.bivariate_->trait1_.size()) - 1;
        for (int i = 0, j = 0; i < num_trait_pairs;
             i++, j += 2) {
            const reml_summary::Estimate& trait1 =
                input.heritability_[input.bivariate_->trait1_[i]];
            report << input.heritability_names_[j] << "\t" << trait1.estimate_ << "\t"
                   << std::sqrt(trait1.sampling_variance_) << std::endl;
            const reml_summary::Estimate& trait2 =
                input.heritability_[input.bivariate_->trait2_[i]];
            report << input.heritability_names_[j + 1] << "\t" << trait2.estimate_
                   << "\t" << std::sqrt(trait2.sampling_variance_) << std::endl;
        }
    } else {
        report << "Vp\t" << input.phenotypic_variance_.trait1_.estimate_ << "\t"
               << std::sqrt(input.phenotypic_variance_.trait1_.sampling_variance_) << std::endl;
        for (std::size_t i = 0; i < input.heritability_.size(); i++) {
            report << input.heritability_names_[i] << "\t"
                   << input.heritability_[i].estimate_ << "\t"
                   << std::sqrt(input.heritability_[i].sampling_variance_) << std::endl;
        }
        if (component_count > 2) {
            report << "\nSum of V(G)/Vp\t" << sum_hsq.estimate_ << "\t"
                   << std::sqrt(sum_hsq.sampling_variance_) << std::endl;
        }
    }

    if (active(input.trait1_)) {
        report << "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:"
               << std::endl;
        if (bivariate) {
            report << "(Proportion of cases in the sample = "
                   << input.trait1_.case_proportion_
                   << "; User-specified disease prevalence = "
                   << input.trait1_.prevalence_ << " for disease 1 and = "
                   << input.trait2_.prevalence_ << " for disease 2)" << std::endl;
            const int num_trait_pairs = static_cast<int>(input.bivariate_->trait1_.size()) - 1;
            for (int i = 0, j = 0;
                 i < num_trait_pairs;
                 i++, j += 2) {
                const reml_summary::Estimate& trait1 =
                    input.heritability_[input.bivariate_->trait1_[i]];
                report << input.heritability_names_[j] << "_L\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_, trait1.estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              std::sqrt(trait1.sampling_variance_))
                       << std::endl;
                const reml_summary::Estimate& trait2 =
                    input.heritability_[input.bivariate_->trait2_[i]];
                report << input.heritability_names_[j + 1] << "_L\t"
                       << liability_scale::transform_heritability(
                              input.trait2_.case_proportion_,
                              input.trait2_.prevalence_, trait2.estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait2_.case_proportion_,
                              input.trait2_.prevalence_,
                              std::sqrt(trait2.sampling_variance_))
                       << std::endl;
            }
        } else {
            report << "(Proportion of cases in the sample = "
                   << input.trait1_.case_proportion_
                   << "; User-specified disease prevalence = "
                   << input.trait1_.prevalence_ << ")" << std::endl;
            for (std::size_t i = 0; i < input.heritability_.size(); i++) {
                report << input.heritability_names_[i] << "_L\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              input.heritability_[i].estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              std::sqrt(input.heritability_[i].sampling_variance_))
                       << std::endl;
            }
            if (component_count > 2) {
                report << "\nSum of V(G)_L/Vp\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_, sum_hsq.estimate_)
                       << "\t"
                       << liability_scale::transform_heritability(
                              input.trait1_.case_proportion_,
                              input.trait1_.prevalence_,
                              std::sqrt(sum_hsq.sampling_variance_))
                       << std::endl;
            }
        }
    }

    if (bivariate) {
        for (std::size_t i = 0; i < correlation_names.size(); i++) {
            report << correlation_names[i] << "\t" << correlation[i] << "\t"
                   << std::sqrt(correlation_variance[i]) << std::endl;
        }
    }
    report << "logL\t" << std::setprecision(3) << input.log_likelihood_ << std::endl;
    if (input.reduced_model_.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.reduced_model_->log_likelihood_ << std::endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihood_ratio_
               << std::endl;
        report << "df\t" << std::setprecision(1)
               << input.reduced_model_->degrees_of_freedom_ << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << half_chi_square_upper(input.reduced_model_->degrees_of_freedom_,
                                        input.likelihood_ratio_)
               << std::fixed << std::endl;
    }
    if (input.fixed_correlation_model_.has_value()) {
        report << "logL0\t" << std::setprecision(3)
               << input.fixed_correlation_model_->log_likelihood_
               << " (when rG fixed at ";
        const int num_fixed_correlations = static_cast<int>(input.fixed_correlation_model_->values_.size()) - 1;
        for (int i = 0; i < num_fixed_correlations; i++) {
            report << input.fixed_correlation_model_->values_[i] << "\t";
        }
        report << input.fixed_correlation_model_
                      ->values_[input.fixed_correlation_model_->values_.size() - 1]
               << ")" << std::endl;
        report << "LRT\t" << std::setprecision(3) << input.likelihood_ratio_
               << std::endl;
        report << "df\t" << std::setprecision(1)
               << input.fixed_correlation_model_->values_.size() << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4)
               << half_chi_square_upper(
                      input.fixed_correlation_model_->values_.size(),
                      input.likelihood_ratio_)
               << std::fixed << " (one-tailed test)" << std::endl;
    }
    report << "n\t" << input.sample_count_ << std::endl;
    if (input.estimate_fixed_effects_) {
        report << "\nFix_eff\tSE" << std::endl;
        const int num_fixed_effects = static_cast<int>(input.fixed_effect_covariance_.rows());
        for (int i = 0; i < num_fixed_effects; i++) {
            report << std::setprecision(6) << input.fixed_effects_[i] << "\t"
                   << std::sqrt(input.fixed_effect_covariance_(i, i)) << std::endl;
        }
    }

    LOGGER << "\nSummary result of REML analysis has been saved in the file [" +
                  report_file + "]."
           << std::endl;
}

template void reml_report::write<float>(const Input<float>&);
template void reml_report::write<double>(const Input<double>&);
