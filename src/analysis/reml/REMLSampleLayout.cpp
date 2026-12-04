#include "analysis/reml/REMLSampleLayout.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstdlib>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

reml_sample_layout::SampleMap reml_sample_layout::make_sample_map(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep) {
    SampleMap samples;
    const auto sample_count = static_cast<int>(keep.size());
    samples.ids_.reserve(keep.size());
    for (int i = 0; i < sample_count; i++) {
        const std::string id =
            family_ids[keep[i]] + ":" + individual_ids[keep[i]];
        samples.ids_.push_back(id);
        samples.id_rows_.insert(std::pair<std::string, int>(id, i));
    }
    return samples;
}

template <typename Scalar>
reml_sample_layout::Vector<Scalar> reml_sample_layout::fill_phenotype(
    const std::map<std::string, int>& id_rows, int sample_count,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait) {
    Vector<Scalar> phenotype = Vector<Scalar>::Zero(sample_count);
    for (std::size_t i = 0; i < phenotype_ids.size(); i++) {
        const std::map<std::string, int>::const_iterator iter =
            id_rows.find(phenotype_ids[i]);
        if (iter == id_rows.end()) continue;
        phenotype(iter->second) = static_cast<Scalar>(
            atof(phenotype_values[i][selected_trait - 1].c_str()));
    }
    return phenotype;
}

template reml_sample_layout::Vector<float> reml_sample_layout::fill_phenotype<float>(
    const std::map<std::string, int>&, int, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
template reml_sample_layout::Vector<double> reml_sample_layout::fill_phenotype<double>(
    const std::map<std::string, int>&, int, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

template <typename Scalar>
reml_sample_layout::Layout<Scalar> reml_sample_layout::align_phenotype(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait) {
    SampleMap samples = make_sample_map(family_ids, individual_ids, keep);
    Layout<Scalar> layout;
    layout.ids_ = std::move(samples.ids_);
    layout.id_rows_ = std::move(samples.id_rows_);
    layout.phenotype_ = fill_phenotype<Scalar>(
        layout.id_rows_, static_cast<int>(keep.size()), phenotype_ids,
        phenotype_values, selected_trait);
    return layout;
}

template reml_sample_layout::Layout<float> reml_sample_layout::align_phenotype<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
template reml_sample_layout::Layout<double> reml_sample_layout::align_phenotype<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

template <typename Scalar>
reml_sample_layout::BivariateLayout<Scalar> reml_sample_layout::align_bivariate(
    const std::map<std::string, int>& id_rows, int keep_count,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait, int second_trait, bool ignore_residual_covariance) {
    BivariateLayout<Scalar> layout;
    std::vector<std::string> ystr1(keep_count), ystr2(keep_count);
    for (std::size_t i = 0; i < phenotype_ids.size(); i++) {
        const std::map<std::string, int>::const_iterator iter =
            id_rows.find(phenotype_ids[i]);
        if (iter == id_rows.end()) continue;

        const std::string& trait1 = phenotype_values[i][selected_trait - 1];
        const std::string& trait2 = phenotype_values[i][second_trait - 1];
        if (trait1 != "NA" && trait1 != "-9") layout.n1_++;
        if (trait2 != "NA" && trait2 != "-9") layout.n2_++;
        ystr1[iter->second] = trait1;
        ystr2[iter->second] = trait2;
    }

    layout.phenotype_ = Vector<Scalar>::Zero(layout.n1_ + layout.n2_);
    for (int i = 0, j = 0, k = 0; i < keep_count; i++) {
        bool trait1_missing = true;
        if (ystr1[i] != "NA" && ystr1[i] != "-9") {
            layout.phenotype_(j) = static_cast<Scalar>(atof(ystr1[i].c_str()));
            layout.nms1_.push_back(i);
            j++;
            trait1_missing = false;
        }
        bool trait2_missing = true;
        if (ystr2[i] != "NA" && ystr2[i] != "-9") {
            layout.phenotype_(layout.n1_ + k) =
                static_cast<Scalar>(atof(ystr2[i].c_str()));
            layout.nms2_.push_back(i);
            k++;
            trait2_missing = false;
        }
        if (!trait1_missing && !trait2_missing) layout.two_tr_comm_++;
    }

    const Vector<Scalar> y1_tmp = layout.phenotype_.segment(0, layout.n1_).array() - layout.phenotype_.segment(0, layout.n1_).mean();
    layout.y_ssq_ = y1_tmp.squaredNorm() / (layout.n1_ - 1.0);
    if (!(std::fabs(layout.y_ssq_) < 1e30)) {
        LOGGER.e(0, "the phenotypic variance for trait 1 is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
    }
    const Vector<Scalar> y2_tmp = layout.phenotype_.segment(layout.n1_, layout.n2_).array() - layout.phenotype_.segment(layout.n1_, layout.n2_).mean();
    layout.y2_ssq_ = y2_tmp.squaredNorm() / (layout.n2_ - 1.0);
    if (!(std::fabs(layout.y2_ssq_) < 1e30)) {
        LOGGER.e(0, "the phenotypic variance for trait 2 is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
    }
    LOGGER << layout.nms1_.size()
           << " non-missing phenotypes for trait #1 and " << layout.nms2_.size()
           << " for trait #2" << std::endl;

    layout.ignore_ce_ = ignore_residual_covariance;
    if (!layout.ignore_ce_) {
        if (layout.two_tr_comm_ == 0) {
            layout.ignore_ce_ = true;
            LOGGER << "Note: the residual covariance component is ignored because no individuals were measured for both traits." << std::endl;
        } else if ((double)layout.two_tr_comm_ / (double)keep_count < 0.1) {
            layout.ignore_ce_ = true;
            LOGGER << "Note: the residual covariance component is ignored because < 10% of individuals were measured for both traits." << std::endl;
        }
    }
    return layout;
}

template reml_sample_layout::BivariateLayout<float>
reml_sample_layout::align_bivariate<float>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
template reml_sample_layout::BivariateLayout<double>
reml_sample_layout::align_bivariate<double>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
