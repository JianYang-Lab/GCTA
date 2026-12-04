#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace reml_sample_layout {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

// ids_ holds FID:IID for every keep entry in keep order. id_rows_ maps each
// distinct ID to its first keep row because the legacy map was filled with
// insert, so repeated keep entries add ids but not map entries.
struct SampleMap {
    std::vector<std::string> ids_;
    std::map<std::string, int> id_rows_;
};

SampleMap make_sample_map(const std::vector<std::string>& family_ids,
                          const std::vector<std::string>& individual_ids, const std::vector<int>& keep);

// Row i of every member is the sample at keep[i], so ids and the phenotype
// follow the caller's keep order rather than any input file order. id_rows_
// keeps the first row of a repeated FID:IID because the legacy map was
// filled with insert.
template <typename Scalar>
struct Layout {
    std::vector<std::string> ids_;
    std::map<std::string, int> id_rows_;
    Vector<Scalar> phenotype_;
};

// The phenotype vector has sample_count zero rows, which need not match the
// map size when keep repeats an ID. Records are processed in phenotype-file
// order: IDs absent from id_rows_ are skipped, a later record for the same ID
// overwrites an earlier one, and the selected trait is 1-based. Selected
// values are converted with atof, so a numeric prefix is accepted and an
// unparsable value becomes zero.
template <typename Scalar>
Vector<Scalar> fill_phenotype(
    const std::map<std::string, int>& id_rows, int sample_count,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait);

extern template Vector<float> fill_phenotype<float>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
extern template Vector<double> fill_phenotype<double>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

// make_sample_map followed by fill_phenotype; the signature is kept for the
// existing univariate HE callers.
template <typename Scalar>
Layout<Scalar> align_phenotype(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait);

extern template Layout<float> align_phenotype<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
extern template Layout<double> align_phenotype<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

// The stacked bivariate phenotype is trait 1 for the samples measured for
// trait 1, followed by trait 2 for the samples measured for trait 2. n1_
// and n2_ are the stacked segment lengths; nms1_ and nms2_ hold the keep
// positions that contributed a value and can be shorter than the segment
// when a repeated phenotype record overwrites an earlier one. y_ssq_ and
// y2_ssq_ use n-1 in the denominator, and ignore_ce_ is the residual
// covariance decision after the legacy overlap rule.
template <typename Scalar>
struct BivariateLayout {
    Vector<Scalar> phenotype_;
    int n1_ = 0;
    int n2_ = 0;
    std::vector<int> nms1_;
    std::vector<int> nms2_;
    int two_tr_comm_ = 0;
    double y_ssq_ = 0.0;
    double y2_ssq_ = 0.0;
    bool ignore_ce_ = false;
};

// id_rows_ is the caller-owned map from FID:IID to a row in keep order and
// keep_count is the number of rows. Records are read in phenotype-file
// order: IDs absent from id_rows_ are skipped, only the exact strings "NA"
// and "-9" are missing, and every raw selected string is assigned even
// when missing so a later record wins. n1 and n2 count each matching
// nonmissing record before that assignment, so repeats can make a count
// exceed its nms size and leave zero tail entries. nms1 and nms2 are keep
// positions; two_tr_comm_ counts positions whose final strings are
// measured for both traits. Selected traits are 1-based and converted
// with atof. The segment variances log the legacy infinite-variance error.
// An incoming ignore_ce is kept as-is; otherwise zero overlap or overlap
// below 10% of keep_count suppresses the residual covariance and logs the
// legacy note, while exactly 10% retains it.
template <typename Scalar>
BivariateLayout<Scalar> align_bivariate(
    const std::map<std::string, int>& id_rows,
    int keep_count,
    const std::vector<std::string>& phenotype_ids,
    const std::vector<std::vector<std::string>>& phenotype_values,
    int selected_trait,
    int second_trait,
    bool ignore_residual_covariance);

extern template BivariateLayout<float> align_bivariate<float>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
extern template BivariateLayout<double> align_bivariate<double>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
} // namespace reml_sample_layout
