#ifndef REML_SAMPLE_LAYOUT_H
#define REML_SAMPLE_LAYOUT_H

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace REMLSampleLayout {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // ids holds FID:IID for every keep entry in keep order. idRows maps each
    // distinct ID to its first keep row because the legacy map was filled with
    // insert, so repeated keep entries add ids but not map entries.
    struct SampleMap {
        std::vector<std::string> ids;
        std::map<std::string, int> idRows;
    };

    SampleMap makeSampleMap(const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds, const std::vector<int> &keep);

    // Row i of every member is the sample at keep[i], so ids and the phenotype
    // follow the caller's keep order rather than any input file order. idRows
    // keeps the first row of a repeated FID:IID because the legacy map was
    // filled with insert.
    template<typename Scalar>
    struct Layout {
        std::vector<std::string> ids;
        std::map<std::string, int> idRows;
        Vector<Scalar> phenotype;
    };

    // The phenotype vector has sampleCount zero rows, which need not match the
    // map size when keep repeats an ID. Records are processed in phenotype-file
    // order: IDs absent from idRows are skipped, a later record for the same ID
    // overwrites an earlier one, and the selected trait is 1-based. Selected
    // values are converted with atof, so a numeric prefix is accepted and an
    // unparsable value becomes zero.
    template<typename Scalar>
    Vector<Scalar> fillPhenotype(
        const std::map<std::string, int> &idRows, int sampleCount,
        const std::vector<std::string> &phenotypeIds,
        const std::vector<std::vector<std::string>> &phenotypeValues,
        int selectedTrait);

    extern template Vector<float> fillPhenotype<float>(
        const std::map<std::string, int> &, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int);
    extern template Vector<double> fillPhenotype<double>(
        const std::map<std::string, int> &, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int);

    // makeSampleMap followed by fillPhenotype; the signature is kept for the
    // existing univariate HE callers.
    template<typename Scalar>
    Layout<Scalar> alignPhenotype(
        const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds,
        const std::vector<int> &keep,
        const std::vector<std::string> &phenotypeIDs,
        const std::vector<std::vector<std::string>> &phenotypeValues,
        int selectedTrait);

    extern template Layout<float> alignPhenotype<float>(
        const std::vector<std::string> &, const std::vector<std::string> &,
        const std::vector<int> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int);
    extern template Layout<double> alignPhenotype<double>(
        const std::vector<std::string> &, const std::vector<std::string> &,
        const std::vector<int> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int);

    // The stacked bivariate phenotype is trait 1 for the samples measured for
    // trait 1, followed by trait 2 for the samples measured for trait 2. n1
    // and n2 are the stacked segment lengths; nms1 and nms2 hold the keep
    // positions that contributed a value and can be shorter than the segment
    // when a repeated phenotype record overwrites an earlier one. ySsq and
    // y2Ssq use n-1 in the denominator, and ignoreCe is the residual
    // covariance decision after the legacy overlap rule.
    template<typename Scalar>
    struct BivariateLayout {
        Vector<Scalar> y;
        int n1 = 0;
        int n2 = 0;
        std::vector<int> nms1;
        std::vector<int> nms2;
        int two_tr_comm = 0;
        double ySsq = 0.0;
        double y2Ssq = 0.0;
        bool ignoreCe = false;
    };

    // idRows is the caller-owned map from FID:IID to a row in keep order and
    // keepCount is the number of rows. Records are read in phenotype-file
    // order: IDs absent from idRows are skipped, only the exact strings "NA"
    // and "-9" are missing, and every raw selected string is assigned even
    // when missing so a later record wins. n1 and n2 count each matching
    // nonmissing record before that assignment, so repeats can make a count
    // exceed its nms size and leave zero tail entries. nms1 and nms2 are keep
    // positions; two_tr_comm counts positions whose final strings are
    // measured for both traits. Selected traits are 1-based and converted
    // with atof. The segment variances log the legacy infinite-variance error.
    // An incoming ignoreCe is kept as-is; otherwise zero overlap or overlap
    // below 10% of keepCount suppresses the residual covariance and logs the
    // legacy note, while exactly 10% retains it.
    template<typename Scalar>
    BivariateLayout<Scalar> alignBivariate(
        const std::map<std::string, int> &idRows,
        int keepCount,
        const std::vector<std::string> &phenotypeIDs,
        const std::vector<std::vector<std::string>> &phenotypeValues,
        int selectedTrait,
        int secondTrait,
        bool ignoreResidualCovariance);

    extern template BivariateLayout<float> alignBivariate<float>(
        const std::map<std::string, int> &, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, int, bool);
    extern template BivariateLayout<double> alignBivariate<double>(
        const std::map<std::string, int> &, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, int, bool);
}

#endif
