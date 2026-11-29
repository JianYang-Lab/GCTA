#ifndef REML_SAMPLE_LAYOUT_H
#define REML_SAMPLE_LAYOUT_H

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace REMLSampleLayout {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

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

    // The phenotype vector is zero for every kept sample and is filled in
    // phenotype-file order: records whose ID is absent from idRows are
    // skipped, a later record for the same ID overwrites an earlier one, and
    // the selected trait is 1-based. Selected values are converted with atof,
    // so a numeric prefix is accepted and an unparsable value becomes zero.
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
}

#endif
