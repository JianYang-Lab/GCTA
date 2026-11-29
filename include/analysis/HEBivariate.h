#ifndef HE_BIVARIATE_H
#define HE_BIVARIATE_H

#include "analysis/HERegression.h"

#include <string>
#include <vector>

namespace HEBivariate {
    template<typename Scalar>
    struct Input {
        const HERegression::Vector<Scalar> &firstPhenotype;
        const HERegression::Vector<Scalar> &secondPhenotype;
        const std::vector<int> &firstGrmKeep;
        const std::vector<int> &secondGrmKeep;
        int grmIndividuals;
        const std::vector<HERegression::Reader> &readers;
        const HERegression::Finalize &closeInputs;
        const std::string &outputPrefix;
    };

    template<typename Scalar>
    struct Layout {
        HERegression::Vector<Scalar> firstPhenotype;
        HERegression::Vector<Scalar> secondPhenotype;
        std::vector<int> firstGrmKeep;
        std::vector<int> secondGrmKeep;
    };

    template<typename Scalar>
    Layout<Scalar> alignPhenotypes(const std::vector<std::string> &commonIds,
                                   const std::vector<std::string> &phenotypeIds,
                                   const std::vector<std::vector<std::string>> &phenotypeValues,
                                   int selectedTrait, int secondTrait,
                                   const std::vector<std::string> &grmIds);

    template<typename Scalar>
    void run(const Input<Scalar> &input);

    extern template Layout<float> alignPhenotypes<float>(
        const std::vector<std::string> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, int,
        const std::vector<std::string> &);
    extern template Layout<double> alignPhenotypes<double>(
        const std::vector<std::string> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, int,
        const std::vector<std::string> &);

    extern template void run<float>(const Input<float> &);
    extern template void run<double>(const Input<double> &);
}

#endif
