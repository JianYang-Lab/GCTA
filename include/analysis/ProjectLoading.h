#ifndef PROJECT_LOADING_H
#define PROJECT_LOADING_H

#include <string>
#include <vector>

namespace ProjectLoading {
    struct Input {
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        std::vector<int> &include;
        const std::vector<std::string> &snpNames;
        const std::vector<std::string> &firstAlleles;
        const std::vector<std::string> &secondAlleles;
        std::vector<std::string> &referenceAlleles;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
    };

    template<typename T>
    void project(const std::string &loadingPrefix, const std::string &outputPrefix,
                 int outputCount, const Input &input);

    extern template void project<float>(const std::string &, const std::string &, int, const Input &);
    extern template void project<double>(const std::string &, const std::string &, int, const Input &);
}

#endif
