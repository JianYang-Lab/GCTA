#ifndef LD_SEARCH_H
#define LD_SEARCH_H

#include <functional>
#include <string>
#include <vector>

namespace LDSearch {
    using GenotypeReader = std::function<void(int, std::vector<double> &)>;

    struct Input {
        const std::vector<int> &targets;
        double windowSize;
        double alpha;
        bool includeSelf;
        const std::vector<int> &include;
        const std::vector<int> &chromosomes;
        const std::vector<int> &positions;
        const std::vector<std::string> &snpNames;
        const GenotypeReader &readGenotype;
    };

    struct Result {
        std::vector<std::vector<std::string>> snp;
        std::vector<std::vector<double>> r;
        std::vector<double> r2;
        std::vector<double> mdR2;
        std::vector<double> maxR2;
        std::vector<std::string> maxR2Snp;
        std::vector<double> dL;
        std::vector<double> dR;
        std::vector<int> K;
        std::vector<std::string> leftSnp;
        std::vector<std::string> rightSnp;
    };

    Result estimate(const Input &input);
    void writeBlocks(const Input &input, const std::vector<double> &mu,
                     const std::string &outputPrefix);
}

#endif
