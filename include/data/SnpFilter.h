#ifndef GCTA2_SNP_FILTER_H
#define GCTA2_SNP_FILTER_H

#include <map>
#include <string>
#include <vector>

namespace SnpFilter {
    struct Result {
        std::map<std::string, int> snpNameMap;
        std::vector<int> include;
    };

    // Removes SNPs with mu/2 <= maf on either tail; the include list is
    // stable-sorted by raw index, matching the legacy filter.
    Result filterMafMin(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &mu, double maf);
    // Removes SNPs with mu/2 > maxMaf on both tails; values exactly at
    // maxMaf are kept.
    Result filterMafMax(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &mu, double maxMaf);

    // Names of SNPs on chrTarget within windSize of bpTarget, in include order.
    std::vector<std::string> namesInRegion(
        const std::vector<int> &include, const std::vector<int> &chr,
        const std::vector<int> &bp, const std::vector<std::string> &snpName,
        int chrTarget, int bpTarget, int windSize);
    // Keeps SNPs whose chromosome is within [chrStart, chrEnd].
    Result filterChrRange(const std::map<std::string, int> &snpNameMap,
                          const std::vector<int> &chr, int chrStart, int chrEnd);
}

#endif
