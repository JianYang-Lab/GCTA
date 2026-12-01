#ifndef GCTA2_MULTI_FILE_MERGE_H
#define GCTA2_MULTI_FILE_MERGE_H

#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace MultiFileMerge {
    struct FamRecords {
        std::vector<std::string> fid;
        std::vector<std::string> pid;
        std::vector<std::string> faId;
        std::vector<std::string> moId;
        std::vector<int> sex;
        std::vector<double> pheno;
    };

    // First pass initializes idMap/keep from the records; later passes verify
    // fa/mo/sex/pheno consistency, individual order and no unexpected IDs.
    // Returns the number of kept individuals after the merge step.
    int updateKeep(const FamRecords &records,
                   const std::string &famfile,
                   FamRecords &merged,
                   std::map<std::string, int> &idMap,
                   std::vector<int> &keep);

    struct BimRecords {
        std::vector<int> chr;
        std::vector<std::string> snpId;
        std::vector<double> genetDst;
        std::vector<int> bp;
        std::vector<std::string> allele1;
        std::vector<std::string> allele2;
    };

    // Renames duplicated SNP IDs to chr:c+1:bp:a1a2 (warn once per duplicate)
    // and records file:row positions in snpNamePerChr. Appends to merged vectors.
    void updateInclude(BimRecords &records, int fileIndex,
                       std::map<std::string, std::string> &snpNamePerChr,
                       BimRecords &merged);

    // Removes entries of chrMap whose SNP is absent from idMap.
    void pruneChrMap(std::map<std::string, std::string> &chrMap,
                     const std::map<std::string, int> &idMap);
    // Splits each "file:row" position from snpNamePerChr, groups the pairs by
    // file and maps them to raw SNP indices; each file's list is stable-sorted.
    void retrieveSnp(const std::map<std::string, std::string> &snpNamePerChr,
                     const std::map<std::string, int> &snpIdMap,
                     std::vector<std::vector<std::pair<int, int>>> &rsnp,
                     int fileCount);
}

#endif
