#include "data/MultiFileMerge.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <algorithm>
#include <cstdlib>
#include <sstream>

namespace MultiFileMerge {
    int updateKeep(const FamRecords &records,
                   const std::string &famfile,
                   FamRecords &merged,
                   std::map<std::string, int> &idMap,
                   std::vector<int> &keep) {
        const int nindi_buf = records.fid.size();
        if (merged.fid.empty()) {
            merged = records;
            keep.clear();
            idMap.clear();
            int size = 0;
            for (int i = 0; i < nindi_buf; i++) {
                keep.push_back(i);
                idMap.insert(std::make_pair(merged.fid[i] + ":" + merged.pid[i], i));
                if (size == static_cast<int>(idMap.size())) {
                    LOGGER.e(0, "duplicated individual IDs found: " + merged.fid[i] + " " + merged.pid[i] + ".");
                }
                size = idMap.size();
            }
        } else {
            for (int i = 0; i < nindi_buf; i++) {
                const std::string indi_str = records.fid[i] + ":" + records.pid[i];
                const auto iter = idMap.find(indi_str);
                if (iter != idMap.end()) {
                    const int indx = iter->second;
                    if (records.faId[i] != merged.faId[indx]) {
                        LOGGER.e(0, "inconsistent paternal IDs found, " + records.fid[i] + " " + records.pid[i] + ", from [" + famfile + "].");
                    }
                    if (records.moId[i] != merged.moId[indx]) {
                        LOGGER.e(0, "inconsistent maternal IDs found, " + records.fid[i] + " " + records.pid[i] + ", from [" + famfile + "].");
                    }
                    if (records.sex[i] != merged.sex[indx]) {
                        LOGGER.e(0, "inconsistent gender found, " + records.fid[i] + " " + records.pid[i] + ", from [" + famfile + "].");
                    }
                    if (records.pheno[i] != merged.pheno[indx]) {
                        LOGGER.e(0, "inconsistent phenotype found, " + records.fid[i] + " " + records.pid[i] + ", from [" + famfile + "].");
                    }
                    if (i != indx) {
                        LOGGER.e(0, "inconsistent order of individuals found from [" + famfile + "]. Please make sure that the order of individuals is the same across the fam files.");
                    }
                } else {
                    LOGGER.e(0, "unexpected individual ID found, " + records.fid[i] + " " + records.pid[i] + ", from [" + famfile + "].");
                }
            }
        }
        return keep.size();
    }

    namespace {
        std::string duplicatedSnpName(const std::string &name, int chr, int bp,
                                       const std::string &a1, const std::string &a2) {
            std::stringstream ss;
            ss << "chr" << chr + 1 << ":" << bp << ":" << a1 << a2;
            LOGGER.w(0, "Duplicated SNP ID " + name + " has been changed to " + ss.str() + ".");
            return ss.str();
        }
    }

    void updateInclude(BimRecords &records, int fileIndex,
                       std::map<std::string, std::string> &snpNamePerChr,
                       BimRecords &merged) {
        for (size_t i = 0; i < records.snpId.size(); i++) {
            if (snpNamePerChr.find(records.snpId[i]) != snpNamePerChr.end()) {
                records.snpId[i] = duplicatedSnpName(records.snpId[i], records.chr[i],
                                                     records.bp[i], records.allele1[i], records.allele2[i]);
            }
            snpNamePerChr.insert(std::make_pair(records.snpId[i],
                                                std::to_string(fileIndex) + ":" + std::to_string(i)));
        }

        merged.chr.insert(merged.chr.end(), records.chr.begin(), records.chr.end());
        merged.snpId.insert(merged.snpId.end(), records.snpId.begin(), records.snpId.end());
        merged.genetDst.insert(merged.genetDst.end(), records.genetDst.begin(), records.genetDst.end());
        merged.bp.insert(merged.bp.end(), records.bp.begin(), records.bp.end());
        merged.allele1.insert(merged.allele1.end(), records.allele1.begin(), records.allele1.end());
        merged.allele2.insert(merged.allele2.end(), records.allele2.begin(), records.allele2.end());
    }

    // Removes entries of chrMap whose SNP is absent from idMap.
    void pruneChrMap(std::map<std::string, std::string> &chrMap,
                     const std::map<std::string, int> &idMap) {
        std::map<std::string, std::string> buffer(chrMap);
        for (const auto &item : idMap) buffer.erase(item.first);
        for (const auto &item : buffer) chrMap.erase(item.first);
    }

    // Splits each "file:row" position from snpNamePerChr, groups the pairs by
    // file and maps them to raw SNP indices; each file's list is stable-sorted.
    void retrieveSnp(const std::map<std::string, std::string> &snpNamePerChr,
                     const std::map<std::string, int> &snpIdMap,
                     std::vector<std::vector<std::pair<int, int>>> &rsnp,
                     int fileCount) {
        rsnp.clear();
        rsnp.resize(fileCount);
        // Legacy parallel iteration: both maps are keyed by the same SNP names
        // with identical ordering, so index-walking preserves the pairing.
        auto iter2 = snpIdMap.begin();
        for (auto iter1 = snpNamePerChr.begin(); iter1 != snpNamePerChr.end(); iter1++, iter2++) {
            std::vector<std::string> fields;
            const std::string position = iter1->second;
            const char separator[] = ":";
            const int count = split_legacy_string(position, fields, separator);
            (void)count;
            const int fileIndex = std::atoi(fields[0].c_str());
            rsnp[fileIndex].push_back(std::make_pair(std::atoi(fields[1].c_str()), iter2->second));
        }
        for (int i = 0; i < fileCount; i++) {
            std::stable_sort(rsnp[i].begin(), rsnp[i].end());
        }
    }
}
