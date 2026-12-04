#include "data/individual/MultiFileMerge.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace multi_file_merge {
int update_keep(const FamRecords& records,
                const std::string& famfile,
                FamRecords& merged,
                std::map<std::string, int>& id_map,
                std::vector<int>& keep) {
    const int nindi_buf = records.fid_.size();
    if (merged.fid_.empty()) {
        merged = records;
        keep.clear();
        id_map.clear();
        int size = 0;
        for (int i = 0; i < nindi_buf; i++) {
            keep.push_back(i);
            id_map.insert(std::make_pair(merged.fid_[i] + ":" + merged.pid_[i], i));
            if (size == static_cast<int>(id_map.size())) {
                LOGGER.e(0, "duplicated individual IDs found: " + merged.fid_[i] + " " + merged.pid_[i] + ".");
            }
            size = id_map.size();
        }
    } else {
        for (int i = 0; i < nindi_buf; i++) {
            const std::string indi_str = records.fid_[i] + ":" + records.pid_[i];
            const auto iter = id_map.find(indi_str);
            if (iter != id_map.end()) {
                const int indx = iter->second;
                if (records.fa_id_[i] != merged.fa_id_[indx]) {
                    LOGGER.e(0, "inconsistent paternal IDs found, " + records.fid_[i] + " " + records.pid_[i] + ", from [" + famfile + "].");
                }
                if (records.mo_id_[i] != merged.mo_id_[indx]) {
                    LOGGER.e(0, "inconsistent maternal IDs found, " + records.fid_[i] + " " + records.pid_[i] + ", from [" + famfile + "].");
                }
                if (records.sex_[i] != merged.sex_[indx]) {
                    LOGGER.e(0, "inconsistent gender found, " + records.fid_[i] + " " + records.pid_[i] + ", from [" + famfile + "].");
                }
                if (records.pheno_[i] != merged.pheno_[indx]) {
                    LOGGER.e(0, "inconsistent phenotype found, " + records.fid_[i] + " " + records.pid_[i] + ", from [" + famfile + "].");
                }
                if (i != indx) {
                    LOGGER.e(0, "inconsistent order of individuals found from [" + famfile + "]. Please make sure that the order of individuals is the same across the fam files.");
                }
            } else {
                LOGGER.e(0, "unexpected individual ID found, " + records.fid_[i] + " " + records.pid_[i] + ", from [" + famfile + "].");
            }
        }
    }
    return keep.size();
}

namespace {
std::string duplicated_snp_name(const std::string& name, int chr, int bp,
                                const std::string& a1, const std::string& a2) {
    std::stringstream ss;
    ss << "chr" << chr + 1 << ":" << bp << ":" << a1 << a2;
    LOGGER.w(0, "Duplicated SNP ID " + name + " has been changed to " + ss.str() + ".");
    return ss.str();
}
} // namespace

void update_include(BimRecords& records, int file_index,
                    std::map<std::string, std::string>& snp_name_per_chr,
                    BimRecords& merged) {
    for (size_t i = 0; i < records.snp_id_.size(); i++) {
        if (snp_name_per_chr.find(records.snp_id_[i]) != snp_name_per_chr.end()) {
            records.snp_id_[i] = duplicated_snp_name(records.snp_id_[i], records.chr_[i],
                                                     records.bp_[i], records.allele1_[i], records.allele2_[i]);
        }
        snp_name_per_chr.insert(std::make_pair(records.snp_id_[i],
                                               std::to_string(file_index) + ":" + std::to_string(i)));
    }

    merged.chr_.insert(merged.chr_.end(), records.chr_.begin(), records.chr_.end());
    merged.snp_id_.insert(merged.snp_id_.end(), records.snp_id_.begin(), records.snp_id_.end());
    merged.genet_dst_.insert(merged.genet_dst_.end(), records.genet_dst_.begin(), records.genet_dst_.end());
    merged.bp_.insert(merged.bp_.end(), records.bp_.begin(), records.bp_.end());
    merged.allele1_.insert(merged.allele1_.end(), records.allele1_.begin(), records.allele1_.end());
    merged.allele2_.insert(merged.allele2_.end(), records.allele2_.begin(), records.allele2_.end());
}

// Removes entries of chrMap whose SNP is absent from idMap.
void prune_chr_map(std::map<std::string, std::string>& chr_map,
                   const std::map<std::string, int>& id_map) {
    std::map<std::string, std::string> chr_map_copy(chr_map);
    for (const auto& item : id_map) chr_map_copy.erase(item.first);
    for (const auto& item : chr_map_copy) chr_map.erase(item.first);
}

// Splits each "file:row" position from snpNamePerChr, groups the pairs by
// file and maps them to raw SNP indices; each file's list is stable-sorted.
void retrieve_snp(const std::map<std::string, std::string>& snp_name_per_chr,
                  const std::map<std::string, int>& snp_id_map,
                  std::vector<std::vector<std::pair<int, int>>>& rsnp,
                  int file_count) {
    rsnp.clear();
    rsnp.resize(file_count);
    // Legacy parallel iteration: both maps are keyed by the same SNP names
    // with identical ordering, so index-walking preserves the pairing.
    auto iter2 = snp_id_map.begin();
    for (auto iter1 = snp_name_per_chr.begin(); iter1 != snp_name_per_chr.end(); iter1++, iter2++) {
        std::vector<std::string> fields;
        const std::string position = iter1->second;
        const char separator[] = ":";
        const int count = split_fields(position, fields, separator);
        (void)count;
        const int file_index = std::atoi(fields[0].c_str());
        rsnp[file_index].emplace_back(std::atoi(fields[1].c_str()), iter2->second);
    }
    for (int i = 0; i < file_count; i++) {
        std::stable_sort(rsnp[i].begin(), rsnp[i].end());
    }
}
} // namespace multi_file_merge
