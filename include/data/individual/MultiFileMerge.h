#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace multi_file_merge {
struct FamRecords {
    std::vector<std::string> fid_;
    std::vector<std::string> pid_;
    std::vector<std::string> fa_id_;
    std::vector<std::string> mo_id_;
    std::vector<int> sex_;
    std::vector<double> pheno_;
};

// First pass initializes idMap/keep from the records; later passes verify
// fa/mo/sex/pheno consistency, individual order and no unexpected IDs.
// Returns the number of kept individuals after the merge step.
int update_keep(const FamRecords& records,
                const std::string& famfile,
                FamRecords& merged,
                std::map<std::string, int>& id_map,
                std::vector<int>& keep);

struct BimRecords {
    std::vector<int> chr_;
    std::vector<std::string> snp_id_;
    std::vector<double> genet_dst_;
    std::vector<int> bp_;
    std::vector<std::string> allele1_;
    std::vector<std::string> allele2_;
};

// Renames duplicated SNP IDs to chr<N>:<bp>:<a1><a2> (N = chr + 1, warn once per duplicate)
// and records file:row positions in snpNamePerChr. Appends to merged vectors.
void update_include(BimRecords& records, int file_index,
                    std::map<std::string, std::string>& snp_name_per_chr,
                    BimRecords& merged);

// Removes entries of chrMap whose SNP is absent from idMap.
void prune_chr_map(std::map<std::string, std::string>& chr_map,
                   const std::map<std::string, int>& id_map);
// Splits each "file:row" position from snpNamePerChr, groups the pairs by
// file and maps them to raw SNP indices; each file's list is stable-sorted.
void retrieve_snp(const std::map<std::string, std::string>& snp_name_per_chr,
                  const std::map<std::string, int>& snp_id_map,
                  std::vector<std::vector<std::pair<int, int>>>& rsnp,
                  int file_count);
} // namespace multi_file_merge
