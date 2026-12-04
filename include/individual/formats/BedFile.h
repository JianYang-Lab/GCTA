#pragma once

#include <istream>
#include <utility>
#include <vector>

namespace bed_file {
struct Planes {
    std::vector<std::vector<bool>> first_;
    std::vector<std::vector<bool>> second_;
};

// Decodes a SNP-major BED payload after the 3-byte header into two PLINK
// bit planes indexed by retained SNP then retained individual. Masks use 1
// to retain an entry; skipped SNPs still consume their packed bytes.
// Returns false when a retained SNP's genotype bytes cannot be read.
bool read_snp_major(std::istream& input, int snp_count, int individual_count,
                    const std::vector<int>& snp_mask,
                    const std::vector<int>& individual_mask,
                    int retained_snp_count, int retained_individual_count,
                    Planes& planes);

// Multi-file variant: snpPairs maps each file-local SNP index to its index
// in the caller's pre-sized output planes. Reading stops after the last
// pair, and skipped file-local SNPs still consume their packed bytes.
bool read_snp_major_indexed(std::istream& input,
                            const std::vector<std::pair<int, int>>& snp_pairs,
                            const std::vector<int>& individual_mask,
                            std::vector<std::vector<bool>>& first,
                            std::vector<std::vector<bool>>& second);
} // namespace bed_file
