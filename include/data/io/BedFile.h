#ifndef BED_FILE_H
#define BED_FILE_H

#include <istream>
#include <utility>
#include <vector>

namespace BedFile {
    struct Planes {
        std::vector<std::vector<bool>> first;
        std::vector<std::vector<bool>> second;
    };

    // Decodes a SNP-major BED payload after the 3-byte header into two PLINK
    // bit planes indexed by retained SNP then retained individual. Masks use 1
    // to retain an entry; skipped SNPs still consume their packed bytes.
    // Returns false when a retained SNP's genotype bytes cannot be read.
    bool readSnpMajor(std::istream &input, int snpCount, int individualCount,
                      const std::vector<int> &snpMask,
                      const std::vector<int> &individualMask,
                      int retainedSnpCount, int retainedIndividualCount,
                      Planes &planes);

    // Multi-file variant: snpPairs maps each file-local SNP index to its index
    // in the caller's pre-sized output planes. Reading stops after the last
    // pair, and skipped file-local SNPs still consume their packed bytes.
    bool readSnpMajorIndexed(std::istream &input,
                             const std::vector<std::pair<int, int>> &snpPairs,
                             const std::vector<int> &individualMask,
                             std::vector<std::vector<bool>> &first,
                             std::vector<std::vector<bool>> &second);
}

#endif
