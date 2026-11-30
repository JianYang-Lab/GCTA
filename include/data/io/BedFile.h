#ifndef BED_FILE_H
#define BED_FILE_H

#include <istream>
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
}

#endif
