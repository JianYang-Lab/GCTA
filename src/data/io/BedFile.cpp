#include "data/io/BedFile.h"

#include <bitset>

namespace BedFile {
    bool readSnpMajor(std::istream &input, int snpCount, int individualCount,
                      const std::vector<int> &snpMask,
                      const std::vector<int> &individualMask,
                      int retainedSnpCount, int retainedIndividualCount,
                      Planes &planes) {
        planes.first.assign(retainedSnpCount, std::vector<bool>(retainedIndividualCount));
        planes.second.assign(retainedSnpCount, std::vector<bool>(retainedIndividualCount));

        char ch;
        std::bitset<8> b;
        int snp_indx = 0;
        for (int j = 0; j < snpCount; j++) {
            if (!snpMask[j]) {
                for (int i = 0; i < individualCount; i += 4) input.read(&ch, 1);
                continue;
            }
            int indi_indx = 0;
            for (int i = 0; i < individualCount;) {
                input.read(&ch, 1);
                if (!input) return false;
                b = ch;
                int k = 0;
                while (k < 7 && i < individualCount) {
                    if (!individualMask[i]) k += 2;
                    else {
                        planes.second[snp_indx][indi_indx] = !b[k++];
                        planes.first[snp_indx][indi_indx] = !b[k++];
                        indi_indx++;
                    }
                    i++;
                }
            }
            if (snp_indx == retainedSnpCount) break;
            snp_indx++;
        }
        return true;
    }
}
