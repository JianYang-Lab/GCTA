#include "data/individual/formats/BedFile.h"

#include <bitset>
#include <istream>
#include <utility>
#include <vector>

namespace bed_file {
bool read_snp_major(std::istream& input, int snp_count, int individual_count,
                    const std::vector<int>& snp_mask,
                    const std::vector<int>& individual_mask,
                    int retained_snp_count, int retained_individual_count,
                    Planes& planes) {
    planes.first_.assign(retained_snp_count, std::vector<bool>(retained_individual_count));
    planes.second_.assign(retained_snp_count, std::vector<bool>(retained_individual_count));

    char ch;
    std::bitset<8> bits;
    int snp_indx = 0;
    for (int j = 0; j < snp_count; j++) {
        if (!snp_mask[j]) {
            for (int i = 0; i < individual_count; i += 4) input.read(&ch, 1);
            continue;
        }
        int indi_indx = 0;
        for (int i = 0; i < individual_count;) {
            input.read(&ch, 1);
            if (!input) return false;
            bits = ch;
            int k = 0;
            while (k < 7 && i < individual_count) {
                if (!individual_mask[i]) k += 2;
                else {
                    planes.second_[snp_indx][indi_indx] = !bits[k++];
                    planes.first_[snp_indx][indi_indx] = !bits[k++];
                    indi_indx++;
                }
                i++;
            }
        }
        if (snp_indx == retained_snp_count) break;
        snp_indx++;
    }
    return true;
}

bool read_snp_major_indexed(std::istream& input,
                            const std::vector<std::pair<int, int>>& snp_pairs,
                            const std::vector<int>& individual_mask,
                            std::vector<std::vector<bool>>& first,
                            std::vector<std::vector<bool>>& second) {
    char ch;
    std::bitset<8> bits;
    const int pair_count = snp_pairs.size();
    const int individual_count = individual_mask.size();
    int t1 = 0;
    for (int j = 0; t1 < pair_count; j++) {
        if (j != snp_pairs[t1].first) {
            for (int i = 0; i < individual_count; i += 4) input.read(&ch, 1);
            continue;
        }
        const int snp_index = snp_pairs[t1].second;
        int indi_indx = 0;
        for (int i = 0; i < individual_count;) {
            input.read(&ch, 1);
            if (!input) return false;
            bits = ch;
            int k = 0;
            while (k < 7 && i < individual_count) {
                if (!individual_mask[i]) k += 2;
                else {
                    second[snp_index][indi_indx] = !bits[k++];
                    first[snp_index][indi_indx] = !bits[k++];
                    indi_indx++;
                }
                i++;
            }
        }
        t1++;
    }
    return true;
}
} // namespace bed_file
