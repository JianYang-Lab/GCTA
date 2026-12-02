#include "analysis/grm/SparseGRM.h"

#include "individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <vector>

void readSparseGRM(const std::string& filename, SpMat& fam, const std::vector<std::string>& ids, std::vector<uint32_t>& remain_index) {
    LOGGER.i(0, "Reading the sparse GRM file from [" + filename + "]...");
    uint32_t num_indi = ids.size();
    std::vector<std::string> sublist = Pheno::read_sublist(filename + ".grm.id");
    std::vector<uint32_t> fam_index;
    vector_commonIndex(sublist, ids, fam_index, remain_index);

    // Fix index order to outside, that fix the phenotype, covar order
    std::vector<size_t> index_list_order = sort_indexes(remain_index);
    std::vector<uint32_t> ordered_fam_index(remain_index.size(), 0);
    std::vector<uint32_t> ordered_remain_index(remain_index.size(), 0);
    std::transform(index_list_order.begin(), index_list_order.end(), ordered_fam_index.begin(), [&fam_index](size_t pos) { return fam_index[pos]; });
    std::transform(index_list_order.begin(), index_list_order.end(), ordered_remain_index.begin(), [&remain_index](size_t pos) { return remain_index[pos]; });
    remain_index = ordered_remain_index;

    std::ifstream pair_list((filename + ".grm.sp").c_str());
    if (!pair_list) {
        LOGGER.e(0, "can't read [" + filename + ".grm.sp]");
    }

    std::string line;
    int line_number = 0;
    int last_length = 0;

    std::vector<uint32_t> id1;
    std::vector<uint32_t> id2;
    std::vector<double> grm;

    std::vector<uint32_t> num_elements(remain_index.size(), 0);

    std::map<uint32_t, uint32_t> map_index;
    for (uint32_t index = 0; index != ordered_fam_index.size(); index++) {
        map_index[ordered_fam_index[index]] = index;
    }

    while (std::getline(pair_list, line)) {
        line_number++;
        std::istringstream line_buf(line);
        std::istream_iterator<std::string> begin(line_buf), end;
        std::vector<std::string> line_elements(begin, end);

        uint32_t tmp_id1 = (std::stoi(line_elements[0]));
        uint32_t tmp_id2 = (std::stoi(line_elements[1]));
        if (map_index.find(tmp_id1) != map_index.end() &&
            map_index.find(tmp_id2) != map_index.end()) {
            tmp_id1 = map_index[tmp_id1];
            tmp_id2 = map_index[tmp_id2];

            double tmp_grm = std::stod(line_elements[2]);
            id1.push_back(tmp_id1);
            id2.push_back(tmp_id2);
            num_elements[tmp_id2] += 1;
            grm.push_back(tmp_grm);
            if (tmp_id1 != tmp_id2) {
                id1.push_back(tmp_id2);
                id2.push_back(tmp_id1);
                num_elements[tmp_id1] += 1;
                grm.push_back(tmp_grm);
            }
        }
    }
    pair_list.close();

    auto sorted_index = sort_indexes(id2, id1);

    fam.resize(ordered_fam_index.size(), ordered_fam_index.size());
    fam.reserve(num_elements);

    for (auto index : sorted_index) {
        fam.insertBackUncompressed(id1[index], id2[index]) = grm[index];
    }
    fam.finalize();
    fam.makeCompressed();
}
