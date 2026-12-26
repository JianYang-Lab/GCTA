#include "analysis/grm/SparseGRM.h"

#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/vector_utils.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

void read_sparse_grm(const std::string& filename, SpMat& fam, const std::vector<std::string>& ids, std::vector<uint32_t>& remain_index) {
    LOGGER.i(0, "Reading the sparse GRM file from [" + filename + "]...");
    uint32_t num_indi = ids.size();
    std::vector<std::string> sublist = Pheno::read_sublist(filename + ".grm.id");
    std::vector<uint32_t> fam_index;
    common_indices(sublist, ids, fam_index, remain_index);

    // Fix index order to outside, that fix the phenotype, covar order
    std::vector<size_t> index_list_order = argsort(remain_index);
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

    // ordered_fam_index holds 0-based rows of the .grm.id file, so a flat
    // lookup table replaces the ordered map and makes every probe O(1).
    int32_t max_ordered_id = -1;
    for (uint32_t ordered_id : ordered_fam_index) {
        max_ordered_id = std::max(max_ordered_id, static_cast<int32_t>(ordered_id));
    }
    // An empty keep list wraps the -1 sentinel back to a zero-sized table.
    const std::size_t lookup_size = static_cast<std::size_t>(max_ordered_id) + 1;
    std::vector<int32_t> index_lookup(lookup_size, -1);
    for (uint32_t index = 0; index != ordered_fam_index.size(); index++) {
        index_lookup[ordered_fam_index[index]] = static_cast<int32_t>(index);
    }

    while (std::getline(pair_list, line)) {
        line_number++;
        const char* cursor = line.c_str();
        char* parse_end = nullptr;
        const long parsed_id1 = std::strtol(cursor, &parse_end, 10);
        if (parse_end == cursor) continue;
        cursor = parse_end;
        const long parsed_id2 = std::strtol(cursor, &parse_end, 10);
        if (parse_end == cursor) continue;
        cursor = parse_end;

        const bool id1_found = parsed_id1 >= 0 && static_cast<std::size_t>(parsed_id1) < lookup_size &&
                               index_lookup[static_cast<std::size_t>(parsed_id1)] >= 0;
        const bool id2_found = parsed_id2 >= 0 && static_cast<std::size_t>(parsed_id2) < lookup_size &&
                               index_lookup[static_cast<std::size_t>(parsed_id2)] >= 0;
        if (id1_found && id2_found) {
            const uint32_t mapped_id1 = static_cast<uint32_t>(index_lookup[static_cast<std::size_t>(parsed_id1)]);
            const uint32_t mapped_id2 = static_cast<uint32_t>(index_lookup[static_cast<std::size_t>(parsed_id2)]);
            const double parsed_grm = std::strtod(cursor, &parse_end);
            if (parse_end == cursor) {
                LOGGER.e(0, "the sparse GRM file [" + filename + ".grm.sp], line " +
                                std::to_string(line_number) +
                                " has an invalid or missing value in the third column.");
            }
            id1.push_back(mapped_id1);
            id2.push_back(mapped_id2);
            num_elements[mapped_id2] += 1;
            grm.push_back(parsed_grm);
            if (mapped_id1 != mapped_id2) {
                id1.push_back(mapped_id2);
                id2.push_back(mapped_id1);
                num_elements[mapped_id1] += 1;
                grm.push_back(parsed_grm);
            }
        }
    }
    pair_list.close();

    auto sorted_index = argsort(id2, id1);

    fam.resize(ordered_fam_index.size(), ordered_fam_index.size());
    fam.reserve(num_elements);

    for (auto index : sorted_index) {
        fam.insertBackUncompressed(id1[index], id2[index]) = grm[index];
    }
    fam.finalize();
    fam.makeCompressed();
}
