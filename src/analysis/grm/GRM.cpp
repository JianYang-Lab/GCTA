/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: generate, read and process GRM.

   Depends on the class of genotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/fortran_blas.h"

#include "analysis/grm/GRM.h"

#include "cli/OptionFile.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/aligned_memory.hpp"
#include "infra/file_utils.h"
#include "infra/numeric_backend.h"
#include "infra/vector_utils.h"

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/join.hpp>
#include <omp.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#if defined(_MSC_VER)
#include <intrin.h>

#define POPCOUNT __popcnt64
#elif defined(__GNUC__) || defined(__GNUG__)
#define POPCOUNT __builtin_popcountll
#endif

std::map<std::string, std::string> GRM::options_;
std::map<std::string, double> GRM::options_d_;
std::map<std::string, bool> GRM::options_b_;
std::vector<std::string> GRM::process_functions_;

GRM::GRM() {
    bool has_single_grm = false;
    if (options_.find("grm_file") != options_.end()) {
        has_single_grm = true;
    }
    if (has_single_grm) {
        this->grm_file_ = options_["grm_file"];
        grm_ids_ = Pheno::read_sublist(grm_file_ + ".grm.id");
        num_subjects_ = grm_ids_.size();

        uint64_t file_grm_elements = num_subjects_ * (num_subjects_ + 1) / 2;
        FILE* file = fopen((grm_file_ + ".grm.bin").c_str(), "rb");
        if (!file) {
            LOGGER.e(0, "can't open " + grm_file_ + ".grm.bin");
        }
        if (file_grm_elements * 4 != get_file_byte_size(file)) {
            LOGGER.e(0, "The IDs in GRM and the IDs in the GRM binary file do not match [" + grm_file_ + "]");
        }
        fclose(file);

        uint64_t num_grm_byte = file_grm_elements * 4;
        uint64_t num_file_parts = (num_grm_byte + num_byte_grm_read_ - 1) / num_byte_grm_read_;
        std::vector<uint32_t> parts = divide_parts(0, num_subjects_ - 1, num_file_parts);
        index_grm_pairs_.reserve(parts.size());
        byte_part_grms_.reserve(parts.size());

        index_grm_pairs_.emplace_back(0, parts[0]);
        byte_part_grms_.push_back((0 + parts[0] + 2) * (parts[0] + 1) / 2);
        const int num_parts = static_cast<int>(parts.size());
        for (int index = 1; index != num_parts; index++) {
            index_grm_pairs_.emplace_back(parts[index - 1] + 1, parts[index]);
            byte_part_grms_.push_back(((uint64_t)parts[index - 1] + parts[index] + 3) * (parts[index] - parts[index - 1]) / 2);
        }

        num_byte_buffer_ = *std::max_element(byte_part_grms_.begin(), byte_part_grms_.end());

        index_keep_.resize(num_subjects_);
        std::iota(index_keep_.begin(), index_keep_.end(), 0);

        if (options_.find("keep_file") != options_.end()) {
            std::vector<std::string> keep_lists = Pheno::read_sublist(options_["keep_file"]);
            LOGGER << "Get " << keep_lists.size() << " samples from list [" << options_["keep_file"] << "]." << std::endl;
            Pheno::set_keep(keep_lists, grm_ids_, index_keep_, true);
        }

        if (options_.find("remove_file") != options_.end()) {
            std::vector<std::string> rm_lists = Pheno::read_sublist(options_["remove_file"]);
            LOGGER << "Get " << rm_lists.size() << " samples from list [" << options_["remove_file"] << "]." << std::endl;
            Pheno::set_keep(rm_lists, grm_ids_, index_keep_, false);
        }
    }
    if (options_.find("mgrm") != options_.end()) {
    }
}

void GRM::subtract_grm(std::string mgrm_file, std::string out_file) {
    std::ifstream mgrm(mgrm_file.c_str());
    if (!mgrm) {
        LOGGER.e(0, "can't open " + mgrm_file + " to read.");
    }
    std::string line;
    std::vector<std::string> files;
    std::vector<std::string> err_files;
    while (std::getline(mgrm, line)) {
        boost::trim(line);
        if (!line.empty()) {
            if (check_file_readable(line + ".grm.id") && check_file_readable(line + ".grm.bin") && check_file_readable(line + ".grm.N.bin")) {
                files.push_back(line);
            } else {
                err_files.push_back(line);
            }
        }
    }

    if (err_files.size() != 0) {
        std::string out_err = "can't read GRM (*.grm.id, *.grm.bin) in ";
        out_err += boost::algorithm::join(err_files, ", ");
        out_err += ".";
        LOGGER.e(0, out_err);
    }
    if (files.size() != 2) {
        LOGGER.e(0, "only 2 GRMs are supported currently.");
    }

    LOGGER.i(0, "Reading [" + files[0] + ".grm.id]...");
    std::vector<std::string> common_id = Pheno::read_sublist(files[0] + ".grm.id");
    LOGGER << common_id.size() << " samples have been read." << std::endl;
    LOGGER.i(0, "Reading [" + files[1] + ".grm.id]...");
    std::vector<std::string> common_id2 = Pheno::read_sublist(files[1] + ".grm.id");
    if (common_id != common_id2) {
        LOGGER.e(0, "The sample IDs in the two GRMs are not same. You may try --unify-grm first.");
    }
    std::ofstream o_id(out_file + ".grm.id");
    if (!o_id) LOGGER.e(0, "can't write to [" + options_["out"] + ".grm.id]");
    LOGGER.i(2, "Saving " + std::to_string(common_id.size()) + " individual IDs");
    std::copy(common_id.begin(), common_id.end(), std::ostream_iterator<std::string>(o_id, "\n"));
    o_id.close();

    uint64_t grm_size = (1 + common_id.size()) * common_id.size() / 2;
    uint64_t grm_file_size = grm_size * 4;

    FILE* h_grm1 = fopen((files[0] + ".grm.bin").c_str(), "rb");
    FILE* h_grm_n1 = fopen((files[0] + ".grm.N.bin").c_str(), "rb");
    FILE* h_grm2 = fopen((files[1] + ".grm.bin").c_str(), "rb");
    FILE* h_grm_n2 = fopen((files[1] + ".grm.N.bin").c_str(), "rb");
    if (grm_file_size != get_file_size(h_grm1)) {
        LOGGER.e(0, "The size of [" + files[0] + ".grm.bin] is not correct.");
    }
    if (grm_file_size != get_file_size(h_grm_n1)) {
        LOGGER.e(0, "The size of [" + files[0] + ".grm.N.bin] is not correct.");
    }
    if (grm_file_size != get_file_size(h_grm2)) {
        LOGGER.e(0, "The size of [" + files[1] + ".grm.bin] is not correct.");
    }
    if (grm_file_size != get_file_size(h_grm_n2)) {
        LOGGER.e(0, "The size of [" + files[1] + ".grm.N.bin] is not correct.");
    }

    uint64_t item_read = 26214400;
    auto* grm_buffer1 = new float[item_read];
    auto* grm_buffer2 = new float[item_read];
    auto* grm_result = new float[item_read];
    auto* count_buffer1 = new float[item_read];
    auto* count_buffer2 = new float[item_read];
    auto* count_result = new float[item_read];

    int loop_num = (grm_size + item_read - 1) / item_read;
    uint64_t remain_item = grm_size % item_read;
    LOGGER.i(0, "Subtracting GRMs...");
    FILE* ho_grm = fopen((out_file + ".grm.bin").c_str(), "wb");
    FILE* ho_grm_n = fopen((out_file + ".grm.N.bin").c_str(), "wb");

    for (int i = 0; i < loop_num; i++) {
        if (i == loop_num - 1 && remain_item != 0) item_read = remain_item;
        read_bytes(h_grm1, item_read, grm_buffer1);
        read_bytes(h_grm2, item_read, grm_buffer2);
        read_bytes(h_grm_n1, item_read, count_buffer1);
        read_bytes(h_grm_n2, item_read, count_buffer2);
        for (std::size_t j = 0; j < item_read; j++) {
            count_result[j] = count_buffer1[j] - count_buffer2[j];
            grm_result[j] = (float)(((double)grm_buffer1[j] * count_buffer1[j] - (double)grm_buffer2[j] * count_buffer2[j]) / count_result[j]);
        }
        if (fwrite(grm_result, sizeof(float), item_read, ho_grm) != item_read) {
            LOGGER.e(0, "can't write to [" + out_file + ".grm.bin].");
        }
        if (fwrite(count_result, sizeof(float), item_read, ho_grm_n) != item_read) {
            LOGGER.e(0, "can't write to [" + out_file + ".grm.N.bin].");
        }
    }
    LOGGER.i(0, "The subtracted GRM has been written to [" + out_file + ".grm.bin, .grm.N.bin].");

    delete[] grm_buffer1;
    delete[] grm_buffer2;
    delete[] count_buffer1;
    delete[] count_buffer2;
    delete[] grm_result;
    delete[] count_result;
}

void GRM::unify_grm(std::string mgrm_file, std::string out_file) {
    std::ifstream mgrm(mgrm_file.c_str());
    if (!mgrm) {
        LOGGER.e(0, "can't open " + mgrm_file + " to read.");
    }
    std::string line;
    std::vector<std::string> files;
    std::vector<std::string> err_files;
    while (std::getline(mgrm, line)) {
        boost::trim(line);
        if (!line.empty()) {
            if (check_file_readable(line + ".grm.id") && check_file_readable(line + ".grm.bin")) {
                files.push_back(line);
            } else {
                err_files.push_back(line);
            }
        }
    }

    if (err_files.size() != 0) {
        std::string out_err = "can't read GRM (*.grm.id, *.grm.bin) in ";
        out_err += boost::algorithm::join(err_files, ", ");
        out_err += ".";
        LOGGER.e(0, out_err);
    }
    if (files.size() < 2) {
        LOGGER.e(0, "not enough valid GRMs to be unified.");
    }

    LOGGER.i(0, "Reading [" + files[0] + ".grm.id]...");
    std::vector<std::string> common_id = Pheno::read_sublist(files[0] + ".grm.id");
    LOGGER << common_id.size() << " samples have been read." << std::endl;
    std::vector<std::vector<std::string>> ids;
    ids.resize(files.size());

    ids[0] = common_id;
    for (std::size_t i = 1; i < files.size(); i++) {
        std::string cur_file = files[i] + ".grm.id";
        LOGGER.i(0, "Reading [" + cur_file + "]...");
        ids[i] = Pheno::read_sublist(cur_file);
        LOGGER << ids[i].size() << " samples have been read." << std::endl;
        std::vector<uint32_t> index1, index2;
        common_indices_sorted_first(common_id, ids[i], index1, index2);
        std::vector<std::string> common_ids(index1.size());
        std::transform(index1.begin(), index1.end(), common_ids.begin(), [&common_id](uint32_t id) { return common_id[id]; });
        common_id = common_ids;
        LOGGER << common_id.size() << " common samples in GRMs" << std::endl;
    }
    if (options_.find("keep_file") != options_.end()) {
        LOGGER.i(0, "Keeping individuals listed in [" + options_["keep_file"] + "]...");
        std::vector<std::string> keep_id = Pheno::read_sublist(options_["keep_file"]);
        LOGGER << keep_id.size() << " samples have been read." << std::endl;
        std::vector<uint32_t> index1, index2;
        common_indices_sorted_first(common_id, keep_id, index1, index2);
        std::vector<std::string> common_ids(index1.size());
        std::transform(index1.begin(), index1.end(), common_ids.begin(), [&common_id](uint32_t id) { return common_id[id]; });
        common_id = common_ids;
        LOGGER << common_id.size() << " common samples after merging." << std::endl;
    }
    if (options_.find("remove_file") != options_.end()) {
        LOGGER.i(0, "Excluding individuals listed in [" + options_["remove_file"] + "]...");
        std::vector<std::string> remove_id = Pheno::read_sublist(options_["remove_file"]);
        LOGGER << remove_id.size() << " samples have been read." << std::endl;
        std::vector<uint32_t> index1, index2;
        common_indices_sorted_first(common_id, remove_id, index1, index2);
        std::vector<uint32_t> keeps(common_id.size());
        std::iota(keeps.begin(), keeps.end(), 0);
        std::vector<uint32_t> remain_index;
        std::set_difference(keeps.begin(), keeps.end(), index1.begin(), index1.end(), std::back_inserter(remain_index));
        std::vector<std::string> remain_ids(remain_index.size());
        std::transform(remain_index.begin(), remain_index.end(), remain_ids.begin(), [&common_id](uint32_t id) { return common_id[id]; });
        common_id = remain_ids;
        LOGGER << common_id.size() << " common samples after merging." << std::endl;
    }
    std::vector<std::vector<uint32_t>> grm_indices(files.size());
    // produce output file names
    std::vector<std::string> output_file_names;
    std::string out_string = options_["out"];
    std::string basename_out = get_file_name(out_string);
    std::string path_out = get_path_name(out_string);
    if (!path_out.empty() && path_out.back() != '/' && path_out.back() != '\\') {
        #ifdef WIN32
        path_out += "\\";
        #else
        path_out += "/";
        #endif
    }
    for (auto& filename : files) {
        std::string basename = get_file_name(filename);
        output_file_names.push_back(join_path(path_out, basename + "_" + basename_out));
    }

    #pragma omp parallel for
    for (std::size_t i = 0; i < files.size(); i++) {
        std::string id_file_name = output_file_names[i] + ".grm.id";
        std::vector<uint32_t> index1;
        common_indices_sorted_first(common_id, ids[i], index1, grm_indices[i]);
        std::ofstream out_id(id_file_name.c_str());
        for (auto& index : grm_indices[i]) {
            out_id << ids[i][index] << std::endl;
        }
        out_id.close();
        LOGGER.i(0, "Unified individual IDs have been saved to [" + id_file_name + "].");
    }

    LOGGER.i(0, "Writing unified GRM in binary format...");
    #pragma omp parallel for
    for (std::size_t i = 0; i < grm_indices.size(); i++) {
        std::vector<uint32_t>& p_index = grm_indices[i];
        uint32_t size_grm = p_index.size();
        uint32_t largest_grm_size = ids[i].size();
        std::string file_name = files[i] + ".grm.bin";
        std::string wfile_name = output_file_names[i] + ".grm.bin";
        FILE* h_grm = fopen(file_name.c_str(), "rb");
        if (!h_grm) {
            LOGGER.e(0, "can't read " + file_name + ".");
        }

        FILE* h_wgrm = fopen(wfile_name.c_str(), "wb");
        if (!h_wgrm) {
            LOGGER.e(0, "can't write to " + wfile_name + ".");
        }

        auto* grm_buffer = new float[largest_grm_size];
        auto* weighted_grm_buffer = new float[size_grm];

        std::vector<uint64_t> start_pos(largest_grm_size);
        const int num_grm_samples = static_cast<int>(largest_grm_size);
        for (int j = 0; j < num_grm_samples; j++) {
            uint64_t byte_start_grm = (1 + j) * j / 2 * sizeof(float);
            start_pos[j] = byte_start_grm;
        }

        for (std::size_t j = 0; j < size_grm; j++) {
            uint64_t grm_index = p_index[j];
            uint64_t row_grm_elements = grm_index + 1;
            uint64_t byte_start_grm = start_pos[grm_index];
            fseek(h_grm, byte_start_grm, SEEK_SET);
            if (fread(grm_buffer, sizeof(float), row_grm_elements, h_grm) != row_grm_elements) {
                LOGGER.e(0, "error in reading [" + file_name + "], in position " + std::to_string(ftell(h_grm)), ".");
            }
            uint64_t size_write = j + 1;
            for (std::size_t k = 0; k < size_write; k++) {
                uint32_t cur_index = p_index[k];
                float grm_value;
                if (cur_index < row_grm_elements) {
                    grm_value = *(grm_buffer + cur_index);
                } else {
                    // fill the other parts
                    auto bytes_offset = start_pos[cur_index] + grm_index * sizeof(float);
                    fseek(h_grm, bytes_offset, SEEK_SET);
                    if (fread(&grm_value, sizeof(float), 1, h_grm) != 1) {
                        LOGGER.e(0, "error in reading [" + file_name + "], in position " + std::to_string(bytes_offset), ".");
                    }
                }
                *(weighted_grm_buffer + k) = grm_value;
            }

            if (size_write != fwrite(weighted_grm_buffer, sizeof(float), size_write, h_wgrm)) {
                LOGGER.e(0, "error in writing to [" + wfile_name + "], pos: " + std::to_string(ftell(h_wgrm)) + ".");
            }
        }
        delete[] grm_buffer;
        delete[] weighted_grm_buffer;
        fclose(h_grm);
        fclose(h_wgrm);
        LOGGER.i(0, "GRM has been written to [" + wfile_name + "].");
    }
}

void GRM::prune_fam(float thresh, bool is_sparse, float* value) {
    LOGGER.i(0, "Pruning the GRM to a sparse matrix with a cutoff of " + std::to_string(thresh) + "...");
    LOGGER.i(0, "Total number of parts to be processed: " + std::to_string(index_grm_pairs_.size()));
    FILE* grm_file = fopen((grm_file_ + ".grm.bin").c_str(), "rb");

    std::ofstream o_id((options_["out"] + ".grm.id").c_str());
    if (!o_id) LOGGER.e(0, "can't write to [" + options_["out"] + ".grm.id]");
    std::ofstream o_fam;
    FILE* o_bk;
    if (is_sparse) {
        o_fam.open((options_["out"] + ".grm.sp").c_str());
        if (!o_fam) LOGGER.e(0, "can't write to [" + options_["out"] + ".grm.sp]");
    } else {
        o_bk = fopen((options_["out"] + ".grm.bin").c_str(), "wb");
    }

    // Save the kept IDs, which may change by --keep and --remove
    std::vector<std::string> kept_grm_ids;
    kept_grm_ids.reserve(index_keep_.size());
    for (auto& index : index_keep_) {
        kept_grm_ids.emplace_back(grm_ids_[index]);
    }
    LOGGER.i(2, "Saving " + std::to_string(kept_grm_ids.size()) + " individual IDs");
    std::copy(kept_grm_ids.begin(), kept_grm_ids.end(), std::ostream_iterator<std::string>(o_id, "\n"));
    o_id.close();
    kept_grm_ids.clear();
    kept_grm_ids.shrink_to_fit();

    // Save pair1 par2 GRM
    std::unordered_set<int> keeps_ori(index_keep_.begin(), index_keep_.end());
    auto* grm_buf = new float[num_byte_buffer_];
    float cur_grm, *cur_grm_pos0;
    std::vector<float> rm_grm;
    std::vector<int> rm_grm_id1, rm_grm_id2;
    auto* out_grm_buf = new float[num_byte_buffer_];
    float* cur_grm_buf;
    int new_id1 = 0;
    for (std::size_t part_index = 0; part_index != index_grm_pairs_.size(); part_index++) {
        if (fread(grm_buf, sizeof(float), byte_part_grms_[part_index], grm_file) != byte_part_grms_[part_index]) {
            LOGGER.e(0, "Failed to read GRM between line " + std::to_string(index_grm_pairs_[part_index].first + 1) + " and " + std::to_string(index_grm_pairs_[part_index].second + 1));
        };
        if (part_index % 50 == 0) {
            LOGGER.i(2, "Processing part " + std::to_string(part_index + 1));
        }
        cur_grm_pos0 = grm_buf;
        cur_grm_buf = out_grm_buf;

        for (int id1 = index_grm_pairs_[part_index].first; id1 != index_grm_pairs_[part_index].second + 1; id1++) {
            if (keeps_ori.find(id1) == keeps_ori.end()) {
                cur_grm_pos0 += id1 + 1;
                continue;
            }
            int new_id2 = 0;
            if (value) {
                for (int id2 : index_keep_) {
                    if (id2 > id1) break;
                    cur_grm = *(cur_grm_pos0 + id2);
                    if (cur_grm > thresh) {
                        rm_grm_id1.push_back(new_id1);
                        rm_grm_id2.push_back(new_id2);
                        rm_grm.push_back(*value);
                        *(cur_grm_buf++) = (*value);
                    } else {
                        *(cur_grm_buf++) = 0.0;
                    }
                    new_id2++;
                }

            } else {
                for (int id2 : index_keep_) {
                    if (id2 > id1) break;
                    cur_grm = *(cur_grm_pos0 + id2);
                    if (cur_grm > thresh) {
                        rm_grm_id1.push_back(new_id1);
                        rm_grm_id2.push_back(new_id2);
                        rm_grm.push_back(cur_grm);
                        *(cur_grm_buf++) = cur_grm;
                    } else {
                        *(cur_grm_buf++) = 0.0;
                    }
                    new_id2++;
                }
            }
            new_id1++;
            cur_grm_pos0 += id1 + 1;
        }
        if (!is_sparse) {
            const std::size_t write_items = cur_grm_buf - out_grm_buf;
            if (fwrite(out_grm_buf, sizeof(float), write_items, o_bk) != write_items) {
                LOGGER.e(0, "Failed to write the output");
            }
        }
    }
    delete[] grm_buf;
    delete[] out_grm_buf;
    fclose(grm_file);
    if (!is_sparse) {
        fclose(o_bk);
    }

    if (is_sparse) {
        LOGGER.i(0, "Saving the sparse GRM (" + std::to_string(rm_grm.size()) + " pairs) to [" + options_["out"] + ".grm.sp]");
        o_fam << std::setprecision(std::numeric_limits<float>::digits10 + 2);
        for (std::size_t index = 0; index != rm_grm.size(); index++) {
            o_fam << rm_grm_id1[index] << "\t" << rm_grm_id2[index] << "\t" << rm_grm[index] << std::endl;
        }
        o_fam.close();
        LOGGER.i(0, "Success:", "finished generating a sparse GRM");
        return;
    } else {
        LOGGER.i(0, "GRM has been saved to [" + options_["out"] + ".grm.bin]");
    }

    FILE* n_file = fopen((grm_file_ + ".grm.N.bin").c_str(), "rb");
    FILE* on_file = fopen((options_["out"] + ".grm.N.bin").c_str(), "wb");
    auto* n_buf = new float[num_byte_buffer_];
    float* cur_n_pos0;
    auto* out_n_buf = new float[num_byte_buffer_];
    float* cur_n_buf;
    for (std::size_t part_index = 0; part_index != index_grm_pairs_.size(); part_index++) {
        if (fread(n_buf, sizeof(float), byte_part_grms_[part_index], n_file) != byte_part_grms_[part_index]) {
            LOGGER.w(0, "Reading GRM N failed between line " + std::to_string(index_grm_pairs_[part_index].first + 1) + " and " + std::to_string(index_grm_pairs_[part_index].second + 1));
            LOGGER.i(0, "Stop pruning the GRM N");
            break;
        };
        if (part_index % 50 == 0) {
            LOGGER.i(2, "Processing part " + std::to_string(part_index + 1));
        }
        cur_n_pos0 = n_buf;
        cur_n_buf = out_n_buf;

        for (int id1 = index_grm_pairs_[part_index].first; id1 != index_grm_pairs_[part_index].second + 1; id1++) {
            if (keeps_ori.find(id1) == keeps_ori.end()) {
                cur_n_pos0 += id1 + 1;
                continue;
            }
            for (int id2 : index_keep_) {
                if (id2 > id1) break;
                *(cur_n_buf++) = *(cur_n_pos0 + id2);
            }
            cur_n_pos0 += id1 + 1;
        }

        const std::size_t write_items = cur_n_buf - out_n_buf;
        if (fwrite(out_n_buf, sizeof(float), write_items, on_file) != write_items) {
            LOGGER.e(0, "Failed to write the GRM N");
        }
    }
    delete[] out_n_buf;
    delete[] n_buf;
    fclose(on_file);
    fclose(n_file);
    LOGGER.i(0, "GRM N has been saved to [" + options_["out"] + ".grm.N.bin]");
}

void GRM::cut_rel(float thresh, bool no_grm) {
    LOGGER.i(0, "Pruning the GRM with a cutoff of " + std::to_string(thresh) + "...");
    LOGGER.i(0, "Total number of parts to be processed: " + std::to_string(index_grm_pairs_.size()));
    FILE* grm_file = fopen((grm_file_ + ".grm.bin").c_str(), "rb");
    // put this first to avoid unwritable disk
    std::ofstream o_keep;
    if (!no_grm) {
        o_keep.open((options_["out"] + ".grm.id").c_str());
        if ((!o_keep)) {
            LOGGER.e(0, "can't write to [" + options_["out"] + ".grm.id]");
        }
    }

    bool detail_flag = false;
    std::ofstream out_fam, o_single;
    if (options_.find("cutoff_detail") != options_.end()) {
        detail_flag = true;
        out_fam.open((options_["out"] + ".family.txt").c_str());
        o_single.open((options_["out"] + ".singleton.txt").c_str());
        if ((!out_fam) || (!o_single)) {
            LOGGER.e(0, "can't write to [" + options_["out"] + ".family.txt, .singleton.txt]");
        }
    }

    std::unordered_set<int> keeps_ori(index_keep_.begin(), index_keep_.end());

    auto* grm_buf = new float[num_byte_buffer_];
    float cur_grm, *cur_grm_pos0;
    std::vector<float> rm_grm;
    std::vector<int> rm_grm_id1, rm_grm_id2;
    for (std::size_t part_index = 0; part_index != index_grm_pairs_.size(); part_index++) {
        if (fread(grm_buf, sizeof(float), byte_part_grms_[part_index], grm_file) != byte_part_grms_[part_index]) {
            LOGGER.e(0, "Failed to read GRM between line " + std::to_string(index_grm_pairs_[part_index].first + 1) + " and " + std::to_string(index_grm_pairs_[part_index].second + 1));
        };
        if (part_index % 50 == 0) {
            LOGGER.i(2, "Processing part " + std::to_string(part_index + 1));
        }
        cur_grm_pos0 = grm_buf;
        for (int id1 = index_grm_pairs_[part_index].first; id1 != index_grm_pairs_[part_index].second + 1; id1++) {
            if (keeps_ori.find(id1) == keeps_ori.end()) {
                cur_grm_pos0 += id1 + 1;
                continue;
            }
            for (int id2 : index_keep_) {
                if (id2 >= id1) break;
                cur_grm = *(cur_grm_pos0 + id2);
                if (cur_grm > thresh) {
                    rm_grm_id1.push_back(id1);
                    rm_grm_id2.push_back(id2);
                    rm_grm.push_back(cur_grm);
                }
            }
            cur_grm_pos0 += id1 + 1;
        }
    }
    delete[] grm_buf;

    if (detail_flag) {
        for (std::size_t index = 0; index != rm_grm.size(); index++) {
            out_fam << grm_ids_[rm_grm_id1[index]] << "\t" << grm_ids_[rm_grm_id2[index]] << "\t" << rm_grm[index] << std::endl;
        }
        out_fam.close();
        LOGGER.i(0, "Related family pairs have been saved to " + options_["out"] + ".family.txt");
    }

    int scratch_value;
    // copy from GCTA 1.26
    std::vector<int> rm_uni_id(rm_grm_id1);
    rm_uni_id.insert(rm_uni_id.end(), rm_grm_id2.begin(), rm_grm_id2.end());
    std::stable_sort(rm_uni_id.begin(), rm_uni_id.end());
    rm_uni_id.erase(unique(rm_uni_id.begin(), rm_uni_id.end()), rm_uni_id.end());
    std::map<int, int> rm_uni_id_count;
    for (int id : rm_uni_id) {
        scratch_value = count(rm_grm_id1.begin(), rm_grm_id1.end(), id) + count(rm_grm_id2.begin(), rm_grm_id2.end(), id);
        rm_uni_id_count.insert(std::pair<int, int>(id, scratch_value));
    }

    // swapping
    std::map<int, int>::iterator iter1, iter2;
    for (std::size_t i = 0; i < rm_grm_id1.size(); i++) {
        iter1 = rm_uni_id_count.find(rm_grm_id1[i]);
        iter2 = rm_uni_id_count.find(rm_grm_id2[i]);
        if (iter1->second < iter2->second) {
            scratch_value = rm_grm_id1[i];
            rm_grm_id1[i] = rm_grm_id2[i];
            rm_grm_id2[i] = scratch_value;
        }
    }

    std::stable_sort(rm_grm_id1.begin(), rm_grm_id1.end());
    rm_grm_id1.erase(unique(rm_grm_id1.begin(), rm_grm_id1.end()), rm_grm_id1.end());
    std::vector<std::string> removed_id;
    removed_id.reserve(rm_grm_id1.size());
    for (auto& index : rm_grm_id1) removed_id.push_back(grm_ids_[index]);

    auto diff = [&rm_grm_id1](int value) -> bool {
        return std::binary_search(rm_grm_id1.begin(), rm_grm_id1.end(), value);
    };
    index_keep_.erase(std::remove_if(index_keep_.begin(), index_keep_.end(), diff), index_keep_.end());

    std::vector<std::string> kept_grm_ids;
    kept_grm_ids.reserve(index_keep_.size());
    for (auto& index : index_keep_) {
        kept_grm_ids.emplace_back(grm_ids_[index]);
    }

    LOGGER.i(0, "After pruning the GRM, there are " + std::to_string(kept_grm_ids.size()) + " individuals (" + std::to_string(removed_id.size()) + " individuals removed).");
    if (!no_grm) {
        std::copy(kept_grm_ids.begin(), kept_grm_ids.end(), std::ostream_iterator<std::string>(o_keep, "\n"));
        o_keep.close();
        LOGGER.i(2, "Pruned unrelated IDs have been saved to " + options_["out"] + ".grm.id");
    }

    if (detail_flag) {
        std::copy(kept_grm_ids.begin(), kept_grm_ids.end(), std::ostream_iterator<std::string>(o_single, "\n"));
        o_single.close();
        LOGGER.i(2, "Pruned singleton IDs have been saved to " + options_["out"] + ".singleton.txt");
    }

    if (no_grm) {
        fclose(grm_file);
        return;
    }

    LOGGER.i(0, "Pruning GRM values, total parts " + std::to_string(index_grm_pairs_.size()));
    FILE* grm_out_file = fopen((options_["out"] + ".grm.bin").c_str(), "wb");
    if (!grm_out_file) {
        LOGGER.e(0, "can't open [" + options_["out"] + ".grm.bin] to write");
    }
    fseek(grm_file, 0, SEEK_SET);
    out_bin_file(grm_file, grm_out_file);
    fclose(grm_file);
    fclose(grm_out_file);
    LOGGER.i(2, "GRM values have been saved to [" + options_["out"] + ".grm.bin]");

    LOGGER.i(0, "Pruning number of SNPs to calculate GRM, total parts " + std::to_string(index_grm_pairs_.size()));
    FILE* n_file = fopen((grm_file_ + ".grm.N.bin").c_str(), "rb");
    if (!n_file) {
        LOGGER.w(2, "There is no [" + grm_file_ + ".grm.N.bin]");
        return;
    }
    FILE* n_out_file = fopen((options_["out"] + ".grm.N.bin").c_str(), "wb");
    if (!n_out_file) {
        LOGGER.w(2, "can't open [" + options_["out"] + ".grm.N.bin] to write. Ignore this step");
        fclose(n_file);
        return;
    }
    out_bin_file(n_file, n_out_file);
    fclose(n_file);
    fclose(n_out_file);
    LOGGER.i(2, "Number of SNPs has been saved to [" + options_["out"] + ".grm.N.bin]");
}

void GRM::out_bin_file(FILE* s_file, FILE* d_file) {
    std::unordered_set<int> keeps(index_keep_.begin(), index_keep_.end());
    auto* grm_buf = new float[num_byte_buffer_];
    auto* grm_out_buffer = new float[num_byte_buffer_];
    float *cur_grm_pos, *cur_out_pos;
    for (std::size_t part_index = 0; part_index != index_grm_pairs_.size(); part_index++) {
        if (fread(grm_buf, sizeof(float), byte_part_grms_[part_index], s_file) != byte_part_grms_[part_index]) {
            LOGGER.e(0, "Failed to read GRM between line " + std::to_string(index_grm_pairs_[part_index].first + 1) + " and " + std::to_string(index_grm_pairs_[part_index].second + 1));
        };
        if (part_index % 50 == 0) {
            LOGGER.i(2, "Processing part " + std::to_string(part_index + 1));
        }
        cur_grm_pos = grm_buf;
        cur_out_pos = grm_out_buffer;
        for (int id1 = index_grm_pairs_[part_index].first; id1 != index_grm_pairs_[part_index].second + 1; id1++) {
            if (keeps.find(id1) == keeps.end()) {
                cur_grm_pos += id1 + 1;
                continue;
            }
            for (int id2 : index_keep_) {
                if (id2 > id1) break;
                *(cur_out_pos++) = *(cur_grm_pos + id2);
            }
            cur_grm_pos += id1 + 1;
        }
        uint64_t size_write = cur_out_pos - grm_out_buffer;
        if (fwrite(grm_out_buffer, sizeof(float), size_write, d_file) != size_write) {
            LOGGER.e(0, "Failed to write the output file, please check the disk condition or permission");
        };
    }
    delete[] grm_buf;
    delete[] grm_out_buffer;
}

GRM::GRM(Pheno* initial_pheno, Marker* initial_marker) {
    this->pheno_ = initial_pheno;
    this->marker_ = initial_marker;
    this->geno_ = new Geno(initial_pheno, initial_marker);
    // Pay attention to not reflect the newest changes of keep;
    this->index_keep_ = pheno_->get_index_keep();
    this->part_ = std::stoi(options_["cur_part"]);
    this->num_parts_ = std::stoi(options_["num_parts"]);

    // divide the genotype into equal length
    std::vector<uint32_t> parts;
    if (options_.find("use_blas") != options_.end()) {
        b_blas_ = true;
        parts = divide_parts_mem(pheno_->count_keep(), num_parts_);
    } else {
        b_blas_ = false;
        parts = divide_parts(0, pheno_->count_keep() - 1, num_parts_);
    }

    if (parts.size() != num_parts_) {
        LOGGER.w(0, "cannot divide into " + std::to_string(num_parts_) + ". Use " + std::to_string(parts.size()) + " instead.");
        this->num_parts_ = parts.size();
    }

    if (part_ > this->num_parts_) {
        LOGGER.e(0, "cannot calculate when" + std::to_string(part_) + " is larger than " + std::to_string(this->num_parts_));
    } else {
        if (part_ == 1) {
            part_keep_indices_ = std::make_pair(0, parts[0]);
        } else {
            part_keep_indices_ = std::make_pair(parts[part_ - 2] + 1, parts[part_ - 1]);
        }
    }

    // init the geno buffers

    reg_bit_width_ = 64;
    this->num_grm_handle_ = reg_bit_width_ / 64;
    this->num_count_handle_ = reg_bit_width_ / 32;
    this->num_block_handle_ = reg_bit_width_ / 16;
    this->num_marker_process_block_ = this->num_marker_block_ * this->num_block_handle_;

    // init the count mask buffer;

    // init the grm and counts buffer
    num_individual_ = part_keep_indices_.second - part_keep_indices_.first + 1;
    num_grm_ = ((uint64_t)part_keep_indices_.first + part_keep_indices_.second + 2) * num_individual_ / 2;

    uint64_t fill_grm = (num_grm_ + num_count_handle_ - 1) / num_count_handle_ * num_count_handle_;
    uint64_t fill_n = fill_grm;
    if (b_blas_) {
        fill_grm = (uint64_t)num_individual_ * (part_keep_indices_.second + 1);
    }

    int ret_grm = posix_memalign((void**)&grm_, 32, fill_grm * sizeof(double));
    if (ret_grm) {
        LOGGER.e(0, "can't allocate enough memory to store the (parted) GRM: " + std::to_string(fill_grm * sizeof(double) / 1024.0 / 1024 / 1024) + "GB required.");
    }
    memset(grm_, 0, fill_grm * sizeof(double));

    num_pair_entries_ = fill_n;

    blas_num_part_ = static_cast<int>(num_individual_);
    blas_num_total_ = static_cast<int>(part_keep_indices_.second) + 1;
    blas_n_sample_ = blas_num_total_;
    blas_s_n_ = blas_num_total_ - blas_num_part_;
    blas_bytes_std_geno_ = static_cast<int>(sizeof(double)) * blas_n_sample_;
    const int blas_marker_per_n = static_cast<int>(sizeof(uintptr_t)) * CHAR_BIT;
    blas_num_n_sample_block_ = (blas_num_total_ + blas_marker_per_n - 1) / blas_marker_per_n;

    sub_miss_ = new uint32_t[index_keep_.size() + 64]();

    // calculate each index in pair thread;
    int num_thread = omp_get_max_threads();
    index_grm_pairs_.reserve(num_thread);
    std::vector<uint32_t> thread_parts = divide_parts(part_keep_indices_.first, part_keep_indices_.second, num_thread);
    const int num_thread_parts = static_cast<int>(thread_parts.size());
    if (num_thread != num_thread_parts) {
        LOGGER.w(0, "cannot run in " + std::to_string(num_thread) + " threads. Use " + std::to_string(thread_parts.size()) + " instead");
    }

    index_grm_pairs_.emplace_back(part_keep_indices_.first, thread_parts[0]);
    for (int index = 1; index != num_thread_parts; index++) {
        index_grm_pairs_.emplace_back(thread_parts[index - 1] + 1, thread_parts[index]);
    }

    if (options_b_.find("isDominance") != options_b_.end()) {
        is_dominance_ = options_b_["isDominance"];
    }

    if (options_b_.find("isMtd") != options_b_.end()) {
        is_mtd_ = options_b_["isMtd"];
    }

    std::string fstring = b_blas_ ? " v2 " : " ";
    std::string com_string = std::string("Computing the ") + (is_dominance_ ? "dominance " : "") + "genetic relationship matrix (GRM)" + fstring + "...";
    LOGGER.i(0, com_string);
    LOGGER.i(0, "Subset " + std::to_string(part_) + "/" + std::to_string(num_parts_) + ", no. subject " + std::to_string(part_keep_indices_.first + 1) + "-" + std::to_string(part_keep_indices_.second + 1));
    LOGGER.i(1, std::to_string(num_individual_) + " samples, " + std::to_string(marker_->count_extract()) + " markers, " + std::to_string(num_grm_) + " GRM elements");

    o_name_ = options_["out"];

    if (is_dominance_) {
        o_name_ += ".d";
    }

    output_id();

#ifndef NDEBUG
    o_geno0 = fopen("./test.bin", "wb");
    o_mask0 = fopen("./test_mask.bin", "wb");
#endif
}

void GRM::output_id() {
    std::vector<std::string> out_id = pheno_->get_id(part_keep_indices_.first, part_keep_indices_.second);

    std::string o_grm_id = o_name_ + ".grm.id";
    std::ofstream grm_id(o_grm_id.c_str());

    if (!grm_id) {
        LOGGER.e(0, "cannot open the file [" + o_grm_id + "] to write");
    }
    std::copy(out_id.begin(), out_id.end(), std::ostream_iterator<std::string>(grm_id, "\n"));
    grm_id.close();
    LOGGER.i(0, "IDs for the GRM file have been saved in the file [" + o_grm_id + "]");
}

void flip64(uintptr_t masks[64]) {
    int j, k;
    uint64_t mask, xor_diff;
    for (j = 32, mask = 0x00000000FFFFFFFF; j; j >>= 1, mask ^= mask << j) {
        for (k = 0; k < 64; k = ((k | j) + 1) & ~j) {
            xor_diff = (masks[k] ^ (masks[k | j] >> j)) & mask;
            masks[k] ^= xor_diff;
            masks[k | j] ^= (xor_diff << j);
        }
    }
}

uint64_t revbits(uint64_t value) {
    uint64_t xor_diff;
    value = (value << 32) | (value >> 32);         // Swap register halves.
    value = (value & 0x0001FFFF0001FFFFLL) << 15 | // Rotate left
            (value & 0xFFFE0000FFFE0000LL) >> 17;  // 15.
    xor_diff = (value ^ (value >> 10)) & 0x003F801F003F801FLL;
    value = (xor_diff | (xor_diff << 10)) ^ value;
    xor_diff = (value ^ (value >> 4)) & 0x0E0384210E038421LL;
    value = (xor_diff | (xor_diff << 4)) ^ value;
    xor_diff = (value ^ (value >> 2)) & 0x2248884222488842LL;
    value = (xor_diff | (xor_diff << 2)) ^ value;
    return value;
}

#if defined(__linux__) && GCTA_CPU_x86
__attribute__((target("default")))
#endif

#if defined(__linux__) && GCTA_CPU_x86
__attribute__((target("popcnt")))
#endif
uint32_t popcounts(uint64_t dw) {
    return POPCOUNT(dw);
}

void GRM::calculate_grm_blas(uintptr_t* grm_values, const std::vector<uint32_t>& marker_index) {
    int num_marker = marker_index.size();

    // Local views of the instance geometry; the values used to be function-
    // local statics, which would leak across in-process GRM instances.
    const int num_part = blas_num_part_;
    const int num_total = blas_num_total_;
    const int n_sample = blas_n_sample_;
    const int s_n = blas_s_n_;
    const int bytes_std_geno = blas_bytes_std_geno_;

    #pragma omp parallel for
    for (int i = 0; i < num_marker; i++) {
        GenoBufItem& item = gbufitems_[i];
        item.extracted_marker_index_ = marker_index[i];
        geno_->get_geno_double(grm_values, i, &item);
    }

    std::vector<int> valid_index;
    valid_index.reserve(num_marker);
    for (int i = 0; i < num_marker; i++) {
        if (gbufitems_[i].valid_) {
            valid_index.push_back(i);
        }
    }

    int cur_num_valid_markers = valid_index.size();

    for (int i = 0; i < cur_num_valid_markers; i++) {
        int cur_index = valid_index[i];
        memcpy(std_geno_ + i * n_sample, gbufitems_[cur_index].geno_.data(), bytes_std_geno);
        sd_.push_back(gbufitems_[cur_index].sd_);
    }

    static char notrans = 'N', trans = 'T';
    static double alpha = 1.0, beta = 1.0;
    static char uplo = 'L';
    // A * At
    if (part_keep_indices_.first == 0) {
        numeric_backend::dsyrk(&uplo, &notrans, &num_total, &cur_num_valid_markers, &alpha, std_geno_, &n_sample, &beta, grm_, &num_part);
    } else {
        numeric_backend::dgemm(&notrans, &trans, &num_part, &s_n, &cur_num_valid_markers, &alpha, std_geno_ + part_keep_indices_.first, &n_sample, std_geno_, &n_sample, &beta, grm_, &num_part);
        double* grm_start = grm_ + ((uint64_t)s_n) * num_part;
        numeric_backend::dsyrk(&uplo, &notrans, &num_part, &cur_num_valid_markers, &alpha, std_geno_ + part_keep_indices_.first, &n_sample, &beta, grm_start, &num_part);
    }

    bool no_missing = true;
    for (int i = 0; i < cur_num_valid_markers; i++) {
        if (static_cast<int>(gbufitems_[valid_index[i]].n_valid_n_) != num_total) {
            no_missing = false;
            break;
        }
    }
    if (!no_missing && !has_missing_) {
        has_missing_ = true;
        allocate_n();
    }
    if (!no_missing) {
        const int marker_per_n = sizeof(uintptr_t) * CHAR_BIT;
        int num_nblock = (cur_num_valid_markers + marker_per_n - 1) / marker_per_n;
        const int num_n_sample_block = blas_num_n_sample_block_;
        auto* sample_miss = new uintptr_t[num_n_sample_block * marker_per_n];
        for (int i = 0; i < num_nblock; i++) {
            int last_index = marker_per_n * (i + 1);
            int last_valid_index = last_index > cur_num_valid_markers ? cur_num_valid_markers : last_index;

            int base_marker_index = marker_per_n * i;
            #pragma omp parallel for
            for (int j = 0; j < num_n_sample_block; j++) {
                int base_miss_index = j * marker_per_n;
                for (int k = base_marker_index; k < last_valid_index; k++) {
                    int cur_marker_index = valid_index[k];
                    sample_miss[base_miss_index + k - base_marker_index] = revbits(gbufitems_[cur_marker_index].missing_[j]);
                }
                for (int k = last_valid_index; k < last_index; k++) {
                    sample_miss[base_miss_index + k - base_marker_index] = 0UL;
                }

                flip64(&sample_miss[base_miss_index]);

                for (int k = base_miss_index; k < base_miss_index + marker_per_n; k++) {
                    sub_miss_[k] += popcounts(sample_miss[k]);
                }
            }
            #pragma omp parallel for
            for (std::size_t index = 0; index < index_grm_pairs_.size(); index++) {
                auto index_pair = index_grm_pairs_[index];
                n_thread(index_pair.first, index_pair.second, sample_miss);
            }
        }
        delete[] sample_miss;
    }

    finished_marker_ += num_marker;

    num_valid_markers_ += cur_num_valid_markers;
}

bool write_grm(float* grm, float* counts, FILE* grm_out, FILE* n_out, uint32_t row_index, float thresh = -99) {
    if (thresh == -99) {
        // binary output
        size_t count = row_index + 1;
        if (fwrite(grm, sizeof(float), count, grm_out) != count) {
            LOGGER.e(0, "can't write GRM values.");
        }
        if (fwrite(counts, sizeof(float), count, n_out) != count) {
            LOGGER.e(0, "can't write GRM marker counts.");
        }
    } else {
        std::stringstream ss;
        ss << std::setprecision(std::numeric_limits<float>::digits10 + 2);
        for (std::size_t i = 0; i <= row_index; i++) {
            float tmp_grm = grm[i];
            if (tmp_grm >= thresh) {
                ss << row_index << "\t" << i << "\t" << tmp_grm << "\n";
            }
        }
        const std::string output_text = ss.str();
        if (output_text.size() > 0 && fputs(output_text.c_str(), grm_out) == EOF) {
            LOGGER.e(0, "can't write sparse GRM values.");
        }
    }
    return true;
}

void GRM::deduce_grm() {
    LOGGER.i(0, "The GRM computation is completed.");
    float thresh = -99;
    bool is_sparse = false;
    if (options_d_.find("sparse_cutoff") != options_d_.end()) {
        thresh = options_d_["sparse_cutoff"];
        is_sparse = true;
        LOGGER.i(0, "Saving sparse GRM with a cutoff " + std::to_string(thresh) + "...");
    } else {
        LOGGER.i(0, "Saving GRM...");
    }
    // Just for test
#ifndef NDEBUG
    fclose(o_geno0);
    fclose(o_mask0);
#endif

    FILE *grm_out, *n_out;
    if (is_sparse) {
        std::string grm_name = o_name_ + ".grm.sp";
        grm_out = fopen(grm_name.c_str(), "wb");
        n_out = nullptr;
        if (!grm_out) {
            LOGGER.e(0, "can't open " + o_name_ + ".grm.sp to write");
        }
    } else {
        std::string grm_name = o_name_ + ".grm.bin";
        std::string n_name = o_name_ + ".grm.N.bin";
        grm_out = fopen(grm_name.c_str(), "wb");
        n_out = fopen(n_name.c_str(), "wb");
        if ((!grm_out) || (!n_out)) {
            LOGGER.e(0, "can't open " + o_name_ + ".grm.bin or .grm.N.bin to write");
        }
    }

    float mtd_weight = 1.0;
    if (options_b_["isMtd"]) {
        float weight = 0;
        if (!is_dominance_) {
            for (std::size_t i = 0; i < num_valid_markers_; i++) {
                weight += sd_[i];
            }
        } else {
            for (std::size_t i = 0; i < num_valid_markers_; i++) {
                weight += sd_[i] * sd_[i];
            }
        }
        mtd_weight = 1.0 / (weight / num_valid_markers_);
    }

    uint32_t num_sample = index_keep_.size();
    auto* w_grm = new float[num_sample];
    auto* pair_marker_counts = new float[num_sample];

    double* po_grm = grm_;
    uint32_t* pair_counts_pointer = pair_snp_counts_;

    uint64_t part_stride = part_keep_indices_.second - part_keep_indices_.first + 1;

    if (b_blas_) {
        if (!has_missing_) {
            const int num_part_pairs = static_cast<int>(part_keep_indices_.second) + 1;
            for (int pair1 = part_keep_indices_.first; pair1 != num_part_pairs; pair1++) {
                uint32_t pair_marker_count = num_valid_markers_;
                for (int pair2 = 0; pair2 != pair1 + 1; pair2++) {
                    pair_marker_counts[pair2] = (float)pair_marker_count;
                    if (pair_marker_count) {
                        w_grm[pair2] = (float)((*(po_grm + (uint64_t)pair2 * part_stride)) / pair_marker_count) * mtd_weight;
                    } else {
                        w_grm[pair2] = 0.0;
                    }
                }
                write_grm(w_grm, pair_marker_counts, grm_out, n_out, pair1, thresh);
                po_grm = po_grm + 1;
            }
        } else {
            const int num_part_pairs = static_cast<int>(part_keep_indices_.second) + 1;
            for (int pair1 = part_keep_indices_.first; pair1 != num_part_pairs; pair1++) {
                uint32_t sub_miss1 = num_valid_markers_ - sub_miss_[pair1];
                for (int pair2 = 0; pair2 != pair1 + 1; pair2++) {
                    uint32_t pair_marker_count = *(pair_counts_pointer + pair2) + sub_miss1 - sub_miss_[pair2];
                    pair_marker_counts[pair2] = (float)pair_marker_count;

                    if (pair_marker_count) {
                        w_grm[pair2] = (float)((*(po_grm + (uint64_t)pair2 * part_stride)) / pair_marker_count) * mtd_weight;
                    } else {
                        w_grm[pair2] = 0.0;
                    }
                }
                write_grm(w_grm, pair_marker_counts, grm_out, n_out, pair1, thresh);
                pair_counts_pointer = pair_counts_pointer + pair1 + 1;
                po_grm = po_grm + 1;
            }
        }
    }

    if (grm_out && fclose(grm_out) != 0) {
        LOGGER.e(0, "can't finish writing GRM output.");
    }
    if (n_out && fclose(n_out) != 0) {
        LOGGER.e(0, "can't finish writing GRM marker counts.");
    }
    delete[] w_grm;
    delete[] pair_marker_counts;
    if (!is_sparse) {
        LOGGER.i(0, "GRM has been saved in the file [" + o_name_ + ".grm.bin]");
        LOGGER.i(0, "Number of SNPs in each pair of individuals has been saved in the file [" + o_name_ + ".grm.N.bin]");
    } else {
        LOGGER.i(0, "GRM has been saved in the file [" + o_name_ + ".grm.sp]");
    }
}

void GRM::allocate_n() {
    if (pair_snp_counts_) {
        return;
    }
    int ret = posix_memalign((void**)&pair_snp_counts_, 32, num_pair_entries_ * sizeof(uint32_t));
    if (ret) {
        LOGGER.e(0, "can't allocate enough memory to store (parted) N: " + std::to_string(num_pair_entries_ * sizeof(uint32_t) / 1024.0 / 1024 / 1024) + "GB required.");
    }
    memset(pair_snp_counts_, 0, num_pair_entries_ * sizeof(uint32_t));
}

void GRM::n_thread(int grm_index_from, int grm_index_to, const uintptr_t* cur_cmask) {
    uint64_t start_pos = ((uint64_t)grm_index_from + 1 + part_keep_indices_.first) * (grm_index_from - part_keep_indices_.first) / 2;

    uint32_t* pair_counts_start = pair_snp_counts_ + start_pos;
    uint32_t* pair_counts_pointer = pair_counts_start;
    const uintptr_t* p_cmask1 = cur_cmask + grm_index_from;
    for (int index_pair1 = grm_index_from; index_pair1 != grm_index_to + 1; index_pair1++) {
        const uintptr_t* p_cmask2 = cur_cmask;
        uintptr_t cmask1 = *p_cmask1++;
        if (cmask1) {
            for (int index_pair2 = 0; index_pair2 != index_pair1 + 1; index_pair2++) {
                uintptr_t cmask2 = *p_cmask2++;
                if (cmask2) {
                    uintptr_t cmask = cmask1 & cmask2;
                    if (cmask) {
                        *pair_counts_pointer += popcounts(cmask);
                    }
                }
                pair_counts_pointer++;
            }
        } else {
            pair_counts_pointer += index_pair1 + 1;
        }
    }
}

std::vector<uint32_t> GRM::divide_parts_mem(uint32_t n_sample, uint32_t requested_parts) {
    int parts = requested_parts;
    std::vector<double> n_part(parts);
    std::vector<double> n_each_part(parts);
    n_part[0] = 1;
    n_each_part[0] = 1;
    for (int i = 1; i < parts; i++) {
        double previous_n = n_part[i - 1];
        double cur_n = (sqrt(36.0 * previous_n * previous_n + 100.0) - 6.0 * previous_n) / 10.0;
        n_each_part[i] = cur_n;
        n_part[i] = previous_n + cur_n;
    }

    double x1 = n_sample / n_part[parts - 1];
    std::vector<uint32_t> div_parts(parts);
    uint32_t total_num = 0;
    for (int i = 0; i < parts - 1; i++) {
        uint32_t cur_n = round(n_each_part[i] * x1);
        total_num = cur_n + total_num;
        div_parts[i] = total_num - 1;
    }
    div_parts[parts - 1] = n_sample - 1;
    return div_parts;
}

std::vector<uint32_t> GRM::divide_parts(uint32_t from, uint32_t to, uint32_t requested_parts) {
    std::vector<uint64_t> num_indi_grms;
    num_indi_grms.reserve(to - from + 1);
    for (uint64_t index = from; index != to + 1; index++) {
        num_indi_grms.push_back((index + 2 + from) * (index + 1 - from) / 2);
    }

    uint64_t indi_parts = num_indi_grms[to - from] / requested_parts;
    std::vector<uint32_t> parts;
    parts.reserve(requested_parts);
    std::vector<uint64_t>::iterator upper;
    for (uint32_t index = 1; index <= requested_parts; index++) {
        upper = std::upper_bound(num_indi_grms.begin(), num_indi_grms.end(), indi_parts * index);
        if (upper != num_indi_grms.begin()) {
            upper--;
            if (*upper < indi_parts * index) {
                upper++;
            }
        }
        parts.push_back(upper - num_indi_grms.begin() + from);
    }
    parts.erase(unique(parts.begin(), parts.end()), parts.end());
    return parts;
}

int GRM::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    int return_value = 0;
    options_["out"] = options_in["out"][0];

    if (options_in.find("--grm") != options_in.end()) {
        if (options_in["--grm"].size() == 1) {
            options_["grm_file"] = options_in["--grm"][0];
        } else {
            LOGGER.e(0, "can't handle multiple GRM files");
        }
        options_in.erase("--grm");
        if (options_in.find("--grm-cutoff") != options_in.end() ||
            options_in.find("--grm-singleton") != options_in.end() ||
            options_in.find("--make-bK") != options_in.end()) {
            if (options_["grm_file"] == options_["out"]) {
                LOGGER.e(0, "it is not allowed to have the same file name for the input and the output files.");
            }
        }
    }

    add_one_file_option("keep_file", "", "--keep", options_in, options_);
    add_one_file_option("remove_file", "", "--remove", options_in, options_);
    add_one_file_option("mgrm", "", "--mgrm", options_in, options_);

    int num_parts = 1;
    int cur_part = 1;

    std::string part_grm = "--make-grm-part";
    std::string part_grm_d = "--make-grm-d-part";
    std::string part_grm_xchr = "--make-grm-xchr-part";
    bool bool_part_grm = options_in.find(part_grm) != options_in.end();
    bool bool_part_grm_d = options_in.find(part_grm_d) != options_in.end();
    bool bool_part_grm_xchr = options_in.find(part_grm_xchr) != options_in.end();
    std::string part_grm_symbol = "";
    bool is_dominance = false;
    if (bool_part_grm) {
        part_grm_symbol = part_grm;
        is_dominance = false;
    }
    if (bool_part_grm_d) {
        part_grm_symbol = part_grm_d;
        is_dominance = true;
    }
    if (bool_part_grm_xchr) {
        part_grm_symbol = part_grm_xchr;
        is_dominance = false;
    }
    if (bool_part_grm && bool_part_grm_d && bool_part_grm_xchr) {
        LOGGER.e(0, "can't specify --make-grm-part, --make-grm-d-part or --make-grm-xchr-part together.");
    }

    if (bool_part_grm || bool_part_grm_d || bool_part_grm_xchr) {
        if (options_in[part_grm_symbol].size() == 2) {
            try {
                num_parts = std::stoi(options_in[part_grm_symbol][0]);
                cur_part = std::stoi(options_in[part_grm_symbol][1]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, part_grm_symbol + " can only deal with integer value.");
            }
            if (num_parts <= 0 || cur_part <= 0) {
                LOGGER.e(0, part_grm_symbol + " arguments should be >= 1");
            }
            if (num_parts < cur_part) {
                LOGGER.e(0, part_grm_symbol + "the 1st parameter (number of parts) can't be smaller than the 2nd parameter");
            }

            std::string s_parts = std::to_string(num_parts);
            std::string c_parts = std::to_string(cur_part);
            options_["out"] = options_["out"] + ".part_" + s_parts + "_" + std::string(s_parts.length() - c_parts.length(), '0') + c_parts;
            options_in["out"][0] = options_["out"];
            options_in.erase(part_grm_symbol);
            if (!bool_part_grm_xchr) {
                std::map<std::string, std::vector<std::string>> t_option;
                t_option["--autosome"] = {};
                Marker::register_option(t_option);
                process_functions_.emplace_back("make_grm");
                return_value++;
            } else {
                options_in["--make-grm-xchr"] = {};
            }

        } else {
            LOGGER.e(0, part_grm_symbol + " takes two arguments: the number of total parts and the part number to be calculated currently");
        }
    }

    options_["num_parts"] = std::to_string(num_parts);
    options_["cur_part"] = std::to_string(cur_part);

    if (options_in.find("--grm-singleton") != options_in.end()) {
        options_in["--make-grm"] = {};
    }

    std::string op_grmx = "--make-grm-xchr";
    options_b_["xchr"] = false;
    if (options_in.find(op_grmx) != options_in.end()) {
        process_functions_.emplace_back("make_grmx");
        options_b_["xchr"] = true;
        options_in.erase(op_grmx);
        return_value++;
    }

    std::string op_grm_d = "--make-grm-d";
    if (options_in.find(op_grm_d) != options_in.end()) {
        is_dominance = true;
        process_functions_.emplace_back("make_grm");
        options_in.erase(op_grm_d);

        std::map<std::string, std::vector<std::string>> t_option;
        t_option["--autosome"] = {};
        Marker::register_option(t_option);

        return_value++;
    }

    options_b_["isMtd"] = false;
    std::string op_grm_mtd = "--make-grm-alg";
    if (options_in.find(op_grm_mtd) != options_in.end()) {
        if (options_in[op_grm_mtd].empty()) {
            LOGGER.e(0, "no --make-grm-alg parameter found");
        }
        if (std::stoi(options_in[op_grm_mtd][0]) > 0)
            options_b_["isMtd"] = true;
    }

    std::string op_grm_sparse = "--sparse-cutoff";
    if (options_in.find(op_grm_sparse) != options_in.end()) {
        if (options_in[op_grm_sparse].size() == 0) {
            options_d_["sparse_cutoff"] = 0.05;
        } else if (options_in[op_grm_sparse].size() >= 1) {
            options_d_["sparse_cutoff"] = std::stod(options_in[op_grm_sparse][0]);
        }
    }

    std::string op_grm_unify = "--unify-grm";
    if (options_in.find(op_grm_unify) != options_in.end()) {
        process_functions_.emplace_back("unify_grm");
        options_in.erase(op_grm_unify);
        return_value++;
    }

    std::string op_grm = "--subtract-grm";
    if (options_in.find(op_grm) != options_in.end()) {
        process_functions_.emplace_back("subtract_grm");
        options_in.erase(op_grm);
        return_value++;
    }

    if (options_in.find("--make-grm") != options_in.end()) {
        is_dominance = false;
        if (options_.find("grm_file") == options_.end()) {
            process_functions_.emplace_back("make_grm");
            options_in.erase("--make-grm");
            std::map<std::string, std::vector<std::string>> t_option;
            t_option["--autosome"] = {};
            Marker::register_option(t_option);
            return_value++;
        } else {
            if (options_in.find("--grm-cutoff") != options_in.end()) {
                if (options_in["--grm-cutoff"].size() == 1) {
                    options_d_["grm_cutoff"] = std::stod(options_in["--grm-cutoff"][0]);
                } else {
                    LOGGER.e(0, "--grm-cutoff can't deal with more than one value currently");
                }
                if (options_.find("grm_file") == options_.end()) {
                    LOGGER.e(0, "can't find the --grm flag that is essential to --grm-cutoff");
                }

                process_functions_.emplace_back("grm_cutoff");
                options_in.erase("--grm-cutoff");

                return_value++;
            }

            std::string opitem = "--grm-singleton";

            if (options_in.find(opitem) != options_in.end()) {
                if (options_in[opitem].size() == 1) {
                    options_d_["grm_cutoff"] = std::stod(options_in[opitem][0]);
                } else {
                    LOGGER.e(0, opitem + " can't deal with more than one value currently.");
                }
                if (options_.find("grm_file") == options_.end()) {
                    LOGGER.e(0, "can't find the --grm flag that is essential to " + opitem);
                }

                process_functions_.emplace_back("grm_cutoff");
                options_in.erase(opitem);
                options_["no_grm"] = "true";
                options_["cutoff_detail"] = "true";

                return_value++;
            }

            if (options_in.find("--cutoff-detail") != options_in.end()) {
                options_["cutoff_detail"] = "true";
            }
        }
    }

    std::vector<std::string> flags = {"--make-bK-sparse", "--make-bK"};
    std::vector<bool> is_sparse = {true, false};
    for (std::size_t index = 0; index != flags.size(); index++) {
        std::string cur_flag = flags[index];
        if (options_in.find(cur_flag) != options_in.end()) {
            if (options_.find("grm_file") == options_.end()) {
                LOGGER.e(0, "can't find the --grm flag that is essential to " + cur_flag);
            }
            if (options_in[cur_flag].size() == 1) {
                options_d_["grm_cutoff"] = std::stod(options_in[cur_flag][0]);
                options_b_["sparse"] = is_sparse[index];
                process_functions_.emplace_back("make_fam");
            } else if (options_in[cur_flag].size() == 2) {
                options_d_["grm_cutoff"] = std::stod(options_in[cur_flag][0]);
                options_b_["sparse"] = is_sparse[index];
                options_d_["grm_set_value"] = std::stod(options_in[cur_flag][1]);
                process_functions_.emplace_back("make_fam");
            } else {
                LOGGER.e(0, cur_flag + " can't deal with more than one value currently.");
            }
            return_value++;
        }
    }

    options_b_["isDominance"] = is_dominance;

    options_["use_blas"] = "yes";

    return return_value;
}

void GRM::set_operation_options(const OperationOptions& options) {
    // Typed next-CLI operations share the existing module state without
    // serializing legacy flags; clear it so repeated in-process calls cannot
    // inherit another operation's input or modifiers.
    options_.clear();
    options_d_.clear();
    options_b_.clear();
    process_functions_.clear();
    options_["out"] = options.output_prefix_;
    if (!options.keep_file_.empty()) options_["keep_file"] = options.keep_file_;
    if (!options.remove_file_.empty()) options_["remove_file"] = options.remove_file_;
}

void GRM::process_cutoff(const OperationOptions& options) {
    set_operation_options(options);
    options_["grm_file"] = options.grm_file_;
    options_d_["grm_cutoff"] = options.cutoff_;
    if (options.no_grm_) options_["no_grm"] = "true";
    if (options.cutoff_detail_) options_["cutoff_detail"] = "true";
    GRM grm;
    grm.cut_rel(static_cast<float>(options.cutoff_), options.no_grm_);
}

void GRM::process_unify(const OperationOptions& options) {
    set_operation_options(options);
    options_["mgrm"] = options.grm_list_file_;
    GRM grm;
    grm.unify_grm(options.grm_list_file_, options.output_prefix_);
}

void GRM::process_subtract(const OperationOptions& options) {
    set_operation_options(options);
    options_["mgrm"] = options.grm_list_file_;
    GRM grm;
    grm.subtract_grm(options.grm_list_file_, options.output_prefix_);
}

void GRM::set_construction_options(const ConstructionOptions& options) {
    // Typed next-CLI construction shares the module state with the legacy
    // entry; clear it so repeated in-process calls cannot inherit another
    // operation's input or modifiers.
    options_.clear();
    options_d_.clear();
    options_b_.clear();
    process_functions_.clear();
    options_["out"] = options.output_prefix_;
    options_["num_parts"] = std::to_string(options.num_parts_);
    options_["cur_part"] = std::to_string(options.part_);
    options_["use_blas"] = "yes";
    options_b_["isDominance"] = options.dominance_;
    options_b_["isMtd"] = options.algorithm_ > 0;
    if (options.sparse_) {
        options_d_["sparse_cutoff"] = options.sparse_cutoff_;
    }
}

void GRM::set_big_k_options(const BigKOptions& options) {
    options_.clear();
    options_d_.clear();
    options_b_.clear();
    process_functions_.clear();
    options_["out"] = options.output_prefix_;
    options_["grm_file"] = options.grm_file_;
    if (!options.keep_file_.empty()) options_["keep_file"] = options.keep_file_;
    if (!options.remove_file_.empty()) options_["remove_file"] = options.remove_file_;
    options_d_["grm_cutoff"] = options.cutoff_;
    options_b_["sparse"] = options.sparse_;
    if (options.has_custom_value_) {
        options_d_["grm_set_value"] = options.custom_value_;
    }
}

void GRM::process_construction(const ConstructionOptions& options) {
    // The typed loaders set the same static state the legacy registration
    // builds from flags; the additive/dominance autosome forcing and the
    // X-chromosome selection follow the legacy modifiers.
    Pheno::InputOptions pheno_input;
    pheno_input.bfile_ = options.bfile_;
    pheno_input.mbfile_ = options.mbfile_;
    pheno_input.keep_file_ = options.keep_file_;
    pheno_input.remove_file_ = options.remove_file_;
    pheno_input.update_sex_file_ = options.update_sex_file_;
    Pheno::configure_input(pheno_input);

    Marker::InputOptions marker_input;
    marker_input.bfile_ = options.bfile_;
    marker_input.mbfile_ = options.mbfile_;
    marker_input.extract_file_ = options.extract_file_;
    marker_input.exclude_file_ = options.exclude_file_;
    marker_input.update_ref_allele_file_ = options.update_ref_allele_file_;
    marker_input.autosome_num_ = options.autosome_num_;
    marker_input.chromosome_ = options.chromosome_;
    marker_input.autosome_ = options.xchr_ ? options.autosome_ : true;
    Marker::configure_input(marker_input);

    Geno::InputOptions geno_input;
    geno_input.bfile_ = options.bfile_;
    geno_input.mbfile_ = options.mbfile_;
    geno_input.maf_ = options.maf_;
    geno_input.max_maf_ = options.max_maf_;
    geno_input.geno_rate_ = options.geno_rate_;
    geno_input.dosage_compensation_ = options.dosage_compensation_;
    geno_input.update_freq_file_ = options.update_freq_file_;
    Geno::configure_input(geno_input);

    set_construction_options(options);

    if (options.xchr_) {
        LOGGER.i(0, "Note: this function takes X chromosome as non-PAR region.");
    } else {
        LOGGER.i(0, "Note: GRM is computed using the SNPs on the autosomes.");
    }
    run_make_grm(options.xchr_);
}

void GRM::process_big_k(const BigKOptions& options) {
    set_big_k_options(options);
    run_make_fam();
}

void GRM::run_make_grm(bool xchr) {
    Pheno pheno;
    Marker marker;
    GRM grm(&pheno, &marker);
    if (xchr) {
        grm.process_make_grmx();
    } else {
        grm.process_make_grm();
    }
}

void GRM::run_make_fam() {
    GRM grm;
    float* grm_value = nullptr;
    float value;
    if (options_d_.find("grm_set_value") != options_d_.end()) {
        value = options_d_["grm_set_value"];
        grm_value = &value;
    }
    grm.prune_fam(options_d_["grm_cutoff"], options_b_["sparse"], grm_value);
}

void GRM::process_make_grm() {
    n_marker_block_ = 128;
    gbufitems_ = new GenoBufItem[n_marker_block_];
    this->num_byte_geno_ = sizeof(double) * n_marker_block_ * (part_keep_indices_.second + 1);
    int ret = posix_memalign((void**)&std_geno_, 32, num_byte_geno_);
    if (ret != 0) {
        LOGGER.e(0, "can't allocate enough memory for the genotype buffer.");
    }

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    if (options_.find("use_blas") != options_.end()) {
        call_backs.emplace_back(std::bind(&GRM::calculate_grm_blas, this, std::placeholders::_1, std::placeholders::_2));
    } else {
        LOGGER.e(0, "the original version has been deleted. Please use GCTA >= 1.92.4");
    }
    geno_->set_grm_mode(true, is_dominance_);
    bool is_std = true;
    if (is_mtd_) is_std = false;
    std::vector<uint32_t> process_index = marker_->get_extract_index_autosome();
    sd_.reserve(process_index.size());
    LOGGER << "Computing GRM..." << std::endl;
    geno_->loop_double(process_index, n_marker_block_, true, true, is_std, true, call_backs);
    LOGGER << "  Used " << num_valid_markers_ << " valid SNPs." << std::endl;
    deduce_grm();
    delete[] gbufitems_;
    posix_mem_free(std_geno_);
    geno_->set_grm_mode(false, false);
}

void GRM::process_make_grmx() {
    n_marker_block_ = 128;
    gbufitems_ = new GenoBufItem[n_marker_block_];
    this->num_byte_geno_ = sizeof(double) * n_marker_block_ * (part_keep_indices_.second + 1);
    int ret = posix_memalign((void**)&std_geno_, 32, num_byte_geno_);
    if (ret != 0) {
        LOGGER.e(0, "can't allocate enough memory for the genotype buffer.");
    }

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    if (options_.find("use_blas") != options_.end()) {
        call_backs.emplace_back(std::bind(&GRM::calculate_grm_blas, this, std::placeholders::_1, std::placeholders::_2));
    } else {
        LOGGER.e(0, "the original version has been deleted. Please use GCTA >= 1.92.4");
    }
    geno_->set_grm_mode(true, is_dominance_);
    bool is_std = true;
    if (is_mtd_) is_std = false;
    std::vector<uint32_t> process_index = marker_->get_extract_index_x();
    sd_.reserve(process_index.size());
    LOGGER << "Computing GRM..." << std::endl;
    geno_->loop_double(process_index, n_marker_block_, true, true, is_std, true, call_backs);
    LOGGER << num_valid_markers_ << " valid SNPs are included." << std::endl;
    deduce_grm();
    delete[] gbufitems_;
    posix_mem_free(std_geno_);
    geno_->set_grm_mode(false, false);
}

void GRM::process_main() {
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
    for (auto& process_function : process_functions_) {
        if (process_function == "make_grm") {
            LOGGER.i(0, "Note: GRM is computed using the SNPs on the autosomes.");
            run_make_grm(false);
            return;
        }

        if (process_function == "make_grmx") {
            LOGGER.i(0, "Note: this function takes X chromosome as non-PAR region.");
            run_make_grm(true);
            return;
        }

        if (process_function == "grm_cutoff") {
            GRM grm;
            bool no_grm = false;
            if (options_.find("no_grm") != options_.end()) {
                no_grm = true;
            }
            grm.cut_rel(options_d_["grm_cutoff"], no_grm);
        }

        if (process_function == "make_fam") {
            run_make_fam();
        }

        if (process_function == "unify_grm") {
            GRM grm;
            grm.unify_grm(options_["mgrm"], options_["out"]);
        }
        if (process_function == "subtract_grm") {
            GRM grm;
            grm.subtract_grm(options_["mgrm"], options_["out"]);
        }
    }
}
