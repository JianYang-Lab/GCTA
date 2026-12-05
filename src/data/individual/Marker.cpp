/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: SNPs information in plink format.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "data/individual/Marker.h"

#include "cli/OptionFile.h"

#include "infra/Logger.h"
#include "infra/vector_utils.h"

#include <boost/algorithm/string.hpp>
#include <sqlite3.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

constexpr int NUM_BIM_COL = 6;

std::map<std::string, std::string> Marker::options_;
std::map<std::string, int> Marker::options_i_;

// Legacy adapter: convert the static registration state written by
// register_option into typed Options, then run the ordinary constructor.
// The operator[] reads keep the never-registered defaults (0) identical to
// the old constructor reads.
Marker::Options Marker::legacy_options() {
    Options opts;
    if (options_.find("marker_file") != options_.end()) {
        opts.bim_file_ = options_["marker_file"];
    }
    if (options_.find("m_file") != options_.end()) {
        opts.multi_bim_file_ = options_["m_file"];
    }
    if (options_.find("pvar_file") != options_.end()) {
        opts.pvar_file_ = options_["pvar_file"];
    }
    if (options_.find("m_pvar") != options_.end()) {
        opts.multi_pvar_file_ = options_["m_pvar"];
    }
    if (options_.find("bgen_file") != options_.end()) {
        opts.bgen_file_ = options_["bgen_file"];
    }
    if (options_.find("mbgen_file") != options_.end()) {
        opts.multi_bgen_file_ = options_["mbgen_file"];
    }
    if (options_.find("extract_file") != options_.end()) {
        opts.extract_file_ = options_["extract_file"];
    }
    if (options_.find("exclude_file") != options_.end()) {
        opts.exclude_file_ = options_["exclude_file"];
    }
    if (options_.find("update_ref_allele_file") != options_.end()) {
        opts.update_ref_allele_file_ = options_["update_ref_allele_file"];
    }
    opts.last_chr_autosome_ = options_i_["last_chr_autosome"];
    opts.start_chr_ = options_i_["start_chr"];
    opts.end_chr_ = options_i_["end_chr"];
    return opts;
}

Marker::Marker() : Marker(legacy_options()) {
}

Marker::Marker(const Options& options) : opts_(options) {
    // register_option keeps options_i_["last_chr"] at last_chr_autosome + 4.
    for (uint8_t index = 0; index <= opts_.last_chr_autosome_ + 4; index++) {
        chr_maps_[std::to_string(index)] = index;
    }
    int last_chr_autosome = opts_.last_chr_autosome_;
    chr_maps_["X"] = last_chr_autosome + 1;
    chr_maps_["x"] = last_chr_autosome + 1;
    chr_maps_["Y"] = last_chr_autosome + 2;
    chr_maps_["y"] = last_chr_autosome + 2;
    chr_maps_["XY"] = last_chr_autosome + 3;
    chr_maps_["xy"] = last_chr_autosome + 3;
    chr_maps_["MT"] = last_chr_autosome + 4;
    chr_maps_["mt"] = last_chr_autosome + 4;

    bool has_marker = false;

    if (!opts_.bim_file_.empty()) {
        read_bim(opts_.bim_file_);
        has_marker = true;
        raw_limits_.push_back(num_marker_);
    }

    if (!opts_.multi_bim_file_.empty()) {
        has_marker = true;
        read_mbim(opts_.multi_bim_file_);
    }

    if (!opts_.pvar_file_.empty()) {
        has_marker = true;
        read_pvar(opts_.pvar_file_);
        raw_limits_.push_back(num_marker_);
    }

    if (!opts_.multi_pvar_file_.empty()) {
        has_marker = true;
        read_mpvar(opts_.multi_pvar_file_);
    }

    if (!opts_.bgen_file_.empty()) {
        has_marker = true;
        read_bgen_index(opts_.bgen_file_);
        raw_limits_.push_back(num_marker_);
        index_extract_.resize(num_marker_);
        std::iota(index_extract_.begin(), index_extract_.end(), 0);
    }

    if (!opts_.multi_bgen_file_.empty()) {
        has_marker = true;
        read_mbgen(opts_.multi_bgen_file_);
    }

    if (!has_marker) {
        LOGGER.e(0, "no marker found.");
    }

    if (!opts_.extract_file_.empty()) {
        std::vector<std::string> extractlist = read_snplist(opts_.extract_file_);
        LOGGER << "Get " << extractlist.size() << " SNPs from list [" << opts_.extract_file_ << "]." << std::endl;
        extract_marker(extractlist, true);
    }

    if (!opts_.exclude_file_.empty()) {
        std::vector<std::string> excludelist = read_snplist(opts_.exclude_file_);
        LOGGER << "Get " << excludelist.size() << " SNPs from list [" << opts_.exclude_file_ << "]." << std::endl;
        extract_marker(excludelist, false);
    }
    reset_exclude();

    if (!opts_.update_ref_allele_file_.empty()) {
        LOGGER.i(0, "Reading reference alleles of SNPs from [" + opts_.update_ref_allele_file_ + "]...");
        std::vector<int> field_return;
        std::vector<std::string> fields;
        std::vector<bool> a_rev;
        match_snp_list_file(opts_.update_ref_allele_file_, 2, field_return, fields, a_rev, true);

        LOGGER.i(0, std::to_string(index_extract_.size()) + " reference alleles are updated.");
    }

    if (index_extract_.size() == 0) {
        LOGGER.e(0, "no SNP remained.");
    }
}

void Marker::match_snp_list_file(std::string filename, int num_min_fields, const std::vector<int>& field_return, std::vector<std::string>& fields, std::vector<bool>& a_rev, bool update_a_rev) {
    std::vector<std::string> list_fields;
    std::vector<bool> reversed_alleles;
    std::ifstream allele_file(filename.c_str());
    if (allele_file.fail()) {
        LOGGER.e(0, "can't open [" + filename + "] to read]");
    }

    int max_fields = num_min_fields;
    int require_fields = max_fields;
    for (auto index : field_return) {
        if (index >= 0 && index + 1 > require_fields) require_fields = index + 1;
    }

    std::vector<std::string> marker_name, ref_allele;
    std::string line;
    int num_line = 0;
    while (std::getline(allele_file, line)) {
        num_line++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        int num_elements = static_cast<int>(line_elements.size());
        boost::replace_all(line_elements[num_elements - 1], "\r", "");
        if (num_elements < require_fields) {
            LOGGER.e(0, "the file [" + filename + "], line " + std::to_string(num_line) + " has elements less than " + std::to_string(require_fields));
        }
        marker_name.push_back(line_elements[0]);

        if (num_elements >= 2) {
            ref_allele.push_back(line_elements[1]);
        }
        for (auto index : field_return) {
            int column = index;
            if (column < 0) {
                column = num_elements - 1;
                while (column > 0 && line_elements[column].empty()) column--;
            }
            list_fields.push_back(line_elements[column]);
        }
    }
    allele_file.close();

    // match snp name
    std::vector<uint32_t> marker_index, ref_index;
    common_indices_sorted_first(name_, marker_name, marker_index, ref_index);

    // match alleles
    std::vector<uint32_t> index_remained;
    index_remained.reserve(marker_index.size());
    std::vector<uint32_t> ref_index_remained;
    ref_index_remained.reserve(marker_index.size());
    if (ref_allele.size()) {
        reversed_alleles.reserve(marker_index.size());
        for (std::size_t i = 0; i < marker_index.size(); i++) {
            uint32_t cur_marker_index = marker_index[i];
            uint32_t cur_ref_index = ref_index[i];
            std::string cur_ref = ref_allele[cur_ref_index];
            std::transform(cur_ref.begin(), cur_ref.end(), cur_ref.begin(), toupper);
            if (a1_[cur_marker_index] == cur_ref) {
                reversed_alleles.push_back(a_rev_[cur_marker_index]);
                index_remained.push_back(cur_marker_index);
                ref_index_remained.push_back(cur_ref_index);
            } else if (a2_[cur_marker_index] == cur_ref) {
                reversed_alleles.push_back(!a_rev_[cur_marker_index]);
                index_remained.push_back(cur_marker_index);
                ref_index_remained.push_back(cur_ref_index);
            }
        }
    } else {
        index_remained = marker_index;
    }

    if (update_a_rev) {
        for (std::size_t i = 0; i < index_remained.size(); i++) {
            a_rev_[index_remained[i]] = reversed_alleles[i];
        }
    }

    // match original kept list
    std::vector<uint32_t> extract_index, export_index;
    common_indices_sorted_first(index_extract_, index_remained, extract_index, export_index);

    std::vector<uint32_t> index_common;
    index_common.resize(extract_index.size());
    std::transform(extract_index.begin(), extract_index.end(), index_common.begin(), [this](size_t pos) { return (this->index_extract_)[pos]; });

    int rm_snps = index_extract_.size() - index_common.size();
    if (rm_snps) {
        LOGGER.w(0, std::to_string(rm_snps) + " SNPs are removed due to mismatched SNP IDs or alleles.");
    }

    keep_raw_index(index_common);

    if (ref_allele.size()) {
        a_rev.resize(export_index.size());
        std::transform(export_index.begin(), export_index.end(), a_rev.begin(), [&reversed_alleles](size_t pos) { return reversed_alleles[pos]; });
    }

    int field_num = field_return.size();
    if (field_num) {
        fields.reserve(export_index.size() * field_num);
        for (auto i : export_index) {
            uint32_t t_index = ref_index_remained[i];
            uint32_t t_index_from = t_index * field_num;
            for (std::size_t j = t_index_from; j < t_index_from + field_num; j++) {
                fields.push_back(list_fields[j]);
            }
        }
    }
}

void Marker::read_mbim(std::string mfile) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, mfile, boost::is_any_of("\t "));
    raw_limits_.clear();
    for (auto& part_file : mfiles) {
        read_bim(part_file);
        raw_limits_.push_back(num_marker_);
    }
}

void Marker::read_mpvar(std::string mfile) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, mfile, boost::is_any_of("\t "));
    raw_limits_.clear();
    for (auto& part_file : mfiles) {
        read_pvar(part_file);
        raw_limits_.push_back(num_marker_);
    }
}

void Marker::read_mbgen(std::string mbgen_file) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, mbgen_file, boost::is_any_of("\t"));
    raw_limits_.clear();
    for (auto& mfile : mfiles) {
        read_bgen_index(mfile);
        raw_limits_.push_back(num_marker_);
    }

    index_extract_.resize(num_marker_);
    std::iota(index_extract_.begin(), index_extract_.end(), 0);
}

// cur_marker_index:  is the index point to position of index_extract_
std::vector<uint32_t> Marker::get_next_window_index(uint32_t cur_marker_index, uint32_t window, bool& chr_ends, bool& is_x, bool ret_raw) {
    std::vector<uint32_t> indices;
    if (cur_marker_index >= index_extract_.size()) {
        chr_ends = true;
        return indices;
    }
    uint32_t cur_index = index_extract_[cur_marker_index];

    uint32_t cur_pd = pd_[cur_index];
    uint8_t cur_chr = chr_[cur_index];
    uint32_t final_pd = window + cur_pd;

    chr_ends = false;
    bool success;
    is_x = (cur_chr == map_chr("X", success));

    for (uint32_t marker_index = cur_marker_index; marker_index < index_extract_.size(); marker_index++) {
        uint32_t snp_index = index_extract_[marker_index];
        if (chr_[snp_index] != cur_chr) {
            chr_ends = true;
            break;
        }
        if (pd_[snp_index] <= final_pd) {
            indices.push_back(ret_raw ? snp_index : marker_index);
        } else {
            break;
        }
    }
    return indices;
}

uint32_t Marker::get_next_size(const std::vector<uint32_t>& raw_ref, uint32_t cur_extract_index, uint32_t num, int& file_index, bool& chr_ends, uint8_t& is_sex_xy) {
    bool success;
    const uint8_t x_chr = map_chr("X", success);
    const uint8_t y_chr = map_chr("Y", success);
    if (cur_extract_index >= raw_ref.size()) {
        chr_ends = true;
        return 0;
    }
    uint32_t cur_index = raw_ref[cur_extract_index];
    uint8_t cur_chr = chr_[cur_index];

    chr_ends = false;

    if (cur_chr == x_chr) {
        is_sex_xy = 1;
    } else if (cur_chr == y_chr) {
        is_sex_xy = 2;
    } else {
        is_sex_xy = 0;
    }

    file_index = get_m_index(cur_index);
    uint32_t raw_index_limits = raw_limits_[file_index];

    uint32_t ret_size = 0;
    for (uint32_t marker_index = cur_extract_index; marker_index < cur_extract_index + num; marker_index++) {
        if (marker_index >= raw_ref.size()) {
            chr_ends = true;
            break;
        }
        uint32_t snp_index = raw_ref[marker_index];
        if (chr_[snp_index] != cur_chr) {
            chr_ends = true;
            break;
        }
        if (snp_index >= raw_index_limits) {
            break;
        }
        ret_size++;
    }
    return ret_size;
}

uint32_t Marker::get_next_window_size(uint32_t cur_marker_index, uint32_t window) {
    if (cur_marker_index >= index_extract_.size()) {
        return 0;
    }
    uint32_t cur_index = index_extract_[cur_marker_index];

    uint32_t cur_pd = pd_[cur_index];
    uint8_t cur_chr = chr_[cur_index];
    uint32_t final_pd = window + cur_pd;

    uint32_t count = 0;

    for (uint32_t marker_index = cur_marker_index; marker_index < index_extract_.size(); marker_index++) {
        uint32_t snp_index = index_extract_[marker_index];
        if (chr_[snp_index] != cur_chr) {
            break;
        }
        if (pd_[snp_index] <= final_pd) {
            count++;
        } else {
            break;
        }
    }
    return count;
}

int Marker::get_m_index(uint32_t raw_index) {
    const int num_raw_limits = static_cast<int>(raw_limits_.size());
    for (int i = 0; i < num_raw_limits; i++) {
        if (raw_index < raw_limits_[i]) {
            return i;
        }
    }
    LOGGER.e(0, "the SNP index is too large in" + std::to_string(raw_index));
    return 0;
}

void Marker::save_marker(std::string filename) {
    LOGGER.i(0, "Saving SNP information to [" + filename + "]...");
    std::ofstream out(filename.c_str());
    for (auto& i : index_extract_) {
        out << (int)chr_[i] << "\t" << name_[i] << "\t" << gd_[i]
            << "\t" << pd_[i] << "\t" << a1_[i] << "\t"
            << a2_[i] << std::endl;
    }
    LOGGER.i(0, std::to_string(index_extract_.size()) + " SNPs saved.");
}

void Marker::read_pvar(std::string pvar_file) {
    LOGGER.i(0, "Reading PLINK2 PVAR file from [" + pvar_file + "]...");
    std::vector<std::string> head;
    std::map<int, std::vector<std::string>> lists;
    int n_header = 0;
    if (read_txt_list(pvar_file, 5, head, n_header, lists)) {
        int ncol = lists.size();
        int i_chr, i_pos, i_id, i_a1, i_a2;
        if (head.empty()) {
            if (ncol == 6) {
                i_chr = 0;
                i_id = 1;
                i_pos = 3;
                i_a1 = 4;
                i_a2 = 5;
            } else if (ncol == 5) {
                i_chr = 0;
                i_id = 1;
                i_pos = 2;
                i_a1 = 3;
                i_a2 = 4;
            } else {
                LOGGER.e(0, "The .bim file only has " + std::to_string(ncol) + " columns, which is not valid.");
            }
        } else {
            if (head[0] == "#CHROM") {
                i_chr = 0;
                int valid_head_ct = 1;
                bool found;
                i_pos = index_of(head, std::string("POS"), found);
                if (found) valid_head_ct++;

                i_id = index_of(head, std::string("ID"), found);
                if (found) valid_head_ct++;

                i_a2 = index_of(head, std::string("REF"), found);
                if (found) valid_head_ct++;

                i_a1 = index_of(head, std::string("ALT"), found);
                if (found) valid_head_ct++;

                if (valid_head_ct != 5) {
                    LOGGER.e(0, "can't find all the essential columns in the PVAR file.");
                }
            } else {
                LOGGER.e(0, "invalid PVAR file. It should start with #CHROM.");
            }
        }

        uint32_t nrows = lists[0].size();
        uint32_t ori_size = chr_.size();
        uint32_t new_size = ori_size + nrows;
        chr_.resize(new_size);
        name_.resize(new_size);
        pd_.resize(new_size);
        a1_.resize(new_size);
        a2_.resize(new_size);
        a_rev_.resize(new_size, false);
        byte_start_.resize(new_size, 1);
        std::vector<uint8_t> valid_snp(nrows);
        const int num_rows = static_cast<int>(nrows);
        #pragma omp parallel for
        for (int i = 0; i < num_rows; i++) {
            uint32_t cur_row = i + ori_size;
            bool success;
            chr_[cur_row] = map_chr(lists[i_chr][i], success);
            if (success) {
                valid_snp[i] = 1;
            } else {
                valid_snp[i] = 0;
            }
            name_[cur_row] = lists[i_id][i];
            try {
                // gd here if need;
                pd_[cur_row] = std::stoi(lists[i_pos][i]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "line " + std::to_string(n_header + i + 1) + " contains invalid distance value.");
            }
            auto& cur_a1 = lists[i_a1][i];
            std::transform(cur_a1.begin(), cur_a1.end(), cur_a1.begin(), toupper);
            a1_[cur_row] = cur_a1;

            auto& cur_a2 = lists[i_a2][i];
            std::transform(cur_a2.begin(), cur_a2.end(), cur_a2.begin(), toupper);
            a2_[cur_row] = cur_a2;
        }

        index_extract_.reserve(new_size);
        uint32_t n_valid_snp = 0;
        for (int i = 0; i < num_rows; i++) {
            uint32_t cur_row = i + ori_size;
            if (valid_snp[i]) {
                index_extract_.push_back(cur_row);
                n_valid_snp++;
            }
        }
        index_extract_.shrink_to_fit();

        num_marker_ = name_.size();
        num_extract_ = index_extract_.size();

        LOGGER.i(0, std::to_string(num_marker_) + " SNPs to be included from PVAR file(s).");
        if (nrows != n_valid_snp) {
            LOGGER.i(0, std::to_string(num_extract_) + " SNPs to be included on valid chromosomes");
        }

        MarkerParam marker_param;
        marker_param.raw_count_snp_ = nrows;
        marker_param.raw_count_sample_ = 0; // dummy
        marker_param.compress_format_ = 0;
        marker_param.pos_geno_data_start_ = 3; // just dummy, pgen don't start with 3
        marker_params_.push_back(marker_param);
    } else {
        LOGGER.e(0, "invalid PVAR file.");
    }
}

void Marker::read_bim(std::string bim_file) {
    LOGGER.i(0, "Reading PLINK BIM file from [" + bim_file + "]...");
    std::ifstream bim(bim_file.c_str());
    if (!bim) {
        LOGGER.e(0, "cannot open the file [" + bim_file + "] to read");
    }

    int line_number = name_.size();
    int last_length = 0;
    std::string line;
    int start_line_number = name_.size() + 1;
    uint8_t chr_item;
    while (std::getline(bim, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int num_elements = static_cast<int>(line_elements.size());
        if (num_elements < NUM_BIM_COL) {
            LOGGER.e(0, "the bim file [" + bim_file + "], line " + std::to_string(line_number) + " has elements less than " + std::to_string(NUM_BIM_COL));
        }
        if (line_number > start_line_number && num_elements != last_length) {
            LOGGER.w(0, "the bim file [" + bim_file + "], line " + std::to_string(line_number) +
                            " have different elements, take care");
        }
        // replace strings

        try {
            chr_item = chr_maps_.at(line_elements[0]);
        } catch (std::out_of_range&) {
            LOGGER.e(0, "Line " + std::to_string(line_number) + " of [" + bim_file +
                            "] contains illegal chr number, please check");
        }
        chr_.push_back(chr_item);
        name_.push_back(line_elements[1]);
        try {
            gd_.push_back(std::stof(line_elements[2]));
            pd_.push_back(std::stoi(line_elements[3]));
        } catch (std::invalid_argument&) {
            LOGGER.e(0, "Line " + std::to_string(line_number) + " of [" + bim_file +
                            "] contains illegal distance value, please check");
        }
        std::transform(line_elements[4].begin(), line_elements[4].end(), line_elements[4].begin(), toupper);
        std::transform(line_elements[5].begin(), line_elements[5].end(), line_elements[5].begin(), toupper);
        a1_.push_back(line_elements[4]);
        a2_.push_back(line_elements[5]);
        a_rev_.push_back(false);
        // TODO refractor the code.
        byte_start_.push_back(1);
        last_length = line_elements.size();
        if (chr_item >= opts_.start_chr_ && chr_item <= opts_.end_chr_) {
            index_extract_.push_back(line_number - 1);
        }
    }
    num_marker_ = name_.size();
    num_extract_ = index_extract_.size();
    LOGGER.i(0, std::to_string(num_marker_) + " SNPs to be included from BIM file(s).");
    if (num_marker_ != num_extract_) {
        LOGGER.i(0, std::to_string(num_extract_) + " SNPs to be included on valid chromosomes");
    }
    bim.close();
    MarkerParam marker_param;
    marker_param.raw_count_snp_ = num_marker_ - start_line_number + 1;
    marker_param.raw_count_sample_ = 0;
    marker_param.compress_format_ = 0;
    marker_param.pos_geno_data_start_ = 3;
    marker_params_.push_back(marker_param);
}

std::vector<std::pair<std::string, std::vector<uint32_t>>> Marker::read_gene(std::string gfile) {
    std::ifstream genein(gfile.c_str());
    if (!genein) {
        LOGGER.e(0, "cannot open the file [" + gfile + "] to read");
    }

    std::string line;
    std::getline(genein, line);
    std::vector<std::string> header_elements;
    boost::split(header_elements, line, boost::is_any_of("\t "));
    boost::replace_all(header_elements[header_elements.size() - 1], "\r", "");
    int n_elements;
    if (header_elements[0] == "gene" && header_elements[1] == "chr" &&
        header_elements[2] == "start" && header_elements[3] == "end" && header_elements[4] == "strand") {
        n_elements = header_elements.size();
    } else {
        LOGGER.e(0, "invalid gene list file.");
    }

    int line_number = 1;
    uint8_t chr_item;
    uint8_t cur_chr_item = 0;
    bool b_find = false;
    uint32_t chr_start_index = 0;
    uint32_t chr_end_index = 0;
    std::vector<uint32_t> cur_indices;

    std::vector<std::pair<std::string, std::vector<uint32_t>>> gene;
    while (std::getline(genein, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int num_elements = static_cast<int>(line_elements.size());
        if (num_elements != n_elements) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " has elements not equal to " + std::to_string(n_elements));
        }
        // replace strings
        try {
            chr_item = chr_maps_.at(line_elements[1]);
        } catch (std::out_of_range&) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " of [" + gfile +
                            "] contains invalid chr, please check");
        }

        std::string cur_gene_name = line_elements[0];
        int cur_start, cur_end;
        try {
            cur_start = std::stoi(line_elements[2]);
            cur_end = std::stoi(line_elements[3]);
        } catch (std::invalid_argument&) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " of [" + gfile +
                            "] contains invalid position value, please check");
        }

        if (chr_item != cur_chr_item) {
            bool is_set_start = false;
            bool is_set_end = false;
            for (uint32_t marker_index = 0; marker_index < index_extract_.size(); marker_index++) {
                uint32_t snp_index = index_extract_[marker_index];
                if (chr_[snp_index] == chr_item) {
                    if ((!is_set_start)) {
                        chr_start_index = marker_index;
                        is_set_start = true;
                    }
                } else {
                    if (is_set_start) {
                        chr_end_index = marker_index - 1;
                        is_set_end = true;
                        break;
                    }
                }
            }
            if (is_set_start) {
                if (!is_set_end) chr_end_index = index_extract_.size() - 1;
            } else {
                continue;
            }
            cur_chr_item = chr_item;
        }

        std::vector<uint32_t> indicies;
        for (uint32_t i = chr_start_index; i <= chr_end_index; i++) {
            uint32_t snp_index = index_extract_[i];
            int cur_pd = pd_[snp_index];
            if (cur_pd >= cur_start && cur_pd <= cur_end) {
                indicies.push_back(i);
            }
        }
        if (indicies.size() == 0) continue;
        std::pair<std::string, std::vector<uint32_t>> pair_gene = std::make_pair(cur_gene_name + "\t" + std::to_string(cur_start) + "\t" + std::to_string(cur_end), indicies);

        gene.emplace_back(pair_gene);
    }
    return gene;
}

void Marker::get_start_pos_size(uint32_t raw_index, uint64_t& pos, uint64_t& size) {
    pos = byte_start_[raw_index];
    size = byte_size_[raw_index];
}

MarkerParam Marker::get_bgen_marker_param(FILE* h_bgen, std::string& outputs) {
    // check file formats
    uint32_t start_byte = read1_byte<uint32_t>(h_bgen);
    uint32_t start_data_block = start_byte + 4;

    uint32_t len_header = read1_byte<uint32_t>(h_bgen);

    uint32_t n_variants_total = read1_byte<uint32_t>(h_bgen);

    auto n_sample = read1_byte<uint32_t>(h_bgen);
    outputs = outputs + std::to_string(n_sample) + " samples, " + std::to_string(n_variants_total) + " SNPs.\n";

    char magic[5];
    read_bytes<char>(h_bgen, 4, magic);
    if (strncmp(magic, "bgen", 4) != 0) {
        LOGGER.e(0, "bad magic number in the bgen file.");
    }

    int32_t skip_byte = (int32_t)len_header - 20;
    if (skip_byte > 0) {
        fseek(h_bgen, skip_byte, SEEK_CUR);
    } else if (skip_byte < 0) {
        LOGGER.e(0, "unusual header length - might be an invalid bgen file.");
    }

    uint32_t flags = read1_byte<uint32_t>(h_bgen);
    int compress_block = flags & 3; // first 2 bit
    int layout = (flags >> 2) & 15; // 2-5 bit
    int has_sample = (flags >> 31) & 1;

    outputs += "BGEN version ";
    switch (layout) {
    case 1:
        outputs += "1.1, ";
        break;
    case 2:
        outputs += "1.2, ";
        break;
    default:
        outputs += "unkown, ";
    }
    switch (compress_block) {
    case 0:
        outputs += "no compress";
        break;
    case 1:
        outputs += "compressed by zlib";
        break;
    case 2:
        outputs += "compressed by zstd";
        break;
    default:
        outputs += "unknown format";
    }
    outputs += ".";

    if (layout != 2) {
        LOGGER.e(0, "GCTA only supports bgen version 1.2 and 1.3. Use QCTOOLv2 to convert files with < v1.2 to a newer version.");
    }

    if (has_sample) {
        LOGGER.w(0, "GCTA reads sample information from '--sample' input, but ignores the built-in sample data.");
    }

    MarkerParam param;
    param.raw_count_snp_ = n_variants_total;
    param.raw_count_sample_ = n_sample;
    param.compress_format_ = compress_block;
    param.pos_geno_data_start_ = start_data_block;
    return param;
}

#define RCSTR(TEMP) std::string(reinterpret_cast<const char*>(TEMP))

void Marker::read_bgen_index(std::string bgen_file) {
    sqlite3* db;
    int rc;
    std::string index_fname = bgen_file + ".bgi";
    std::string query_file = "file:" + index_fname + "?nolock=1";
    LOGGER.i(0, "Loading bgen index from [" + index_fname + "]...");
    rc = sqlite3_open_v2(query_file.c_str(), &db, SQLITE_OPEN_READONLY | SQLITE_OPEN_URI, nullptr);

    std::string prompt_index = "'bgenix -g test.bgen -index'";
    if (rc) {
        LOGGER.e(0, "can't open the index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nIndex the bgen file by " + prompt_index + ".");
    }

    sqlite3_stmt* stmt;

    // check the bgen file
    const char* sql_meta = "SELECT * FROM Metadata";
    rc = sqlite3_prepare_v2(db, sql_meta, -1, &stmt, nullptr);
    if (rc != SQLITE_OK) {
        LOGGER.e(0, "bad index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nTry to regenerate the index by " + prompt_index + ".");
    }
    std::string filename;
    uint64_t file_size;
    const char* first1000bytes;

    rc = sqlite3_step(stmt);
    if (rc == SQLITE_ROW) {
        filename = RCSTR(sqlite3_column_text(stmt, 0));
        file_size = sqlite3_column_int64(stmt, 1);
        first1000bytes = reinterpret_cast<const char*>(sqlite3_column_blob(stmt, 3));
    }

    // check 1000 bytes and file size;
    std::size_t num_first_nbytes = file_size < 1000 ? file_size : 1000;

    FILE* h_bgen = fopen(bgen_file.c_str(), "rb");
    if (h_bgen == nullptr) {
        LOGGER.e(0, "can't read the bgen file [" + bgen_file + "], " + std::string(strerror(errno)));
    }

    auto* geno_first1000bytes = new char[num_first_nbytes];
    if (num_first_nbytes != fread(geno_first1000bytes, sizeof(char), num_first_nbytes, h_bgen)) {
        LOGGER.e(0, "can't read the bgen file [" + bgen_file + "], " + std::string(strerror(errno)));
    }

    if (strncmp(first1000bytes, geno_first1000bytes, num_first_nbytes) != 0) {
        LOGGER.e(0, "bad index file, the first 1000 bytes aren't consistent."
                    "\nTry to regenerate the index by " +
                        prompt_index + ".");
    }
    delete[] geno_first1000bytes;

    fseek(h_bgen, 0L, SEEK_END);
    const uint64_t file_position = static_cast<uint64_t>(ftell(h_bgen));
    if (file_size != file_position) {
        LOGGER.e(0, "bad index file, the file size isn't consistent."
                    "\nTry to regenerate the index by " +
                        prompt_index + ".");
    }
    rewind(h_bgen);
    rc = sqlite3_finalize(stmt);

    // check variants;
    const char* sql_allvar = "SELECT count(*) FROM Variant";
    const char* sql_var1 = "SELECT * FROM Variant";
    rc = sqlite3_prepare_v2(db, sql_allvar, -1, &stmt, nullptr);
    if (rc != SQLITE_OK) {
        LOGGER.e(0, "bad index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nTry to regenerate the index by " + prompt_index + ".");
    }
    rc = sqlite3_step(stmt);

    int n_variants_total_index;
    if (rc == SQLITE_ROW) {
        n_variants_total_index = sqlite3_column_int(stmt, 0);
    }
    rc = sqlite3_finalize(stmt);

    std::string outputs;
    MarkerParam marker_param = get_bgen_marker_param(h_bgen, outputs);
    LOGGER << outputs << std::endl;
    const int num_indexed_variants = static_cast<int>(marker_param.raw_count_snp_);
    if (num_indexed_variants != n_variants_total_index) {
        LOGGER.e(0, "bad index file, the indexed SNPs are different from those in the bgen file."
                    "\nTry to regenerate the index by " +
                        prompt_index + ".");
    }
    marker_params_.push_back(marker_param);

    // load the index from bgi
    const char* sql_count = "SELECT count(*) FROM Variant WHERE number_of_alleles=2";
    const char* sql = "SELECT chromosome,position,rsid,allele1,allele2,file_start_position,size_in_bytes FROM Variant WHERE number_of_alleles=2";

    // count the alleles
    rc = sqlite3_prepare_v2(db, sql_count, -1, &stmt, nullptr);
    if (rc != SQLITE_OK) {
        LOGGER.e(0, "bad index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nTry to regenerate the index by " + prompt_index + ".");
    }
    int n_variants = 0;
    while ((rc = sqlite3_step(stmt)) == SQLITE_ROW) {
        n_variants = sqlite3_column_int(stmt, 0);
    }
    if (rc != SQLITE_DONE) {
        LOGGER.e(0, "bad index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nTry to regenerate the index by " + prompt_index + ".");
    }
    rc = sqlite3_finalize(stmt);
    if (n_variants == 0) {
        LOGGER.w(0, "No biallelic variants.");
        // Leave an exact marker count so the constructor reports "no SNP remained"
        // instead of running the genotype loop over an empty marker index.
        num_marker_ = chr_.size();
        sqlite3_close(db);
        fclose(h_bgen);
        return;
    }
    int cur_total_num_variants = chr_.size() + n_variants;
    chr_.reserve(cur_total_num_variants);
    name_.reserve(cur_total_num_variants);
    gd_.reserve(cur_total_num_variants);
    pd_.reserve(cur_total_num_variants);
    a1_.reserve(cur_total_num_variants);
    a2_.reserve(cur_total_num_variants);
    a_rev_.reserve(cur_total_num_variants);
    byte_start_.reserve(cur_total_num_variants);
    byte_size_.reserve(cur_total_num_variants);
    LOGGER.i(0, std::to_string(n_variants) + " SNPs to be included from bgen index file.");

    // retrieve each variants
    rc = sqlite3_prepare_v2(db, sql, -1, &stmt, nullptr);
    if (rc != SQLITE_OK) {
        LOGGER.e(0, "bad index file: " + std::string(sqlite3_errmsg(db)) +
                        "\nTry to regenerate the index by " + prompt_index + ".");
    }

    int count_chr_error = 0;
    while ((rc = sqlite3_step(stmt)) == SQLITE_ROW) {
        std::string snp_chr = RCSTR(sqlite3_column_text(stmt, 0));
        uint8_t chr_item = 0;
        bool keep_snp = true;
        try {
            chr_item = std::stoi(snp_chr);
        } catch (std::invalid_argument&) {
            try {
                chr_item = chr_maps_.at(snp_chr);
            } catch (std::out_of_range&) {
                count_chr_error++;
                keep_snp = false;
            }
        }

        if (chr_item < opts_.start_chr_ || chr_item > opts_.end_chr_) {
            count_chr_error++;
            keep_snp = false;
        }
        if (keep_snp) {
            chr_.push_back(chr_item);
            name_.push_back(RCSTR(sqlite3_column_text(stmt, 2)));
            gd_.push_back(0);
            pd_.push_back(sqlite3_column_int(stmt, 1));
            std::string snp_a1 = RCSTR(sqlite3_column_text(stmt, 3));
            std::string snp_a2 = RCSTR(sqlite3_column_text(stmt, 4));
            std::transform(snp_a1.begin(), snp_a1.end(), snp_a1.begin(), toupper);
            std::transform(snp_a2.begin(), snp_a2.end(), snp_a2.begin(), toupper);
            a1_.push_back(snp_a1);
            a2_.push_back(snp_a2);

            a_rev_.push_back(false);
            byte_start_.push_back(sqlite3_column_int64(stmt, 5));
            uint64_t cur_size = sqlite3_column_int64(stmt, 6);
            byte_size_.push_back(cur_size);
            if (max_geno1_byte_size_ < cur_size) {
                max_geno1_byte_size_ = cur_size;
            }
        }
    }

    if (rc != SQLITE_DONE) {
        LOGGER.e(0, std::string(sqlite3_errmsg(db)) + "\nbad index file. You may regenerate it by " + prompt_index + ".");
    }

    sqlite3_finalize(stmt);
    sqlite3_close(db);
    num_marker_ = cur_total_num_variants - count_chr_error;
    int num_var_added = n_variants - count_chr_error;

    // check the first and last SNPs
    if (num_var_added > 0) {
        int index1 = chr_.size() - num_var_added;
        int index2 = index1 + num_var_added - 1;
        uint64_t pos1 = byte_start_[index1];
        uint64_t pos2 = byte_start_[index2];
        MarkerInfo m1 = extract_bgen_marker_info(h_bgen, pos1);
        MarkerInfo m2 = extract_bgen_marker_info(h_bgen, pos2);
        std::vector<std::string> allele1 = {a1_[index1], a2_[index1]};
        std::vector<std::string> allele2 = {a1_[index2], a2_[index2]};
        bool success;
        if (map_chr(m1.chr_, success) != chr_[index1] || m1.name_ != name_[index1] || m1.pd_ != pd_[index1] || m1.alleles_ != allele1) {
            LOGGER.e(0, "the first variant in the bgen file is not consistent with that in the index file."
                        "\nTry to regenerate the index by " +
                            prompt_index + ".");
        }

        if (map_chr(m2.chr_, success) != chr_[index2] || m2.name_ != name_[index2] || m2.pd_ != pd_[index2] || m2.alleles_ != allele2) {
            LOGGER.e(0, "the variants in bgen file aren't consistent with those in the index file."
                        "\nTry to regenerate the index by " +
                            prompt_index + ".");
        }
    }

    fclose(h_bgen);

    if (count_chr_error > 0) {
        LOGGER << count_chr_error << " SNPs excluded due to filtering of chromosomes. " << std::endl;
    }

    LOGGER << "Total SNPs included: " << num_var_added << "/" << num_marker_ << "." << std::endl;
}

uint64_t Marker::get_max_geno_marker_uptr_size() const {
    int suptr = sizeof(uintptr_t);
    return (max_geno1_byte_size_ + suptr - 1) / suptr;
}

MarkerInfo Marker::extract_bgen_marker_info(FILE* h_bgen, uint64_t& pos) {
    fseek(h_bgen, pos, SEEK_SET);
    auto lid = read1_byte<uint16_t>(h_bgen);
    fseek(h_bgen, lid, SEEK_CUR);

    auto len_rs = read1_byte<uint16_t>(h_bgen);
    std::unique_ptr<char[]> rsid(new char[len_rs + 1]());
    read_bytes(h_bgen, len_rs, rsid.get());

    auto len_chr = read1_byte<uint16_t>(h_bgen);
    std::unique_ptr<char[]> snp_chr(new char[len_chr + 1]());

    read_bytes(h_bgen, len_chr, snp_chr.get());

    std::string chr(snp_chr.get());

    auto snp_pos = read1_byte<uint32_t>(h_bgen);

    auto n_alleles = read1_byte<uint16_t>(h_bgen);
    std::vector<std::string> alleles;
    for (int i = 0; i < n_alleles; i++) {
        auto len_a1 = read1_byte<uint32_t>(h_bgen);
        std::unique_ptr<char[]> snp_a1(new char[len_a1 + 1]());
        read_bytes(h_bgen, len_a1, snp_a1.get());
        std::transform(snp_a1.get(), snp_a1.get() + len_a1, snp_a1.get(), toupper);
        alleles.emplace_back(snp_a1.get());
    }

    uint64_t snp_start = ftell(h_bgen);

    MarkerInfo marker_info;
    marker_info.chr_ = chr;
    marker_info.name_ = std::string(rsid.get());
    marker_info.pd_ = snp_pos;
    marker_info.alleles_ = alleles;
    marker_info.a_rev_ = false;

    pos = snp_start; // set the position easy for seek

    return marker_info;
}

MarkerParam Marker::get_marker_params(int part_num) {
    const int num_marker_params = static_cast<int>(marker_params_.size());
    if (part_num < num_marker_params) {
        return marker_params_[part_num];
    } else {
        LOGGER.e(0, "the marker parameters are out of range.");
        return marker_params_[0]; // dummy return
    }
}

uint8_t Marker::map_chr(std::string chr_str, bool& success) {
    uint8_t chr_item = 0;
    bool keep_snp = true;
    try {
        chr_item = std::stoi(chr_str);
    } catch (std::invalid_argument&) {
        try {
            chr_item = chr_maps_.at(chr_str);
        } catch (std::out_of_range&) {
            keep_snp = false;
        }
    }

    if (chr_item < opts_.start_chr_ || chr_item > opts_.end_chr_) {
        keep_snp = false;
    }
    success = keep_snp;
    return chr_item;
}

uint32_t Marker::count_raw(int part) {
    if (part == -1) {
        return num_marker_;
    } else {
        return raw_limits_[part];
    }
}

uint32_t Marker::count_extract() {
    return index_extract_.size();
}

std::vector<uint32_t>& Marker::get_extract_index() { // raw index
    return this->index_extract_;
}

std::vector<uint32_t> Marker::get_extract_index_autosome() { // returns the index in keep list not raw
    uint8_t last_auto_chr = opts_.last_chr_autosome_ + 1;
    uint8_t xy_chr = opts_.last_chr_autosome_ + 3;
    std::vector<uint32_t> auto_index;
    const int num_extracted = static_cast<int>(index_extract_.size());
    for (int i = 0; i < num_extracted; i++) {
        uint32_t cur_index = index_extract_[i];
        if (chr_[cur_index] < last_auto_chr || chr_[cur_index] == xy_chr) {
            auto_index.push_back(i);
        }
    }
    return auto_index;
}

std::vector<uint32_t> Marker::get_extract_index_x() {
    uint8_t chrx = opts_.last_chr_autosome_ + 1;
    std::vector<uint32_t> auto_index;
    const int num_extracted = static_cast<int>(index_extract_.size());
    for (int i = 0; i < num_extracted; i++) {
        uint32_t cur_index = index_extract_[i];
        if (chr_[cur_index] == chrx) {
            auto_index.push_back(i);
        }
    }
    return auto_index;
}

void Marker::extract_marker(std::vector<std::string> markers, bool is_extract) {
    std::vector<uint32_t> ori_index, marker_index;
    size_t num_ori_marker = markers.size();
    sort_unique(markers);
    int num_dup = num_ori_marker - markers.size();
    if (num_dup != 0) LOGGER.w(0, std::to_string(num_dup) + " duplicated SNPs were ignored in the list.");

    common_indices_sorted_first(name_, markers, ori_index, marker_index);
    std::vector<uint32_t> remain_index;
    if (is_extract) {
        std::set_intersection(index_extract_.begin(), index_extract_.end(),
                              ori_index.begin(), ori_index.end(),
                              std::back_inserter(remain_index));
    } else {
        std::set_difference(index_extract_.begin(), index_extract_.end(),
                            ori_index.begin(), ori_index.end(),
                            std::back_inserter(remain_index));
    }

    index_extract_ = remain_index;
    num_extract_ = index_extract_.size();

    if (num_extract_ == 0) {
        LOGGER.e(0, "no SNP remains.");
    }

    LOGGER.i(0, std::string("After ") + (is_extract ? "extracting" : "excluding") + " SNP, " + std::to_string(num_extract_) + " SNPs remain.");
}

void Marker::reset_exclude() {
    std::vector<uint32_t> whole_index(num_marker_);
    std::iota(whole_index.begin(), whole_index.end(), 0);

    index_exclude_.resize(whole_index.size() - index_extract_.size());
    std::set_difference(whole_index.begin(), whole_index.end(), index_extract_.begin(),
                        index_extract_.end(), index_exclude_.begin());
    num_exclude_ = index_exclude_.size();
}

// didn't check whether in extracted list or not;
void Marker::keep_raw_index(const std::vector<uint32_t>& keep_index) {
    index_extract_.resize(keep_index.size());
    index_extract_ = keep_index;

    num_extract_ = index_extract_.size();
    if (num_extract_ == 0) {
        LOGGER.e(0, "no SNP remains.");
    }
    reset_exclude();
}

void Marker::keep_extracted_index(const std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> raw_index;
    raw_index.reserve(keep_index.size());
    for (auto index : keep_index) {
        raw_index.push_back(index_extract_[index]);
    }
    std::sort(raw_index.begin(), raw_index.end());
    keep_raw_index(raw_index);
}

std::string Marker::get_marker(int rawindex, bool bflip) { // raw index
    std::string return_string = std::to_string(chr_[rawindex]) + "\t" + name_[rawindex] + "\t" +
                                std::to_string(pd_[rawindex]) + "\t";
    if (a_rev_[rawindex] ^ bflip) {
        return return_string + a2_[rawindex] + "\t" + a1_[rawindex];
    } else {
        return return_string + a1_[rawindex] + "\t" + a2_[rawindex];
    }
}

std::string Marker::get_marker_str_extract(int extractindex, bool bflip) { // extract index
    return get_marker(get_raw_index(extractindex), bflip);
}

uint32_t Marker::get_raw_index(uint32_t extracted_index) {
    return index_extract_[extracted_index];
}

bool Marker::is_effec_rev(uint32_t extracted_index) {
    return a_rev_[index_extract_[extracted_index]];
}

bool Marker::is_effec_rev_raw(uint32_t raw_index) {
    return a_rev_[raw_index];
}

// TODO support multiple column SNP list, currently only take the first SNP list
//  If multiple column provided, it will miss the correct SNP name.
std::vector<std::string> Marker::read_snplist(std::string snplist_file) {
    std::ifstream if_snplist(snplist_file.c_str());
    std::vector<std::string> snplist;

    std::string line;
    int line_number = 0;
    std::size_t last_length = 0;
    while (std::getline(if_snplist, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        if (line_elements.empty()) {
            LOGGER.e(0, "the SNP list file [" + snplist_file + "], line " + std::to_string(line_number) +
                            " has elements less than 1");
        }

        if (line_number > 1 && line_elements.size() != last_length) {
            LOGGER.w(0, "the SNP list file [" + snplist_file + "], line " + std::to_string(line_number) +
                            " has different elements");
        }
        snplist.push_back(line_elements[0]);
        last_length = line_elements.size();
    }
    if_snplist.close();
    return snplist;
}

void Marker::add_one_file_option(std::string key_store, std::string append_string, std::string key_name,
                                 std::map<std::string, std::vector<std::string>> options_in) {
    if (options_in.find(key_name) != options_in.end()) {
        if (options_in[key_name].size() == 1) {
            options_[key_store] = options_in[key_name][0] + append_string;
        } else if (options_in[key_name].size() > 1) {
            options_[key_store] = options_in[key_name][0] + append_string;
            LOGGER.w(0, "Marker: multiple " + key_name + ", using the first one only");
        } else {
            LOGGER.e(0, "no " + key_name + " parameter found");
        }
        std::ifstream file(options_[key_store].c_str());
        if (!file.good()) {
            LOGGER.e(0, key_name + " " + options_[key_store] + " not found");
        }
        file.close();
    }
}

int Marker::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    add_one_file_option("marker_file", ".bim", "--bfile", options_in);
    add_one_file_option("marker_file", "", "--bim", options_in);
    add_one_file_option("extract_file", "", "--extract", options_in);
    add_one_file_option("exclude_file", "", "--exclude", options_in);
    add_one_file_option("update_ref_allele_file", "", "--update-ref-allele", options_in);
    add_one_file_option("bgen_file", "", "--bgen", options_in);

    add_one_file_option("pvar_file", ".pvar", "--pfile", options_in);
    add_one_file_option("marker_file", ".bim", "--bpfile", options_in);

    add_m_file_lists_option("mbgen_file", ".bgen", "--mbgen", options_in, options_);
    add_m_file_lists_option("m_pvar", ".pvar", "--mpfile", options_in, options_);
    add_m_file_lists_option("m_file", ".bim", "--mbpfile", options_in, options_);
    add_m_file_lists_option("m_file", ".bim", "--mbfile", options_in, options_);

    if (options_in.find("--autosome-num") != options_in.end()) {
        if (options_in["--autosome-num"].size() == 1) {
            try {
                options_i_["last_chr_autosome"] = std::stoi(options_in["--autosome-num"][0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "invalid autosome number: " + options_in["--autosome-num"][0]);
            }
        } else {
            LOGGER.e(0, "multiple values in --autosome-num are not supported currently");
        }
    }
    if (options_i_.find("last_chr_autosome") == options_i_.end()) {
        options_i_["last_chr_autosome"] = 22;
    }
    // include the x y xy MT
    options_i_["last_chr"] = options_i_["last_chr_autosome"] + 4;
    if (options_i_.find("start_chr") == options_i_.end()) {
        options_i_["start_chr"] = 0;
        options_i_["end_chr"] = options_i_["last_chr"];
    }

    bool filter_chr_flag = false;

    static bool specified_chr_flag = false;

    if (options_in.find("--autosome") != options_in.end()) {
        if (specified_chr_flag) {
            if (options_i_["start_chr"] < 1 || options_i_["end_chr"] > options_i_["last_chr_autosome"]) {
                LOGGER.e(0, "the chromosome number specified for --chr is not within the range for the autosomes (i.e., 1 to 22)");
            }
        } else {
            options_i_["start_chr"] = 1;
            options_i_["end_chr"] = options_i_["last_chr_autosome"];
            filter_chr_flag = true;
        }
    }

    if (options_in.find("--autosome-x-y") != options_in.end()) {
        if (filter_chr_flag) {
            LOGGER.w(0, "One of the chromosome filtering criteria has been applied, which has been overridden by --autosome-x-y");
        }
        if (specified_chr_flag) {
            if (options_i_["start_chr"] < 1 || options_i_["end_chr"] > options_i_["last_chr_autosome"] + 2) {
                LOGGER.e(0, "The chromosome number specified for --chr is not within the range for the autosomes (i.e., 1 to 22)");
            }
        } else {
            options_i_["start_chr"] = 1;
            options_i_["end_chr"] = options_i_["last_chr_autosome"] + 2;
            filter_chr_flag = true;
        }
    }

    if (options_in.find("--chr") != options_in.end()) {
        specified_chr_flag = true;
        if (filter_chr_flag) {
            LOGGER.w(0, "One of the CHR filtering criteria has been applied, which has been overridden by --chr");
        }
        if (options_in["--chr"].size() == 1) {
            try {
                options_i_["start_chr"] = std::stoi(options_in["--chr"][0]);
                options_i_["end_chr"] = options_i_["start_chr"];
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numeric value specified for --chr");
            }

        } else if (options_in["--chr"].size() == 2) {
            try {
                options_i_["start_chr"] = std::stoi(options_in["--chr"][0]);
                options_i_["end_chr"] = std::stoi(options_in["--chr"][1]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numeric value specified for --chr");
            }
        } else {
            LOGGER.e(0, "multiple --chr flags are not supported currently");
        }

        if (options_i_["start_chr"] < 0 || options_i_["end_chr"] > options_i_["last_chr"]) {
            LOGGER.e(0, "the value specified for --chr is out of the accepted range.");
        }
        filter_chr_flag = true;
    }

    if (options_in.find("--chrx") != options_in.end()) {
        specified_chr_flag = true;
        if (filter_chr_flag) {
            LOGGER.w(0, "One of the CHR filtering criteria has been applied, which has been overridden by --chrx");
        }
        options_i_["start_chr"] = options_i_["last_chr_autosome"] + 1;
        options_i_["end_chr"] = options_i_["start_chr"];
        filter_chr_flag = true;
    }

    return 0;
}

void Marker::process_main() {
    LOGGER.e(0, "marker has no main process this time.");
}

void Marker::configure_input(const InputOptions& options) {
    // Clear the loader state first so repeated in-process runs cannot inherit
    // input files or modifiers from a previous one.
    options_.clear();
    options_i_.clear();

    if (!options.bfile_.empty()) {
        options_["marker_file"] = options.bfile_ + ".bim";
    }
    if (!options.mbfile_.empty()) {
        // The loader stores the multi-fileset list as one tab-joined string;
        // reuse the shared list reader for identical parsing and dedup.
        std::map<std::string, std::vector<std::string>> mbfile_option;
        mbfile_option["--mbfile"] = {options.mbfile_};
        add_m_file_lists_option("m_file", ".bim", "--mbfile", mbfile_option, options_);
    }
    if (!options.extract_file_.empty()) {
        options_["extract_file"] = options.extract_file_;
    }
    if (!options.exclude_file_.empty()) {
        options_["exclude_file"] = options.exclude_file_;
    }
    if (!options.update_ref_allele_file_.empty()) {
        options_["update_ref_allele_file"] = options.update_ref_allele_file_;
    }

    options_i_["last_chr_autosome"] = options.autosome_num_;
    // include the x y xy MT
    options_i_["last_chr"] = options.autosome_num_ + 4;

    if (options.chromosome_ != 0) {
        if (options.chromosome_ < 0 || options.chromosome_ > options_i_["last_chr"]) {
            LOGGER.e(0, "the value specified for --chr is out of the accepted range.");
        }
        if (options.autosome_ && (options.chromosome_ < 1 || options.chromosome_ > options.autosome_num_)) {
            LOGGER.e(0, "the chromosome number specified for --chr is not within the range for the autosomes (i.e., 1 to 22)");
        }
        options_i_["start_chr"] = options.chromosome_;
        options_i_["end_chr"] = options.chromosome_;
    } else if (options.autosome_) {
        options_i_["start_chr"] = 1;
        options_i_["end_chr"] = options.autosome_num_;
    } else {
        options_i_["start_chr"] = 0;
        options_i_["end_chr"] = options_i_["last_chr"];
    }
}
