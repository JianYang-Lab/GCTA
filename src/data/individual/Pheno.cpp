/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: holds phenotype information in plink format

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "data/individual/Pheno.h"

#include "cli/OptionFile.h"

#include "infra/Logger.h"
#include "infra/vector_utils.h"

#include <boost/algorithm/string.hpp>
#include <boost/crc.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int NUM_FAM_COL = 6;

std::map<std::string, std::string> Pheno::options_;

const uintptr_t k1_lu = (uintptr_t)1;

// Legacy adapter: convert the static registration state written by
// register_option into typed Options, then run the ordinary constructor.
Pheno::Options Pheno::legacy_options() {
    Options opts;
    if (options_.find("pheno_file") != options_.end()) {
        opts.fam_file_ = options_["pheno_file"];
    }
    if (options_.find("sample_file") != options_.end()) {
        opts.sample_file_ = options_["sample_file"];
    }
    if (options_.find("psam_file") != options_.end()) {
        opts.psam_file_ = options_["psam_file"];
    }
    if (options_.find("mpsam_file") != options_.end()) {
        opts.multi_psam_file_ = options_["mpsam_file"];
    }
    if (options_.find("mpheno_file") != options_.end()) {
        opts.multi_fam_file_ = options_["mpheno_file"];
    }
    if (options_.find("keep_file") != options_.end()) {
        opts.keep_file_ = options_["keep_file"];
    }
    if (options_.find("remove_file") != options_.end()) {
        opts.remove_file_ = options_["remove_file"];
    }
    if (options_.find("qpheno_file") != options_.end()) {
        opts.external_pheno_file_ = options_["qpheno_file"];
    }
    if (options_.find("sex_file") != options_.end()) {
        opts.sex_file_ = options_["sex_file"];
    }
    if (options_.find("filter_sex") != options_.end()) {
        opts.filter_sex_ = true;
    }
    // The raw --mpheno text is carried as-is and parsed at the original point
    // in the constructor, keeping the legacy diagnostic order; direct typed
    // calls leave it empty and use trait_column_ only.
    if (options_.find("mpheno") != options_.end()) {
        opts.legacy_trait_column_text_ = options_["mpheno"];
    }
    return opts;
}

Pheno::Pheno() : Pheno(legacy_options()) {
}

Pheno::Pheno(const Options& options) {
    bool has_pheno = false;
    if (!options.fam_file_.empty()) {
        this->read_fam(options.fam_file_);
        has_pheno = true;
    }

    if (!options.sample_file_.empty()) {
        has_pheno = true;
        this->read_sample(options.sample_file_);
    }

    if (!options.psam_file_.empty()) {
        has_pheno = true;
        read_psam(options.psam_file_);
    }

    if (!options.multi_psam_file_.empty()) {
        has_pheno = true;
        read_check_mp_sample(options.multi_psam_file_);
    }

    if (!options.multi_fam_file_.empty()) {
        has_pheno = true;
        read_check_mp_sample(options.multi_fam_file_);
    }

    if (!has_pheno) {
        LOGGER.e(0, "no phenotype file found.");
    }

    if (!options.keep_file_.empty()) {
        std::vector<std::string> keep_subjects = read_sublist(options.keep_file_);
        LOGGER << "Get " << keep_subjects.size() << " samples from list [" << options.keep_file_ << "]." << std::endl;
        set_keep(keep_subjects, mark_, index_keep_, true);
    }

    if (!options.remove_file_.empty()) {
        std::vector<std::string> remove_subjects = read_sublist(options.remove_file_);
        LOGGER << "Get " << remove_subjects.size() << " samples from list [" << options.remove_file_ << "]." << std::endl;
        set_keep(remove_subjects, mark_, index_keep_, false);
    }

    if (!options.external_pheno_file_.empty()) {
        std::vector<std::vector<double>> phenos;
        LOGGER.i(0, "Reading phenotype data from [" + options.external_pheno_file_ + "]...");
        std::vector<std::string> pheno_subjects = read_sublist(options.external_pheno_file_, &phenos);
        if (has_duplicate(pheno_subjects)) {
            LOGGER.e(0, " duplicated IDs found in the phenotype data.");
        }

        int cur_pheno = options.trait_column_;
        if (!options.legacy_trait_column_text_.empty()) {
            try {
                cur_pheno = std::stoi(options.legacy_trait_column_text_);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numberic value specified for –mpheno.");
            }
        }

        const int num_phenos = static_cast<int>(phenos.size());
        if (cur_pheno <= 0 || cur_pheno > num_phenos) {
            LOGGER.e(0, "the value specified for --mpheno can't be less than 0 or larger than the total number of columns in .pheno file.");
        }

        cur_pheno -= 1;

        update_pheno(pheno_subjects, phenos[cur_pheno]);
        LOGGER.i(0, std::to_string(index_keep_.size()) + " overlapping individuals with non-missing data to be included from the phenotype file.");
    }

    if (!options.sex_file_.empty()) {
        std::vector<std::vector<double>> phenos;
        LOGGER.i(0, "Reading gender information from [" + options.sex_file_ + "]...");
        std::vector<std::string> subjects = read_sublist(options.sex_file_, &phenos);
        if (has_duplicate(subjects)) {
            LOGGER.e(0, "duplicated IDs in the gender information.");
        }
        std::vector<double> sex_info = phenos[0];
        update_sex(subjects, sex_info);
        LOGGER.i(0, std::to_string(index_keep_.size()) + " individuals with valid sex information to be included from the phenotype file.");
    }

    if (options.filter_sex_) {
        filter_sex();
    }

    reinit();
    LOGGER << index_keep_.size() << " individuals to be included. " << index_keep_male_.size() << " males, " << index_keep_sex_.size() - index_keep_male_.size() << " females, " << index_keep_.size() - index_keep_sex_.size() << " unknown." << std::endl;
}

void Pheno::filter_keep_index(std::vector<uint32_t>& k_index) {
    if (k_index.size() == index_keep_.size()) {
        return;
    }
    std::vector<uint32_t> index_keep2(k_index.size(), 0);
    std::transform(k_index.begin(), k_index.end(), index_keep2.begin(),
                   [this](size_t pos) { return this->index_keep_[pos]; });
    index_keep_ = index_keep2;

    reinit();
}

void Pheno::filter_sex() {
    std::vector<uint32_t> new_index;
    std::vector<uint32_t> male_index;
    new_index.reserve(index_keep_.size());
    uint32_t valid_index = 0;
    for (uint32_t index : index_keep_) {
        int8_t sex_item = sex_[index];
        switch (sex_item) {
        case 1:
            male_index.push_back(valid_index);
            new_index.push_back(index);
            valid_index++;
            break;
        case 2:
            new_index.push_back(index);
            valid_index++;
            break;
        }
    }

    new_index.shrink_to_fit();
    index_keep_ = new_index;
    index_keep_male_ = male_index;
    LOGGER.i(0, std::to_string(new_index.size()) + " individuals have gender information.");
}

void Pheno::reinit() {
    reinit_rm(index_keep_, index_rm_, num_ind_);
    num_keep_ = index_keep_.size();
    num_rm_ = index_rm_.size();
    if (num_keep_ == 0) {
        LOGGER.e(0, "0 individual remains for further analysis.");
    }
    index_keep_male_.clear();
    index_keep_sex_.clear();
    index_keep_male_extract_.clear();

    uint32_t cur_sex_index = 0;
    for (int i = 0; i < num_keep_; i++) {
        uint32_t cur_index = index_keep_[i];
        int8_t cur_sex = sex_[cur_index];
        if (cur_sex == 1) {
            index_keep_male_.push_back(cur_index);
            index_keep_male_extract_.push_back(i);
            index_keep_sex_.push_back(cur_index);
            cur_sex_index++;
        } else if (cur_sex == 2) {
            index_keep_sex_.push_back(cur_index);
            cur_sex_index++;
        }
    }
}

// TODO filter the non-number strings other than nan
std::vector<std::string> Pheno::read_sublist(std::string sublist_file, std::vector<std::vector<double>>* phenos, std::vector<int>* keep_row_p) {
    std::vector<std::string> subject_list;
    std::ifstream sublist(sublist_file.c_str());
    if (!sublist.good()) {
        LOGGER.e(0, "can't read [" + sublist_file + "]");
    }
    std::vector<int> keep_row;
    std::string err_file = "the file [" + sublist_file + "]";

    const double d_nan = strtod("nan", nullptr);

    std::string line;
    int last_length = 0;
    int large_elements = 0;
    int min_col = 2;

    if (std::getline(sublist, line)) {
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        int num_elements = line_elements.size();
        last_length = num_elements;
        if (phenos) {
            if (num_elements < 3) {
                LOGGER.e(0, err_file + " has less than 3 columns, where the first 2 columns should be FID, IID");
            }

            if (keep_row_p) {
                keep_row = *keep_row_p;
                phenos->resize(keep_row.size());
            } else {
                phenos->resize(num_elements - 2);
                keep_row.resize(phenos->size());
                std::iota(keep_row.begin(), keep_row.end(), 0);
            }
            large_elements = keep_row[keep_row.size() - 1] + 1 + 2;
            if (large_elements > num_elements) {
                LOGGER.e(0, err_file + " does not have enough columns to read");
            }
        } else {
            if (num_elements < 2) {
                LOGGER.e(0, err_file + " has less than 2 columns.");
            }
        }
    } else {
        LOGGER.e(0, err_file + " is empty.");
    }
    sublist.seekg(0);

    int line_number = 0;
    while (std::getline(sublist, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        int num_elements = line_elements.size();
        boost::replace_all(line_elements[num_elements - 1], "\r", "");

        if (num_elements != last_length) {
            std::string errmsg = err_file + ", line " + std::to_string(line_number) +
                                 " has different number of columns.";
            LOGGER.w(0, errmsg);
        }

        subject_list.push_back(line_elements[0] + "\t" + line_elements[1]);
        if (phenos) {
            if (large_elements > num_elements) {
                LOGGER.e(0, err_file + ", line " + std::to_string(line_number) +
                                " has not enough elements");
            }
            const int num_keep_rows = static_cast<int>(keep_row.size());
            for (int index = 0; index != num_keep_rows; index++) {
                const char* field_text = line_elements[index + 2].c_str();
                double field_value;
                // special case -9
                if (strcmp(field_text, "-9") == 0) {
                    field_value = d_nan;
                } else {
                    char* p_end;
                    // this hold for all other strings, include "."
                    field_value = strtod(field_text, &p_end);
                    const std::size_t parsed_length = static_cast<std::size_t>(p_end - field_text);
                    if (strlen(field_text) != parsed_length) {
                        field_value = d_nan;
                    }
                }
                (*phenos)[index].push_back(field_value);
            }
        }

        last_length = num_elements;
    }
    sublist.close();
    return subject_list;
}

void Pheno::read_check_mp_sample(std::string sample_files) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, sample_files, boost::is_any_of("\t "));
    if (mfiles.size() > 0) {
        read_psam(mfiles[0]);
    }
    if (mfiles.size() > 1) {
        LOGGER << "Checking other sample files..." << std::endl;
        std::vector<std::string> head1;
        std::map<int, std::vector<std::string>> lists1;
        int n_header1 = 0;
        read_txt_list(mfiles[0], 2, head1, n_header1, lists1);
        int ncol1 = lists1.size();
        int n_files = mfiles.size();
        std::vector<uint8_t> file_valids(n_files, 0);
        #pragma omp parallel for
        for (int i = 1; i < n_files; i++) {
            std::vector<std::string> head;
            std::map<int, std::vector<std::string>> lists;
            int n_header = 0;
            if (read_txt_list(mfiles[i], 2, head, n_header, lists)) {
                const int num_lists = static_cast<int>(lists.size());
                if (head == head1 && ncol1 == num_lists) {
                    for (int j = 0; j < ncol1; j++) {
                        if (lists[j] != lists1[j]) {
                            file_valids[i] = false;
                            break;
                        }
                    }
                    file_valids[i] = 1;
                }
            }
        }
        bool errr = false;
        for (int i = 1; i < n_files; i++) {
            if (file_valids[i] == 0) {
                errr = true;
                LOGGER.w(0, "Sample file [" + mfiles[i] + "] is different from the first file.");
            }
        }
        if (errr) {
            LOGGER.e(0, "GCTA requires all files with same sample information.");
        } else {
            LOGGER.i(1, "All the files checked are OK.");
        }
    }
}

void Pheno::read_psam(std::string psam_file) {
    LOGGER.i(0, "Reading PLINK sample file from [" + psam_file + "]...");
    std::vector<std::string> head;
    std::map<int, std::vector<std::string>> lists;
    int n_header = 0;
    if (read_txt_list(psam_file, 2, head, n_header, lists)) {
        int ncol = lists.size();
        int i_fid = -1, i_iid = -1, i_pat = -1, i_mat = -1, i_sex = -1;
        if (head.empty()) {
            if (ncol == 6) {
                i_fid = 0;
                i_iid = 1;
                i_pat = 2;
                i_mat = 3;
                i_sex = 4;
            } else {
                LOGGER.e(0, "only " + std::to_string(ncol) + " columns for the FAM file which has at least 6 columns.");
            }
        } else {
            bool found_fid;
            i_fid = index_of(head, std::string("#FID"), found_fid);

            bool found_iid;
            if (found_fid) {
                i_iid = index_of(head, std::string("IID"), found_iid);
            } else {
                // if not find FID, then use the IID instead, different from plink
                i_iid = index_of(head, std::string("#IID"), found_iid);
                i_fid = i_iid;
            }
            if (!found_iid) LOGGER.e(0, "can't find IID or #IID in the headers, which is invalid for a PSAM file.");

            bool found;
            i_sex = index_of(head, std::string("SEX"), found);
            if (!found) LOGGER.e(0, "the column for gender information is required in the PSAM file.");
            i_pat = index_of(head, std::string("PAT"), found);
            i_mat = index_of(head, std::string("MAT"), found);
        }
        uint32_t nrows = lists[0].size();
        fid_.resize(nrows);
        pid_.resize(nrows);
        mark_.resize(nrows);
        fa_id_.resize(nrows);
        mo_id_.resize(nrows);
        sex_.resize(nrows);
        pheno_.resize(nrows, std::numeric_limits<double>::quiet_NaN());
        #pragma omp parallel for
        for (std::size_t i = 0; i < nrows; i++) {
            fid_[i] = lists[i_fid][i];
            pid_[i] = lists[i_iid][i];
            mark_[i] = (fid_[i] + "\t" + pid_[i]);
            int sex_code = 0;
            std::string& sex_item = lists[i_sex][i];
            if (sex_item == "1") {
                sex_code = 1;
            } else if (sex_item == "2") {
                sex_code = 2;
            } // others all unknown
            sex_[i] = sex_code;
            if (i_pat != -1) {
                fa_id_[i] = lists[i_pat][i];
            } else {
                fa_id_[i] = "0";
            }
            if (i_mat != -1) {
                mo_id_[i] = lists[i_mat][i];
            } else {
                mo_id_[i] = "0";
            }
        }
        index_keep_.resize(nrows);
        std::iota(index_keep_.begin(), index_keep_.end(), 0);

        num_ind_ = fid_.size();
        num_keep_ = index_keep_.size();
        LOGGER.i(0, std::to_string(num_ind_) + " individuals to be included from the sample file.");

    } else {
        LOGGER.e(0, "invalid PSAM file.");
    }
}

void Pheno::read_sample(std::string sample_file) {
    LOGGER.i(0, "Reading Oxford sample information file from [" + sample_file + "]...");
    std::ifstream hsample(sample_file.c_str());
    if (!hsample) {
        LOGGER.e(0, "cannot open sample file to read.");
    }
    std::string line;
    std::getline(hsample, line);
    std::vector<std::string> line_elements;
    boost::split(line_elements, line, boost::is_any_of("\t "));
    std::size_t col_num = line_elements.size();
    boost::replace_all(line_elements[col_num - 1], "\r", "");
    if (line_elements[0] == "ID_1" && line_elements[1] == "ID_2" && line_elements[2] == "missing" && line_elements[3] == "sex") {
        std::getline(hsample, line);
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        if (col_num != line_elements.size() || line_elements[0] != "0" || line_elements[1] != "0" || line_elements[2] != "0" || line_elements[3] != "D") {
            LOGGER.e(0, "invalid sample file");
        }
    } else {
        LOGGER.e(0, "invalid sample file");
    }

    std::map<std::string, uint8_t> sex_map;
    sex_map["0"] = 0;
    sex_map["1"] = 1;
    sex_map["2"] = 2;
    sex_map["NA"] = 0;
    sex_map["NAN"] = 0;
    sex_map["na"] = 0;
    sex_map["nan"] = 0;

    int line_number = 0;
    while (std::getline(hsample, line)) {
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        if (line_elements.size() == col_num) {
            fid_.push_back(line_elements[0]);
            pid_.push_back(line_elements[1]);
            fa_id_.emplace_back("0");
            mo_id_.emplace_back("0");
            mark_.push_back(line_elements[0] + "\t" + line_elements[1]);
            sex_.push_back(sex_map[line_elements[3]]);
            pheno_.push_back(strtod("nan", nullptr)); // 5
        } else {
            LOGGER.e(0, "line " + std::to_string(line_number + 3) + " has different number of columns.");
        }
        line_number++;
    }

    index_keep_.resize(fid_.size());
    std::iota(index_keep_.begin(), index_keep_.end(), 0);
    num_ind_ = index_keep_.size();
    num_keep_ = index_keep_.size();
    LOGGER.i(0, std::to_string(num_ind_) + " individuals to be included from the sample file.");
    hsample.close();
}

void Pheno::read_fam(std::string fam_file) {
    LOGGER.i(0, "Reading PLINK FAM file from [" + fam_file + "]...");
    std::ifstream fam(fam_file.c_str());
    if (!fam) {
        LOGGER.e(0, "cannot open the file [" + fam_file + "] to read");
    }

    int line_number = 0;
    std::size_t last_length = 0;
    std::string line;
    while (std::getline(fam, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        if (line_elements.size() < NUM_FAM_COL) {
            LOGGER.e(0, "the fam file [" + fam_file + "], line " + std::to_string(line_number) + " has elements less than " + std::to_string(NUM_FAM_COL));
        }
        if (line_number > 1 && line_elements.size() != last_length) {
            LOGGER.w(0, "the fam file [" + fam_file + "], line " + std::to_string(line_number) + " have different elements");
        }
        fid_.push_back(line_elements[0]);
        pid_.push_back(line_elements[1]);
        mark_.push_back(line_elements[0] + "\t" + line_elements[1]);
        fa_id_.push_back(line_elements[2]);
        mo_id_.push_back(line_elements[3]);
        sex_.push_back(std::stoi(line_elements[4]));
        pheno_.push_back(strtod("nan", nullptr)); // 5
        last_length = line_elements.size();

        index_keep_.push_back(line_number - 1);
    }
    num_ind_ = fid_.size();
    num_keep_ = index_keep_.size();
    LOGGER.i(0, std::to_string(num_ind_) + " individuals to be included from FAM file.");
    fam.close();
}

uint32_t Pheno::get_seed() {
    boost::crc_32_type result;
    for (const std::string& pid_text : pid_) {
        const char* pid_chars = pid_text.data();
        result.process_bytes(pid_chars, pid_text.size());
    }
    return result.checksum();
}

std::vector<std::string> Pheno::get_id(int from_index, int to_index, std::string delim) {
    std::vector<std::string> out_id;
    out_id.reserve(to_index - from_index + 1);
    for (int index = from_index; index <= to_index; index++) {
        int raw_index = index_keep_[index];
        out_id.push_back(fid_[raw_index] + delim + pid_[raw_index]);
    }
    return out_id;
}

std::vector<uint32_t>& Pheno::get_index_keep() {
    return this->index_keep_;
}
std::vector<uint32_t>& Pheno::get_sex_valid_raw_index() {
    return this->index_keep_sex_;
}
std::vector<uint32_t>& Pheno::get_male_raw_index() {
    return this->index_keep_male_;
}
std::vector<uint32_t>& Pheno::get_male_extract_index() {
    return this->index_keep_male_extract_;
}

void Pheno::save_pheno(std::string filename) {
    LOGGER.i(0, "Saving individual information to [" + filename + "]...");
    std::ofstream out(filename.c_str());
    if (!out.good()) {
        LOGGER.e(0, "can't write to [" + filename + "].");
    }
    for (auto& i : index_keep_) {
        out << mark_[i] << "\t" << fa_id_[i] << "\t" << mo_id_[i] << "\t" << (int)sex_[i] << "\t" << pheno_[i] << std::endl;
    }
    LOGGER.i(0, std::to_string(index_keep_.size()) + " individuals have been saved.");
}

void Pheno::get_pheno(std::vector<std::string>& ids, std::vector<double>& pheno_values) {
    ids.clear();
    ids.reserve(index_keep_.size());
    pheno_values.clear();
    pheno_values.reserve(index_keep_.size());
    for (auto& index : index_keep_) {
        if (std::isfinite(this->pheno_[index])) {
            ids.push_back(mark_[index]);
            pheno_values.push_back(this->pheno_[index]);
        }
    }
}

uint32_t Pheno::count_raw() const {
    return num_ind_;
}

uint32_t Pheno::count_keep() const {
    return num_keep_;
}

uint32_t Pheno::count_male() {
    return index_keep_male_.size();
}

// remove have larger priority than keep, once the SNP has been removed, it
// will never be kept again
void Pheno::set_keep(std::vector<std::string>& indi_marks, std::vector<std::string>& marks, std::vector<uint32_t>& keeps, bool is_keep) {
    int osize = indi_marks.size();
    sort_unique(indi_marks);
    int n_dup = osize - indi_marks.size();
    if (n_dup != 0) {
        LOGGER.w(0, std::to_string(n_dup) + " duplicated samples were ignored in the list.");
    }

    std::vector<uint32_t> keep_index, indi_index;
    common_indices_sorted_first(marks, indi_marks, keep_index, indi_index);

    std::vector<uint32_t> remain_index;
    if (is_keep) {
        std::set_intersection(keeps.begin(), keeps.end(),
                              keep_index.begin(), keep_index.end(),
                              std::back_inserter(remain_index));
    } else {
        std::set_difference(keeps.begin(), keeps.end(),
                            keep_index.begin(), keep_index.end(),
                            std::back_inserter(remain_index));
    }
    keeps = remain_index;

    LOGGER.i(0, std::string("After ") + (is_keep ? "keeping" : "removing") + " individuals, " + std::to_string(keeps.size()) + " subjects remain.");
}

void Pheno::update_sex(std::vector<std::string>& indi_marks, std::vector<double>& phenos) {
    std::vector<uint32_t> pheno_index, update_index;
    common_indices_sorted_first(mark_, indi_marks, pheno_index, update_index);

    std::vector<uint32_t> common_index, pheno_index2;
    common_indices(index_keep_, pheno_index, common_index, pheno_index2);

    std::vector<uint32_t> indicies;
    indicies.reserve(common_index.size());
    for (std::size_t i = 0; i < common_index.size(); i++) {
        uint32_t raw_index = index_keep_[common_index[i]];
        int updated_pheno = std::round(phenos[update_index[pheno_index2[i]]]);
        if (updated_pheno != 1 && updated_pheno != 2) {
            updated_pheno = 0;
        }
        indicies.push_back(raw_index);
        sex_[raw_index] = updated_pheno;
    }
    index_keep_ = indicies;
}

void Pheno::update_pheno(std::vector<std::string>& indi_marks, std::vector<double>& phenos) {
    std::vector<uint32_t> pheno_index, update_index;
    common_indices_sorted_first(mark_, indi_marks, pheno_index, update_index);

    std::vector<uint32_t> common_index, pheno_index2;
    common_indices(index_keep_, pheno_index, common_index, pheno_index2);

    std::vector<uint32_t> indicies;
    indicies.reserve(common_index.size());
    for (std::size_t i = 0; i < common_index.size(); i++) {
        uint32_t raw_index = index_keep_[common_index[i]];
        double updated_pheno = phenos[update_index[pheno_index2[i]]];
        if (!std::isnan(updated_pheno)) {
            indicies.push_back(raw_index);
            pheno_[raw_index] = updated_pheno;
        }
    }
    index_keep_ = indicies;
}

void Pheno::reinit_rm(std::vector<uint32_t>& keeps, std::vector<uint32_t>& rms, int total_sample_number) {
    std::vector<uint32_t> whole_index(total_sample_number);
    std::iota(whole_index.begin(), whole_index.end(), 0);
    rms.clear();
    if (whole_index.size() == keeps.size()) {
        return;
    } else {
        std::set_difference(whole_index.begin(), whole_index.end(), keeps.begin(), keeps.end(),
                            std::inserter(rms, rms.begin()));
    }
}

// maskp must be zeroed
void Pheno::get_mask_bit(uint64_t* maskp) {
    for (auto keep_item : index_keep_) {
        uint32_t cur_qword = keep_item / 64;
        uint32_t cur_offset = keep_item % 64;
        maskp[cur_qword] |= k1_lu << cur_offset;
    }
}

bool contain_fast_gwa(const std::map<std::string, std::vector<std::string>>& options_in) {
    for (const auto& [name, args] : options_in) {
        if (name.rfind("--fastGWA", 0) == 0) return true;
    }
    return false;
}

int Pheno::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    add_one_file_option("pheno_file", ".fam", "--bfile", options_in, options_);
    add_one_file_option("pheno_file", "", "--fam", options_in, options_);
    options_in.erase("--fam");
    add_one_file_option("sample_file", "", "--sample", options_in, options_);

    add_one_file_option("pheno_file", ".fam", "--bpfile", options_in, options_);
    add_one_file_option("psam_file", ".psam", "--pfile", options_in, options_);

    add_m_file_lists_option("mpheno_file", ".fam", "--mbfile", options_in, options_);
    add_m_file_lists_option("mpsam_file", ".psam", "--mpfile", options_in, options_);
    add_m_file_lists_option("mpheno_file", ".fam", "--mbpfile", options_in, options_);

    add_one_file_option("keep_file", "", "--keep", options_in, options_);
    add_one_file_option("remove_file", "", "--remove", options_in, options_);

    add_one_file_option("sex_file", "", "--update-sex", options_in, options_);

    if (options_in.find("--pheno") != options_in.end()) {
        add_one_file_option("qpheno_file", "", "--pheno", options_in, options_);
        // Keep "--pheno" when it's used with fastGWA.
        if (!contain_fast_gwa(options_in)) {
            options_in.erase("--pheno");
        }
    }

    if (options_in.find("--mpheno") != options_in.end()) {
        if (options_.find("qpheno_file") == options_.end()) {
            LOGGER.e(0, "--mpheno only works with --pheno");
        }
        options_["mpheno"] = options_in["--mpheno"][0];
        options_in.erase("--mpheno");
    }

    if (options_in.find("--filter-sex") != options_in.end()) {
        options_["filter_sex"] = "yes";
    }

    // no main
    return 0;
}

void Pheno::process_main() {
    LOGGER.e(0, "phenotype has no main process this time.");
}

void Pheno::configure_input(const InputOptions& options) {
    // Clear the loader state first so repeated in-process runs cannot inherit
    // input files or modifiers from a previous one.
    options_.clear();

    if (!options.bfile_.empty()) {
        options_["pheno_file"] = options.bfile_ + ".fam";
    }
    if (!options.mbfile_.empty()) {
        // The loader stores the multi-fileset list as one tab-joined string;
        // reuse the shared list reader for identical parsing and dedup.
        std::map<std::string, std::vector<std::string>> mbfile_option;
        mbfile_option["--mbfile"] = {options.mbfile_};
        add_m_file_lists_option("mpheno_file", ".fam", "--mbfile", mbfile_option, options_);
    }
    if (!options.keep_file_.empty()) {
        options_["keep_file"] = options.keep_file_;
    }
    if (!options.remove_file_.empty()) {
        options_["remove_file"] = options.remove_file_;
    }
    if (!options.update_sex_file_.empty()) {
        options_["sex_file"] = options.update_sex_file_;
    }
}
