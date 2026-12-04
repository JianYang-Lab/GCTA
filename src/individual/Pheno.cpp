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

#include "individual/Pheno.h"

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

std::map<std::string, std::string> Pheno::options;

const uintptr_t k1LU = (uintptr_t)1;

Pheno::Pheno() {
    if (options.find("m_file") != options.end()) {
    }

    bool has_pheno = false;
    if (options.find("pheno_file") != options.end()) {
        this->read_fam(options["pheno_file"]);
        has_pheno = true;
    }

    if (options.find("sample_file") != options.end()) {
        has_pheno = true;
        this->read_sample(options["sample_file"]);
    }

    if (options.find("psam_file") != options.end()) {
        has_pheno = true;
        read_psam(options["psam_file"]);
    }

    if (options.find("mpsam_file") != options.end()) {
        has_pheno = true;
        std::string mpsam_file = options["mpsam_file"];
        read_check_mp_sample(mpsam_file);
    }

    if (options.find("mpheno_file") != options.end()) {
        has_pheno = true;
        std::string mpsam_file = options["mpheno_file"];
        read_check_mp_sample(mpsam_file);
    }

    if (!has_pheno) {
        LOGGER.e(0, "no phenotype file found.");
    }

    if (options.find("keep_file") != options.end()) {
        std::vector<std::string> keep_subjects = read_sublist(options["keep_file"]);
        LOGGER << "Get " << keep_subjects.size() << " samples from list [" << options["keep_file"] << "]." << std::endl;
        set_keep(keep_subjects, mark, index_keep, true);
    }

    if (options.find("remove_file") != options.end()) {
        std::vector<std::string> remove_subjects = read_sublist(options["remove_file"]);
        LOGGER << "Get " << remove_subjects.size() << " samples from list [" << options["remove_file"] << "]." << std::endl;
        set_keep(remove_subjects, mark, index_keep, false);
    }

    if (options.find("qpheno_file") != options.end()) {
        std::vector<std::vector<double>> phenos;
        LOGGER.i(0, "Reading phenotype data from [" + options["qpheno_file"] + "]...");
        std::vector<std::string> pheno_subjects = read_sublist(options["qpheno_file"], &phenos);
        if (hasDuplicate(pheno_subjects)) {
            LOGGER.e(0, " duplicated IDs found in the phenotype data.");
        }

        int cur_pheno = 1;
        if (options.find("mpheno") != options.end()) {
            try {
                cur_pheno = std::stoi(options["mpheno"]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numberic value specified for –mpheno.");
            }
        }

        const int numPhenos = static_cast<int>(phenos.size());
        if (cur_pheno <= 0 || cur_pheno > numPhenos) {
            LOGGER.e(0, "the value specified for --mpheno can't be less than 0 or larger than the total number of columns in .pheno file.");
        }

        cur_pheno -= 1;

        update_pheno(pheno_subjects, phenos[cur_pheno]);
        LOGGER.i(0, std::to_string(index_keep.size()) + " overlapping individuals with non-missing data to be included from the phenotype file.");
    }

    if (options.find("sex_file") != options.end()) {
        std::vector<std::vector<double>> phenos;
        LOGGER.i(0, "Reading gender information from [" + options["sex_file"] + "]...");
        std::vector<std::string> subjects = read_sublist(options["sex_file"], &phenos);
        if (hasDuplicate(subjects)) {
            LOGGER.e(0, "duplicated IDs in the gender information.");
        }
        std::vector<double> sex_info = phenos[0];
        update_sex(subjects, sex_info);
        LOGGER.i(0, std::to_string(index_keep.size()) + " individuals with valid sex information to be included from the phenotype file.");
    }

    if (options.find("filter_sex") != options.end()) {
        filter_sex();
    }

    reinit();
    LOGGER << index_keep.size() << " individuals to be included. " << index_keep_male.size() << " males, " << index_keep_sex.size() - index_keep_male.size() << " females, " << index_keep.size() - index_keep_sex.size() << " unknown." << std::endl;
}

void Pheno::filter_keep_index(std::vector<uint32_t>& k_index) {
    if (k_index.size() == index_keep.size()) {
        return;
    }
    std::vector<uint32_t> index_keep2(k_index.size(), 0);
    std::transform(k_index.begin(), k_index.end(), index_keep2.begin(),
                   [this](size_t pos) { return this->index_keep[pos]; });
    index_keep = index_keep2;

    reinit();
}

void Pheno::filter_sex() {
    std::vector<uint32_t> new_index;
    std::vector<uint32_t> male_index;
    new_index.reserve(index_keep.size());
    uint32_t valid_index = 0;
    for (uint32_t index : index_keep) {
        int8_t sex_item = sex[index];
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
    index_keep = new_index;
    index_keep_male = male_index;
    LOGGER.i(0, std::to_string(new_index.size()) + " individuals have gender information.");
}

void Pheno::reinit() {
    reinit_rm(index_keep, index_rm, num_ind);
    num_keep = index_keep.size();
    num_rm = index_rm.size();
    if (num_keep == 0) {
        LOGGER.e(0, "0 individual remains for further analysis.");
    }
    index_keep_male.clear();
    index_keep_sex.clear();
    index_keep_male_extract.clear();

    uint32_t curSexIndex = 0;
    for (int i = 0; i < num_keep; i++) {
        uint32_t curIndex = index_keep[i];
        int8_t curSex = sex[curIndex];
        if (curSex == 1) {
            index_keep_male.push_back(curIndex);
            index_keep_male_extract.push_back(i);
            index_keep_sex.push_back(curIndex);
            curSexIndex++;
        } else if (curSex == 2) {
            index_keep_sex.push_back(curIndex);
            curSexIndex++;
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

    const double dNAN = strtod("nan", nullptr);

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
                    field_value = dNAN;
                } else {
                    char* pEnd;
                    // this hold for all other strings, include "."
                    field_value = strtod(field_text, &pEnd);
                    const std::size_t parsed_length = static_cast<std::size_t>(pEnd - field_text);
                    if (strlen(field_text) != parsed_length) {
                        field_value = dNAN;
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
        int nHeader1 = 0;
        readTxtList(mfiles[0], 2, head1, nHeader1, lists1);
        int ncol1 = lists1.size();
        int nFiles = mfiles.size();
        std::vector<uint8_t> fileValids(nFiles, 0);
        #pragma omp parallel for
        for (int i = 1; i < nFiles; i++) {
            std::vector<std::string> head;
            std::map<int, std::vector<std::string>> lists;
            int nHeader = 0;
            if (readTxtList(mfiles[i], 2, head, nHeader, lists)) {
                const int num_lists = static_cast<int>(lists.size());
                if (head == head1 && ncol1 == num_lists) {
                    for (int j = 0; j < ncol1; j++) {
                        if (lists[j] != lists1[j]) {
                            fileValids[i] = false;
                            break;
                        }
                    }
                    fileValids[i] = 1;
                }
            }
        }
        bool errr = false;
        for (int i = 1; i < nFiles; i++) {
            if (fileValids[i] == 0) {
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
    int nHeader = 0;
    if (readTxtList(psam_file, 2, head, nHeader, lists)) {
        int ncol = lists.size();
        int iFID = -1, iIID = -1, iPAT = -1, iMAT = -1, iSEX = -1;
        if (head.empty()) {
            if (ncol == 6) {
                iFID = 0;
                iIID = 1;
                iPAT = 2;
                iMAT = 3;
                iSEX = 4;
            } else {
                LOGGER.e(0, "only " + std::to_string(ncol) + " columns for the FAM file which has at least 6 columns.");
            }
        } else {
            bool foundFID;
            iFID = indexOf(head, std::string("#FID"), foundFID);

            bool foundIID;
            if (foundFID) {
                iIID = indexOf(head, std::string("IID"), foundIID);
            } else {
                // if not find FID, then use the IID instead, different from plink
                iIID = indexOf(head, std::string("#IID"), foundIID);
                iFID = iIID;
            }
            if (!foundIID) LOGGER.e(0, "can't find IID or #IID in the headers, which is invalid for a PSAM file.");

            bool found;
            iSEX = indexOf(head, std::string("SEX"), found);
            if (!found) LOGGER.e(0, "the column for gender information is required in the PSAM file.");
            iPAT = indexOf(head, std::string("PAT"), found);
            iMAT = indexOf(head, std::string("MAT"), found);
        }
        uint32_t nrows = lists[0].size();
        fid.resize(nrows);
        pid.resize(nrows);
        mark.resize(nrows);
        fa_id.resize(nrows);
        mo_id.resize(nrows);
        sex.resize(nrows);
        pheno.resize(nrows, std::numeric_limits<double>::quiet_NaN());
        #pragma omp parallel for
        for (std::size_t i = 0; i < nrows; i++) {
            fid[i] = lists[iFID][i];
            pid[i] = lists[iIID][i];
            mark[i] = (fid[i] + "\t" + pid[i]);
            int sex_code = 0;
            std::string& sex_item = lists[iSEX][i];
            if (sex_item == "1") {
                sex_code = 1;
            } else if (sex_item == "2") {
                sex_code = 2;
            } // others all unknown
            sex[i] = sex_code;
            if (iPAT != -1) {
                fa_id[i] = lists[iPAT][i];
            } else {
                fa_id[i] = "0";
            }
            if (iMAT != -1) {
                mo_id[i] = lists[iMAT][i];
            } else {
                mo_id[i] = "0";
            }
        }
        index_keep.resize(nrows);
        std::iota(index_keep.begin(), index_keep.end(), 0);

        num_ind = fid.size();
        num_keep = index_keep.size();
        LOGGER.i(0, std::to_string(num_ind) + " individuals to be included from the sample file.");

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
            fid.push_back(line_elements[0]);
            pid.push_back(line_elements[1]);
            fa_id.emplace_back("0");
            mo_id.emplace_back("0");
            mark.push_back(line_elements[0] + "\t" + line_elements[1]);
            sex.push_back(sex_map[line_elements[3]]);
            pheno.push_back(strtod("nan", nullptr)); // 5
        } else {
            LOGGER.e(0, "line " + std::to_string(line_number + 3) + " has different number of columns.");
        }
        line_number++;
    }

    index_keep.resize(fid.size());
    std::iota(index_keep.begin(), index_keep.end(), 0);
    num_ind = index_keep.size();
    num_keep = index_keep.size();
    LOGGER.i(0, std::to_string(num_ind) + " individuals to be included from the sample file.");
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
        fid.push_back(line_elements[0]);
        pid.push_back(line_elements[1]);
        mark.push_back(line_elements[0] + "\t" + line_elements[1]);
        fa_id.push_back(line_elements[2]);
        mo_id.push_back(line_elements[3]);
        sex.push_back(std::stoi(line_elements[4]));
        pheno.push_back(strtod("nan", nullptr)); // 5
        last_length = line_elements.size();

        index_keep.push_back(line_number - 1);
    }
    num_ind = fid.size();
    num_keep = index_keep.size();
    LOGGER.i(0, std::to_string(num_ind) + " individuals to be included from FAM file.");
    fam.close();
}

uint32_t Pheno::getSeed() {
    boost::crc_32_type result;
    for (const std::string& pid_text : pid) {
        const char* pid_chars = pid_text.data();
        result.process_bytes(pid_chars, pid_text.size());
    }
    return result.checksum();
}

std::vector<std::string> Pheno::get_id(int from_index, int to_index, std::string delim) {
    std::vector<std::string> out_id;
    out_id.reserve(to_index - from_index + 1);
    for (int index = from_index; index <= to_index; index++) {
        int raw_index = index_keep[index];
        out_id.push_back(fid[raw_index] + delim + pid[raw_index]);
    }
    return out_id;
}

std::vector<uint32_t>& Pheno::get_index_keep() {
    return this->index_keep;
}
std::vector<uint32_t>& Pheno::getSexValidRawIndex() {
    return this->index_keep_sex;
}
std::vector<uint32_t>& Pheno::getMaleRawIndex() {
    return this->index_keep_male;
}
std::vector<uint32_t>& Pheno::getMaleExtractIndex() {
    return this->index_keep_male_extract;
}

void Pheno::save_pheno(std::string filename) {
    LOGGER.i(0, "Saving individual information to [" + filename + "]...");
    std::ofstream out(filename.c_str());
    if (!out.good()) {
        LOGGER.e(0, "can't write to [" + filename + "].");
    }
    for (auto& i : index_keep) {
        out << mark[i] << "\t" << fa_id[i] << "\t" << mo_id[i] << "\t" << (int)sex[i] << "\t" << pheno[i] << std::endl;
    }
    LOGGER.i(0, std::to_string(index_keep.size()) + " individuals have been saved.");
}

void Pheno::get_pheno(std::vector<std::string>& ids, std::vector<double>& pheno_values) {
    ids.clear();
    ids.reserve(index_keep.size());
    pheno_values.clear();
    pheno_values.reserve(index_keep.size());
    for (auto& index : index_keep) {
        if (std::isfinite(this->pheno[index])) {
            ids.push_back(mark[index]);
            pheno_values.push_back(this->pheno[index]);
        }
    }
}

uint32_t Pheno::count_raw() const {
    return num_ind;
}

uint32_t Pheno::count_keep() const {
    return num_keep;
}

uint32_t Pheno::count_male() {
    return index_keep_male.size();
}

// remove have larger priority than keep, once the SNP has been removed, it
// will never be kept again
void Pheno::set_keep(std::vector<std::string>& indi_marks, std::vector<std::string>& marks, std::vector<uint32_t>& keeps, bool isKeep) {
    int osize = indi_marks.size();
    sortUnique(indi_marks);
    int nDup = osize - indi_marks.size();
    if (nDup != 0) {
        LOGGER.w(0, std::to_string(nDup) + " duplicated samples were ignored in the list.");
    }

    std::vector<uint32_t> keep_index, indi_index;
    commonIndicesSortedFirst(marks, indi_marks, keep_index, indi_index);

    std::vector<uint32_t> remain_index;
    if (isKeep) {
        std::set_intersection(keeps.begin(), keeps.end(),
                              keep_index.begin(), keep_index.end(),
                              std::back_inserter(remain_index));
    } else {
        std::set_difference(keeps.begin(), keeps.end(),
                            keep_index.begin(), keep_index.end(),
                            std::back_inserter(remain_index));
    }
    keeps = remain_index;

    LOGGER.i(0, std::string("After ") + (isKeep ? "keeping" : "removing") + " individuals, " + std::to_string(keeps.size()) + " subjects remain.");
}

void Pheno::update_sex(std::vector<std::string>& indi_marks, std::vector<double>& phenos) {
    std::vector<uint32_t> pheno_index, update_index;
    commonIndicesSortedFirst(mark, indi_marks, pheno_index, update_index);

    std::vector<uint32_t> common_index, pheno_index2;
    commonIndices(index_keep, pheno_index, common_index, pheno_index2);

    std::vector<uint32_t> indicies;
    indicies.reserve(common_index.size());
    for (std::size_t i = 0; i < common_index.size(); i++) {
        uint32_t raw_index = index_keep[common_index[i]];
        int updated_pheno = std::round(phenos[update_index[pheno_index2[i]]]);
        if (updated_pheno != 1 && updated_pheno != 2) {
            updated_pheno = 0;
        }
        indicies.push_back(raw_index);
        sex[raw_index] = updated_pheno;
    }
    index_keep = indicies;
}

void Pheno::update_pheno(std::vector<std::string>& indi_marks, std::vector<double>& phenos) {
    std::vector<uint32_t> pheno_index, update_index;
    commonIndicesSortedFirst(mark, indi_marks, pheno_index, update_index);

    std::vector<uint32_t> common_index, pheno_index2;
    commonIndices(index_keep, pheno_index, common_index, pheno_index2);

    std::vector<uint32_t> indicies;
    indicies.reserve(common_index.size());
    for (std::size_t i = 0; i < common_index.size(); i++) {
        uint32_t raw_index = index_keep[common_index[i]];
        double updated_pheno = phenos[update_index[pheno_index2[i]]];
        if (!std::isnan(updated_pheno)) {
            indicies.push_back(raw_index);
            pheno[raw_index] = updated_pheno;
        }
    }
    index_keep = indicies;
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
void Pheno::getMaskBit(uint64_t* maskp) {
    for (auto keep_item : index_keep) {
        uint32_t cur_qword = keep_item / 64;
        uint32_t cur_offset = keep_item % 64;
        maskp[cur_qword] |= k1LU << cur_offset;
    }
}

bool containFastGWA(const std::map<std::string, std::vector<std::string>>& options_in) {
    for (const auto& [name, args] : options_in) {
        if (name.rfind("--fastGWA", 0) == 0) return true;
    }
    return false;
}

int Pheno::registerOption(std::map<std::string, std::vector<std::string>>& options_in) {
    addOneFileOption("pheno_file", ".fam", "--bfile", options_in, options);
    addOneFileOption("pheno_file", "", "--fam", options_in, options);
    options_in.erase("--fam");
    addOneFileOption("sample_file", "", "--sample", options_in, options);

    addOneFileOption("pheno_file", ".fam", "--bpfile", options_in, options);
    addOneFileOption("psam_file", ".psam", "--pfile", options_in, options);

    addMFileListsOption("mpheno_file", ".fam", "--mbfile", options_in, options);
    addMFileListsOption("mpsam_file", ".psam", "--mpfile", options_in, options);
    addMFileListsOption("mpheno_file", ".fam", "--mbpfile", options_in, options);

    addOneFileOption("keep_file", "", "--keep", options_in, options);
    addOneFileOption("remove_file", "", "--remove", options_in, options);

    addOneFileOption("sex_file", "", "--update-sex", options_in, options);

    if (options_in.find("--pheno") != options_in.end()) {
        addOneFileOption("qpheno_file", "", "--pheno", options_in, options);
        // Keep "--pheno" when it's used with fastGWA.
        if (!containFastGWA(options_in)) {
            options_in.erase("--pheno");
        }
    }

    if (options_in.find("--mpheno") != options_in.end()) {
        if (options.find("qpheno_file") == options.end()) {
            LOGGER.e(0, "--mpheno only works with --pheno");
        }
        options["mpheno"] = options_in["--mpheno"][0];
        options_in.erase("--mpheno");
    }

    if (options_in.find("--filter-sex") != options_in.end()) {
        options["filter_sex"] = "yes";
    }

    // no main
    return 0;
}

void Pheno::processMain() {
    LOGGER.e(0, "phenotype has no main process this time.");
}
