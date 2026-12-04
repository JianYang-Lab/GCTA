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

#include "individual/Marker.h"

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

std::map<std::string, std::string> Marker::options;
std::map<std::string, int> Marker::options_i;

Marker::Marker() {
    for (uint8_t index = 0; index <= options_i["last_chr"]; index++) {
        chr_maps[std::to_string(index)] = index;
    }
    int last_chr_autosome = options_i["last_chr_autosome"];
    chr_maps["X"] = last_chr_autosome + 1;
    chr_maps["x"] = last_chr_autosome + 1;
    chr_maps["Y"] = last_chr_autosome + 2;
    chr_maps["y"] = last_chr_autosome + 2;
    chr_maps["XY"] = last_chr_autosome + 3;
    chr_maps["xy"] = last_chr_autosome + 3;
    chr_maps["MT"] = last_chr_autosome + 4;
    chr_maps["mt"] = last_chr_autosome + 4;

    bool has_marker = false;

    if (options.find("marker_file") != options.end()) {
        read_bim(options["marker_file"]);
        has_marker = true;
        raw_limits.push_back(num_marker);
    }

    if (options.find("m_file") != options.end()) {
        has_marker = true;
        read_mbim(options["m_file"]);
    }

    if (options.find("pvar_file") != options.end()) {
        has_marker = true;
        read_pvar(options["pvar_file"]);
        raw_limits.push_back(num_marker);
    }

    if (options.find("m_pvar") != options.end()) {
        has_marker = true;
        read_mpvar(options["m_pvar"]);
    }

    if (options.find("bgen_file") != options.end()) {
        has_marker = true;
        read_bgen_index(options["bgen_file"]);
        raw_limits.push_back(num_marker);
        index_extract.resize(num_marker);
        std::iota(index_extract.begin(), index_extract.end(), 0);
    }

    if (options.find("mbgen_file") != options.end()) {
        has_marker = true;
        read_mbgen(options["mbgen_file"]);
    }

    if (!has_marker) {
        LOGGER.e(0, "no marker found.");
    }

    if (options.find("extract_file") != options.end()) {
        std::vector<std::string> extractlist = read_snplist(options["extract_file"]);
        LOGGER << "Get " << extractlist.size() << " SNPs from list [" << options["extract_file"] << "]." << std::endl;
        extract_marker(extractlist, true);
    }

    if (options.find("exclude_file") != options.end()) {
        std::vector<std::string> excludelist = read_snplist(options["exclude_file"]);
        LOGGER << "Get " << excludelist.size() << " SNPs from list [" << options["exclude_file"] << "]." << std::endl;
        extract_marker(excludelist, false);
    }
    reset_exclude();

    if (options.find("update_ref_allele_file") != options.end()) {
        LOGGER.i(0, "Reading reference alleles of SNPs from [" + options["update_ref_allele_file"] + "]...");
        std::vector<int> field_return;
        std::vector<std::string> fields;
        std::vector<bool> a_rev;
        matchSNPListFile(options["update_ref_allele_file"], 2, field_return, fields, a_rev, true);

        LOGGER.i(0, std::to_string(index_extract.size()) + " reference alleles are updated.");
    }

    if (index_extract.size() == 0) {
        LOGGER.e(0, "no SNP remained.");
    }
}

void Marker::matchSNPListFile(std::string filename, int num_min_fields, const std::vector<int>& field_return, std::vector<std::string>& fields, std::vector<bool>& a_rev, bool update_a_rev) {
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
    commonIndicesSortedFirst(name, marker_name, marker_index, ref_index);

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
            if (a1[cur_marker_index] == cur_ref) {
                reversed_alleles.push_back(a_rev_[cur_marker_index]);
                index_remained.push_back(cur_marker_index);
                ref_index_remained.push_back(cur_ref_index);
            } else if (a2[cur_marker_index] == cur_ref) {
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
    commonIndicesSortedFirst(index_extract, index_remained, extract_index, export_index);

    std::vector<uint32_t> index_common;
    index_common.resize(extract_index.size());
    std::transform(extract_index.begin(), extract_index.end(), index_common.begin(), [this](size_t pos) { return (this->index_extract)[pos]; });

    int rm_snps = index_extract.size() - index_common.size();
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
    raw_limits.clear();
    for (auto& part_file : mfiles) {
        read_bim(part_file);
        raw_limits.push_back(num_marker);
    }
}

void Marker::read_mpvar(std::string mfile) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, mfile, boost::is_any_of("\t "));
    raw_limits.clear();
    for (auto& part_file : mfiles) {
        read_pvar(part_file);
        raw_limits.push_back(num_marker);
    }
}

void Marker::read_mbgen(std::string mbgen_file) {
    std::vector<std::string> mfiles;
    boost::split(mfiles, mbgen_file, boost::is_any_of("\t"));
    raw_limits.clear();
    for (auto& mfile : mfiles) {
        read_bgen_index(mfile);
        raw_limits.push_back(num_marker);
    }

    index_extract.resize(num_marker);
    std::iota(index_extract.begin(), index_extract.end(), 0);
}

// cur_marker_index:  is the index point to position of index_extract
std::vector<uint32_t> Marker::getNextWindowIndex(uint32_t cur_marker_index, uint32_t window, bool& chr_ends, bool& isX, bool retRaw) {
    std::vector<uint32_t> indices;
    if (cur_marker_index >= index_extract.size()) {
        chr_ends = true;
        return indices;
    }
    uint32_t cur_index = index_extract[cur_marker_index];

    uint32_t cur_pd = pd[cur_index];
    uint8_t cur_chr = chr[cur_index];
    uint32_t final_pd = window + cur_pd;

    chr_ends = false;
    bool success;
    isX = (cur_chr == mapCHR("X", success));

    for (uint32_t marker_index = cur_marker_index; marker_index < index_extract.size(); marker_index++) {
        uint32_t snp_index = index_extract[marker_index];
        if (chr[snp_index] != cur_chr) {
            chr_ends = true;
            break;
        }
        if (pd[snp_index] <= final_pd) {
            indices.push_back(retRaw ? snp_index : marker_index);
        } else {
            break;
        }
    }
    return indices;
}

uint32_t Marker::getNextSize(const std::vector<uint32_t>& rawRef, uint32_t curExtractIndex, uint32_t num, int& fileIndex, bool& chr_ends, uint8_t& isSexXY) {
    bool success;
    const uint8_t Xchr = mapCHR("X", success);
    const uint8_t Ychr = mapCHR("Y", success);
    if (curExtractIndex >= rawRef.size()) {
        chr_ends = true;
        return 0;
    }
    uint32_t cur_index = rawRef[curExtractIndex];
    uint8_t cur_chr = chr[cur_index];

    chr_ends = false;

    if (cur_chr == Xchr) {
        isSexXY = 1;
    } else if (cur_chr == Ychr) {
        isSexXY = 2;
    } else {
        isSexXY = 0;
    }

    fileIndex = getMIndex(cur_index);
    uint32_t rawIndexLimits = raw_limits[fileIndex];

    uint32_t retSize = 0;
    for (uint32_t marker_index = curExtractIndex; marker_index < curExtractIndex + num; marker_index++) {
        if (marker_index >= rawRef.size()) {
            chr_ends = true;
            break;
        }
        uint32_t snp_index = rawRef[marker_index];
        if (chr[snp_index] != cur_chr) {
            chr_ends = true;
            break;
        }
        if (snp_index >= rawIndexLimits) {
            break;
        }
        retSize++;
    }
    return retSize;
}

uint32_t Marker::getNextWindowSize(uint32_t cur_marker_index, uint32_t window) {
    if (cur_marker_index >= index_extract.size()) {
        return 0;
    }
    uint32_t cur_index = index_extract[cur_marker_index];

    uint32_t cur_pd = pd[cur_index];
    uint8_t cur_chr = chr[cur_index];
    uint32_t final_pd = window + cur_pd;

    uint32_t count = 0;

    for (uint32_t marker_index = cur_marker_index; marker_index < index_extract.size(); marker_index++) {
        uint32_t snp_index = index_extract[marker_index];
        if (chr[snp_index] != cur_chr) {
            break;
        }
        if (pd[snp_index] <= final_pd) {
            count++;
        } else {
            break;
        }
    }
    return count;
}

int Marker::getMIndex(uint32_t raw_index) {
    const int numRawLimits = static_cast<int>(raw_limits.size());
    for (int i = 0; i < numRawLimits; i++) {
        if (raw_index < raw_limits[i]) {
            return i;
        }
    }
    LOGGER.e(0, "the SNP index is too large in" + std::to_string(raw_index));
    return 0;
}

void Marker::save_marker(std::string filename) {
    LOGGER.i(0, "Saving SNP information to [" + filename + "]...");
    std::ofstream out(filename.c_str());
    for (auto& i : index_extract) {
        out << (int)chr[i] << "\t" << name[i] << "\t" << gd[i]
            << "\t" << pd[i] << "\t" << a1[i] << "\t"
            << a2[i] << std::endl;
    }
    LOGGER.i(0, std::to_string(index_extract.size()) + " SNPs saved.");
}

void Marker::read_pvar(std::string pvar_file) {
    LOGGER.i(0, "Reading PLINK2 PVAR file from [" + pvar_file + "]...");
    std::vector<std::string> head;
    std::map<int, std::vector<std::string>> lists;
    int nHeader = 0;
    if (readTxtList(pvar_file, 5, head, nHeader, lists)) {
        int ncol = lists.size();
        int iChr, iPOS, iID, iA1, iA2;
        if (head.empty()) {
            if (ncol == 6) {
                iChr = 0;
                iID = 1;
                iPOS = 3;
                iA1 = 4;
                iA2 = 5;
            } else if (ncol == 5) {
                iChr = 0;
                iID = 1;
                iPOS = 2;
                iA1 = 3;
                iA2 = 4;
            } else {
                LOGGER.e(0, "The .bim file only has " + std::to_string(ncol) + " columns, which is not valid.");
            }
        } else {
            if (head[0] == "#CHROM") {
                iChr = 0;
                int validHeadCT = 1;
                bool found;
                iPOS = indexOf(head, std::string("POS"), found);
                if (found) validHeadCT++;

                iID = indexOf(head, std::string("ID"), found);
                if (found) validHeadCT++;

                iA2 = indexOf(head, std::string("REF"), found);
                if (found) validHeadCT++;

                iA1 = indexOf(head, std::string("ALT"), found);
                if (found) validHeadCT++;

                if (validHeadCT != 5) {
                    LOGGER.e(0, "can't find all the essential columns in the PVAR file.");
                }
            } else {
                LOGGER.e(0, "invalid PVAR file. It should start with #CHROM.");
            }
        }

        uint32_t nrows = lists[0].size();
        uint32_t oriSize = chr.size();
        uint32_t newSize = oriSize + nrows;
        chr.resize(newSize);
        name.resize(newSize);
        pd.resize(newSize);
        a1.resize(newSize);
        a2.resize(newSize);
        a_rev_.resize(newSize, false);
        byte_start.resize(newSize, 1);
        std::vector<uint8_t> validSNP(nrows);
        const int numRows = static_cast<int>(nrows);
        #pragma omp parallel for
        for (int i = 0; i < numRows; i++) {
            uint32_t curRow = i + oriSize;
            bool success;
            chr[curRow] = mapCHR(lists[iChr][i], success);
            if (success) {
                validSNP[i] = 1;
            } else {
                validSNP[i] = 0;
            }
            name[curRow] = lists[iID][i];
            try {
                // gd here if need;
                pd[curRow] = std::stoi(lists[iPOS][i]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "line " + std::to_string(nHeader + i + 1) + " contains invalid distance value.");
            }
            auto& curA1 = lists[iA1][i];
            std::transform(curA1.begin(), curA1.end(), curA1.begin(), toupper);
            a1[curRow] = curA1;

            auto& curA2 = lists[iA2][i];
            std::transform(curA2.begin(), curA2.end(), curA2.begin(), toupper);
            a2[curRow] = curA2;
        }

        index_extract.reserve(newSize);
        uint32_t nValidSNP = 0;
        for (int i = 0; i < numRows; i++) {
            uint32_t curRow = i + oriSize;
            if (validSNP[i]) {
                index_extract.push_back(curRow);
                nValidSNP++;
            }
        }
        index_extract.shrink_to_fit();

        num_marker = name.size();
        num_extract = index_extract.size();

        LOGGER.i(0, std::to_string(num_marker) + " SNPs to be included from PVAR file(s).");
        if (nrows != nValidSNP) {
            LOGGER.i(0, std::to_string(num_extract) + " SNPs to be included on valid chromosomes");
        }

        MarkerParam markerParam;
        markerParam.rawCountSNP = nrows;
        markerParam.rawCountSample = 0; // dummy
        markerParam.compressFormat = 0;
        markerParam.posGenoDataStart = 3; // just dummy, pgen don't start with 3
        markerParams.push_back(markerParam);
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

    int line_number = name.size();
    int last_length = 0;
    std::string line;
    int start_line_number = name.size() + 1;
    uint8_t chr_item;
    while (std::getline(bim, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int numElements = static_cast<int>(line_elements.size());
        if (numElements < NUM_BIM_COL) {
            LOGGER.e(0, "the bim file [" + bim_file + "], line " + std::to_string(line_number) + " has elements less than " + std::to_string(NUM_BIM_COL));
        }
        if (line_number > start_line_number && numElements != last_length) {
            LOGGER.w(0, "the bim file [" + bim_file + "], line " + std::to_string(line_number) +
                            " have different elements, take care");
        }
        // replace strings

        try {
            chr_item = chr_maps.at(line_elements[0]);
        } catch (std::out_of_range&) {
            LOGGER.e(0, "Line " + std::to_string(line_number) + " of [" + bim_file +
                            "] contains illegal chr number, please check");
        }
        chr.push_back(chr_item);
        name.push_back(line_elements[1]);
        try {
            gd.push_back(std::stof(line_elements[2]));
            pd.push_back(std::stoi(line_elements[3]));
        } catch (std::invalid_argument&) {
            LOGGER.e(0, "Line " + std::to_string(line_number) + " of [" + bim_file +
                            "] contains illegal distance value, please check");
        }
        std::transform(line_elements[4].begin(), line_elements[4].end(), line_elements[4].begin(), toupper);
        std::transform(line_elements[5].begin(), line_elements[5].end(), line_elements[5].begin(), toupper);
        a1.push_back(line_elements[4]);
        a2.push_back(line_elements[5]);
        a_rev_.push_back(false);
        // TODO refractor the code.
        byte_start.push_back(1);
        last_length = line_elements.size();
        if (chr_item >= options_i["start_chr"] && chr_item <= options_i["end_chr"]) {
            index_extract.push_back(line_number - 1);
        }
    }
    num_marker = name.size();
    num_extract = index_extract.size();
    LOGGER.i(0, std::to_string(num_marker) + " SNPs to be included from BIM file(s).");
    if (num_marker != num_extract) {
        LOGGER.i(0, std::to_string(num_extract) + " SNPs to be included on valid chromosomes");
    }
    bim.close();
    MarkerParam markerParam;
    markerParam.rawCountSNP = num_marker - start_line_number + 1;
    markerParam.rawCountSample = 0;
    markerParam.compressFormat = 0;
    markerParam.posGenoDataStart = 3;
    markerParams.push_back(markerParam);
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
    int nElements;
    if (header_elements[0] == "gene" && header_elements[1] == "chr" &&
        header_elements[2] == "start" && header_elements[3] == "end" && header_elements[4] == "strand") {
        nElements = header_elements.size();
    } else {
        LOGGER.e(0, "invalid gene list file.");
    }

    int line_number = 1;
    uint8_t chr_item;
    uint8_t curChrItem = 0;
    bool bFind = false;
    uint32_t chrStartIndex = 0;
    uint32_t chrEndIndex = 0;
    std::vector<uint32_t> curIndices;

    std::vector<std::pair<std::string, std::vector<uint32_t>>> gene;
    while (std::getline(genein, line)) {
        line_number++;
        std::vector<std::string> line_elements;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int numElements = static_cast<int>(line_elements.size());
        if (numElements != nElements) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " has elements not equal to " + std::to_string(nElements));
        }
        // replace strings
        try {
            chr_item = chr_maps.at(line_elements[1]);
        } catch (std::out_of_range&) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " of [" + gfile +
                            "] contains invalid chr, please check");
        }

        std::string curGeneName = line_elements[0];
        int curStart, curEnd;
        try {
            curStart = std::stoi(line_elements[2]);
            curEnd = std::stoi(line_elements[3]);
        } catch (std::invalid_argument&) {
            LOGGER.e(0, "  line " + std::to_string(line_number) + " of [" + gfile +
                            "] contains invalid position value, please check");
        }

        if (chr_item != curChrItem) {
            bool isSetStart = false;
            bool isSetEnd = false;
            for (uint32_t marker_index = 0; marker_index < index_extract.size(); marker_index++) {
                uint32_t snp_index = index_extract[marker_index];
                if (chr[snp_index] == chr_item) {
                    if ((!isSetStart)) {
                        chrStartIndex = marker_index;
                        isSetStart = true;
                    }
                } else {
                    if (isSetStart) {
                        chrEndIndex = marker_index - 1;
                        isSetEnd = true;
                        break;
                    }
                }
            }
            if (isSetStart) {
                if (!isSetEnd) chrEndIndex = index_extract.size() - 1;
            } else {
                continue;
            }
            curChrItem = chr_item;
        }

        std::vector<uint32_t> indicies;
        for (uint32_t i = chrStartIndex; i <= chrEndIndex; i++) {
            uint32_t snp_index = index_extract[i];
            int cur_pd = pd[snp_index];
            if (cur_pd >= curStart && cur_pd <= curEnd) {
                indicies.push_back(i);
            }
        }
        if (indicies.size() == 0) continue;
        std::pair<std::string, std::vector<uint32_t>> pair_gene = std::make_pair(curGeneName + "\t" + std::to_string(curStart) + "\t" + std::to_string(curEnd), indicies);

        gene.emplace_back(pair_gene);
    }
    return gene;
}

void Marker::getStartPosSize(uint32_t raw_index, uint64_t& pos, uint64_t& size) {
    pos = byte_start[raw_index];
    size = byte_size[raw_index];
}

MarkerParam Marker::getBgenMarkerParam(FILE* h_bgen, std::string& outputs) {
    // check file formats
    uint32_t start_byte = read1Byte<uint32_t>(h_bgen);
    uint32_t start_data_block = start_byte + 4;

    uint32_t len_header = read1Byte<uint32_t>(h_bgen);

    uint32_t n_variants_total = read1Byte<uint32_t>(h_bgen);

    auto n_sample = read1Byte<uint32_t>(h_bgen);
    outputs = outputs + std::to_string(n_sample) + " samples, " + std::to_string(n_variants_total) + " SNPs.\n";

    char magic[5];
    readBytes<char>(h_bgen, 4, magic);
    if (strncmp(magic, "bgen", 4) != 0) {
        LOGGER.e(0, "bad magic number in the bgen file.");
    }

    int32_t skip_byte = (int32_t)len_header - 20;
    if (skip_byte > 0) {
        fseek(h_bgen, skip_byte, SEEK_CUR);
    } else if (skip_byte < 0) {
        LOGGER.e(0, "unusual header length - might be an invalid bgen file.");
    }

    uint32_t flags = read1Byte<uint32_t>(h_bgen);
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
    param.rawCountSNP = n_variants_total;
    param.rawCountSample = n_sample;
    param.compressFormat = compress_block;
    param.posGenoDataStart = start_data_block;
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
    MarkerParam markerParam = getBgenMarkerParam(h_bgen, outputs);
    LOGGER << outputs << std::endl;
    const int num_indexed_variants = static_cast<int>(markerParam.rawCountSNP);
    if (num_indexed_variants != n_variants_total_index) {
        LOGGER.e(0, "bad index file, the indexed SNPs are different from those in the bgen file."
                    "\nTry to regenerate the index by " +
                        prompt_index + ".");
    }
    markerParams.push_back(markerParam);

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
        num_marker = chr.size();
        sqlite3_close(db);
        fclose(h_bgen);
        return;
    }
    int cur_total_num_variants = chr.size() + n_variants;
    chr.reserve(cur_total_num_variants);
    name.reserve(cur_total_num_variants);
    gd.reserve(cur_total_num_variants);
    pd.reserve(cur_total_num_variants);
    a1.reserve(cur_total_num_variants);
    a2.reserve(cur_total_num_variants);
    a_rev_.reserve(cur_total_num_variants);
    byte_start.reserve(cur_total_num_variants);
    byte_size.reserve(cur_total_num_variants);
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
                chr_item = chr_maps.at(snp_chr);
            } catch (std::out_of_range&) {
                count_chr_error++;
                keep_snp = false;
            }
        }

        if (chr_item < options_i["start_chr"] || chr_item > options_i["end_chr"]) {
            count_chr_error++;
            keep_snp = false;
        }
        if (keep_snp) {
            chr.push_back(chr_item);
            name.push_back(RCSTR(sqlite3_column_text(stmt, 2)));
            gd.push_back(0);
            pd.push_back(sqlite3_column_int(stmt, 1));
            std::string snp_a1 = RCSTR(sqlite3_column_text(stmt, 3));
            std::string snp_a2 = RCSTR(sqlite3_column_text(stmt, 4));
            std::transform(snp_a1.begin(), snp_a1.end(), snp_a1.begin(), toupper);
            std::transform(snp_a2.begin(), snp_a2.end(), snp_a2.begin(), toupper);
            a1.push_back(snp_a1);
            a2.push_back(snp_a2);

            a_rev_.push_back(false);
            byte_start.push_back(sqlite3_column_int64(stmt, 5));
            uint64_t cur_size = sqlite3_column_int64(stmt, 6);
            byte_size.push_back(cur_size);
            if (maxGeno1ByteSize < cur_size) {
                maxGeno1ByteSize = cur_size;
            }
        }
    }

    if (rc != SQLITE_DONE) {
        LOGGER.e(0, std::string(sqlite3_errmsg(db)) + "\nbad index file. You may regenerate it by " + prompt_index + ".");
    }

    sqlite3_finalize(stmt);
    sqlite3_close(db);
    num_marker = cur_total_num_variants - count_chr_error;
    int num_var_added = n_variants - count_chr_error;

    // check the first and last SNPs
    if (num_var_added > 0) {
        int index1 = chr.size() - num_var_added;
        int index2 = index1 + num_var_added - 1;
        uint64_t pos1 = byte_start[index1];
        uint64_t pos2 = byte_start[index2];
        MarkerInfo m1 = extractBgenMarkerInfo(h_bgen, pos1);
        MarkerInfo m2 = extractBgenMarkerInfo(h_bgen, pos2);
        std::vector<std::string> allele1 = {a1[index1], a2[index1]};
        std::vector<std::string> allele2 = {a1[index2], a2[index2]};
        bool success;
        if (mapCHR(m1.chr, success) != chr[index1] || m1.name != name[index1] || m1.pd != pd[index1] || m1.alleles != allele1) {
            LOGGER.e(0, "the first variant in the bgen file is not consistent with that in the index file."
                        "\nTry to regenerate the index by " +
                            prompt_index + ".");
        }

        if (mapCHR(m2.chr, success) != chr[index2] || m2.name != name[index2] || m2.pd != pd[index2] || m2.alleles != allele2) {
            LOGGER.e(0, "the variants in bgen file aren't consistent with those in the index file."
                        "\nTry to regenerate the index by " +
                            prompt_index + ".");
        }
    }

    fclose(h_bgen);

    if (count_chr_error > 0) {
        LOGGER << count_chr_error << " SNPs excluded due to filtering of chromosomes. " << std::endl;
    }

    LOGGER << "Total SNPs included: " << num_var_added << "/" << num_marker << "." << std::endl;
}

uint64_t Marker::getMaxGenoMarkerUptrSize() const {
    int suptr = sizeof(uintptr_t);
    return (maxGeno1ByteSize + suptr - 1) / suptr;
}

MarkerInfo Marker::extractBgenMarkerInfo(FILE* h_bgen, uint64_t& pos) {
    fseek(h_bgen, pos, SEEK_SET);
    auto Lid = read1Byte<uint16_t>(h_bgen);
    fseek(h_bgen, Lid, SEEK_CUR);

    auto len_rs = read1Byte<uint16_t>(h_bgen);
    std::unique_ptr<char[]> rsid(new char[len_rs + 1]());
    readBytes(h_bgen, len_rs, rsid.get());

    auto len_chr = read1Byte<uint16_t>(h_bgen);
    std::unique_ptr<char[]> snp_chr(new char[len_chr + 1]());

    readBytes(h_bgen, len_chr, snp_chr.get());

    std::string chr(snp_chr.get());

    auto snp_pos = read1Byte<uint32_t>(h_bgen);

    auto n_alleles = read1Byte<uint16_t>(h_bgen);
    std::vector<std::string> alleles;
    for (int i = 0; i < n_alleles; i++) {
        auto len_a1 = read1Byte<uint32_t>(h_bgen);
        std::unique_ptr<char[]> snp_a1(new char[len_a1 + 1]());
        readBytes(h_bgen, len_a1, snp_a1.get());
        std::transform(snp_a1.get(), snp_a1.get() + len_a1, snp_a1.get(), toupper);
        alleles.emplace_back(snp_a1.get());
    }

    uint64_t snp_start = ftell(h_bgen);

    MarkerInfo markerInfo;
    markerInfo.chr = chr;
    markerInfo.name = std::string(rsid.get());
    markerInfo.pd = snp_pos;
    markerInfo.alleles = alleles;
    markerInfo.a_rev = false;

    pos = snp_start; // set the position easy for seek

    return markerInfo;
}

MarkerParam Marker::getMarkerParams(int part_num) {
    const int num_marker_params = static_cast<int>(markerParams.size());
    if (part_num < num_marker_params) {
        return markerParams[part_num];
    } else {
        LOGGER.e(0, "the marker parameters are out of range.");
        return markerParams[0]; // dummy return
    }
}

uint8_t Marker::mapCHR(std::string chr_str, bool& success) {
    uint8_t chr_item = 0;
    bool keep_snp = true;
    try {
        chr_item = std::stoi(chr_str);
    } catch (std::invalid_argument&) {
        try {
            chr_item = chr_maps.at(chr_str);
        } catch (std::out_of_range&) {
            keep_snp = false;
        }
    }

    if (chr_item < options_i["start_chr"] || chr_item > options_i["end_chr"]) {
        keep_snp = false;
    }
    success = keep_snp;
    return chr_item;
}

uint32_t Marker::count_raw(int part) {
    if (part == -1) {
        return num_marker;
    } else {
        return raw_limits[part];
    }
}

uint32_t Marker::count_extract() {
    return index_extract.size();
}

std::vector<uint32_t>& Marker::get_extract_index() { // raw index
    return this->index_extract;
}

std::vector<uint32_t> Marker::get_extract_index_autosome() { // returns the index in keep list not raw
    uint8_t last_auto_chr = options_i["last_chr_autosome"] + 1;
    uint8_t xy_chr = options_i["last_chr_autosome"] + 3;
    std::vector<uint32_t> auto_index;
    const int num_extracted = static_cast<int>(index_extract.size());
    for (int i = 0; i < num_extracted; i++) {
        uint32_t curIndex = index_extract[i];
        if (chr[curIndex] < last_auto_chr || chr[curIndex] == xy_chr) {
            auto_index.push_back(i);
        }
    }
    return auto_index;
}

std::vector<uint32_t> Marker::get_extract_index_x() {
    uint8_t chrx = options_i["last_chr_autosome"] + 1;
    std::vector<uint32_t> auto_index;
    const int num_extracted = static_cast<int>(index_extract.size());
    for (int i = 0; i < num_extracted; i++) {
        uint32_t curIndex = index_extract[i];
        if (chr[curIndex] == chrx) {
            auto_index.push_back(i);
        }
    }
    return auto_index;
}

void Marker::extract_marker(std::vector<std::string> markers, bool isExtract) {
    std::vector<uint32_t> ori_index, marker_index;
    size_t numOriMarker = markers.size();
    sortUnique(markers);
    int numDup = numOriMarker - markers.size();
    if (numDup != 0) LOGGER.w(0, std::to_string(numDup) + " duplicated SNPs were ignored in the list.");

    commonIndicesSortedFirst(name, markers, ori_index, marker_index);
    std::vector<uint32_t> remain_index;
    if (isExtract) {
        std::set_intersection(index_extract.begin(), index_extract.end(),
                              ori_index.begin(), ori_index.end(),
                              std::back_inserter(remain_index));
    } else {
        std::set_difference(index_extract.begin(), index_extract.end(),
                            ori_index.begin(), ori_index.end(),
                            std::back_inserter(remain_index));
    }

    index_extract = remain_index;
    num_extract = index_extract.size();

    if (num_extract == 0) {
        LOGGER.e(0, "no SNP remains.");
    }

    LOGGER.i(0, std::string("After ") + (isExtract ? "extracting" : "excluding") + " SNP, " + std::to_string(num_extract) + " SNPs remain.");
}

void Marker::reset_exclude() {
    std::vector<uint32_t> whole_index(num_marker);
    std::iota(whole_index.begin(), whole_index.end(), 0);

    index_exclude.resize(whole_index.size() - index_extract.size());
    std::set_difference(whole_index.begin(), whole_index.end(), index_extract.begin(),
                        index_extract.end(), index_exclude.begin());
    num_exclude = index_exclude.size();
}

// didn't check whether in extracted list or not;
void Marker::keep_raw_index(const std::vector<uint32_t>& keep_index) {
    index_extract.resize(keep_index.size());
    index_extract = keep_index;

    num_extract = index_extract.size();
    if (num_extract == 0) {
        LOGGER.e(0, "no SNP remains.");
    }
    reset_exclude();
}

void Marker::keep_extracted_index(const std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> raw_index;
    raw_index.reserve(keep_index.size());
    for (auto index : keep_index) {
        raw_index.push_back(index_extract[index]);
    }
    std::sort(raw_index.begin(), raw_index.end());
    keep_raw_index(raw_index);
}

std::string Marker::get_marker(int rawindex, bool bflip) { // raw index
    std::string return_string = std::to_string(chr[rawindex]) + "\t" + name[rawindex] + "\t" +
                                std::to_string(pd[rawindex]) + "\t";
    if (a_rev_[rawindex] ^ bflip) {
        return return_string + a2[rawindex] + "\t" + a1[rawindex];
    } else {
        return return_string + a1[rawindex] + "\t" + a2[rawindex];
    }
}

std::string Marker::getMarkerStrExtract(int extractindex, bool bflip) { // extract index
    return get_marker(getRawIndex(extractindex), bflip);
}

uint32_t Marker::getRawIndex(uint32_t extractedIndex) {
    return index_extract[extractedIndex];
}

bool Marker::isEffecRev(uint32_t extractedIndex) {
    return a_rev_[index_extract[extractedIndex]];
}

bool Marker::isEffecRevRaw(uint32_t rawIndex) {
    return a_rev_[rawIndex];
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

void Marker::addOneFileOption(std::string key_store, std::string append_string, std::string key_name,
                              std::map<std::string, std::vector<std::string>> options_in) {
    if (options_in.find(key_name) != options_in.end()) {
        if (options_in[key_name].size() == 1) {
            options[key_store] = options_in[key_name][0] + append_string;
        } else if (options_in[key_name].size() > 1) {
            options[key_store] = options_in[key_name][0] + append_string;
            LOGGER.w(0, "Marker: multiple " + key_name + ", using the first one only");
        } else {
            LOGGER.e(0, "no " + key_name + " parameter found");
        }
        std::ifstream file(options[key_store].c_str());
        if (!file.good()) {
            LOGGER.e(0, key_name + " " + options[key_store] + " not found");
        }
        file.close();
    }
}

int Marker::registerOption(std::map<std::string, std::vector<std::string>>& options_in) {
    addOneFileOption("marker_file", ".bim", "--bfile", options_in);
    addOneFileOption("marker_file", "", "--bim", options_in);
    addOneFileOption("extract_file", "", "--extract", options_in);
    addOneFileOption("exclude_file", "", "--exclude", options_in);
    addOneFileOption("update_ref_allele_file", "", "--update-ref-allele", options_in);
    addOneFileOption("bgen_file", "", "--bgen", options_in);

    addOneFileOption("pvar_file", ".pvar", "--pfile", options_in);
    addOneFileOption("marker_file", ".bim", "--bpfile", options_in);

    addMFileListsOption("mbgen_file", ".bgen", "--mbgen", options_in, options);
    addMFileListsOption("m_pvar", ".pvar", "--mpfile", options_in, options);
    addMFileListsOption("m_file", ".bim", "--mbpfile", options_in, options);
    addMFileListsOption("m_file", ".bim", "--mbfile", options_in, options);

    if (options_in.find("--autosome-num") != options_in.end()) {
        if (options_in["--autosome-num"].size() == 1) {
            try {
                options_i["last_chr_autosome"] = std::stoi(options_in["--autosome-num"][0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "invalid autosome number: " + options_in["--autosome-num"][0]);
            }
        } else {
            LOGGER.e(0, "multiple values in --autosome-num are not supported currently");
        }
    }
    if (options_i.find("last_chr_autosome") == options_i.end()) {
        options_i["last_chr_autosome"] = 22;
    }
    // include the x y xy MT
    options_i["last_chr"] = options_i["last_chr_autosome"] + 4;
    if (options_i.find("start_chr") == options_i.end()) {
        options_i["start_chr"] = 0;
        options_i["end_chr"] = options_i["last_chr"];
    }

    bool filterChrFlag = false;

    static bool specifiedChrFlag = false;

    if (options_in.find("--autosome") != options_in.end()) {
        if (specifiedChrFlag) {
            if (options_i["start_chr"] < 1 || options_i["end_chr"] > options_i["last_chr_autosome"]) {
                LOGGER.e(0, "the chromosome number specified for --chr is not within the range for the autosomes (i.e., 1 to 22)");
            }
        } else {
            options_i["start_chr"] = 1;
            options_i["end_chr"] = options_i["last_chr_autosome"];
            filterChrFlag = true;
        }
    }

    if (options_in.find("--autosome-x-y") != options_in.end()) {
        if (filterChrFlag) {
            LOGGER.w(0, "One of the chromosome filtering criteria has been applied, which has been overridden by --autosome-x-y");
        }
        if (specifiedChrFlag) {
            if (options_i["start_chr"] < 1 || options_i["end_chr"] > options_i["last_chr_autosome"] + 2) {
                LOGGER.e(0, "The chromosome number specified for --chr is not within the range for the autosomes (i.e., 1 to 22)");
            }
        } else {
            options_i["start_chr"] = 1;
            options_i["end_chr"] = options_i["last_chr_autosome"] + 2;
            filterChrFlag = true;
        }
    }

    if (options_in.find("--chr") != options_in.end()) {
        specifiedChrFlag = true;
        if (filterChrFlag) {
            LOGGER.w(0, "One of the CHR filtering criteria has been applied, which has been overridden by --chr");
        }
        if (options_in["--chr"].size() == 1) {
            try {
                options_i["start_chr"] = std::stoi(options_in["--chr"][0]);
                options_i["end_chr"] = options_i["start_chr"];
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numeric value specified for --chr");
            }

        } else if (options_in["--chr"].size() == 2) {
            try {
                options_i["start_chr"] = std::stoi(options_in["--chr"][0]);
                options_i["end_chr"] = std::stoi(options_in["--chr"][1]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "non-numeric value specified for --chr");
            }
        } else {
            LOGGER.e(0, "multiple --chr flags are not supported currently");
        }

        if (options_i["start_chr"] < 0 || options_i["end_chr"] > options_i["last_chr"]) {
            LOGGER.e(0, "the value specified for --chr is out of the accepted range.");
        }
        filterChrFlag = true;
    }

    if (options_in.find("--chrx") != options_in.end()) {
        specifiedChrFlag = true;
        if (filterChrFlag) {
            LOGGER.w(0, "One of the CHR filtering criteria has been applied, which has been overridden by --chrx");
        }
        options_i["start_chr"] = options_i["last_chr_autosome"] + 1;
        options_i["end_chr"] = options_i["start_chr"];
        filterChrFlag = true;
    }

    return 0;
}

void Marker::processMain() {
    LOGGER.e(0, "marker has no main process this time.");
}
