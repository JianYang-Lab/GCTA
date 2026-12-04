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

#pragma once
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

struct MarkerInfo {
    std::string chr;
    std::string name;
    uint32_t pd;
    std::vector<std::string> alleles;
    bool a_rev;
};

struct MarkerParam {
    uint32_t rawCountSNP;
    uint32_t rawCountSample; // if unknown, 0;
    int compressFormat;      // -1, don't know;
    uint64_t posGenoDataStart;
};

class Marker {

  public:
    Marker();
    uint32_t count_raw(int part = -1);
    uint32_t count_extract();
    uint32_t getRawIndex(uint32_t extractedIndex);
    std::vector<uint32_t>& get_extract_index();         // return the raw index for autosome;
    std::vector<uint32_t> get_extract_index_autosome(); // return the extract index for autosome; //not raw index
    std::vector<uint32_t> get_extract_index_x();
    int getMIndex(uint32_t raw_index);
    void getStartPosSize(uint32_t raw_index, uint64_t& pos, uint64_t& size);
    bool isEffecRev(uint32_t extractedIndex);
    bool isEffecRevRaw(uint32_t rawIndex);
    std::string get_marker(int rawindex, bool bflip = false);
    std::string getMarkerStrExtract(int extractindex, bool bflip = false);
    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
    static MarkerInfo extractBgenMarkerInfo(FILE* h_bgen, uint64_t& pos);
    static MarkerParam getBgenMarkerParam(FILE* h_bgen, std::string& outputs);
    void extract_marker(std::vector<std::string> markers, bool isExtract);
    void reset_exclude();
    void keep_raw_index(const std::vector<uint32_t>& keep_index);
    void keep_extracted_index(const std::vector<uint32_t>& keep_index);
    // field_return holds zero-based columns to copy; a negative index selects the last non-empty column.
    void matchSNPListFile(std::string filename, int num_min_fields, const std::vector<int>& field_return, std::vector<std::string>& fields, std::vector<bool>& a_rev, bool update_a_rev = false);
    void save_marker(std::string filename);
    std::vector<uint32_t> getNextWindowIndex(uint32_t cur_marker_index, uint32_t window, bool& chr_ends, bool& isX, bool retRaw = true);
    uint32_t getNextSize(const std::vector<uint32_t>& rawRef, uint32_t curExtractIndex, uint32_t num, int& fileIndex, bool& chr_ends, uint8_t& isSexXY);
    uint32_t getNextWindowSize(uint32_t cur_marker_index, uint32_t window);

    MarkerParam getMarkerParams(int part_num);
    uint8_t mapCHR(std::string chr_str, bool& success);

    uint64_t getMaxGenoMarkerUptrSize() const;
    std::vector<std::pair<std::string, std::vector<uint32_t>>> read_gene(std::string gfile);

  private:
    std::vector<uint8_t> chr;
    std::vector<std::string> name;
    std::vector<float> gd;
    std::vector<uint32_t> pd;
    std::vector<std::string> a1;
    std::vector<std::string> a2;
    std::vector<bool> a_rev_; // effect allele;
    std::vector<uint64_t> byte_start;
    std::vector<uint64_t> byte_size;
    std::vector<uint32_t> raw_limits;

    // bgen
    uint64_t maxGeno1ByteSize = 0;

    std::vector<uint32_t> index_extract;
    std::vector<uint32_t> index_exclude;
    uint32_t num_marker;
    uint32_t num_extract;
    uint32_t num_exclude;

    void read_bim(std::string bim_file);
    void read_mbim(std::string bim_file);
    void read_mbgen(std::string mbgen_file);

    void read_pvar(std::string pvar_file);
    void read_mpvar(std::string mpvar_file);

    static std::map<std::string, std::string> options;
    static std::map<std::string, int> options_i;
    static void addOneFileOption(std::string key_store, std::string append_string, std::string key_name,
                                 std::map<std::string, std::vector<std::string>> options_in);
    std::vector<std::string> read_snplist(std::string snplist_file);
    void read_bgen_index(std::string bgen_file);
    std::map<std::string, uint8_t> chr_maps;
    std::vector<MarkerParam> markerParams;
};
