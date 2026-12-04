/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: read and process genotype of plink format in block way.

   Depends on the class of marker and phenotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include "individual/Marker.h"
#include "individual/Pheno.h"

#include "infra/AsyncBuffer.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

struct GenoBufItem {
    // in
    uint32_t extractedMarkerIndex; // for allele lookup

    // out
    bool valid;
    std::vector<double> geno;
    std::vector<uintptr_t> missing;
    double af;
    double mean;
    double sd; // std^2
    double info;
    uint32_t nValidN;
    uint32_t nValidAllele;
};

class Geno {
  public:
    static constexpr int MARKERS_PER_BLOCK = 120;

    Geno(Pheno* initial_pheno, Marker* initial_marker);
    ~Geno();
    void loop_64block(const std::vector<uint32_t>& raw_marker_index, std::vector<std::function<void(uint64_t* genobuf, int num_marker)>> callbacks = std::vector<std::function<void(uint64_t* genobuf, int num_marker)>>(), bool showLog = true);
    void freq64(uint64_t* genobuf, int num_marker);
    void save_bed(uint64_t* genobuf, int num_marker);
    void sum_geno_x(uint64_t* genobuf, int num_marker);
    void closeOut();
    void init_keep();
    void freq64_x(uint64_t* genobuf, int num_marker);
    void resetFreq();
    void resetLoop();
    void setMAF(double val);
    void setMaxMAF(double val);
    void setFilterInfo(double val);
    void setFilterMiss(double val);
    double getFilterInfo() const;
    double getMAF() const;
    double getFilterMiss() const;

    void makeMarkerX(uint64_t* genobuf, int cur_marker, double* genotype_values, bool center, bool std, uint32_t num_sample = 0);
    static void move_geno(uint8_t* raw_genobuf, uint64_t* keep_list, uint32_t num_raw_sample,
                          uint32_t num_keep_sample, uint32_t num_marker, uint64_t* geno_buf);
    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
    bool filterMAF();
    static void setSexMode();

    // new loop subset manner
    void preGenoDouble(int numMarkerBuf, bool newMakeGeno, bool newGenoCenter, bool newGenoStd, bool newMakeMiss);
    void getGenoDouble(uintptr_t* genobuf, int bufIndex, GenoBufItem* gbuf);
    void endGenoDouble();

    void loopDouble(const std::vector<uint32_t>& extractIndex, int numMarkerBuf, bool newMakeGeno, bool newGenoCenter, bool newGenoStd, bool newMakeMiss, std::vector<std::function<void(uintptr_t* genobuf, const std::vector<uint32_t>& exIndex)>> callbacks = std::vector<std::function<void(uintptr_t* genobuf, const std::vector<uint32_t>& exIndex)>>(), bool showLog = true);

    bool getGenoHasInfo() const;

    void setGRMMode(bool grm, bool dominace);

  private:
    Pheno* pheno;
    Marker* marker;
    FILE* hOut = nullptr;
    int64_t num_byte_per_marker;
    int64_t num_byte_buffer;
    int num_finished_markers = 0;
    int num_marker_freq = 0;
    bool bFreqFiltered = false;
    AsyncBuffer<uint8_t>* asyncBuffer = nullptr;

    std::vector<double> AFA1;
    std::vector<uint32_t> countMarkers;
    uint32_t total_markers;

    static std::map<std::string, std::string> options;
    static std::map<std::string, double> options_d;
    static std::vector<std::string> processFunctions;
    static void addOneFileOption(std::string key_store, std::string append_string, std::string key_name,
                                 std::map<std::string, std::vector<std::string>> options_in);

    void read_bed(const std::vector<uint32_t>& raw_marker_index);

    void init_af(std::string alleleFileName);
    void init_async_buffer();
    uint64_t num_item_1geno;
    uint64_t num_raw_sample;
    uint64_t num_keep_sample;
    uint64_t num_byte_keep_geno1;
    uint64_t num_male_keep_sample;
    uint64_t num_item_geno_buffer;
    uint64_t* keep_mask = nullptr;
    uint64_t* keep_male_mask = nullptr;
    bool isX;
    void bgen2bed(const std::vector<uint32_t>& raw_marker_index);

    friend class LD;

    // seq read start;
    std::string genoFormat = "";
    std::vector<std::string> geno_files;
    std::vector<FILE*> gFiles;
    std::vector<int> compressFormats;
    std::vector<uint32_t> rawCountSamples;
    std::vector<uint32_t> rawCountSNPs;
    std::vector<uint32_t> sampleKeepIndex;

    bool bHasPreAF = false;
    int numMarkerBlock;

    double min_maf = 0.0;
    double max_maf = 0.5;
    double dFilterInfo = 0;
    double dFilterMiss = 0; // 1 - missingrate
    void deterFilterMAF() const;

    void openGFiles();
    void closeGFiles();

    // TODO:  X chromosome not work

    /**** for subset reading ****
     * ****/

    using PreGenoDoubleFunc = void (Geno::*)();
    using PreGenoDoubleFuncs = std::unordered_map<std::string, PreGenoDoubleFunc>;

    using GetGenoDoubleFunc = void (Geno::*)(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    using GetGenoDoubleFuncs = std::unordered_map<std::string, GetGenoDoubleFunc>;

    using EndGenoDoubleFunc = void (Geno::*)(void);
    using EndGenoDoubleFuncs = std::unordered_map<std::string, EndGenoDoubleFunc>;

    using ReadGenoFunc = void (Geno::*)(const std::vector<uint32_t>& extractIndex);
    using ReadGenoFuncs = std::unordered_map<std::string, ReadGenoFunc>;

    PreGenoDoubleFuncs preGenoDoubleFuncs;
    GetGenoDoubleFuncs getGenoDoubleFuncs;
    EndGenoDoubleFuncs endGenoDoubleFuncs;
    ReadGenoFuncs readGenoFuncs;

    void readGeno(const std::vector<uint32_t>& extractIndex);

    bool hasInfo = false;
    AsyncBuffer<uintptr_t>* asyncBuf64 = nullptr;

    bool bMakeGeno;
    bool bGenoCenter;
    bool bGenoStd;
    bool bMakeMiss;
    bool bGRM = false;
    bool bGRMDom = false;
    int iGRMdc = -1; // 0 no male dosage comp; 1 full comp; //default value shall be -1, equal variance
    int iDC = 1;
    bool f_std = false;
    void setMaleWeight(double& weight, bool& needWeight) const; // set the male weight by bGRM, dc specity

    int curBufferIndex;
    std::vector<int> numMarkersReadBlocks;
    std::vector<uint8_t> isMarkersSexXYs;
    std::vector<int> fileIndexBuf;
    std::vector<int32_t> baseIndexLookup;

    // BED format;
    void pre_geno_double_bed();
    void get_geno_double_bed(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_bed();
    void read_geno_bed(const std::vector<uint32_t>& extractIndex);
    // BGEN format;
    void pre_geno_double_bgen();
    void get_geno_double_bgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_bgen();
    void read_geno_bgen(const std::vector<uint32_t>& extractIndex);
    // PGEN format;
    void pre_geno_double_pgen();
    void get_geno_double_pgen(uintptr_t* genobuf, int idx, GenoBufItem* gbuf);
    void end_geno_double_pgen();
    void read_geno_pgen(const std::vector<uint32_t>& extractIndex);

    // BED
    int bedRawGenoBuf1PtrSize; // how many 64bit geno of raw sample save
    int maskPtrSize;
    int missPtrSize;
    uint32_t rawSampleCT;
    uint32_t keepSampleCT;

    uintptr_t* keepMaskPtr = nullptr;
    uintptr_t* keepMaskInterPtr = nullptr;

    uint32_t keepMaleSampleCT;

    std::vector<uint32_t> keepSexIndex; // in the raw index of fam
    uintptr_t* sexMaskPtr = nullptr;
    uintptr_t* sexMaskInterPtr = nullptr;

    std::vector<uint32_t> keepMaleIndex; // in raw index of fam
    std::vector<uint32_t> keepMaleExtractIndex;
    uintptr_t* maleMaskPtr = nullptr;
    uintptr_t* maleMaskInterPtr = nullptr;

    // BGEN
    int bgenRawGenoBuf1PtrSize;

    // PGEN
    int pgenGenoBuf1PtrSize;
    int pgenGenoPtrSize;
    int pgenDosagePresentPtrSize;
    int pgenDosageMainPtrSize;

    std::ofstream osOut;
    std::vector<char> osBuf;
    uint32_t numMarkerOutput = 0;

    // main funcs
    void processRecodet();
    bool bRecodeSaveMiss = false;
    void recode_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);

    void processFreq();
    void freq_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
};
