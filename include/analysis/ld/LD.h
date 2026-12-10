#pragma once
#include "data/individual/Geno.h"

#include "linalg/ExecutionContext.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

struct LDHeader {
    char magic_[3];       // ZLD
    uint8_t version_;     // 0: original version
    uint8_t value_type_;  // 0: r; 1: r2;
    uint8_t matrix_type_; // 0: triangular;  1: full
    uint32_t num_marker_;
    uint8_t compress_type_; // 0: zfp; 1: SZ
    uint8_t order_;         // 0: colMajor; 1: rowMajor;
    uint32_t window_;       // number of bp
    uint64_t file_size_;    // size of file in bytes;
    // reserve 256 bytes for further extension
    uint64_t marker_info_start_; // the start of marker = 256;
    // no marker info if ld_info_start_ == marker_info_start_
    uint64_t ld_info_start_; // the start of LD information
    // For check the data corrupted or not
    uint32_t header_crc_;   // the CRC of above bytes
    uint32_t resource_crc_; // the CRC from the 256 byte to end;
};

struct LDBlockInfo {
    uint32_t index_;
};

struct LDInfoStart {
    uint32_t start_index_; // marker index in the marker info or .gld.esi
    uint32_t num_marker_;
    // marker Index 50 seems reasonable 30K * 8 * 1024/1024  * 50 = 114MB
    uint32_t* num_rel_after_ = nullptr;  // how many marker relation saved; size = 1
    uint32_t* num_rel_before_ = nullptr; // how many marker before;
    uint64_t start_byte_;                // the byte of start
    uint64_t compress_size_;             // compressed size;
    uint64_t decompress_size_;           // decompressed size;
};

// Genotype columns (doubles) read by one loop_64block call. The windows of a
// batch are concatenated, and one window is never split, so a batch holds
// about this many bytes. The budget is small on purpose: the LD step reads a
// batch back right after it was decoded, so a batch that stays in the caches
// runs faster than a large one (4 MiB was the fastest of 256 KiB to 256 MiB
// with 10,000 samples). Tests lower the effective budget through
// LD::Options::batch_bytes_ to reach the batch boundaries with small inputs.
constexpr std::size_t LD_BATCH_BYTES = 4 * 1024 * 1024;

class LD {
  public:
    // Typed configuration of one LD matrix run: the full .zld output filename,
    // the integer window in kb (0 selects the whole chromosome) and the r^2
    // selector.
    struct Options {
        std::string output_file_;
        int window_kb_ = 1000;
        bool r2_ = false;
        gcta_linalg::ExecutionContext execution_context_;
        std::size_t batch_bytes_ = LD_BATCH_BYTES;
    };

    LD(Geno* initial_geno, const Options& options);
    ~LD();
    void run(Geno& geno, Marker& marker);
    static void process_main(const Options& options);

  private:
    void read_geno(uint64_t* genobuf, int num_marker);
    void calc_ld(const double* window_geno, int num_window_marker, const double* next_geno, int num_next_marker);

    Geno* geno_;
    uint32_t num_indi_ = 0;
    bool chr_ends_ = false;
    double* batch_buf_ = nullptr;
    uint64_t batch_offset_ = 0;
    uint32_t window_; // number of bp
    bool r2_;
    std::string output_file_;
    std::size_t batch_bytes_;
    uint32_t cur_process_marker_index_ = 0;
    gcta_linalg::ExecutionContext execution_context_;

    FILE* h_ld_ = nullptr;
};
