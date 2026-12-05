#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#ifdef __linux__
size_t open_file_count() {
    return std::distance(
        std::filesystem::directory_iterator("/proc/self/fd"),
        std::filesystem::directory_iterator());
}
#else
size_t open_file_count() {
    return 0;
}
#endif

bool check_layout(uint32_t sample_count) {
    constexpr uint32_t MARKER_COUNT = 2;
    const uint32_t bytes_per_marker = (sample_count + 3) / 4;
    const uint32_t words_per_marker = (bytes_per_marker + 7) / 8;
    std::vector<uint8_t> input(MARKER_COUNT * bytes_per_marker + 8 * sizeof(uint64_t));
    for (size_t index = 0; index < input.size(); index++) {
        input[index] = static_cast<uint8_t>(11 + 37 * index);
    }
    std::vector<uint64_t> keep((sample_count + 63) / 64, 0);
    for (uint32_t index = 0; index < sample_count; index++) {
        keep[index / 64] |= 1ULL << (index % 64);
    }
    std::vector<uint64_t> actual(MARKER_COUNT * words_per_marker, 0);
    std::vector<uint64_t> expected(MARKER_COUNT * words_per_marker, 0);
    for (uint32_t marker = 0; marker < MARKER_COUNT; marker++) {
        memcpy(
            reinterpret_cast<uint8_t*>(expected.data()) + marker * words_per_marker * sizeof(uint64_t),
            input.data() + marker * bytes_per_marker,
            bytes_per_marker);
    }
    Geno::move_geno(
        input.data(),
        keep.data(),
        sample_count,
        sample_count,
        MARKER_COUNT,
        actual.data());
    if (actual == expected) return true;
    std::cerr << "stale genotype layout for " << sample_count << " samples" << std::endl;
    return false;
}

std::vector<uint64_t> reference_subset_copy(
    const std::vector<uint8_t>& input,
    const std::vector<uint32_t>& keep_indices,
    uint32_t raw_sample_count,
    uint32_t marker_count) {
    const uint32_t input_bytes = (raw_sample_count + 3) / 4;
    const uint32_t output_bytes = (keep_indices.size() + 3) / 4;
    const uint32_t output_words = (output_bytes + 7) / 8;
    std::vector<uint64_t> expected(marker_count * output_words, 0);
    uint8_t* output = reinterpret_cast<uint8_t*>(expected.data());
    for (uint32_t marker = 0; marker < marker_count; marker++) {
        for (uint32_t output_index = 0; output_index < keep_indices.size(); output_index++) {
            const uint32_t input_index = keep_indices[output_index];
            const uint8_t code = (input[marker * input_bytes + input_index / 4] >> (2 * (input_index % 4))) & 3;
            const size_t output_offset = marker * output_words * sizeof(uint64_t) + output_index / 4;
            output[output_offset] |= code << (2 * (output_index % 4));
        }
    }
    return expected;
}

bool check_subset_copy(
    const std::string& name,
    uint32_t raw_sample_count,
    const std::vector<uint32_t>& keep_indices,
    uint32_t marker_count) {
    const uint32_t input_bytes = (raw_sample_count + 3) / 4;
    const uint32_t output_bytes = (keep_indices.size() + 3) / 4;
    const uint32_t output_words = (output_bytes + 7) / 8;
    std::vector<uint8_t> input(marker_count * input_bytes);
    for (size_t index = 0; index < input.size(); index++) {
        input[index] = static_cast<uint8_t>(0x5b + 73 * index);
    }
    std::vector<uint64_t> keep_mask((raw_sample_count + 63) / 64, 0);
    for (uint32_t index : keep_indices) {
        keep_mask[index / 64] |= 1ULL << (index % 64);
    }
    std::vector<uint64_t> actual(marker_count * output_words, 0x9e3779b97f4a7c15ULL);
    const std::vector<uint64_t> expected = reference_subset_copy(
        input, keep_indices, raw_sample_count, marker_count);
    Geno::move_geno(
        input.data(),
        keep_mask.data(),
        raw_sample_count,
        keep_indices.size(),
        marker_count,
        actual.data());
    if (actual == expected) return true;
    std::cerr << "move_geno subset mismatch: " << name << std::endl;
    for (size_t index = 0; index < actual.size(); index++) {
        if (actual[index] != expected[index]) {
            std::cerr << "word " << index << ": " << actual[index]
                      << " != " << expected[index] << std::endl;
        }
    }
    return false;
}

bool check_subset_edges() {
    bool passed = true;
    passed = check_subset_copy(
                 "sparse_byte_and_word_boundaries",
                 70,
                 {0, 1, 3, 4, 7, 8, 15, 16, 31, 32, 33, 34, 63, 64, 65, 69},
                 7) &&
             passed;
    passed = check_subset_copy(
                 "sparse_partial_output_word",
                 39,
                 {2, 5, 6, 11, 17, 30, 35, 38},
                 5) &&
             passed;

    std::vector<uint32_t> keep_indices;
    for (uint32_t index = 0; index < 65; index++) {
        if (index != 31 && index != 32) keep_indices.push_back(index);
    }
    passed = check_subset_copy("dense_output_word_boundaries", 65, keep_indices, 4) && passed;

    keep_indices.clear();
    for (uint32_t index = 0; index < 37; index++) {
        keep_indices.push_back(index);
    }
    passed = check_subset_copy("all_keep_unaligned", 37, keep_indices, 3) && passed;
    return passed;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    if (!check_layout(8) || !check_layout(16) || !check_layout(40)) return 1;
    if (!check_subset_edges()) return 1;

    Pheno::InputOptions pheno_input;
    pheno_input.bfile_ = argv[1];
    Pheno::configure_input(pheno_input);
    Marker::InputOptions marker_input;
    marker_input.bfile_ = argv[1];
    Marker::configure_input(marker_input);
    Geno::InputOptions geno_input;
    geno_input.bfile_ = argv[1];
    Geno::configure_input(geno_input);
    // make-bed equivalent output state: the typed snapshot save_bed()/
    // close_out() write through each round.
    Geno::Options geno_options;
    geno_options.bed_file_ = std::string(argv[1]) + ".bed";
    geno_options.out_ = "geno_lifecycle";

    const size_t initial_files = open_file_count();
    for (int round = 0; round < 4; round++) {
        std::vector<uint64_t> packed;
        size_t genotype_bytes = 0;
        {
            Pheno pheno;
            Marker marker;
            Geno geno(&pheno, &marker, geno_options);
            geno.init_keep();
            packed.assign((pheno.count_keep() + 31) / 32, 0x0123456789abcdefULL + round);
            genotype_bytes = (pheno.count_keep() + 3) / 4;
            geno.save_bed(packed.data(), 1);
            geno.close_out();
        }
        std::ifstream stream("geno_lifecycle.bed", std::ios::binary);
        const std::string written((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
        const std::string header("\x6c\x1b\x01", 3);
        if (written.size() != genotype_bytes + 3 || written.compare(0, 3, header) != 0 ||
            memcmp(written.data() + 3, packed.data(), genotype_bytes) != 0) {
            std::cerr << "repeated BED output reused stale file state" << std::endl;
            return 1;
        }
    }
    const size_t final_files = open_file_count();
    if (final_files != initial_files) {
        std::cerr << "genotype file handles leaked: " << initial_files
                  << " before, " << final_files << " after" << std::endl;
        return 1;
    }
    return 0;
}
