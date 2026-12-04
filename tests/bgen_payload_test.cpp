#include "individual/formats/BgenPayload.h"
#include "individual/formats/BgenVariant.h"

#include <zlib.h>
#include <zstd.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename T>
void append(std::vector<uint8_t>& output, const T& value) {
    const size_t offset = output.size();
    output.resize(offset + sizeof(T));
    std::memcpy(output.data() + offset, &value, sizeof(T));
}

std::vector<uint8_t> uncompressed_record(const std::vector<uint8_t>& payload) {
    std::vector<uint8_t> record;
    append(record, static_cast<uint32_t>(payload.size()));
    record.insert(record.end(), payload.begin(), payload.end());
    return record;
}

std::vector<uint8_t> compressed_record(const std::vector<uint8_t>& payload, const std::vector<uint8_t>& compressed) {
    std::vector<uint8_t> record;
    append(record, static_cast<uint32_t>(compressed.size() + sizeof(uint32_t)));
    append(record, static_cast<uint32_t>(payload.size()));
    record.insert(record.end(), compressed.begin(), compressed.end());
    return record;
}

std::vector<uint8_t> zlib_compress(const std::vector<uint8_t>& payload) {
    uLongf size = compressBound(payload.size());
    std::vector<uint8_t> compressed(size);
    if (compress2(compressed.data(), &size, payload.data(), payload.size(), Z_BEST_SPEED) != Z_OK) {
        return {};
    }
    compressed.resize(size);
    return compressed;
}

std::vector<uint8_t> zstd_compress(const std::vector<uint8_t>& payload) {
    std::vector<uint8_t> compressed(ZSTD_compressBound(payload.size()));
    const size_t size = ZSTD_compress(
        compressed.data(), compressed.size(), payload.data(), payload.size(), 3);
    if (ZSTD_isError(size)) return {};
    compressed.resize(size);
    return compressed;
}

bool check_contents(BgenPayload& payload, const std::vector<uint8_t>& expected) {
    return check(payload.size() == expected.size(), "payload size differs") &&
           check(std::equal(expected.begin(), expected.end(), payload.data()), "payload contents differ");
}

void append_text(std::vector<uint8_t>& output, const std::string& text) {
    output.insert(output.end(), text.begin(), text.end());
}

std::vector<uint8_t> variant_record(const std::vector<uint8_t>& payload, int compression) {
    std::vector<uint8_t> record;
    append(record, static_cast<uint16_t>(0));
    append(record, static_cast<uint16_t>(3));
    append_text(record, "rs1");
    append(record, static_cast<uint16_t>(1));
    append_text(record, "1");
    append(record, static_cast<uint32_t>(1000));
    append(record, static_cast<uint16_t>(2));
    append(record, static_cast<uint32_t>(1));
    append_text(record, "A");
    append(record, static_cast<uint32_t>(1));
    append_text(record, "G");
    const auto payload_record = compression == 0
                                    ? uncompressed_record(payload)
                                    : compressed_record(payload, zlib_compress(payload));
    record.insert(record.end(), payload_record.begin(), payload_record.end());
    return record;
}

std::vector<uint8_t> sample_payload(bool phased) {
    std::vector<uint8_t> payload;
    append(payload, static_cast<uint32_t>(3));
    append(payload, static_cast<uint16_t>(2));
    append(payload, static_cast<uint8_t>(2));
    append(payload, static_cast<uint8_t>(2));
    const std::vector<uint8_t> ploidy{2, 2, 0x82};
    payload.insert(payload.end(), ploidy.begin(), ploidy.end());
    append(payload, static_cast<uint8_t>(phased ? 1 : 0));
    append(payload, static_cast<uint8_t>(8));
    const std::vector<uint8_t> probabilities{0, 255, 255, 0, 128, 127};
    payload.insert(payload.end(), probabilities.begin(), probabilities.end());
    return payload;
}

bool check_variant(bool phased) {
    const auto payload = sample_payload(phased);
    const auto probabilities = std::vector<uint8_t>{0, 255, 255, 0, 128, 127};
    const auto ploidy = std::vector<uint8_t>{2, 2, 0x82};
    const auto record = variant_record(payload, phased ? 1 : 0);
    BgenVariant variant(phased ? 1 : 0, record.data(), "test SNP.", 3);
    BgenVariant moved = std::move(variant);
    if (!check(moved.samples() == 3, "variant sample count differs") ||
        !check(moved.phased() == phased, "variant phase differs") ||
        !check(moved.probability_bits() == 8, "variant probability width differs") ||
        !check(moved.probability_bytes() == probabilities.size(), "variant probability size differs") ||
        !check(std::equal(ploidy.begin(), ploidy.end(), moved.ploidy()), "variant ploidy differs") ||
        !check(std::equal(probabilities.begin(), probabilities.end(), moved.probabilities()), "variant probabilities differ")) {
        return false;
    }

    const BgenDosage first = moved.dosage_at(0);
    const BgenDosage second = moved.dosage_at(1);
    const BgenDosage third = moved.dosage_at(2);
    const uint64_t expected_values[] = {
        255, phased ? uint64_t{255} : uint64_t{510}, phased ? uint64_t{255} : uint64_t{383}};
    const uint32_t expected_fij[] = {
        0, phased ? uint32_t{0} : uint32_t{510}, phased ? uint32_t{32512} : uint32_t{256}};
    return check(first.value_ == expected_values[0] && second.value_ == expected_values[1] && third.value_ == expected_values[2],
                 "variant dosages differ") &&
           check(first.fij_ == expected_fij[0] && second.fij_ == expected_fij[1] && third.fij_ == expected_fij[2],
                 "variant dosage information differs");
}

#ifndef _WIN32
bool expect_fatal(const std::function<void()>& action, const std::string& diagnostic) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_bgen_error_" + std::to_string(getpid()) + "_" + std::to_string(case_index++) + ".log");
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork error-path test");
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout) || !freopen(path.c_str(), "w", stderr)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for error-path test");
    std::ifstream stream(path);
    const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    std::filesystem::remove(path);
    return check(WIFEXITED(status) && WEXITSTATUS(status) != 0, "invalid input was accepted") &&
           check(contents.find(diagnostic) != std::string::npos, ("error diagnostic differs: " + contents).c_str());
}
#endif

} // namespace

int main() {
    for (size_t size : {size_t(1), size_t(7), size_t(64), size_t(4096)}) {
        std::vector<uint8_t> expected(size);
        for (size_t index = 0; index < size; index++) expected[index] = static_cast<uint8_t>(index * 37 + 11);

        auto raw = uncompressed_record(expected);
        BgenPayload raw_payload(0, raw.data(), "test SNP.");
        if (!check(raw_payload.data() == raw.data() + sizeof(uint32_t), "uncompressed payload was copied") ||
            !check_contents(raw_payload, expected)) return 1;

        auto zlib = compressed_record(expected, zlib_compress(expected));
        BgenPayload zlib_payload(1, zlib.data(), "test SNP.");
        BgenPayload moved_zlib = std::move(zlib_payload);
        if (!check_contents(moved_zlib, expected)) return 1;

        auto zstd = compressed_record(expected, zstd_compress(expected));
        BgenPayload zstd_payload(2, zstd.data(), "test SNP.");
        BgenPayload moved_zstd = std::move(zstd_payload);
        if (!check_contents(moved_zstd, expected)) return 1;
    }

    const std::vector<uint8_t> empty;
    auto empty_record = uncompressed_record(empty);
    BgenPayload empty_payload(0, empty_record.data(), "empty SNP.");
    if (!check_contents(empty_payload, empty)) return 1;
    if (!check_variant(false) || !check_variant(true)) return 1;

#ifndef _WIN32
    const std::vector<uint8_t> expected{1, 2, 3, 4, 5};
    const auto zlib_record = compressed_record(expected, zlib_compress(expected));
    if (!expect_fatal([&] { BgenPayload payload(3, zlib_record.data(), "test SNP."); },
                      "unknown compress format in test SNP.")) return 1;
    auto wrong_zlib_size = zlib_record;
    const uint32_t wrong_size = expected.size() + 1;
    std::memcpy(wrong_zlib_size.data() + sizeof(uint32_t), &wrong_size, sizeof(wrong_size));
    if (!expect_fatal([&] { BgenPayload payload(1, wrong_zlib_size.data(), "test SNP."); },
                      "decompressing genotype data error in test SNP.")) return 1;

    const auto raw_record = uncompressed_record(expected);
    if (!expect_fatal([&] { BgenPayload payload(2, raw_record.data(), "test SNP."); },
                      "not compressed by zstd in test SNP.")) return 1;
    auto wrong_zstd_size = compressed_record(expected, zstd_compress(expected));
    std::memcpy(wrong_zstd_size.data() + sizeof(uint32_t), &wrong_size, sizeof(wrong_size));
    if (!expect_fatal([&] { BgenPayload payload(2, wrong_zstd_size.data(), "test SNP."); },
                      "size stated in the compressed file is different from test SNP.")) return 1;

    const auto valid_variant = variant_record(sample_payload(false), 0);
    if (!expect_fatal([&] { BgenVariant variant(0, valid_variant.data(), "test SNP.", 4); },
                      "inconsistent number of individuals in test SNP.")) return 1;
    auto multiple_alleles = sample_payload(false);
    multiple_alleles[4] = 3;
    const auto allele_record = variant_record(multiple_alleles, 0);
    if (!expect_fatal([&] { BgenVariant variant(0, allele_record.data(), "test SNP.", 3); },
                      "multi-allelic SNPs detected in test SNP.")) return 1;
    auto bad_ploidy = sample_payload(false);
    bad_ploidy[6] = 1;
    const auto ploidy_record = variant_record(bad_ploidy, 0);
    if (!expect_fatal([&] { BgenVariant variant(0, ploidy_record.data(), "test SNP.", 3); },
                      "multiploidy detected in test SNP.")) return 1;
#endif
    return 0;
}
