#include "data/individual/formats/BgenPayload.h"
#include "data/individual/formats/BgenVariant.h"

#include <zlib.h>
#include <zstd.h>

#include <algorithm>
#include <climits>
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
    BgenVariant variant(phased ? 1 : 0, record.data(), record.size(), "test SNP.", 3);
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

// Independent dosage fixture: packs the chosen probabilities LSB-first the way
// the BGEN format stores them and derives expected dosages directly from those
// values, never by decoding bytes with dosage_at.
struct DosageFixture {
    std::vector<uint8_t> payload;
    std::vector<uint8_t> probabilities;
    std::vector<BgenDosage> dosages;
};

DosageFixture dosage_fixture(uint8_t bits, bool phased, const std::vector<std::pair<uint32_t, uint32_t>>& probabilities) {
    DosageFixture fixture;
    append(fixture.payload, static_cast<uint32_t>(probabilities.size()));
    append(fixture.payload, static_cast<uint16_t>(2));
    append(fixture.payload, static_cast<uint8_t>(2));
    append(fixture.payload, static_cast<uint8_t>(2));
    for (size_t index = 0; index < probabilities.size(); index++) append(fixture.payload, static_cast<uint8_t>(2));
    append(fixture.payload, static_cast<uint8_t>(phased ? 1 : 0));
    append(fixture.payload, static_cast<uint8_t>(bits));
    fixture.probabilities.assign((2 * probabilities.size() * bits + CHAR_BIT - 1) / CHAR_BIT, 0);
    size_t bit_position = 0;
    for (const auto& pair : probabilities) {
        for (const uint32_t value : {pair.first, pair.second}) {
            for (uint8_t bit = 0; bit < bits; bit++) {
                if ((value >> bit) & 1u) {
                    fixture.probabilities[bit_position / CHAR_BIT] |=
                        static_cast<uint8_t>(1u << (bit_position % CHAR_BIT));
                }
                bit_position++;
            }
        }
    }
    fixture.payload.insert(
        fixture.payload.end(), fixture.probabilities.begin(), fixture.probabilities.end());
    for (const auto& pair : probabilities) {
        const uint32_t prob1 = pair.first;
        const uint32_t prob2 = pair.second;
        if (phased) {
            fixture.dosages.push_back({prob1 + prob2, 2u * prob1 * prob2});
        } else {
            fixture.dosages.push_back({2u * prob1 + prob2, 2u * prob1});
        }
    }
    return fixture;
}

bool check_dosages(uint8_t bits, bool phased, const std::vector<std::pair<uint32_t, uint32_t>>& probabilities,
                   int compression, std::vector<BgenDosage>& observed) {
    const DosageFixture fixture = dosage_fixture(bits, phased, probabilities);
    const auto record = variant_record(fixture.payload, compression);
    BgenVariant variant(compression, record.data(), record.size(), "test SNP.", static_cast<uint32_t>(probabilities.size()));
    if (!check(variant.samples() == probabilities.size(), "dosage fixture sample count differs") ||
        !check(variant.probability_bits() == bits, "dosage fixture probability width differs") ||
        !check(variant.probability_bytes() == fixture.probabilities.size(), "dosage fixture probability size differs") ||
        !check(std::equal(fixture.probabilities.begin(), fixture.probabilities.end(), variant.probabilities()),
               "dosage fixture probabilities differ")) {
        return false;
    }

    observed.clear();
    for (uint32_t sample = 0; sample < probabilities.size(); sample++) {
        const BgenDosage dosage = variant.dosage_at(sample);
        const BgenDosage expected = fixture.dosages[sample];
        if (!check(dosage.value_ == expected.value_ && dosage.fij_ == expected.fij_,
                   ("dosage differs from the fixture expectation at sample " + std::to_string(sample)).c_str())) {
            return false;
        }
        observed.push_back(dosage);
    }
    return true;
}

bool check_unaligned_dosages() {
    // Five-bit probabilities: every pair spans 10 bits, so samples 1..3 and 5..6
    // start mid-byte and the last pair ends exactly at the buffer end.
    const std::vector<std::pair<uint32_t, uint32_t>> probabilities{
        {31, 0}, {0, 31}, {31, 31}, {17, 5}, {5, 17}, {1, 2}, {31, 31}};
    std::vector<BgenDosage> observed;
    if (!check_dosages(5, false, probabilities, 1, observed)) return false;
    return check(observed[0].value_ == 62 && observed[0].fij_ == 62 &&
                     observed[5].value_ == 4 && observed[5].fij_ == 2 &&
                     observed[6].value_ == 93 && observed[6].fij_ == 62,
                 "hand-computed unaligned dosage anchors differ");
}

bool check_wide_dosages() {
    // 32-bit probabilities: every pair spans a full 64-bit word; values with the
    // top bits set check the width-32 mask and reading through the last byte.
    const std::vector<std::pair<uint32_t, uint32_t>> probabilities{
        {1, 2}, {0x80000000u, 0}, {0x40000000u, 0x20000001u}, {0xFFFFFFFFu, 0x80000000u}, {0x12345678u, 0x9ABCDEF0u}};
    std::vector<BgenDosage> observed;
    if (!check_dosages(32, true, probabilities, 0, observed)) return false;
    return check(observed[0].value_ == 3 && observed[0].fij_ == 4 &&
                     observed[1].value_ == 0x80000000u && observed[1].fij_ == 0 &&
                     observed[2].value_ == 0x60000001u && observed[2].fij_ == 0x80000000u &&
                     observed[3].value_ == 0x7FFFFFFFu && observed[3].fij_ == 0,
                 "hand-computed wide dosage anchors differ");
}

bool check_dosage_widths() {
    // Every width 1..32 in both phases, reading every sample including the last:
    // the trailing pair ends at probability_bytes() exactly, so any past-the-end
    // load shows up under sanitizers.
    for (uint8_t bits = 1; bits <= 32; bits++) {
        const uint32_t max_probability = bits >= 32 ? 0xFFFFFFFFu : ((1u << bits) - 1u);
        std::vector<std::pair<uint32_t, uint32_t>> probabilities;
        probabilities.reserve(9);
        for (uint32_t sample = 0; sample < 9; sample++) {
            uint32_t prob1 = (2654435761u * (sample + 3) + (bits << 8)) & max_probability;
            uint32_t prob2 = (0x9E3779B9u * (sample * 7 + 1) + bits) & max_probability;
            if (sample == 4 || sample == 8) {
                prob1 = max_probability;
                prob2 = max_probability;
            } else if (sample == 0) {
                prob2 = 0;
            }
            probabilities.push_back({prob1, prob2});
        }
        std::vector<BgenDosage> observed;
        if (!check_dosages(bits, false, probabilities, 0, observed)) return false;
        if (!check_dosages(bits, true, probabilities, bits % 3 == 0 ? 1 : 0, observed)) return false;
    }
    return true;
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

// Truncated records must be rejected from their sizes alone. The buffers are
// sized exactly, so an out-of-bounds read would also trip the sanitizer gate.
bool check_truncated_records() {
    const std::vector<uint8_t> expected{1, 2, 3, 4, 5};
    const auto raw_record = uncompressed_record(expected);
    if (!expect_fatal([&] { BgenPayload payload(0, raw_record.data(), 2, "test SNP."); },
                      "truncated genotype data in test SNP.")) return false;

    auto short_raw = raw_record;
    short_raw.resize(short_raw.size() - 2);
    if (!expect_fatal([&] { BgenPayload payload(0, short_raw.data(), short_raw.size(), "test SNP."); },
                      "truncated genotype data in test SNP.")) return false;

    // A compressed record states at least the four-byte decompressed size; the
    // old subtraction would have underflowed here.
    const std::vector<uint8_t> short_length{2, 0, 0, 0, 1, 2};
    if (!expect_fatal([&] { BgenPayload payload(1, short_length.data(), short_length.size(), "test SNP."); },
                      "truncated genotype data in test SNP.")) return false;

    auto short_zlib = compressed_record(expected, zlib_compress(expected));
    short_zlib.resize(short_zlib.size() - 2);
    if (!expect_fatal([&] { BgenPayload payload(1, short_zlib.data(), short_zlib.size(), "test SNP."); },
                      "truncated genotype data in test SNP.")) return false;

    const auto valid_variant = variant_record(sample_payload(false), 0);
    // Inside the first length field, its text, the position, the allele count,
    // an allele size and the last allele string.
    for (const std::size_t bytes :
         {std::size_t{1}, std::size_t{4}, std::size_t{12}, std::size_t{15}, std::size_t{17}, std::size_t{25}}) {
        if (!expect_fatal(
                [&] { BgenVariant variant(0, valid_variant.data(), bytes, "test SNP.", 3); },
                "truncated variant header in test SNP.")) {
            return false;
        }
    }

    const std::vector<uint8_t> short_payload(4, 0);
    const auto short_payload_record = variant_record(short_payload, 0);
    if (!expect_fatal(
            [&] { BgenVariant variant(0, short_payload_record.data(), short_payload_record.size(), "test SNP.", 3); },
            "truncated variant payload in test SNP.")) return false;

    auto missing_probability_header = sample_payload(false);
    missing_probability_header.resize(12);
    const auto missing_header_record = variant_record(missing_probability_header, 0);
    if (!expect_fatal(
            [&] { BgenVariant variant(0, missing_header_record.data(), missing_header_record.size(), "test SNP.", 3); },
            "truncated variant payload in test SNP.")) return false;

    auto missing_probabilities = sample_payload(false);
    missing_probabilities.resize(13);
    const auto missing_probabilities_record = variant_record(missing_probabilities, 0);
    if (!expect_fatal(
            [&] { BgenVariant variant(0, missing_probabilities_record.data(), missing_probabilities_record.size(), "test SNP.", 3); },
            "truncated probability data in test SNP.")) return false;

    for (const uint8_t bits : {uint8_t{0}, uint8_t{33}}) {
        auto invalid_bits = sample_payload(false);
        invalid_bits[12] = bits;
        const auto invalid_bits_record = variant_record(invalid_bits, 0);
        if (!expect_fatal(
                [&] { BgenVariant variant(0, invalid_bits_record.data(), invalid_bits_record.size(), "test SNP.", 3); },
                "unsupported probability bits in test SNP.")) {
            return false;
        }
    }
    return true;
}
#endif

} // namespace

int main() {
    for (size_t size : {size_t(1), size_t(7), size_t(64), size_t(4096)}) {
        std::vector<uint8_t> expected(size);
        for (size_t index = 0; index < size; index++) expected[index] = static_cast<uint8_t>(index * 37 + 11);

        auto raw = uncompressed_record(expected);
        BgenPayload raw_payload(0, raw.data(), raw.size(), "test SNP.");
        if (!check(raw_payload.data() == raw.data() + sizeof(uint32_t), "uncompressed payload was copied") ||
            !check_contents(raw_payload, expected)) return 1;

        auto zlib = compressed_record(expected, zlib_compress(expected));
        BgenPayload zlib_payload(1, zlib.data(), zlib.size(), "test SNP.");
        BgenPayload moved_zlib = std::move(zlib_payload);
        if (!check_contents(moved_zlib, expected)) return 1;

        auto zstd = compressed_record(expected, zstd_compress(expected));
        BgenPayload zstd_payload(2, zstd.data(), zstd.size(), "test SNP.");
        BgenPayload moved_zstd = std::move(zstd_payload);
        if (!check_contents(moved_zstd, expected)) return 1;
    }

    const std::vector<uint8_t> empty;
    auto empty_record = uncompressed_record(empty);
    BgenPayload empty_payload(0, empty_record.data(), empty_record.size(), "empty SNP.");
    if (!check_contents(empty_payload, empty)) return 1;
    if (!check_variant(false) || !check_variant(true)) return 1;
    if (!check_unaligned_dosages()) return 1;
    if (!check_wide_dosages()) return 1;
    if (!check_dosage_widths()) return 1;

#ifndef _WIN32
    const std::vector<uint8_t> expected{1, 2, 3, 4, 5};
    const auto zlib_record = compressed_record(expected, zlib_compress(expected));
    if (!expect_fatal([&] { BgenPayload payload(3, zlib_record.data(), zlib_record.size(), "test SNP."); },
                      "unknown compress format in test SNP.")) return 1;
    auto wrong_zlib_size = zlib_record;
    const uint32_t wrong_size = expected.size() + 1;
    std::memcpy(wrong_zlib_size.data() + sizeof(uint32_t), &wrong_size, sizeof(wrong_size));
    if (!expect_fatal([&] { BgenPayload payload(1, wrong_zlib_size.data(), wrong_zlib_size.size(), "test SNP."); },
                      "decompressing genotype data error in test SNP.")) return 1;

    const auto raw_record = uncompressed_record(expected);
    if (!expect_fatal([&] { BgenPayload payload(2, raw_record.data(), raw_record.size(), "test SNP."); },
                      "not compressed by zstd in test SNP.")) return 1;
    auto wrong_zstd_size = compressed_record(expected, zstd_compress(expected));
    std::memcpy(wrong_zstd_size.data() + sizeof(uint32_t), &wrong_size, sizeof(wrong_size));
    if (!expect_fatal([&] { BgenPayload payload(2, wrong_zstd_size.data(), wrong_zstd_size.size(), "test SNP."); },
                      "size stated in the compressed file is different from test SNP.")) return 1;

    const auto valid_variant = variant_record(sample_payload(false), 0);
    if (!expect_fatal([&] { BgenVariant variant(0, valid_variant.data(), valid_variant.size(), "test SNP.", 4); },
                      "inconsistent number of individuals in test SNP.")) return 1;
    auto multiple_alleles = sample_payload(false);
    multiple_alleles[4] = 3;
    const auto allele_record = variant_record(multiple_alleles, 0);
    if (!expect_fatal([&] { BgenVariant variant(0, allele_record.data(), allele_record.size(), "test SNP.", 3); },
                      "multi-allelic SNPs detected in test SNP.")) return 1;
    auto bad_ploidy = sample_payload(false);
    bad_ploidy[6] = 1;
    const auto ploidy_record = variant_record(bad_ploidy, 0);
    if (!expect_fatal([&] { BgenVariant variant(0, ploidy_record.data(), ploidy_record.size(), "test SNP.", 3); },
                      "multiploidy detected in test SNP.")) return 1;
    if (!check_truncated_records()) return 1;
#endif
    return 0;
}
