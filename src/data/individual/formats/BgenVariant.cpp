#include "data/individual/formats/BgenVariant.h"

#include "infra/Logger.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>

namespace {

// Walks the variant header and constructs the length-prefixed payload from the
// bytes that remain after it, rejecting a record that ends inside the header it
// declares.
BgenPayload parse_payload(
    int compression,
    const uint8_t* variant_data,
    std::size_t variant_bytes,
    const std::string& context) {
    std::size_t remaining = variant_bytes;
    uint16_t len16;
    for (int field = 0; field < 3; field++) {
        if (remaining < sizeof(len16)) {
            LOGGER.e(0, "truncated variant header in " + context);
        }
        std::memcpy(&len16, variant_data, sizeof(len16));
        variant_data += sizeof(len16);
        remaining -= sizeof(len16);
        if (remaining < len16) {
            LOGGER.e(0, "truncated variant header in " + context);
        }
        variant_data += len16;
        remaining -= len16;
    }

    if (remaining < sizeof(uint32_t)) {
        LOGGER.e(0, "truncated variant header in " + context);
    }
    variant_data += sizeof(uint32_t);
    remaining -= sizeof(uint32_t);

    uint16_t allele_count;
    if (remaining < sizeof(allele_count)) {
        LOGGER.e(0, "truncated variant header in " + context);
    }
    std::memcpy(&allele_count, variant_data, sizeof(allele_count));
    variant_data += sizeof(allele_count);
    remaining -= sizeof(allele_count);
    for (uint16_t index = 0; index < allele_count; index++) {
        uint32_t allele_size;
        if (remaining < sizeof(allele_size)) {
            LOGGER.e(0, "truncated variant header in " + context);
        }
        std::memcpy(&allele_size, variant_data, sizeof(allele_size));
        variant_data += sizeof(allele_size);
        remaining -= sizeof(allele_size);
        if (remaining < allele_size) {
            LOGGER.e(0, "truncated variant header in " + context);
        }
        variant_data += allele_size;
        remaining -= allele_size;
    }
    return BgenPayload(compression, variant_data, remaining, context);
}

} // namespace

BgenVariant::BgenVariant(
    int compression,
    const uint8_t* variant_data,
    std::size_t variant_bytes,
    const std::string& context,
    uint32_t expected_samples)
    : payload_(parse_payload(compression, variant_data, variant_bytes, context)) {
    const std::size_t payload_size = payload_.size();
    if (payload_size < 8) {
        LOGGER.e(0, "truncated variant payload in " + context);
    }
    const uint8_t* data = payload_.data();
    std::memcpy(&sample_count_, data, sizeof(sample_count_));
    if (sample_count_ != expected_samples) {
        LOGGER.e(0, "inconsistent number of individuals in " + context);
    }

    uint16_t allele_count;
    std::memcpy(&allele_count, data + 4, sizeof(allele_count));
    if (allele_count != 2) {
        LOGGER.e(0, "multi-allelic SNPs detected in " + context);
    }

    uint8_t min_ploidy = data[6];
    if (min_ploidy != 2) {
        LOGGER.e(0, "multiploidy detected in " + context);
    }

    // sample_count_ + 10 is the start of the probability block and keeps
    // probability_bytes() from underflowing.
    const std::size_t probability_offset = static_cast<std::size_t>(sample_count_) + 10;
    if (payload_size < probability_offset) {
        LOGGER.e(0, "truncated variant payload in " + context);
    }
    const uint8_t* genotype_probabilities = data + sample_count_ + 8;
    is_phased_ = genotype_probabilities[0] != 0;
    bits_probability_ = genotype_probabilities[1];
    if (bits_probability_ < 1 || bits_probability_ > 32) {
        LOGGER.e(0, "unsupported probability bits in " + context);
    }
    const uint64_t required_bits = static_cast<uint64_t>(sample_count_) * 2 * bits_probability_;
    const uint64_t available_bits = static_cast<uint64_t>(probability_bytes()) * CHAR_BIT;
    if (required_bits > available_bits) {
        LOGGER.e(0, "truncated probability data in " + context);
    }
}
