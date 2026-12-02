#include "individual/formats/BgenVariant.h"

#include "infra/Logger.h"

#include <cstdint>
#include <cstring>
#include <string>

namespace {

const uint8_t* find_payload(const uint8_t* variant_data) {
    uint16_t len16;
    for (int field = 0; field < 3; field++) {
        std::memcpy(&len16, variant_data, sizeof(len16));
        variant_data += sizeof(len16) + len16;
    }

    variant_data += sizeof(uint32_t);

    uint16_t allele_count;
    std::memcpy(&allele_count, variant_data, sizeof(allele_count));
    variant_data += sizeof(allele_count);
    for (uint16_t index = 0; index < allele_count; index++) {
        uint32_t allele_size;
        std::memcpy(&allele_size, variant_data, sizeof(allele_size));
        variant_data += sizeof(allele_size) + allele_size;
    }
    return variant_data;
}

} // namespace

BgenVariant::BgenVariant(
    int compression,
    const uint8_t* variant_data,
    const std::string& context,
    uint32_t expected_samples)
    : payload(compression, find_payload(variant_data), context) {
    const uint8_t* data = payload.data();
    std::memcpy(&sample_count, data, sizeof(sample_count));
    if (sample_count != expected_samples) {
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

    const uint8_t* genotype_probabilities = data + sample_count + 8;
    is_phased = genotype_probabilities[0] != 0;
    bits_probability = genotype_probabilities[1];
}
