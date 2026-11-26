#ifndef GCTA2_DATA_IO_BGEN_VARIANT_H
#define GCTA2_DATA_IO_BGEN_VARIANT_H

#include "data/io/BgenPayload.h"

#include <cstdint>
#include <string>

class BgenVariant {
public:
    BgenVariant(
        int compression,
        const uint8_t *variant_data,
        const std::string &context,
        uint32_t expected_samples);

    uint32_t samples() const;
    bool phased() const;
    uint8_t probability_bits() const;
    const uint8_t *ploidy() const;
    const uint8_t *probabilities() const;
    uint32_t probability_bytes() const;

private:
    BgenPayload payload;
    uint32_t sample_count = 0;
    bool is_phased = false;
    uint8_t bits_probability = 0;
};

#endif
