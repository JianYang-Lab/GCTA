#ifndef GCTA2_DATA_IO_BGEN_VARIANT_H
#define GCTA2_DATA_IO_BGEN_VARIANT_H

#include "data/io/BgenPayload.h"

#include <climits>
#include <cstdint>
#include <cstring>
#include <string>

struct BgenDosage {
    uint64_t value;
    uint32_t fij;
};

class BgenVariant {
  public:
    BgenVariant(
        int compression,
        const uint8_t* variant_data,
        const std::string& context,
        uint32_t expected_samples);

    uint32_t samples() const {
        return sample_count;
    }
    bool phased() const {
        return is_phased;
    }
    uint8_t probability_bits() const {
        return bits_probability;
    }
    const uint8_t* ploidy() const {
        return payload.data() + 8;
    }
    const uint8_t* probabilities() const {
        return payload.data() + sample_count + 10;
    }
    uint32_t probability_bytes() const {
        return payload.size() - sample_count - 10;
    }
    BgenDosage dosage_at(uint32_t sample_index) const;

  private:
    BgenPayload payload;
    uint32_t sample_count = 0;
    bool is_phased = false;
    uint8_t bits_probability = 0;
};

inline BgenDosage BgenVariant::dosage_at(uint32_t sample_index) const {
    const uint8_t bits = probability_bits();
    const uint64_t mask = (1U << bits) - 1;
    const uint32_t start_bits = sample_index * bits * 2;
    uint64_t packed;
    std::memcpy(&packed, probabilities() + start_bits / CHAR_BIT, sizeof(packed));
    packed >>= start_bits % CHAR_BIT;
    const uint32_t prob1 = packed & mask;
    const uint32_t prob2 = (packed >> bits) & mask;
    if (is_phased) {
        return {prob1 + prob2, 2 * prob1 * prob2};
    }
    return {2 * prob1 + prob2, 2 * prob1};
}

#endif
