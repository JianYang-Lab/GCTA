#pragma once

#include "individual/formats/BgenPayload.h"

#include <climits>
#include <cstdint>
#include <cstring>
#include <string>

struct BgenDosage {
    uint64_t value_;
    uint32_t fij_;
};

class BgenVariant {
  public:
    BgenVariant(
        int compression,
        const uint8_t* variant_data,
        const std::string& context,
        uint32_t expected_samples);

    uint32_t samples() const {
        return sample_count_;
    }
    bool phased() const {
        return is_phased_;
    }
    uint8_t probability_bits() const {
        return bits_probability_;
    }
    const uint8_t* ploidy() const {
        return payload_.data() + 8;
    }
    const uint8_t* probabilities() const {
        return payload_.data() + sample_count_ + 10;
    }
    uint32_t probability_bytes() const {
        return payload_.size() - sample_count_ - 10;
    }
    BgenDosage dosage_at(uint32_t sample_index) const;

  private:
    BgenPayload payload_;
    uint32_t sample_count_ = 0;
    bool is_phased_ = false;
    uint8_t bits_probability_ = 0;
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
    if (is_phased_) {
        return {prob1 + prob2, 2 * prob1 * prob2};
    }
    return {2 * prob1 + prob2, 2 * prob1};
}
