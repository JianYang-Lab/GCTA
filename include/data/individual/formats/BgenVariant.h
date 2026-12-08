#pragma once

#include "data/individual/formats/BgenPayload.h"

#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>

struct BgenDosage {
    uint64_t value_;
    uint32_t fij_;
};

class BgenVariant {
  public:
    // variant_bytes bounds the whole variant record, so a truncated header or
    // payload cannot read past the caller's buffer.
    BgenVariant(
        int compression,
        const uint8_t* variant_data,
        std::size_t variant_bytes,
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
    const uint64_t mask = (1ULL << bits) - 1;
    const uint32_t start_bits = sample_index * bits * 2;
    const uint32_t bit_offset = start_bits % CHAR_BIT;
    const uint8_t* source = probabilities() + start_bits / CHAR_BIT;
    // Load only the bytes the two probabilities occupy so trailing samples stay
    // inside probability_bytes().
    const uint32_t need_bytes = (bit_offset + 2u * bits + CHAR_BIT - 1u) / CHAR_BIT;
    uint64_t packed = 0;
    std::memcpy(&packed, source, need_bytes < sizeof(packed) ? need_bytes : sizeof(packed));
    packed >>= bit_offset;
    if (need_bytes > sizeof(packed)) {
        // Wide probabilities with a nonzero bit offset can span 65..71 bits, so
        // the bits past the first word sit in a ninth source byte.
        uint64_t tail = 0;
        std::memcpy(&tail, source + sizeof(packed), need_bytes - sizeof(packed));
        packed |= tail << (CHAR_BIT * sizeof(packed) - bit_offset);
    }
    const uint32_t prob1 = packed & mask;
    const uint32_t prob2 = (packed >> bits) & mask;
    if (is_phased_) {
        return {prob1 + prob2, 2 * prob1 * prob2};
    }
    return {2 * prob1 + prob2, 2 * prob1};
}
