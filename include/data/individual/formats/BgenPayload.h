#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

class BgenPayload {
  public:
    // max_bytes bounds the length-prefixed record, so a truncated or corrupt
    // header cannot read past the caller's buffer.
    BgenPayload(int compression, const uint8_t* length_prefixed_data, std::size_t max_bytes, const std::string& context);

    const uint8_t* data() const;
    uint32_t size() const;

  private:
    std::vector<uint8_t> decoded_;
    const uint8_t* uncompressed_ = nullptr;
    uint32_t payload_size_ = 0;
};
