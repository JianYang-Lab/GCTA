#ifndef GCTA2_DATA_IO_BGEN_PAYLOAD_H
#define GCTA2_DATA_IO_BGEN_PAYLOAD_H

#include <cstdint>
#include <string>
#include <vector>

class BgenPayload {
  public:
    BgenPayload(int compression, const uint8_t* length_prefixed_data, const std::string& context);

    const uint8_t* data() const;
    uint32_t size() const;

  private:
    std::vector<uint8_t> decoded;
    const uint8_t* uncompressed = nullptr;
    uint32_t payload_size = 0;
};

#endif
