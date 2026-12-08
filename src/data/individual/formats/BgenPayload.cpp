#include "data/individual/formats/BgenPayload.h"

#include "infra/Logger.h"

#include <zlib.h>
#include <zstd.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>

BgenPayload::BgenPayload(int compression, const uint8_t* length_prefixed_data, std::size_t max_bytes, const std::string& context) {
    if (max_bytes < sizeof(uint32_t)) {
        LOGGER.e(0, "truncated genotype data in " + context);
    }
    uint32_t len_comp;
    std::memcpy(&len_comp, length_prefixed_data, sizeof(len_comp));
    length_prefixed_data += sizeof(len_comp);

    if (compression == 0) {
        if (len_comp > max_bytes - sizeof(uint32_t)) {
            LOGGER.e(0, "truncated genotype data in " + context);
        }
        payload_size_ = len_comp;
        uncompressed_ = length_prefixed_data;
        return;
    }

    if (len_comp < sizeof(uint32_t) || len_comp > max_bytes - sizeof(uint32_t)) {
        LOGGER.e(0, "truncated genotype data in " + context);
    }
    len_comp -= sizeof(uint32_t);
    std::memcpy(&payload_size_, length_prefixed_data, sizeof(payload_size_));
    length_prefixed_data += sizeof(payload_size_);

    decoded_.resize(static_cast<std::size_t>(payload_size_) + 8);
    if (compression == 1) {
        uLongf decompressed_size = payload_size_;
        int result = uncompress(
            reinterpret_cast<Bytef*>(decoded_.data()),
            &decompressed_size,
            reinterpret_cast<const Bytef*>(length_prefixed_data),
            len_comp);
        if (result != Z_OK || decompressed_size != payload_size_) {
            LOGGER.e(0, "decompressing genotype data error in " + context);
        }
    } else if (compression == 2) {
        uint64_t const frame_size = ZSTD_getFrameContentSize(length_prefixed_data, len_comp);
        switch (frame_size) {
        case ZSTD_CONTENTSIZE_ERROR:
            LOGGER.e(0, "not compressed by zstd in " + context);
            break;
        case ZSTD_CONTENTSIZE_UNKNOWN:
            LOGGER.e(0, "original size unknown in " + context);
            break;
        }
        if (frame_size != payload_size_) {
            LOGGER.e(0, "size stated in the compressed file is different from " + context);
        }
        size_t const result = ZSTD_decompress(
            decoded_.data(), payload_size_, length_prefixed_data, len_comp);
        if (ZSTD_isError(result)) {
            LOGGER.e(0, "decompressing genotype error: " + std::string(ZSTD_getErrorName(result)) + " in " + context);
        }
    } else {
        LOGGER.e(0, "unknown compress format in " + context);
    }
}

const uint8_t* BgenPayload::data() const {
    return uncompressed_ == nullptr ? decoded_.data() : uncompressed_;
}

uint32_t BgenPayload::size() const {
    return payload_size_;
}
