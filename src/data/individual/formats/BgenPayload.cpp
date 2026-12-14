#include "data/individual/formats/BgenPayload.h"

#include "infra/Logger.h"

#include <zlib.h>
#include <zstd.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>

namespace {

// Reuse one zlib inflate stream per thread so BGEN decoding avoids allocating
// and tearing down an inflate_state on every variant.
class ZlibInflateContext {
  public:
    ZlibInflateContext() : ready_(inflateInit(&stream_) == Z_OK) {
    }
    ~ZlibInflateContext() {
        if (ready_) inflateEnd(&stream_);
    }

    ZlibInflateContext(const ZlibInflateContext&) = delete;
    ZlibInflateContext& operator=(const ZlibInflateContext&) = delete;

    bool decompress(uint8_t* destination, uint32_t expected_size, const uint8_t* source, uint32_t source_size) {
        if (!ready_ || inflateReset(&stream_) != Z_OK) return false;
        stream_.next_in = const_cast<Bytef*>(reinterpret_cast<const Bytef*>(source));
        stream_.avail_in = static_cast<uInt>(source_size);
        stream_.next_out = reinterpret_cast<Bytef*>(destination);
        stream_.avail_out = static_cast<uInt>(expected_size);
        const int result = inflate(&stream_, Z_FINISH);
        return result == Z_STREAM_END && stream_.total_out == expected_size;
    }

  private:
    z_stream stream_{};
    bool ready_ = false;
};

// Reuse one ZSTD_DCtx per thread so BGEN decoding avoids creating and freeing
// a ~128 KiB decompression context on every variant.
class ZstdDecompressContext {
  public:
    ZstdDecompressContext() : context_(ZSTD_createDCtx()) {
    }
    ~ZstdDecompressContext() {
        if (context_ != nullptr) ZSTD_freeDCtx(context_);
    }

    ZstdDecompressContext(const ZstdDecompressContext&) = delete;
    ZstdDecompressContext& operator=(const ZstdDecompressContext&) = delete;

    std::size_t decompress(uint8_t* destination, uint32_t expected_size, const uint8_t* source, uint32_t source_size) {
        return context_ != nullptr
                   ? ZSTD_decompressDCtx(context_, destination, expected_size, source, source_size)
                   : ZSTD_decompress(destination, expected_size, source, source_size);
    }

  private:
    ZSTD_DCtx* context_ = nullptr;
};

} // namespace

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
        thread_local ZlibInflateContext zlib_context;
        if (!zlib_context.decompress(decoded_.data(), payload_size_, length_prefixed_data, len_comp)) {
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
        thread_local ZstdDecompressContext zstd_context;
        const std::size_t result = zstd_context.decompress(decoded_.data(), payload_size_, length_prefixed_data, len_comp);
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
