#include "infra/AsyncBuffer.hpp"

#include <cstdint>
#include <iostream>
#include <limits>
#include <thread>

int main() {
    {
        AsyncBuffer<uint64_t> overflowing(std::numeric_limits<uint64_t>::max());
        if (overflowing.init_status()) {
            std::cerr << "overflowing buffer allocation succeeded" << std::endl;
            return 1;
        }
    }
    {
        AsyncBuffer<uint8_t> oversized(std::numeric_limits<uint64_t>::max());
        if (oversized.init_status()) {
            std::cerr << "impossible buffer allocation succeeded" << std::endl;
            return 1;
        }
    }
    // A zero-size buffer must not report success: its buffers hold nothing
    // for a reader to fill.
    {
        AsyncBuffer<uint8_t> empty_bytes(0);
        AsyncBuffer<uint64_t> empty_words(0);
        if (empty_bytes.init_status() || empty_words.init_status()) {
            std::cerr << "zero-size buffer allocation succeeded" << std::endl;
            return 1;
        }
    }

    const uint64_t block_count = 200;
    const uint64_t block_size = 8;
    for (int round = 0; round < 3; round++) {
        AsyncBuffer<uint64_t> async_buffer(block_size);
        if (!async_buffer.init_status()) return 1;
        std::thread producer([&]() {
            for (uint64_t block = 0; block < block_count; block++) {
                uint64_t* data = async_buffer.start_write();
                for (uint64_t index = 0; index < block_size; index++) {
                    data[index] = block * block_size + index;
                }
                if (block + 1 == block_count) async_buffer.set_eof();
                async_buffer.end_write();
                if (block % 17 == 0) std::this_thread::yield();
            }
        });
        for (uint64_t block = 0; block < block_count; block++) {
            auto [data, eof] = async_buffer.start_read();
            for (uint64_t index = 0; index < block_size; index++) {
                if (data[index] != block * block_size + index) {
                    std::cerr << "data mismatch at block " << block << " index " << index << std::endl;
                    producer.join();
                    return 1;
                }
            }
            if (eof != (block + 1 == block_count)) {
                std::cerr << "EOF mismatch at block " << block << std::endl;
                producer.join();
                return 1;
            }
            async_buffer.end_read();
            if (block % 19 == 0) std::this_thread::yield();
        }
        producer.join();
    }
    return 0;
}
