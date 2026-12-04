#include "infra/zfstream.h"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

namespace {

namespace fs = std::filesystem;

bool check(bool condition, const char* expression, const char* function, int line) {
    if (condition) return true;
    std::cerr << function << ":" << line << ": check failed: " << expression << std::endl;
    return false;
}

#define CHECK(condition)                                                                        \
    do {                                                                                        \
        if (!check(static_cast<bool>(condition), #condition, __func__, __LINE__)) return false; \
    } while (false)

class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        const fs::path parent = fs::temp_directory_path();
        for (unsigned int attempt = 0; attempt < 100; attempt++) {
            const fs::path candidate = parent / ("gcta_zfstream_determinism_" + std::to_string(attempt));
            std::error_code error;
            if (fs::create_directory(candidate, error)) {
                path_ = candidate;
                return;
            }
            if (error) {
                std::cerr << "cannot create temporary directory: " << error.message() << std::endl;
                return;
            }
        }
    }

    ~TemporaryDirectory() {
        if (path_.empty()) return;
        std::error_code error;
        fs::remove_all(path_, error);
    }

    const fs::path& path() const {
        return path_;
    }

  private:
    fs::path path_;
};

bool read_file(const std::string& path, std::string& contents) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return false;
    contents.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    return !input.bad();
}

bool decompress_file(const std::string& path, std::string& contents) {
    gzifstream input(path.c_str(), std::ios::in | std::ios::binary);
    if (!input.is_open()) return false;
    contents.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    const bool read_succeeded = !input.bad();
    input.close();
    return read_succeeded;
}

// Mirrors dense_grm::write and genotype_text_writer: one formatted record per
// line, flushed with std::endl, at the default compression level.
std::string grm_records(int sample_count) {
    std::string text;
    for (int row = 0; row < sample_count; row++) {
        for (int column = 0; column <= row; column++) {
            std::ostringstream line;
            line << std::scientific << std::setprecision(6)
                 << row + 1 << '\t' << column + 1 << '\t'
                 << 1000 + (row * 17 + column * 31) % 97 << '\t'
                 << static_cast<double>(((row + 1) * (column + 3)) % 1000) / 1000.0 - 0.5;
            text += line.str();
            text += '\n';
        }
    }
    return text;
}

std::string recode_records() {
    std::string text = "FID IID rs0 rs1 rs2 rs3\nReference Allele A A A A\n";
    for (int sample = 0; sample < 128; sample++) {
        std::ostringstream line;
        line << "F" << sample + 1 << " I" << sample + 1 << ' ';
        for (int marker = 0; marker < 4; marker++) {
            if ((sample + marker) % 17 == 0) {
                line << "NA ";
            } else {
                line << static_cast<double>((sample * 7 + marker * 13) % 100) / 37.0 << ' ';
            }
        }
        text += line.str();
        text += '\n';
    }
    return text;
}

enum class WriteMode {
    Whole,
    Records,
    VaryingChunks,
    SlowChunks,
};

bool write_with_mode(const std::string& path, const std::string& payload, WriteMode mode) {
    gzofstream output(path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    CHECK(output.is_open());
    switch (mode) {
    case WriteMode::Whole:
        output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        break;
    case WriteMode::Records: {
        std::size_t start = 0;
        while (start < payload.size()) {
            const std::size_t end = payload.find('\n', start);
            const std::size_t length = (end == std::string::npos ? payload.size() : end) - start;
            output.write(payload.data() + start, static_cast<std::streamsize>(length));
            output << std::endl;
            if (end == std::string::npos) break;
            start = end + 1;
        }
        break;
    }
    case WriteMode::VaryingChunks: {
        unsigned int state = 0x9e3779b9U;
        std::size_t offset = 0;
        while (offset < payload.size()) {
            state = state * 1664525U + 1013904223U;
            const std::size_t size = 1 + (state >> 8) % 7000;
            const std::size_t count = std::min(size, payload.size() - offset);
            output.write(payload.data() + offset, static_cast<std::streamsize>(count));
            offset += count;
            if (offset % 5 == 0) std::this_thread::yield();
        }
        break;
    }
    case WriteMode::SlowChunks: {
        std::size_t start = 0;
        int records = 0;
        while (start < payload.size()) {
            const std::size_t end = payload.find('\n', start);
            const std::size_t length = (end == std::string::npos ? payload.size() : end) - start;
            output.write(payload.data() + start, static_cast<std::streamsize>(length));
            output << std::endl;
            records++;
            if (records % 16 == 0) std::this_thread::sleep_for(std::chrono::microseconds(250));
            if (end == std::string::npos) break;
            start = end + 1;
        }
        break;
    }
    }
    const bool write_succeeded = output.good();
    output.close();
    return write_succeeded && !output.fail() && !output.is_open();
}

class ConfigurableBuffer : public gzfilebuf {
  public:
    std::streambuf* install(char* external_buffer, std::streamsize size) {
        return setbuf(external_buffer, size);
    }
};

bool write_with_buffer(const std::string& path, const std::string& payload, std::streamsize buffer_size) {
    std::vector<char> external_buffer(buffer_size > 0 ? static_cast<std::size_t>(buffer_size) : 0);
    ConfigurableBuffer buffer;
    if (buffer_size > 0) {
        CHECK(buffer.install(external_buffer.data(), buffer_size) == &buffer);
    } else {
        CHECK(buffer.install(nullptr, 0) == &buffer);
    }
    CHECK(buffer.open(path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc) == &buffer);
    std::ostream output(&buffer);
    output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    output.flush();
    const bool write_succeeded = output.good();
    CHECK(buffer.close() == &buffer);
    return write_succeeded;
}

bool same_compressed_bytes(
    const std::string& expected_path,
    const std::string& observed_path,
    const std::string& payload) {
    std::string expected;
    std::string observed;
    std::string restored;
    CHECK(read_file(expected_path, expected));
    CHECK(read_file(observed_path, observed));
    CHECK(expected == observed);
    CHECK(decompress_file(observed_path, restored));
    CHECK(restored == payload);
    return true;
}

bool test_payload(const fs::path& directory, const std::string& name, const std::string& payload) {
    const std::string baseline_path = (directory / (name + "_whole.gz")).string();
    CHECK(write_with_mode(baseline_path, payload, WriteMode::Whole));

    std::string baseline;
    CHECK(read_file(baseline_path, baseline));

    const std::array<WriteMode, 3> modes{WriteMode::Records, WriteMode::VaryingChunks, WriteMode::SlowChunks};
    for (std::size_t index = 0; index < modes.size(); index++) {
        const std::string path = (directory / (name + "_mode" + std::to_string(index) + ".gz")).string();
        CHECK(write_with_mode(path, payload, modes[index]));
        CHECK(same_compressed_bytes(baseline_path, path, payload));
    }

    const std::array<std::streamsize, 5> buffer_sizes{0, 1, 17, 4093, 65521};
    for (std::size_t index = 0; index < buffer_sizes.size(); index++) {
        const std::string path = (directory / (name + "_buffer" + std::to_string(index) + ".gz")).string();
        CHECK(write_with_buffer(path, payload, buffer_sizes[index]));
        CHECK(same_compressed_bytes(baseline_path, path, payload));
    }

    // Concurrent writers with uneven pauses cover scheduler-dependent timing.
    std::vector<std::string> threaded_paths;
    std::vector<std::thread> writers;
    for (int index = 0; index < 4; index++) {
        threaded_paths.push_back((directory / (name + "_thread" + std::to_string(index) + ".gz")).string());
        writers.emplace_back([path = threaded_paths.back(), &payload, index] {
            std::this_thread::sleep_for(std::chrono::microseconds(50 * index));
            write_with_mode(path, payload, WriteMode::VaryingChunks);
        });
    }
    for (std::thread& writer : writers) writer.join();
    for (const std::string& path : threaded_paths) {
        CHECK(same_compressed_bytes(baseline_path, path, payload));
    }
    return true;
}

} // namespace

int main() {
    try {
        TemporaryDirectory directory;
        if (directory.path().empty()) {
            std::cerr << "could not create a unique temporary test directory" << std::endl;
            return 2;
        }

        bool passed = true;
        if (!test_payload(directory.path(), "grm", grm_records(64))) passed = false;
        if (!test_payload(directory.path(), "recode", recode_records())) passed = false;
        if (!passed) return 1;
        std::cout << "zfstream determinism tests passed" << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "zfstream determinism test exception: " << error.what() << std::endl;
        return 2;
    }
}
