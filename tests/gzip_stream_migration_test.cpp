#include "infra/GzipInputStream.h"
#include "infra/GzipOutputStream.h"
#include "infra/zfstream.h"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <utility>

namespace {

namespace fs = std::filesystem;

enum class WriteMode {
    Whole,
    Records,
    VaryingChunks,
};

std::string read_bytes(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

void write_chunks(std::ostream& output, const std::string& payload, WriteMode mode, bool legacy_flush) {
    if (mode == WriteMode::Whole) {
        output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        return;
    }
    if (mode == WriteMode::Records) {
        std::size_t start = 0;
        while (start < payload.size()) {
            const std::size_t end = payload.find('\n', start);
            output.write(payload.data() + start, static_cast<std::streamsize>(end - start));
            if (legacy_flush) output << std::endl;
            else output.put('\n');
            start = end + 1;
        }
        return;
    }

    unsigned int state = 0x9e3779b9U;
    std::size_t offset = 0;
    while (offset < payload.size()) {
        state = state * 1664525U + 1013904223U;
        const std::size_t size = 1 + (state >> 8) % 7000;
        const std::size_t count = std::min(size, payload.size() - offset);
        output.write(payload.data() + offset, static_cast<std::streamsize>(count));
        offset += count;
    }
}

void write_legacy(const fs::path& path, const std::string& payload, WriteMode mode) {
    gzofstream output(path.string().c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    write_chunks(output, payload, mode, true);
    output.close();
}

void write_current(const fs::path& path, const std::string& payload, WriteMode mode) {
    GzipOutputStream output(path.string().c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    write_chunks(output, payload, mode, false);
    output.close();
}

bool compare_pair(const fs::path& directory, const std::string& name,
                  const std::string& payload, WriteMode mode) {
    const fs::path legacy_path = directory / (name + "-legacy.gz");
    const fs::path current_path = directory / (name + "-current.gz");
    write_legacy(legacy_path, payload, mode);
    write_current(current_path, payload, mode);

    const std::string expected = read_bytes(legacy_path);
    const std::string actual = read_bytes(current_path);
    if (expected != actual) {
        std::cerr << name << ": gzip bytes differ: legacy=" << expected.size()
                  << " current=" << actual.size() << std::endl;
        return false;
    }

    GzipInputStream input(current_path.string().c_str());
    const std::string restored{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    input.close();
    if (restored != payload) {
        std::cerr << name << ": decompressed payload differs" << std::endl;
        return false;
    }
    return true;
}

std::string grm_records() {
    std::ostringstream output;
    output << std::scientific << std::setprecision(6);
    for (int row = 0; row < 64; row++) {
        for (int column = 0; column <= row; column++) {
            output << row + 1 << '\t' << column + 1 << '\t'
                   << 1000 + (row * 17 + column * 31) % 97 << '\t'
                   << static_cast<double>(((row + 1) * (column + 3)) % 1000) / 1000.0 - 0.5 << '\n';
        }
    }
    return output.str();
}

std::string recode_records() {
    std::ostringstream output;
    output << "FID IID rs0 rs1 rs2 rs3\nReference Allele A A A A\n";
    for (int sample = 0; sample < 128; sample++) {
        output << "F" << sample + 1 << " I" << sample + 1 << ' ';
        for (int marker = 0; marker < 4; marker++) {
            if ((sample + marker) % 17 == 0) output << "NA ";
            else output << static_cast<double>((sample * 7 + marker) % 97) / 37.0 << ' ';
        }
        output << '\n';
    }
    return output.str();
}

} // namespace

int main() {
    const fs::path directory = fs::current_path() / "gzip_stream_migration_output";
    fs::create_directories(directory);
    const std::array<WriteMode, 3> modes{WriteMode::Whole, WriteMode::Records, WriteMode::VaryingChunks};
    const std::array<std::pair<std::string, std::string>, 2> payloads{
        std::pair{"grm", grm_records()}, std::pair{"recode", recode_records()}};

    bool passed = true;
    for (const auto& payload : payloads) {
        for (const WriteMode mode : modes) {
            const std::string name = payload.first + "-" + std::to_string(static_cast<int>(mode));
            if (!compare_pair(directory, name, payload.second, mode)) passed = false;
        }
    }
    fs::remove_all(directory);
    if (!passed) return 1;
    std::cout << "legacy and zstr gzip bytes match for all migration cases" << std::endl;
    return 0;
}
