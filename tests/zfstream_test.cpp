#include "infra/io/zfstream.h"

#include <zlib.h>

#include <array>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <system_error>

#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#endif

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
            const fs::path candidate = parent / ("gcta_zfstream_test_" + std::to_string(attempt));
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

bool write_gzip(const std::string& path, const std::string& contents, std::ios_base::openmode mode) {
    gzofstream output(path.c_str(), mode);
    if (!output.is_open()) return false;
    output.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    const bool write_succeeded = output.good();
    output.close();
    return write_succeeded && !output.fail() && !output.is_open();
}

bool gzip_matches(const std::string& path, const std::string& expected) {
    gzifstream input(path.c_str(), std::ios::in | std::ios::binary);
    if (!input.is_open()) return false;
    const std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    input.close();
    return read_succeeded && !input.fail() && !input.is_open() && actual == expected;
}

bool test_path_roundtrip(const fs::path& directory) {
    const std::string path = (directory / "roundtrip.gz").string();
    std::string payload = "first line\n";
    payload.append("binary\0data\n", 12);

    gzofstream output;
    CHECK(!output.is_open());
    output.open(path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    CHECK(output.is_open());
    CHECK(output.good());
    output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    const bool write_succeeded = output.good();
    output.close();
    CHECK(write_succeeded);
    CHECK(!output.is_open());
    CHECK(!output.fail());

    std::string raw;
    CHECK(read_file(path, raw));
    CHECK(raw.size() >= 2);
    CHECK(static_cast<unsigned char>(raw[0]) == 0x1f);
    CHECK(static_cast<unsigned char>(raw[1]) == 0x8b);

    gzifstream input;
    CHECK(!input.is_open());
    input.open(path.c_str(), std::ios::in | std::ios::binary);
    CHECK(input.is_open());
    CHECK(input.good());
    const std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    input.close();
    CHECK(read_succeeded);
    CHECK(actual == payload);
    CHECK(!input.is_open());
    CHECK(!input.fail());

    gzifstream missing;
    const std::string missing_path = (directory / "missing.gz").string();
    missing.open(missing_path.c_str(), std::ios::in | std::ios::binary);
    CHECK(!missing.is_open());
    CHECK(missing.fail());
    return true;
}

bool test_append_and_truncation(const fs::path& directory) {
    const std::string path = (directory / "append.gz").string();
    CHECK(write_gzip(path, "first\n", std::ios::out | std::ios::binary | std::ios::trunc));
    CHECK(write_gzip(path, "second\n", std::ios::out | std::ios::binary | std::ios::app));
    CHECK(gzip_matches(path, "first\nsecond\n"));
    CHECK(write_gzip(path, "replacement\n", std::ios::out | std::ios::binary | std::ios::trunc));
    CHECK(gzip_matches(path, "replacement\n"));
    return true;
}

bool test_compression(const fs::path& directory) {
    const std::string stored_path = (directory / "stored.gz").string();
    const std::string compressed_path = (directory / "compressed.gz").string();
    const std::string payload(32 * 1024, 'Z');

    gzofstream stored(stored_path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    CHECK(stored.is_open());
    stored << setcompression(Z_NO_COMPRESSION);
    stored.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    const bool stored_write_succeeded = stored.good();
    stored.close();
    CHECK(stored_write_succeeded);
    CHECK(!stored.fail());

    gzofstream compressed(compressed_path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    CHECK(compressed.is_open());
    CHECK(compressed.rdbuf()->setcompression(Z_BEST_COMPRESSION, Z_DEFAULT_STRATEGY) == Z_OK);
    compressed.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    const bool compressed_write_succeeded = compressed.good();
    compressed.close();
    CHECK(compressed_write_succeeded);
    CHECK(!compressed.fail());

    std::string stored_raw;
    std::string compressed_raw;
    CHECK(read_file(stored_path, stored_raw));
    CHECK(read_file(compressed_path, compressed_raw));
    CHECK(stored_raw.size() >= payload.size());
    CHECK(compressed_raw.size() < payload.size() / 4);
    CHECK(compressed_raw.size() < stored_raw.size());
    CHECK(gzip_matches(stored_path, payload));
    CHECK(gzip_matches(compressed_path, payload));
    return true;
}

class InspectableFileBuf : public gzfilebuf {
  public:
    std::streamsize available() {
        return showmanyc();
    }

    std::streambuf* install_buffer(char* external_buffer, std::streamsize size) {
        return setbuf(external_buffer, size);
    }
};

bool test_buffering(const fs::path& directory) {
    const std::string input_path = (directory / "buffer_input.gz").string();
    const std::string output_path = (directory / "buffer_output.gz").string();
    const std::string input_payload = "buffered input\n";
    const std::string output_payload = "0123456789abcdefghijklmnopqrstuvwxyz";
    CHECK(write_gzip(input_path, input_payload, std::ios::out | std::ios::binary | std::ios::trunc));

    InspectableFileBuf input_buffer;
    CHECK(input_buffer.available() == -1);
    CHECK(input_buffer.open(input_path.c_str(), std::ios::in | std::ios::binary) == &input_buffer);
    CHECK(input_buffer.available() == 0);
    std::istream input(&input_buffer);
    CHECK(input.peek() == input_payload.front());
    CHECK(input_buffer.available() == static_cast<std::streamsize>(input_payload.size()));
    char first = '\0';
    input.get(first);
    CHECK(first == input_payload.front());
    CHECK(input_buffer.available() == static_cast<std::streamsize>(input_payload.size() - 1));
    const std::string remainder{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    const bool input_close_succeeded = input_buffer.close() == &input_buffer;
    CHECK(read_succeeded);
    CHECK(std::string(1, first) + remainder == input_payload);
    CHECK(input_close_succeeded);
    CHECK(input_buffer.available() == -1);

    std::array<char, 5> external_buffer{};
    InspectableFileBuf output_buffer;
    CHECK(output_buffer.install_buffer(external_buffer.data(), external_buffer.size()) == &output_buffer);
    CHECK(output_buffer.open(output_path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc) == &output_buffer);
    std::ostream output(&output_buffer);
    output.write(output_payload.data(), static_cast<std::streamsize>(output_payload.size()));
    output.flush();
    const bool write_succeeded = output.good();
    const bool output_close_succeeded = output_buffer.close() == &output_buffer;
    CHECK(write_succeeded);
    CHECK(output_close_succeeded);
    CHECK(gzip_matches(output_path, output_payload));
    return true;
}

#ifndef _WIN32

class ScopedDescriptor {
  public:
    explicit ScopedDescriptor(int fd) : fd_(fd) {
    }
    ~ScopedDescriptor() {
        if (fd_ >= 0) ::close(fd_);
    }

    ScopedDescriptor(const ScopedDescriptor&) = delete;
    ScopedDescriptor& operator=(const ScopedDescriptor&) = delete;

    int get() const {
        return fd_;
    }
    void release() {
        fd_ = -1;
    }

  private:
    int fd_;
};

bool test_descriptor_streams(const fs::path& directory) {
    const std::string output_path = (directory / "descriptor_output.gz").string();
    const std::string input_path = (directory / "descriptor_input.gz").string();
    const std::string output_payload = "descriptor constructor\n";
    const std::string input_payload = "descriptor attach\n";
    CHECK(write_gzip(input_path, input_payload, std::ios::out | std::ios::binary | std::ios::trunc));

    int raw_fd = ::open(output_path.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0600);
    CHECK(raw_fd >= 0);
    ScopedDescriptor output_descriptor(raw_fd);
    {
        gzofstream output(output_descriptor.get(), std::ios::out | std::ios::binary);
        const bool opened = output.is_open();
        if (opened) output_descriptor.release();
        CHECK(opened);
        output.write(output_payload.data(), static_cast<std::streamsize>(output_payload.size()));
        const bool write_succeeded = output.good();
        output.close();
        CHECK(write_succeeded);
        CHECK(!output.is_open());
        CHECK(!output.fail());
    }
    CHECK(gzip_matches(output_path, output_payload));

    raw_fd = ::open(input_path.c_str(), O_RDONLY);
    CHECK(raw_fd >= 0);
    ScopedDescriptor input_descriptor(raw_fd);
    gzifstream input;
    input.attach(input_descriptor.get(), std::ios::in | std::ios::binary);
    const bool opened = input.is_open();
    if (opened) input_descriptor.release();
    CHECK(opened);
    const std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    input.close();
    CHECK(read_succeeded);
    CHECK(actual == input_payload);
    CHECK(!input.is_open());
    CHECK(!input.fail());
    return true;
}

#endif

} // namespace

int main() {
    try {
        TemporaryDirectory directory;
        if (directory.path().empty()) {
            std::cerr << "could not create a unique temporary test directory" << std::endl;
            return 2;
        }

        bool passed = true;
        if (!test_path_roundtrip(directory.path())) passed = false;
        if (!test_append_and_truncation(directory.path())) passed = false;
        if (!test_compression(directory.path())) passed = false;
        if (!test_buffering(directory.path())) passed = false;
#ifndef _WIN32
        if (!test_descriptor_streams(directory.path())) passed = false;
#endif
        if (!passed) return 1;
        std::cout << "legacy zfstream tests passed" << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "legacy zfstream test exception: " << error.what() << std::endl;
        return 2;
    }
}
