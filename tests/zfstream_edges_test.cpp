#include "infra/zfstream.h"

#include <zlib.h>

#include <array>
#include <chrono>
#include <cstdint>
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

bool check(bool condition, const char* expression, const char* function,
           int line) {
    if (condition) return true;
    std::cerr << function << ":" << line << ": check failed: " << expression
              << std::endl;
    return false;
}

#define CHECK(condition)                                                                        \
    do {                                                                                        \
        if (!check(static_cast<bool>(condition), #condition, __func__, __LINE__)) return false; \
    } while (false)

class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        const auto base = fs::temp_directory_path();
        const auto stamp =
            std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            const fs::path candidate =
                base / ("gcta_zfstream_edges_" + std::to_string(stamp) + "_" +
                        std::to_string(attempt));
            std::error_code error;
            if (fs::create_directory(candidate, error)) {
                path_ = candidate;
                return;
            }
            if (error) {
                std::cerr << "cannot create temporary directory: "
                          << error.message() << std::endl;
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

std::string read_file(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(input),
                       std::istreambuf_iterator<char>());
}

bool write_gzip(const std::string& path, const std::string& contents) {
    gzofstream output(path.c_str(), std::ios::out | std::ios::binary |
                                        std::ios::trunc);
    if (!output.is_open()) return false;
    output.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    const bool write_succeeded = output.good();
    output.close();
    return write_succeeded && !output.fail() && !output.is_open();
}

bool gzip_matches(const std::string& path, const std::string& expected) {
    gzifstream input(path.c_str(), std::ios::in | std::ios::binary);
    if (!input.is_open()) return false;
    const std::string actual{std::istreambuf_iterator<char>(input),
                             std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    input.close();
    return read_succeeded && !input.fail() && !input.is_open() &&
           actual == expected;
}

class EdgeFileBuf : public gzfilebuf {
  public:
    using gzfilebuf::overflow;
    using gzfilebuf::setbuf;
    using gzfilebuf::sync;
    using gzfilebuf::underflow;

    bool accepts(std::ios_base::openmode mode) {
        char mode_text[6] = "\0\0\0\0\0";
        return open_mode(mode, mode_text);
    }

    std::streamsize available() {
        return showmanyc();
    }
};

class DerivedIfstream : public gzifstream {
  public:
    using gzifstream::gzifstream;
};

class DerivedOfstream : public gzofstream {
  public:
    using gzofstream::gzofstream;
};

bool test_destructor_flushes(const fs::path& directory) {
    const std::string path = (directory / "destructor.gz").string();
    {
        EdgeFileBuf buffer;
        CHECK(buffer.open(path.c_str(), std::ios::out | std::ios::binary |
                                            std::ios::trunc) == &buffer);
        std::ostream output(&buffer);
        output << "destructor payload";
        CHECK(output.good());
    }
    CHECK(gzip_matches(path, "destructor payload"));
    return true;
}

bool test_unbuffered_output(const fs::path& directory) {
    const std::string path = (directory / "unbuffered.gz").string();
    EdgeFileBuf buffer;
    CHECK(buffer.open(path.c_str(), std::ios::out | std::ios::binary |
                                        std::ios::trunc) == &buffer);
    CHECK(buffer.setbuf(nullptr, 0) == &buffer);
    CHECK(buffer.overflow('x') != std::char_traits<char>::eof());
    CHECK(buffer.close() == &buffer);
    CHECK(gzip_matches(path, "x"));

    EdgeFileBuf closed;
    CHECK(closed.setbuf(nullptr, 0) == &closed);
    CHECK(closed.overflow('y') == std::char_traits<char>::eof());
    return true;
}

bool test_unbuffered_input(const fs::path& directory) {
    const std::string path = (directory / "unbuffered_input.gz").string();
    const std::string payload = "unbuffered input payload";
    CHECK(write_gzip(path, payload));

    EdgeFileBuf buffer;
    CHECK(buffer.open(path.c_str(), std::ios::in | std::ios::binary) ==
          &buffer);
    CHECK(buffer.setbuf(nullptr, 0) == &buffer);
    std::istream input(&buffer);
    const std::string actual{std::istreambuf_iterator<char>(input),
                             std::istreambuf_iterator<char>()};
    CHECK(actual == payload);
    CHECK(!input.bad());
    CHECK(buffer.close() == &buffer);
    return true;
}

bool test_showmanyc(const fs::path& directory) {
    const std::string path = (directory / "showmanyc.gz").string();
    const std::string payload = "abcdef";
    CHECK(write_gzip(path, payload));

    EdgeFileBuf buffer;
    CHECK(buffer.available() == -1);
    CHECK(buffer.open(path.c_str(), std::ios::in | std::ios::binary) ==
          &buffer);
    CHECK(buffer.available() == 0);
    std::istream input(&buffer);
    CHECK(input.peek() == 'a');
    CHECK(buffer.available() == static_cast<std::streamsize>(payload.size()));
    input.get();
    CHECK(buffer.available() ==
          static_cast<std::streamsize>(payload.size() - 1));
    CHECK(buffer.close() == &buffer);
    CHECK(buffer.available() == -1);
    return true;
}

bool test_setcompression(const fs::path& directory) {
    EdgeFileBuf unopened;
    CHECK(unopened.setcompression(Z_DEFAULT_COMPRESSION) == Z_STREAM_ERROR);

    const std::string path = (directory / "compression.gz").string();
    gzofstream output(path.c_str(), std::ios::out | std::ios::binary |
                                        std::ios::trunc);
    CHECK(output.is_open());
    CHECK(output.rdbuf()->setcompression(Z_BEST_SPEED, Z_DEFAULT_STRATEGY) ==
          Z_OK);
    output << "compressed payload";
    output.close();
    CHECK(!output.fail());
    CHECK(gzip_matches(path, "compressed payload"));
    return true;
}

bool test_external_buffer(const fs::path& directory) {
    const std::string output_path = (directory / "external.gz").string();
    std::array<char, 8> external_buffer{};
    EdgeFileBuf buffer;
    CHECK(buffer.setbuf(external_buffer.data(), external_buffer.size()) ==
          &buffer);
    CHECK(buffer.open(output_path.c_str(), std::ios::out | std::ios::binary |
                                               std::ios::trunc) == &buffer);
    std::ostream output(&buffer);
    output << "external buffer payload";
    output.flush();
    CHECK(output.good());
    CHECK(buffer.close() == &buffer);
    CHECK(gzip_matches(output_path, "external buffer payload"));

    const std::string input_path = (directory / "external_input.gz").string();
    CHECK(write_gzip(input_path, "external input"));
    EdgeFileBuf reader;
    CHECK(reader.setbuf(external_buffer.data(), external_buffer.size()) ==
          &reader);
    CHECK(reader.open(input_path.c_str(), std::ios::in | std::ios::binary) ==
          &reader);
    std::istream input(&reader);
    const std::string actual{std::istreambuf_iterator<char>(input),
                             std::istreambuf_iterator<char>()};
    CHECK(actual == "external input");
    CHECK(reader.close() == &reader);
    return true;
}

bool test_deleting_destructor(const fs::path& directory) {
    const std::string path = (directory / "deleted.gz").string();
    gzfilebuf* buffer = new gzfilebuf();
    CHECK(buffer->open(path.c_str(), std::ios::out | std::ios::binary |
                                         std::ios::trunc) == buffer);
    {
        std::ostream output(buffer);
        output << "deleted payload";
        output.flush();
        CHECK(output.good());
    }
    delete buffer;
    CHECK(gzip_matches(path, "deleted payload"));

    gzfilebuf* closed = new gzfilebuf();
    delete closed;
    return true;
}

bool test_underflow(const fs::path& directory) {
    const std::string path = (directory / "underflow.gz").string();
    CHECK(write_gzip(path, "ABC"));

    EdgeFileBuf buffer;
    CHECK(buffer.open(path.c_str(), std::ios::in | std::ios::binary) ==
          &buffer);
    std::istream input(&buffer);
    CHECK(input.peek() == 'A');
    CHECK(buffer.underflow() == std::char_traits<char>::to_int_type('A'));
    input.get();
    CHECK(buffer.underflow() == std::char_traits<char>::to_int_type('B'));
    CHECK(buffer.close() == &buffer);

    EdgeFileBuf unopened;
    CHECK(unopened.underflow() == std::char_traits<char>::eof());

    const std::string output_path = (directory / "underflow_out.gz").string();
    EdgeFileBuf output_only;
    CHECK(output_only.open(output_path.c_str(), std::ios::out |
                                                    std::ios::binary |
                                                    std::ios::trunc) ==
          &output_only);
    CHECK(output_only.underflow() == std::char_traits<char>::eof());
    CHECK(output_only.close() == &output_only);
    return true;
}

bool test_open_modes(const fs::path& directory) {
    const std::string path = (directory / "modes.gz").string();
    EdgeFileBuf modes;
    CHECK(modes.accepts(std::ios::in));
    CHECK(modes.accepts(std::ios::out));
    CHECK(modes.accepts(std::ios::out | std::ios::app));
    CHECK(modes.accepts(std::ios::out | std::ios::trunc));
    CHECK(modes.accepts(std::ios::out | std::ios::binary));
    CHECK(!modes.accepts(std::ios::in | std::ios::out));
    CHECK(!modes.accepts(static_cast<std::ios_base::openmode>(0)));

    EdgeFileBuf buffer;
    CHECK(buffer.open(path.c_str(), std::ios::out | std::ios::binary |
                                        std::ios::trunc) == &buffer);
    CHECK(buffer.open(path.c_str(), std::ios::out) == nullptr);
    CHECK(buffer.close() == &buffer);
    CHECK(buffer.close() == nullptr);

    EdgeFileBuf invalid;
    CHECK(invalid.open(path.c_str(), std::ios::in | std::ios::out) == nullptr);
    const std::string missing =
        (directory / "missing_directory" / "file.gz").string();
    CHECK(invalid.open(missing.c_str(), std::ios::out) == nullptr);
    CHECK(invalid.attach(-1, std::ios::in | std::ios::out) == nullptr);

#ifndef _WIN32
    const int raw_fd = ::open(path.c_str(), O_RDONLY);
    CHECK(raw_fd >= 0);
    EdgeFileBuf attached;
    CHECK(attached.attach(raw_fd, std::ios::in | std::ios::binary) ==
          &attached);
    CHECK(attached.attach(raw_fd, std::ios::in) == nullptr);
    CHECK(attached.close() == &attached);
#else
    (void)path;
#endif
    return true;
}

bool test_corrupt_input(const fs::path& directory) {
    const std::string empty_path = (directory / "empty.gz").string();
    CHECK(write_gzip(empty_path, ""));
    {
        gzifstream input(empty_path.c_str(), std::ios::in | std::ios::binary);
        CHECK(input.is_open());
        const std::string contents{std::istreambuf_iterator<char>(input),
                                   std::istreambuf_iterator<char>()};
        CHECK(contents.empty());
        input.close();
        CHECK(!input.fail());
    }

    const std::string plain_path = (directory / "plain.gz").string();
    std::ofstream(plain_path) << "this is not gzip data";
    {
        gzifstream input(plain_path.c_str(), std::ios::in | std::ios::binary);
        CHECK(input.is_open());
        const std::string contents{std::istreambuf_iterator<char>(input),
                                   std::istreambuf_iterator<char>()};
        CHECK(contents == "this is not gzip data");
        input.close();
    }

    const std::string truncated_path = (directory / "truncated.gz").string();
    const std::string payload(100000, 'Q');
    CHECK(write_gzip(truncated_path, payload));
    std::error_code error;
    fs::resize_file(truncated_path, 10, error);
    CHECK(!error);
    {
        gzifstream input(truncated_path.c_str(),
                         std::ios::in | std::ios::binary);
        CHECK(input.is_open());
        const std::string contents{std::istreambuf_iterator<char>(input),
                                   std::istreambuf_iterator<char>()};
        CHECK(contents != payload);
        CHECK(contents.size() < payload.size());
        input.close();
    }
    return true;
}

#ifndef _WIN32

bool test_stream_failures(const fs::path& directory) {
    const std::string missing = (directory / "absent.gz").string();
    gzifstream input;
    CHECK(!input.is_open());
    input.open(missing.c_str(), std::ios::in | std::ios::binary);
    CHECK(input.fail());
    input.clear();

    const std::string input_path = (directory / "stream_input.gz").string();
    CHECK(write_gzip(input_path, "stream payload"));
    gzifstream attached(input_path.c_str(), std::ios::in | std::ios::binary);
    CHECK(attached.is_open());
    attached.attach(-1, std::ios::in | std::ios::binary);
    CHECK(attached.fail());
    attached.clear();
    attached.close();
    CHECK(!attached.fail());

    gzofstream output;
    CHECK(!output.is_open());
    output.open((directory / "missing_directory" / "out.gz").c_str(),
                std::ios::out | std::ios::binary);
    CHECK(output.fail());
    output.clear();

    const std::string output_path = (directory / "stream_output.gz").string();
    gzofstream attached_output(output_path.c_str(), std::ios::out |
                                                        std::ios::binary |
                                                        std::ios::trunc);
    CHECK(attached_output.is_open());
    attached_output.attach(-1, std::ios::out | std::ios::binary);
    CHECK(attached_output.fail());
    attached_output.clear();
    attached_output.close();
    CHECK(!attached_output.fail());

    const int raw_fd = ::open(input_path.c_str(), O_RDONLY);
    CHECK(raw_fd >= 0);
    gzifstream closed_descriptor;
    closed_descriptor.attach(raw_fd, std::ios::in | std::ios::binary);
    CHECK(closed_descriptor.is_open());
    ::close(raw_fd);
    closed_descriptor.close();
    CHECK(closed_descriptor.fail());

#ifdef __linux__
    if (fs::exists("/dev/full")) {
        gzofstream full("/dev/full", std::ios::out | std::ios::binary |
                                         std::ios::trunc);
        CHECK(full.is_open());
        std::string payload(1 << 20, 'x');
        std::uint32_t state = 12345;
        for (char& byte : payload) {
            state = state * 1103515245U + 12345U;
            byte = static_cast<char>(state >> 16);
        }
        full.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        full.close();
        CHECK(!full.is_open());
        CHECK(full.fail());
    }
#endif
    return true;
}

bool test_stream_constructors(const fs::path& directory) {
    const std::string input_path = (directory / "constructor_input.gz").string();
    CHECK(write_gzip(input_path, "constructor payload"));

    gzifstream default_input;
    CHECK(!default_input.is_open());
    gzifstream name_input(input_path.c_str(),
                          std::ios::in | std::ios::binary);
    CHECK(name_input.is_open());
    const std::string named{std::istreambuf_iterator<char>(name_input),
                            std::istreambuf_iterator<char>()};
    CHECK(named == "constructor payload");
    name_input.close();
    CHECK(!name_input.fail());

    const int input_fd = ::open(input_path.c_str(), O_RDONLY);
    CHECK(input_fd >= 0);
    gzifstream descriptor_input(input_fd, std::ios::in | std::ios::binary);
    CHECK(descriptor_input.is_open());
    const std::string descriptor{std::istreambuf_iterator<char>(descriptor_input),
                                 std::istreambuf_iterator<char>()};
    CHECK(descriptor == "constructor payload");
    descriptor_input.close();
    CHECK(!descriptor_input.fail());

    gzofstream default_output;
    CHECK(!default_output.is_open());
    const std::string named_path = (directory / "named_output.gz").string();
    gzofstream name_output(named_path.c_str(), std::ios::out |
                                                   std::ios::binary |
                                                   std::ios::trunc);
    CHECK(name_output.is_open());
    name_output << "named output";
    name_output.close();
    CHECK(!name_output.fail());
    CHECK(gzip_matches(named_path, "named output"));

    const std::string descriptor_path =
        (directory / "descriptor_output.gz").string();
    const int output_fd =
        ::open(descriptor_path.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0600);
    CHECK(output_fd >= 0);
    gzofstream descriptor_output(output_fd, std::ios::out | std::ios::binary);
    CHECK(descriptor_output.is_open());
    descriptor_output << "descriptor output";
    descriptor_output.close();
    CHECK(!descriptor_output.fail());
    CHECK(gzip_matches(descriptor_path, "descriptor output"));
    return true;
}

bool test_derived_constructors(const fs::path& directory) {
    const std::string input_path = (directory / "derived_input.gz").string();
    CHECK(write_gzip(input_path, "derived payload"));

    {
        DerivedIfstream default_input;
        CHECK(!default_input.is_open());
        DerivedIfstream name_input(input_path.c_str(),
                                   std::ios::in | std::ios::binary);
        CHECK(name_input.is_open());
        const std::string named{std::istreambuf_iterator<char>(name_input),
                                std::istreambuf_iterator<char>()};
        CHECK(named == "derived payload");
        name_input.close();
    }

    {
        const int input_fd = ::open(input_path.c_str(), O_RDONLY);
        CHECK(input_fd >= 0);
        DerivedIfstream descriptor_input(input_fd,
                                         std::ios::in | std::ios::binary);
        CHECK(descriptor_input.is_open());
        const std::string descriptor{
            std::istreambuf_iterator<char>(descriptor_input),
            std::istreambuf_iterator<char>()};
        CHECK(descriptor == "derived payload");
        descriptor_input.close();
    }

    {
        DerivedOfstream default_output;
        CHECK(!default_output.is_open());
    }

    const std::string named_path = (directory / "derived_named.gz").string();
    {
        DerivedOfstream name_output(named_path.c_str(), std::ios::out |
                                                            std::ios::binary |
                                                            std::ios::trunc);
        CHECK(name_output.is_open());
        name_output << "derived named output";
        name_output.close();
    }
    CHECK(gzip_matches(named_path, "derived named output"));

    const std::string descriptor_path =
        (directory / "derived_descriptor.gz").string();
    const int output_fd =
        ::open(descriptor_path.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0600);
    CHECK(output_fd >= 0);
    {
        DerivedOfstream descriptor_output(output_fd, std::ios::out |
                                                         std::ios::binary);
        CHECK(descriptor_output.is_open());
        descriptor_output << "derived descriptor output";
        descriptor_output.close();
    }
    CHECK(gzip_matches(descriptor_path, "derived descriptor output"));
    return true;
}

#endif

} // namespace

int main() {
    try {
        TemporaryDirectory directory;
        if (directory.path().empty()) {
            std::cerr << "could not create a unique temporary test directory"
                      << std::endl;
            return 2;
        }

        bool passed = true;
        if (!test_destructor_flushes(directory.path())) passed = false;
        if (!test_unbuffered_output(directory.path())) passed = false;
        if (!test_unbuffered_input(directory.path())) passed = false;
        if (!test_showmanyc(directory.path())) passed = false;
        if (!test_setcompression(directory.path())) passed = false;
        if (!test_external_buffer(directory.path())) passed = false;
        if (!test_deleting_destructor(directory.path())) passed = false;
        if (!test_underflow(directory.path())) passed = false;
        if (!test_open_modes(directory.path())) passed = false;
        if (!test_corrupt_input(directory.path())) passed = false;
#ifndef _WIN32
        if (!test_stream_failures(directory.path())) passed = false;
        if (!test_stream_constructors(directory.path())) passed = false;
        if (!test_derived_constructors(directory.path())) passed = false;
#endif
        if (!passed) return 1;
        std::cout << "legacy zfstream edge tests passed" << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "legacy zfstream edge test exception: " << error.what()
                  << std::endl;
        return 2;
    }
}
