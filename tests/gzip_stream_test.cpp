#include "infra/GzipInputStream.h"
#include "infra/GzipOutputStream.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <system_error>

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

class DerivedInputStream : public GzipInputStream {
  public:
    using GzipInputStream::GzipInputStream;
};

class DerivedOutputStream : public GzipOutputStream {
  public:
    using GzipOutputStream::GzipOutputStream;
};

class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        const fs::path parent = fs::temp_directory_path();
        for (unsigned int attempt = 0; attempt < 100; attempt++) {
            const fs::path candidate = parent / ("gcta_gzip_stream_test_" + std::to_string(attempt));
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

bool read_file(const fs::path& path, std::string& contents) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return false;
    contents.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    return !input.bad();
}

bool write_gzip(const fs::path& path, const std::string& contents,
                std::ios_base::openmode mode = std::ios::out | std::ios::binary | std::ios::trunc) {
    GzipOutputStream output(path.string().c_str(), mode);
    CHECK(output.is_open());
    output.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    const bool write_succeeded = output.good();
    output.close();
    return write_succeeded && !output.fail() && !output.is_open();
}

bool gzip_matches(const fs::path& path, const std::string& expected) {
    GzipInputStream input(path.string().c_str(), std::ios::in | std::ios::binary);
    CHECK(input.is_open());
    const std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    const bool read_succeeded = !input.bad();
    input.close();
    return read_succeeded && !input.fail() && !input.is_open() && actual == expected;
}

bool test_path_roundtrip(const fs::path& directory) {
    const fs::path path = directory / "roundtrip.gz";
    std::string payload = "first line\n";
    payload.append("binary\0data\n", 12);

    GzipOutputStream output;
    CHECK(!output.is_open());
    output.open(path.string().c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    CHECK(output.is_open());
    CHECK(output.good());
    output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    output.close();
    CHECK(!output.fail());
    CHECK(!output.is_open());

    std::string raw;
    CHECK(read_file(path, raw));
    CHECK(raw.size() >= 2);
    CHECK(static_cast<unsigned char>(raw[0]) == 0x1f);
    CHECK(static_cast<unsigned char>(raw[1]) == 0x8b);
    CHECK(gzip_matches(path, payload));

    GzipInputStream input;
    input.open(path.string().c_str(), std::ios::in | std::ios::binary);
    CHECK(input.is_open());
    input.open(path.string().c_str());
    CHECK(input.fail());
    CHECK(input.is_open());
    input.clear();
    input.close();
    CHECK(!input.fail());

    GzipInputStream missing;
    missing.open((directory / "missing.gz").string().c_str());
    CHECK(!missing.is_open());
    CHECK(missing.fail());
    GzipInputStream null_input;
    null_input.open(nullptr);
    CHECK(null_input.fail());
    GzipInputStream invalid_input;
    invalid_input.open(path.string().c_str(), std::ios::in | std::ios::out);
    CHECK(invalid_input.fail());
    return true;
}

bool test_append_and_truncation(const fs::path& directory) {
    const fs::path path = directory / "append.gz";
    CHECK(write_gzip(path, "first\n"));
    CHECK(write_gzip(path, "second\n", std::ios::out | std::ios::binary | std::ios::app));
    CHECK(gzip_matches(path, "first\nsecond\n"));
    CHECK(write_gzip(path, "replacement\n"));
    CHECK(gzip_matches(path, "replacement\n"));
    return true;
}

bool test_plain_and_empty_input(const fs::path& directory) {
    const fs::path plain_path = directory / "plain.txt";
    const std::string plain = "x + y\nmin\n x\nend\n";
    std::ofstream(plain_path, std::ios::binary) << plain;
    CHECK(gzip_matches(plain_path, plain));

    const fs::path empty_plain = directory / "empty.txt";
    std::ofstream(empty_plain, std::ios::binary);
    CHECK(gzip_matches(empty_plain, ""));

    const fs::path empty_gzip = directory / "empty.gz";
    CHECK(write_gzip(empty_gzip, ""));
    CHECK(gzip_matches(empty_gzip, ""));
    return true;
}

bool test_reopen(const fs::path& directory) {
    const fs::path first = directory / "first.gz";
    const fs::path second = directory / "second.gz";
    CHECK(write_gzip(first, "first"));
    CHECK(write_gzip(second, "second"));

    GzipInputStream input;
    input.open(first.string().c_str());
    std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    CHECK(actual == "first");
    input.clear();
    input.close();
    input.open(second.string().c_str());
    actual.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    CHECK(actual == "second");
    input.close();
    CHECK(!input.fail());

    GzipOutputStream output;
    output.open((directory / "reopen-first.gz").string().c_str());
    output << "first";
    output.close();
    output.open((directory / "reopen-second.gz").string().c_str());
    output << "second";
    output.close();
    CHECK(!output.fail());
    CHECK(gzip_matches(directory / "reopen-first.gz", "first"));
    CHECK(gzip_matches(directory / "reopen-second.gz", "second"));
    return true;
}

bool test_destructor_close(const fs::path& directory) {
    const fs::path path = directory / "destructor.gz";
    {
        GzipOutputStream output(path.string().c_str());
        output << "destructor payload";
    }
    CHECK(gzip_matches(path, "destructor payload"));

    GzipInputStream input;
    input.close();
    CHECK(input.fail());
    GzipOutputStream output;
    output.close();
    CHECK(output.fail());
    return true;
}

bool test_corrupt_input(const fs::path& directory) {
    const fs::path path = directory / "truncated.gz";
    const std::string payload(100000, 'Q');
    CHECK(write_gzip(path, payload));
    std::error_code error;
    fs::resize_file(path, 10, error);
    CHECK(!error);

    bool threw = false;
    bool completed = false;
    std::string actual;
    try {
        GzipInputStream input(path.string().c_str(), std::ios::in | std::ios::binary);
        CHECK(input.is_open());
        actual.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
        completed = true;
        input.close();
    } catch (const std::ios_base::failure&) {
        threw = true;
    }
    CHECK(threw || (completed && actual.size() < payload.size()));
    return true;
}

bool test_stream_failures(const fs::path& directory) {
    GzipOutputStream missing;
    missing.open((directory / "missing-directory" / "out.gz").string().c_str());
    CHECK(!missing.is_open());
    CHECK(missing.fail());

    GzipOutputStream null_output;
    null_output.open(nullptr);
    CHECK(null_output.fail());
    GzipOutputStream invalid_output;
    invalid_output.open((directory / "invalid.gz").string().c_str(), std::ios::in);
    CHECK(invalid_output.fail());
    invalid_output.clear();
    invalid_output.open((directory / "invalid.gz").string().c_str(), std::ios::out | std::ios::app | std::ios::trunc);
    CHECK(invalid_output.fail());

#ifdef __linux__
    if (fs::exists("/dev/full")) {
        GzipOutputStream full("/dev/full", std::ios::out | std::ios::binary | std::ios::trunc);
        CHECK(full.is_open());
        const std::string payload(1 << 20, 'x');
        full.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        full.close();
        CHECK(!full.is_open());
        CHECK(full.fail());
    }
#endif
    return true;
}

bool test_derived_streams(const fs::path& directory) {
    const fs::path path = directory / "derived.gz";
    {
        DerivedOutputStream output(path.string().c_str());
        output << "derived";
    }
    {
        DerivedInputStream input(path.string().c_str());
        const std::string actual{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
        CHECK(actual == "derived");
    }

    GzipInputStream* input = new DerivedInputStream;
    delete input;
    GzipOutputStream* output = new DerivedOutputStream;
    delete output;
    return true;
}

bool test_chunk_determinism(const fs::path& directory) {
    std::string payload;
    for (int row = 0; row < 1000; row++) payload += std::to_string(row) + "\tvalue\n";
    const fs::path whole_path = directory / "whole.gz";
    const fs::path chunks_path = directory / "chunks.gz";
    CHECK(write_gzip(whole_path, payload));

    GzipOutputStream chunks(chunks_path.string().c_str());
    std::size_t start = 0;
    while (start < payload.size()) {
        const std::size_t end = payload.find('\n', start);
        const std::size_t size = end - start;
        chunks.write(payload.data() + start, static_cast<std::streamsize>(size));
        chunks.put('\n');
        start = end + 1;
    }
    chunks.close();
    CHECK(!chunks.fail());

    std::string whole;
    std::string chunked;
    CHECK(read_file(whole_path, whole));
    CHECK(read_file(chunks_path, chunked));
    CHECK(whole == chunked);
    CHECK(gzip_matches(chunks_path, payload));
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
        if (!test_path_roundtrip(directory.path())) passed = false;
        if (!test_append_and_truncation(directory.path())) passed = false;
        if (!test_plain_and_empty_input(directory.path())) passed = false;
        if (!test_reopen(directory.path())) passed = false;
        if (!test_destructor_close(directory.path())) passed = false;
        if (!test_corrupt_input(directory.path())) passed = false;
        if (!test_stream_failures(directory.path())) passed = false;
        if (!test_derived_streams(directory.path())) passed = false;
        if (!test_chunk_determinism(directory.path())) passed = false;
        if (!passed) return 1;
        std::cout << "gzip stream tests passed" << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "gzip stream test exception: " << error.what() << std::endl;
        return 2;
    }
}
