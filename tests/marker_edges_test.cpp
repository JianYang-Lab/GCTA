#ifndef _WIN32
#include "data/individual/formats/BgenPayload.h"

#include <zstd.h>
#endif

#include "data/individual/ReferenceData.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

#ifndef _WIN32
template <typename T>
void append(std::vector<uint8_t>& output, const T& value) {
    const size_t offset = output.size();
    output.resize(offset + sizeof(T));
    std::memcpy(output.data() + offset, &value, sizeof(T));
}

std::vector<uint8_t> zstd_compress(const std::vector<uint8_t>& payload) {
    std::vector<uint8_t> compressed(ZSTD_compressBound(payload.size()));
    const size_t size = ZSTD_compress(compressed.data(), compressed.size(), payload.data(), payload.size(), 3);
    if (ZSTD_isError(size)) return {};
    compressed.resize(size);
    return compressed;
}

std::vector<uint8_t> zstd_compress_without_size(const std::vector<uint8_t>& payload) {
    ZSTD_CCtx* context = ZSTD_createCCtx();
    if (context == nullptr) return {};
    ZSTD_CCtx_setParameter(context, ZSTD_c_contentSizeFlag, 0);
    ZSTD_CCtx_setParameter(context, ZSTD_c_compressionLevel, 3);
    std::vector<uint8_t> compressed(ZSTD_compressBound(payload.size()));
    const size_t size = ZSTD_compress2(
        context, compressed.data(), compressed.size(), payload.data(), payload.size());
    ZSTD_freeCCtx(context);
    if (ZSTD_isError(size)) return {};
    compressed.resize(size);
    return compressed;
}

std::vector<uint8_t> compressed_record(const std::vector<uint8_t>& payload, const std::vector<uint8_t>& compressed) {
    std::vector<uint8_t> record;
    append(record, static_cast<uint32_t>(compressed.size() + sizeof(uint32_t)));
    append(record, static_cast<uint32_t>(payload.size()));
    record.insert(record.end(), compressed.begin(), compressed.end());
    return record;
}

bool expect_fatal(const std::function<void()>& action, const std::string& diagnostic) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_bgen_payload_edge_" + std::to_string(getpid()) + "_" +
                       std::to_string(case_index++) + ".log");
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork payload error test");
    if (child == 0) {
        const std::string gcov_prefix =
            (std::filesystem::temp_directory_path() / ("gcta_bgen_payload_gcov_" + std::to_string(getpid()))).string();
        setenv("GCOV_PREFIX", gcov_prefix.c_str(), 1);
        setenv("GCOV_PREFIX_STRIP", "0", 1);
        if (!freopen(path.c_str(), "w", stdout) || !freopen(path.c_str(), "w", stderr)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for payload error test");
    std::ifstream stream(path);
    const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    std::filesystem::remove(path);
    return check(WIFEXITED(status) && WEXITSTATUS(status) != 0, "invalid payload was accepted") &&
           check(contents.find(diagnostic) != std::string::npos, "payload diagnostic differs: " + contents);
}

bool test_zstd_errors() {
    const std::vector<uint8_t> payload{1, 2, 3, 4, 5, 6, 7};
    const std::vector<uint8_t> unknown = zstd_compress_without_size(payload);
    if (!check(!unknown.empty(), "could not build a zstd frame without content size")) return false;
    if (!check(ZSTD_getFrameContentSize(unknown.data(), unknown.size()) == ZSTD_CONTENTSIZE_UNKNOWN,
               "zstd frame content size is unexpectedly known")) return false;
    const std::vector<uint8_t> unknown_record = compressed_record(payload, unknown);
    if (!expect_fatal([&] { BgenPayload decoded(2, unknown_record.data(), unknown_record.size(), "edge SNP"); },
                      "original size unknown in edge SNP")) return false;

    std::vector<uint8_t> corrupted = zstd_compress(payload);
    if (!check(corrupted.size() > 6, "compressed zstd frame is too short")) return false;
    corrupted.resize(corrupted.size() - 1);
    const std::vector<uint8_t> corrupted_record = compressed_record(payload, corrupted);
    return expect_fatal([&] { BgenPayload decoded(2, corrupted_record.data(), corrupted_record.size(), "edge SNP"); },
                        "decompressing genotype error");
}
#endif

class DummyReferenceData : public ReferenceData {
  public:
    static int destroyed_;
    ~DummyReferenceData() override {
        destroyed_++;
    }

  private:
    void load() override {
    }
};

int DummyReferenceData::destroyed_ = 0;

bool test_virtual_destructor() {
    DummyReferenceData::destroyed_ = 0;
    ReferenceData* data = new DummyReferenceData();
    delete data;
    return check(DummyReferenceData::destroyed_ == 1, "reference data destructor was not dispatched virtually");
}

} // namespace

int main() {
    bool passed = test_virtual_destructor();
#ifndef _WIN32
    passed = test_zstd_errors() && passed;
#endif
    if (!passed) return 1;
    std::cout << "marker edge tests passed" << std::endl;
    return 0;
}
