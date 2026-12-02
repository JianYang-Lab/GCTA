#include "analysis/ld/LDPruning.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class Capture {
  public:
    Capture() : previous(std::cout.rdbuf(output.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous);
    }
    std::string str() {
        std::cout.flush();
        return output.str();
    }

  private:
    std::ostringstream output;
    std::streambuf* previous;
};

template <typename Callback>
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

bool readFile(const std::filesystem::path& path, std::string& contents) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return false;
    std::ostringstream output_stream;
    output_stream << input.rdbuf();
    contents = output_stream.str();
    return input.good() || input.eof();
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path = base / ("gcta_ld_pruning_legacy_" + std::to_string(stamp) + "_" +
                           std::to_string(attempt));
            if (std::filesystem::create_directory(path)) return;
        }
        path.clear();
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return !path.empty();
    }

    std::filesystem::path path;
};

// Columns 0 and 1 are equal, columns 3 and 4 are equal, and columns 6 and 7
// are equal; every other pair is orthogonal. Primary pruning over 0..6 removes
// positions 1 and 4. Secondary pruning repeats that block and adds 6..8, which
// removes position 7. The expected union is therefore 1, 4 and 7.
bool testLegacyDriver() {
    TempDirectory temporary_directory;
    if (!check(temporary_directory.valid(), "could not create a temporary directory")) return false;

    const std::vector<float> patternA{1, 1, 1, 1, -1, -1, -1, -1};
    const std::vector<float> patternB{1, 1, -1, -1, 1, 1, -1, -1};
    const std::vector<float> patternC{1, -1, 1, -1, 1, -1, 1, -1};
    const std::vector<float> patternD{1, 1, -1, -1, -1, -1, 1, 1};
    const std::vector<float> patternF{1, -1, -1, 1, 1, -1, -1, 1};
    const std::vector<std::vector<float>> columns{patternA, patternA, patternC, patternB, patternB, patternD, patternF, patternF, patternA};

    std::vector<float> genotypes;
    for (std::size_t row = 0; row < patternA.size(); row++) {
        for (const std::vector<float>& column : columns) genotypes.push_back(column[row]);
    }

    const std::vector<int> primaryPoints{0, 6};
    const std::vector<int> secondaryPoints{0, 6, 8};
    const std::vector<int> include{5, 1, 8, 3, 0, 7, 2, 9, 4};
    const std::vector<int> chromosomes(12, 1);
    const std::vector<std::string> markerNames{
        "snp0", "snp1", "snp2", "snp3", "snp4", "snp5",
        "snp6", "snp7", "snp8", "snp9", "snp10", "snp11"};
    const std::vector<std::string> expectedRemoved{"snp1", "snp0", "snp9"};
    const std::vector<int> expectedRetained{5, 8, 3, 7, 2, 4};
    const std::filesystem::path prefix = temporary_directory.path / "prune";

    std::vector<int> retained = include;
    std::vector<std::string> callbackNames;
    int callbackCalls = 0;
    auto removeCallback = [&](const std::vector<std::string>& names) {
        callbackCalls++;
        callbackNames = names;
        const std::set<std::string> removed(names.begin(), names.end());
        retained.erase(std::remove_if(retained.begin(), retained.end(),
                                      [&](int index) { return removed.count(markerNames[index]) != 0; }),
                       retained.end());
    };

    const std::string log = captureStdout([&]() {
        LDPruning::runLegacy(genotypes.data(), 8, 9, primaryPoints, secondaryPoints, include,
                             chromosomes, 0.2, markerNames, retained, prefix.string(), removeCallback);
    });

    if (!check(callbackCalls == 1, "remove callback was not invoked exactly once")) return false;
    if (!check(callbackNames == expectedRemoved,
               "remove callback did not receive the sorted unique marker names")) return false;
    if (!check(retained == expectedRetained, "retained markers differ from the fixture oracle")) {
        return false;
    }

    std::string output;
    if (!check(readFile(prefix.string() + ".prune.in", output), "could not read .prune.in")) {
        return false;
    }
    const std::string expectedOutput = "snp5\nsnp8\nsnp3\nsnp7\nsnp2\nsnp4\n\n";
    if (!check(output == expectedOutput, ".prune.in bytes differ from the fixture oracle")) {
        return false;
    }
    if (!check(!std::filesystem::exists(prefix.string() + ".prune.out"),
               "unexpected .prune.out file")) {
        return false;
    }

    const std::string expectedLog = "\nPruning SNPs for LD ...\n"
                                    "After LD-pruning, 6 SNPs remain.\n"
                                    "The list of 6 LD-pruned SNPs (pruned in) has been saved in the file [" +
                                    prefix.string() + ".prune.in].\n";
    if (!check(log == expectedLog, "legacy LD pruning logs differ from the fixture oracle")) {
        return false;
    }

    return true;
}

} // namespace

int main() {
    return testLegacyDriver() ? 0 : 1;
}
