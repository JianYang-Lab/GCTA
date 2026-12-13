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
    Capture() : previous_(std::cout.rdbuf(output_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous_);
    }
    std::string str() {
        std::cout.flush();
        return output_.str();
    }

  private:
    std::ostringstream output_;
    std::streambuf* previous_;
};

template <typename Callback>
std::string capture_stdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

bool read_file(const std::filesystem::path& path, std::string& contents) {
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
            path_ = base / ("gcta_ld_pruning_legacy_" + std::to_string(stamp) + "_" +
                            std::to_string(attempt));
            if (std::filesystem::create_directory(path_)) return;
        }
        path_.clear();
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    bool valid() const {
        return !path_.empty();
    }

    std::filesystem::path path_;
};

// Columns 0 and 1 are equal, columns 3 and 4 are equal, and columns 6 and 7
// are equal; every other pair is orthogonal. Primary pruning over 0..6 removes
// positions 1 and 4. Secondary pruning repeats that block and adds 6..8, which
// removes position 7. The expected union is therefore 1, 4 and 7.
bool test_legacy_driver() {
    TempDirectory temporary_directory;
    if (!check(temporary_directory.valid(), "could not create a temporary directory")) return false;

    const std::vector<float> pattern_a{1, 1, 1, 1, -1, -1, -1, -1};
    const std::vector<float> pattern_b{1, 1, -1, -1, 1, 1, -1, -1};
    const std::vector<float> pattern_c{1, -1, 1, -1, 1, -1, 1, -1};
    const std::vector<float> pattern_d{1, 1, -1, -1, -1, -1, 1, 1};
    const std::vector<float> pattern_f{1, -1, -1, 1, 1, -1, -1, 1};
    const std::vector<std::vector<float>> columns{pattern_a, pattern_a, pattern_c, pattern_b, pattern_b, pattern_d, pattern_f, pattern_f, pattern_a};

    std::vector<float> genotypes;
    for (std::size_t row = 0; row < pattern_a.size(); row++) {
        for (const std::vector<float>& column : columns) genotypes.push_back(column[row]);
    }

    const std::vector<int> primary_points{0, 6};
    const std::vector<int> secondary_points{0, 6, 8};
    const std::vector<int> include{5, 1, 8, 3, 0, 7, 2, 9, 4};
    const std::vector<int> chromosomes(12, 1);
    const std::vector<std::string> marker_names{
        "snp0", "snp1", "snp2", "snp3", "snp4", "snp5",
        "snp6", "snp7", "snp8", "snp9", "snp10", "snp11"};
    const std::vector<std::string> expected_removed{"snp1", "snp0", "snp9"};
    const std::vector<int> expected_retained{5, 8, 3, 7, 2, 4};
    const std::filesystem::path prefix = temporary_directory.path_ / "prune";

    std::vector<int> retained = include;
    std::vector<std::string> callback_names;
    int callback_calls = 0;
    auto remove_callback = [&](const std::vector<std::string>& names) {
        callback_calls++;
        callback_names = names;
        const std::set<std::string> removed(names.begin(), names.end());
        retained.erase(std::remove_if(retained.begin(), retained.end(),
                                      [&](int index) { return removed.count(marker_names[index]) != 0; }),
                       retained.end());
    };

    const std::string log = capture_stdout([&]() {
        ld_pruning::run_legacy(genotypes.data(), 8, 9, primary_points, secondary_points, include,
                               chromosomes, 0.2, marker_names, retained, prefix.string(), remove_callback);
    });

    if (!check(callback_calls == 1, "remove callback was not invoked exactly once")) return false;
    if (!check(callback_names == expected_removed,
               "remove callback did not receive the sorted unique marker names")) return false;
    if (!check(retained == expected_retained, "retained markers differ from the fixture oracle")) {
        return false;
    }

    std::string output;
    if (!check(read_file(prefix.string() + ".prune.in", output), "could not read .prune.in")) {
        return false;
    }
    const std::string expected_output = "snp5\nsnp8\nsnp3\nsnp7\nsnp2\nsnp4\n\n";
    if (!check(output == expected_output, ".prune.in bytes differ from the fixture oracle")) {
        return false;
    }
    if (!check(!std::filesystem::exists(prefix.string() + ".prune.out"),
               "unexpected .prune.out file")) {
        return false;
    }

    const std::string expected_log = "\nPruning SNPs for LD ...\n"
                                     "After LD-pruning, 6 SNPs remain.\n"
                                     "The list of 6 LD-pruned SNPs (pruned in) has been saved in the file [" +
                                     prefix.string() + ".prune.in].\n";
    if (!check(log == expected_log, "legacy LD pruning logs differ from the fixture oracle")) {
        return false;
    }

    return true;
}

// Direct oracle for the correlated-marker helper. Equal occurrence counts keep
// the original (higher-index) member of each pair, while a strictly larger
// count wins the swap regardless of the marker order.
bool test_correlated_markers_counts() {
    {
        // All three markers are pairwise correlated, so every count is two and
        // no pair is swapped; the removal set holds the higher-index markers.
        const int size = 3;
        std::vector<float> rsq(size * size, 0.0f);
        for (int i = 0; i < size; i++) {
            for (int j = 0; j < i; j++) rsq[i * size + j] = 0.9f;
        }
        const std::vector<int> expected{11, 12};
        const std::vector<int> actual = ld_pruning::correlated_markers(size, 10, rsq.data(), 0.2);
        if (!check(actual == expected, "correlated_markers did not keep the stable tie order")) {
            return false;
        }
    }
    {
        // Marker 20 occurs in all three pairs (count three) while every partner
        // occurs once, so each pair must swap toward marker 20.
        const int size = 4;
        std::vector<float> rsq(size * size, 0.0f);
        for (int i = 1; i < size; i++) rsq[i * size] = 0.9f;
        const std::vector<int> expected{20};
        const std::vector<int> actual = ld_pruning::correlated_markers(size, 20, rsq.data(), 0.2);
        if (!check(actual == expected, "correlated_markers did not swap toward the larger count")) {
            return false;
        }
    }
    return true;
}

} // namespace

int main() {
    if (!test_correlated_markers_counts()) return 1;
    return test_legacy_driver() ? 0 : 1;
}
