// Regression test for batching the LD matrix window reads. Production keeps
// the 256 MiB budget, so the runs here lower LD::Options::batch_bytes_ to a
// few marker columns and compare the .zld bytes and progress lines against a
// single-batch baseline. The fixture has several windows per chromosome, a
// single-marker chromosome and a final window that does not end a
// chromosome, so the batch end, the carry-over, the alone-processed
// single-window chromosome and the final alone-processed window all run.

#include "analysis/ld/LD.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr std::size_t SAMPLE_COUNT = 8;

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

void write_text(const std::filesystem::path& path, const std::string& content) {
    std::ofstream stream(path, std::ios::binary);
    stream << content;
}

std::filesystem::path suffix(const std::filesystem::path& prefix, const std::string& extension) {
    return std::filesystem::path(prefix.string() + extension);
}

void write_fixture(const std::filesystem::path& prefix) {
    write_text(suffix(prefix, ".fam"),
               "F1 I0 0 0 0 -9\nF1 I1 0 0 0 -9\nF1 I2 0 0 0 -9\nF1 I3 0 0 0 -9\n"
               "F1 I4 0 0 0 -9\nF1 I5 0 0 0 -9\nF1 I6 0 0 0 -9\nF1 I7 0 0 0 -9\n");
    write_text(suffix(prefix, ".bim"),
               "1 rs0 0 1000 A G\n1 rs1 0 2000 A G\n1 rs2 0 3001 A G\n"
               "2 rs3 0 5000 A G\n"
               "3 rs4 0 1000 A G\n3 rs5 0 2000 A G\n3 rs6 0 3002 A G\n3 rs7 0 4002 A G\n");

    const std::vector<std::vector<int>> markers = {
        {0, 1, 2, 0, 1, 2, 0, 1},
        {2, 1, 0, 2, 1, 0, 2, 1},
        {0, 0, 1, 1, 2, 2, 0, 1},
        {1, 1, 1, 1, 0, 0, 2, 2},
        {0, 1, 0, 1, 2, 2, 0, 1},
        {1, 2, 0, 1, 2, 0, 1, 2},
        {2, 2, 1, 1, 0, 0, 2, 1},
        {0, 1, 2, 0, 1, 2, 0, 2},
    };
    std::ofstream bed(suffix(prefix, ".bed"), std::ios::binary);
    const char header[3] = {'\x6c', '\x1b', '\x01'};
    bed.write(header, 3);
    for (const std::vector<int>& marker : markers) {
        for (std::size_t offset = 0; offset < marker.size(); offset += 4) {
            uint8_t packed = 0;
            for (std::size_t within = 0; within < 4 && offset + within < marker.size(); within++) {
                // PLINK BED codes: 00 homozygous A1, 10 heterozygous,
                // 11 homozygous A2; the fixture uses genotypes 2/1/0.
                const uint8_t code = marker[offset + within] == 2 ? 0 : (marker[offset + within] == 1 ? 2 : 3);
                packed |= static_cast<uint8_t>(code << (2 * within));
            }
            bed.put(static_cast<char>(packed));
        }
    }
}

void configure_inputs(const std::filesystem::path& prefix) {
    Pheno::InputOptions pheno_input;
    pheno_input.bfile_ = prefix.string();
    Pheno::configure_input(pheno_input);
    Marker::InputOptions marker_input;
    marker_input.bfile_ = prefix.string();
    Marker::configure_input(marker_input);
    Geno::InputOptions geno_input;
    geno_input.bfile_ = prefix.string();
    Geno::configure_input(geno_input);
}

std::string without_timings(const std::string& text) {
    std::istringstream lines(text);
    std::ostringstream kept;
    std::string line;
    while (std::getline(lines, line)) {
        if (line.find(" sec") == std::string::npos) kept << line << '\n';
    }
    return kept.str();
}

struct RunResult {
    std::string zld_;
    std::string console_;
};

RunResult run_matrix(const std::filesystem::path& prefix, const std::filesystem::path& output, int window_kb,
                     std::size_t batch_bytes) {
    configure_inputs(prefix);
    LD::Options options;
    options.output_file_ = output.string();
    options.window_kb_ = window_kb;
    options.batch_bytes_ = batch_bytes;

    std::ostringstream console;
    std::streambuf* saved = std::cout.rdbuf(console.rdbuf());
    LD::process_main(options);
    std::cout.rdbuf(saved);

    std::ifstream stream(output, std::ios::binary);
    RunResult result;
    result.zld_ = std::string(std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>());
    result.console_ = without_timings(console.str());
    return result;
}

std::size_t count_progress(const std::string& console) {
    const std::string marker = "% finished.";
    std::size_t count = 0;
    for (std::size_t position = console.find(marker); position != std::string::npos;
         position = console.find(marker, position + marker.size())) {
        ++count;
    }
    return count;
}

void check_batch(const std::filesystem::path& prefix, const std::filesystem::path& directory, const std::string& name,
                 int window_kb, std::size_t batch_bytes, const RunResult& baseline, std::size_t expected_progress) {
    const RunResult result = run_matrix(prefix, directory / (name + ".zld"), window_kb, batch_bytes);
    check(result.zld_ == baseline.zld_, name + ": .zld differs from the single-batch baseline");
    check(result.console_ == baseline.console_, name + ": console differs from the single-batch baseline");
    check(count_progress(baseline.console_) == expected_progress,
          name + ": baseline progress line count is " + std::to_string(count_progress(baseline.console_)));
}

int run(const std::filesystem::path& directory) {
    const std::filesystem::path prefix = directory / "input";
    write_fixture(prefix);
    const std::size_t marker_bytes = SAMPLE_COUNT * sizeof(double);

    const RunResult baseline_window = run_matrix(prefix, directory / "baseline_w1.zld", 1, LD_BATCH_BYTES);
    check(count_progress(baseline_window.console_) == 4, "window 1 baseline progress lines");
    check_batch(prefix, directory, "one_marker_w1", 1, marker_bytes, baseline_window, 4);
    check_batch(prefix, directory, "four_marker_w1", 1, 4 * marker_bytes, baseline_window, 4);

    // window 0 has one marker per window, so every batch after the first
    // carries its last window into the next one.
    const RunResult baseline_marker = run_matrix(prefix, directory / "baseline_w0.zld", 0, LD_BATCH_BYTES);
    check(count_progress(baseline_marker.console_) == 7, "window 0 baseline progress lines");
    check_batch(prefix, directory, "one_marker_w0", 0, marker_bytes, baseline_marker, 7);

    // A 1 Mb window puts each chromosome in one window, so the first window
    // ends its chromosome with no previous window buffered.
    const RunResult baseline_chromosome = run_matrix(prefix, directory / "baseline_w1000.zld", 1000, LD_BATCH_BYTES);
    check(count_progress(baseline_chromosome.console_) == 2, "window 1000 baseline progress lines");
    check_batch(prefix, directory, "one_marker_w1000", 1000, marker_bytes, baseline_chromosome, 2);

    return failures == 0 ? 0 : 1;
}

} // namespace

int main() {
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() / ("gcta_ld_batch_" + std::to_string(stamp));
    std::filesystem::create_directories(directory);
    const int code = run(directory);
    std::error_code ignored;
    std::filesystem::remove_all(directory, ignored);
    return code;
}
