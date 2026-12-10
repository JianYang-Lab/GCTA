#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/SNPBLUP.h"

#include "data/individual/BitRow.hpp"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

BitRows make_bits(std::initializer_list<std::initializer_list<bool>> rows) {
    BitRows bits;
    bits.reserve(rows.size());
    for (const auto& row_bits : rows) {
        BitRow row(row_bits.size());
        std::size_t i = 0;
        for (bool bit : row_bits) row[i++] = bit;
        bits.push_back(std::move(row));
    }
    return bits;
}

template <typename Scalar>
bool check_effects(const snp_blup::Matrix<Scalar>& actual, const double expected[2][2],
                   double tolerance, const char* label) {
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            if (std::abs(actual(i, j) - expected[i][j]) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected[i][j] << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool check_output(const std::string& prefix, const double expected[2][2], double tolerance) {
    std::ifstream stream(prefix + ".snp.blp");
    std::ostringstream contents;
    contents << stream.rdbuf();
    stream.close();
    std::istringstream lines(contents.str());
    std::string line;
    int row = 0;
    while (std::getline(lines, line)) {
        if (!check(!line.empty() && line.back() == '\t', "BLUP output lost its trailing tab") ||
            !check(row < 2, "BLUP output has too many rows")) return false;
        std::istringstream fields(line);
        std::string snp;
        std::string allele;
        double first = 0.0;
        double second = 0.0;
        if (!check(static_cast<bool>(fields >> snp >> allele >> first >> second),
                   "BLUP output row is incomplete") ||
            !check(snp == "rs" + std::to_string(row) && allele == (row == 0 ? "A" : "G"),
                   "BLUP output SNP or allele differs") ||
            !check(std::abs(first - expected[row][0]) < tolerance &&
                       std::abs(second - expected[row][1]) < tolerance,
                   "BLUP output values differ")) return false;
        row++;
    }
    return check(row == 2, "BLUP output row count differs");
}

bool write_file(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool test_read_genetic_values(const std::filesystem::path& directory) {
    const auto path = directory / "individual.blup";
    // The only-ID row is skipped, the first record has fields beyond the final
    // width, the last record has no trailing newline, and its six fields are
    // the final split count even though the first record has eight.
    const std::string contents =
        "F2 B 10.5x 20.5y 30.5z 40.5w 50.5extra 60.5 70.5 80.5\n"
        "F3 C\n"
        "GHOST Z 1 2 3 4 5 6\n"
        "F1 A 1.25 2.25 3.25 4.25 5.25 6.25 7.25\n"
        "F2 B 11 21 31 41 51 61\n"
        "F1 A 7 8 9 10 11 12";
    if (!write_file(path, contents)) return false;
    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + path.string())) return false;
    const snp_blup::GeneticValues values = snp_blup::read_genetic_values(input);
    input.close();

    const std::vector<std::string> expected_ids{
        "F2:B", "GHOST:Z", "F1:A", "F2:B", "F1:A"};
    const std::vector<std::vector<std::string>> expected_rows{
        {"10.5x", "20.5y", "30.5z", "40.5w", "50.5extra", "60.5", "70.5", "80.5"},
        {"1", "2", "3", "4", "5", "6"},
        {"1.25", "2.25", "3.25", "4.25", "5.25", "6.25", "7.25"},
        {"11", "21", "31", "41", "51", "61"},
        {"7", "8", "9", "10", "11", "12"},
    };
    bool ok = check(values.ids_ == expected_ids, "genetic-value IDs differ");
    ok = check(values.rows_ == expected_rows, "genetic-value rows differ") && ok;
    ok = check(values.column_count_ == 6,
               "genetic-value column count does not follow the final split") &&
         ok;

    // A skipped row still leaves its split count as the final column count.
    const auto skipped_path = directory / "skipped.blup";
    if (!write_file(skipped_path, "F1 A 1 2 3 4\nF2 B\n")) return false;
    std::ifstream skipped_input(skipped_path);
    if (!check(static_cast<bool>(skipped_input),
               "could not open " + skipped_path.string())) return false;
    const snp_blup::GeneticValues skipped =
        snp_blup::read_genetic_values(skipped_input);
    skipped_input.close();
    ok = check(skipped.ids_ == std::vector<std::string>{"F1:A"},
               "skipped row was appended") &&
         ok;
    ok = check(skipped.rows_ == std::vector<std::vector<std::string>>{
                                    {"1", "2", "3", "4"}},
               "skipped row changed the kept rows") &&
         ok;
    ok = check(skipped.column_count_ == 0,
               "skipped row did not update the final column count") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_align_genetic_values(const std::string& name) {
    const std::string label = "align genetic values<" + name + ">";
    // Keep rows are F2:B, F1:C, F1:A, F1:A. F1:A maps to its first keep row 2,
    // so the repeated keep row 3 stays untouched. File order is shuffled,
    // GHOST:Z and F3:D are unknown, and the later F1:A record wins. The
    // column count keeps two pairs from rows that carry an odd trailing field.
    const std::vector<std::string> ids = {
        "F1:A", "GHOST:Z", "F2:B", "F1:A", "F3:D"};
    const std::vector<std::vector<std::string>> rows = {
        {"1.5junk", "-2.5tail", "3.5abc", "4.5extra", "5.5ignored"},
        {"100", "200", "300", "400", "500"},
        {"4.25junk", "-2.5odd", "junk", "4.5odd", "5.5ignored"},
        {"7.75x", "8.75y", "9.75z", "10.75w", "11.75ignored"},
        {"11", "12", "13", "14", "15"},
    };
    const std::vector<std::string> family_ids{"F2", "F1", "F1"};
    const std::vector<std::string> individual_ids{"B", "C", "A"};
    const std::vector<int> keep{0, 1, 2, 2};
    const reml_sample_layout::SampleMap sample_map =
        reml_sample_layout::make_sample_map(family_ids, individual_ids, keep);
    const auto sentinel = static_cast<Scalar>(-9876.5);
    snp_blup::Matrix<Scalar> destination(4, 3);
    destination.setConstant(sentinel);
    Scalar* const data = destination.data();

    snp_blup::align_genetic_values(destination, ids, rows, sample_map.id_rows_, 4);

    bool ok = check(destination.rows() == 4 && destination.cols() == 3,
                    label + " resized the destination");
    ok = check(destination.data() == data,
               label + " reallocated the destination") &&
         ok;
    const Scalar expected[4][3] = {
        {static_cast<Scalar>(4.25), static_cast<Scalar>(0.0), sentinel},
        {sentinel, sentinel, sentinel},
        {static_cast<Scalar>(7.75), static_cast<Scalar>(9.75), sentinel},
        {sentinel, sentinel, sentinel},
    };
    for (int row = 0; row < 4; row++) {
        for (int column = 0; column < 3; column++) {
            if (destination(row, column) == expected[row][column]) continue;
            ok = check(false, label + " differs at " + std::to_string(row) + "," + std::to_string(column));
        }
    }

    // Fields beyond columnCount are ignored even when they form another pair.
    const std::vector<std::string> extra_ids{"F1:A"};
    const std::vector<std::vector<std::string>> extra_rows{
        {"1.5", "2.5", "3.5", "4.5", "5.5", "6.5", "7.5", "8.5"}};
    const std::map<std::string, int> extra_sample_rows{{"F1:A", 0}};
    snp_blup::Matrix<Scalar> extra(1, 4);
    extra.setConstant(sentinel);
    Scalar* const extra_data = extra.data();
    snp_blup::align_genetic_values(extra, extra_ids, extra_rows, extra_sample_rows, 6);
    ok = check(extra.rows() == 1 && extra.cols() == 4,
               label + " resized the extra destination") &&
         ok;
    ok = check(extra.data() == extra_data,
               label + " reallocated the extra destination") &&
         ok;
    const Scalar extra_expected[3] = {
        static_cast<Scalar>(1.5), static_cast<Scalar>(3.5),
        static_cast<Scalar>(5.5)};
    for (int column = 0; column < 3; column++) {
        ok = check(extra(0, column) == extra_expected[column],
                   label + " extra pair differs at column " + std::to_string(column)) &&
             ok;
    }
    ok = check(extra(0, 3) == sentinel,
               label + " wrote a pair beyond columnCount") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_precision(const std::filesystem::path& directory, const std::string& name,
                    double tolerance) {
    const std::vector<int> include{0, 1};
    const std::vector<int> keep{0, 1, 2, 3};
    const std::vector<double> hard_mu{1.0, 0.0};
    const snp_blup::Input hard_input{include, keep, hard_mu};
    const BitRows snp1 = make_bits({
        {false, false, true, true},
        {false, false, true, false},
    });
    const BitRows snp2 = make_bits({
        {false, true, true, false},
        {false, true, true, true},
    });
    snp_blup::Matrix<Scalar> genetic(4, 2);
    genetic << 1.0, 2.0, 2.0, 0.0, 3.0, -1.0, 4.0, 1.0;
    const snp_blup::Matrix<Scalar> hard = snp_blup::hard_calls(
        hard_input, snp1, snp2, {"A", "A"}, {"A", "G"}, genetic);
    const double hard_expected[2][2] = {{8.0 / 3.0, -4.0}, {0.0, 0.0}};
    if (!check_effects(hard, hard_expected, tolerance, "hard-call BLUP")) return false;

    std::vector<std::vector<float>> geno_dose{{0.0f, 1.0f}, {1.0f, 1.0f}, {2.0f, 1.0f}, {1.0f, 1.0f}};
    const std::vector<double> dosage_mu{1.0, 1.0};
    const snp_blup::Input dosage_input{include, keep, dosage_mu};
    const snp_blup::Matrix<Scalar> dosage = snp_blup::dosage(dosage_input, geno_dose, genetic);
    const double dosage_expected[2][2] = {{1.5, -2.25}, {0.0, 0.0}};
    if (!check_effects(dosage, dosage_expected, tolerance, "dosage BLUP")) return false;
    const double centered_expected[4] = {-1.0, 0.0, 1.0, 0.0};
    for (int i = 0; i < 4; i++) {
        if (!check(geno_dose[i][0] == centered_expected[i] && geno_dose[i][1] == 0.0f,
                   "dosage was not centered in place")) return false;
    }

    snp_blup::write(hard, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_hard")).string());
    if (!check_output((directory / (name + "_hard")).string(), hard_expected, 2e-5)) return false;
    snp_blup::write(dosage, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_dosage")).string());
    return check_output((directory / (name + "_dosage")).string(), dosage_expected, 2e-5);
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_snp_blup_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = test_read_genetic_values(directory) &&
                        test_align_genetic_values<float>("float") &&
                        test_align_genetic_values<double>("double") &&
                        test_precision<float>(directory, "float", 2e-5) &&
                        test_precision<double>(directory, "double", 1e-10);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
