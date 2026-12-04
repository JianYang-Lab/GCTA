#include "analysis/fastbat/SBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <sstream>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check(bool condition, const std::string& message) {
    return check(condition, message.c_str());
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

std::string fast_bat_output(const std::vector<sbat::SetRecord>& records) {
    std::ostringstream out;
    sbat::write_fast_bat(out, records);
    return out.str();
}

std::string gene_fast_bat_output(const std::vector<sbat::GeneRecord>& records) {
    std::ostringstream out;
    sbat::write_gene_fast_bat(out, records);
    return out.str();
}

std::string segment_fast_bat_output(const std::vector<sbat::SegmentRecord>& records) {
    std::ostringstream out;
    sbat::write_segment_fast_bat(out, records);
    return out.str();
}

std::string retained_subset_output(const sbat::RetainedSubset& subset) {
    std::ostringstream out;
    sbat::write_retained_subset(out, subset);
    return out.str();
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

long process_id() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_sbat_" + std::to_string(stamp) + "_" +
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

bool write_file(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

class Capture {
  public:
    Capture() : previous_(std::cout.rdbuf(output_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous_);
    }
    std::string str() const {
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

std::string reading_log(const std::filesystem::path& path) {
    return "Reading physical positions of the genes from [" + path.string() + "].\n";
}

std::string success_logs(const std::filesystem::path& path, std::size_t count) {
    return reading_log(path) + "Physical positions of " + std::to_string(count) +
           " genes have been include.\n";
}

bool expect_annotation(const sbat::GeneAnnotation& annotation,
                       const std::vector<std::string>& names,
                       const std::vector<int>& chromosomes,
                       const std::vector<int>& starts, const std::vector<int>& ends,
                       const std::string& label) {
    bool ok = true;
    ok = check(annotation.names_ == names, label + " names differ") && ok;
    ok = check(annotation.chromosomes_ == chromosomes, label + " chromosomes differ") && ok;
    ok = check(annotation.starts_ == starts, label + " starts differ") && ok;
    ok = check(annotation.ends_ == ends, label + " ends differ") && ok;
    return ok;
}

#ifndef _WIN32
bool expect_fatal(const std::filesystem::path& directory,
                  const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    static int case_index = 0;
    const auto path = directory / ("fatal_" + std::to_string(process_id()) + "_" + std::to_string(case_index++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0, label + " was accepted")) return false;
    return expect_equal(strip_ansi(contents), expected, label + " diagnostic");
}
#endif

} // namespace

bool test_write_fast_bat() {
    const std::string header = "Set\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const sbat::SetRecord first{"setB", 2, 7.25, 0.025, 0.01, "rsB"};
    const sbat::SetRecord omitted{"omitted", 0, 0.0, 2.0, 2.0, "na"};
    const sbat::SetRecord boundary{"setA", 1, 4.0, 1.5, 0.5, "rsA"};
    const std::string rows =
        "setB\t2\t7.25\t0.025\t0.01\trsB\n"
        "setA\t1\t4\t1.5\t0.5\trsA\n";
    return check(fast_bat_output({first, omitted, boundary}) == header + rows,
                 "SBAT set output bytes, ordering, or pvalue filtering differ") &&
           check(fast_bat_output({}) == header, "SBAT empty set output differs");
}

bool test_write_gene_fast_bat() {
    const std::string header =
        "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const sbat::GeneRecord first{"geneB", 2, 200, 300, 2, "rs2", "rs3", 8.5, 0.04, 0.02, "rs2"};
    const sbat::GeneRecord omitted{"omitted", 0, 0, 0, 0, "NA", "NA", 0.0, 2.0, 2.0, "na"};
    const sbat::GeneRecord boundary{"geneA", 1, 100, 150, 1, "rs0", "rs0", 4.0, 1.5, 0.5, "rs0"};
    const std::string rows =
        "geneB\t2\t200\t300\t2\trs2\trs3\t8.5\t0.04\t0.02\trs2\n"
        "geneA\t1\t100\t150\t1\trs0\trs0\t4\t1.5\t0.5\trs0\n";
    return check(gene_fast_bat_output({first, omitted, boundary}) == header + rows,
                 "SBAT gene output bytes, ordering, or pvalue filtering differ") &&
           check(gene_fast_bat_output({}) == header, "SBAT empty gene output differs");
}

bool test_write_segment_fast_bat() {
    const std::string header = "Chr\tStart\tEnd\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const sbat::SegmentRecord first{2, 200, 300, 2, 8.5, 0.04, 0.02, "rs2"};
    const sbat::SegmentRecord omitted{0, 0, 0, 0, 0.0, 2.0, 2.0, "na"};
    const sbat::SegmentRecord boundary{1, 100, 150, 1, 4.0, 1.5, 0.5, "rs0"};
    const std::string rows =
        "2\t200\t300\t2\t8.5\t0.04\t0.02\trs2\n"
        "1\t100\t150\t1\t4\t1.5\t0.5\trs0\n";
    return check(segment_fast_bat_output({first, omitted, boundary}) == header + rows,
                 "SBAT segment output bytes, ordering, or pvalue filtering differ") &&
           check(segment_fast_bat_output({}) == header, "SBAT empty segment output differs");
}

bool test_write_retained_subset() {
    return check(retained_subset_output({"SEG2:100-200", {"rs3", "rs1"}}) ==
                     "SEG2:100-200\nrs3\nrs1\nEND\n\n",
                 "SBAT retained subset bytes or SNP ordering differ") &&
           check(retained_subset_output({"empty", {}}) == "empty\nEND\n\n",
                 "SBAT empty retained subset differs");
}

bool test_gene_mapping_boundaries() {
    const std::vector<sbat::Locus> snps{
        {"rs100", 1, 100},
        {"rs200", 1, 200},
        {"rs300", 1, 300},
        {"rs400", 1, 400},
    };
    const std::vector<sbat::GeneMapping> mappings = sbat::map_genes(snps, {
                                                                              {1, 100, 200},
                                                                              {1, 100, 250},
                                                                              {1, 50, 50},
                                                                              {1, 100, 500},
                                                                              {2, 100, 200},
                                                                              {1, 500, 100},
                                                                          },
                                                                    0);
    const std::vector<sbat::GeneMapping> windowed = sbat::map_genes(snps, {{1, 90, 190}}, 10);
    return check(mappings.size() == 6, "SBAT gene mapping output size differs") &&
           check(mappings[0].start_ == "rs100" && mappings[0].end_ == "rs200",
                 "SBAT exact gene boundary matches differ") &&
           check(mappings[1].start_ == "rs100" && mappings[1].end_ == "rs200",
                 "SBAT nonexact end did not select the previous SNP") &&
           check(mappings[2].start_ == "rs100" && mappings[2].end_ == "NA",
                 "SBAT begin-iterator end mapping differs") &&
           check(mappings[3].start_ == "rs100" && mappings[3].end_ == "rs400",
                 "SBAT chromosome-end fallback differs") &&
           check(mappings[4].start_ == "NA" && mappings[4].end_ == "NA",
                 "SBAT missing-chromosome mapping differs") &&
           check(mappings[5].start_ == "NA" && mappings[5].end_ == "NA",
                 "SBAT start-NA short circuit differs") &&
           check(windowed.size() == 1 && windowed[0].start_ == "rs100" && windowed[0].end_ == "rs200",
                 "SBAT gene window arithmetic differs");
}

bool test_gene_mapping_chromosome_ends() {
    const std::vector<sbat::Locus> snps{
        {"chr1-first", 1, 100},
        {"chr1-transition", 1, 200},
        {"chr2-first", 2, 100},
        {"chr1-later", 1, 300},
        {"chr2-later", 2, 200},
        {"chr3-last", 3, 100},
    };
    const std::vector<sbat::GeneMapping> mappings = sbat::map_genes(snps, {
                                                                              {2, 100, 500},
                                                                              {1, 100, 500},
                                                                              {3, 100, 500},
                                                                              {2, 100, 150},
                                                                          },
                                                                    0);
    return check(mappings.size() == 4, "SBAT repeated-chromosome mapping output size differs") &&
           check(mappings[0].start_ == "chr2-first" && mappings[0].end_ == "chr2-first" &&
                     mappings[1].start_ == "chr1-first" && mappings[1].end_ == "chr1-transition" &&
                     mappings[2].start_ == "chr3-last" && mappings[2].end_ == "chr3-last",
                 "SBAT output ordering or noncontiguous chromosome-end insertion differs") &&
           check(mappings[3].start_ == "chr2-first" && mappings[3].end_ == "chr1-later",
                 "SBAT previous-SNP decrement gained a chromosome guard");
}

bool test_segments() {
    std::vector<int> include(12);
    std::vector<int> chromosomes(25, 0);
    std::vector<int> positions(25, 0);
    const std::vector<int> input_positions{
        1000,
        1001,
        1002,
        20000,
        20001,
        40000,
        100,
        101,
        102,
        70000,
        70001,
        70002,
    };
    for (int index = 0; index < 12; index++) {
        include[index] = 2 * (index + 1);
        chromosomes[include[index]] = index < 6 ? 1 : 2;
        positions[include[index]] = input_positions[index];
    }
    const std::vector<sbat::Segment> segments = sbat::make_segments(include, chromosomes, positions, 10000);
    const std::vector<std::vector<int>> expected{{0, 1, 2}, {3, 4}, {5}, {6, 7, 8}, {9, 10, 11}};
    if (!check(segments.size() == expected.size(), "SBAT segment count differs")) return false;
    const int num_segments = static_cast<int>(expected.size());
    for (int index = 0; index < num_segments; index++) {
        if (!check(segments[index].indices_ == expected[index], "SBAT segment indices differ") ||
            !check(segments[index].chromosome_ == (index < 3 ? 1 : 2), "SBAT segment chromosome differs") ||
            !check(segments[index].start_ == positions[include[expected[index].front()]] &&
                       segments[index].end_ == positions[include[expected[index].back()]],
                   "SBAT segment boundaries differ")) return false;
    }
    return true;
}

bool test_set_top_snp() {
    bool calculator_called = false;
    const sbat::SetResult result = sbat::evaluate_set(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.05, 0.2, 0.05}, {2.0, 4.0, 1.0}, 1.0,
        [&calculator_called](const std::vector<int>& indices) {
            calculator_called = true;
            return sbat::Result{Eigen::MatrixXf(), {0, 1, 2}, static_cast<int>(indices.size()), Eigen::VectorXd::Ones(3)};
        });
    return check(calculator_called && result.multi_snp_, "SBAT set multi-SNP path differs") &&
           check(result.count_ == 3 && close(result.chisq_, 7.0), "SBAT set initial count or chisq sum differs") &&
           check(close(result.top_pvalue_, 0.05) && result.top_name_ == "snp2", "SBAT set top-SNP tie handling differs");
}

bool test_set_singleton() {
    bool calculator_called = false;
    const sbat::SetResult result = sbat::evaluate_set(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {9.0, 4.0}, 0.9,
        [&calculator_called](const std::vector<int>&) {
            calculator_called = true;
            return sbat::Result{Eigen::MatrixXf(), {}, 0, Eigen::VectorXd()};
        });
    return check(!calculator_called, "SBAT singleton called the lambda calculator") &&
           check(result.count_ == 1 && close(result.chisq_, 4.0) && !result.multi_snp_ && result.subset_.empty(),
                 "SBAT singleton result differs") &&
           check(close(result.pvalue_, std::erfc(std::sqrt(2.0))), "SBAT singleton pvalue differs");
}

bool test_set_pruning() {
    int calculator_calls = 0;
    std::vector<int> calculator_indices;
    const sbat::SetResult result = sbat::evaluate_set(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.2, 0.3, 0.05}, {4.0, 9.0, 1.0}, 0.9,
        [&calculator_calls, &calculator_indices](const std::vector<int>& indices) {
            calculator_calls++;
            calculator_indices = indices;
            return sbat::Result{Eigen::MatrixXf(), {0, 2}, 2, Eigen::VectorXd::Ones(2)};
        });
    return check(calculator_calls == 1 && calculator_indices == std::vector<int>({2, 0, 1}),
                 "SBAT pruned set lambda invocation differs") &&
           check(result.multi_snp_ && result.count_ == 2 && result.subset_ == std::vector<int>({0, 2}),
                 "SBAT pruned set count or subset differs") &&
           check(close(result.chisq_, 10.0), "SBAT pruned set chisq differs") &&
           check(close(result.pvalue_, 0.00689306), "SBAT pruned set pvalue differs");
}

bool test_gene_annotation_mixed_separators(const std::filesystem::path& directory) {
    const auto path = directory / "mixed.genes";
    if (!write_file(path, "1 1001 1002 GENE1\n2,2001,2002;GENE2\n3\t3001\t3002\tGENE3\n")) return false;

    sbat::GeneAnnotation annotation;
    const std::string logs = capture_stdout([&]() {
        annotation = sbat::read_gene_annotation(path.string());
    });
    bool ok = expect_annotation(annotation, {"GENE1", "GENE2", "GENE3"}, {1, 2, 3},
                                {1001, 2001, 3001}, {1002, 2002, 3002}, "mixed separators");
    ok = expect_equal(logs, success_logs(path, 3), "mixed separator logs") && ok;
    return ok;
}

bool test_gene_annotation_atoi_prefixes(const std::filesystem::path& directory) {
    const auto path = directory / "atoi.genes";
    if (!write_file(path, "chr1x 12x 34x GENE4\n")) return false;

    sbat::GeneAnnotation annotation;
    const std::string logs = capture_stdout([&]() {
        annotation = sbat::read_gene_annotation(path.string());
    });
    bool ok = expect_annotation(annotation, {"GENE4"}, {0}, {12}, {34}, "atoi prefixes");
    ok = expect_equal(logs, success_logs(path, 1), "atoi prefix logs") && ok;
    return ok;
}

bool test_gene_annotation_negative_large_no_newline(const std::filesystem::path& directory) {
    const auto path = directory / "ranges.genes";
    if (!write_file(path, "-1 -2147483648 -200 GENE5\n-2 2147483647 2147483647 GENE6")) return false;

    sbat::GeneAnnotation annotation;
    const std::string logs = capture_stdout([&]() {
        annotation = sbat::read_gene_annotation(path.string());
    });
    const int minimum = std::numeric_limits<int>::min();
    const int maximum = std::numeric_limits<int>::max();
    bool ok = expect_annotation(annotation, {"GENE5", "GENE6"}, {-1, -2},
                                {minimum, maximum}, {-200, maximum}, "negative and large values");
    ok = expect_equal(logs, success_logs(path, 2), "negative and large value logs") && ok;
    return ok;
}

bool test_gene_annotation_blank_line(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto path = directory / "blank.genes";
    if (!write_file(path, "1 1001 1002 GENE1\n\n2 2001 2002 GENE2\n")) return false;
    const std::string expected = reading_log(path) +
                                 "Error: in line \"\".\n"
                                 "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { sbat::read_gene_annotation(path.string()); }, expected, "blank line");
#endif
}

bool test_gene_annotation_field_counts(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto short_path = directory / "short.genes";
    const auto long_path = directory / "long.genes";
    if (!write_file(short_path, "1 1001 GENE\n")) return false;
    if (!write_file(long_path, "1 1001 1002 GENE extra\n")) return false;
    const std::string short_expected = reading_log(short_path) +
                                       "Error: in line \"1 1001 GENE\".\n"
                                       "An error occurs, please check the options or data\n";
    const std::string long_expected = reading_log(long_path) +
                                      "Error: in line \"1 1001 1002 GENE extra\".\n"
                                      "An error occurs, please check the options or data\n";
    bool ok = expect_fatal(directory, [&]() { sbat::read_gene_annotation(short_path.string()); }, short_expected, "three fields");
    ok = expect_fatal(directory, [&]() { sbat::read_gene_annotation(long_path.string()); }, long_expected, "five fields") && ok;
    return ok;
#endif
}

bool test_gene_annotation_missing_file(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto path = directory / "absent.genes";
    const std::string expected = "Error: cannot open the file [" + path.string() + "] to read.\n"
                                                                                   "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { sbat::read_gene_annotation(path.string()); }, expected, "missing file");
#endif
}

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) {
        check(false, "temporary directory creation failed");
        return 1;
    }

    bool ok = true;
    ok = test_gene_annotation_mixed_separators(temporary.path_) && ok;
    ok = test_gene_annotation_atoi_prefixes(temporary.path_) && ok;
    ok = test_gene_annotation_negative_large_no_newline(temporary.path_) && ok;
    ok = test_gene_annotation_blank_line(temporary.path_) && ok;
    ok = test_gene_annotation_field_counts(temporary.path_) && ok;
    ok = test_gene_annotation_missing_file(temporary.path_) && ok;
    if (!ok) return 1;
    if (!test_write_fast_bat() || !test_write_gene_fast_bat() || !test_write_segment_fast_bat() ||
        !test_write_retained_subset() || !test_gene_mapping_boundaries() || !test_gene_mapping_chromosome_ends() ||
        !test_segments() || !test_set_top_snp() || !test_set_singleton() || !test_set_pruning()) return 1;
    Eigen::MatrixXf genotypes(4, 3);
    genotypes.col(0) << 1.0f, -1.0f, 1.0f, -1.0f;
    genotypes.col(1) = genotypes.col(0);
    genotypes.col(2) << 1.0f, 1.0f, -1.0f, -1.0f;
    const sbat::Result unpruned = sbat::calculate_lambda(genotypes, 1.0);
    if (!check(unpruned.count_ == 3 && unpruned.subset_ == std::vector<int>({0, 1, 2}),
               "SBAT unpruned subset differs") ||
        !check(unpruned.eigenvalues_.size() == 3 && close(unpruned.eigenvalues_[0], 0.0) &&
                   close(unpruned.eigenvalues_[1], 1.0) && close(unpruned.eigenvalues_[2], 2.0),
               "SBAT unpruned eigenvalues differ") ||
        !check(close(unpruned.correlation_(0, 1), 1.0) && close(unpruned.correlation_(0, 2), 0.0) &&
                   close(unpruned.correlation_(1, 2), 0.0),
               "SBAT correlation matrix differs")) return 1;
    const std::vector<double> chisq{1.0, 2.0, 3.0};
    const sbat::FastBATResult unpruned_fast_bat = sbat::evaluate_fast_bat(chisq, 6.0, 1.0, unpruned);
    if (!check(close(unpruned_fast_bat.chisq_, 6.0) && close(unpruned_fast_bat.pvalue_, 0.1332937630924),
               "SBAT unpruned fastBAT result differs")) return 1;

    genotypes.col(1) = -genotypes.col(0);
    genotypes.col(2) = genotypes.col(0);
    const std::vector<int> removed = sbat::remove_correlated(genotypes.transpose() * genotypes, 0.9);
    if (!check(removed == std::vector<int>({1, 2}), "SBAT absolute-correlation removal differs")) return 1;
    const sbat::Result pruned = sbat::calculate_lambda(genotypes, 0.9);
    const sbat::FastBATResult pruned_fast_bat = sbat::evaluate_fast_bat(chisq, 6.0, 0.9, pruned);
    return (check(pruned.count_ == 1 && pruned.subset_ == std::vector<int>({0}), "SBAT pruned subset differs") &&
            check(pruned.eigenvalues_.size() == 1 && close(pruned.eigenvalues_[0], 1.0),
                  "SBAT pruned eigenvalue differs") &&
            check(pruned.correlation_.rows() == 3 && pruned.correlation_.cols() == 3 &&
                      close(pruned.correlation_(0, 1), -1.0) && close(pruned.correlation_(0, 2), 1.0),
                  "SBAT original correlation matrix differs") &&
            check(close(pruned_fast_bat.chisq_, 1.0) && close(pruned_fast_bat.pvalue_, std::erfc(std::sqrt(0.5))),
                  "SBAT pruned fastBAT result differs"))
               ? 0
               : 1;
}
