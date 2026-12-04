#include "data/individual/formats/DosageMap.h"

#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sched.h>
#include <sstream>
#include <cstdlib>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

const char* const K_HEADER_ERROR =
    "Error: Reading dosage data failed. Please check the format of the map file.\n"
    "An error occurs, please check the options or data\n";

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_strings(const std::vector<std::string>& actual,
                   const std::vector<std::string>& expected,
                   const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool check_doubles(const std::vector<double>& actual,
                   const std::vector<double>& expected,
                   const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool check_ints(const std::vector<int>& actual,
                const std::vector<int>& expected,
                const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool check_map(const std::map<std::string, int>& actual,
               const std::map<std::string, int>& expected,
               const std::string& label) {
    return check(actual == expected, label + " differ");
}

dosage_map::Mach read_plain(const std::string& contents, const std::string& filename = "plain.info") {
    std::istringstream input(contents);
    return dosage_map::read_mach(input, filename);
}

dosage_map::Mach read_gz(const std::string& contents, const std::string& filename = "plain.info.gz") {
    std::istringstream input(contents);
    return dosage_map::read_mach_gz(input, filename);
}

dosage_map::Beagle read_beagle_map(const std::string& contents,
                                   const std::string& filename = "beagle.info") {
    std::istringstream input(contents);
    return dosage_map::read_beagle(input, filename);
}

dosage_map::RsqUpdate read_rsq_update(const std::string& contents,
                                      const std::map<std::string, int>& snp_name_map,
                                      int snp_count) {
    std::istringstream input(contents);
    return dosage_map::read_rsq(input, snp_name_map, snp_count);
}

const std::map<std::string, int> K_RSQ_MAP = {{"rs1", 2}, {"rs2", 0}, {"rs3", 1}};

std::filesystem::path write_temp_ids(const std::string& contents) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_dosage_ids_" + std::to_string(getpid()) + "_" +
                       std::to_string(case_index++) + ".txt");
    std::ofstream output(path);
    output << contents;
    output.close();
    return path;
}

dosage_map::MachIndividuals read_individuals(const std::string& contents,
                                             const dosage_map::MachFilter& filter = {}) {
    std::istringstream input(contents);
    return dosage_map::read_mach_individuals(input, filter);
}

bool test_mach_filter_reads_id_lists() {
    const auto keep = write_temp_ids("F1 I1\nF2 I2\n");
    const auto remove = write_temp_ids("F3 I3\n");
    const dosage_map::MachFilter filter =
        dosage_map::read_mach_filter(keep.string(), remove.string(), "");
    std::filesystem::remove(keep);
    std::filesystem::remove(remove);
    return check(filter.keep_enabled_ && filter.remove_enabled_ && !filter.blup_enabled_,
                 "filter enable flags differ") &&
           check_map(filter.keep_, {{"F1:I1", 0}, {"F2:I2", 1}}, "keep IDs") &&
           check_map(filter.remove_, {{"F3:I3", 0}}, "remove IDs") &&
           check(filter.blup_.empty(), "blup map is not empty");
}

bool test_mach_filter_keeps_first_duplicate_index() {
    const auto keep = write_temp_ids("F1 I1\nF1 I1\n");
    const dosage_map::MachFilter filter = dosage_map::read_mach_filter(keep.string(), "", "");
    std::filesystem::remove(keep);
    return check_map(filter.keep_, {{"F1:I1", 0}}, "duplicate keep IDs");
}

bool test_mach_individuals_ids() {
    const dosage_map::MachIndividuals individuals =
        read_individuals("F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF2>I2 DOSE 6 7 8\n");
    return check_strings(individuals.family_ids_, {"F1:I0", "F1:I1", "F"}, "family IDs") &&
           check_strings(individuals.individual_ids_, {"F1:I0", "F1:I1", "I2"}, "individual IDs") &&
           check_strings(individuals.ids_, {"F1:I0:F1:I0", "F1:I1:F1:I1", "F:I2"}, "joined IDs") &&
           check_ints(individuals.selected_, {1, 1, 1}, "selection flags");
}

bool test_mach_individuals_filtering() {
    dosage_map::MachFilter filter;
    filter.keep_enabled_ = true;
    filter.keep_ = {{"F1:I1:F1:I1", 0}};
    dosage_map::MachIndividuals individuals =
        read_individuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    bool ok = check_strings(individuals.ids_, {"F1:I1:F1:I1"}, "keep-filtered IDs") &&
              check_ints(individuals.selected_, {0, 1, 0}, "keep-filtered selection");

    filter = {};
    filter.remove_enabled_ = true;
    filter.remove_ = {{"F1:I1:F1:I1", 0}};
    individuals = read_individuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    ok = check_strings(individuals.ids_, {"F1:I0:F1:I0", "F1:I2:F1:I2"}, "remove-filtered IDs") &&
         check_ints(individuals.selected_, {1, 0, 1}, "remove-filtered selection") && ok;

    filter = {};
    filter.blup_enabled_ = true;
    filter.blup_ = {{"F1:I2:F1:I2", 0}};
    individuals = read_individuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    return check_strings(individuals.ids_, {"F1:I2:F1:I2"}, "blup-filtered IDs") &&
           check_ints(individuals.selected_, {0, 0, 1}, "blup-filtered selection") && ok;
}

bool test_mach_individuals_stops_at_blank_line() {
    const dosage_map::MachIndividuals individuals =
        read_individuals("F1:I0 DOSE\n\nF1:I1 DOSE\n");
    return check_strings(individuals.ids_, {"F1:I0:F1:I0"}, "blank-line termination") &&
           check_ints(individuals.selected_, {1}, "blank-line selection");
}

bool test_mach_individuals_empty_and_unterminated() {
    const dosage_map::MachIndividuals empty = read_individuals("");
    const dosage_map::MachIndividuals unterminated = read_individuals("F1:I0 DOSE 0");
    return check(empty.selected_.empty(), "empty input was not empty") &&
           check_strings(unterminated.ids_, {"F1:I0:F1:I0"}, "unterminated row") &&
           check_ints(unterminated.selected_, {1}, "unterminated selection");
}

dosage_map::MachDosage read_dosage(const std::string& contents, int snp_count,
                                   const std::vector<int>& mask, int retained,
                                   const std::vector<int>& selected) {
    std::istringstream input(contents);
    return dosage_map::read_mach_dosage(input, snp_count, mask, retained, selected);
}

bool check_matrix(const std::vector<std::vector<float>>& actual,
                  const std::vector<std::vector<float>>& expected,
                  const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool test_mach_dosage_values() {
    const dosage_map::MachDosage dosage = read_dosage(
        "F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF1:I2 DOSE 6 7 8\n",
        3, {1, 1, 1}, 3, {1, 0, 1});
    return check_matrix(dosage.values_, {{0, 1, 2}, {6, 7, 8}}, "dosage values") &&
           check(!dosage.missing_, "no missing values expected");
}

bool test_mach_dosage_mask() {
    const dosage_map::MachDosage dosage = read_dosage(
        "F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF1:I2 DOSE 6 7 8\n",
        3, {1, 0, 1}, 2, {1, 0, 1});
    return check_matrix(dosage.values_, {{0, 2}, {6, 8}}, "masked dosage values");
}

bool test_mach_dosage_missing_sentinels() {
    const dosage_map::MachDosage dosage = read_dosage(
        "F1:I0 DOSE 0 X 2\nF1:I1 DOSE 3 4 NA\n", 3, {1, 1, 1}, 3, {1, 1});
    return check_matrix(dosage.values_, {{0, 1e6, 2}, {3, 4, 1e6}}, "missing sentinels") &&
           check(dosage.missing_, "missing flag was not set");
}

bool test_mach_dosage_short_row_reuses_token() {
    const dosage_map::MachDosage dosage = read_dosage(
        "F1:I0 DOSE 0 1\n", 3, {1, 1, 1}, 3, {1});
    return check_matrix(dosage.values_, {{0, 1, 1}}, "short row token reuse");
}

bool test_mach_dosage_stops_at_malformed_row() {
    const dosage_map::MachDosage dosage = read_dosage(
        "F1:I0 DOSE 0 1 2\nF1:I1\nF1:I2 DOSE 6 7 8\n", 3, {1, 1, 1}, 3, {1, 1, 1});
    return check_matrix(dosage.values_, {{0, 1, 2}, {0, 0, 0}, {0, 0, 0}},
                        "malformed row termination");
}

bool test_mach_dosage_empty_selection() {
    const dosage_map::MachDosage dosage = read_dosage("", 3, {1, 1, 1}, 3, {});
    return check(dosage.values_.empty(), "empty selection produced rows");
}

bool test_beagle_samples() {
    std::istringstream input("0 0 0 I0 I1 I2\nrs0 A G 0 1 2\n");
    return check_strings(dosage_map::read_beagle_samples(input), {"I0", "I1", "I2"},
                         "BEAGLE sample IDs");
}

bool test_beagle_samples_short_header() {
    std::istringstream input("0 0\n");
    return check(dosage_map::read_beagle_samples(input).empty(), "short header produced IDs");
}

std::vector<std::vector<float>> read_beagle_values(const std::string& contents,
                                                   const std::vector<std::string>& names,
                                                   const std::vector<int>& snp_mask,
                                                   const std::vector<int>& individual_mask,
                                                   int retained_snp, int retained_individual) {
    std::istringstream input(contents);
    return dosage_map::read_beagle_dosage(input, names, snp_mask, individual_mask,
                                          retained_snp, retained_individual);
}

bool test_beagle_dosage_values() {
    const auto values = read_beagle_values("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                           {"rs0", "rs1"}, {1, 1}, {1, 1, 1}, 2, 3);
    return check_matrix(values, {{0, 3}, {1, 4}, {2, 5}}, "BEAGLE dosage values");
}

bool test_beagle_dosage_masks() {
    const auto snp_masked = read_beagle_values("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                               {"rs0", "rs1"}, {1, 0}, {1, 1, 1}, 1, 3);
    const auto individual_masked = read_beagle_values("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                                      {"rs0", "rs1"}, {1, 1}, {1, 0, 1}, 2, 2);
    return check_matrix(snp_masked, {{0}, {1}, {2}}, "BEAGLE SNP mask") &&
           check_matrix(individual_masked, {{0, 3}, {2, 5}}, "BEAGLE individual mask");
}

bool test_beagle_dosage_drops_unterminated_row() {
    const auto values = read_beagle_values("rs0 A G 0 1 2", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
    return check_matrix(values, {{0}, {0}, {0}}, "unterminated BEAGLE row");
}

bool test_beagle_dosage_short_row_reuses_value() {
    const auto values = read_beagle_values("rs0 A G 0 1\n", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
    return check_matrix(values, {{0}, {1}, {1}}, "short BEAGLE row");
}

bool test_plain_valid() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.125 0.25 0.375 0.123456789\n"
        "rsB C T 0.5 0.625 0.75 0.987654321 0.875 extra\n"
        "rsC G A 0.0001 0.0002 0.0003 1e-9\n";
    const dosage_map::Mach map = read_plain(contents);

    return check_strings(map.snp_names_, {"rsA", "rsB", "rsC"}, "SNP names") &&
           check_strings(map.first_alleles_, {"A", "C", "G"}, "first alleles") &&
           check_strings(map.second_alleles_, {"G", "T", "A"}, "second alleles") &&
           check_doubles(map.rsq_, {0.123456789, 0.987654321, 1e-9}, "Rsq values");
}

bool test_plain_rsq_hat() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"
        "rsD T C 0.2 0.3 0.4 0.8125\n";
    const dosage_map::Mach map = read_plain(contents);

    return check_strings(map.snp_names_, {"rsD"}, "Rsq_hat SNP names") &&
           check_strings(map.first_alleles_, {"T"}, "Rsq_hat first alleles") &&
           check_strings(map.second_alleles_, {"C"}, "Rsq_hat second alleles") &&
           check_doubles(map.rsq_, {0.8125}, "Rsq_hat values");
}

bool test_plain_final_row_without_newline() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const dosage_map::Mach map = read_plain(contents);

    return check_strings(map.snp_names_, {"rsA", "rsB"}, "unterminated final SNP names") &&
           check_doubles(map.rsq_, {0.4, 0.8}, "unterminated final Rsq values");
}

bool test_plain_blank_line_terminates() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const dosage_map::Mach map = read_plain(contents);

    return check_strings(map.snp_names_, {"rsA"}, "blank-line SNP names") &&
           check_strings(map.first_alleles_, {"A"}, "blank-line first alleles") &&
           check_strings(map.second_alleles_, {"G"}, "blank-line second alleles") &&
           check_doubles(map.rsq_, {0.4}, "blank-line Rsq values");
}

bool test_gz_mode_terminated_text() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const dosage_map::Mach map = read_gz(contents);

    return check_strings(map.snp_names_, {"rsA", "rsB"}, "gz-mode SNP names") &&
           check_strings(map.first_alleles_, {"A", "C"}, "gz-mode first alleles") &&
           check_strings(map.second_alleles_, {"G", "T"}, "gz-mode second alleles") &&
           check_doubles(map.rsq_, {0.4, 0.8}, "gz-mode Rsq values");
}

bool test_gz_mode_skips_unterminated_final_row() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const dosage_map::Mach map = read_gz(contents);

    return check_strings(map.snp_names_, {"rsA"}, "gz-mode unterminated final SNP names") &&
           check_strings(map.first_alleles_, {"A"}, "gz-mode unterminated final first alleles") &&
           check_strings(map.second_alleles_, {"G"}, "gz-mode unterminated final second alleles") &&
           check_doubles(map.rsq_, {0.4}, "gz-mode unterminated final Rsq values");
}

bool test_beagle_valid() {
    const std::string contents =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 rs1 2000 C T y y y 0.5 0.6 0.7 0.8 0.9\n";
    const dosage_map::Beagle map = read_beagle_map(contents);

    return check_ints(map.chromosomes_, {1, 2}, "BEAGLE chromosomes") &&
           check_strings(map.snp_names_, {"rs0", "rs1"}, "BEAGLE SNP names") &&
           check_ints(map.positions_, {1000, 2000}, "BEAGLE positions") &&
           check_strings(map.first_alleles_, {"A", "C"}, "BEAGLE first alleles") &&
           check_strings(map.second_alleles_, {"G", "T"}, "BEAGLE second alleles") &&
           check_doubles(map.rsq_, {0.3, 0.7}, "BEAGLE Rsq values");
}

bool test_beagle_final_row_without_newline() {
    const std::string skipped =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 rs1 2000 C T y y y 0.5 0.6 0.7 0.8 0.9";
    const dosage_map::Beagle skipped_map = read_beagle_map(skipped);
    const std::string terminated = skipped + "\n";
    const dosage_map::Beagle terminated_map = read_beagle_map(terminated);

    return check_ints(skipped_map.chromosomes_, {1}, "BEAGLE unterminated final chromosomes") &&
           check_strings(skipped_map.snp_names_, {"rs0"}, "BEAGLE unterminated final SNP names") &&
           check_doubles(skipped_map.rsq_, {0.3}, "BEAGLE unterminated final Rsq values") &&
           check_ints(terminated_map.chromosomes_, {1, 2}, "BEAGLE terminated chromosomes") &&
           check_strings(terminated_map.snp_names_, {"rs0", "rs1"}, "BEAGLE terminated SNP names") &&
           check_doubles(terminated_map.rsq_, {0.3, 0.7}, "BEAGLE terminated Rsq values");
}

bool test_beagle_header_only() {
    const dosage_map::Beagle map =
        read_beagle_map("#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n");

    return check_ints(map.chromosomes_, {}, "BEAGLE header-only chromosomes") &&
           check_strings(map.snp_names_, {}, "BEAGLE header-only SNP names") &&
           check_ints(map.positions_, {}, "BEAGLE header-only positions") &&
           check_strings(map.first_alleles_, {}, "BEAGLE header-only first alleles") &&
           check_strings(map.second_alleles_, {}, "BEAGLE header-only second alleles") &&
           check_doubles(map.rsq_, {}, "BEAGLE header-only Rsq values");
}

bool test_beagle_overlong_row_stops_silently() {
    const std::string contents =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 " +
        std::string(1200, 'x') + "\n"
                                 "3 rs2 3000 A G x x x 0.1 0.2 0.3 0.4 0.5\n";
    const dosage_map::Beagle map = read_beagle_map(contents);

    return check_ints(map.chromosomes_, {1}, "BEAGLE overlong row chromosomes") &&
           check_strings(map.snp_names_, {"rs0"}, "BEAGLE overlong row SNP names") &&
           check_doubles(map.rsq_, {0.3}, "BEAGLE overlong row Rsq values");
}

bool test_read_rsq_updates_known_snps() {
    const dosage_map::RsqUpdate update =
        read_rsq_update("rs1 0.9\nrs9 3.0\nrs2 0.5\n", K_RSQ_MAP, 3);

    return check_doubles(update.values_, {0.5, 0.0, 0.9}, "Rsq values") &&
           check(update.updated_ == 2, "Rsq updated count differs");
}

bool test_read_rsq_discards_extra_tokens() {
    const dosage_map::RsqUpdate update =
        read_rsq_update("rs1 0.9 ignored tokens\nrs2 0.5\n", K_RSQ_MAP, 3);

    return check_doubles(update.values_, {0.5, 0.0, 0.9}, "extra-token Rsq values") &&
           check(update.updated_ == 2, "extra-token Rsq updated count differs");
}

bool test_read_rsq_skips_bare_final_name() {
    const dosage_map::RsqUpdate update = read_rsq_update("rs1 0.9\nrs2", K_RSQ_MAP, 3);

    return check_doubles(update.values_, {0.0, 0.0, 0.9}, "bare final name Rsq values") &&
           check(update.updated_ == 1, "bare final name Rsq updated count differs");
}

bool test_read_rsq_final_value_without_newline() {
    const dosage_map::RsqUpdate update = read_rsq_update("rs1 0.9\nrs2 0.5", K_RSQ_MAP, 3);

    return check_doubles(update.values_, {0.5, 0.0, 0.9}, "unterminated Rsq values") &&
           check(update.updated_ == 2, "unterminated Rsq updated count differs");
}

bool test_read_rsq_empty_input() {
    const dosage_map::RsqUpdate update = read_rsq_update("", K_RSQ_MAP, 3);

    return check_doubles(update.values_, {0.0, 0.0, 0.0}, "empty Rsq values") &&
           check(update.updated_ == 0, "empty Rsq updated count differs");
}

bool test_filter_rsq() {
    const std::map<std::string, int> snp_name_map = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    const dosage_map::RsqFilter filter =
        dosage_map::filter_rsq(snp_name_map, {0.7, 0.3, 0.9}, 0.5);

    return check_map(filter.snp_name_map_, {{"rsA", 2}, {"rsB", 0}}, "filtered SNP names") &&
           check_ints(filter.include_, {0, 2}, "filtered include indices");
}

bool test_filter_rsq_keeps_cutoff_value() {
    const std::map<std::string, int> snp_name_map = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    const dosage_map::RsqFilter filter =
        dosage_map::filter_rsq(snp_name_map, {0.5, 0.499, 0.9}, 0.5);

    return check_map(filter.snp_name_map_, {{"rsA", 2}, {"rsB", 0}}, "cutoff SNP names") &&
           check_ints(filter.include_, {0, 2}, "cutoff include indices");
}

#ifndef _WIN32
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

std::string beagle_fatal(const std::string& row) {
    return "Error: Reading SNP summary information filed? Please check the format of [beagle.info].\n"
           "Error line: " +
           row + "\n"
                 "An error occurs, please check the options or data\n";
}

std::string invalid_rsq_fatal(const std::string& name) {
    return "Error: invalid value of imputation Rsq for the SNP " + name + ".\n"
                                                                          "An error occurs, please check the options or data\n";
}

const char* const K_NO_RSQ_RETAINED =
    "Error: no SNP is retained for analysis.\n"
    "An error occurs, please check the options or data\n";

bool expect_fatal(const std::function<void()>& action,
                  const std::string& expected,
                  const std::string& label) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_dosage_map_" + std::to_string(getpid()) + "_" +
                       std::to_string(case_index++) + ".out");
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
    if (strip_ansi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << strip_ansi(contents) << "]" << std::endl;
    return false;
}

bool test_fatal_headers() {
    bool ok = true;
    ok = expect_fatal([] { read_plain("SNP AL1 AL2 Freq1 MAF Quality\n"); },
                      K_HEADER_ERROR, "plain six-column header") &&
         ok;
    ok = expect_fatal([] { read_plain("SNP AL1 AL2 Freq1 MAF Quality Bad\n"); },
                      K_HEADER_ERROR, "plain invalid seventh label") &&
         ok;
    ok = expect_fatal([] { read_gz("SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"); },
                      K_HEADER_ERROR, "gz-mode Rsq_hat header") &&
         ok;
    ok = expect_fatal([] { read_plain(""); }, K_HEADER_ERROR, "empty input") && ok;
    return ok;
}

bool test_fatal_rows() {
    const std::string missing_allele =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A\n"
        "An error occurs, please check the options or data\n";
    const std::string missing_quality =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A G 0.1 0.2\n"
        "An error occurs, please check the options or data\n";

    bool ok = true;
    ok = expect_fatal([] {
             read_plain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A\n");
         },
                      missing_allele, "row missing an allele") &&
         ok;
    ok = expect_fatal([] {
             read_plain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A G 0.1 0.2\n");
         },
                      missing_quality, "row missing quality") &&
         ok;
    return ok;
}

bool test_fatal_beagle_rows() {
    const std::string header = "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n";
    bool ok = true;
    ok = expect_fatal([header] {
             read_beagle_map(header + "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4\n");
         },
                      beagle_fatal("1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4"), "BEAGLE 12-token row") &&
         ok;
    ok = expect_fatal([header] {
             read_beagle_map(header + "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5 0.6\n");
         },
                      beagle_fatal("1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5 0.6"), "BEAGLE 14-token row") &&
         ok;
    ok = expect_fatal([header] {
             read_beagle_map(header + "\n");
         },
                      beagle_fatal(""), "BEAGLE blank row") &&
         ok;
    ok = expect_fatal([header] {
             read_beagle_map(header + "1 rs0 1000 A\n");
         },
                      beagle_fatal("1 rs0 1000 A"), "BEAGLE row missing an allele") &&
         ok;
    ok = expect_fatal([header] {
             read_beagle_map(header + "chr1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n");
         },
                      beagle_fatal("chr1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5"), "BEAGLE non-integer chromosome") &&
         ok;
    ok = expect_fatal([header] {
             read_beagle_map(header + "1 rs0 pos A G x x x 0.1 0.2 0.3 0.4 0.5\n");
         },
                      beagle_fatal("1 rs0 pos A G x x x 0.1 0.2 0.3 0.4 0.5"), "BEAGLE non-integer position") &&
         ok;
    return ok;
}

bool test_fatal_rsq() {
    bool ok = true;
    ok = expect_fatal([] {
             read_rsq_update("rs1 2.1\n", K_RSQ_MAP, 3);
         },
                      invalid_rsq_fatal("rs1"), "Rsq above 2.0") &&
         ok;
    ok = expect_fatal([] {
             read_rsq_update("rs2 -0.1\n", K_RSQ_MAP, 3);
         },
                      invalid_rsq_fatal("rs2"), "negative Rsq") &&
         ok;
    ok = expect_fatal([] {
             const std::map<std::string, int> snp_name_map = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
             dosage_map::filter_rsq(snp_name_map, {0.7, 0.3, 0.9}, 1.0);
         },
                      K_NO_RSQ_RETAINED, "filter removes every SNP") &&
         ok;
    return ok;
}
#endif

} // namespace

int main() {
    bool ok = true;
    ok = test_plain_valid() && ok;
    ok = test_plain_rsq_hat() && ok;
    ok = test_plain_final_row_without_newline() && ok;
    ok = test_plain_blank_line_terminates() && ok;
    ok = test_gz_mode_terminated_text() && ok;
    ok = test_gz_mode_skips_unterminated_final_row() && ok;
    ok = test_beagle_valid() && ok;
    ok = test_beagle_final_row_without_newline() && ok;
    ok = test_beagle_header_only() && ok;
    ok = test_beagle_overlong_row_stops_silently() && ok;
    ok = test_read_rsq_updates_known_snps() && ok;
    ok = test_read_rsq_discards_extra_tokens() && ok;
    ok = test_read_rsq_skips_bare_final_name() && ok;
    ok = test_read_rsq_final_value_without_newline() && ok;
    ok = test_read_rsq_empty_input() && ok;
    ok = test_filter_rsq() && ok;
    ok = test_filter_rsq_keeps_cutoff_value() && ok;
    ok = test_mach_filter_reads_id_lists() && ok;
    ok = test_mach_filter_keeps_first_duplicate_index() && ok;
    ok = test_mach_individuals_ids() && ok;
    ok = test_mach_individuals_filtering() && ok;
    ok = test_mach_individuals_stops_at_blank_line() && ok;
    ok = test_mach_individuals_empty_and_unterminated() && ok;
    ok = test_mach_dosage_values() && ok;
    ok = test_mach_dosage_mask() && ok;
    ok = test_mach_dosage_missing_sentinels() && ok;
    ok = test_mach_dosage_short_row_reuses_token() && ok;
    ok = test_mach_dosage_stops_at_malformed_row() && ok;
    ok = test_mach_dosage_empty_selection() && ok;
    ok = test_beagle_samples() && ok;
    ok = test_beagle_samples_short_header() && ok;
    ok = test_beagle_dosage_values() && ok;
    ok = test_beagle_dosage_masks() && ok;
    ok = test_beagle_dosage_drops_unterminated_row() && ok;
    ok = test_beagle_dosage_short_row_reuses_value() && ok;
#ifndef _WIN32
    ok = test_fatal_headers() && ok;
    ok = test_fatal_rows() && ok;
    ok = test_fatal_beagle_rows() && ok;
    ok = test_fatal_rsq() && ok;
    ok = expect_fatal([] {
             dosage_map::read_mach_filter("no_such_dir/ids.txt", "", "");
         },
                      "Error: cannot open the file [no_such_dir/ids.txt] to read.\n"
                      "An error occurs, please check the options or data\n",
                      "missing filter file") &&
         ok;
    ok = expect_fatal([] {
             read_beagle_values("rsX A G 0 1 2\n", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
         },
                      "Error: the 1 th SNP [rs0] in the summary file doesn't match to that in the dosage file.\n\n"
                      "An error occurs, please check the options or data\n",
                      "BEAGLE SNP name mismatch") &&
         ok;
#endif
    return ok ? 0 : 1;
}
