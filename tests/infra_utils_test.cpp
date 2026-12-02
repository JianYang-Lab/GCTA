#include "infra/OptionIO.h"
#include "infra/mem.hpp"
#include "infra/tables.h"
#include "infra/utils.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (!hasVectorDuplicate(std::vector<int>{1, 2, 1}) || hasVectorDuplicate(std::vector<int>{1, 2, 3})) {
        return fail("duplicate detection failed");
    }
    std::vector<int> unique{3, 1, 3, 2, 1};
    removeDuplicateSort(unique);
    if (unique != std::vector<int>({1, 2, 3})) return fail("duplicate removal failed");

    std::vector<std::string> primary{"b", "a", "c"};
    std::vector<int> values{2, 1, 2, 1};
    std::vector<int> secondary{30, 40, 10, 20};
    auto indices = sort_indexes(values, secondary);
    if (indices != std::vector<size_t>({3, 1, 2, 0})) return fail("two-key sorting failed");
    if (!sort_indexes(values, std::vector<int>{1}).empty()) return fail("mismatched sort inputs were accepted");

    std::vector<uint32_t> first_indices, second_indices;
    vector_commonIndex(primary, std::vector<std::string>{"c", "a"}, first_indices, second_indices);
    if (first_indices != std::vector<uint32_t>({1, 2}) || second_indices != std::vector<uint32_t>({1, 0})) {
        return fail("common-index mapping failed");
    }
    vector_commonIndex_sorted1(primary, primary, first_indices, second_indices);
    if (first_indices != std::vector<uint32_t>({0, 1, 2}) || second_indices != first_indices) {
        return fail("identical common-index mapping failed");
    }

    std::vector<std::vector<int>> combinations;
    permute_vector(std::vector<std::vector<int>>{{1, 2}, {3, 4}}, combinations);
    if (combinations != std::vector<std::vector<int>>({{1, 3}, {1, 4}, {2, 3}, {2, 4}})) {
        return fail("vector permutation failed");
    }
    permute_vector({}, combinations);
    if (combinations.size() != 5 || !combinations.back().empty()) return fail("empty permutation failed");
    if (to_string_precision(1.25, 2) != "1.25" || to_string_precision(2.0) != "2.000000") {
        return fail("precision formatting failed");
    }
    bool found = false;
    if (findElementVector(primary, std::string("c"), found) != 2 || !found) return fail("existing element search failed");
    if (findElementVector(primary, std::string("missing"), found) != -1 || found) return fail("missing element search failed");

    std::vector<std::string> fields{"stale"};
    if (split_legacy_string("  alpha,beta;;gamma\t delta \n", fields) != 4 ||
        fields != std::vector<std::string>({"alpha", "beta", "gamma", "delta"})) {
        return fail("legacy string splitting failed");
    }
    if (split_legacy_string("one::two|three", fields, ":|") != 3 ||
        fields != std::vector<std::string>({"one", "two", "three"})) {
        return fail("legacy string splitting with custom separators failed");
    }
    if (split_legacy_string("alpha beta:gamma delta", fields, ":") != 2 ||
        fields != std::vector<std::string>({"alpha beta", "gamma delta"})) {
        return fail("legacy string splitting replaced the default separators");
    }
    if (split_legacy_string("alpha\vbeta\rgamma", fields) != 3 ||
        fields != std::vector<std::string>({"alpha", "beta", "gamma"})) {
        return fail("legacy string splitting mishandled non-pool bytes");
    }
    fields.clear();
    if (split_legacy_string(" ,;\t", fields) != 0 || !fields.empty()) {
        return fail("legacy string splitting accepted separator-only input");
    }
    fields = {"stale"};
    if (split_legacy_string("", fields) != 0 || fields != std::vector<std::string>({"stale"})) {
        return fail("legacy string splitting cleared fields for empty input");
    }

    if (first_legacy_string("alpha/beta", '/') != "alpha" ||
        first_legacy_string("alpha/beta/gamma", '/') != "alpha" ||
        first_legacy_string("/beta", '/') != "" ||
        first_legacy_string("alpha//beta", '/') != "alpha" ||
        first_legacy_string("alpha/", '/') != "alpha" ||
        first_legacy_string("alpha", '/') != "" ||
        !first_legacy_string("", '/').empty()) {
        return fail("legacy first-string extraction failed");
    }
    if (last_legacy_string("alpha/beta", '/') != "beta" ||
        last_legacy_string("alpha/beta/gamma", '/') != "gamma" ||
        last_legacy_string("/beta", '/') != "beta" ||
        last_legacy_string("alpha//beta", '/') != "beta" ||
        !last_legacy_string("alpha/", '/').empty() ||
        last_legacy_string("alpha", '/') != "" ||
        !last_legacy_string("", '/').empty()) {
        return fail("legacy last-string extraction failed");
    }
    if (legacy_sub_string(" alpha,beta;;gamma\t delta \n", 0) != "alpha" ||
        legacy_sub_string(" alpha,beta;;gamma\t delta \n", 1) != "beta" ||
        legacy_sub_string(" alpha,beta;;gamma\t delta \n", 2) != "gamma" ||
        legacy_sub_string(" alpha,beta;;gamma\t delta \n", 3) != "delta") {
        return fail("legacy substring positions failed");
    }
    if (legacy_sub_string("alpha.beta:gamma delta", 0) != "alpha.beta:gamma" ||
        legacy_sub_string("alpha.beta:gamma delta", 1) != "delta") {
        return fail("legacy substring default tokenization failed");
    }

    std::string case_text = "MiXeD-Text 42!?";
    uppercase_legacy(case_text);
    if (case_text != "MIXED-TEXT 42!?") return fail("legacy uppercase conversion failed");
    lowercase_legacy(case_text);
    if (case_text != "mixed-text 42!?") return fail("legacy lowercase conversion failed");

    case_text = "ALREADY-UPPER 42";
    uppercase_legacy(case_text);
    if (case_text != "ALREADY-UPPER 42") return fail("legacy uppercase changed uppercase text");
    case_text = "already-lower 42";
    lowercase_legacy(case_text);
    if (case_text != "already-lower 42") return fail("legacy lowercase changed lowercase text");

    case_text = "0123456789 !\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~";
    const std::string punctuation = case_text;
    uppercase_legacy(case_text);
    lowercase_legacy(case_text);
    if (case_text != punctuation) return fail("legacy case conversion changed digits or punctuation");

    std::string empty_text;
    uppercase_legacy(empty_text);
    lowercase_legacy(empty_text);
    if (!empty_text.empty()) return fail("legacy case conversion changed empty text");

    const std::string high_bytes{"\x80\xC3\x84\xE9\xFF", 5};
    std::string high_text = high_bytes;
    uppercase_legacy(high_text);
    if (high_text != high_bytes) return fail("legacy uppercase changed non-ASCII bytes");
    lowercase_legacy(high_text);
    if (high_text != high_bytes) return fail("legacy lowercase changed non-ASCII bytes");

    std::vector<int> matches{7, 8};
    match_legacy_ids({"b", "a", "missing", "c"}, {"a", "b", "c"}, matches);
    if (matches != std::vector<int>({1, 0, -9, 2})) return fail("legacy id matching failed");
    match_legacy_ids({"b", "a"}, {"a", "b", "a"}, matches);
    if (matches != std::vector<int>({1, 0})) return fail("legacy id matching did not keep the first duplicate");
    match_legacy_ids({"a", "a", "b"}, {"a", "b"}, matches);
    if (matches != std::vector<int>({0, 0, 1})) return fail("legacy id matching did not repeat duplicate mappings");
    matches = {7, 8};
    match_legacy_ids({}, {"a"}, matches);
    if (!matches.empty()) return fail("legacy id matching did not clear the output");
    matches = {7, 8};
    match_legacy_ids({"a", "b"}, {}, matches);
    if (matches != std::vector<int>({-9, -9})) return fail("legacy id matching accepted an empty second list");

    std::map<std::string, int> id_map{{"a", 30}, {"b", 40}, {"c", 10}, {"d", 20}};
    std::vector<int> keep{9};
    keep_id_map({"a", "c"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 10}})) return fail("id-map keep failed");
    if (keep != std::vector<int>({10, 30})) return fail("id-map keep ordering failed");

    id_map = {{"a", 5}, {"b", 2}, {"c", 3}};
    keep_id_map({"a", "a"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 5}})) return fail("duplicate id-map keep failed");
    if (keep != std::vector<int>({5})) return fail("duplicate id-map keep ordering failed");

    id_map = {{"a", 1}, {"b", 2}};
    keep_id_map({"missing", "missing"}, id_map, keep);
    if (!id_map.empty() || !keep.empty()) return fail("unknown id-map keep did not empty the map");

    id_map = {{"a", 30}, {"b", 10}, {"c", 20}};
    remove_id_map({"b"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 20}})) return fail("id-map removal failed");
    if (keep != std::vector<int>({20, 30})) return fail("id-map removal ordering failed");

    keep = {7};
    remove_id_map({}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 30}, {"c", 20}})) return fail("empty id-map removal changed the map");
    if (keep != std::vector<int>({20, 30})) return fail("empty id-map removal did not rebuild keep");

    keep_id_map({}, id_map, keep);
    if (!id_map.empty() || !keep.empty()) return fail("empty id-map keep did not empty the map");

    id_map = {{"a", 5}, {"b", 1}, {"c", 5}, {"d", 1}};
    remove_id_map({"b", "b", "missing"}, id_map, keep);
    if (id_map != std::map<std::string, int>({{"a", 5}, {"c", 5}, {"d", 1}})) {
        return fail("duplicate id-map removal failed");
    }
    if (keep != std::vector<int>({1, 5, 5})) return fail("duplicate id-map values were not kept");

    std::map<std::string, int> membership{{"b", 7}, {"d", 2}};
    if (membership_mask({"a", "b", "c", "d"}, membership) != std::vector<int>({0, 1, 0, 1})) {
        return fail("membership mask failed");
    }
    if (!membership_mask({}, membership).empty()) return fail("empty membership mask failed");
    if (membership_mask({"a", "b"}, {}) != std::vector<int>({0, 0})) {
        return fail("membership mask accepted an empty index");
    }

    if (getOSName().empty() || getSSEvar().empty() || getLocalTime().empty()) return fail("system helpers failed");
    if (getFileName("plain") != "plain" || getFileName("/tmp/prefix") != "prefix") return fail("basename failed");
    if (getPathName("plain") != "" || getPathName("/tmp/prefix") != "/tmp") return fail("dirname failed");
    if (joinPath("", "prefix") != "prefix" || joinPath("/tmp/", "prefix") != "/tmp/prefix") {
        return fail("path joining failed");
    }

#ifndef _WIN32
    unsetenv("HOSTNAME");
    if (getHostName().empty()) return fail("hostname fallback failed");
#endif

    FILE* stream = tmpfile();
    if (!stream) return fail("temporary file creation failed");
    const uint32_t binary_values[]{11, 29};
    if (fwrite(binary_values, sizeof(uint32_t), 2, stream) != 2) return fail("temporary file write failed");
    if (getFileSize(stream) != sizeof(binary_values) || getFileSize(nullptr) != 0) return fail("file size helper failed");
    if (getFileByteSize(stream) != sizeof(binary_values)) return fail("file byte-size helper failed");
    uint32_t restored[2]{};
    readBytes(stream, 2, restored);
    if (restored[0] != binary_values[0] || restored[1] != binary_values[1]) return fail("binary array read failed");
    rewind(stream);
    if (read1Byte<uint8_t>(stream) != static_cast<uint8_t>(binary_values[0])) return fail("single-byte read failed");
    fclose(stream);

    const std::filesystem::path directory = std::filesystem::current_path() / "infra_utils_output";
    std::filesystem::create_directories(directory);
    const auto input_path = directory / "options.txt";
    const auto first_path = directory / "first.bed";
    const auto second_path = directory / "second.bed";
    std::ofstream(first_path).put('x');
    std::ofstream(second_path).put('x');
    std::ofstream(input_path) << "\n"
                              << first_path.string() << "\r\n"
                              << first_path.string() << "\n"
                              << (directory / "second").string() << "\n"
                              << "x\n";
    std::map<std::string, std::vector<std::string>> parsed{{"--bed", {first_path.string(), second_path.string()}}};
    std::map<std::string, std::string> options;
    addOneFileOption("bed", "", "--bed", parsed, options);
    if (options["bed"] != first_path) return fail("single-file option failed");
    std::map<std::string, std::vector<std::string>> list_option{{"--list", {input_path.string()}}};
    addMFileListsOption("beds", ".bed", "--list", list_option, options);
    const std::string expected_files = first_path.string() + "\t" + second_path.string() + "\tx.bed";
    if (options["beds"] != expected_files) {
        std::cerr << "Actual file list: " << options["beds"] << "\nExpected file list: " << expected_files << std::endl;
        return fail("multi-file option normalization failed");
    }
    std::map<std::string, double> numeric_options;
    addOneValOption("maf", "--maf", parsed, numeric_options, 0.05, 0.0, 0.5);
    if (numeric_options["maf"] != 0.05) return fail("numeric option default failed");
    std::map<std::string, std::vector<std::string>> numeric_input{{"--maf", {"0.25"}}};
    addOneValOption("maf", "--maf", numeric_input, numeric_options, 0.05, 0.0, 0.5);
    if (numeric_options["maf"] != 0.25) return fail("numeric option parsing failed");

    const auto table_path = directory / "table.txt";
    std::ofstream(table_path) << "# FID IID VALUE\nF1 I1 1.5 okay\nF2 I2 2.5 extra surplus\n";
    std::vector<std::string> header;
    std::map<int, std::vector<std::string>> columns;
    int header_lines = 0;
    if (!readTxtList(table_path, 3, header, header_lines, columns)) return fail("text table read failed");
    if (header_lines != 1 || header.size() != 4 || columns[0] != std::vector<std::string>({"F1", "F2"}) ||
        columns[2] != std::vector<std::string>({"1.5", "2.5"})) {
        return fail("text table contents differ");
    }
    std::ifstream invalid((directory / "missing.txt").string());
    bool ioerr = false;
    int column_count = 0;
    if (getListHeaderNew(&invalid, ioerr, column_count, header, header_lines) || !ioerr) {
        return fail("invalid stream was not reported");
    }

    static GBitCountTable table;
    if (table.get(0, 0) != 8 || table.get(0xe4, 0) != 5 || table.get(0xe4, 1) != 1 ||
        table.get(0xe4, 2) != 1 || table.get(0xe4, 3) != 1) {
        std::cerr << "Lookup rows: " << table.get(0, 0) << "; "
                  << table.get(0xe4, 0) << "," << table.get(0xe4, 1) << ","
                  << table.get(0xe4, 2) << "," << table.get(0xe4, 3) << std::endl;
        return fail("genotype lookup table failed");
    }
    std::vector<uint16_t> encoded{0, 0xe4, 0xffff};
    uint32_t hom_ref = 0, het = 0, hom_alt = 0;
    table.set_count(encoded, hom_ref, het, hom_alt);
    if (hom_ref != 13 || het != 1 || hom_alt != 9) return fail("genotype count accumulation failed");

#ifdef __linux__
    if (getVMemKB() <= 0 || getMemKB() <= 0 || getVMPeakKB() <= 0 || getMemPeakKB() <= 0) {
        return fail("process memory counters failed");
    }
#endif

    std::filesystem::remove_all(directory);
    return 0;
}
