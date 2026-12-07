#include "cli/OptionFile.h"

#include "infra/file_utils.h"

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    if (get_file_name("plain") != "plain" || get_file_name("/tmp/prefix") != "prefix") return fail("basename failed");
    if (get_path_name("plain") != "" || get_path_name("/tmp/prefix") != "/tmp") return fail("dirname failed");
    if (join_path("", "prefix") != "prefix" || join_path("/tmp/", "prefix") != "/tmp/prefix" ||
        join_path("/tmp", "prefix") != "/tmp/prefix") {
        return fail("path joining failed");
    }

    FILE* stream = tmpfile();
    if (!stream) return fail("temporary file creation failed");
    const uint32_t binary_values[]{11, 29};
    if (fwrite(binary_values, sizeof(uint32_t), 2, stream) != 2) return fail("temporary file write failed");
    if (get_file_size(stream) != sizeof(binary_values) || get_file_size(nullptr) != 0) return fail("file size helper failed");
    if (get_file_byte_size(stream) != sizeof(binary_values)) return fail("file byte-size helper failed");
    uint32_t restored[2]{};
    read_bytes(stream, 2, restored);
    if (restored[0] != binary_values[0] || restored[1] != binary_values[1]) return fail("binary array read failed");
    rewind(stream);
    if (read1_byte<uint8_t>(stream) != static_cast<uint8_t>(binary_values[0])) return fail("single-byte read failed");
    fclose(stream);

    const std::filesystem::path directory = std::filesystem::current_path() / "infra_utils_output";
    std::filesystem::create_directories(directory);
    const auto large_path = directory / "large-sparse.bin";
    std::ofstream(large_path, std::ios::binary).put('\0');
    const uint64_t large_file_size = static_cast<uint64_t>(3) << 30;
    std::filesystem::resize_file(large_path, large_file_size);
    FILE* large_stream = fopen(large_path.string().c_str(), "rb");
    if (!large_stream) return fail("large sparse file creation failed");
    if (get_file_size(large_stream) != large_file_size) return fail("64-bit file size helper failed");
    if (get_file_byte_size(large_stream) != large_file_size) return fail("64-bit file byte-size helper failed");
    fclose(large_stream);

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
    add_one_file_option("bed", "", "--bed", parsed, options);
    if (options["bed"] != first_path) return fail("single-file option failed");
    std::map<std::string, std::vector<std::string>> list_option{{"--list", {input_path.string()}}};
    add_m_file_lists_option("beds", ".bed", "--list", list_option, options);
    const std::string expected_files = first_path.string() + "\t" + second_path.string() + "\tx.bed";
    if (options["beds"] != expected_files) {
        std::cerr << "Actual file list: " << options["beds"] << "\nExpected file list: " << expected_files << std::endl;
        return fail("multi-file option normalization failed");
    }
    std::map<std::string, double> numeric_options;
    add_one_val_option("maf", "--maf", parsed, numeric_options, 0.05, 0.0, 0.5);
    if (numeric_options["maf"] != 0.05) return fail("numeric option default failed");
    std::map<std::string, std::vector<std::string>> numeric_input{{"--maf", {"0.25"}}};
    add_one_val_option("maf", "--maf", numeric_input, numeric_options, 0.05, 0.0, 0.5);
    if (numeric_options["maf"] != 0.25) return fail("numeric option parsing failed");

    const auto table_path = directory / "table.txt";
    std::ofstream(table_path) << "# FID IID VALUE\nF1 I1 1.5 okay\nF2 I2 2.5 extra surplus\n";
    std::vector<std::string> header;
    std::map<int, std::vector<std::string>> columns;
    int header_lines = 0;
    if (!read_txt_list(table_path, 3, header, header_lines, columns)) return fail("text table read failed");
    if (header_lines != 1 || header.size() != 4 || columns[0] != std::vector<std::string>({"F1", "F2"}) ||
        columns[2] != std::vector<std::string>({"1.5", "2.5"})) {
        return fail("text table contents differ");
    }
    std::ifstream invalid((directory / "missing.txt").string());
    bool ioerr = false;
    int column_count = 0;
    if (get_list_header_new(&invalid, ioerr, column_count, header, header_lines) || !ioerr) {
        return fail("invalid stream was not reported");
    }

#ifndef _WIN32
    const pid_t missing_child = fork();
    if (missing_child < 0) return fail("could not fork require_file_exists case");
    if (missing_child == 0) {
        require_file_exists((directory / "required-but-missing.txt").string());
        _exit(0);
    }
    int missing_status = 0;
    if (waitpid(missing_child, &missing_status, 0) != missing_child || !WIFEXITED(missing_status) ||
        WEXITSTATUS(missing_status) == 0) {
        return fail("require_file_exists accepted a missing file");
    }
#endif

    std::filesystem::remove_all(directory);
    return 0;
}
