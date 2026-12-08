#include "infra/file_utils.h"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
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
    std::string str() const {
        return output_.str();
    }

  private:
    std::ostringstream output_;
    std::streambuf* previous_;
};

template <typename Callback>
std::string capture_output(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp =
            std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_option_io_test_" + std::to_string(stamp) + "_" +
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
    const std::filesystem::path& path() const {
        return path_;
    }

  private:
    std::filesystem::path path_;
};

std::string strip_ansi(std::string text) {
    std::string stripped;
    stripped.reserve(text.size());
    for (std::size_t index = 0; index < text.size(); ++index) {
        if (text[index] == '\033' && index + 1 < text.size() &&
            text[index + 1] == '[') {
            index += 2;
            while (index < text.size() &&
                   !(text[index] >= '@' && text[index] <= '~')) {
                ++index;
            }
            continue;
        }
        stripped.push_back(text[index]);
    }
    return stripped;
}

#ifndef _WIN32

bool expect_fatal(const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() /
        ("gcta_option_io_" + std::to_string(getpid()) + "_" + label + ".out");
    std::cout.flush();
    std::cerr.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        if (!freopen(path.c_str(), "w", stderr)) _exit(2);
        try {
            action();
        } catch (...) {
            _exit(3);
        }
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status), label + " did not exit normally")) return false;
    if (!check(WEXITSTATUS(status) == EXIT_FAILURE,
               label + " exited with " + std::to_string(WEXITSTATUS(status)) +
                   ", expected " + std::to_string(EXIT_FAILURE))) {
        return false;
    }
    const std::string stripped = strip_ansi(contents);
    if (stripped.find(expected) != std::string::npos &&
        stripped.find("An error occurs, please check the options or data") !=
            std::string::npos) {
        return true;
    }
    std::cerr << label << " diagnostic differs\nexpected to contain:\n["
              << expected << "]\nactual:\n[" << stripped << "]" << std::endl;
    return false;
}

#endif

void test_byte_readers(const std::filesystem::path& directory) {
    const std::filesystem::path path = directory / "bytes.bin";
    FILE* stream = std::fopen(path.c_str(), "wb");
    if (!check(stream != nullptr, "could not create the byte file")) return;
    const std::uint32_t values[]{11, 29};
    check(std::fwrite(values, sizeof(std::uint32_t), 2, stream) == 2,
          "could not write the byte file");
    std::fclose(stream);

    stream = std::fopen(path.c_str(), "rb");
    if (!check(stream != nullptr, "could not read the byte file")) return;
    std::uint32_t restored[2]{};
    read_bytes(stream, 2, restored);
    check(restored[0] == values[0] && restored[1] == values[1],
          "readBytes did not restore the array");
    std::rewind(stream);
    check(read1_byte<std::uint8_t>(stream) ==
              static_cast<std::uint8_t>(values[0]),
          "read1Byte did not return the first byte");
    std::rewind(stream);
    char characters[4]{};
    read_bytes(stream, 4, characters);
    check(static_cast<std::uint8_t>(characters[0]) ==
              static_cast<std::uint8_t>(values[0]),
          "readBytes<char> did not restore the bytes");
    std::rewind(stream);
    float floats[1]{};
    read_bytes(stream, 1, floats);
    check(floats[0] != 0.0F, "readBytes<float> did not read a value");
    std::rewind(stream);
    check(read1_byte<unsigned int>(stream) == values[0],
          "read1Byte<unsigned int> did not return the first word");
    std::rewind(stream);
    check(read1_byte<unsigned short>(stream) ==
              static_cast<unsigned short>(values[0]),
          "read1Byte<unsigned short> did not return the first half word");
    std::fclose(stream);
}

void test_value_options() {
    std::map<std::string, std::vector<std::string>> empty;
    std::map<std::string, double> numeric;

    add_one_val_option("maf", "--maf", empty, numeric, 0.05, 0.0, 0.5);
    check(numeric["maf"] == 0.05, "numeric option did not use the default");

    std::map<std::string, std::vector<std::string>> single{{"--maf", {"0.25"}}};
    add_one_val_option("maf", "--maf", single, numeric, 0.05, 0.0, 0.5);
    check(numeric["maf"] == 0.25, "numeric option did not parse a double");
}

void test_lists_and_files(const std::filesystem::path& directory) {
    const std::filesystem::path first = directory / "first.bed";
    const std::filesystem::path second = directory / "second.bed";
    std::ofstream(first).put('x');
    std::ofstream(second).put('x');

    std::map<std::string, std::vector<std::string>> parsed{
        {"--bed", {first.string(), second.string()}}};
    std::map<std::string, std::string> options;
    const std::string warning = strip_ansi(capture_output([&] {
        add_one_file_option("bed", "", "--bed", parsed, options);
    }));
    check(options["bed"] == first.string(),
          "multiple-file option did not keep the first file");
    check(warning ==
              "Warning: There are multiple --bed. Only the first item will be used in the analysis.\n",
          "multiple-file warning is \"" + warning + "\"");

    const std::filesystem::path list_path = directory / "beds.txt";
    std::ofstream(list_path) << "\n"
                             << first.string() << "\r\n"
                             << first.string() << "\n"
                             << (directory / "third").string() << "\n"
                             << "x\n";
    std::map<std::string, std::vector<std::string>> list_option{
        {"--list", {list_path.string(), list_path.string()}}};
    const std::string list_warning = strip_ansi(capture_output([&] {
        add_m_file_lists_option("beds", ".bed", "--list", list_option, options);
    }));
    check(options["beds"] == first.string() + "\t" +
                                 (directory / "third").string() + ".bed\tx.bed",
          "multi-file list did not normalize and deduplicate the files");
    check(list_warning ==
              "Warning: There are multiple --list. Only the first item will be used in the analysis.\n",
          "multiple-list warning is \"" + list_warning + "\"");
}

void test_text_list(const std::filesystem::path& directory) {
    const std::filesystem::path header_path = directory / "header.txt";
    std::ofstream(header_path) << "# FID IID VALUE\nF1 I1 1.5 x\nF2 I2 2.5 y\n";
    std::vector<std::string> head;
    std::map<int, std::vector<std::string>> columns;
    int header_lines = -1;
    check(read_txt_list(header_path.string(), 3, head, header_lines, columns),
          "header text table was rejected");
    check(header_lines == 1 && head.size() == 4 &&
              head[0] == "#" && head[3] == "VALUE",
          "header text table did not preserve the header");
    check(columns[0] == std::vector<std::string>({"F1", "F2"}),
          "header text table did not fill the first column");

    const std::filesystem::path extra_path = directory / "extra.txt";
    std::ofstream(extra_path) << "a b c\n1 2 3 4\n";
    head.clear();
    columns.clear();
    const std::string warning = strip_ansi(capture_output([&] {
        check(read_txt_list(extra_path.string(), 3, head, header_lines, columns),
              "extra-field table was rejected");
    }));
    check(warning ==
              "Warning: the file [" + extra_path.string() +
                  "] contains extra number of elements in line 2.\n",
          "extra-field warning is \"" + warning + "\"");
    check(columns[2] == std::vector<std::string>({"c", "3"}),
          "extra-field table did not keep the expected columns");

    const std::filesystem::path inconsistent_path = directory / "inconsistent.txt";
    std::ofstream(inconsistent_path) << "# a b c\n1 2 3\n";
    std::ifstream inconsistent(inconsistent_path);
    bool ioerr = true;
    int column_count = -1;
    head.clear();
    header_lines = -1;
    check(!get_list_header_new(&inconsistent, ioerr, column_count, head,
                               header_lines),
          "inconsistent header was accepted");
    check(!ioerr && column_count == 3,
          "inconsistent header reported the wrong column count");
    inconsistent.close();

    // A stream with only comments has no header; readTxtList turns this into
    // the "blank header line or no valid text data" error.
    const std::filesystem::path comments_path = directory / "comments.txt";
    std::ofstream(comments_path) << "# first\n# second\n";
    std::ifstream comments(comments_path);
    ioerr = true;
    column_count = -1;
    head.clear();
    header_lines = -1;
    check(!get_list_header_new(&comments, ioerr, column_count, head, header_lines),
          "comment-only list was accepted as a header");
    check(!ioerr && column_count == 0 && header_lines == 2,
          "comment-only list reported the wrong state");
    comments.close();

    const std::filesystem::path empty_text = directory / "empty.txt";
    std::ofstream(empty_text).close();
    std::ifstream empty_stream(empty_text);
    ioerr = true;
    column_count = -1;
    head.clear();
    header_lines = -1;
    check(!get_list_header_new(&empty_stream, ioerr, column_count, head,
                               header_lines),
          "empty list was accepted as a header");
    check(!ioerr && column_count == 0 && header_lines == 0,
          "empty list reported the wrong state");
    empty_stream.close();
}

#ifndef _WIN32

void test_fatal_readers(const std::filesystem::path& directory) {
    const std::filesystem::path short_path = directory / "short.bin";
    {
        std::ofstream short_file(short_path, std::ios::binary);
        const std::uint32_t value = 7;
        short_file.write(reinterpret_cast<const char*>(&value), sizeof(value));
    }
    const std::filesystem::path empty_path = directory / "empty.bin";
    std::ofstream(empty_path).close();

    bool ok = true;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(short_path.c_str(), "rb");
                 std::uint32_t destination[2]{};
                 read_bytes(stream, 2, destination);
                 std::fclose(stream);
             },
             "on reading bgen file on position 4", "readBytes short") &&
         ok;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(empty_path.c_str(), "rb");
                 (void)read1_byte<std::uint8_t>(stream);
                 std::fclose(stream);
             },
             "on reading bgen file on position 0", "read1Byte empty") &&
         ok;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(short_path.c_str(), "rb");
                 char destination[5]{};
                 read_bytes(stream, 5, destination);
                 std::fclose(stream);
             },
             "on reading bgen file on position 4", "readBytes char short") &&
         ok;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(short_path.c_str(), "rb");
                 float destination[2]{};
                 read_bytes(stream, 2, destination);
                 std::fclose(stream);
             },
             "on reading bgen file on position 4", "readBytes float short") &&
         ok;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(empty_path.c_str(), "rb");
                 (void)read1_byte<unsigned int>(stream);
                 std::fclose(stream);
             },
             "on reading bgen file on position 0", "read1Byte unsigned int") &&
         ok;
    ok = expect_fatal(
             [&] {
                 FILE* stream = std::fopen(empty_path.c_str(), "rb");
                 (void)read1_byte<unsigned short>(stream);
                 std::fclose(stream);
             },
             "on reading bgen file on position 0", "read1Byte unsigned short") &&
         ok;
    check(ok, "one or more byte-reader diagnostics differ");
}

void test_fatal_value_options() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 std::map<std::string, std::vector<std::string>> input{
                     {"--maf", {"abc"}}};
                 std::map<std::string, double> numeric;
                 add_one_val_option("maf", "--maf", input, numeric, 0.05, 0.0,
                                    0.5);
             },
             "illegal value in --maf.", "value option invalid") &&
         ok;
    ok = expect_fatal(
             [] {
                 std::map<std::string, std::vector<std::string>> input{
                     {"--maf", {"-1"}}};
                 std::map<std::string, double> numeric;
                 add_one_val_option("maf", "--maf", input, numeric, 0.05, 0.0,
                                    0.5);
             },
             "--maf can't be smaller than 0.000000 or larger than 0.500000.",
             "value option low") &&
         ok;
    ok = expect_fatal(
             [] {
                 std::map<std::string, std::vector<std::string>> input{
                     {"--maf", {"1"}}};
                 std::map<std::string, double> numeric;
                 add_one_val_option("maf", "--maf", input, numeric, 0.05, 0.0,
                                    0.5);
             },
             "--maf can't be smaller than 0.000000 or larger than 0.500000.",
             "value option high") &&
         ok;
    ok = expect_fatal(
             [] {
                 std::map<std::string, std::vector<std::string>> input{
                     {"--maf", {"0.1", "0.2"}}};
                 std::map<std::string, double> numeric;
                 add_one_val_option("maf", "--maf", input, numeric, 0.05, 0.0,
                                    0.5);
             },
             "multiple value in --maf are not supported currently",
             "value option multiple") &&
         ok;
    check(ok, "one or more numeric-option diagnostics differ");
}

void test_fatal_lists_and_files(const std::filesystem::path& directory) {
    const std::filesystem::path first = directory / "first.bed";
    std::ofstream(first).put('x');
    const std::filesystem::path empty_list = directory / "empty_list.txt";
    std::ofstream(empty_list).close();
    const std::filesystem::path short_list = directory / "short_list.txt";
    std::ofstream(short_list) << "a b c\n1 2\n";
    const std::filesystem::path narrow_list = directory / "narrow_list.txt";
    std::ofstream(narrow_list) << "a b\n1 2\n";
    const std::filesystem::path inconsistent_list =
        directory / "inconsistent_list.txt";
    std::ofstream(inconsistent_list) << "# a b c\n1 2 3\n";
    const std::filesystem::path comments_list = directory / "comments_list.txt";
    std::ofstream(comments_list) << "# first\n# second\n";

    bool ok = true;
    ok = expect_fatal(
             [&] {
                 std::map<std::string, std::vector<std::string>> parsed{
                     {"--bed", {}}};
                 std::map<std::string, std::string> options;
                 add_one_file_option("bed", "", "--bed", parsed, options);
             },
             "no --bed parameter found", "single file empty") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::map<std::string, std::vector<std::string>> parsed{
                     {"--bed", {(directory / "missing.bed").string()}}};
                 std::map<std::string, std::string> options;
                 add_one_file_option("bed", "", "--bed", parsed, options);
             },
             "--bed " + (directory / "missing.bed").string() + " not found",
             "single file missing") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::map<std::string, std::vector<std::string>> parsed{
                     {"--list", {}}};
                 std::map<std::string, std::string> options;
                 add_m_file_lists_option("beds", ".bed", "--list", parsed, options);
             },
             "no --list parameter found", "file list empty") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::map<std::string, std::vector<std::string>> parsed{
                     {"--list", {empty_list.string()}}};
                 std::map<std::string, std::string> options;
                 add_m_file_lists_option("beds", ".bed", "--list", parsed, options);
             },
             "no item in [" + empty_list.string() + "].", "file list no items") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::vector<std::string> head;
                 std::map<int, std::vector<std::string>> columns;
                 int header_lines = 0;
                 read_txt_list((directory / "missing.txt").string(), 1, head,
                               header_lines, columns);
             },
             "can't read [" + (directory / "missing.txt").string() + "].",
             "text list missing") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::vector<std::string> head;
                 std::map<int, std::vector<std::string>> columns;
                 int header_lines = 0;
                 read_txt_list(inconsistent_list.string(), 1, head, header_lines,
                               columns);
             },
             "data are inconsistent with the headers.",
             "text list inconsistent header") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::vector<std::string> head;
                 std::map<int, std::vector<std::string>> columns;
                 int header_lines = 0;
                 read_txt_list(comments_list.string(), 1, head, header_lines,
                               columns);
             },
             "blank header line or no valid text data.",
             "text list comments only") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::vector<std::string> head;
                 std::map<int, std::vector<std::string>> columns;
                 int header_lines = 0;
                 read_txt_list(narrow_list.string(), 4, head, header_lines,
                               columns);
             },
             "the number of fields in [" + narrow_list.string() +
                 "] is less than 4.",
             "text list minimum fields") &&
         ok;
    ok = expect_fatal(
             [&] {
                 std::vector<std::string> head;
                 std::map<int, std::vector<std::string>> columns;
                 int header_lines = 0;
                 read_txt_list(short_list.string(), 1, head, header_lines,
                               columns);
             },
             "the file [" + short_list.string() +
                 "] contains different number of elements in line 2.",
             "text list short row") &&
         ok;
    check(ok, "one or more option-file diagnostics differ");
}

#endif

} // namespace

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) {
        std::cerr << "could not create a temporary test directory" << std::endl;
        return 2;
    }

    test_byte_readers(temporary.path());
    test_value_options();
    test_lists_and_files(temporary.path());
    test_text_list(temporary.path());
#ifndef _WIN32
    test_fatal_readers(temporary.path());
    test_fatal_value_options();
    test_fatal_lists_and_files(temporary.path());
#endif

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all option IO edge checks passed" << std::endl;
    return 0;
}
