#include "analysis/ld/LDRegion.h"

#include <chrono>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <system_error>
#include <type_traits>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_ld_region_" + std::to_string(stamp) + "_" +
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

#ifndef _WIN32
bool expect_fatal(const std::filesystem::path& directory,
                  const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    static int case_index = 0;
    const auto path = directory / ("fatal_" + std::to_string(getpid()) + "_" + std::to_string(case_index++) + ".out");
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
#endif

bool test_read_score(const std::filesystem::path& directory) {
    const auto path = directory / "scores.ld";
    // The empty line is not counted by the first pass, the whitespace-only
    // line is, and the last row has no trailing newline. Extra columns must
    // not be consumed as part of the record.
    const std::string contents =
        "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
        "rsA 1 1000 -0.125 0.123456789 16777217 0.99999994 123456.789 999 extra\n"
        "\n"
        "rsB\t2\t2147483647\t1e-12\t0.987654321\t7\t0.5\t2.5\ttrailing\n"
        "   \t \n"
        "rsC 22 3000000 2.5 0.0000001 9 0.25 0.0000001";
    if (!write_file(path, contents)) return false;

    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + path.string())) return false;
    const ld_region::Score score = ld_region::read_score(input, path.string());

    static_assert(std::is_same<std::decay<decltype(score.chromosomes_[0])>::type, int>::value,
                  "chromosomes must use the legacy int type");
    static_assert(std::is_same<std::decay<decltype(score.positions_[0])>::type, int>::value,
                  "positions must use the legacy int type");
    static_assert(std::is_same<std::decay<decltype(score.mu_[0])>::type, double>::value,
                  "mu must be double");
    static_assert(std::is_same<std::decay<decltype(score.mean_rsq_[0])>::type, float>::value,
                  "mean_rsq must be float");
    static_assert(std::is_same<std::decay<decltype(score.snp_num_[0])>::type, float>::value,
                  "snp_num must be float");
    static_assert(std::is_same<std::decay<decltype(score.max_rsq_[0])>::type, float>::value,
                  "max_rsq must be float");
    static_assert(std::is_same<std::decay<decltype(score.ldscore_[0])>::type, float>::value,
                  "ldscore must be float");

    if (!check(score.count_ == 4, "count is " + std::to_string(score.count_) + ", expected 4") ||
        !check(score.snp_names_.size() == 4 && score.chromosomes_.size() == 4 &&
                   score.positions_.size() == 4 && score.mu_.size() == 4 &&
                   score.mean_rsq_.size() == 4 && score.snp_num_.size() == 4 &&
                   score.max_rsq_.size() == 4 && score.ldscore_.size() == 4,
               "a score vector does not match the first-pass count")) return false;

    if (!check(score.snp_names_[0] == "rsA" && score.snp_names_[1] == "rsB" &&
                   score.snp_names_[2] == "rsC" && score.snp_names_[3].empty(),
               "SNP names differ")) return false;
    if (!check(score.chromosomes_[0] == 1 && score.chromosomes_[1] == 2 &&
                   score.chromosomes_[2] == 22 && score.chromosomes_[3] == 0,
               "chromosomes differ")) return false;
    if (!check(score.positions_[0] == 1000 && score.positions_[1] == 2147483647 &&
                   score.positions_[2] == 3000000 && score.positions_[3] == 0,
               "positions differ")) return false;

    // mu is doubled on read: -0.125 becomes -0.25 and 1e-12 becomes 2e-12.
    if (!check(score.mu_[0] == -0.25 && score.mu_[1] == 2e-12 &&
                   score.mu_[2] == 5.0 && score.mu_[3] == 0.0,
               "mu values differ")) return false;

    // The parsed values equal their float literals but not the wider double
    // literals, which proves float storage. The eighth column supplies the
    // score even when extra columns follow it.
    if (!check(score.mean_rsq_[0] == 0.123456789F &&
                   static_cast<double>(score.mean_rsq_[0]) != 0.123456789 &&
                   score.mean_rsq_[1] == 0.987654321F &&
                   score.mean_rsq_[2] == 0.0000001F &&
                   score.mean_rsq_[3] == 0.0F,
               "mean_rsq values differ")) return false;
    if (!check(score.snp_num_[0] == 16777216.0F &&
                   static_cast<double>(score.snp_num_[0]) != 16777217.0 &&
                   score.snp_num_[1] == 7.0F && score.snp_num_[2] == 9.0F &&
                   score.snp_num_[3] == 0.0F,
               "snp_num values differ")) return false;
    if (!check(score.max_rsq_[0] == 0.99999994F &&
                   static_cast<double>(score.max_rsq_[0]) != 0.99999994 &&
                   score.max_rsq_[1] == 0.5F && score.max_rsq_[2] == 0.25F &&
                   score.max_rsq_[3] == 0.0F,
               "max_rsq values differ")) return false;
    if (!check(score.ldscore_[0] == 123456.789F &&
                   static_cast<double>(score.ldscore_[0]) != 123456.789 &&
                   score.ldscore_[1] == 2.5F && score.ldscore_[2] == 0.0000001F &&
                   score.ldscore_[3] == 0.0F,
               "ldscore values differ")) return false;

    return true;
}

bool test_file_order(const std::filesystem::path& directory) {
    const auto path = directory / "reordered.ld";
    // Descending chromosomes and positions, plus extra columns, must come
    // back exactly in file order.
    const std::string contents =
        "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
        "rs9 2 500 0.5 0.5 1 0.5 1.5 extra\n"
        "rs1 22 100 0.5 0.5 1 0.5 1.5\n"
        "rs5 1 900 0.5 0.5 1 0.5 1.5 extra more\n";
    if (!write_file(path, contents)) return false;
    std::ifstream input(path);
    const ld_region::Score score = ld_region::read_score(input, path.string());
    return check(score.count_ == 3, "reordered count is " + std::to_string(score.count_)) &&
           check(score.snp_names_[0] == "rs9" && score.snp_names_[1] == "rs1" &&
                     score.snp_names_[2] == "rs5",
                 "reordered names differ") &&
           check(score.chromosomes_[0] == 2 && score.chromosomes_[1] == 22 &&
                     score.chromosomes_[2] == 1,
                 "reordered chromosomes differ") &&
           check(score.positions_[0] == 500 && score.positions_[1] == 100 &&
                     score.positions_[2] == 900,
                 "reordered positions differ") &&
           check(score.ldscore_[0] == 1.5F && score.ldscore_[1] == 1.5F &&
                     score.ldscore_[2] == 1.5F,
                 "reordered scores differ");
}

bool test_eof_break(const std::filesystem::path& directory) {
    const auto path = directory / "eof_break.ld";
    // A trailing name without fields is counted by the first pass, but the
    // second pass breaks on eof before it can become a record.
    const std::string contents =
        "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
        "rs0 1 1000 0.25 0.1 2 0.2 1.5\n"
        "rs1";
    if (!write_file(path, contents)) return false;
    std::ifstream input(path);
    const ld_region::Score score = ld_region::read_score(input, path.string());
    return check(score.count_ == 2, "eof-break count is " + std::to_string(score.count_)) &&
           check(score.snp_names_.size() == 2 && score.snp_names_[0] == "rs0" &&
                     score.snp_names_[1].empty(),
                 "eof-break names differ") &&
           check(score.mu_[0] == 0.5 && score.mu_[1] == 0.0, "eof-break mu values differ") &&
           check(score.mean_rsq_[0] == 0.1F && score.mean_rsq_[1] == 0.0F,
                 "eof-break mean_rsq values differ");
}

bool test_header_only(const std::filesystem::path& directory) {
    const auto path = directory / "header_only.ld";
    if (!write_file(path, "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n")) return false;
    std::ifstream input(path);
    const ld_region::Score score = ld_region::read_score(input, path.string());
    return check(score.count_ == 0, "header-only count is " + std::to_string(score.count_)) &&
           check(score.snp_names_.empty() && score.chromosomes_.empty() && score.positions_.empty() &&
                     score.mu_.empty() && score.mean_rsq_.empty() && score.snp_num_.empty() &&
                     score.max_rsq_.empty() && score.ldscore_.empty(),
                 "header-only vectors are not empty");
}

#ifndef _WIN32
bool test_truncated_fields(const std::filesystem::path& directory) {
    const std::vector<std::string> truncated = {
        "rs1 ",
        "rs1 1",
        "rs1 1 2000",
        "rs1 1 2000 0.1",
        "rs1 1 2000 0.1 0.2",
        "rs1 1 2000 0.1 0.2 3",
        "rs1 1 2000 0.1 0.2 3 0.4",
    };
    bool ok = true;
    for (std::size_t index = 0; index < truncated.size(); index++) {
        const auto path = directory / ("truncated_" + std::to_string(index) + ".ld");
        const std::string contents =
            "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
            "rs0 1 1000 0.25 0.1 2 0.2 1.5\n" +
            truncated[index];
        if (!write_file(path, contents)) {
            ok = false;
            continue;
        }
        const std::string expected =
            "Error: in the file [" + path.string() + "].\n"
                                                     "An error occurs, please check the options or data\n";
        const std::string label = "truncated field " + std::to_string(index);
        const bool passed = expect_fatal(
            directory,
            [&] {
                std::ifstream input(path);
                ld_region::read_score(input, path.string());
            },
            expected, label);
        ok = passed && ok;
    }
    return ok;
}
#endif

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create temporary directory")) return 1;
    bool ok = test_read_score(directory.path_);
    ok = test_file_order(directory.path_) && ok;
    ok = test_eof_break(directory.path_) && ok;
    ok = test_header_only(directory.path_) && ok;
#ifndef _WIN32
    ok = test_truncated_fields(directory.path_) && ok;
#endif
    if (!ok) return 1;
    std::cout << "LD region score reader tests passed" << std::endl;
    return 0;
}
