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
            path = base / ("gcta_ld_region_" + std::to_string(stamp) + "_" +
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

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

std::string stripAnsi(std::string text) {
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
bool expectFatal(const std::filesystem::path& directory,
                 const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    static int caseIndex = 0;
    const auto path = directory / ("fatal_" + std::to_string(getpid()) + "_" + std::to_string(caseIndex++) + ".out");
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
    if (stripAnsi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << stripAnsi(contents) << "]" << std::endl;
    return false;
}
#endif

bool testReadScore(const std::filesystem::path& directory) {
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
    if (!writeFile(path, contents)) return false;

    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + path.string())) return false;
    const LDRegion::Score score = LDRegion::readScore(input, path.string());

    static_assert(std::is_same<std::decay<decltype(score.chromosomes[0])>::type, int>::value,
                  "chromosomes must use the legacy int type");
    static_assert(std::is_same<std::decay<decltype(score.positions[0])>::type, int>::value,
                  "positions must use the legacy int type");
    static_assert(std::is_same<std::decay<decltype(score.mu[0])>::type, double>::value,
                  "mu must be double");
    static_assert(std::is_same<std::decay<decltype(score.meanRsq[0])>::type, float>::value,
                  "mean_rsq must be float");
    static_assert(std::is_same<std::decay<decltype(score.snpNum[0])>::type, float>::value,
                  "snp_num must be float");
    static_assert(std::is_same<std::decay<decltype(score.maxRsq[0])>::type, float>::value,
                  "max_rsq must be float");
    static_assert(std::is_same<std::decay<decltype(score.ldscore[0])>::type, float>::value,
                  "ldscore must be float");

    if (!check(score.count == 4, "count is " + std::to_string(score.count) + ", expected 4") ||
        !check(score.snpNames.size() == 4 && score.chromosomes.size() == 4 &&
                   score.positions.size() == 4 && score.mu.size() == 4 &&
                   score.meanRsq.size() == 4 && score.snpNum.size() == 4 &&
                   score.maxRsq.size() == 4 && score.ldscore.size() == 4,
               "a score vector does not match the first-pass count")) return false;

    if (!check(score.snpNames[0] == "rsA" && score.snpNames[1] == "rsB" &&
                   score.snpNames[2] == "rsC" && score.snpNames[3].empty(),
               "SNP names differ")) return false;
    if (!check(score.chromosomes[0] == 1 && score.chromosomes[1] == 2 &&
                   score.chromosomes[2] == 22 && score.chromosomes[3] == 0,
               "chromosomes differ")) return false;
    if (!check(score.positions[0] == 1000 && score.positions[1] == 2147483647 &&
                   score.positions[2] == 3000000 && score.positions[3] == 0,
               "positions differ")) return false;

    // mu is doubled on read: -0.125 becomes -0.25 and 1e-12 becomes 2e-12.
    if (!check(score.mu[0] == -0.25 && score.mu[1] == 2e-12 &&
                   score.mu[2] == 5.0 && score.mu[3] == 0.0,
               "mu values differ")) return false;

    // The parsed values equal their float literals but not the wider double
    // literals, which proves float storage. The eighth column supplies the
    // score even when extra columns follow it.
    if (!check(score.meanRsq[0] == 0.123456789F &&
                   static_cast<double>(score.meanRsq[0]) != 0.123456789 &&
                   score.meanRsq[1] == 0.987654321F &&
                   score.meanRsq[2] == 0.0000001F &&
                   score.meanRsq[3] == 0.0F,
               "mean_rsq values differ")) return false;
    if (!check(score.snpNum[0] == 16777216.0F &&
                   static_cast<double>(score.snpNum[0]) != 16777217.0 &&
                   score.snpNum[1] == 7.0F && score.snpNum[2] == 9.0F &&
                   score.snpNum[3] == 0.0F,
               "snp_num values differ")) return false;
    if (!check(score.maxRsq[0] == 0.99999994F &&
                   static_cast<double>(score.maxRsq[0]) != 0.99999994 &&
                   score.maxRsq[1] == 0.5F && score.maxRsq[2] == 0.25F &&
                   score.maxRsq[3] == 0.0F,
               "max_rsq values differ")) return false;
    if (!check(score.ldscore[0] == 123456.789F &&
                   static_cast<double>(score.ldscore[0]) != 123456.789 &&
                   score.ldscore[1] == 2.5F && score.ldscore[2] == 0.0000001F &&
                   score.ldscore[3] == 0.0F,
               "ldscore values differ")) return false;

    return true;
}

bool testFileOrder(const std::filesystem::path& directory) {
    const auto path = directory / "reordered.ld";
    // Descending chromosomes and positions, plus extra columns, must come
    // back exactly in file order.
    const std::string contents =
        "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
        "rs9 2 500 0.5 0.5 1 0.5 1.5 extra\n"
        "rs1 22 100 0.5 0.5 1 0.5 1.5\n"
        "rs5 1 900 0.5 0.5 1 0.5 1.5 extra more\n";
    if (!writeFile(path, contents)) return false;
    std::ifstream input(path);
    const LDRegion::Score score = LDRegion::readScore(input, path.string());
    return check(score.count == 3, "reordered count is " + std::to_string(score.count)) &&
           check(score.snpNames[0] == "rs9" && score.snpNames[1] == "rs1" &&
                     score.snpNames[2] == "rs5",
                 "reordered names differ") &&
           check(score.chromosomes[0] == 2 && score.chromosomes[1] == 22 &&
                     score.chromosomes[2] == 1,
                 "reordered chromosomes differ") &&
           check(score.positions[0] == 500 && score.positions[1] == 100 &&
                     score.positions[2] == 900,
                 "reordered positions differ") &&
           check(score.ldscore[0] == 1.5F && score.ldscore[1] == 1.5F &&
                     score.ldscore[2] == 1.5F,
                 "reordered scores differ");
}

bool testEOFBreak(const std::filesystem::path& directory) {
    const auto path = directory / "eof_break.ld";
    // A trailing name without fields is counted by the first pass, but the
    // second pass breaks on eof before it can become a record.
    const std::string contents =
        "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n"
        "rs0 1 1000 0.25 0.1 2 0.2 1.5\n"
        "rs1";
    if (!writeFile(path, contents)) return false;
    std::ifstream input(path);
    const LDRegion::Score score = LDRegion::readScore(input, path.string());
    return check(score.count == 2, "eof-break count is " + std::to_string(score.count)) &&
           check(score.snpNames.size() == 2 && score.snpNames[0] == "rs0" &&
                     score.snpNames[1].empty(),
                 "eof-break names differ") &&
           check(score.mu[0] == 0.5 && score.mu[1] == 0.0, "eof-break mu values differ") &&
           check(score.meanRsq[0] == 0.1F && score.meanRsq[1] == 0.0F,
                 "eof-break mean_rsq values differ");
}

bool testHeaderOnly(const std::filesystem::path& directory) {
    const auto path = directory / "header_only.ld";
    if (!writeFile(path, "SNP chr bp freq mean_rsq snp_num max_rsq ldscore\n")) return false;
    std::ifstream input(path);
    const LDRegion::Score score = LDRegion::readScore(input, path.string());
    return check(score.count == 0, "header-only count is " + std::to_string(score.count)) &&
           check(score.snpNames.empty() && score.chromosomes.empty() && score.positions.empty() &&
                     score.mu.empty() && score.meanRsq.empty() && score.snpNum.empty() &&
                     score.maxRsq.empty() && score.ldscore.empty(),
                 "header-only vectors are not empty");
}

#ifndef _WIN32
bool testTruncatedFields(const std::filesystem::path& directory) {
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
        if (!writeFile(path, contents)) {
            ok = false;
            continue;
        }
        const std::string expected =
            "Error: in the file [" + path.string() + "].\n"
                                                     "An error occurs, please check the options or data\n";
        const std::string label = "truncated field " + std::to_string(index);
        const bool passed = expectFatal(
            directory,
            [&] {
                std::ifstream input(path);
                LDRegion::readScore(input, path.string());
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
    bool ok = testReadScore(directory.path);
    ok = testFileOrder(directory.path) && ok;
    ok = testEOFBreak(directory.path) && ok;
    ok = testHeaderOnly(directory.path) && ok;
#ifndef _WIN32
    ok = testTruncatedFields(directory.path) && ok;
#endif
    if (!ok) return 1;
    std::cout << "LD region score reader tests passed" << std::endl;
    return 0;
}
