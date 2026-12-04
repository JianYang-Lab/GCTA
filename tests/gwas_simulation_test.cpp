#include "analysis/simulation/GWASSimulation.h"

#include <chrono>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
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

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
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
            path_ = base / ("gcta_gwas_simulation_" + std::to_string(stamp) + "_" +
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
    return "Reading a list of SNPs (as causal variants) from [" + path.string() + "].\n";
}

std::string success_logs(const std::filesystem::path& path, int count) {
    return reading_log(path) + std::to_string(count) +
           " SNPs (as causal variants) to be included from [" + path.string() + "].\n";
}

bool expect_result(const gwas_simulation::QtlFile& qtl,
                   const std::vector<std::string>& names,
                   const std::vector<int>& positions,
                   const std::vector<double>& effects,
                   const std::vector<int>& have_effects, const std::string& label) {
    bool ok = true;
    ok = check(qtl.names_ == names, label + " names differ") && ok;
    ok = check(qtl.positions_ == positions, label + " positions differ") && ok;
    ok = check(qtl.effects_ == effects, label + " effects differ") && ok;
    ok = check(qtl.have_effects_ == have_effects, label + " haveEffects differ") && ok;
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

bool test_mixed_file(const std::filesystem::path& directory) {
    const std::map<std::string, int> snp_name_map{{"rs1", 2}, {"rs2", 0}, {"rs3", 1}};
    const auto path = directory / "mixed.qtl";
    if (!write_file(path, "rs1 0.2\nrs9 1.5\nrs2\nrs3 -0.3\n")) return false;

    gwas_simulation::QtlFile qtl;
    const std::string logs = capture_stdout([&]() {
        qtl = gwas_simulation::read_qtl_file(path.string(), snp_name_map);
    });
    // The known SNP without an effect is kept (legacy behavior); the unknown
    // line contributes only to haveEffects.
    bool ok = expect_result(qtl, {"rs1", "rs2", "rs3"}, {2, 0, 1}, {0.2, 0.0, -0.3},
                            {1, 1, 0, 1}, "mixed");
    ok = expect_equal(logs, success_logs(path, 3), "mixed logs") && ok;
    return ok;
}

bool test_unknown_only(const std::filesystem::path& directory) {
    const std::map<std::string, int> snp_name_map{{"rs1", 2}};
    const auto path = directory / "unknown.qtl";
    if (!write_file(path, "rs9 1.5\nrs8\n")) return false;

    gwas_simulation::QtlFile qtl;
    const std::string logs = capture_stdout([&]() {
        qtl = gwas_simulation::read_qtl_file(path.string(), snp_name_map);
    });
    bool ok = expect_result(qtl, {}, {}, {}, {1, 0}, "unknown-only");
    ok = expect_equal(logs, success_logs(path, 0), "unknown-only logs") && ok;
    return ok;
}

bool test_missing_trailing_newline(const std::filesystem::path& directory) {
    const std::map<std::string, int> snp_name_map{{"rs1", 2}, {"rs2", 0}};
    const auto path = directory / "no_newline.qtl";
    if (!write_file(path, "rs1 0.2\nrs2 -0.1")) return false;

    gwas_simulation::QtlFile qtl;
    const std::string logs = capture_stdout([&]() {
        qtl = gwas_simulation::read_qtl_file(path.string(), snp_name_map);
    });
    bool ok = expect_result(qtl, {"rs1", "rs2"}, {2, 0}, {0.2, -0.1}, {1, 1},
                            "missing trailing newline");
    ok = expect_equal(logs, success_logs(path, 2), "missing trailing newline logs") && ok;
    return ok;
}

bool test_bare_final_name(const std::filesystem::path& directory) {
    const std::map<std::string, int> snp_name_map{{"rs1", 2}, {"rs2", 0}};
    const auto path = directory / "bare_final.qtl";
    if (!write_file(path, "rs1 0.2\nrs2")) return false;

    gwas_simulation::QtlFile qtl;
    const std::string logs = capture_stdout([&]() {
        qtl = gwas_simulation::read_qtl_file(path.string(), snp_name_map);
    });
    bool ok = expect_result(qtl, {"rs1"}, {2}, {0.2}, {1}, "bare final name");
    ok = expect_equal(logs, success_logs(path, 1), "bare final name logs") && ok;
    return ok;
}

bool test_duplicates(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snp_name_map{{"rs1", 2}};
    const auto path = directory / "duplicate.qtl";
    if (!write_file(path, "rs1 0.2\nrs1 0.3\n")) return false;
    const std::string expected = reading_log(path) +
                                 "Error: there are duplicated SNP IDs.\n"
                                 "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { gwas_simulation::read_qtl_file(path.string(), snp_name_map); }, expected, "duplicate IDs");
#endif
}

bool test_invalid_effect(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snp_name_map{{"rs1", 2}};
    const auto path = directory / "invalid_effect.qtl";
    if (!write_file(path, "rs1 1000000\n")) return false;
    const std::string expected = reading_log(path) +
                                 "Error: invalid effect size specified for the causal variant [ 1000000].\n"
                                 "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { gwas_simulation::read_qtl_file(path.string(), snp_name_map); }, expected, "invalid effect");
#endif
}

bool test_missing_file(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::map<std::string, int> snp_name_map{{"rs1", 2}};
    const auto path = directory / "absent.qtl";
    const std::string expected = "Error: cannot open the file [" + path.string() + "] to read.\n"
                                                                                   "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { gwas_simulation::read_qtl_file(path.string(), snp_name_map); }, expected, "missing file");
#endif
}

} // namespace

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) return check(false, "temporary directory creation failed");

    bool ok = true;
    ok = test_mixed_file(temporary.path_) && ok;
    ok = test_unknown_only(temporary.path_) && ok;
    ok = test_missing_trailing_newline(temporary.path_) && ok;
    ok = test_bare_final_name(temporary.path_) && ok;
    ok = test_duplicates(temporary.path_) && ok;
    ok = test_invalid_effect(temporary.path_) && ok;
    ok = test_missing_file(temporary.path_) && ok;
    return ok ? 0 : 1;
}
