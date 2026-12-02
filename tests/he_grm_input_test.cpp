#include "analysis/he/HERegression.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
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

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

long processId() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto stamp = std::chrono::high_resolution_clock::now()
                               .time_since_epoch()
                               .count();
        path = std::filesystem::temp_directory_path() / ("gcta_he_grm_input_test_" + std::to_string(stamp) + "_" + std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path);
    }

    std::filesystem::path path;
};

bool writeFloats(const std::filesystem::path& path, const std::vector<float>& values) {
    std::ofstream output(path, std::ios::binary);
    if (!output) return false;
    for (const float value : values) {
        output.write(reinterpret_cast<const char*>(&value), sizeof(float));
    }
    output.close();
    return static_cast<bool>(output);
}

bool testOpenGrmInputs(const std::filesystem::path& directory) {
    const std::vector<std::string> prefixes{
        (directory / "first").string(),
        (directory / "second").string(),
        (directory / "third").string(),
    };
    const std::map<std::string, std::vector<float>> files{
        {prefixes[0], {1.5f, -2.5f, 7.25f}},
        {prefixes[1], {-1.0f, 0.5f, 3.5f}},
        {prefixes[2], {0.25f, -0.75f, 1.0f}},
    };
    for (const auto& [prefix, values] : files) {
        if (!check(writeFloats(prefix + ".grm.bin", values),
                   "could not write " + prefix + ".grm.bin")) return false;
    }

    const std::vector<std::vector<std::string>> ids{
        {"F1:I1", "F2:I2"},
        {"F3:I3", "F4:I4"},
        {"F5:I5", "F6:I6"},
    };
    std::vector<std::string> callbackPrefixes;
    std::vector<std::string> receivedIds;
    std::vector<std::string> grmIds{"stale", "ids"};
    const std::function<int(const std::string&, std::vector<std::string>&)> readIds =
        [&](const std::string& prefix, std::vector<std::string>& ids_out) {
            const auto found = std::find(prefixes.begin(), prefixes.end(), prefix);
            if (!check(found != prefixes.end(), "unknown GRM prefix: " + prefix)) return 0;
            const std::size_t index = static_cast<std::size_t>(found - prefixes.begin());
            callbackPrefixes.push_back(prefix);
            if (index == 0) receivedIds = ids_out;
            ids_out = ids[index];
            return 2;
        };

    HERegression::GrmInputs inputs = HERegression::openGrmInputs(prefixes, grmIds, readIds);
    bool ok = check(callbackPrefixes == prefixes,
                    "GRM ID callback order differs from the component order");
    ok = check(receivedIds == std::vector<std::string>{"stale", "ids"},
               "GRM ID callback did not receive the shared ID vector") &&
         ok;
    ok = check(inputs.individuals == 2, "GRM individual count differs from the first component") && ok;
    ok = check(grmIds == ids[2], "GRM IDs do not retain the last component") && ok;
    ok = check(inputs.streams.size() == prefixes.size(), "GRM stream count differs") && ok;

    const std::size_t common = std::min(inputs.streams.size(), prefixes.size());
    for (std::size_t i = 0; i < common; i++) {
        std::ifstream* stream = inputs.streams[i];
        if (!check(stream != nullptr, "GRM stream is null") ||
            !check(stream->is_open(), "GRM stream is not open")) {
            ok = false;
            continue;
        }
        for (const float expected : files.at(prefixes[i])) {
            float actual = 0.0f;
            stream->read(reinterpret_cast<char*>(&actual), sizeof(float));
            ok = check(static_cast<bool>(*stream) && actual == expected,
                       "float read from " + prefixes[i] + ".grm.bin differs") &&
                 ok;
        }
        ok = check(stream->peek() == std::char_traits<char>::eof(),
                   "GRM stream has unread values") &&
             ok;
    }
    for (std::ifstream* stream : inputs.streams) {
        if (stream == nullptr) continue;
        stream->close();
        delete stream;
    }
    return ok;
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path& directory,
                 const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    static int caseIndex = 0;
    const auto path = directory / ("fatal_" + std::to_string(processId()) + "_" + std::to_string(caseIndex++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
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
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               label + " was accepted")) {
        return false;
    }
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

bool testMismatchBeforeOpen(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const std::string first = (directory / "mismatch_first").string();
    const std::string second = (directory / "mismatch_second").string();
    if (!check(writeFloats(first + ".grm.bin", {1.0f}),
               "could not write " + first + ".grm.bin")) return false;
    if (!check(!std::filesystem::exists(second + ".grm.bin"),
               "second GRM binary unexpectedly exists")) return false;

    const std::vector<std::string> prefixes{first, second};
    const std::function<int(const std::string&, std::vector<std::string>&)> readIds =
        [](const std::string& prefix, std::vector<std::string>& ids) {
            ids = {"F1:I1"};
            return prefix.find("mismatch_first") != std::string::npos ? 1 : 2;
        };
    const std::string expected =
        "Error: file [" + second + "] contains a different number of individuals from other GRM files.\n"
                                   "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&] {
                           std::vector<std::string> ids;
                           HERegression::openGrmInputs(prefixes, ids, readIds); }, expected, "GRM size mismatch before second open");
#endif
}

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create temporary directory")) {
        return 1;
    }
    bool ok = testOpenGrmInputs(directory.path);
    ok = testMismatchBeforeOpen(directory.path) && ok;
    if (!ok) return 1;
    std::cout << "HE GRM input tests passed" << std::endl;
    return 0;
}
