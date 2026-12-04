#include "infra/Logger.h"

#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <system_error>

namespace {

int fail(const std::string& message) {
    std::cerr << message << std::endl;
    return 1;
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

template <std::size_t Size>
void stream_progress_array() {
    char text[Size];
    for (std::size_t index = 0; index + 1 < Size; ++index) {
        text[index] = static_cast<char>('A' + (index % 26));
    }
    text[Size - 1] = '\0';
    LOGGER << text;
}

void stream_arrays() {
    stream_progress_array<58>();
    stream_progress_array<66>();
    stream_progress_array<67>();
    stream_progress_array<70>();
    stream_progress_array<83>();
    stream_progress_array<87>();
    stream_progress_array<90>();
    stream_progress_array<98>();
    stream_progress_array<157>();
    stream_progress_array<175>();
    stream_progress_array<176>();
    stream_progress_array<186>();
    stream_progress_array<1000>();
}

void stream_progress_arrays() {
    LOGGER << Logger::Type::Progress;
    stream_arrays();
    LOGGER << Logger::Type::Info;
}

bool read_file(const std::filesystem::path& path, std::string& contents) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return false;
    std::ostringstream output;
    output << input.rdbuf();
    contents = output.str();
    return input.good() || input.eof();
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp =
            std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_logger_edges_" + std::to_string(stamp) + "_" +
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

} // namespace

int main() {
    Logger* logger = Logger::GetLogger();
    if (logger == nullptr || logger != Logger::GetLogger()) {
        return fail("logger singleton identity failed");
    }

    TempDirectory temporary;
    if (!temporary.valid()) return fail("temporary directory creation failed");
    const auto log_path = temporary.path() / "typed.log";
    LOGGER.open(log_path.string());

    const std::string text = "typed text";
    const char letter = 'Q';
    const long long big = 1234567890123LL;
    const unsigned int small = 42U;
    const bool flag = true;
    const float ratio = 0.5F;

    std::string expected;
    std::string terminal = capture_stdout([&] {
        LOGGER << text << ' ' << letter << ' ' << big << ' ' << small << ' '
               << flag << ' ' << ratio << std::endl;
    });
    expected += "typed text Q 1234567890123 42 1 0.5\n";
    if (terminal != expected) {
        return fail("typed stream output is \"" + terminal + "\", expected \"" +
                    expected + "\"");
    }

    terminal = capture_stdout([&] {
        LOGGER << Logger::Type::Progress << text << ' ' << letter << ' ' << big
               << ' ' << small << ' ' << flag << ' ' << ratio << std::flush;
        LOGGER << Logger::Type::Info;
    });
    if (terminal.find("typed text Q 1234567890123 42 1 0.5") ==
        std::string::npos) {
        return fail("typed stream in progress mode lost its values");
    }

    terminal = capture_stdout([] { stream_progress_arrays(); });
    std::string expected_array;
    for (std::size_t index = 0; index + 1 < 58; ++index) {
        expected_array.push_back(static_cast<char>('A' + (index % 26)));
    }
    if (terminal.find(expected_array) == std::string::npos) {
        return fail("progress-mode character arrays lost their values");
    }

    LOGGER.close();
    std::string contents;
    if (!read_file(log_path, contents) || contents != expected) {
        return fail("progress-mode values leaked into the log file: \"" +
                    contents + "\"");
    }

    terminal = capture_stdout([] {
        LOGGER << Logger::Type::Info;
        stream_arrays();
    });
    if (terminal.find(expected_array) == std::string::npos) {
        return fail("closed-logger character arrays lost their values");
    }
    return 0;
}
