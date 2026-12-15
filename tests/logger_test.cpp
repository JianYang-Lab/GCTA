#include "infra/Logger.h"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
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

bool read_file(const std::filesystem::path& path, std::string& contents) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return false;
    std::ostringstream output_stream;
    output_stream << input.rdbuf();
    contents = output_stream.str();
    return input.good() || input.eof();
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_logger_test_" + std::to_string(stamp) + "_" + std::to_string(attempt));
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

std::ios& width_six(std::ios& stream) {
    stream.width(6);
    return stream;
}

} // namespace

int main() {
    Logger* logger = Logger::GetLogger();
    if (logger == nullptr || logger != Logger::GetLogger()) return fail("logger singleton identity failed");

    TempDirectory temporary;
    if (!temporary.valid()) return fail("temporary directory creation failed");
    const auto log_path = temporary.path_ / "messages.log";
    const auto ignored_path = temporary.path_ / "ignored.log";
    const auto reopened_path = temporary.path_ / "reopened.log";

    // NDEBUG compiles Logger::d() out (src/infra/Logger.cpp), so the build
    // decides whether debug lines exist. Probe the level before the log file
    // opens, then hold both builds to the expectation the probe reported.
    const bool debug_compiled = capture_stdout([]() { LOGGER.d(0, "debug probe"); }).find("debug probe") !=
                                std::string::npos;

    LOGGER.open(log_path.string());
    std::string expected;

    std::string terminal = capture_stdout([]() {
        LOGGER.i(0, "plain info");
        LOGGER.i(2, "indented info", "Section");
        LOGGER.w(1, "default warning");
        LOGGER.w(0, "named warning", "Caution");
        LOGGER.d(1, "debug info");
        LOGGER.d(0, "named debug", "Trace");
        LOGGER.Log(1, Logger::Type::Error, "Error: ", "nonfatal error");
    });
    expected += "plain info\n";
    expected += "    Section indented info\n";
    expected += "  Warning: default warning\n";
    expected += "Caution named warning\n";
    if (debug_compiled) {
        expected += "  Debug: debug info\n";
        expected += "Trace named debug\n";
        if (terminal.find("  Debug: debug info") == std::string::npos ||
            terminal.find("Trace named debug") == std::string::npos) {
            return fail("debug messages missing from terminal output");
        }
    } else if (terminal.find("debug info") != std::string::npos ||
               terminal.find("named debug") != std::string::npos) {
        return fail("debug messages escaped the compiled-out debug level");
    }
    expected += "  Error: nonfatal error\n";
    if (terminal.find("plain info") == std::string::npos ||
        terminal.find("    Section indented info") == std::string::npos ||
        terminal.find("  Warning: default warning") == std::string::npos ||
        terminal.find("Caution named warning") == std::string::npos ||
        terminal.find("  Error: nonfatal error") == std::string::npos) {
        return fail("message levels or titles missing from terminal output");
    }

    terminal = capture_stdout([]() {
        LOGGER.l(2, "file only", "Local");
    });
    expected += "    Local file only\n";
    if (!terminal.empty()) return fail("log-only message reached the terminal");

    terminal = capture_stdout([]() {
        LOGGER.p(2, "50%", "Work");
    });
    if (terminal.find("    Work 50%") == std::string::npos) return fail("progress output or indentation failed");

    terminal = capture_stdout([]() {
        LOGGER << "stream after progress" << std::endl;
    });
    expected += "stream after progress\n";
    if (terminal.find("stream after progress") == std::string::npos) {
        return fail("progress did not restore ordinary stream output");
    }

    terminal = capture_stdout([]() {
        LOGGER << "stream " << 42 << " " << 3.5 << std::endl;
        LOGGER << std::fixed << std::setprecision(2) << 1.25 << std::endl;
    });
    expected += "stream 42 3.5\n";
    expected += "1.25\n";
    if (terminal.find("stream 42 3.5") == std::string::npos || terminal.find("1.25") == std::string::npos) {
        return fail("stream values were not written to the terminal");
    }

    if (LOGGER.precision(4) != 4 || LOGGER.precision() != 4) return fail("precision setter/getter failed");
    terminal = capture_stdout([]() {
        LOGGER << 3.14159265 << std::endl;
    });
    expected += "3.1416\n";
    if (terminal.find("3.1416") == std::string::npos) return fail("precision was not applied to the terminal");

    if (!LOGGER.setprecision(3).empty() || LOGGER.precision() != 3) return fail("string precision helper failed");
    terminal = capture_stdout([]() {
        LOGGER << 2.0 << std::endl;
        LOGGER << width_six << 17 << std::endl;
        LOGGER << std::setfill('0') << std::setw(5) << 9 << std::setfill(' ') << std::endl;
        LOGGER << Logger::Type::Prompt << "typed stream" << Logger::Type::Info << std::endl;
        LOGGER << std::defaultfloat;
    });
    expected += "2.000\n";
    expected += "    17\n";
    expected += "00009\n";
    expected += "typed stream\n";
    if (terminal.find("2.000") == std::string::npos || terminal.find("    17") == std::string::npos ||
        terminal.find("00009") == std::string::npos || terminal.find("typed stream") == std::string::npos) {
        return fail("stream manipulators were not mirrored to the terminal");
    }

    LOGGER.ts("known marker");
    const float first_elapsed = LOGGER.tp("known marker");
    LOGGER.ts("known marker");
    const float second_elapsed = LOGGER.tp("known marker");
    float missing_elapsed = -1.0F;
    terminal = capture_stdout([&]() {
        missing_elapsed = LOGGER.tp("missing marker");
    });
    expected += "    Warning: can't find key of time start\n";
    if (!std::isfinite(first_elapsed) || first_elapsed < 0.0F ||
        !std::isfinite(second_elapsed) || second_elapsed < 0.0F) {
        return fail("known timestamp returned an invalid duration");
    }
    if (missing_elapsed != 0.0F || terminal.find("    Warning: can't find key of time start") == std::string::npos) {
        return fail("missing timestamp did not warn and return zero");
    }

    terminal = capture_stdout([]() {
        LOGGER << "flush without newline";
        LOGGER.flush();
    });
    expected += "flush without newline";
    if (terminal.find("flush without newline") == std::string::npos) return fail("unterminated stream output missing");
    std::string contents;
    if (!read_file(log_path, contents) || contents != expected) {
        return fail("flush did not make the exact log contents visible");
    }
    terminal = capture_stdout([]() {
        LOGGER << std::endl;
    });
    expected += "\n";

    terminal = capture_stdout([&]() {
        LOGGER.open(ignored_path.string());
    });
    if (terminal != "Logger has been set, not support to set another time\n" ||
        std::filesystem::exists(ignored_path)) {
        return fail("a second open replaced or created a log file");
    }

    LOGGER.close();
    if (!read_file(log_path, contents) || contents != expected) {
        return fail("close did not preserve the exact log contents");
    }

    LOGGER.open(reopened_path.string());
    terminal = capture_stdout([]() {
        LOGGER.l(0, "reopened file");
        LOGGER << "close without newline";
    });
    if (terminal != "close without newline") return fail("reopened logger stream output failed");
    LOGGER.close();
    if (!read_file(reopened_path, contents) || contents != "reopened file\nclose without newline") {
        return fail("reopen or close flush behavior failed");
    }
    return 0;
}
