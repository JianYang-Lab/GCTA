/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Global Singleton logger system with robust functions and thread safe.

      * open a logger file first, otherwise no output into log
      * e(int level, string message):  prompt error, and exit the program, level is the number of indent spaces
      * i:  prompt information
      * w:  prompt warning message
      * d:  debug message, only seen in the debug mode
      * m:  message that only show on the terminal that not log into logger file
      * l:  log into logger file only;
      * p:  progress, that always show in one line in the terminal but no output into logger file.
      * << :  use like std::cout

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/Logger.h"

#include <spdlog/logger.h>
#include <spdlog/pattern_formatter.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <string>

#ifdef _WIN32
#include <io.h>

#define ISATTY(x) _isatty(_fileno(x))
#else
#include <unistd.h>

#define ISATTY(x) isatty(fileno(x))
#endif

namespace {

std::unique_ptr<spdlog::pattern_formatter> make_formatter() {
    return std::make_unique<spdlog::pattern_formatter>("%v", spdlog::pattern_time_type::local, "");
}

bool is_flushing_manipulator(std::ostream& (*manip)(std::ostream&)) {
    return manip == static_cast<std::ostream& (*)(std::ostream&)>(std::endl) ||
           manip == static_cast<std::ostream& (*)(std::ostream&)>(std::flush);
}

} // namespace

struct Logger::Impl {
    std::shared_ptr<spdlog::logger> console_;
    std::shared_ptr<spdlog::logger> file_;
};

std::recursive_mutex Logger::log_mutex_;
std::string Logger::empty_ = {};
std::map<std::string, std::chrono::time_point<std::chrono::steady_clock>> Logger::time_map_;
#ifdef _WIN32
std::map<Logger::Type, std::string> Logger::style_map_ = {{Logger::Type::Info, ""}, {Logger::Type::Prompt, ""}, {Logger::Type::Progress, "\r"}, {Logger::Type::Warn, ""}, {Logger::Type::Error, ""}, {Logger::Type::Debug, ""}};
#else
std::map<Logger::Type, std::string> Logger::style_map_ = {{Logger::Type::Info, "\033[0m"}, {Logger::Type::Prompt, "\033[0;32m"}, {Logger::Type::Progress, "\r"}, {Logger::Type::Warn, "\033[0;33m"}, {Logger::Type::Error, "\033[0;31m"}, {Logger::Type::Debug, "\033[0;34m"}};
#endif
Logger* Logger::instance_ = nullptr;
Logger::Type Logger::stat_ = Logger::Type::Info;
std::ostringstream Logger::stream_;
std::string Logger::file_name_ = "";

Logger::Logger()
    : impl_(new Impl()) {
    if (!ISATTY(stdout)) {
        Logger::style_map_ = {{Logger::Type::Info, ""}, {Logger::Type::Prompt, ""}, {Logger::Type::Progress, "\n"}, {Logger::Type::Warn, ""}, {Logger::Type::Error, ""}, {Logger::Type::Debug, ""}};
    }
    auto console_sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(std::cout);
    console_sink->set_formatter(make_formatter());
    impl_->console_ = std::make_shared<spdlog::logger>("gcta_console", console_sink);
    impl_->console_->set_level(spdlog::level::trace);
}

Logger::~Logger() {
    delete impl_;
}

Logger* Logger::GetLogger() {
    static std::once_flag init_flag;
    std::call_once(init_flag, []() { instance_ = new Logger(); });
    return instance_;
}

bool Logger::check() {
    if (instance_ == nullptr) {
        return false;
    }
    if (!impl_->file_) {
        return false;
    }
    if (file_name_.empty()) {
        return false;
    }
    return true;
}

void Logger::sync_stream_state() {
    stream_.flags(std::cout.flags());
    stream_.precision(std::cout.precision());
    stream_.fill(std::cout.fill());
    stream_.width(std::cout.width());
}

void Logger::write_console_locked(const std::string& text) {
    impl_->console_->log(spdlog::level::trace, spdlog::string_view_t(text.data(), text.size()));
}

void Logger::write_file_locked(const std::string& text) {
    if (impl_->file_) {
        impl_->file_->log(spdlog::level::trace, spdlog::string_view_t(text.data(), text.size()));
    }
}

void Logger::write_locked() {
    const std::string text = stream_.str();
    stream_.str("");
    write_console_locked(text);
    if (stat_ != Type::Progress) {
        write_file_locked(text);
    }
}

void Logger::open(std::string ofile) {
    if (check()) {
        std::cout << "Logger has been set, not support to set another time" << std::endl;
    } else {
        file_name_ = ofile;
        const std::filesystem::path parent = std::filesystem::path(ofile).parent_path();
        std::error_code error;
        if (!parent.empty() && !std::filesystem::is_directory(parent, error)) {
            instance_->e(0, "can't write to log file [" + ofile + "].\nPlease check file/folder permission or disk quota.");
        }
        try {
            auto file_sink = std::make_shared<spdlog::sinks::basic_file_sink_mt>(ofile, true);
            file_sink->set_formatter(make_formatter());
            auto file_logger = std::make_shared<spdlog::logger>("gcta_file", file_sink);
            file_logger->set_level(spdlog::level::trace);
            std::lock_guard<std::recursive_mutex> lock(log_mutex_);
            impl_->file_ = file_logger;
        } catch (const spdlog::spdlog_ex&) {
            instance_->e(0, "can't write to log file [" + ofile + "].\nPlease check file/folder permission or disk quota.");
        }
    }
}

void Logger::close() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    if (impl_->file_) {
        impl_->file_->flush();
        impl_->file_.reset();
    }
}

void Logger::flush() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    if (impl_->file_) {
        impl_->file_->flush();
    }
}

void Logger::Log(int level, Type type, const std::string& prompt, const std::string& message) {
    std::string spaces(level * 2, ' ');
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    (*instance_) << spaces << type << prompt << Type::Info << message << std::endl;
}

void Logger::e(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "Error: " : (title + " ");
    instance_->Log(level, Type::Error, head, message);
    instance_->Log(level, Type::Info, "", "An error occurs, please check the options or data");
    exit(EXIT_FAILURE);
}

int Logger::precision(int digits) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    std::cout.precision(digits);
    stream_.precision(digits);
    return std::cout.precision();
}

std::string Logger::setprecision(int digits) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    std::cout.precision(digits);
    stream_.precision(digits);
    return ("");
}

int Logger::precision() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    return std::cout.precision();
}

void Logger::i(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    instance_->Log(level, Type::Prompt, head, message);
}

void Logger::w(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "Warning: " : (title + " ");
    instance_->Log(level, Type::Warn, head, message);
}

void Logger::d(int level, const std::string& message, const std::string& title) {
    #ifndef NDEBUG
    std::string head = title.empty() ? "Debug: " : (title + " ");
    instance_->Log(level, Type::Debug, head, message);
    #endif
}

void Logger::p(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    stat_ = Type::Progress;
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    (*instance_) << spaces << head << message << Type::Progress << std::flush;
    stat_ = Type::Info;
}

void Logger::m(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    stat_ = Type::Progress;
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    (*instance_) << spaces << Type::Prompt << head << Type::Info << message << std::endl;
    stat_ = Type::Info;
}

void Logger::l(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    write_file_locked(spaces + head + message + "\n");
    if (impl_->file_) {
        impl_->file_->flush();
    }
}

void Logger::ts(std::string key) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    time_map_[key] = std::chrono::steady_clock::now();
}

float Logger::tp(std::string key) {
    const auto end = std::chrono::steady_clock::now();
    float secs = 0.0;
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    const auto iter = time_map_.find(key);
    if (iter != time_map_.end()) {
        const auto duration = end - iter->second;
        secs = std::chrono::duration_cast<std::chrono::duration<float>>(duration).count();
    } else {
        instance_->w(2, "can't find key of time start");
    }
    return secs;
}

Logger& Logger::operator<<(Type type) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    stat_ = type;
    write_console_locked(style_map_[type]);
    return *instance_;
}

Logger& Logger::operator<<(std::ostream& (*op)(std::ostream&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    sync_stream_state();
    (*op)(stream_);
    const bool flush = is_flushing_manipulator(op);
    write_locked();
    if (flush) {
        impl_->console_->flush();
        if (stat_ != Type::Progress) {
            if (impl_->file_) {
                impl_->file_->flush();
            }
        }
    }
    return *instance_;
}

Logger& Logger::operator<<(std::ios& (*pf)(std::ios&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    sync_stream_state();
    pf(std::cout);
    pf(stream_);
    write_locked();
    return *instance_;
}

Logger& Logger::operator<<(std::ios_base& (*pf)(std::ios_base&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex_);
    sync_stream_state();
    pf(std::cout);
    pf(stream_);
    write_locked();
    return *instance_;
}
