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
    std::shared_ptr<spdlog::logger> console;
    std::shared_ptr<spdlog::logger> file;
};

std::recursive_mutex Logger::log_mutex;
std::string Logger::empty = {};
std::map<std::string, std::chrono::time_point<std::chrono::steady_clock>> Logger::time_map;
#ifdef _WIN32
std::map<Logger::Type, std::string> Logger::style_map = {{Logger::Type::INFO, ""}, {Logger::Type::PROMPT, ""}, {Logger::Type::PROGRESS, "\r"}, {Logger::Type::WARN, ""}, {Logger::Type::ERROR, ""}, {Logger::Type::DEBUG, ""}};
#else
std::map<Logger::Type, std::string> Logger::style_map = {{Logger::Type::INFO, "\033[0m"}, {Logger::Type::PROMPT, "\033[0;32m"}, {Logger::Type::PROGRESS, "\r"}, {Logger::Type::WARN, "\033[0;33m"}, {Logger::Type::ERROR, "\033[0;31m"}, {Logger::Type::DEBUG, "\033[0;34m"}};
#endif
Logger* Logger::m_pThis = nullptr;
Logger::Type Logger::m_stat = Logger::Type::INFO;
std::ostringstream Logger::m_stream;
std::string Logger::m_FileName = "";

Logger::Logger()
    : m_impl(new Impl()) {
    if (!ISATTY(stdout)) {
        Logger::style_map = {{Logger::Type::INFO, ""}, {Logger::Type::PROMPT, ""}, {Logger::Type::PROGRESS, "\n"}, {Logger::Type::WARN, ""}, {Logger::Type::ERROR, ""}, {Logger::Type::DEBUG, ""}};
    }
    auto console_sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(std::cout);
    console_sink->set_formatter(make_formatter());
    m_impl->console = std::make_shared<spdlog::logger>("gcta_console", console_sink);
    m_impl->console->set_level(spdlog::level::trace);
}

Logger::~Logger() {
    delete m_impl;
}

Logger* Logger::GetLogger() {
    if (m_pThis == nullptr) {
        m_pThis = new Logger();
    }
    return m_pThis;
}

bool Logger::check() {
    if (m_pThis == nullptr) {
        return false;
    }
    if (!m_impl->file) {
        return false;
    }
    if (m_FileName.empty()) {
        return false;
    }
    return true;
}

void Logger::sync_stream_state() {
    m_stream.flags(std::cout.flags());
    m_stream.precision(std::cout.precision());
    m_stream.fill(std::cout.fill());
    m_stream.width(std::cout.width());
}

void Logger::write_console_locked(const std::string& text) {
    m_impl->console->log(spdlog::level::trace, spdlog::string_view_t(text.data(), text.size()));
}

void Logger::write_file_locked(const std::string& text) {
    if (m_impl->file) {
        m_impl->file->log(spdlog::level::trace, spdlog::string_view_t(text.data(), text.size()));
    }
}

void Logger::write_locked() {
    const std::string text = m_stream.str();
    m_stream.str("");
    write_console_locked(text);
    if (m_stat != Type::PROGRESS) {
        write_file_locked(text);
    }
}

void Logger::open(std::string ofile) {
    if (check()) {
        std::cout << "Logger has been set, not support to set another time" << std::endl;
    } else {
        m_FileName = ofile;
        const std::filesystem::path parent = std::filesystem::path(ofile).parent_path();
        std::error_code error;
        if (!parent.empty() && !std::filesystem::is_directory(parent, error)) {
            m_pThis->e(0, "can't write to log file [" + ofile + "].\nPlease check file/folder permission or disk quota.");
        }
        try {
            auto file_sink = std::make_shared<spdlog::sinks::basic_file_sink_mt>(ofile, true);
            file_sink->set_formatter(make_formatter());
            auto file_logger = std::make_shared<spdlog::logger>("gcta_file", file_sink);
            file_logger->set_level(spdlog::level::trace);
            std::lock_guard<std::recursive_mutex> lock(log_mutex);
            m_impl->file = file_logger;
        } catch (const spdlog::spdlog_ex&) {
            m_pThis->e(0, "can't write to log file [" + ofile + "].\nPlease check file/folder permission or disk quota.");
        }
    }
}

void Logger::close() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    if (m_impl->file) {
        m_impl->file->flush();
        m_impl->file.reset();
    }
}

void Logger::flush() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    if (m_impl->file) {
        m_impl->file->flush();
    }
}

void Logger::Log(int level, Type type, const std::string& prompt, const std::string& message) {
    std::string spaces(level * 2, ' ');
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    (*m_pThis) << spaces << type << prompt << Type::INFO << message << std::endl;
}

void Logger::e(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "Error: " : (title + " ");
    m_pThis->Log(level, Type::ERROR, head, message);
    m_pThis->Log(level, Type::INFO, "", "An error occurs, please check the options or data");
    exit(EXIT_FAILURE);
}

int Logger::precision(int digits) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    std::cout.precision(digits);
    m_stream.precision(digits);
    return std::cout.precision();
}

std::string Logger::setprecision(int digits) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    std::cout.precision(digits);
    m_stream.precision(digits);
    return ("");
}

int Logger::precision() {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    return std::cout.precision();
}

void Logger::i(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    m_pThis->Log(level, Type::PROMPT, head, message);
}

void Logger::w(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "Warning: " : (title + " ");
    m_pThis->Log(level, Type::WARN, head, message);
}

void Logger::d(int level, const std::string& message, const std::string& title) {
    #ifndef NDEBUG
    std::string head = title.empty() ? "Debug: " : (title + " ");
    m_pThis->Log(level, Type::DEBUG, head, message);
    #endif
}

void Logger::p(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    m_stat = Type::PROGRESS;
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    (*m_pThis) << spaces << head << message << Type::PROGRESS << std::flush;
    m_stat = Type::INFO;
}

void Logger::m(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    m_stat = Type::PROGRESS;
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    (*m_pThis) << spaces << Type::PROMPT << head << Type::INFO << message << std::endl;
    m_stat = Type::INFO;
}

void Logger::l(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    write_file_locked(spaces + head + message + "\n");
    if (m_impl->file) {
        m_impl->file->flush();
    }
}

void Logger::ts(std::string key) {
    time_map[key] = std::chrono::steady_clock::now();
}

float Logger::tp(std::string key) {
    auto end = std::chrono::steady_clock::now();
    float secs = 0.0;
    if (time_map.find(key) != time_map.end()) {
        auto duration = end - time_map[key];
        secs = std::chrono::duration_cast<std::chrono::duration<float>>(duration).count();
    } else {
        m_pThis->w(2, "can't find key of time start");
    }
    return secs;
}

Logger& Logger::operator<<(Type type) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    m_stat = type;
    write_console_locked(style_map[type]);
    return *m_pThis;
}

Logger& Logger::operator<<(std::ostream& (*op)(std::ostream&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    sync_stream_state();
    (*op)(m_stream);
    const bool flush = is_flushing_manipulator(op);
    write_locked();
    if (flush) {
        m_impl->console->flush();
        if (m_stat != Type::PROGRESS) {
            if (m_impl->file) {
                m_impl->file->flush();
            }
        }
    }
    return *m_pThis;
}

Logger& Logger::operator<<(std::ios& (*pf)(std::ios&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    sync_stream_state();
    pf(std::cout);
    pf(m_stream);
    write_locked();
    return *m_pThis;
}

Logger& Logger::operator<<(std::ios_base& (*pf)(std::ios_base&)) {
    std::lock_guard<std::recursive_mutex> lock(log_mutex);
    sync_stream_state();
    pf(std::cout);
    pf(m_stream);
    write_locked();
    return *m_pThis;
}
