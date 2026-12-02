/*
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

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <stdio.h>
#include <string>

#ifdef _WIN32
#include <io.h>

#include <stdio.h>

#define ISATTY(x) _isatty(_fileno(x))
#else
#include <unistd.h>

#define ISATTY(x) isatty(fileno(x))
#endif

std::mutex Logger::log_mutex;
std::string Logger::empty = {};
std::map<std::string, std::chrono::time_point<std::chrono::steady_clock>> Logger::time_map;
#ifdef _WIN32
std::map<Logger::Type, std::string> Logger::style_map = {{Logger::Type::INFO, ""}, {Logger::Type::PROMPT, ""}, {Logger::Type::PROGRESS, "\r"}, {Logger::Type::WARN, ""}, {Logger::Type::ERROR, ""}, {Logger::Type::DEBUG, ""}};
#else
std::map<Logger::Type, std::string> Logger::style_map = {{Logger::Type::INFO, "\033[0m"}, {Logger::Type::PROMPT, "\033[0;32m"}, {Logger::Type::PROGRESS, "\r"}, {Logger::Type::WARN, "\033[0;33m"}, {Logger::Type::ERROR, "\033[0;31m"}, {Logger::Type::DEBUG, "\033[0;34m"}};
#endif
Logger* Logger::m_pThis = nullptr;
Logger::Type Logger::m_stat = Logger::Type::INFO;
std::ofstream Logger::m_logFile;
std::string Logger::m_FileName = "";

Logger::Logger() {
    if (!ISATTY(stdout)) {
        Logger::style_map = {{Logger::Type::INFO, ""}, {Logger::Type::PROMPT, ""}, {Logger::Type::PROGRESS, "\n"}, {Logger::Type::WARN, ""}, {Logger::Type::ERROR, ""}, {Logger::Type::DEBUG, ""}};
    }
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
    if (!m_logFile.is_open()) {
        return false;
    }
    if (m_FileName.empty()) {
        return false;
    }
    return true;
}

void Logger::open(std::string ofile) {
    if (check()) {
        std::cout << "Logger has been set, not support to set another time" << std::endl;
    } else {
        m_logFile.open(ofile, std::ios::out);
        m_FileName = ofile;
        if (!check()) {
            m_pThis->e(0, "can't write to log file [" + ofile + "].\nPlease check file/folder permission or disk quota.");
        }
    }
}

void Logger::close() {
    m_logFile.close();
}

void Logger::flush() {
    m_logFile.flush();
}

void Logger::Log(int level, Type type, const std::string& prompt, const std::string& message) {
    std::string spaces(level * 2, ' ');
    std::lock_guard<std::mutex> lock(log_mutex);
    (*m_pThis) << spaces << type << prompt << Type::INFO << message << std::endl;
}

void Logger::e(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "Error: " : (title + " ");
    m_pThis->Log(level, Type::ERROR, head, message);
    m_pThis->Log(level, Type::INFO, "", "An error occurs, please check the options or data");
    exit(EXIT_FAILURE);
}

int Logger::precision(int digits) {
    std::cout.precision(digits);
    m_logFile.precision(digits);
    return std::cout.precision();
}

std::string Logger::setprecision(int digits) {
    std::cout.precision(digits);
    m_logFile.precision(digits);
    return ("");
}

int Logger::precision() {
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
    std::lock_guard<std::mutex> lock(log_mutex);
    (*m_pThis) << spaces << head << message << Type::PROGRESS << std::flush;
    m_stat = Type::INFO;
}

void Logger::m(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    m_stat = Type::PROGRESS;
    std::lock_guard<std::mutex> lock(log_mutex);
    (*m_pThis) << spaces << Type::PROMPT << head << Type::INFO << message << std::endl;
    m_stat = Type::INFO;
}

void Logger::l(int level, const std::string& message, const std::string& title) {
    std::string head = title.empty() ? "" : (title + " ");
    std::string spaces(level * 2, ' ');
    m_logFile << spaces << head << message << std::endl;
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
    m_stat = type;
    std::cout << style_map[type];
    return *m_pThis;
}

Logger& Logger::operator<<(std::ostream& (*op)(std::ostream&)) {
    (*op)(std::cout);
    if (m_stat != Type::PROGRESS) {
        (*op)(m_logFile);
    }
    return *m_pThis;
}

Logger& Logger::operator<<(std::ios& (*pf)(std::ios&)) {
    std::cout << pf;
    m_logFile << pf;
    return *m_pThis;
}

Logger& Logger::operator<<(std::ios_base& (*pf)(std::ios_base&)) {
    std::cout << pf;
    m_logFile << pf;
    return *m_pThis;
}
