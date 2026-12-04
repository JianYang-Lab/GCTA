/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Global Singleton logger system with robust functions and thread safe.

      * open a logger file first, otherwise no output into log
      * e(int level, string message):  prompt error, and exit the program, level is the number of indent spaces
      * i:  prompt information
      * w:  prompt warning message
      * d:  debug message, only seen in the debug mode
      * m:  message that only show on the terminal that not log into logger file
      * l:  log into logger file only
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

#pragma once
#if !defined(_DEBUG) && defined(_WIN32)
#define NDEBUG
#endif
#include <mutex>

#include <chrono>
#include <ios>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

#define LOGGER (*Logger::GetLogger())
#define LOGGER_P Logger::GetLogger()

class Logger {
  public:
    enum class Type : unsigned { Info,
                                 Prompt,
                                 Progress,
                                 Warn,
                                 Error,
                                 Debug };

    void Log(int level, Type type, const std::string& prompt, const std::string& message);
    void e(int level, const std::string& message, const std::string& title = empty_);
    void i(int level, const std::string& message, const std::string& title = empty_);
    void d(int level, const std::string& message, const std::string& title = empty_);
    void w(int level, const std::string& message, const std::string& title = empty_);
    void p(int level, const std::string& message, const std::string& title = empty_);
    void m(int level, const std::string& message, const std::string& title = empty_);
    void l(int level, const std::string& message, const std::string& title = empty_);
    void ts(std::string marker);
    float tp(std::string marker);
    Logger& operator<<(Type type);
    Logger& operator<<(std::ostream& (*manip)(std::ostream&));
    Logger& operator<<(std::ios& (*pf)(std::ios&));
    Logger& operator<<(std::ios_base& (*pf)(std::ios_base&));

    template <typename T>
    Logger& operator<<(const T& value) {
        std::lock_guard<std::recursive_mutex> lock(log_mutex_);
        sync_stream_state();
        stream_ << value;
        std::cout.flags(stream_.flags());
        std::cout.precision(stream_.precision());
        std::cout.fill(stream_.fill());
        std::cout.width(stream_.width());
        write_locked();
        return *instance_;
    };

    int precision(int digits);
    int precision();
    std::string setprecision(int digits);

    void open(std::string ofile);
    void close();
    void flush();
    static Logger* GetLogger();

  private:
    struct Impl;

    static std::map<Logger::Type, std::string> style_map_;
    static std::map<std::string, std::chrono::time_point<std::chrono::steady_clock>> time_map_;
    static std::string empty_;

    static std::recursive_mutex log_mutex_;

    Logger();
    ~Logger();
    Logger(const Logger&) = default;
    Logger& operator=(const Logger&) = default;
    bool check();
    void sync_stream_state();
    void write_locked();
    void write_console_locked(const std::string& text);
    void write_file_locked(const std::string& text);
    static Type stat_;
    static std::string file_name_;
    static Logger* instance_;
    static std::ostringstream stream_;
    Impl* impl_;
};
