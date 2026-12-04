/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Host and build environment information.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/system_info.h"

#include <chrono>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <string>

#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>

#endif

std::string get_host_name() {
    char* env_value = nullptr;
    std::string computer_name;

#if defined(WIN32) || defined(_WIN32) || defined(_WIN64)
    env_value = getenv("COMPUTERNAME");
    if (env_value != nullptr) {
        computer_name = env_value;
    }
#else
    env_value = getenv("HOSTNAME");
    if (env_value != nullptr) {
        computer_name = env_value;
    } else {
        env_value = new char[512];
        if (gethostname(env_value, 512) == 0) {
            computer_name = env_value;
        }
        delete[] env_value;
    }
#endif
    return computer_name;
}

std::string get_os_name() {
    #ifdef _WIN64
    return "Windows";
    #elif __linux__
    return "Linux";
    #elif __APPLE__ || __MACH__
    return "Mac";
    #else
    return "Other";
    #endif
}

std::string get_ss_evar() {
    #ifdef __AVX512F__
    return "avx512";
    #elif __AVX2__
    return "avx2";
    #elif __AVX__
    return "avx";
    #elif __SSE4_1
    return "sse4";
    #elif __SSE2__
    return "sse2";
    #else
    return "unknown";
    #endif
}

std::string get_local_time() {
    auto now = std::chrono::system_clock::now();
    auto now_c = std::chrono::system_clock::to_time_t(now);
    auto tm = std::put_time(std::localtime(&now_c), "%T %Z on %a %b %d %Y");
    std::ostringstream oss;
    oss << tm;
    return oss.str();
}
