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
#include <ctime>
#include <iomanip>
#include <sstream>
#include <string>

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
    #elif defined(__ARM_NEON) || defined(__ARM_NEON__)
    return "neon";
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
