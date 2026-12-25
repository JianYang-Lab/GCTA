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

#include <cstdlib>
#include <fstream>
#include <string>
#include <unistd.h>

std::string get_host_name() {
    std::string computer_name;

    const char* env_value = getenv("HOSTNAME");
    if (env_value != nullptr) {
        computer_name = env_value;
    } else {
        char buffer[512];
        if (gethostname(buffer, sizeof(buffer)) == 0) {
            // POSIX does not require NUL-termination when the name is truncated.
            buffer[sizeof(buffer) - 1] = '\0';
            computer_name = buffer;
        }
    }
    return computer_name;
}

std::string get_os_name() {
    return "Linux";
}

std::string get_cpu_name() {
    std::ifstream cpuinfo("/proc/cpuinfo");
    std::string line;
    while (std::getline(cpuinfo, line)) {
        if (line.rfind("model name", 0) != 0) continue;
        const std::size_t colon = line.find(':');
        if (colon == std::string::npos) continue;
        const std::string value = line.substr(colon + 1);
        const std::size_t first = value.find_first_not_of(" \t");
        const std::size_t last = value.find_last_not_of(" \t");
        if (first != std::string::npos) return value.substr(first, last - first + 1);
    }
    return "unknown";
}
