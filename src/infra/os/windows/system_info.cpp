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
#include <string>

std::string get_host_name() {
    char* env_value = nullptr;
    std::string computer_name;

    env_value = getenv("COMPUTERNAME");
    if (env_value != nullptr) {
        computer_name = env_value;
    }
    return computer_name;
}

std::string get_os_name() {
    return "Windows";
}

std::string get_cpu_name() {
    // Windows sets PROCESSOR_IDENTIFIER on both x86 and ARM, avoiding CPUID and registry access.
    const char* env_value = getenv("PROCESSOR_IDENTIFIER");
    if (env_value == nullptr) return "unknown";
    const std::string name(env_value);
    const std::size_t first = name.find_first_not_of(" \t\r\n");
    const std::size_t last = name.find_last_not_of(" \t\r\n");
    return first == std::string::npos ? "unknown" : name.substr(first, last - first + 1);
}
