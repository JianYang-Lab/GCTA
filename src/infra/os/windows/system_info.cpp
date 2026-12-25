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
#include "infra/architecture.h"

#include <cstdlib>
#include <cstring>
#include <intrin.h>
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
#if GCTA_CPU_x86
    // CPUID brand string needs no registry library; all modern x86 CPUs have it.
    int max_leaf[4] = {};
    __cpuid(max_leaf, 0x80000000);
    if (static_cast<unsigned int>(max_leaf[0]) < 0x80000004u) return "unknown";
    char brand[49] = {};
    for (int leaf = 0x80000002; leaf <= 0x80000004; ++leaf) {
        int regs[4] = {};
        __cpuid(regs, leaf);
        std::memcpy(brand + (leaf - 0x80000002) * 16, regs, sizeof(regs));
    }
    const std::string name(brand);
    const std::size_t first = name.find_first_not_of(" \t");
    const std::size_t last = name.find_last_not_of(" \t");
    return first == std::string::npos ? "unknown" : name.substr(first, last - first + 1);
#else
    return "unknown";
#endif
}
