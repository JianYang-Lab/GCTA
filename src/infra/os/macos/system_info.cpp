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
#include <sys/sysctl.h>
#include <unistd.h>

std::string get_host_name() {
    char* env_value = nullptr;
    std::string computer_name;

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
    return computer_name;
}

std::string get_os_name() {
    return "Mac";
}

std::string get_cpu_name() {
    char buffer[256] = {};
    std::size_t size = sizeof(buffer);
    if (sysctlbyname("machdep.cpu.brand_string", buffer, &size, nullptr, 0) != 0) return "unknown";
    const std::string name(buffer);
    const std::size_t first = name.find_first_not_of(" \t\n\r");
    const std::size_t last = name.find_last_not_of(" \t\n\r");
    return first == std::string::npos ? "unknown" : name.substr(first, last - first + 1);
}
