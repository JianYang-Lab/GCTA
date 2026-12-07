/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Process memory information helpers.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/memory_info.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#if defined(__APPLE__)
#include <sys/resource.h>
#endif

int parse_line(char* line) {
    if (line == nullptr) return -1;
    const char* cursor = line;
    while (*cursor != '\0' && (*cursor < '0' || *cursor > '9')) cursor++;
    if (*cursor == '\0') return -1;

    char* end = nullptr;
    const long value = std::strtol(cursor, &end, 10);
    if (end == cursor || value > std::numeric_limits<int>::max()) return -1;
    return static_cast<int>(value);
}

namespace {

int read_memory_counter(const char* label) {
    FILE* file = fopen("/proc/self/status", "r");
    if (file == nullptr) return -1;

    int result = -1;
    char line[128];
    const size_t label_length = strlen(label);
    while (fgets(line, 128, file) != nullptr) {
        if (strncmp(line, label, label_length) == 0) {
            result = parse_line(line);
            break;
        }
    }
    fclose(file);
    return result;
}

} // namespace

// limit to 2TB
int get_v_mem_kb() { // Note: this value is in KB!
    return read_memory_counter("VmSize:");
}

int get_mem_kb() {
    return read_memory_counter("VmRSS:");
}

int get_mem_peak_kb() {
#if defined(__APPLE__)
    // macOS has no /proc/self/status: getrusage carries the peak resident size
    // in bytes, where Linux's VmHWM is in KiB.
    struct rusage usage = {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return -1;
    const long peak_kb = usage.ru_maxrss / 1024;
    if (peak_kb > std::numeric_limits<int>::max()) return -1;
    return static_cast<int>(peak_kb);
#else
    return read_memory_counter("VmHWM:");
#endif
}

int get_vm_peak_kb() {
    return read_memory_counter("VmPeak:");
}
