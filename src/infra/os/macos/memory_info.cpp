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

#include <cstdint>
#include <limits>
#include <mach/mach.h>
#include <sys/resource.h>

namespace {

int query_task_vm_kb(bool virtual_size) {
    task_vm_info_data_t vm_info{};
    mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_VM_INFO, reinterpret_cast<task_info_t>(&vm_info), &count) != KERN_SUCCESS) {
        return -1;
    }
    const std::uint64_t bytes = virtual_size ? vm_info.virtual_size : vm_info.resident_size;
    const std::uint64_t kib = bytes / 1024;
    if (kib > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) return -1;
    return static_cast<int>(kib);
}

} // namespace

// macOS has no /proc/self/status: task_info(TASK_VM_INFO) provides current
// virtual and resident sizes in bytes, and getrusage carries the peak resident
// size in bytes. macOS does not track peak virtual size, so get_vm_peak_kb()
// reports unavailable.
int get_v_mem_kb() {
    return query_task_vm_kb(true);
}

int get_mem_kb() {
    return query_task_vm_kb(false);
}

int get_vm_peak_kb() {
    return -1;
}

int get_mem_peak_kb() {
    struct rusage usage = {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return -1;
    const long peak_kb = usage.ru_maxrss / 1024;
    if (peak_kb > std::numeric_limits<int>::max()) return -1;
    return static_cast<int>(peak_kb);
}
