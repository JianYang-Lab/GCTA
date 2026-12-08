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

#include <limits>
#include <sys/resource.h>

// macOS has no /proc/self/status: getrusage carries the peak resident size
// in bytes, where Linux's VmHWM is in KiB. The other counters have no source
// and read as unavailable.
int get_v_mem_kb() {
    return -1;
}

int get_mem_kb() {
    return -1;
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
