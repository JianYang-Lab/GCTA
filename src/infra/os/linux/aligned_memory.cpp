/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Aligned memory allocation.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/aligned_memory.h"

#include <cstdlib>
#include <unistd.h>

namespace infra {

int aligned_alloc(void** block, std::size_t alignment, std::size_t size) {
    return posix_memalign(block, alignment, size);
}

void aligned_free(void* block) {
    free(block);
}

std::size_t cache_line_size() {
    // Query the hardware L1 data cache line once so Linux ARM64 servers with
    // 128-byte lines do not fall back to 64.
    static const std::size_t line_size = []() -> std::size_t {
        const long detected = sysconf(_SC_LEVEL1_DCACHE_LINESIZE);
        const bool valid = detected >= 64 && (detected & (detected - 1)) == 0;
        return valid ? static_cast<std::size_t>(detected) : 64;
    }();
    return line_size;
}

} // namespace infra
