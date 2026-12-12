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

namespace infra {

int aligned_alloc(void** block, std::size_t alignment, std::size_t size) {
    return posix_memalign(block, alignment, size);
}

void aligned_free(void* block) {
    free(block);
}

std::size_t cache_line_size() {
    // Apple Silicon uses 128-byte cache lines; aligning hot buffers and
    // per-thread regions to 128 bytes avoids split cache lines and false
    // sharing across cores.
    return 128;
}

} // namespace infra
