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

#include <cerrno>
#include <malloc.h>

namespace infra {

int aligned_alloc(void** block, std::size_t alignment, std::size_t size) {
    *block = _aligned_malloc(size, alignment);
    return *block ? 0 : errno;
}

void aligned_free(void* block) {
    _aligned_free(block);
}

std::size_t cache_line_size() {
    return 64;
}

} // namespace infra
