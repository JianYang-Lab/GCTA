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

#pragma once

#include <cstddef>

namespace infra {

// Allocates size bytes with the given alignment, a power of two that is a
// multiple of sizeof(void*), and stores the address in block: 0 on success,
// otherwise the errno code of the failure. Implemented per operating system
// in src/infra/os/<os>/aligned_memory.cpp.
int aligned_alloc(void** block, std::size_t alignment, std::size_t size);

// Releases a block from aligned_alloc; a null pointer is ignored.
void aligned_free(void* block);

// Preferred allocation alignment for hot buffers (128 bytes on macOS, the
// detected L1 data cache line size with a 64-byte fallback on Linux, and 64 bytes
// on Windows).
std::size_t cache_line_size();

} // namespace infra
