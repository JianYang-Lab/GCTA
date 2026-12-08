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

namespace gcta_memory_detail {

// Defined in src/infra/memory_info.cpp; the /proc status counters share it.
int read_memory_counter(const char* label);

} // namespace gcta_memory_detail

int get_mem_peak_kb() {
    return gcta_memory_detail::read_memory_counter("VmHWM:");
}
