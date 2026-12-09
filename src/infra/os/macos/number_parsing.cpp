/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Locale-independent number parsing.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/number_parsing.h"

#include "infra/Logger.h"

// Declares strtod_l once stdlib.h has been included as well.
#include <xlocale.h>

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <locale.h>
#include <string>

namespace {

// The "C" locale knows no decimal separator other than the period. The handle
// is created once and is never released.
locale_t c_locale() {
    static const locale_t handle = newlocale(LC_ALL_MASK, "C", nullptr);
    if (handle == nullptr) LOGGER.e(0, "cannot create the C locale that parses numbers.");
    return handle;
}

} // namespace

namespace infra {

bool parse_double(const char* first, const char* last, double& value) {
    if (first == last) return false;
    const unsigned char head = static_cast<unsigned char>(*first);
    // std::from_chars accepts neither a leading plus sign nor whitespace.
    if (head == '+' || std::isspace(head) != 0) return false;
    // chars_format::general has no hexadecimal form: of "0x1" only the 0 is a
    // number, which leaves the rest of the range unconsumed.
    const std::size_t offset = head == '-' ? 1 : 0;
    if (static_cast<std::size_t>(last - first) >= offset + 2 && first[offset] == '0' &&
        (first[offset + 1] == 'x' || first[offset + 1] == 'X')) {
        return false;
    }
    // strtod reads up to the terminator, so it gets exactly the range.
    const std::string text(first, last);
    char* stop = nullptr;
    errno = 0;
    const double parsed = strtod_l(text.c_str(), &stop, c_locale());
    if (stop != text.c_str() + text.size()) return false;
    // std::from_chars reports an overflow and an underflow to zero as out of
    // range and leaves the value unchanged.
    if (errno == ERANGE && (std::isinf(parsed) != 0 || parsed == 0.0)) return false;
    value = parsed;
    return true;
}

} // namespace infra
