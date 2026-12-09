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

#pragma once

namespace infra {

// Parses [first, last) as a double the way std::from_chars does with
// chars_format::general: decimal or scientific notation and no hexadecimal
// form, no leading whitespace and no leading plus sign, correctly rounded and
// independent of the program's locale. The call succeeds only when the whole
// range is consumed and the value is representable, which neither an overflow
// nor an underflow to zero is; otherwise it returns false and leaves value
// unchanged. The NaN and infinity spellings do parse, so a caller that needs a
// finite number checks for one. libc++ provides the floating-point
// std::from_chars only from macOS 26 on while the project supports macOS 14.
// Implemented per operating system in src/infra/os/<os>/number_parsing.cpp.
bool parse_double(const char* first, const char* last, double& value);

} // namespace infra
