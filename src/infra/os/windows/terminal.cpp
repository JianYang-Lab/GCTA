/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Terminal detection and console styles for the logger.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/terminal.h"

#include <io.h>

#include <cstdio>

namespace infra {

bool stdout_is_terminal() {
    return _isatty(_fileno(stdout)) != 0;
}

// The Windows console does not interpret the ANSI colours of the other systems.
std::map<Logger::Type, std::string> terminal_styles() {
    return {{Logger::Type::Info, ""}, {Logger::Type::Prompt, ""}, {Logger::Type::Progress, "\r"}, {Logger::Type::Warn, ""}, {Logger::Type::Error, ""}, {Logger::Type::Debug, ""}};
}

} // namespace infra
