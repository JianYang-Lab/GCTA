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

#include <cstdio>
#include <unistd.h>

namespace infra {

bool stdout_is_terminal() {
    return isatty(fileno(stdout)) != 0;
}

std::map<Logger::Type, std::string> terminal_styles() {
    return {{Logger::Type::Info, "\033[0m"}, {Logger::Type::Prompt, "\033[0;32m"}, {Logger::Type::Progress, "\r"}, {Logger::Type::Warn, "\033[0;33m"}, {Logger::Type::Error, "\033[0;31m"}, {Logger::Type::Debug, "\033[0;34m"}};
}

} // namespace infra
