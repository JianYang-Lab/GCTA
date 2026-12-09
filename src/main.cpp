/*
 *
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * 2010-present Jian Yang <jian.yang.qt@gmail.com> and others
 *
 * Mock layer of version 2 by Zhili Zheng <zhilizheng@outlook.com>
 *
 * Typed top-level entry.

 * This file is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.

 * A copy of the GNU General Public License is attached along with this program.
 * If not, see <http://www.gnu.org/licenses/>.
*/
#include "cli/CliGuard.h"
#include "cli/NextCli.h"

#include "infra/Logger.h"

#include <string>

int main(int argc, char* argv[]) {
    // Script-friendly version line: a single stdout line, no banner and no log.
    if (argc >= 2 && (std::string(argv[1]) == "--version" || std::string(argv[1]) == "-V")) {
        cli::print_version();
        return 0;
    }
    cli::print_version_banner();
    LOGGER.ts("main");
    // Root help of the typed entry: grouped command list, exit 0, no log file.
    if (argc >= 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        cli::print_root_help();
        return 0;
    }
    // Every invocation is routed by the typed top-level CLI; missing and
    // unknown command words fail there with exit code 2. The guard keeps an
    // escaping exception from terminating the process. The run-start lines
    // wait for cli::RuntimeScope, once a valid command starts its run, so
    // help and usage errors never announce an analysis.
    return cli::run_guarded([argc, argv] { return cli::run_next(argc, argv); });
}
