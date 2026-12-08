/*
 *
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * 2010-present Jian Yang <jian.yang.qt@gmail.com> and others
 *
 * Mock layer of version 2 by Zhili Zheng <zhilizheng@outlook.com>
 *
 * Version banner and the typed top-level entry.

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
#include "infra/system_info.h"
#include "infra/version.h"

#include <fmt/format.h>

#include <string>

void out_ver(bool flag_out_file) {
    Logger* const logger = LOGGER_P;
    const auto log = flag_out_file ? &Logger::l : &Logger::m;

    (logger->*log)(0, "*******************************************************************", "");
    (logger->*log)(0, "* Genome-wide Complex Trait Analysis (GCTA)", "");
    (logger->*log)(0, fmt::format("* version {} {}", GCTA_VERSION, get_os_name()), "");
#if (defined __linux__ || defined __linux) && defined __GNUC__
    (logger->*log)(0, fmt::format("* Built at {} {}, by GCC {}.{}", __DATE__, __TIME__, __GNUC__, __GNUC_MINOR__), "");
#endif
    (logger->*log)(0, "* (C) 2010-present, Yang Lab, Westlake University", "");
    (logger->*log)(0, "* Please report bugs to Jian Yang <jian.yang@westlake.edu.cn>", "");
    (logger->*log)(0, "*******************************************************************", "");
    (logger->*log)(0, fmt::format("at {}.", get_local_time()), "Analysis started");
    (logger->*log)(0, fmt::format("Hostname: {}", get_host_name()), "");
    (logger->*log)(0, "", "");
}

int main(int argc, char* argv[]) {
    // Script-friendly version line: a single stdout line, no banner and no log.
    if (argc >= 2 && (std::string(argv[1]) == "--version" || std::string(argv[1]) == "-V")) {
        cli::print_version();
        return 0;
    }
    out_ver(false);
    LOGGER.ts("main");
    // Root help of the typed entry: grouped command list, exit 0, no log file.
    if (argc >= 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        cli::print_root_help();
        return 0;
    }
    // Every invocation is routed by the typed top-level CLI; missing and
    // unknown command words fail there with exit code 2. The guard keeps an
    // escaping exception from terminating the process.
    return cli::run_guarded([argc, argv] { return cli::run_next(argc, argv); });
}
