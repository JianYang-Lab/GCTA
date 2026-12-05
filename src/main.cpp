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
#include "cli/NextCli.h"

#include "infra/Logger.h"
#include "infra/system_info.h"
#include "infra/version.h"

#include <functional>
#include <iostream>
#include <sstream>
#include <string>

void out_ver(bool flag_out_file) {
    std::function<void(int, const std::string&, const std::string&)> log;
    if (flag_out_file) {
        log = std::bind(&Logger::l, LOGGER_P, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3);
    } else {
        log = std::bind(&Logger::m, LOGGER_P, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3);
    }

    log(0, "*******************************************************************", "");
    log(0, "* Genome-wide Complex Trait Analysis (GCTA)", "");
    log(0, std::string("* version ") + std::string(GCTA_VERSION) + std::string(" ") + get_os_name(), "");
#if (defined __linux__ || defined __linux) && defined __GNUC__
    std::string compile_info("");
    std::ostringstream outstring;
    outstring << "* Built at " << __DATE__ << " " << __TIME__ << ", "
              << "by GCC " << __GNUC__ << "." << __GNUC_MINOR__;
    compile_info = outstring.str();
    log(0, compile_info, "");
#endif
    log(0, "* (C) 2010-present, Yang Lab, Westlake University", "");
    log(0, "* Please report bugs to Jian Yang <jian.yang@westlake.edu.cn>", "");
    log(0, "*******************************************************************", "");
    log(0, std::string("at ") + get_local_time() + ".", "Analysis started");
    log(0, "Hostname: " + get_host_name(), "");
    log(0, "", "");
}

int main(int argc, char* argv[]) {
    out_ver(false);
    LOGGER.ts("main");
    // Root help of the typed entry: concise command list, exit 0, no log file.
    if (argc >= 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        cli::print_root_help();
        return 0;
    }
    // Every invocation is routed by the typed top-level CLI; missing and
    // unknown command words fail there with exit code 2.
    return cli::run_next(argc, argv);
}
