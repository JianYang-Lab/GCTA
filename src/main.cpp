/*
 *
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * 2010-present Jian Yang <jian.yang.qt@gmail.com> and others
 *
 * Mock layer of version 2 by Zhili Zheng <zhilizheng@outlook.com>
 *
 * Options parser, and bridge unsupported flags to version 1.

 * This file is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.

 * A copy of the GNU General Public License is attached along with this program.
 * If not, see <http://www.gnu.org/licenses/>.
*/
#include "analysis/fastgwa/FastFAM.h"
#include "analysis/grm/GRM.h"
#include "analysis/ld/LD.h"
#include "analysis/fastbat/acat.hpp" //add by fanghl 20210303
#include "analysis/eqtl/ECOJO.h"
#include "analysis/eqtl/ERM.h"
#include "analysis/mendelian_randomization/GSMR.h"
#include "analysis/mendelian_randomization/MTCOJO.h"

#include "cli/CojoCli.h"
#include "cli/LegacyOptionSpec.h"
#include "cli/LegacyOptions.h"
#include "cli/OptionParser.h"
#include "cli/Subcommand.h"

#include "data/individual/Covar.h"
#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/memory_info.h"
#include "infra/numeric_backend.h"
#include "infra/string_utils.h"
#include "infra/system_info.h"
#include "infra/vector_utils.h"
#include "infra/version.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#define ACAT_MODULE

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
    // The migration-period `next` family bypasses the legacy parser entirely;
    // every other invocation keeps the legacy path and diagnostics untouched.
    if (argc >= 2 && std::string(argv[1]) == "next") {
        return cli::run_next_cojo(argc, argv);
    }
    const std::vector<std::string> supported_flags_v2 = cli::v2_supported_flags();
    std::map<std::string, std::vector<std::string>> options;
    std::vector<std::string> keys;
    if (argc == 1) {
        LOGGER.m(0, "Error: no analysis has been launched by the option(s)");
        LOGGER.m(0, "Please see online documentation at https://yanglab.westlake.edu.cn/software/gcta/");
        return 1;
    }
    std::vector<std::string> subcommand_arguments;
    std::string subcommand_error;
    if (!cli::translate_subcommand(argc, argv, subcommand_arguments, subcommand_error)) {
        LOGGER.m(0, "Error: " + subcommand_error);
        const std::string command(argv[1]);
        if (command == "cojo") {
            LOGGER.m(0, "Usage: gcta64 cojo select|joint [options] | cojo cond <snplist> [options] | cojo sblup <lambda> [options]");
        } else if (command == "fastbat") {
            LOGGER.m(0, "Usage: gcta64 fastbat gene <ma> <gene-list> [options] | fastbat set <ma> <set-list> [options] | fastbat segment <ma> [size] [options]");
        } else if (command == "greml") {
            LOGGER.m(0, "Usage: gcta64 greml [options] | greml bivar [trait1 trait2] [options]");
        } else if (command == "mlma") {
            LOGGER.m(0, "Usage: gcta64 mlma [options] | mlma loco [options]");
        } else if (command == "he") {
            LOGGER.m(0, "Usage: gcta64 he [options] | he bivar [trait1 trait2] [options]");
        } else if (command == "pca") {
            LOGGER.m(0, "Usage: gcta64 pca [pc-count] [options]");
        } else if (command == "pc-loading") {
            LOGGER.m(0, "Usage: gcta64 pc-loading <pc-file> [options]");
        } else if (command == "project-loading") {
            LOGGER.m(0, "Usage: gcta64 project-loading <pc-file> <pc-count> [options]");
        } else if (command == "gwas-adj-pc") {
            LOGGER.m(0, "Usage: gcta64 gwas-adj-pc <pc-file> <list-file> [options]");
        } else if (command == "fst") {
            LOGGER.m(0, "Usage: gcta64 fst [options]");
        } else if (command == "paa") {
            LOGGER.m(0, "Usage: gcta64 paa <ancestral-file> [options]");
        } else if (command == "ibc") {
            LOGGER.m(0, "Usage: gcta64 ibc [options]");
        } else if (command == "blup-snp") {
            LOGGER.m(0, "Usage: gcta64 blup-snp <indi-blup-file> [options]");
        } else if (command == "ld") {
            LOGGER.m(0, "Usage: gcta64 ld blocks <snplist> [options] | ld prune <rsq> [options] | ld score [options] | ld score-multi <set-list> [options] | ld score-region [size] [options] | ld max-rsq [options]");
        } else if (command == "gsmr") {
            LOGGER.m(0, "Usage: gcta64 gsmr <exposure-list> <outcome-list> [options]");
        } else if (command == "mtcojo") {
            LOGGER.m(0, "Usage: gcta64 mtcojo <trait-list> [options]");
        } else if (command == "ecojo") {
            LOGGER.m(0, "Usage: gcta64 ecojo select <ma> [options] | ecojo blup <ma> <lambda> [options]");
        } else if (command == "erm") {
            LOGGER.m(0, "Usage: gcta64 erm <expression-file> [options] | erm gz <expression-file> [options] | erm alg <1|2|3> <expression-file> [options]");
        } else if (command == "simu") {
            LOGGER.m(0, "Usage: gcta64 simu qt [options] | simu cc <cases> <controls> [options]");
        } else {
            LOGGER.m(0, "Usage: gcta64 <command> [options]");
        }
        return 1;
    }
    std::vector<char*> subcommand_argv;
    if (!subcommand_arguments.empty()) {
        subcommand_argv.reserve(subcommand_arguments.size());
        for (std::string& argument : subcommand_arguments) {
            subcommand_argv.push_back(argument.data());
        }
        argc = static_cast<int>(subcommand_argv.size());
        argv = subcommand_argv.data();
    }
   #ifdef ACAT_MODULE // fanghl
    std::string opt_acat = "--acat";
    std::string opt_gene_list = "--gene-list";
    std::string arg_gene_list = "";
    std::string opt_snp_list = "--snp-list";
    std::string arg_snp_list = "";
    std::string opt_max_af = "--max-maf";
    double arg_max_af = 0.01;
    std::string opt_min_sample = "--min-mac";
    unsigned int arg_min_sample = 20;
    std::string opt_extend_len = "--wind";
    unsigned int arg_extend_len = 0;
    std::string opt_out = "--out";
    std::string arg_out = "acat_res.csv";
    int acat_call = 0;

    for (int j = 1; j < argc; j++) {
        if (argv[j] == opt_acat) {
            acat_call = 1;
        } else if ((j + 1) < argc && std::string(argv[j + 1]).substr(0, 2) != "--") {
            if (argv[j] == opt_gene_list)
                arg_gene_list = std::string(argv[j + 1]);
            else if (argv[j] == opt_snp_list)
                arg_snp_list = std::string(argv[j + 1]);
            else if (argv[j] == opt_max_af)
                arg_max_af = std::stof(argv[j + 1]);
            else if (argv[j] == opt_min_sample)
                arg_min_sample = std::stoi(argv[j + 1]);
            else if (argv[j] == opt_extend_len)
                arg_extend_len = std::stoi(argv[j + 1]);
            else if (argv[j] == opt_out)
                arg_out = std::string(argv[j + 1]);
        }
    }

    if (acat_call && arg_gene_list != "" && arg_snp_list != "") {
        const char* gene_list_file_name = arg_gene_list.c_str();
        const char* snp_list_file_name = arg_snp_list.c_str();
        const char* arg_out_file = arg_out.c_str();
        acat_func(gene_list_file_name, snp_list_file_name, arg_max_af, arg_min_sample, arg_extend_len, arg_out_file);
        exit(0);
    }
  #endif
    try {
        const cli::ParseResult parsed = cli::parse_command_line(
            cli::v2_option_registry(), argc, argv,
            cli::UnknownOptionPolicy::Collect, false);
        for (const cli::ParsedOption& parsed_option : parsed.options_) {
            if (options.find(parsed_option.flag_) != options.end()) {
                LOGGER.e(0, "invalid multiple options: " + parsed_option.flag_);
            }
            options[parsed_option.flag_] = {};
            keys.push_back(parsed_option.flag_);
            for (const std::string& value : parsed_option.values_) {
                options[parsed_option.flag_].push_back(value);
            }
        }
    } catch (const cli::OptionError& error) {
        LOGGER.e(0, std::string(error.what()));
    }

    // Find the --out options
    if (options.find("--out") != options.end()) {
        std::vector<std::string> outs = options["--out"];
        if (outs.size() == 0) {
            LOGGER.e(0, "no output file name is specified in the \"--out\" option");
        } else {
            options["out"].push_back(outs[0]);
        }
    } else {
        LOGGER.w(0, "Warning: No output file specified. Using default output file 'output'.");
        options["out"].push_back("output");
    }

    // multi thread mode
    int thread_num = 1;
    int is_threaded = false;
    char* thread_char = getenv("OMP_NUM_THREADS");
    try {
        if (thread_char) {
            std::string thread_string(thread_char);
            thread_num = std::stoi(thread_string);
            is_threaded = true;
        }
    } catch (std::invalid_argument&) {
        ;
    }

    bool is_thread_set = false;
    if (options.find("--thread-num") != options.end()) {
        std::vector<std::string> thread_nums = options["--thread-num"];
        if (thread_nums.size() == 1) {
            try {
                thread_num = std::stoi(thread_nums[0]);
                is_threaded = true;
                is_thread_set = true;
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "can't get the thread number from the --thread-num option.");
            }
        } else {
            LOGGER.e(0, "can't set the number of threads.");
        }
    }

    if (options.find("--threads") != options.end()) {
        std::vector<std::string> thread_nums = options["--threads"];
        if (is_thread_set) {
            LOGGER.e(0, "can't set the number of threads using both --thread-num and --threads");
        }
        if (thread_nums.size() == 1) {
            try {
                thread_num = std::stoi(thread_nums[0]);
                is_threaded = true;
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "can't get the number of threads from --threads option.");
            }
        } else {
            LOGGER.e(0, "can't set the number of threads.");
        }
    }

    #ifdef _WIN32
    _putenv_s("OMP_NUM_THREADS", std::to_string(thread_num).c_str());
    #elif defined __linux__ || defined __APPLE__
    setenv("OMP_NUM_THREADS", std::to_string(thread_num).c_str(), 1);
    #else
        #error Only Windows, Mac and Linux are supported.
    #endif
    omp_set_num_threads(thread_num);

    // end thread;
    std::map<std::string, std::vector<std::string>> options_total = options;

    // start register the options
    //  Please take care of the order, C++ has few reflation feature, I did in a ugly way.
    std::vector<std::string> module_names = {"phenotype", "marker", "genotype", "covar", "GRM", "fastFAM", "LD", "ERM", "ECOJO", "GSMR", "MTCOJO"};
    std::vector<int (*)(std::map<std::string, std::vector<std::string>>&)> registers = {
        Pheno::register_option,
        Marker::register_option,
        Geno::register_option,
        Covar::register_option,
        GRM::register_option,
        FastFAM::register_option,
        LD::register_option,
        ERM::register_option,
        ECOJO::register_option,
        GSMR::register_option,
        MTCOJO::register_option};
    std::vector<void (*)()> process_mains = {
        Pheno::process_main,
        Marker::process_main,
        Geno::process_main,
        Covar::process_main,
        GRM::process_main,
        FastFAM::process_main,
        LD::process_main,
        ERM::process_main,
        ECOJO::process_main,
        GSMR::process_main,
        MTCOJO::process_main};

    std::vector<int> mains;
    const int num_modules = static_cast<int>(module_names.size());
    for (int index = 0; index != num_modules; index++) {
        int num_reg = registers[index](options);
        if (num_reg == 1) {
            mains.push_back(index);
        } else if (num_reg > 1) {
            LOGGER.e(0, "multiple main functions are not supported currently.");
        }
    }

    // ==== Validate BGEN-related options ====
    if (options.find("--mbgen") != options.end() || options.find("--bgen") != options.end()) {
        if (options.find("--sample") == options.end()) {
            LOGGER.e(0, "When using BGEN format files (--bgen or --mbgen), the --sample option is required to specify the sample information file.");
        }
    }

    bool un_known_flag = false;
    for (std::string& key : keys) {
        if (std::find(supported_flags_v2.begin(), supported_flags_v2.end(), key) == supported_flags_v2.end()) {
            un_known_flag = true;
            break;
        }
    }
    // other cases of not handle;
    // can't handle --mgrm --make-grm currently.
    if (std::find(keys.begin(), keys.end(), "--make-grm") != keys.end() &&
        std::find(keys.begin(), keys.end(), "--mgrm") != keys.end()) {
        un_known_flag = true;
    }
    bool b_show_all = false;
    if (options.find("--verbose") != options.end()) {
        b_show_all = true;
        options.erase("--verbose");
    }

    LOGGER.open(options["out"][0] + ".log");
    out_ver(true);
    numeric_backend::initialize();
    if (mains.size() != 0 && !un_known_flag) {
        // List all of the options
        LOGGER.i(0, "Options: ");
        LOGGER.i(0, " ");
        for (auto& key : keys) {
            LOGGER << key << " ";
            for (auto& element : options_total[key]) {
                LOGGER << element << " ";
            }
            LOGGER << std::endl;
        }
        LOGGER.i(0, "");

        if (mains.size() > 1) LOGGER.e(0, "multiple main functions are not supported currently.");
        if (is_threaded) {
            LOGGER.i(0, "The program will be running with up to " + std::to_string(thread_num) + " threads.");
        }
        // avoid auto parallel

        process_mains[mains[0]]();
    } else {
        try {
            option(argc, argv);
        } catch (const std::string& err_msg) {
            LOGGER.e(0, err_msg);
        } catch (const char* err_msg) {
            LOGGER.e(0, std::string(err_msg));
        }
    }

    LOGGER.i(0, "");

    LOGGER.i(0, "at " + get_local_time(), "Analysis finished");
    float duration = LOGGER.tp("main");
    int hours = (int)duration / 3600;
    std::string time_str = (hours == 0) ? "" : (std::to_string(hours) + " hour" + ((hours == 1) ? " " : "s "));
    int mins = (int)(duration - 3600 * hours) / 60;
    time_str += (mins == 0) ? "" : (std::to_string(mins) + " minute" + ((mins == 1) ? " " : "s "));
    float seconds = duration - 3600 * hours - 60 * mins;
    time_str = time_str + ((time_str == "") ? fixed_to_string(seconds, 2) : std::to_string((int)seconds)) + " sec";

    #ifdef __linux__
    if (b_show_all) {
        float vmem = roundf(1000.0 * get_vm_peak_kb() / 1024 / 1024) / 1000.0;
        float mem = roundf(1000.0 * get_mem_peak_kb() / 1024 / 1024) / 1000.0;
        LOGGER.setprecision(3);
        LOGGER << "Peak memory: " << mem << " GB; Virtual memory: " << vmem << " GB." << std::endl;
    }
    #endif

    LOGGER << "Overall computational time: " << time_str << "." << std::endl;
    return EXIT_SUCCESS;
}
