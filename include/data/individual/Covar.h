/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: holds covar information

   Developed by Zhili Zheng<zhilizheng@outlook.com>, 2017

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

class Covar {
  public:
    // Typed construction options for the reader, mirroring the legacy option
    // map keys populated by register_option.
    struct Options {
        std::string qcovar_file_;     // --qcovar
        std::string covar_file_;      // --covar
        std::string rcovar_file_;     // --rcovar
        std::string envir_file_;      // --envir
        int max_level_ = 33;          // --covar-maxlevel
        std::string test_covar_file_; // optional --test-covar template for the diagnostic
    };

    Covar();
    explicit Covar(const Options& options);
    static Options legacy_options();
    bool get_common_sample_index(const std::vector<std::string>& sample_ids, std::vector<uint32_t>& keep_index, std::vector<uint32_t>& covar_index);
    bool has_covar();
    bool has_envir();
    bool get_covar_x_raw(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool get_covar_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool get_envir_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool set_covar_mapping(bool is_rcovar, std::vector<std::vector<std::string>>* map_order = nullptr);

    // Typed --test-covar diagnostic: reads the template file and prints the
    // raw and mapped covariate matrices exactly like the legacy
    // register_option block, without touching the static registration state.
    // Returns false when no covariate data is available for the template.
    static bool test_covar(const Options& options);

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    static void read_covar(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar = nullptr, std::vector<std::map<std::string, int>>* labels = nullptr, std::vector<int>* keep_row_p = nullptr);

  private:
    static std::map<std::string, std::string> options_;
    static void read_covar_with_level(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar, std::vector<std::map<std::string, int>>* labels, std::vector<int>* keep_row_p, int max_level);
    std::vector<std::string> sample_id_;
    std::vector<std::map<std::string, int>> labels_covar_;
    std::vector<std::map<std::string, int>> labels_rcovar_;
    std::vector<std::vector<double>> labels_covar_mapping_;
    std::vector<std::vector<double>> labels_rcovar_mapping_;
    std::vector<std::vector<double>> covar_;
    std::vector<std::vector<double>> qcovar_;
    std::vector<std::vector<double>> rcovar_;
    std::vector<std::vector<double>> envir_;
};
