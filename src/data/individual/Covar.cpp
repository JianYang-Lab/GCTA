/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: covar information

   Developed by Zhili Zheng<zhilizheng@outlook.com>, 2017

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "data/individual/Covar.h"

#include "analysis/stat/StatLib.h"

#include "cli/OptionFile.h"

#include "infra/Logger.h"
#include "infra/vector_utils.h"

#include <boost/algorithm/string.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/lexical_cast/bad_lexical_cast.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <numeric>
#include <ostream>
#include <string>
#include <vector>

std::map<std::string, std::string> Covar::options_;

bool common_3vector(std::vector<std::string>** id_list_p, std::vector<std::vector<double>>** value_p,
                    std::vector<std::string>* target_id, std::vector<std::vector<double>>** target_p) {

    // can't be (*idlist)[0], this get the first element
    std::vector<std::string>& s1 = *(id_list_p[0]);
    std::vector<std::string>& s2 = *(id_list_p[1]);
    std::vector<std::string>& s3 = *(id_list_p[2]);
    std::vector<std::string>& s4 = *(id_list_p[3]);
    if (s1.size() == 0 || s2.size() == 0) {
        return false;
    }

    std::vector<int> s1_index, s2_index;
    common_indices_sorted_first(s1, s2, s1_index, s2_index);
    int remain_size = s1_index.size();
    if (remain_size == 0) {
        return false;
    }
    std::vector<std::string> sample_id;
    sample_id.reserve(remain_size);
    std::transform(s1_index.begin(), s1_index.end(),
                   std::back_inserter(sample_id), [&s1](int pos) { return s1[pos]; });

    std::vector<int> s3_index, s4_index;
    if (s3.size() != 0) {
        std::vector<int> sa_index;
        common_indices_sorted_first(sample_id, s3, sa_index, s3_index);
        remain_size = sa_index.size();
        if (remain_size == 0) {
            return false;
        }
        std::vector<int> s1_scratch, s2_scratch;
        s1_scratch.reserve(remain_size);
        s2_scratch.reserve(remain_size);
        std::transform(sa_index.begin(), sa_index.end(),
                       std::back_inserter(s1_scratch), [&s1_index](int pos) { return s1_index[pos]; });
        s1_index.resize(remain_size);
        s1_index = s1_scratch;

        std::transform(sa_index.begin(), sa_index.end(),
                       std::back_inserter(s2_scratch), [&s2_index](int pos) { return s2_index[pos]; });
        s2_index.resize(remain_size);
        s2_index = s2_scratch;

        sample_id.clear();
        sample_id.reserve(remain_size);
        std::transform(s1_index.begin(), s1_index.end(),
                       std::back_inserter(sample_id), [&s1](int pos) { return s1[pos]; });

        if (s4.size() != 0) {
            std::vector<int> sc_index;
            common_indices_sorted_first(sample_id, s4, sc_index, s4_index);
            remain_size = sc_index.size();
            if (remain_size == 0) {
                return false;
            }
            std::vector<int> s3_scratch;
            s1_scratch.clear();
            s2_scratch.clear();
            s1_scratch.reserve(remain_size);
            s2_scratch.reserve(remain_size);
            s3_scratch.reserve(remain_size);

            std::transform(sc_index.begin(), sc_index.end(),
                           std::back_inserter(s1_scratch), [&s1_index](int pos) { return s1_index[pos]; });
            s1_index.resize(remain_size);
            s1_index = s1_scratch;

            std::transform(sc_index.begin(), sc_index.end(),
                           std::back_inserter(s2_scratch), [&s2_index](int pos) { return s2_index[pos]; });
            s2_index.resize(remain_size);
            s2_index = s2_scratch;

            std::transform(sc_index.begin(), sc_index.end(),
                           std::back_inserter(s3_scratch), [&s3_index](int pos) { return s3_index[pos]; });
            s3_index.resize(remain_size);
            s3_index = s3_scratch;
        }
    }

    target_id->resize(remain_size);
    std::transform(s1_index.begin(), s1_index.end(), target_id->begin(),
                   [&s1](int pos) { return s1[pos]; });

    auto& value1 = *value_p[0];
    auto& value2 = *value_p[1];
    auto& value3 = *value_p[2];
    auto& value4 = *value_p[3];
    auto& targetvalue1 = *target_p[0];
    auto& targetvalue2 = *target_p[1];
    auto& targetvalue3 = *target_p[2];
    auto& targetvalue4 = *target_p[3];

    std::vector<std::vector<double>>* values[] = {&value1, &value2, &value3, &value4};
    std::vector<int>* indicies[] = {&s1_index, &s2_index, &s3_index, &s4_index};
    std::vector<std::vector<double>>* targetvalues[] = {&targetvalue1, &targetvalue2, &targetvalue3, &targetvalue4};

    for (int i = 0; i < 4; i++) {
        auto& source_values = *(values[i]);
        auto& source_indices = *(indicies[i]);
        auto& target_values = *(targetvalues[i]);
        std::vector<double> t_value(source_indices.size());
        for (std::size_t j = 0; j < source_values.size(); j++) {
            auto& pvalue = source_values[j];
            std::transform(source_indices.begin(), source_indices.end(),
                           t_value.begin(), [&pvalue](int pos) { return pvalue[pos]; });
            target_values[j] = t_value;
        }
    }

    return true;
}

// Legacy adapter: convert the static registration state written by
// register_option into typed Options, then run the ordinary constructor.
Covar::Options Covar::legacy_options() {
    Options opts;
    if (options_.find("qcovar") != options_.end()) {
        opts.qcovar_file_ = options_["qcovar"];
    }
    if (options_.find("covar") != options_.end()) {
        opts.covar_file_ = options_["covar"];
    }
    if (options_.find("rcovar") != options_.end()) {
        opts.rcovar_file_ = options_["rcovar"];
    }
    if (options_.find("envir") != options_.end()) {
        opts.envir_file_ = options_["envir"];
    }
    opts.max_level_ = std::atoi(options_["covar_maxlevel"].c_str());
    return opts;
}

Covar::Covar() : Covar(legacy_options()) {
}

Covar::Covar(const Options& options) {
    std::vector<std::string> samples_qcovar, samples_covar, samples_rcovar, samples_envir;
    std::vector<std::vector<double>> qcovar_values, covar_values, rcovar_values, envir_values;

    if (!options.qcovar_file_.empty()) {
        std::string filename = options.qcovar_file_;
        LOGGER.i(0, "Reading quantitative covariates from [" + filename + "].");
        read_covar_with_level(filename, samples_qcovar, &qcovar_values, nullptr, nullptr, options.max_level_);
        if (has_duplicate(samples_qcovar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(qcovar_values.size()) + " covariates of " + std::to_string(samples_qcovar.size()) + " samples to be included.");
    }

    if (!options.covar_file_.empty()) {
        std::string filename = options.covar_file_;
        LOGGER.i(0, "Reading discrete covariates from [" + filename + "].");
        read_covar_with_level(filename, samples_covar, &covar_values, &labels_covar_, nullptr, options.max_level_);
        if (has_duplicate(samples_covar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(covar_values.size()) + " covariates of " + std::to_string(samples_covar.size()) + " samples to be included.");
    }

    if (!options.rcovar_file_.empty()) {
        std::string filename = options.rcovar_file_;
        LOGGER.i(0, "Reading ranked covariates from [" + filename + "].");
        read_covar_with_level(filename, samples_rcovar, &rcovar_values, &labels_rcovar_, nullptr, options.max_level_);
        if (has_duplicate(samples_rcovar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(rcovar_values.size()) + " covariates of " + std::to_string(samples_rcovar.size()) + " samples to be included.");
    }

    if (!options.envir_file_.empty()) {
        std::string filename = options.envir_file_;
        LOGGER.i(0, "Reading environment variable from [" + filename + "].");
        read_covar_with_level(filename, samples_envir, &envir_values, nullptr, nullptr, options.max_level_);
        if (has_duplicate(samples_envir)) {
            LOGGER.e(0, "environment variable can't have duplicate FID+IID.");
        }
        LOGGER.i(0, std::to_string(envir_values.size()) + " environment variable of " + std::to_string(samples_envir.size()) + " samples to be included.");
    }

    this->rcovar_.resize(rcovar_values.size());
    this->covar_.resize(covar_values.size());
    this->qcovar_.resize(qcovar_values.size());
    this->envir_.resize(envir_values.size());

    int flags_samples = (samples_qcovar.size() != 0) + (samples_covar.size() != 0) * 10 +
                        (samples_rcovar.size() != 0) * 100 + (samples_envir.size() != 0) * 1000;

    std::vector<std::string>* id_list[4];
    std::vector<std::vector<double>>* values[4];
    std::vector<std::vector<double>>* targets[4];

    switch (flags_samples) {
    case 0:
        return;
    case 1:
        sample_id_ = samples_qcovar;
        this->qcovar_ = qcovar_values;
        return;
    case 10:
        sample_id_ = samples_covar;
        this->covar_ = covar_values;
        set_covar_mapping(false);
        return;
    case 100:
        sample_id_ = samples_rcovar;
        this->rcovar_ = rcovar_values;
        set_covar_mapping(true);
        return;
    case 1000:
        sample_id_ = samples_envir;
        this->envir_ = envir_values;
        return;
    case 11:
        id_list[0] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[2] = &samples_rcovar;
        id_list[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[2] = &(this->rcovar_);
        targets[3] = &(this->envir_);
        break;
    case 101:
        id_list[0] = &samples_qcovar;
        id_list[2] = &samples_covar;
        id_list[1] = &samples_rcovar;
        id_list[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[2] = &covar_values;
        values[1] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[2] = &(this->covar_);
        targets[1] = &(this->rcovar_);
        targets[3] = &(this->envir_);
        break;
    case 110:
        id_list[2] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[0] = &samples_rcovar;
        id_list[3] = &samples_envir;
        values[2] = &qcovar_values;
        values[1] = &covar_values;
        values[0] = &rcovar_values;
        values[3] = &envir_values;
        targets[2] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[0] = &(this->rcovar_);
        targets[3] = &(this->envir_);
        break;
    case 1001:
        id_list[0] = &samples_qcovar;
        id_list[2] = &samples_covar;
        id_list[3] = &samples_rcovar;
        id_list[1] = &samples_envir;
        values[0] = &qcovar_values;
        values[2] = &covar_values;
        values[3] = &rcovar_values;
        values[1] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[2] = &(this->covar_);
        targets[3] = &(this->rcovar_);
        targets[1] = &(this->envir_);
        break;
    case 1010:
        id_list[2] = &samples_qcovar;
        id_list[0] = &samples_covar;
        id_list[3] = &samples_rcovar;
        id_list[1] = &samples_envir;
        values[2] = &qcovar_values;
        values[0] = &covar_values;
        values[3] = &rcovar_values;
        values[1] = &envir_values;
        targets[2] = &(this->qcovar_);
        targets[0] = &(this->covar_);
        targets[3] = &(this->rcovar_);
        targets[1] = &(this->envir_);
        break;
    case 1100:
        id_list[2] = &samples_qcovar;
        id_list[3] = &samples_covar;
        id_list[0] = &samples_rcovar;
        id_list[1] = &samples_envir;
        values[2] = &qcovar_values;
        values[3] = &covar_values;
        values[0] = &rcovar_values;
        values[1] = &envir_values;
        targets[2] = &(this->qcovar_);
        targets[3] = &(this->covar_);
        targets[0] = &(this->rcovar_);
        targets[1] = &(this->envir_);
        break;
    case 111:
        id_list[0] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[2] = &samples_rcovar;
        id_list[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[2] = &(this->rcovar_);
        targets[3] = &(this->envir_);
        break;
    case 1011:
        id_list[0] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[3] = &samples_rcovar;
        id_list[2] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[3] = &rcovar_values;
        values[2] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[3] = &(this->rcovar_);
        targets[2] = &(this->envir_);
        break;
    case 1101:
        id_list[0] = &samples_qcovar;
        id_list[3] = &samples_covar;
        id_list[1] = &samples_rcovar;
        id_list[2] = &samples_envir;
        values[0] = &qcovar_values;
        values[3] = &covar_values;
        values[1] = &rcovar_values;
        values[2] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[3] = &(this->covar_);
        targets[1] = &(this->rcovar_);
        targets[2] = &(this->envir_);
        break;
    case 1110:
        id_list[3] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[0] = &samples_rcovar;
        id_list[2] = &samples_envir;
        values[3] = &qcovar_values;
        values[1] = &covar_values;
        values[0] = &rcovar_values;
        values[2] = &envir_values;
        targets[3] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[0] = &(this->rcovar_);
        targets[2] = &(this->envir_);
        break;
    case 1111:
        id_list[0] = &samples_qcovar;
        id_list[1] = &samples_covar;
        id_list[2] = &samples_rcovar;
        id_list[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar_);
        targets[1] = &(this->covar_);
        targets[2] = &(this->rcovar_);
        targets[3] = &(this->envir_);
        break;
    default:
        LOGGER.e(0, "unexpected error in the covariate file. Please check.");
    }
    if (common_3vector(id_list, values, &sample_id_, targets)) {
        LOGGER.i(0, std::to_string(qcovar_values.size()) + " qcovar, " + std::to_string(covar_values.size()) + " covar and " + std::to_string(rcovar_values.size()) + " rcovar to be included.");
        set_covar_mapping(false);
        set_covar_mapping(true);
    } else {
        LOGGER.e(0, "no covariate to be included.");
    }
    LOGGER.i(0, std::to_string(sample_id_.size()) + " common individuals among the covariate files to be included.");
}

bool Covar::set_covar_mapping(bool is_rcovar, std::vector<std::vector<std::string>>* map_order) {
    std::string err_string;
    if (is_rcovar) {
        err_string = "can't specify inconsistent or single ranked covariate labels.";
    } else {
        err_string = "can't specify inconsistent or single covariate labels.";
    }
    if (sample_id_.size() == 0 || (is_rcovar ? rcovar_.size() : covar_.size()) == 0) {
        return false;
    }
    if (map_order) {
        if (map_order->size() != covar_.size()) {
            LOGGER.e(0, err_string);
            return false;
        }
    }

    int expand_col_covar = 0;
    std::vector<int> start_col_x;
    start_col_x.push_back(0);

    auto* plabels_covar = &this->labels_covar_;
    auto* pcovar = &this->covar_;
    auto* plabels_covar_mapping = &this->labels_covar_mapping_;
    if (is_rcovar) {
        plabels_covar = &this->labels_rcovar_;
        pcovar = &this->rcovar_;
        plabels_covar_mapping = &this->labels_rcovar_mapping_;
    }

    auto& selected_labels = *plabels_covar;
    auto& selected_covar = *pcovar;
    auto& selected_mapping = *plabels_covar_mapping;

    for (auto& label : selected_labels) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_x.push_back(expand_col_covar);
    }

    selected_mapping.resize(expand_col_covar);

    for (std::size_t i = 0; i < selected_covar.size(); i++) {
        auto& map_item = selected_labels[i];
        std::vector<std::string> elements;
        for (auto const& t_map : map_item) {
            const std::string& key = t_map.first;
            if (key != "LABEL_MAX_VALUE") {
                elements.push_back(key);
            }
        }
        std::sort(elements.begin(), elements.end());
        if (elements.size() == 1) {
            LOGGER.e(0, "column " + std::to_string(i) + ", " + err_string);
            return false;
        }
        if (map_order) {
            std::vector<std::string>& pelements = (*map_order)[i];
            std::vector<std::string> mapper;
            for (auto const& element : pelements) {
                if (std::binary_search(elements.begin(), elements.end(), element)) {
                    mapper.push_back(element);
                }
            }
            if (elements.size() != mapper.size()) {
                LOGGER.e(0, "column " + std::to_string(i) + ", " + err_string);
                return false;
            }
            elements = mapper;
        }

        if (!is_rcovar) {
            const int num_elements = static_cast<int>(elements.size());
            for (int j = 1; j < num_elements; j++) {
                std::vector<double> item(elements.size(), 0);
                item[map_item[elements[j]]] = 1.0;
                selected_mapping[start_col_x[i] + j - 1] = item;
            }
        } else {
            int num_elements = elements.size();
            auto* contrast_matrix = new double[num_elements * num_elements];
            if (stat_lib::rank_contrast(num_elements, contrast_matrix)) {
                for (int j = 1; j < num_elements; j++) {
                    std::vector<double> item(num_elements);
                    int base_index_z = j * num_elements;
                    std::transform(elements.begin(), elements.end(), item.begin(),
                                   [&map_item, contrast_matrix, &base_index_z](std::string element) { return contrast_matrix[base_index_z + map_item[element]]; });

                    selected_mapping[start_col_x[i] + j - 1] = item;
                }
            } else {
                delete[] contrast_matrix;
                return false;
            }
            delete[] contrast_matrix;
        }
    }

    return true;
}

bool Covar::get_common_sample_index(const std::vector<std::string>& sample_ids, std::vector<uint32_t>& keep_index, std::vector<uint32_t>& covar_index) {
    if (sample_ids.size() == 0 || (!has_covar())) {
        return false;
    }
    common_indices_sorted_first(sample_ids, sample_id_, keep_index, covar_index);
    if (keep_index.size() == 0) {
        return false;
    }
    return true;
}

bool Covar::has_covar() {
    int total_col_covar = qcovar_.size() + covar_.size() + rcovar_.size() + envir_.size();
    if (sample_id_.size() == 0 || total_col_covar == 0) {
        return false;
    } else {
        return true;
    }
}

bool Covar::has_envir() {
    if (sample_id_.size() == 0 || envir_.size() == 0) {
        return false;
    } else {
        return true;
    }
}

bool Covar::get_covar_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!get_common_sample_index(sample_ids, keep_index, covar_index)) {
        return false;
    }

    int common_sample_size = covar_index.size();

    std::vector<int> start_col_x;
    start_col_x.push_back(0);
    int expand_col_covar = 0;
    const int num_qcovariates = static_cast<int>(qcovar_.size());
    const int num_covariates = static_cast<int>(covar_.size());
    const int num_rcovariates = static_cast<int>(rcovar_.size());
    const int num_envir = static_cast<int>(envir_.size());

    for (std::size_t i = 0; i < qcovar_.size(); i++) {
        expand_col_covar++;
        start_col_x.push_back(expand_col_covar);
    }

    for (auto& label : labels_covar_) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_x.push_back(expand_col_covar);
    }

    for (auto& label : labels_rcovar_) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_x.push_back(expand_col_covar);
    }

    for (std::size_t i = 0; i < envir_.size(); i++) {
        expand_col_covar++;
        start_col_x.push_back(expand_col_covar);
    }

    covariates.resize(expand_col_covar * common_sample_size);

    for (int i = 0; i < num_qcovariates; i++) {
        auto& covarp = this->qcovar_[i];
        int base_pos = i * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }

    int base_covar = qcovar_.size();
    int map_index = 0;
    for (int i = 0; i < num_covariates; i++) {
        auto& covarp = this->covar_[i];
        auto& labelp = this->labels_covar_[i];
        int base_pos = (start_col_x[base_covar + i]) * common_sample_size;
        for (int j = 0; j < labelp["LABEL_MAX_VALUE"]; j++) {
            auto& cur_table = labels_covar_mapping_[map_index];
            std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos + j * common_sample_size, [&cur_table, &covarp](int pos) { return cur_table[(int)covarp[pos]]; });
            map_index++;
        }
    }

    int base_rcovar = qcovar_.size() + covar_.size();
    int map_rindex = 0;
    for (int i = 0; i < num_rcovariates; i++) {
        auto& covarp = this->rcovar_[i];
        auto& labelp = this->labels_rcovar_[i];
        int base_pos = (start_col_x[base_rcovar + i]) * common_sample_size;
        for (int j = 0; j < labelp["LABEL_MAX_VALUE"]; j++) {
            auto& cur_table = labels_rcovar_mapping_[map_rindex];
            std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos + j * common_sample_size, [&cur_table, &covarp](int pos) { return cur_table[(int)covarp[pos]]; });
            map_rindex++;
        }
    }

    int base_envir = qcovar_.size() + covar_.size() + rcovar_.size();
    for (int i = 0; i < num_envir; i++) {
        auto& covarp = this->envir_[i];
        int base_pos = (start_col_x[base_envir + i]) * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }

    return true;
}

bool Covar::get_covar_x_raw(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!get_common_sample_index(sample_ids, keep_index, covar_index)) {
        return false;
    }

    uint64_t common_sample_size = covar_index.size();
    uint64_t total_col_covar = qcovar_.size() + covar_.size() + rcovar_.size();
    covariates.resize(total_col_covar * common_sample_size);
    const int num_total_covariates = static_cast<int>(total_col_covar);

    std::vector<std::vector<double>>* covars[] = {&qcovar_, &covar_, &rcovar_};
    std::vector<uint64_t> base_x_positions = {0, qcovar_.size(), qcovar_.size() + covar_.size()};
    std::vector<uint64_t> look_x_positions = {qcovar_.size(), qcovar_.size() + covar_.size(), total_col_covar};

    #pragma omp parallel for
    for (int i = 0; i < num_total_covariates; i++) {
        // get which covar
        auto const it = std::lower_bound(look_x_positions.begin(), look_x_positions.end(), i + 1);
        int j = std::distance(look_x_positions.begin(), it);

        auto& pcovar = *covars[j];
        int base_pos = i * common_sample_size;
        auto& t_covar = pcovar[i - base_x_positions[j]];
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&t_covar](int pos) { return t_covar[pos]; });
    }

    return true;
}

bool Covar::get_envir_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!get_common_sample_index(sample_ids, keep_index, covar_index)) {
        return false;
    }

    int common_sample_size = covar_index.size();

    std::vector<int> start_col_x;
    start_col_x.push_back(0);
    int expand_col_covar = 0;
    const int num_envir = static_cast<int>(envir_.size());

    for (std::size_t i = 0; i < envir_.size(); i++) {
        expand_col_covar++;
        start_col_x.push_back(expand_col_covar);
    }

    covariates.resize(expand_col_covar * common_sample_size);

    for (int i = 0; i < num_envir; i++) {
        auto& covarp = this->envir_[i];
        int base_pos = i * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }
    return true;
}

void Covar::read_covar(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar, std::vector<std::map<std::string, int>>* labels, std::vector<int>* keep_row_p) {
    read_covar_with_level(filename, sub_list, covar, labels, keep_row_p, -1);
}

void Covar::read_covar_with_level(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar, std::vector<std::map<std::string, int>>* labels, std::vector<int>* keep_row_p, int max_level) {
    std::string err_string = "[" + filename + "].";
    std::ifstream hcovar(filename.c_str());
    if (!hcovar.good()) {
        LOGGER.e(0, "can't read " + err_string);
    }
    std::string line;
    std::getline(hcovar, line);

    std::vector<std::string> line_elements;

    boost::split(line_elements, line, boost::is_any_of("\t "));
    int ncol = line_elements.size();
    boost::replace_all(line_elements[ncol - 1], "\r", "");
    int nkeep = 0;
    int last_keep = 0;
    if (keep_row_p) {
        nkeep = keep_row_p->size();
        last_keep = (*keep_row_p)[nkeep - 1];
    }
    int least_col = 2;
    bool has_covar = false;
    if (covar) {
        least_col = 3;
        has_covar = true;
    }

    last_keep += 2;
    if (ncol < least_col) {
        LOGGER.e(0, "less than " + std::to_string(least_col) + " columns in " + err_string);
    }
    if (last_keep > ncol) {
        LOGGER.e(0, "can't read " + std::to_string(last_keep) + "th column from " + err_string);
    }

    int line_number = 0;
    std::string first_element = line_elements[0];
    boost::to_upper(first_element);
    if (first_element[0] != '#' && first_element != "FID") {
        hcovar.clear();
        hcovar.seekg(0);
        line_number = 0;
    } else {
        line_number = 1;
    }

    std::vector<int> keep_col;
    if (nkeep == 0) {
        keep_col.resize(ncol - 2);
        std::iota(keep_col.begin(), keep_col.end(), 2);
        nkeep = keep_col.size();
    } else {
        keep_col.resize(nkeep);
        std::transform(keep_row_p->begin(), keep_row_p->end(), keep_col.begin(), [](int value) { return ++value; });
    }

    if (has_covar) {
        covar->resize(nkeep);
    } else {
        nkeep = 0;
    }
    bool is_factor = false;
    if (labels) {
        is_factor = true;
        labels->resize(nkeep);
        for (int i = 0; i < nkeep; i++) {
            (*labels)[i]["LABEL_MAX_VALUE"] = -1;
        }
    }

    // A negative max_level keeps the legacy behavior of reading the level
    // cap from the static registration state.
    int n_item = (max_level >= 0) ? max_level : atoi(options_["covar_maxlevel"].c_str());

    while (std::getline(hcovar, line)) {
        line_number++;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int num_elements = static_cast<int>(line_elements.size());
        if (num_elements < last_keep) {
            LOGGER.e(0, "can't read " + std::to_string(last_keep) + "th column of line " + std::to_string(line_number) + " from " + err_string);
        } else if (num_elements != ncol) {
            LOGGER.w(0, "inconsistent column number in line " + std::to_string(line_number) + " from " + err_string);
        }

        bool is_skip = false;
        std::vector<double> covar_temp(nkeep);
        if (has_covar) {

            // get every column in the keep
            for (int col_index = 0; col_index < nkeep; col_index++) {
                std::string element_text = line_elements[keep_col[col_index]];
                boost::to_upper(element_text);
                double element_value;
                if (element_text == "NA" || element_text == "NAN" || element_text == "." || element_text == "-9") {
                    is_skip = true;
                    break;
                }

                if (is_factor) {
                    auto label_p = &(*labels)[col_index];
                    if (label_p->find(element_text) != label_p->end()) {
                        element_value = (*label_p)[element_text];
                    } else { // new factor
                        (*label_p)["LABEL_MAX_VALUE"] += 1;
                        element_value = (*label_p)["LABEL_MAX_VALUE"];
                        if (element_value > n_item) {
                            LOGGER.e(0, "too many levels in covariate #" + std::to_string(col_index + 1) + ". You may fit it as a quantitative covariate using --qcovar.");
                        }
                        (*label_p)[element_text] = element_value;
                    }
                } else {
                    try {
                        element_value = boost::lexical_cast<double>(element_text);
                    } catch (const boost::bad_lexical_cast& e) {
                        LOGGER.e(0, "line " + std::to_string(line_number) + " contains non-numeric values in " + err_string);
                    }
                }
                covar_temp[col_index] = element_value;
            }
        }

        // covar is complete or not
        if (!is_skip) {
            sub_list.push_back(line_elements[0] + "\t" + line_elements[1]);
            for (int i = 0; i < nkeep; i++) {
                (*covar)[i].push_back(covar_temp[i]);
            }
        }
    }
}

// Typed --test-covar diagnostic, matching the reads and prints of the legacy
// register_option block while using only the typed options.
bool Covar::test_covar(const Options& options) {
    if (options.test_covar_file_.empty()) {
        LOGGER.e(0, "no --test-covar parameter found");
    }
    const std::string filename = options.test_covar_file_;
    std::vector<std::string> samples;
    Covar::read_covar_with_level(filename, samples, nullptr, nullptr, nullptr, options.max_level_);
    LOGGER << "template: " << samples.size() << std::endl;

    Covar covar(options);
    std::vector<double> covariates;
    std::vector<uint32_t> sample_index;
    if (!covar.get_covar_x_raw(samples, covariates, sample_index) || sample_index.empty()) {
        LOGGER.w(0, "no covariate data is available for --test-covar.");
        return false;
    }
    LOGGER << "samples " << sample_index.size() << std::endl;
    LOGGER << "X size: " << covariates.size() << std::endl;

    for (std::size_t j = 0; j < covariates.size() / sample_index.size(); j++) {
        for (std::size_t i = 0; i < sample_index.size(); i++) {
            LOGGER << covariates[i + j * sample_index.size()] << " ";
        }
        LOGGER << std::endl;
    }

    if (!covar.get_covar_x(samples, covariates, sample_index) || sample_index.empty()) {
        LOGGER.w(0, "no covariate data is available for --test-covar.");
        return false;
    }
    LOGGER << "samples " << sample_index.size() << std::endl;
    LOGGER << "X size: " << covariates.size() << std::endl;

    for (std::size_t j = 0; j < covariates.size() / sample_index.size(); j++) {
        for (std::size_t i = 0; i < sample_index.size(); i++) {
            LOGGER << covariates[i + j * sample_index.size()] << " ";
        }
        LOGGER << std::endl;
    }
    return true;
}

int Covar::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    add_one_file_option("qcovar", "", "--qcovar", options_in, options_);
    add_one_file_option("covar", "", "--covar", options_in, options_);
    add_one_file_option("rcovar", "", "--rcovar", options_in, options_);
    add_one_file_option("envir", "", "--envir", options_in, options_);

    std::string op = "--covar-maxlevel";
    options_["covar_maxlevel"] = "33";
    if (options_in.find(op) != options_in.end()) {
        auto options_tmp = options_in[op];
        if (options_tmp.size() >= 1) {
            options_["covar_maxlevel"] = options_tmp[0];
        }
    }

    if (options_in.find("--test-covar") != options_in.end()) {
        if (options_in["--test-covar"].empty()) {
            LOGGER.e(0, "no --test-covar parameter found");
        }
        std::string filename = options_in["--test-covar"][0];
        std::vector<std::string> samples;
        Covar::read_covar(filename, samples);
        LOGGER << "template: " << samples.size() << std::endl;

        Covar covar;
        std::vector<double> covariates;
        std::vector<uint32_t> sample_index;
        if (!covar.get_covar_x_raw(samples, covariates, sample_index) || sample_index.empty()) {
            LOGGER.w(0, "no covariate data is available for --test-covar.");
            return 0;
        }
        LOGGER << "samples " << sample_index.size() << std::endl;
        LOGGER << "X size: " << covariates.size() << std::endl;

        for (std::size_t j = 0; j < covariates.size() / sample_index.size(); j++) {
            for (std::size_t i = 0; i < sample_index.size(); i++) {
                LOGGER << covariates[i + j * sample_index.size()] << " ";
            }
            LOGGER << std::endl;
        }

        if (!covar.get_covar_x(samples, covariates, sample_index) || sample_index.empty()) {
            LOGGER.w(0, "no covariate data is available for --test-covar.");
            return 0;
        }
        LOGGER << "samples " << sample_index.size() << std::endl;
        LOGGER << "X size: " << covariates.size() << std::endl;

        for (std::size_t j = 0; j < covariates.size() / sample_index.size(); j++) {
            for (std::size_t i = 0; i < sample_index.size(); i++) {
                LOGGER << covariates[i + j * sample_index.size()] << " ";
            }
            LOGGER << std::endl;
        }
    }

    return 0;
}

void Covar::process_main() {
    LOGGER.e(0, "no main function in covariate yet.");
}
