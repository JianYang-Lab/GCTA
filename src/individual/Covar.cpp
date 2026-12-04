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

#include "individual/Covar.h"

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

std::map<std::string, std::string> Covar::options;

bool common_3vector(std::vector<std::string>** idListP, std::vector<std::vector<double>>** valueP,
                    std::vector<std::string>* target_id, std::vector<std::vector<double>>** targetP) {

    // can't be (*idlist)[0], this get the first element
    std::vector<std::string>& s1 = *(idListP[0]);
    std::vector<std::string>& s2 = *(idListP[1]);
    std::vector<std::string>& s3 = *(idListP[2]);
    std::vector<std::string>& s4 = *(idListP[3]);
    if (s1.size() == 0 || s2.size() == 0) {
        return false;
    }

    std::vector<int> s1_index, s2_index;
    commonIndicesSortedFirst(s1, s2, s1_index, s2_index);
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
        commonIndicesSortedFirst(sample_id, s3, sa_index, s3_index);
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
            commonIndicesSortedFirst(sample_id, s4, sc_index, s4_index);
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

    auto& value1 = *valueP[0];
    auto& value2 = *valueP[1];
    auto& value3 = *valueP[2];
    auto& value4 = *valueP[3];
    auto& targetvalue1 = *targetP[0];
    auto& targetvalue2 = *targetP[1];
    auto& targetvalue3 = *targetP[2];
    auto& targetvalue4 = *targetP[3];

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

Covar::Covar() {
    std::vector<std::string> samples_qcovar, samples_covar, samples_rcovar, samples_envir;
    std::vector<std::vector<double>> qcovar_values, covar_values, rcovar_values, envir_values;

    if (options.find("qcovar") != options.end()) {
        std::string filename = options["qcovar"];
        LOGGER.i(0, "Reading quantitative covariates from [" + filename + "].");
        read_covar(filename, samples_qcovar, &qcovar_values, nullptr, nullptr);
        if (hasDuplicate(samples_qcovar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(qcovar_values.size()) + " covariates of " + std::to_string(samples_qcovar.size()) + " samples to be included.");
    }

    if (options.find("covar") != options.end()) {
        std::string filename = options["covar"];
        LOGGER.i(0, "Reading discrete covariates from [" + filename + "].");
        read_covar(filename, samples_covar, &covar_values, &labels_covar, nullptr);
        if (hasDuplicate(samples_covar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(covar_values.size()) + " covariates of " + std::to_string(samples_covar.size()) + " samples to be included.");
    }

    if (options.find("rcovar") != options.end()) {
        std::string filename = options["rcovar"];
        LOGGER.i(0, "Reading ranked covariates from [" + filename + "].");
        read_covar(filename, samples_rcovar, &rcovar_values, &labels_rcovar, nullptr);
        if (hasDuplicate(samples_rcovar)) {
            LOGGER.e(0, "duplicated FID+IID in the covariate file.");
        }
        LOGGER.i(0, std::to_string(rcovar_values.size()) + " covariates of " + std::to_string(samples_rcovar.size()) + " samples to be included.");
    }

    if (options.find("envir") != options.end()) {
        std::string filename = options["envir"];
        LOGGER.i(0, "Reading environment variable from [" + filename + "].");
        read_covar(filename, samples_envir, &envir_values, nullptr, nullptr);
        if (hasDuplicate(samples_envir)) {
            LOGGER.e(0, "environment variable can't have duplicate FID+IID.");
        }
        LOGGER.i(0, std::to_string(envir_values.size()) + " environment variable of " + std::to_string(samples_envir.size()) + " samples to be included.");
    }

    this->rcovar.resize(rcovar_values.size());
    this->covar.resize(covar_values.size());
    this->qcovar.resize(qcovar_values.size());
    this->envir.resize(envir_values.size());

    int flags_samples = (samples_qcovar.size() != 0) + (samples_covar.size() != 0) * 10 +
                        (samples_rcovar.size() != 0) * 100 + (samples_envir.size() != 0) * 1000;

    std::vector<std::string>* idList[4];
    std::vector<std::vector<double>>* values[4];
    std::vector<std::vector<double>>* targets[4];

    switch (flags_samples) {
    case 0:
        return;
    case 1:
        sample_id = samples_qcovar;
        this->qcovar = qcovar_values;
        return;
    case 10:
        sample_id = samples_covar;
        this->covar = covar_values;
        setCovarMapping(false);
        return;
    case 100:
        sample_id = samples_rcovar;
        this->rcovar = rcovar_values;
        setCovarMapping(true);
        return;
    case 1000:
        sample_id = samples_envir;
        this->envir = envir_values;
        return;
    case 11:
        idList[0] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[2] = &samples_rcovar;
        idList[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[2] = &(this->rcovar);
        targets[3] = &(this->envir);
        break;
    case 101:
        idList[0] = &samples_qcovar;
        idList[2] = &samples_covar;
        idList[1] = &samples_rcovar;
        idList[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[2] = &covar_values;
        values[1] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[2] = &(this->covar);
        targets[1] = &(this->rcovar);
        targets[3] = &(this->envir);
        break;
    case 110:
        idList[2] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[0] = &samples_rcovar;
        idList[3] = &samples_envir;
        values[2] = &qcovar_values;
        values[1] = &covar_values;
        values[0] = &rcovar_values;
        values[3] = &envir_values;
        targets[2] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[0] = &(this->rcovar);
        targets[3] = &(this->envir);
        break;
    case 1001:
        idList[0] = &samples_qcovar;
        idList[2] = &samples_covar;
        idList[3] = &samples_rcovar;
        idList[1] = &samples_envir;
        values[0] = &qcovar_values;
        values[2] = &covar_values;
        values[3] = &rcovar_values;
        values[1] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[2] = &(this->covar);
        targets[3] = &(this->rcovar);
        targets[1] = &(this->envir);
        break;
    case 1010:
        idList[2] = &samples_qcovar;
        idList[0] = &samples_covar;
        idList[3] = &samples_rcovar;
        idList[1] = &samples_envir;
        values[2] = &qcovar_values;
        values[0] = &covar_values;
        values[3] = &rcovar_values;
        values[1] = &envir_values;
        targets[2] = &(this->qcovar);
        targets[0] = &(this->covar);
        targets[3] = &(this->rcovar);
        targets[1] = &(this->envir);
        break;
    case 1100:
        idList[2] = &samples_qcovar;
        idList[3] = &samples_covar;
        idList[0] = &samples_rcovar;
        idList[1] = &samples_envir;
        values[2] = &qcovar_values;
        values[3] = &covar_values;
        values[0] = &rcovar_values;
        values[1] = &envir_values;
        targets[2] = &(this->qcovar);
        targets[3] = &(this->covar);
        targets[0] = &(this->rcovar);
        targets[1] = &(this->envir);
        break;
    case 111:
        idList[0] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[2] = &samples_rcovar;
        idList[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[2] = &(this->rcovar);
        targets[3] = &(this->envir);
        break;
    case 1011:
        idList[0] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[3] = &samples_rcovar;
        idList[2] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[3] = &rcovar_values;
        values[2] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[3] = &(this->rcovar);
        targets[2] = &(this->envir);
        break;
    case 1101:
        idList[0] = &samples_qcovar;
        idList[3] = &samples_covar;
        idList[1] = &samples_rcovar;
        idList[2] = &samples_envir;
        values[0] = &qcovar_values;
        values[3] = &covar_values;
        values[1] = &rcovar_values;
        values[2] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[3] = &(this->covar);
        targets[1] = &(this->rcovar);
        targets[2] = &(this->envir);
        break;
    case 1110:
        idList[3] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[0] = &samples_rcovar;
        idList[2] = &samples_envir;
        values[3] = &qcovar_values;
        values[1] = &covar_values;
        values[0] = &rcovar_values;
        values[2] = &envir_values;
        targets[3] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[0] = &(this->rcovar);
        targets[2] = &(this->envir);
        break;
    case 1111:
        idList[0] = &samples_qcovar;
        idList[1] = &samples_covar;
        idList[2] = &samples_rcovar;
        idList[3] = &samples_envir;
        values[0] = &qcovar_values;
        values[1] = &covar_values;
        values[2] = &rcovar_values;
        values[3] = &envir_values;
        targets[0] = &(this->qcovar);
        targets[1] = &(this->covar);
        targets[2] = &(this->rcovar);
        targets[3] = &(this->envir);
        break;
    default:
        LOGGER.e(0, "unexpected error in the covariate file. Please check.");
    }
    if (common_3vector(idList, values, &sample_id, targets)) {
        LOGGER.i(0, std::to_string(qcovar_values.size()) + " qcovar, " + std::to_string(covar_values.size()) + " covar and " + std::to_string(rcovar_values.size()) + " rcovar to be included.");
        setCovarMapping(false);
        setCovarMapping(true);
    } else {
        LOGGER.e(0, "no covariate to be included.");
    }
    LOGGER.i(0, std::to_string(sample_id.size()) + " common individuals among the covariate files to be included.");
}

bool Covar::setCovarMapping(bool is_rcovar, std::vector<std::vector<std::string>>* map_order) {
    std::string err_string;
    if (is_rcovar) {
        err_string = "can't specify inconsistent or single ranked covariate labels.";
    } else {
        err_string = "can't specify inconsistent or single covariate labels.";
    }
    if (sample_id.size() == 0 || (is_rcovar ? rcovar.size() : covar.size()) == 0) {
        return false;
    }
    if (map_order) {
        if (map_order->size() != covar.size()) {
            LOGGER.e(0, err_string);
            return false;
        }
    }

    int expand_col_covar = 0;
    std::vector<int> start_col_X;
    start_col_X.push_back(0);

    auto* plabels_covar = &this->labels_covar;
    auto* pcovar = &this->covar;
    auto* plabels_covar_mapping = &this->labels_covar_mapping;
    if (is_rcovar) {
        plabels_covar = &this->labels_rcovar;
        pcovar = &this->rcovar;
        plabels_covar_mapping = &this->labels_rcovar_mapping;
    }

    auto& selected_labels = *plabels_covar;
    auto& selected_covar = *pcovar;
    auto& selected_mapping = *plabels_covar_mapping;

    for (auto& label : selected_labels) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_X.push_back(expand_col_covar);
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
            const int numElements = static_cast<int>(elements.size());
            for (int j = 1; j < numElements; j++) {
                std::vector<double> item(elements.size(), 0);
                item[map_item[elements[j]]] = 1.0;
                selected_mapping[start_col_X[i] + j - 1] = item;
            }
        } else {
            int num_elements = elements.size();
            auto* contrast_matrix = new double[num_elements * num_elements];
            if (StatLib::rankContrast(num_elements, contrast_matrix)) {
                for (int j = 1; j < num_elements; j++) {
                    std::vector<double> item(num_elements);
                    int base_index_z = j * num_elements;
                    std::transform(elements.begin(), elements.end(), item.begin(),
                                   [&map_item, contrast_matrix, &base_index_z](std::string element) { return contrast_matrix[base_index_z + map_item[element]]; });

                    selected_mapping[start_col_X[i] + j - 1] = item;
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

bool Covar::getCommonSampleIndex(const std::vector<std::string>& sampleIDs, std::vector<uint32_t>& keep_index, std::vector<uint32_t>& covar_index) {
    if (sampleIDs.size() == 0 || (!hasCovar())) {
        return false;
    }
    commonIndicesSortedFirst(sampleIDs, sample_id, keep_index, covar_index);
    if (keep_index.size() == 0) {
        return false;
    }
    return true;
}

bool Covar::hasCovar() {
    int total_col_covar = qcovar.size() + covar.size() + rcovar.size() + envir.size();
    if (sample_id.size() == 0 || total_col_covar == 0) {
        return false;
    } else {
        return true;
    }
}

bool Covar::hasEnvir() {
    if (sample_id.size() == 0 || envir.size() == 0) {
        return false;
    } else {
        return true;
    }
}

bool Covar::getCovarX(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!getCommonSampleIndex(sampleIDs, keep_index, covar_index)) {
        return false;
    }

    int common_sample_size = covar_index.size();

    std::vector<int> start_col_X;
    start_col_X.push_back(0);
    int expand_col_covar = 0;
    const int numQcovariates = static_cast<int>(qcovar.size());
    const int numCovariates = static_cast<int>(covar.size());
    const int numRcovariates = static_cast<int>(rcovar.size());
    const int numEnvir = static_cast<int>(envir.size());

    for (std::size_t i = 0; i < qcovar.size(); i++) {
        expand_col_covar++;
        start_col_X.push_back(expand_col_covar);
    }

    for (auto& label : labels_covar) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_X.push_back(expand_col_covar);
    }

    for (auto& label : labels_rcovar) {
        expand_col_covar += label["LABEL_MAX_VALUE"];
        start_col_X.push_back(expand_col_covar);
    }

    for (std::size_t i = 0; i < envir.size(); i++) {
        expand_col_covar++;
        start_col_X.push_back(expand_col_covar);
    }

    covariates.resize(expand_col_covar * common_sample_size);

    for (int i = 0; i < numQcovariates; i++) {
        auto& covarp = this->qcovar[i];
        int base_pos = i * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }

    int base_covar = qcovar.size();
    int map_index = 0;
    for (int i = 0; i < numCovariates; i++) {
        auto& covarp = this->covar[i];
        auto& labelp = this->labels_covar[i];
        int base_pos = (start_col_X[base_covar + i]) * common_sample_size;
        for (int j = 0; j < labelp["LABEL_MAX_VALUE"]; j++) {
            auto& cur_table = labels_covar_mapping[map_index];
            std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos + j * common_sample_size, [&cur_table, &covarp](int pos) { return cur_table[(int)covarp[pos]]; });
            map_index++;
        }
    }

    int base_rcovar = qcovar.size() + covar.size();
    int map_rindex = 0;
    for (int i = 0; i < numRcovariates; i++) {
        auto& covarp = this->rcovar[i];
        auto& labelp = this->labels_rcovar[i];
        int base_pos = (start_col_X[base_rcovar + i]) * common_sample_size;
        for (int j = 0; j < labelp["LABEL_MAX_VALUE"]; j++) {
            auto& cur_table = labels_rcovar_mapping[map_rindex];
            std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos + j * common_sample_size, [&cur_table, &covarp](int pos) { return cur_table[(int)covarp[pos]]; });
            map_rindex++;
        }
    }

    int base_envir = qcovar.size() + covar.size() + rcovar.size();
    for (int i = 0; i < numEnvir; i++) {
        auto& covarp = this->envir[i];
        int base_pos = (start_col_X[base_envir + i]) * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }

    return true;
}

bool Covar::getCovarXRaw(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!getCommonSampleIndex(sampleIDs, keep_index, covar_index)) {
        return false;
    }

    uint64_t common_sample_size = covar_index.size();
    uint64_t total_col_covar = qcovar.size() + covar.size() + rcovar.size();
    covariates.resize(total_col_covar * common_sample_size);
    const int numTotalCovariates = static_cast<int>(total_col_covar);

    std::vector<std::vector<double>>* covars[] = {&qcovar, &covar, &rcovar};
    std::vector<uint64_t> base_X_positions = {0, qcovar.size(), qcovar.size() + covar.size()};
    std::vector<uint64_t> look_X_positions = {qcovar.size(), qcovar.size() + covar.size(), total_col_covar};

    #pragma omp parallel for
    for (int i = 0; i < numTotalCovariates; i++) {
        // get which covar
        auto const it = std::lower_bound(look_X_positions.begin(), look_X_positions.end(), i + 1);
        int j = std::distance(look_X_positions.begin(), it);

        auto& pcovar = *covars[j];
        int base_pos = i * common_sample_size;
        auto& t_covar = pcovar[i - base_X_positions[j]];
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&t_covar](int pos) { return t_covar[pos]; });
    }

    return true;
}

bool Covar::getEnvirX(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index) {
    std::vector<uint32_t> covar_index;
    if (!getCommonSampleIndex(sampleIDs, keep_index, covar_index)) {
        return false;
    }

    int common_sample_size = covar_index.size();

    std::vector<int> start_col_X;
    start_col_X.push_back(0);
    int expand_col_covar = 0;
    const int numEnvir = static_cast<int>(envir.size());

    for (std::size_t i = 0; i < envir.size(); i++) {
        expand_col_covar++;
        start_col_X.push_back(expand_col_covar);
    }

    covariates.resize(expand_col_covar * common_sample_size);

    for (int i = 0; i < numEnvir; i++) {
        auto& covarp = this->envir[i];
        int base_pos = i * common_sample_size;
        std::transform(covar_index.begin(), covar_index.end(), covariates.begin() + base_pos,
                       [&covarp](int pos) { return covarp[pos]; });
    }
    return true;
}

void Covar::read_covar(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar, std::vector<std::map<std::string, int>>* labels, std::vector<int>* keep_row_p) {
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

    int n_item = atoi(options["covar_maxlevel"].c_str());

    while (std::getline(hcovar, line)) {
        line_number++;
        boost::split(line_elements, line, boost::is_any_of("\t "));
        boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
        const int numElements = static_cast<int>(line_elements.size());
        if (numElements < last_keep) {
            LOGGER.e(0, "can't read " + std::to_string(last_keep) + "th column of line " + std::to_string(line_number) + " from " + err_string);
        } else if (numElements != ncol) {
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

int Covar::registerOption(std::map<std::string, std::vector<std::string>>& options_in) {
    addOneFileOption("qcovar", "", "--qcovar", options_in, options);
    addOneFileOption("covar", "", "--covar", options_in, options);
    addOneFileOption("rcovar", "", "--rcovar", options_in, options);
    addOneFileOption("envir", "", "--envir", options_in, options);

    std::string op = "--covar-maxlevel";
    options["covar_maxlevel"] = "33";
    if (options_in.find(op) != options_in.end()) {
        auto options_tmp = options_in[op];
        if (options_tmp.size() >= 1) {
            options["covar_maxlevel"] = options_tmp[0];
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
        if (!covar.getCovarXRaw(samples, covariates, sample_index) || sample_index.empty()) {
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

        if (!covar.getCovarX(samples, covariates, sample_index) || sample_index.empty()) {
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

void Covar::processMain() {
    LOGGER.e(0, "no main function in covariate yet.");
}
