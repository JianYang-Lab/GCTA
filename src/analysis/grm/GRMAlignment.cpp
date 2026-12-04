#include "analysis/grm/GRMAlignment.h"

#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include "data/individual/IdMap.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <ostream>
#include <string>
#include <utility>
#include <vector>

template <typename Scalar>
grm_alignment::Matrix<Scalar> grm_alignment::copy_matrix(const Matrix<Scalar>& source, const std::vector<int>& kp) {
    const unsigned long num_indi = kp.size();
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(num_indi, num_indi);
    #pragma omp parallel for private(j)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source(kp[i], kp[j]);
        }
    }
    return result;
}

template <typename Scalar>
grm_alignment::Matrix<Scalar> grm_alignment::align_matrix(const Matrix<Scalar>& source, const std::vector<int>& kp) {
    const unsigned long num_indi = kp.size();
    unsigned long j = 0, k = 0;
    Matrix<Scalar> result(num_indi, num_indi);
    #pragma omp parallel for private(k)
    for (j = 0; j < num_indi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) result(k, j) = result(j, k) = source(kp[j], kp[k]);
            else result(k, j) = result(j, k) = source(kp[k], kp[j]);
        }
    }
    return result;
}

void grm_alignment::align(const std::string& grm_list_file, bool binary) {
    const std::vector<std::string> grm_files = grm_merge::read_file_list(grm_list_file, true);

    grm_merge::Samples samples;
    for (const std::string& grm_file : grm_files) {
        const grm_merge::IdFile ids = grm_merge::read_ids(grm_file, false, samples);
        keep_id_map(ids.ids_, samples.id_map_, samples.keep_);
    }
    if (samples.keep_.empty()) LOGGER.e(0, "no individual is in common among the GRM files.");
    LOGGER << samples.keep_.size() << " individuals are in common among the GRM files." << std::endl;

    std::vector<Source> sources;
    sources.reserve(grm_files.size());
    for (std::size_t file_index = 0; file_index < grm_files.size(); file_index++) {
        LOGGER << "Reading the GRM from the " << file_index + 1 << "th file ..." << std::endl;
        const grm_merge::IdFile ids = grm_merge::read_ids(grm_files[file_index], true, samples);
        dense_grm::MatrixData data = dense_grm::read(
            grm_files[file_index], static_cast<int>(ids.ids_.size()), binary, false, false);
        sources.push_back({grm_files[file_index], ids.ids_, std::move(data)});
    }
    grm_alignment::write(sources, samples.family_ids_, samples.individual_ids_, samples.keep_);
}

std::vector<dense_grm::MatrixData> grm_alignment::write(
    const std::vector<Source>& sources,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep) {
    std::vector<std::string> common_ids;
    std::vector<std::string> common_family_ids;
    std::vector<std::string> common_individual_ids;
    std::vector<int> output_keep(keep.size());
    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        common_ids.push_back(family_ids[keep[i]] + ":" + individual_ids[keep[i]]);
        common_family_ids.push_back(family_ids[keep[i]]);
        common_individual_ids.push_back(individual_ids[keep[i]]);
        output_keep[i] = i;
    }

    std::vector<dense_grm::MatrixData> aligned;
    aligned.reserve(sources.size());
    for (const auto& source : sources) {
        std::vector<int> indices;
        lookup_indices(common_ids, source.ids_, indices);
        const int count = common_ids.size();
        dense_grm::MatrixData current;
        current.matrix_ = Eigen::MatrixXd::Zero(count, count);
        current.counts_ = Eigen::MatrixXf::Zero(count, count);
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (indices[i] >= indices[j]) {
                    current.matrix_(i, j) = source.data_.matrix_(indices[i], indices[j]) *
                                            source.data_.counts_(indices[i], indices[j]);
                    current.counts_(i, j) = source.data_.counts_(indices[i], indices[j]);
                } else {
                    current.matrix_(i, j) = source.data_.matrix_(indices[j], indices[i]) *
                                            source.data_.counts_(indices[j], indices[i]);
                    current.counts_(i, j) = source.data_.counts_(indices[j], indices[i]);
                }
            }
        }
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (current.counts_(i, j) == 0) current.matrix_(i, j) = 0;
                else current.matrix_(i, j) = current.matrix_(i, j) / current.counts_(i, j);
                current.counts_(i, j) = current.counts_(i, j);
            }
        }

        dense_grm::Output output{current.matrix_, current.counts_,
                                 common_family_ids, common_individual_ids, output_keep};
        dense_grm::write(output, source.prefix_ + ".aligned", true);
        aligned.push_back(std::move(current));
    }
    LOGGER << "\n"
           << sources.size() << " GRMs have been aligned." << std::endl;
    return aligned;
}

template grm_alignment::Matrix<float> grm_alignment::copy_matrix<float>(const Matrix<float>&, const std::vector<int>&);
template grm_alignment::Matrix<double> grm_alignment::copy_matrix<double>(const Matrix<double>&, const std::vector<int>&);
template grm_alignment::Matrix<float> grm_alignment::align_matrix<float>(const Matrix<float>&, const std::vector<int>&);
template grm_alignment::Matrix<double> grm_alignment::align_matrix<double>(const Matrix<double>&, const std::vector<int>&);
