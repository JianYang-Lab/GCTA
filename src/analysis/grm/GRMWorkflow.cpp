#include "analysis/grm/GRMWorkflow.h"

#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/pca/PCA.h"

#include "data/individual/IdMap.h"
#include "data/individual/formats/AnnotationFile.h"
#include "data/individual/formats/IdList.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct State {
    grm_merge::Samples samples_;
    std::vector<int> sex_;
    Eigen::MatrixXd matrix_;
    Eigen::MatrixXf counts_;
};

// The legacy reader initialized sex only when it also initialized the IDs.
grm_merge::IdFile read_ids(const std::string& grm_file, bool out_id_log, State& state) {
    const bool initialize = state.samples_.id_map_.empty();
    grm_merge::IdFile ids = grm_merge::read_ids(grm_file, out_id_log, state.samples_);
    if (initialize) state.sex_.resize(state.samples_.family_ids_.size());
    return ids;
}

void read_grm_file(const grm_workflow::Options& options, const std::string& grm_file,
                   bool out_id_log, bool dont_read_counts, State& state) {
    const grm_merge::IdFile ids = read_ids(grm_file, out_id_log, state);

    dense_grm::MatrixData data = dense_grm::read(
        grm_file, static_cast<int>(ids.ids_.size()), options.input_binary_, dont_read_counts, false);
    state.matrix_ = std::move(data.matrix_);
    if (!dont_read_counts) state.counts_ = std::move(data.counts_);
}

void merge_grms(const grm_workflow::Options& options, State& state) {
    const std::vector<std::string> grm_files = grm_merge::read_file_list(options.grm_file_, true);

    for (const std::string& grm_file : grm_files) {
        const grm_merge::IdFile ids = read_ids(grm_file, false, state);
        keep_id_map(ids.ids_, state.samples_.id_map_, state.samples_.keep_);
    }
    std::vector<std::string> common_ids;
    for (std::size_t i = 0; i < state.samples_.keep_.size(); i++) {
        common_ids.push_back(state.samples_.family_ids_[state.samples_.keep_[i]] + ":" +
                             state.samples_.individual_ids_[state.samples_.keep_[i]]);
    }
    const auto count = static_cast<int>(common_ids.size());
    if (count == 0) LOGGER.e(0, "no individual is in common among the GRM files.");
    else LOGGER << count << " individuals in common in the GRM files." << std::endl;

    std::vector<grm_merge::Source> sources;
    sources.reserve(grm_files.size());
    for (std::size_t file_index = 0; file_index < grm_files.size(); file_index++) {
        LOGGER << "Reading the GRM from the " << file_index + 1 << "th file ..." << std::endl;
        const grm_merge::IdFile ids = read_ids(grm_files[file_index], true, state);
        dense_grm::MatrixData data = dense_grm::read(
            grm_files[file_index], static_cast<int>(ids.ids_.size()), options.input_binary_, false, false);
        sources.push_back({ids.ids_, std::move(data)});
    }

    dense_grm::MatrixData merged = grm_merge::merge(sources, common_ids);
    state.matrix_ = std::move(merged.matrix_);
    state.counts_ = std::move(merged.counts_);

    // The merged matrix is in common-ID order. Move the sample table and the
    // sex codes into the same coordinates, so that the keep, remove, cutoff,
    // sex and adjustment steps index it through keep_.
    grm_merge::Samples common_samples;
    std::vector<int> common_sex;
    for (std::size_t i = 0; i < state.samples_.keep_.size(); i++) {
        const int position = state.samples_.keep_[i];
        common_samples.family_ids_.push_back(state.samples_.family_ids_[position]);
        common_samples.individual_ids_.push_back(state.samples_.individual_ids_[position]);
        common_samples.keep_.push_back(static_cast<int>(i));
        common_samples.id_map_.emplace(common_ids[i], static_cast<int>(i));
        common_sex.push_back(state.sex_[position]);
    }
    state.samples_ = std::move(common_samples);
    state.sex_ = std::move(common_sex);
}

std::vector<std::string> read_individual_list(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = id_list::read_individual_list(input);
    input.close();
    return ids;
}

void keep_individuals(const std::string& filename, State& state) {
    const std::vector<std::string> ids = read_individual_list(filename);
    keep_id_map(ids, state.samples_.id_map_, state.samples_.keep_);
    LOGGER << state.samples_.keep_.size() << " individuals are kept from [" + filename + "]." << std::endl;
}

void remove_individuals(const std::string& filename, State& state) {
    const std::vector<std::string> ids = read_individual_list(filename);
    const auto previous = static_cast<int>(state.samples_.keep_.size());
    remove_id_map(ids, state.samples_.id_map_, state.samples_.keep_);
    LOGGER << previous - static_cast<int>(state.samples_.keep_.size())
           << " individuals are removed from [" + filename + "] and there are "
           << state.samples_.keep_.size() << " individuals remaining." << std::endl;
}

void prune_correlated_samples(double cutoff, State& state) {
    LOGGER << "Pruning the GRM with a cutoff of " << cutoff << " ..." << std::endl;
    const std::vector<std::string> removed = grm_manipulation::correlated_samples(
        state.matrix_, state.samples_.keep_, state.samples_.family_ids_,
        state.samples_.individual_ids_, cutoff);
    remove_id_map(removed, state.samples_.id_map_, state.samples_.keep_);
    LOGGER << "After pruning the GRM, there are " << state.samples_.keep_.size()
           << " individuals (" << removed.size() << " individuals removed)." << std::endl;
}

void update_sex(const std::string& filename, State& state) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading sex information from [" + filename + "]." << std::endl;
    const int updated = annotation_file::read_sex_codes(
        input, state.samples_.id_map_, state.samples_.keep_,
        static_cast<int>(state.samples_.family_ids_.size()), state.sex_, filename);
    input.close();
    LOGGER << "Sex information for " << updated
           << " individuals are update from [" + filename + "]." << std::endl;
}

void adjust_grm(double factor, State& state) {
    LOGGER << "Adjusting the GRM for sampling errors ..." << std::endl;
    grm_manipulation::adjust(state.matrix_, state.counts_, state.samples_.keep_, factor);
}

void dosage_compensate(int mode, State& state) {
    LOGGER << "Parameterizing the GRM under the assumption of ";
    if (mode == 1) LOGGER << "full dosage compensation ..." << std::endl;
    else if (mode == 0) LOGGER << "no dosage compensation ..." << std::endl;
    grm_manipulation::dosage_compensate(state.matrix_, state.samples_.keep_, state.sex_, mode);
}

void manipulate(const grm_workflow::Options& options, bool dont_read_counts, State& state) {
    if (options.multi_grm_) merge_grms(options, state);
    else read_grm_file(options, options.grm_file_, true, dont_read_counts, state);

    if (!options.keep_file_.empty()) keep_individuals(options.keep_file_, state);
    if (!options.remove_file_.empty()) remove_individuals(options.remove_file_, state);
    if (options.cutoff_ > -1.0) prune_correlated_samples(options.cutoff_, state);
    if (!options.sex_file_.empty()) update_sex(options.sex_file_, state);
    if (options.adjustment_factor_ > -1.0) adjust_grm(options.adjustment_factor_, state);
    if (options.dosage_compensation_ > -1) dosage_compensate(options.dosage_compensation_, state);
    if (options.cutoff_ > -1.0 || !options.keep_file_.empty() || !options.remove_file_.empty()) {
        grm_manipulation::subset(state.matrix_, state.samples_.keep_);
        if (!dont_read_counts) grm_manipulation::subset(state.counts_, state.samples_.keep_);
    }
}

void write_grm(const grm_workflow::Options& options, const State& state) {
    const dense_grm::Output output{state.matrix_, state.counts_, state.samples_.family_ids_,
                                   state.samples_.individual_ids_, state.samples_.keep_};
    dense_grm::write(output, options.output_prefix_, options.output_binary_);
}

void prune_big_k(const grm_workflow::Options& options, State& state) {
    // A binary single GRM can be pruned while it streams: keep is ascending,
    // so each output row comes from the matching input row. A gzip source and
    // an output prefix equal to the input prefix (which must read everything
    // before it truncates the input) keep the whole-matrix path.
    if (options.input_binary_ && options.output_binary_ && !options.multi_grm_ &&
        options.grm_file_ != options.output_prefix_) {
        read_ids(options.grm_file_, true, state);
        if (!options.keep_file_.empty()) keep_individuals(options.keep_file_, state);
        if (!options.remove_file_.empty()) remove_individuals(options.remove_file_, state);
        dense_grm::prune_binary(options.grm_file_, options.output_prefix_, state.samples_.family_ids_,
                                state.samples_.individual_ids_, state.samples_.keep_,
                                options.big_k_threshold_);
        return;
    }
    read_grm_file(options, options.grm_file_, true, false, state);
    if (!options.keep_file_.empty()) keep_individuals(options.keep_file_, state);
    if (!options.remove_file_.empty()) remove_individuals(options.remove_file_, state);
    grm_pruning::apply(state.matrix_, state.counts_, state.samples_.keep_, options.big_k_threshold_,
                       !options.keep_file_.empty() || !options.remove_file_.empty());
    write_grm(options, state);
}

void run_pca(const grm_workflow::Options& options, State& state) {
    manipulate(options, true, state);
    state.counts_.resize(0, 0);
    pca::write(state.matrix_, state.samples_.family_ids_, state.samples_.individual_ids_,
               state.samples_.keep_, options.output_prefix_, options.pc_count_, options.execution_context_);
}

} // namespace

void grm_workflow::run(const Options& options) {
    State state;
    switch (options.operation_) {
    case Operation::Write:
        manipulate(options, false, state);
        write_grm(options, state);
        break;
    case Operation::PruneBigK:
        prune_big_k(options, state);
        break;
    case Operation::Pca:
        run_pca(options, state);
        break;
    }
}
