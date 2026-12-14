#include "analysis/he/HEAnalysis.h"

#include "analysis/grm/GRMMerge.h"
#include "analysis/he/HEBivariate.h"
#include "analysis/he/HERegression.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "data/individual/IdMap.h"
#include "data/individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct GrmFiles {
    std::vector<std::string> ids_;
    int individuals_ = 0;
    std::vector<std::unique_ptr<std::ifstream>> streams_;
};

// Mirrors the legacy GRM staging: IDs come from every component in list order,
// sample maps are initialized from the first component, and only the last
// component's ID list narrows the keep set.
GrmFiles open_grm_files(const he_analysis::Options& options, grm_merge::Samples& samples) {
    std::vector<std::string> prefixes;
    if (options.multi_grm_) prefixes = grm_merge::read_file_list(options.grm_file_, false);
    else prefixes.push_back(options.grm_file_);

    GrmFiles files;
    he_regression::GrmInputs inputs = he_regression::open_grm_inputs(
        prefixes, files.ids_,
        [&samples](const std::string& prefix, std::vector<std::string>& ids) {
            grm_merge::IdFile current = grm_merge::read_ids(prefix, true, samples);
            ids = std::move(current.ids_);
            return static_cast<int>(ids.size());
        });
    files.individuals_ = inputs.individuals_;
    files.streams_ = std::move(inputs.streams_);
    return files;
}

// The legacy phenotype reader replaced an empty sample map with the phenotype
// rows, so an empty GRM intersection must fall back to the same order.
void adopt_phenotypes(grm_merge::Samples& samples,
                      const reml_input::Phenotypes& phenotypes) {
    if (!samples.id_map_.empty()) return;

    samples.family_ids_ = phenotypes.family_ids_;
    samples.individual_ids_ = phenotypes.individual_ids_;
    samples.keep_.resize(samples.family_ids_.size());
    samples.id_map_.clear();
    int previous = 0;
    const int num_family_ids = static_cast<int>(samples.family_ids_.size());
    for (int i = 0; i < num_family_ids; i++) {
        samples.keep_[i] = i;
        samples.id_map_.insert(std::pair<std::string, int>(
            samples.family_ids_[i] + ":" + samples.individual_ids_[i], i));
        if (previous == static_cast<int>(samples.id_map_.size())) {
            LOGGER.e(0, "Duplicate individual ID found: \"" + samples.family_ids_[i] +
                            "\t" + samples.individual_ids_[i] + "\".");
        }
        previous = samples.id_map_.size();
    }
}

std::vector<std::string> read_individual_ids(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = id_list::read_individual_list(input);
    input.close();
    return ids;
}

void filter_samples(const he_analysis::Options& options, grm_merge::Samples& samples) {
    if (!options.keep_file_.empty()) {
        const std::vector<std::string> ids = read_individual_ids(options.keep_file_);
        keep_id_map(ids, samples.id_map_, samples.keep_);
        LOGGER << samples.keep_.size() << " individuals are kept from ["
               << options.keep_file_ << "]." << std::endl;
    }
    if (!options.remove_file_.empty()) {
        const std::vector<std::string> ids = read_individual_ids(options.remove_file_);
        const std::size_t previous = samples.keep_.size();
        remove_id_map(ids, samples.id_map_, samples.keep_);
        LOGGER << previous - samples.keep_.size() << " individuals are removed from ["
               << options.remove_file_ << "] and there are " << samples.keep_.size()
               << " individuals remaining." << std::endl;
    }
}

void require_samples(const grm_merge::Samples& samples) {
    const std::size_t count = samples.keep_.size();
    if (count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << count << " individuals are in common in these files." << std::endl;
}

// Serves the values of one GRM stream a block at a time. The regression asks
// for one value per pair, and one stream call per value spent more time in
// the stream bookkeeping than in the regression itself. A read past the end
// of the file keeps returning the last value, which is what the per-value
// read left in its variable when it failed.
struct GrmValueBlock {
    float next(std::ifstream& stream) {
        if (position_ == filled_) refill(stream);
        if (position_ == filled_) return last_;
        last_ = values_[position_++];
        return last_;
    }

    const float* read_row(std::ifstream& stream, float* dest, int count) {
        // Fast path: when the whole row already lives in the buffered block,
        // hand back a direct slice with zero copy.
        if (position_ + static_cast<std::size_t>(count) <= filled_) {
            const float* row = values_.data() + position_;
            position_ += static_cast<std::size_t>(count);
            if (count > 0) last_ = row[count - 1];
            return row;
        }
        int written = 0;
        while (written < count) {
            if (position_ == filled_) refill(stream);
            if (position_ == filled_) break;
            const std::size_t available = filled_ - position_;
            const std::size_t take = std::min(available, static_cast<std::size_t>(count - written));
            std::copy(values_.data() + position_, values_.data() + position_ + take, dest + written);
            last_ = dest[written + static_cast<int>(take) - 1];
            position_ += take;
            written += static_cast<int>(take);
        }
        // Only a short file reaches this tail, which repeats the last value
        // exactly as the per-value read did.
        for (; written < count; written++) dest[written] = next(stream);
        return dest;
    }

    void refill(std::ifstream& stream) {
        stream.read(reinterpret_cast<char*>(values_.data()),
                    static_cast<std::streamsize>(values_.size() * sizeof(float)));
        filled_ = static_cast<std::size_t>(stream.gcount() / sizeof(float));
        position_ = 0;
    }

    std::vector<float> values_ = std::vector<float>(1 << 16);
    std::size_t position_ = 0;
    std::size_t filled_ = 0;
    float last_ = 0.0f;
};

std::vector<he_regression::Reader> make_readers(
    const std::vector<std::unique_ptr<std::ifstream>>& streams) {
    std::vector<he_regression::Reader> readers;
    for (const std::unique_ptr<std::ifstream>& stream : streams) {
        readers.emplace_back(
            [stream = stream.get(), block = GrmValueBlock()]() mutable { return block.next(*stream); });
    }
    return readers;
}

std::vector<he_regression::RowReader> make_row_readers(
    const std::vector<std::unique_ptr<std::ifstream>>& streams) {
    std::vector<he_regression::RowReader> row_readers;
    for (const std::unique_ptr<std::ifstream>& stream : streams) {
        row_readers.emplace_back([stream = stream.get(), block = GrmValueBlock()](float* dest, int count) mutable {
            return block.read_row(*stream, dest, count);
        });
    }
    return row_readers;
}

template <typename Scalar>
void run_univariate_impl(const he_analysis::Options& options) {
    grm_merge::Samples samples;
    const GrmFiles grm = open_grm_files(options, samples);
    keep_id_map(grm.ids_, samples.id_map_, samples.keep_);

    const reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options.phenotype_file_, options.selected_trait_);
    adopt_phenotypes(samples, phenotypes);
    keep_id_map(phenotypes.rows_.ids_, samples.id_map_, samples.keep_);

    filter_samples(options, samples);
    require_samples(samples);

    reml_sample_layout::Layout<Scalar> layout = reml_sample_layout::align_phenotype<Scalar>(
        samples.family_ids_, samples.individual_ids_, samples.keep_,
        phenotypes.rows_.ids_, phenotypes.rows_.values_, options.selected_trait_);
    std::vector<std::string> common_ids = std::move(layout.ids_);
    he_regression::Vector<Scalar> phenotype = std::move(layout.phenotype_);

    std::vector<int> grm_keep;
    lookup_indices(common_ids, grm.ids_, grm_keep);

    const std::vector<he_regression::Reader> readers = make_readers(grm.streams_);
    const std::vector<he_regression::RowReader> row_readers = make_row_readers(grm.streams_);
    const he_regression::Finalize close_inputs = [&grm]() {
        for (const std::unique_ptr<std::ifstream>& stream : grm.streams_) stream->close();
    };
    const he_regression::Input<Scalar> input{
        phenotype, grm_keep, grm.individuals_, readers, close_inputs, options.output_prefix_, row_readers};
    he_regression::run(input);
}

template <typename Scalar>
void run_bivariate_impl(const he_analysis::Options& options) {
    grm_merge::Samples samples;
    const GrmFiles grm = open_grm_files(options, samples);
    keep_id_map(grm.ids_, samples.id_map_, samples.keep_);

    const reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options.phenotype_file_, options.selected_trait_,
        std::optional<int>(options.second_trait_));
    adopt_phenotypes(samples, phenotypes);
    keep_id_map(phenotypes.rows_.ids_, samples.id_map_, samples.keep_);

    filter_samples(options, samples);
    require_samples(samples);

    std::vector<std::string> common_ids;
    common_ids.reserve(samples.keep_.size());
    for (std::size_t i = 0; i < samples.keep_.size(); i++) {
        const int row = samples.keep_[i];
        common_ids.push_back(samples.family_ids_[row] + ":" + samples.individual_ids_[row]);
    }

    he_bivariate::Layout<Scalar> layout = he_bivariate::align_phenotypes<Scalar>(
        common_ids, phenotypes.rows_.ids_, phenotypes.rows_.values_,
        options.selected_trait_, options.second_trait_, grm.ids_);

    const std::vector<he_regression::Reader> readers = make_readers(grm.streams_);
    const he_regression::Finalize close_inputs = [&grm]() {
        for (const std::unique_ptr<std::ifstream>& stream : grm.streams_) stream->close();
    };
    const he_bivariate::Input<Scalar> input{
        layout.first_phenotype_, layout.second_phenotype_, layout.first_grm_keep_,
        layout.second_grm_keep_, grm.individuals_, readers, close_inputs,
        options.output_prefix_};
    he_bivariate::run(input);
}

} // namespace

void he_analysis::run_univariate(const Options& options) {
    run_univariate_impl<double>(options);
}

void he_analysis::run_bivariate(const Options& options) {
    run_bivariate_impl<double>(options);
}
