#include "analysis/grm/GRMConversion.h"

#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include <string>

void grm_conversion::convert(const std::string& grm_file, bool input_binary,
                             const std::string& output_prefix, bool output_binary) {
    grm_merge::Samples samples;
    const grm_merge::IdFile ids = grm_merge::read_ids(grm_file, true, samples);
    const dense_grm::MatrixData data = dense_grm::read(
        grm_file, static_cast<int>(ids.ids_.size()), input_binary, false, false);

    const dense_grm::Output output{data.matrix_, data.counts_,
                                   samples.family_ids_, samples.individual_ids_, samples.keep_};
    dense_grm::write(output, output_prefix, output_binary);
}
