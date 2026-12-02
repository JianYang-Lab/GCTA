#include "analysis/grm/GRMConversion.h"

#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include <string>

void GRMConversion::convert(const std::string& grmFile, bool inputBinary,
                            const std::string& outputPrefix, bool outputBinary) {
    GRMMerge::Samples samples;
    const GRMMerge::IdFile ids = GRMMerge::readIds(grmFile, true, samples);
    const DenseGRM::MatrixData data = DenseGRM::read(
        grmFile, static_cast<int>(ids.ids.size()), inputBinary, false, false);

    const DenseGRM::Output output{data.matrix, data.counts,
                                  samples.familyIds, samples.individualIds, samples.keep};
    DenseGRM::write(output, outputPrefix, outputBinary);
}
