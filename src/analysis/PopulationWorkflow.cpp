#include "analysis/PopulationWorkflow.h"

#include "analysis/Population.h"
#include "analysis/REMLDesign.h"

#include "data/GenotypeData.h"

#include <string>
#include <utility>
#include <vector>

PopulationWorkflow::PopulationWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void PopulationWorkflow::run() {
    switch (_options.operation) {
    case Operation::Paa:
        runPaa();
        break;
    case Operation::Ibc:
        runIbc();
        break;
    case Operation::Fst:
        runFst();
        break;
    }
}

void PopulationWorkflow::runPaa() {
    check_autosome();
    if (_mu.empty()) calcu_mu();
    Population::PaaInput input{_include, _keep, _snp_1, _snp_2, _snp_name_map, _ref_A, _mu, _fid, _pid};
    Population::writePaa(_options.ancestralAlleleFile, input, _out);
}

void PopulationWorkflow::runIbc() {
    check_autosome();
    if (_mu.empty()) calcu_mu();
    Population::IbcInput input{_include, _keep, _snp_1, _snp_2, _allele2, _ref_A, _mu, _fid, _pid};
    Population::writeIbc(_options.includeAll, input, _out);
}

void PopulationWorkflow::runFst() {
    std::vector<std::string> subpopu, subpopu_name;
    read_subpopu(_options.subpopulationFile, subpopu, subpopu_name);

    eigenMatrix S = REMLDesign::coefficientMatrix<eigenMatrix::Scalar>(
        subpopu, "too many subpopulations specified in the file [" + _options.subpopulationFile + "].",
        "at least two sub-populations are required.");
    if (_mu.empty()) calcu_mu();
    Population::FstInput input{_include, _keep, _snp_1, _snp_2, _allele1, _ref_A, _mu,
                               _chr, _snp_name, _bp, S, subpopu_name};
    Population::writeFst(input, _out);
}
