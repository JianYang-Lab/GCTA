#include "analysis/population/PopulationWorkflow.h"

#include "analysis/population/Population.h"
#include "analysis/reml/REMLDesign.h"

#include "individual/GenotypeData.h"

#include <string>
#include <utility>
#include <vector>

PopulationWorkflow::PopulationWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void PopulationWorkflow::run() {
    switch (options_.operation) {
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
    if (mu_.empty()) calcu_mu();
    Population::PaaInput input{include_, keep_, snp_1_, snp_2_, snp_name_map_, ref_a_, mu_, fid_, pid_};
    Population::writePaa(options_.ancestralAlleleFile, input, out_);
}

void PopulationWorkflow::runIbc() {
    check_autosome();
    if (mu_.empty()) calcu_mu();
    Population::IbcInput input{include_, keep_, snp_1_, snp_2_, allele2_, ref_a_, mu_, fid_, pid_};
    Population::writeIbc(options_.includeAll, input, out_);
}

void PopulationWorkflow::runFst() {
    std::vector<std::string> subpopu, subpopu_name;
    read_subpopu(options_.subpopulationFile, subpopu, subpopu_name);

    eigenMatrix subpopu_matrix = REMLDesign::coefficientMatrix<eigenMatrix::Scalar>(
        subpopu, "too many subpopulations specified in the file [" + options_.subpopulationFile + "].",
        "at least two sub-populations are required.");
    if (mu_.empty()) calcu_mu();
    Population::FstInput input{include_, keep_, snp_1_, snp_2_, allele1_, ref_a_, mu_,
                               chr_, snp_name_, bp_, subpopu_matrix, subpopu_name};
    Population::writeFst(input, out_);
}
