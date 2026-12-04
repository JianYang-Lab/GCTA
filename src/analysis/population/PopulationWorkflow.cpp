#include "analysis/population/PopulationWorkflow.h"

#include "analysis/population/Population.h"
#include "analysis/reml/REMLDesign.h"

#include "data/individual/GenotypeData.h"

#include <string>
#include <utility>
#include <vector>

PopulationWorkflow::PopulationWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void PopulationWorkflow::run() {
    switch (options_.operation_) {
    case Operation::Paa:
        run_paa();
        break;
    case Operation::Ibc:
        run_ibc();
        break;
    case Operation::Fst:
        run_fst();
        break;
    }
}

void PopulationWorkflow::run_paa() {
    check_autosome();
    if (mu_.empty()) calcu_mu();
    population::PaaInput input{include_, keep_, snp_1_, snp_2_, snp_name_map_, ref_a_, mu_, fid_, pid_};
    population::write_paa(options_.ancestral_allele_file_, input, out_);
}

void PopulationWorkflow::run_ibc() {
    check_autosome();
    if (mu_.empty()) calcu_mu();
    population::IbcInput input{include_, keep_, snp_1_, snp_2_, allele2_, ref_a_, mu_, fid_, pid_};
    population::write_ibc(options_.include_all_, input, out_);
}

void PopulationWorkflow::run_fst() {
    std::vector<std::string> subpopu, subpopu_name;
    read_subpopu(options_.subpopulation_file_, subpopu, subpopu_name);

    EigenMatrix subpopu_matrix = reml_design::coefficient_matrix<EigenMatrix::Scalar>(
        subpopu, "too many subpopulations specified in the file [" + options_.subpopulation_file_ + "].",
        "at least two sub-populations are required.");
    if (mu_.empty()) calcu_mu();
    population::FstInput input{include_, keep_, snp_1_, snp_2_, allele1_, ref_a_, mu_,
                               chr_, snp_name_, bp_, subpopu_matrix, subpopu_name};
    population::write_fst(input, out_);
}
