#include "analysis/reml/SNPBLUPWorkflow.h"

#include "analysis/reml/SNPBLUP.h"

#include "data/individual/GenotypeData.h"

#include <utility>

SNPBLUPWorkflow::SNPBLUPWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void SNPBLUPWorkflow::run() {
    check_autosome();
    if (mu_.empty()) calcu_mu();

    snp_blup::Input input{include_, keep_, mu_};
    EigenMatrix b_snp;
    if (options_.operation_ == Operation::HardCalls) {
        b_snp = snp_blup::hard_calls(input, snp_1_, snp_2_, allele1_, ref_a_, varcmp_py_);
    } else {
        b_snp = snp_blup::dosage(input, geno_dose_, varcmp_py_);
    }
    snp_blup::write(b_snp, include_, snp_name_, ref_a_, out_);
}
