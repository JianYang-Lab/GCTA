#include "analysis/reml/SNPBLUPWorkflow.h"

#include "analysis/reml/SNPBLUP.h"

#include "individual/GenotypeData.h"

#include <utility>

SNPBLUPWorkflow::SNPBLUPWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void SNPBLUPWorkflow::run() {
    check_autosome();
    if (mu_.empty()) calcu_mu();

    SNPBLUP::Input input{include_, keep_, mu_};
    eigenMatrix b_SNP;
    if (options_.operation == Operation::HardCalls) {
        b_SNP = SNPBLUP::hardCalls(input, snp_1_, snp_2_, allele1_, ref_A_, varcmp_Py_);
    } else {
        b_SNP = SNPBLUP::dosage(input, geno_dose_, varcmp_Py_);
    }
    SNPBLUP::write(b_SNP, include_, snp_name_, ref_A_, out_);
}
