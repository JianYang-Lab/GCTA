#include "analysis/SNPBLUPWorkflow.h"

#include "analysis/SNPBLUP.h"

#include "data/GenotypeData.h"

#include <utility>

SNPBLUPWorkflow::SNPBLUPWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void SNPBLUPWorkflow::run() {
    check_autosome();
    if (_mu.empty()) calcu_mu();

    SNPBLUP::Input input{_include, _keep, _mu};
    eigenMatrix b_SNP;
    if (_options.operation == Operation::HardCalls) {
        b_SNP = SNPBLUP::hardCalls(input, _snp_1, _snp_2, _allele1, _ref_A, _varcmp_Py);
    } else {
        b_SNP = SNPBLUP::dosage(input, _geno_dose, _varcmp_Py);
    }
    SNPBLUP::write(b_SNP, _include, _snp_name, _ref_A, _out);
}
