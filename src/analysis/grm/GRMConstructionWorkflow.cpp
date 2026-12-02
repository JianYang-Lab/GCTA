#include "analysis/grm/GRMConstructionWorkflow.h"

#include "analysis/grm/GRMBuilder.h"

#include "individual/GenotypeData.h"

#include <string>
#include <utility>

GRMConstructionWorkflow::GRMConstructionWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void GRMConstructionWorkflow::run() {
    if (!options_.dominance && options_.xchr) check_chrX();
    else check_autosome();

    bool have_mis = false;
    if (options_.dominance) have_mis = make_XMat_d(geno_);
    else have_mis = make_XMat(geno_);

    eigenVector sd_SNP;
    if (options_.method == 0) {
        if (options_.dominance) std_XMat_d(geno_, sd_SNP, false, true);
        else {
            if (options_.subpopulationFile.empty()) std_XMat(geno_, sd_SNP, options_.xchr, false, true);
            else std_XMat_subpopu(options_.subpopulationFile, geno_, sd_SNP, options_.xchr, false, true);
        }
    } else {
        if (options_.dominance) std_XMat_d(geno_, sd_SNP, false, false);
        else std_XMat(geno_, sd_SNP, options_.xchr, false, false);
    }

    std::string out_buf = out_;
    if (!options_.associationOnly && options_.dominance) out_ += ".d";
    GRMBuilder::Input input{geno_, grm_, grm_N_, include_, keep_, mu_, sd_SNP,
                            options_.dominance, options_.xchr, options_.inbred, options_.outputBinary, options_.method,
                            options_.associationOnly, options_.diagonalF3, have_mis, dosage_flag_, fid_, pid_, out_};
    GRMBuilder::build(input);
    out_ = out_buf;
}
