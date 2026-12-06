#include "analysis/grm/GRMConstructionWorkflow.h"

#include "analysis/grm/GRMBuilder.h"

#include "data/individual/GenotypeData.h"

#include "linalg/ExecutionContext.hpp"

#include <string>
#include <utility>

GRMConstructionWorkflow::GRMConstructionWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void GRMConstructionWorkflow::run() {
    if (!options_.dominance_ && options_.xchr_) check_chr_x();
    else check_autosome();

    bool have_mis = false;
    if (options_.dominance_) have_mis = make_x_mat_d(geno_);
    else have_mis = make_x_mat(geno_);

    EigenVector sd_snp;
    if (options_.method_ == 0) {
        if (options_.dominance_) std_x_mat_d(geno_, sd_snp, false, true);
        else {
            if (options_.subpopulation_file_.empty()) std_x_mat(geno_, sd_snp, options_.xchr_, false, true);
            else std_x_mat_subpopu(options_.subpopulation_file_, geno_, sd_snp, options_.xchr_, false, true);
        }
    } else {
        if (options_.dominance_) std_x_mat_d(geno_, sd_snp, false, false);
        else std_x_mat(geno_, sd_snp, options_.xchr_, false, false);
    }

    std::string out_buf = out_;
    if (!options_.association_only_ && options_.dominance_) out_ += ".d";
    grm_builder::Input input{geno_, grm_, grm_n_, include_, keep_, mu_, sd_snp,
                             options_.dominance_, options_.xchr_, options_.inbred_, options_.output_binary_, options_.method_,
                             options_.association_only_, options_.diagonal_f3_, have_mis, dosage_flag_, fid_, pid_, out_};
    const gcta_linalg::ExecutionContext context;
    grm_builder::build(context, input);
    out_ = out_buf;
}
