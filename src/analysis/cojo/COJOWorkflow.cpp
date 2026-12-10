#include "analysis/cojo/COJOWorkflow.h"

#include "analysis/cojo/COJO.h"
#include "analysis/cojo/SBLUP.h"

#include "infra/Logger.h"

#include <cmath>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

COJOWorkflow::COJOWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void COJOWorkflow::run() {
    switch (options_.operation_) {
    case Operation::Select:
        run_massoc_slct();
        break;
    case Operation::Conditional:
        run_massoc_cond();
        break;
    case Operation::Sblup:
        run_massoc_sblup();
        break;
    }
}

void COJOWorkflow::run_massoc_slct() {
    actual_geno_ = options_.actual_genotypes_;
    window_size_ = options_.window_size_;
    p_cutoff_ = options_.p_cutoff_;
    collinear_ = options_.collinearity_;
    snpnum_backward_ = 0;
    snpnum_collinear_ = 0;
    init_summary_statistics(options_.summary_file_, options_.genomic_control_, options_.genomic_control_value_, options_.frequency_threshold_, actual_geno_, statistics_);
    int64_t top_snps = options_.top_snps_;
    if (top_snps < 0) top_snps = 1e10;
    else {
        p_cutoff_ = 0.5;
        LOGGER << "The threshold p-value has been set to 0.5 because of the --top-snps option." << std::endl;
    }
    int i = 0, j = 0;
    std::vector<int> slct, remain;
    EigenVector conditional_beta, conditional_se, conditional_p;
    LOGGER << std::endl;
    if (!options_.joint_only_ && options_.selection_algorithm_ < 2) {
        LOGGER << "Performing " << ((options_.selection_algorithm_ == 0) ? "stepwise" : "forward") << " model selection on " << include_.size() << " SNPs to select association signals ... (p cutoff = " << p_cutoff_ << "; ";
        LOGGER << "collinearity cutoff = " << collinear_ << ")" << std::endl;
        if (!actual_geno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;
        stepwise_slct(slct, remain, conditional_beta, conditional_se, conditional_p, options_.selection_algorithm_, top_snps);
        if (slct.empty()) {
            LOGGER << "No SNPs have been selected." << std::endl;
            return;
        }
    } else { // mld_slct_alg = 2 for backward selection
        const int num_include = static_cast<int>(include_.size());
        for (i = 0; i < num_include; i++) slct.push_back(i);
        if (options_.selection_algorithm_ == 2) {
            LOGGER << "Performing backward selection on " << include_.size() << " SNPs at threshold p-value = " << p_cutoff_ << " ..." << std::endl;
            slct_stay(slct, conditional_beta, conditional_se, conditional_p);
        }
    }

    // joint analysis
    EigenVector joint_beta, joint_se, joint_p;
    LOGGER << "Performing joint analysis on all the " << slct.size();
    if (options_.joint_only_) LOGGER << " SNPs ..." << std::endl;
    else LOGGER << " selected signals ..." << std::endl;
    if (slct.size() >= keep_.size()) LOGGER.e(0, "too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size.");
    massoc_joint(slct, joint_beta, joint_se, joint_p);
    EigenMatrix rval(slct.size(), slct.size());
    ld_rval(slct, rval);
    if (actual_geno_) LOGGER << "Residual variance = " << statistics_.residual_variance_ << std::endl;
    massoc_slct_output(options_.joint_only_, slct, joint_beta, joint_se, joint_p, rval);

    // output conditional results
    if (!options_.joint_only_ && options_.selection_algorithm_ != 2) {
        const int num_remain = static_cast<int>(remain.size());
        if (conditional_p.size() != num_remain) {
            massoc_cond(slct, remain, conditional_beta, conditional_se, conditional_p);
        }
        massoc_cond_output(remain, conditional_beta, conditional_se, conditional_p);
        LOGGER << "(" << snpnum_backward_ << " SNPs eliminated by backward selection and " << snpnum_collinear_ << " SNPs filtered by collinearity test are not included in the output)" << std::endl;
    }
}

void COJOWorkflow::run_massoc_cond() {
    actual_geno_ = options_.actual_genotypes_;
    window_size_ = options_.window_size_;
    collinear_ = options_.collinearity_;
    init_summary_statistics(options_.summary_file_, options_.genomic_control_, options_.genomic_control_value_, options_.frequency_threshold_, actual_geno_, statistics_);
    std::vector<int> pgiven, remain;
    read_fixed_snp(options_.given_snplist_file_, "given SNPs", pgiven, remain);

    EigenVector conditional_beta, conditional_se, conditional_p;
    LOGGER << "Performing single-SNP association analysis conditional on the " << pgiven.size() << " given SNPs ... ";
    LOGGER << "(collinearity cutoff = " << collinear_ << ")" << std::endl;
    if (!actual_geno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;

    std::string filename = out_ + ".given.cojo";
    LOGGER << "Saving the summary statistics of the given SNPs in the file [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<cojo::GivenRecord> records;
    records.reserve(pgiven.size());
    for (int j : pgiven) {
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency_[j],
            statistics_.beta_[j],
            statistics_.beta_se_[j],
            statistics_.pvalue_[j],
        });
    }
    cojo::write_given(ofile, records);
    ofile.close();

    massoc_cond(pgiven, remain, conditional_beta, conditional_se, conditional_p);
    massoc_cond_output(remain, conditional_beta, conditional_se, conditional_p);
}

void COJOWorkflow::read_fixed_snp(std::string snplistfile, std::string msg, std::vector<int>& pgiven, std::vector<int>& remain) {
    std::vector<std::string> given_snps;
    read_snplist(snplistfile, given_snps, msg);
    if (given_snps.empty()) LOGGER.e(0, "failed to read any SNP from the file [" + snplistfile + "].");
    cojo::partition_given(given_snps, snp_name_, include_, pgiven, remain);
    if (pgiven.size() > 0) LOGGER << pgiven.size() << " of them are matched to the genotype and summary data." << std::endl;
    else LOGGER.e(0, "none of the given SNPs can be matched to the genotype and summary data.");
}

void COJOWorkflow::massoc_slct_output(bool joint_only, std::vector<int>& slct, EigenVector& joint_beta, EigenVector& joint_se, EigenVector& joint_p, EigenMatrix& rval) {
    std::string filename = out_ + ".jma.cojo";
    if (joint_only) LOGGER << "Saving the joint analysis result of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<cojo::JointRecord> records;
    std::vector<std::string> names;
    records.reserve(slct.size());
    names.reserve(slct.size());
    const int num_selected = static_cast<int>(slct.size());
    for (int i = 0; i < num_selected; i++) {
        int j = slct[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency_[j],
            statistics_.beta_[j],
            statistics_.beta_se_[j],
            statistics_.pvalue_[j],
            statistics_.nd_[j],
            0.5 * mu_[include_[j]],
            joint_beta[i],
            joint_se[i],
            joint_p[i],
            i == num_selected - 1 ? 0.0 : rval(i, i + 1),
        });
        names.push_back(snp_name_[include_[j]]);
    }
    cojo::write_joint(ofile, records, statistics_.gc_ > 0);
    ofile.close();

    filename = out_ + ".ldr.cojo";
    if (joint_only) LOGGER << "Saving the LD structure of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the LD structure of " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    ofile.open(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    cojo::write_ld(ofile, names, rval);
    ofile.close();
}

void COJOWorkflow::massoc_cond_output(std::vector<int>& remain, EigenVector& conditional_beta, EigenVector& conditional_se, EigenVector& conditional_p) {
    double out_thresh = options_.conditional_output_threshold_;
    std::string filename = out_ + ".cma.cojo";
    LOGGER << "Saving the conditional analysis results of " << remain.size() << " remaining SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    if (out_thresh >= 0) LOGGER << "Restricting output threshold to " << out_thresh << "." << std::endl;

    std::vector<cojo::ConditionalRecord> records;
    records.reserve(remain.size());
    for (std::size_t i = 0; i < remain.size(); i++) {
        int j = remain[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency_[j],
            statistics_.beta_[j],
            statistics_.beta_se_[j],
            statistics_.pvalue_[j],
            statistics_.nd_[j],
            0.5 * mu_[include_[j]],
            conditional_beta[i],
            conditional_se[i],
            conditional_p[i],
        });
    }
    cojo::write_conditional(ofile, records, statistics_.gc_ > 0, out_thresh);
    ofile.close();
}

void COJOWorkflow::stepwise_slct(std::vector<int>& slct, std::vector<int>& remain, EigenVector& conditional_beta, EigenVector& conditional_se, EigenVector& conditional_p, int algorithm, uint64_t top_snps) {
    const cojo::StepwiseEntry<EigenVector::Scalar> entry_callback =
        [this](std::vector<int>& entry_selected, std::vector<int>& entry_remaining,
               EigenVector& entry_conditional_beta, EigenVector& entry_conditional_se,
               EigenVector& entry_conditional_p) {
            return slct_entry(entry_selected, entry_remaining, entry_conditional_beta,
                              entry_conditional_se, entry_conditional_p);
        };
    const cojo::StepwiseBackward<EigenVector::Scalar> backward_callback =
        [this](std::vector<int>& backward_selected, EigenVector& backward_joint_beta,
               EigenVector& backward_joint_se, EigenVector& backward_joint_p) {
            slct_stay(backward_selected, backward_joint_beta, backward_joint_se, backward_joint_p);
        };
    const cojo::StepwiseState<EigenVector::Scalar> state{
        slct,
        remain,
        conditional_beta,
        conditional_se,
        conditional_p,
        statistics_.chisq_,
        statistics_.pvalue_,
        static_cast<int>(include_.size()),
        p_cutoff_,
        algorithm,
        top_snps,
        entry_callback,
        backward_callback,
    };
    cojo::select_stepwise(state);
}

bool COJOWorkflow::slct_entry(std::vector<int>& slct, std::vector<int>& remain, EigenVector& conditional_beta, EigenVector& conditional_se, EigenVector& conditional_p) {
    if (slct.size() < 1) {
        LOGGER.e(0, "Warning, this should not happend");
    }
    const cojo::EntryConditional<EigenVector::Scalar> conditional_callback =
        [this](const std::vector<int>& indx, const std::vector<int>& remain_indx, EigenVector& effects,
               EigenVector& b_se, EigenVector& pvalues) {
            massoc_cond(indx, remain_indx, effects, b_se, pvalues);
        };
    const cojo::EntryInsert<EigenVector::Scalar> insert_callback =
        [this](const std::vector<int>& indx, int insert_indx) {
            return insert_b_and_z(indx, insert_indx);
        };
    cojo::EntryState<EigenVector::Scalar> state{
        slct,
        remain,
        conditional_beta,
        conditional_se,
        conditional_p,
        conditional_callback,
        insert_callback,
    };
    return cojo::select_entry(state, p_cutoff_);
}

void COJOWorkflow::slct_stay(std::vector<int>& slct, EigenVector& joint_beta, EigenVector& joint_se, EigenVector& joint_p) {
    if (sample_size_weighted_ld_.cols() < 1) {
        if (!init_b(slct)) LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the cojo select command to remove one of each pair of highly correlated SNPs.");
    }

    const cojo::BackwardJoint<EigenVector::Scalar> joint_callback =
        [this](const std::vector<int>& indx, EigenVector& effects, EigenVector& b_se, EigenVector& pvalues) {
            massoc_joint(indx, effects, b_se, pvalues);
        };
    const cojo::BackwardErase<EigenVector::Scalar> erase_callback =
        [this](const std::vector<int>& indx, int erase_indx) {
            erase_b_and_z(indx, erase_indx);
        };
    cojo::BackwardState<EigenVector::Scalar> state{
        slct,
        joint_beta,
        joint_se,
        joint_p,
        snpnum_backward_,
        joint_callback,
        erase_callback,
    };
    cojo::select_backward(state, p_cutoff_);
}

void COJOWorkflow::massoc_joint(const std::vector<int>& indx, EigenVector& joint_beta, EigenVector& joint_se, EigenVector& joint_p) {
    cojo::Initialize initialize_b = [this](const std::vector<int>& indices) { return init_b(indices); };
    cojo::Initialize initialize_z = [this](const std::vector<int>& indices) { init_z(indices); return true; };
    cojo::Input<EigenVector::Scalar> input{
        statistics_.beta_,
        statistics_.beta_se_,
        genotype_variance_sample_size_,
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        sample_size_weighted_ld_,
        inverse_sample_size_weighted_ld_,
        inverse_ld_,
        sample_size_weighted_reference_ld_,
        reference_ld_,
        statistics_.residual_variance_,
        statistics_.phenotypic_variance_,
        collinear_,
        statistics_.gc_,
        actual_geno_,
        initialize_b,
        initialize_z,
    };
    cojo::joint(input, indx, joint_beta, joint_se, joint_p);
}

void COJOWorkflow::massoc_cond(const std::vector<int>& slct, const std::vector<int>& remain, EigenVector& conditional_beta, EigenVector& conditional_se, EigenVector& conditional_p) {
    cojo::Initialize initialize_b = [this](const std::vector<int>& indices) { return init_b(indices); };
    cojo::Initialize initialize_z = [this](const std::vector<int>& indices) { init_z(indices); return true; };
    cojo::Input<EigenVector::Scalar> input{
        statistics_.beta_,
        statistics_.beta_se_,
        genotype_variance_sample_size_,
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        sample_size_weighted_ld_,
        inverse_sample_size_weighted_ld_,
        inverse_ld_,
        sample_size_weighted_reference_ld_,
        reference_ld_,
        statistics_.residual_variance_,
        statistics_.phenotypic_variance_,
        collinear_,
        statistics_.gc_,
        actual_geno_,
        initialize_b,
        initialize_z,
    };
    cojo::conditional(input, slct, remain, conditional_beta, conditional_se, conditional_p);
}

bool COJOWorkflow::init_b(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0, "slct size is zero will cause Eigen Matrix of"
                    "Vector operation error.");
    }
    EigenVector genotypes(keep_.size());
    cojo::GenotypeReader<EigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    cojo::GenotypeCache<EigenVector::Scalar> cache(reader, static_cast<int>(keep_.size()));
    const cojo::GenotypeReader<EigenVector::Scalar> cached_reader = cache.reader();
    cojo::SparseInput<EigenVector::Scalar> input{
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        cached_reader,
    };
    return cojo::initialize_b(input, indx, ld_matrix_, sample_size_weighted_ld_, inverse_ld_, inverse_sample_size_weighted_ld_, genotype_variance_sample_size_);
}

void COJOWorkflow::init_z(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    EigenVector genotypes(keep_.size());
    cojo::GenotypeReader<EigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    cojo::GenotypeCache<EigenVector::Scalar> cache(reader, static_cast<int>(keep_.size()));
    const cojo::GenotypeReader<EigenVector::Scalar> cached_reader = cache.reader();
    cojo::SparseInput<EigenVector::Scalar> input{
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        cached_reader,
    };
    cojo::initialize_z(input, indx, reference_ld_, sample_size_weighted_reference_ld_);
}

bool COJOWorkflow::insert_b_and_z(const std::vector<int>& indx, int insert_indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    EigenVector genotypes(keep_.size());
    cojo::GenotypeReader<EigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    cojo::GenotypeCache<EigenVector::Scalar> cache(reader, static_cast<int>(keep_.size()));
    const cojo::GenotypeReader<EigenVector::Scalar> cached_reader = cache.reader();
    cojo::SparseInput<EigenVector::Scalar> input{
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        cached_reader,
    };
    cojo::SparseInsertionState<EigenVector::Scalar> state{
        ld_matrix_,
        sample_size_weighted_ld_,
        inverse_ld_,
        inverse_sample_size_weighted_ld_,
        genotype_variance_sample_size_,
        reference_ld_,
        sample_size_weighted_reference_ld_,
        snpnum_collinear_,
    };
    return cojo::insert_b_and_z(input, indx, insert_indx, state);
}

void COJOWorkflow::erase_b_and_z(const std::vector<int>& indx, int erase_indx) {
    EigenVector genotypes(keep_.size());
    cojo::GenotypeReader<EigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    cojo::SparseInput<EigenVector::Scalar> input{
        statistics_.nd_,
        statistics_.genotype_variance_,
        statistics_.reference_genotype_variance_,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        reader,
    };
    cojo::SparseErasureState<EigenVector::Scalar> state{
        ld_matrix_,
        sample_size_weighted_ld_,
        inverse_ld_,
        inverse_sample_size_weighted_ld_,
        genotype_variance_sample_size_,
        reference_ld_,
        sample_size_weighted_reference_ld_,
    };
    cojo::erase_b_and_z(input, indx, erase_indx, state);
}

void COJOWorkflow::ld_rval(const std::vector<int>& indx, EigenMatrix& rval) {
    rval = cojo::ld_correlation(ld_matrix_, statistics_.reference_genotype_variance_, indx);
}

void COJOWorkflow::run_massoc_sblup() {
    window_size_ = options_.window_size_;
    init_summary_statistics(options_.summary_file_, false, -1, options_.frequency_threshold_, false, statistics_);

    std::size_t j = 0;
    EigenVector joint_beta;
    LOGGER << "\nPerforming joint analysis on all the " << include_.size() << " SNPs ..." << std::endl;
    LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;
    if (massoc_sblup(options_.sblup_lambda_, joint_beta)) {
        std::string filename = out_ + ".sblup.cojo";
        LOGGER << "Saving the joint analysis result of " << include_.size() << " SNPs to [" + filename + "] ..." << std::endl;
        std::ofstream ofile(filename.c_str());
        if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
        for (j = 0; j < include_.size(); j++) {
            // change here: convert from u to effects before writing to file
            ofile << snp_name_[include_[j]] << "\t" << ref_a_[include_[j]] << "\t" << statistics_.beta_[j] << "\t" << joint_beta[j] / sqrt(statistics_.genotype_variance_[j]) << std::endl;
        }
        ofile.close();
    } else LOGGER.e(0, "Jacobi iteration cannot converge.");
}

bool COJOWorkflow::massoc_sblup(double lambda, EigenVector& joint_beta) {
    sblup::StandardizedReader<EigenVector::Scalar> reader = [this](int index) {
        EigenVector genotypes(keep_.size());
        makex_eigen_vector_std(index, genotypes, false, sqrt(statistics_.reference_genotype_variance_[index]));
        return genotypes;
    };
    cojo::GenotypeCache<EigenVector::Scalar> cache(reader, static_cast<int>(keep_.size()));
    const sblup::StandardizedReader<EigenVector::Scalar> cached_reader = cache.reader();
    sblup::Input<EigenVector::Scalar> input{
        statistics_.genotype_variance_,
        statistics_.nd_,
        statistics_.reference_genotype_variance_,
        statistics_.original_n_,
        statistics_.beta_,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        lambda,
        cached_reader,
    };
    joint_beta = sblup::estimate(input);
    return true;
}
