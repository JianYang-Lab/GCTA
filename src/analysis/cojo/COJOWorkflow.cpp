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
    switch (options_.operation) {
    case Operation::Select:
        runMassocSlct();
        break;
    case Operation::Conditional:
        runMassocCond();
        break;
    case Operation::Sblup:
        runMassocSblup();
        break;
    }
}

void COJOWorkflow::runMassocSlct() {
    actual_geno_ = options_.actualGenotypes;
    window_size_ = options_.windowSize;
    p_cutoff_ = options_.pCutoff;
    collinear_ = options_.collinearity;
    snpnum_backward_ = 0;
    snpnum_collinear_ = 0;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, actual_geno_, statistics_);
    int64_t top_snps = options_.topSnps;
    if (top_snps < 0) top_snps = 1e10;
    else {
        p_cutoff_ = 0.5;
        LOGGER << "The threshold p-value has been set to 0.5 because of the --cojo-top-SNPs option." << std::endl;
    }
    int i = 0, j = 0;
    std::vector<int> slct, remain;
    eigenVector conditionalBeta, conditionalSe, conditionalP;
    LOGGER << std::endl;
    if (!options_.jointOnly && options_.selectionAlgorithm < 2) {
        LOGGER << "Performing " << ((options_.selectionAlgorithm == 0) ? "stepwise" : "forward") << " model selection on " << include_.size() << " SNPs to select association signals ... (p cutoff = " << p_cutoff_ << "; ";
        LOGGER << "collinearity cutoff = " << collinear_ << ")" << std::endl;
        if (!actual_geno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;
        stepwiseSlct(slct, remain, conditionalBeta, conditionalSe, conditionalP, options_.selectionAlgorithm, top_snps);
        if (slct.empty()) {
            LOGGER << "No SNPs have been selected." << std::endl;
            return;
        }
    } else { // mld_slct_alg = 2 for backward selection
        const int numInclude = static_cast<int>(include_.size());
        for (i = 0; i < numInclude; i++) slct.push_back(i);
        if (options_.selectionAlgorithm == 2) {
            LOGGER << "Performing backward selection on " << include_.size() << " SNPs at threshold p-value = " << p_cutoff_ << " ..." << std::endl;
            slctStay(slct, conditionalBeta, conditionalSe, conditionalP);
        }
    }

    // joint analysis
    eigenVector jointBeta, jointSe, jointP;
    LOGGER << "Performing joint analysis on all the " << slct.size();
    if (options_.jointOnly) LOGGER << " SNPs ..." << std::endl;
    else LOGGER << " selected signals ..." << std::endl;
    if (slct.size() >= keep_.size()) LOGGER.e(0, "too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size.");
    massocJoint(slct, jointBeta, jointSe, jointP);
    eigenMatrix rval(slct.size(), slct.size());
    ldRval(slct, rval);
    if (actual_geno_) LOGGER << "Residual variance = " << statistics_.residualVariance << std::endl;
    massocSlctOutput(options_.jointOnly, slct, jointBeta, jointSe, jointP, rval);

    // output conditional results
    if (!options_.jointOnly && options_.selectionAlgorithm != 2) {
        const int numRemain = static_cast<int>(remain.size());
        if (conditionalP.size() != numRemain) {
            massocCond(slct, remain, conditionalBeta, conditionalSe, conditionalP);
        }
        massocCondOutput(remain, conditionalBeta, conditionalSe, conditionalP);
        LOGGER << "(" << snpnum_backward_ << " SNPs eliminated by backward selection and " << snpnum_collinear_ << " SNPs filtered by collinearity test are not included in the output)" << std::endl;
    }
}

void COJOWorkflow::runMassocCond() {
    actual_geno_ = options_.actualGenotypes;
    window_size_ = options_.windowSize;
    collinear_ = options_.collinearity;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, actual_geno_, statistics_);
    std::vector<int> pgiven, remain;
    readFixedSnp(options_.givenSnplistFile, "given SNPs", pgiven, remain);

    eigenVector conditionalBeta, conditionalSe, conditionalP;
    LOGGER << "Performing single-SNP association analysis conditional on the " << pgiven.size() << " given SNPs ... ";
    LOGGER << "(collinearity cutoff = " << collinear_ << ")" << std::endl;
    if (!actual_geno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;

    std::string filename = out_ + ".given.cojo";
    LOGGER << "Saving the summary statistics of the given SNPs in the file [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<COJO::GivenRecord> records;
    records.reserve(pgiven.size());
    for (int j : pgiven) {
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
        });
    }
    COJO::writeGiven(ofile, records);
    ofile.close();

    massocCond(pgiven, remain, conditionalBeta, conditionalSe, conditionalP);
    massocCondOutput(remain, conditionalBeta, conditionalSe, conditionalP);
}

void COJOWorkflow::readFixedSnp(std::string snplistfile, std::string msg, std::vector<int>& pgiven, std::vector<int>& remain) {
    std::vector<std::string> givenSNPs;
    read_snplist(snplistfile, givenSNPs, msg);
    if (givenSNPs.empty()) LOGGER.e(0, "failed to read any SNP from the file [" + snplistfile + "].");
    COJO::partitionGiven(givenSNPs, snp_name_, include_, pgiven, remain);
    if (pgiven.size() > 0) LOGGER << pgiven.size() << " of them are matched to the genotype and summary data." << std::endl;
    else LOGGER.e(0, "none of the given SNPs can be matched to the genotype and summary data.");
}

void COJOWorkflow::massocSlctOutput(bool joint_only, std::vector<int>& slct, eigenVector& jointBeta, eigenVector& jointSe, eigenVector& jointP, eigenMatrix& rval) {
    std::string filename = out_ + ".jma.cojo";
    if (joint_only) LOGGER << "Saving the joint analysis result of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<COJO::JointRecord> records;
    std::vector<std::string> names;
    records.reserve(slct.size());
    names.reserve(slct.size());
    const int numSelected = static_cast<int>(slct.size());
    for (int i = 0; i < numSelected; i++) {
        int j = slct[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
            statistics_.Nd[j],
            0.5 * mu_[include_[j]],
            jointBeta[i],
            jointSe[i],
            jointP[i],
            i == numSelected - 1 ? 0.0 : rval(i, i + 1),
        });
        names.push_back(snp_name_[include_[j]]);
    }
    COJO::writeJoint(ofile, records, statistics_.GC > 0);
    ofile.close();

    filename = out_ + ".ldr.cojo";
    if (joint_only) LOGGER << "Saving the LD structure of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the LD structure of " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    ofile.open(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    COJO::writeLd(ofile, names, rval);
    ofile.close();
}

void COJOWorkflow::massocCondOutput(std::vector<int>& remain, eigenVector& conditionalBeta, eigenVector& conditionalSe, eigenVector& conditionalP) {
    double out_thresh = options_.conditionalOutputThreshold;
    std::string filename = out_ + ".cma.cojo";
    LOGGER << "Saving the conditional analysis results of " << remain.size() << " remaining SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    if (out_thresh >= 0) LOGGER << "Restricting output threshold to " << out_thresh << "." << std::endl;

    std::vector<COJO::ConditionalRecord> records;
    records.reserve(remain.size());
    for (std::size_t i = 0; i < remain.size(); i++) {
        int j = remain[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_a_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
            statistics_.Nd[j],
            0.5 * mu_[include_[j]],
            conditionalBeta[i],
            conditionalSe[i],
            conditionalP[i],
        });
    }
    COJO::writeConditional(ofile, records, statistics_.GC > 0, out_thresh);
    ofile.close();
}

void COJOWorkflow::stepwiseSlct(std::vector<int>& slct, std::vector<int>& remain, eigenVector& conditionalBeta, eigenVector& conditionalSe, eigenVector& conditionalP, int algorithm, uint64_t top_snps) {
    const COJO::StepwiseEntry<eigenVector::Scalar> entryCallback =
        [this](std::vector<int>& entrySelected, std::vector<int>& entryRemaining,
               eigenVector& entryConditionalBeta, eigenVector& entryConditionalSe,
               eigenVector& entryConditionalP) {
            return slctEntry(entrySelected, entryRemaining, entryConditionalBeta,
                             entryConditionalSe, entryConditionalP);
        };
    const COJO::StepwiseBackward<eigenVector::Scalar> backwardCallback =
        [this](std::vector<int>& backwardSelected, eigenVector& backwardJointBeta,
               eigenVector& backwardJointSe, eigenVector& backwardJointP) {
            slctStay(backwardSelected, backwardJointBeta, backwardJointSe, backwardJointP);
        };
    const COJO::StepwiseState<eigenVector::Scalar> state{
        slct,
        remain,
        conditionalBeta,
        conditionalSe,
        conditionalP,
        statistics_.chisq,
        statistics_.pvalue,
        static_cast<int>(include_.size()),
        p_cutoff_,
        algorithm,
        top_snps,
        entryCallback,
        backwardCallback,
    };
    COJO::selectStepwise(state);
}

bool COJOWorkflow::slctEntry(std::vector<int>& slct, std::vector<int>& remain, eigenVector& conditionalBeta, eigenVector& conditionalSe, eigenVector& conditionalP) {
    if (slct.size() < 1) {
        LOGGER.e(0, "Warning, this should not happend");
    }
    const COJO::EntryConditional<eigenVector::Scalar> conditionalCallback =
        [this](const std::vector<int>& indx, const std::vector<int>& remain_indx, eigenVector& effects,
               eigenVector& b_se, eigenVector& pvalues) {
            massocCond(indx, remain_indx, effects, b_se, pvalues);
        };
    const COJO::EntryInsert<eigenVector::Scalar> insertCallback =
        [this](const std::vector<int>& indx, int insert_indx) {
            return insertBAndZ(indx, insert_indx);
        };
    COJO::EntryState<eigenVector::Scalar> state{
        slct,
        remain,
        conditionalBeta,
        conditionalSe,
        conditionalP,
        conditionalCallback,
        insertCallback,
    };
    return COJO::selectEntry(state, p_cutoff_);
}

void COJOWorkflow::slctStay(std::vector<int>& slct, eigenVector& jointBeta, eigenVector& jointSe, eigenVector& jointP) {
    if (sample_size_weighted_ld_.cols() < 1) {
        if (!initB(slct)) LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
    }

    const COJO::BackwardJoint<eigenVector::Scalar> jointCallback =
        [this](const std::vector<int>& indx, eigenVector& effects, eigenVector& b_se, eigenVector& pvalues) {
            massocJoint(indx, effects, b_se, pvalues);
        };
    const COJO::BackwardErase<eigenVector::Scalar> eraseCallback =
        [this](const std::vector<int>& indx, int erase_indx) {
            eraseBAndZ(indx, erase_indx);
        };
    COJO::BackwardState<eigenVector::Scalar> state{
        slct,
        jointBeta,
        jointSe,
        jointP,
        snpnum_backward_,
        jointCallback,
        eraseCallback,
    };
    COJO::selectBackward(state, p_cutoff_);
}

void COJOWorkflow::massocJoint(const std::vector<int>& indx, eigenVector& jointBeta, eigenVector& jointSe, eigenVector& jointP) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        statistics_.beta,
        statistics_.betaSe,
        genotype_variance_sample_size_,
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        sample_size_weighted_ld_,
        inverse_sample_size_weighted_ld_,
        inverse_ld_,
        sample_size_weighted_reference_ld_,
        reference_ld_,
        statistics_.residualVariance,
        statistics_.phenotypicVariance,
        collinear_,
        statistics_.GC,
        actual_geno_,
        initializeB,
        initializeZ,
    };
    COJO::joint(input, indx, jointBeta, jointSe, jointP);
}

void COJOWorkflow::massocCond(const std::vector<int>& slct, const std::vector<int>& remain, eigenVector& conditionalBeta, eigenVector& conditionalSe, eigenVector& conditionalP) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        statistics_.beta,
        statistics_.betaSe,
        genotype_variance_sample_size_,
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        sample_size_weighted_ld_,
        inverse_sample_size_weighted_ld_,
        inverse_ld_,
        sample_size_weighted_reference_ld_,
        reference_ld_,
        statistics_.residualVariance,
        statistics_.phenotypicVariance,
        collinear_,
        statistics_.GC,
        actual_geno_,
        initializeB,
        initializeZ,
    };
    COJO::conditional(input, slct, remain, conditionalBeta, conditionalSe, conditionalP);
}

bool COJOWorkflow::initB(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0, "slct size is zero will cause Eigen Matrix of"
                    "Vector operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        reader,
    };
    return COJO::initializeB(input, indx, ld_matrix_, sample_size_weighted_ld_, inverse_ld_, inverse_sample_size_weighted_ld_, genotype_variance_sample_size_);
}

void COJOWorkflow::initZ(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        reader,
    };
    COJO::initializeZ(input, indx, reference_ld_, sample_size_weighted_reference_ld_);
}

bool COJOWorkflow::insertBAndZ(const std::vector<int>& indx, int insert_indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        reader,
    };
    COJO::SparseInsertionState<eigenVector::Scalar> state{
        ld_matrix_,
        sample_size_weighted_ld_,
        inverse_ld_,
        inverse_sample_size_weighted_ld_,
        genotype_variance_sample_size_,
        reference_ld_,
        sample_size_weighted_reference_ld_,
        snpnum_collinear_,
    };
    return COJO::insertBAndZ(input, indx, insert_indx, state);
}

void COJOWorkflow::eraseBAndZ(const std::vector<int>& indx, int erase_indx) {
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigen_vector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.genotypeVariance,
        statistics_.referenceGenotypeVariance,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        actual_geno_,
        collinear_,
        reader,
    };
    COJO::SparseErasureState<eigenVector::Scalar> state{
        ld_matrix_,
        sample_size_weighted_ld_,
        inverse_ld_,
        inverse_sample_size_weighted_ld_,
        genotype_variance_sample_size_,
        reference_ld_,
        sample_size_weighted_reference_ld_,
    };
    COJO::eraseBAndZ(input, indx, erase_indx, state);
}

void COJOWorkflow::ldRval(const std::vector<int>& indx, eigenMatrix& rval) {
    rval = COJO::ldCorrelation(ld_matrix_, statistics_.referenceGenotypeVariance, indx);
}

void COJOWorkflow::runMassocSblup() {
    window_size_ = options_.windowSize;
    init_summary_statistics(options_.summaryFile, false, -1, options_.frequencyThreshold, false, statistics_);

    std::size_t j = 0;
    eigenVector jointBeta;
    LOGGER << "\nPerforming joint analysis on all the " << include_.size() << " SNPs ..." << std::endl;
    LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << window_size_ / 1e6 << "Mb away from each other)" << std::endl;
    if (massocSblup(options_.sblupLambda, jointBeta)) {
        std::string filename = out_ + ".sblup.cojo";
        LOGGER << "Saving the joint analysis result of " << include_.size() << " SNPs to [" + filename + "] ..." << std::endl;
        std::ofstream ofile(filename.c_str());
        if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
        for (j = 0; j < include_.size(); j++) {
            // change here: convert from u to effects before writing to file
            ofile << snp_name_[include_[j]] << "\t" << ref_a_[include_[j]] << "\t" << statistics_.beta[j] << "\t" << jointBeta[j] / sqrt(statistics_.genotypeVariance[j]) << std::endl;
        }
        ofile.close();
    } else LOGGER.e(0, "Jacobi iteration cannot converge. You can increase the maximum number of iterations by the option --massoc-sblup-maxit.");
}

bool COJOWorkflow::massocSblup(double lambda, eigenVector& jointBeta) {
    SBLUP::StandardizedReader<eigenVector::Scalar> reader = [this](int index) {
        eigenVector genotypes(keep_.size());
        makex_eigen_vector_std(index, genotypes, false, sqrt(statistics_.referenceGenotypeVariance[index]));
        return genotypes;
    };
    SBLUP::Input<eigenVector::Scalar> input{
        statistics_.genotypeVariance,
        statistics_.Nd,
        statistics_.referenceGenotypeVariance,
        statistics_.originalN,
        statistics_.beta,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        window_size_,
        lambda,
        reader,
    };
    jointBeta = SBLUP::estimate(input);
    return true;
}
