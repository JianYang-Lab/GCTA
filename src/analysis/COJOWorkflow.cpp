#include "analysis/COJOWorkflow.h"

#include "analysis/COJO.h"
#include "analysis/SBLUP.h"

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
    actualGeno_ = options_.actualGenotypes;
    windowSize_ = options_.windowSize;
    pCutoff_ = options_.pCutoff;
    collinear_ = options_.collinearity;
    snpnumBackward_ = 0;
    snpnumCollinear_ = 0;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, actualGeno_, statistics_);
    int64_t top_SNPs = options_.topSnps;
    if (top_SNPs < 0) top_SNPs = 1e10;
    else {
        pCutoff_ = 0.5;
        LOGGER << "The threshold p-value has been set to 0.5 because of the --cojo-top-SNPs option." << std::endl;
    }
    int i = 0, j = 0;
    std::vector<int> slct, remain;
    eigenVector bC, bC_se, pC;
    LOGGER << std::endl;
    if (!options_.jointOnly && options_.selectionAlgorithm < 2) {
        LOGGER << "Performing " << ((options_.selectionAlgorithm == 0) ? "stepwise" : "forward") << " model selection on " << include_.size() << " SNPs to select association signals ... (p cutoff = " << pCutoff_ << "; ";
        LOGGER << "collinearity cutoff = " << collinear_ << ")" << std::endl;
        if (!actualGeno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << windowSize_ / 1e6 << "Mb away from each other)" << std::endl;
        stepwiseSlct(slct, remain, bC, bC_se, pC, options_.selectionAlgorithm, top_SNPs);
        if (slct.empty()) {
            LOGGER << "No SNPs have been selected." << std::endl;
            return;
        }
    } else { // mld_slct_alg = 2 for backward selection
        for (i = 0; i < include_.size(); i++) slct.push_back(i);
        if (options_.selectionAlgorithm == 2) {
            LOGGER << "Performing backward selection on " << include_.size() << " SNPs at threshold p-value = " << pCutoff_ << " ..." << std::endl;
            slctStay(slct, bC, bC_se, pC);
        }
    }

    // joint analysis
    eigenVector bJ, bJ_se, pJ;
    LOGGER << "Performing joint analysis on all the " << slct.size();
    if (options_.jointOnly) LOGGER << " SNPs ..." << std::endl;
    else LOGGER << " selected signals ..." << std::endl;
    if (slct.size() >= keep_.size()) LOGGER.e(0, "too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size.");
    massocJoint(slct, bJ, bJ_se, pJ);
    eigenMatrix rval(slct.size(), slct.size());
    ldRval(slct, rval);
    if (actualGeno_) LOGGER << "Residual variance = " << statistics_.Ve << std::endl;
    massocSlctOutput(options_.jointOnly, slct, bJ, bJ_se, pJ, rval);

    // output conditional results
    if (!options_.jointOnly && options_.selectionAlgorithm != 2) {
        if (pC.size() != remain.size()) {
            massocCond(slct, remain, bC, bC_se, pC);
        }
        massocCondOutput(remain, bC, bC_se, pC);
        LOGGER << "(" << snpnumBackward_ << " SNPs eliminated by backward selection and " << snpnumCollinear_ << " SNPs filtered by collinearity test are not included in the output)" << std::endl;
    }
}

void COJOWorkflow::runMassocCond() {
    actualGeno_ = options_.actualGenotypes;
    windowSize_ = options_.windowSize;
    collinear_ = options_.collinearity;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, actualGeno_, statistics_);
    std::vector<int> pgiven, remain;
    readFixedSnp(options_.givenSnplistFile, "given SNPs", pgiven, remain);

    eigenVector bC, bC_se, pC;
    LOGGER << "Performing single-SNP association analysis conditional on the " << pgiven.size() << " given SNPs ... ";
    LOGGER << "(collinearity cutoff = " << collinear_ << ")" << std::endl;
    if (!actualGeno_) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << windowSize_ / 1e6 << "Mb away from each other)" << std::endl;

    std::string filename = out_ + ".given.cojo";
    LOGGER << "Saving the summary statistics of the given SNPs in the file [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<COJO::GivenRecord> records;
    records.reserve(pgiven.size());
    for (int i = 0; i < pgiven.size(); i++) {
        int j = pgiven[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_A_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
        });
    }
    COJO::writeGiven(ofile, records);
    ofile.close();

    massocCond(pgiven, remain, bC, bC_se, pC);
    massocCondOutput(remain, bC, bC_se, pC);
}

void COJOWorkflow::readFixedSnp(std::string snplistfile, std::string msg, std::vector<int>& pgiven, std::vector<int>& remain) {
    std::vector<std::string> givenSNPs;
    read_snplist(snplistfile, givenSNPs, msg);
    if (givenSNPs.empty()) LOGGER.e(0, "failed to read any SNP from the file [" + snplistfile + "].");
    COJO::partitionGiven(givenSNPs, snp_name_, include_, pgiven, remain);
    if (pgiven.size() > 0) LOGGER << pgiven.size() << " of them are matched to the genotype and summary data." << std::endl;
    else LOGGER.e(0, "none of the given SNPs can be matched to the genotype and summary data.");
}

void COJOWorkflow::massocSlctOutput(bool joint_only, std::vector<int>& slct, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ, eigenMatrix& rval) {
    std::string filename = out_ + ".jma.cojo";
    if (joint_only) LOGGER << "Saving the joint analysis result of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<COJO::JointRecord> records;
    std::vector<std::string> names;
    records.reserve(slct.size());
    names.reserve(slct.size());
    for (int i = 0; i < slct.size(); i++) {
        int j = slct[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_A_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
            statistics_.Nd[j],
            0.5 * mu_[include_[j]],
            bJ[i],
            bJ_se[i],
            pJ[i],
            i == slct.size() - 1 ? 0.0 : rval(i, i + 1),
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

void COJOWorkflow::massocCondOutput(std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC) {
    double out_thresh = options_.conditionalOutputThreshold;
    std::string filename = out_ + ".cma.cojo";
    LOGGER << "Saving the conditional analysis results of " << remain.size() << " remaining SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    if (out_thresh >= 0) LOGGER << "Restricting output threshold to " << out_thresh << "." << std::endl;

    std::vector<COJO::ConditionalRecord> records;
    records.reserve(remain.size());
    for (int i = 0; i < remain.size(); i++) {
        int j = remain[i];
        records.push_back({
            chr_[include_[j]],
            snp_name_[include_[j]],
            bp_[include_[j]],
            ref_A_[include_[j]],
            statistics_.frequency[j],
            statistics_.beta[j],
            statistics_.betaSe[j],
            statistics_.pvalue[j],
            statistics_.Nd[j],
            0.5 * mu_[include_[j]],
            bC[i],
            bC_se[i],
            pC[i],
        });
    }
    COJO::writeConditional(ofile, records, statistics_.GC > 0, out_thresh);
    ofile.close();
}

void COJOWorkflow::stepwiseSlct(std::vector<int>& slct, std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC, int algorithm, uint64_t top_SNPs) {
    const COJO::StepwiseEntry<eigenVector::Scalar> entryCallback =
        [this](std::vector<int>& slct, std::vector<int>& remain, eigenVector& bC,
               eigenVector& bC_se, eigenVector& pC) {
            return slctEntry(slct, remain, bC, bC_se, pC);
        };
    const COJO::StepwiseBackward<eigenVector::Scalar> backwardCallback =
        [this](std::vector<int>& slct, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ) {
            slctStay(slct, bJ, bJ_se, pJ);
        };
    const COJO::StepwiseState<eigenVector::Scalar> state{
        slct,
        remain,
        bC,
        bC_se,
        pC,
        statistics_.chisq,
        statistics_.pvalue,
        static_cast<int>(include_.size()),
        pCutoff_,
        algorithm,
        top_SNPs,
        entryCallback,
        backwardCallback,
    };
    COJO::selectStepwise(state);
}

bool COJOWorkflow::slctEntry(std::vector<int>& slct, std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC) {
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
        bC,
        bC_se,
        pC,
        conditionalCallback,
        insertCallback,
    };
    return COJO::selectEntry(state, pCutoff_);
}

void COJOWorkflow::slctStay(std::vector<int>& slct, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ) {
    if (B_N_.cols() < 1) {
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
        bJ,
        bJ_se,
        pJ,
        snpnumBackward_,
        jointCallback,
        eraseCallback,
    };
    COJO::selectBackward(state, pCutoff_);
}

void COJOWorkflow::massocJoint(const std::vector<int>& indx, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        statistics_.beta,
        statistics_.betaSe,
        D_N_,
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        B_N_,
        B_N_i_,
        B_i_,
        Z_N_,
        Z_,
        statistics_.Ve,
        statistics_.Vp,
        collinear_,
        statistics_.GC,
        actualGeno_,
        initializeB,
        initializeZ,
    };
    COJO::joint(input, indx, bJ, bJ_se, pJ);
}

void COJOWorkflow::massocCond(const std::vector<int>& slct, const std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        statistics_.beta,
        statistics_.betaSe,
        D_N_,
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        B_N_,
        B_N_i_,
        B_i_,
        Z_N_,
        Z_,
        statistics_.Ve,
        statistics_.Vp,
        collinear_,
        statistics_.GC,
        actualGeno_,
        initializeB,
        initializeZ,
    };
    COJO::conditional(input, slct, remain, bC, bC_se, pC);
}

bool COJOWorkflow::initB(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0, "slct size is zero will cause Eigen Matrix of"
                    "Vector operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigenVector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        windowSize_,
        actualGeno_,
        collinear_,
        reader,
    };
    return COJO::initializeB(input, indx, B_, B_N_, B_i_, B_N_i_, D_N_);
}

void COJOWorkflow::initZ(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigenVector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        windowSize_,
        actualGeno_,
        collinear_,
        reader,
    };
    COJO::initializeZ(input, indx, Z_, Z_N_);
}

bool COJOWorkflow::insertBAndZ(const std::vector<int>& indx, int insert_indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigenVector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        windowSize_,
        actualGeno_,
        collinear_,
        reader,
    };
    COJO::SparseInsertionState<eigenVector::Scalar> state{
        B_,
        B_N_,
        B_i_,
        B_N_i_,
        D_N_,
        Z_,
        Z_N_,
        snpnumCollinear_,
    };
    return COJO::insertBAndZ(input, indx, insert_indx, state);
}

void COJOWorkflow::eraseBAndZ(const std::vector<int>& indx, int erase_indx) {
    eigenVector genotypes(keep_.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &genotypes](int index) {
        makex_eigenVector(index, genotypes, false, true);
        return genotypes;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        statistics_.Nd,
        statistics_.MSX,
        statistics_.MSXB,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        windowSize_,
        actualGeno_,
        collinear_,
        reader,
    };
    COJO::SparseErasureState<eigenVector::Scalar> state{
        B_,
        B_N_,
        B_i_,
        B_N_i_,
        D_N_,
        Z_,
        Z_N_,
    };
    COJO::eraseBAndZ(input, indx, erase_indx, state);
}

void COJOWorkflow::ldRval(const std::vector<int>& indx, eigenMatrix& rval) {
    rval = COJO::ldCorrelation(B_, statistics_.MSXB, indx);
}

void COJOWorkflow::runMassocSblup() {
    windowSize_ = options_.windowSize;
    init_summary_statistics(options_.summaryFile, false, -1, options_.frequencyThreshold, false, statistics_);

    int j = 0;
    eigenVector bJ;
    LOGGER << "\nPerforming joint analysis on all the " << include_.size() << " SNPs ..." << std::endl;
    LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << windowSize_ / 1e6 << "Mb away from each other)" << std::endl;
    if (massocSblup(options_.sblupLambda, bJ)) {
        std::string filename = out_ + ".sblup.cojo";
        LOGGER << "Saving the joint analysis result of " << include_.size() << " SNPs to [" + filename + "] ..." << std::endl;
        std::ofstream ofile(filename.c_str());
        if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
        for (j = 0; j < include_.size(); j++) {
            // change here: convert from u to effects before writing to file
            ofile << snp_name_[include_[j]] << "\t" << ref_A_[include_[j]] << "\t" << statistics_.beta[j] << "\t" << bJ[j] / sqrt(statistics_.MSX[j]) << std::endl;
        }
        ofile.close();
    } else LOGGER.e(0, "Jacobi iteration cannot converge. You can increase the maximum number of iterations by the option --massoc-sblup-maxit.");
}

bool COJOWorkflow::massocSblup(double lambda, eigenVector& bJ) {
    SBLUP::StandardizedReader<eigenVector::Scalar> reader = [this](int index) {
        eigenVector genotypes(keep_.size());
        makex_eigenVector_std(index, genotypes, false, sqrt(statistics_.MSXB[index]));
        return genotypes;
    };
    SBLUP::Input<eigenVector::Scalar> input{
        statistics_.MSX,
        statistics_.Nd,
        statistics_.MSXB,
        statistics_.originalN,
        statistics_.beta,
        include_,
        chr_,
        bp_,
        static_cast<int>(keep_.size()),
        windowSize_,
        lambda,
        reader,
    };
    bJ = SBLUP::estimate(input);
    return true;
}
