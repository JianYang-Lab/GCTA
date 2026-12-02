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
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void COJOWorkflow::run() {
    switch (_options.operation) {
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
    _actualGeno = _options.actualGenotypes;
    _windowSize = _options.windowSize;
    _pCutoff = _options.pCutoff;
    _collinear = _options.collinearity;
    _snpnumBackward = 0;
    _snpnumCollinear = 0;
    init_summary_statistics(_options.summaryFile, _options.genomicControl, _options.genomicControlValue, _options.frequencyThreshold, _actualGeno, _statistics);
    int64_t top_SNPs = _options.topSnps;
    if (top_SNPs < 0) top_SNPs = 1e10;
    else {
        _pCutoff = 0.5;
        LOGGER << "The threshold p-value has been set to 0.5 because of the --cojo-top-SNPs option." << std::endl;
    }
    int i = 0, j = 0;
    std::vector<int> slct, remain;
    eigenVector bC, bC_se, pC;
    LOGGER << std::endl;
    if (!_options.jointOnly && _options.selectionAlgorithm < 2) {
        LOGGER << "Performing " << ((_options.selectionAlgorithm == 0) ? "stepwise" : "forward") << " model selection on " << _include.size() << " SNPs to select association signals ... (p cutoff = " << _pCutoff << "; ";
        LOGGER << "collinearity cutoff = " << _collinear << ")" << std::endl;
        if (!_actualGeno) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << _windowSize / 1e6 << "Mb away from each other)" << std::endl;
        stepwiseSlct(slct, remain, bC, bC_se, pC, _options.selectionAlgorithm, top_SNPs);
        if (slct.empty()) {
            LOGGER << "No SNPs have been selected." << std::endl;
            return;
        }
    } else { // mld_slct_alg = 2 for backward selection
        for (i = 0; i < _include.size(); i++) slct.push_back(i);
        if (_options.selectionAlgorithm == 2) {
            LOGGER << "Performing backward selection on " << _include.size() << " SNPs at threshold p-value = " << _pCutoff << " ..." << std::endl;
            slctStay(slct, bC, bC_se, pC);
        }
    }

    // joint analysis
    eigenVector bJ, bJ_se, pJ;
    LOGGER << "Performing joint analysis on all the " << slct.size();
    if (_options.jointOnly) LOGGER << " SNPs ..." << std::endl;
    else LOGGER << " selected signals ..." << std::endl;
    if (slct.size() >= _keep.size()) LOGGER.e(0, "too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size.");
    massocJoint(slct, bJ, bJ_se, pJ);
    eigenMatrix rval(slct.size(), slct.size());
    ldRval(slct, rval);
    if (_actualGeno) LOGGER << "Residual variance = " << _statistics.Ve << std::endl;
    massocSlctOutput(_options.jointOnly, slct, bJ, bJ_se, pJ, rval);

    // output conditional results
    if (!_options.jointOnly && _options.selectionAlgorithm != 2) {
        if (pC.size() != remain.size()) {
            massocCond(slct, remain, bC, bC_se, pC);
        }
        massocCondOutput(remain, bC, bC_se, pC);
        LOGGER << "(" << _snpnumBackward << " SNPs eliminated by backward selection and " << _snpnumCollinear << " SNPs filtered by collinearity test are not included in the output)" << std::endl;
    }
}

void COJOWorkflow::runMassocCond() {
    _actualGeno = _options.actualGenotypes;
    _windowSize = _options.windowSize;
    _collinear = _options.collinearity;
    init_summary_statistics(_options.summaryFile, _options.genomicControl, _options.genomicControlValue, _options.frequencyThreshold, _actualGeno, _statistics);
    std::vector<int> pgiven, remain;
    readFixedSnp(_options.givenSnplistFile, "given SNPs", pgiven, remain);

    eigenVector bC, bC_se, pC;
    LOGGER << "Performing single-SNP association analysis conditional on the " << pgiven.size() << " given SNPs ... ";
    LOGGER << "(collinearity cutoff = " << _collinear << ")" << std::endl;
    if (!_actualGeno) LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << _windowSize / 1e6 << "Mb away from each other)" << std::endl;

    std::string filename = _out + ".given.cojo";
    LOGGER << "Saving the summary statistics of the given SNPs in the file [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<COJO::GivenRecord> records;
    records.reserve(pgiven.size());
    for (int i = 0; i < pgiven.size(); i++) {
        int j = pgiven[i];
        records.push_back({
            _chr[_include[j]],
            _snp_name[_include[j]],
            _bp[_include[j]],
            _ref_A[_include[j]],
            _statistics.frequency[j],
            _statistics.beta[j],
            _statistics.betaSe[j],
            _statistics.pvalue[j],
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
    COJO::partitionGiven(givenSNPs, _snp_name, _include, pgiven, remain);
    if (pgiven.size() > 0) LOGGER << pgiven.size() << " of them are matched to the genotype and summary data." << std::endl;
    else LOGGER.e(0, "none of the given SNPs can be matched to the genotype and summary data.");
}

void COJOWorkflow::massocSlctOutput(bool joint_only, std::vector<int>& slct, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ, eigenMatrix& rval) {
    std::string filename = _out + ".jma.cojo";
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
            _chr[_include[j]],
            _snp_name[_include[j]],
            _bp[_include[j]],
            _ref_A[_include[j]],
            _statistics.frequency[j],
            _statistics.beta[j],
            _statistics.betaSe[j],
            _statistics.pvalue[j],
            _statistics.Nd[j],
            0.5 * _mu[_include[j]],
            bJ[i],
            bJ_se[i],
            pJ[i],
            i == slct.size() - 1 ? 0.0 : rval(i, i + 1),
        });
        names.push_back(_snp_name[_include[j]]);
    }
    COJO::writeJoint(ofile, records, _statistics.GC > 0);
    ofile.close();

    filename = _out + ".ldr.cojo";
    if (joint_only) LOGGER << "Saving the LD structure of " << slct.size() << " SNPs to [" + filename + "] ..." << std::endl;
    else LOGGER << "Saving the LD structure of " << slct.size() << " independent signals to [" + filename + "] ..." << std::endl;
    ofile.open(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    COJO::writeLd(ofile, names, rval);
    ofile.close();
}

void COJOWorkflow::massocCondOutput(std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC) {
    double out_thresh = _options.conditionalOutputThreshold;
    std::string filename = _out + ".cma.cojo";
    LOGGER << "Saving the conditional analysis results of " << remain.size() << " remaining SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    if (out_thresh >= 0) LOGGER << "Restricting output threshold to " << out_thresh << "." << std::endl;

    std::vector<COJO::ConditionalRecord> records;
    records.reserve(remain.size());
    for (int i = 0; i < remain.size(); i++) {
        int j = remain[i];
        records.push_back({
            _chr[_include[j]],
            _snp_name[_include[j]],
            _bp[_include[j]],
            _ref_A[_include[j]],
            _statistics.frequency[j],
            _statistics.beta[j],
            _statistics.betaSe[j],
            _statistics.pvalue[j],
            _statistics.Nd[j],
            0.5 * _mu[_include[j]],
            bC[i],
            bC_se[i],
            pC[i],
        });
    }
    COJO::writeConditional(ofile, records, _statistics.GC > 0, out_thresh);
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
        _statistics.chisq,
        _statistics.pvalue,
        static_cast<int>(_include.size()),
        _pCutoff,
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
        [this](const std::vector<int>& indx, const std::vector<int>& remain_indx, eigenVector& b,
               eigenVector& b_se, eigenVector& p) {
            massocCond(indx, remain_indx, b, b_se, p);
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
    return COJO::selectEntry(state, _pCutoff);
}

void COJOWorkflow::slctStay(std::vector<int>& slct, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ) {
    if (_B_N.cols() < 1) {
        if (!initB(slct)) LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
    }

    const COJO::BackwardJoint<eigenVector::Scalar> jointCallback =
        [this](const std::vector<int>& indx, eigenVector& b, eigenVector& b_se, eigenVector& p) {
            massocJoint(indx, b, b_se, p);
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
        _snpnumBackward,
        jointCallback,
        eraseCallback,
    };
    COJO::selectBackward(state, _pCutoff);
}

void COJOWorkflow::massocJoint(const std::vector<int>& indx, eigenVector& bJ, eigenVector& bJ_se, eigenVector& pJ) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        _statistics.beta,
        _statistics.betaSe,
        _D_N,
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _B_N,
        _B_N_i,
        _B_i,
        _Z_N,
        _Z,
        _statistics.Ve,
        _statistics.Vp,
        _collinear,
        _statistics.GC,
        _actualGeno,
        initializeB,
        initializeZ,
    };
    COJO::joint(input, indx, bJ, bJ_se, pJ);
}

void COJOWorkflow::massocCond(const std::vector<int>& slct, const std::vector<int>& remain, eigenVector& bC, eigenVector& bC_se, eigenVector& pC) {
    COJO::Initialize initializeB = [this](const std::vector<int>& indices) { return initB(indices); };
    COJO::Initialize initializeZ = [this](const std::vector<int>& indices) { initZ(indices); return true; };
    COJO::Input<eigenVector::Scalar> input{
        _statistics.beta,
        _statistics.betaSe,
        _D_N,
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _B_N,
        _B_N_i,
        _B_i,
        _Z_N,
        _Z,
        _statistics.Ve,
        _statistics.Vp,
        _collinear,
        _statistics.GC,
        _actualGeno,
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
    eigenVector x(_keep.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &x](int index) {
        makex_eigenVector(index, x, false, true);
        return x;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _include,
        _chr,
        _bp,
        static_cast<int>(_keep.size()),
        _windowSize,
        _actualGeno,
        _collinear,
        reader,
    };
    return COJO::initializeB(input, indx, _B, _B_N, _B_i, _B_N_i, _D_N);
}

void COJOWorkflow::initZ(const std::vector<int>& indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector x(_keep.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &x](int index) {
        makex_eigenVector(index, x, false, true);
        return x;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _include,
        _chr,
        _bp,
        static_cast<int>(_keep.size()),
        _windowSize,
        _actualGeno,
        _collinear,
        reader,
    };
    COJO::initializeZ(input, indx, _Z, _Z_N);
}

bool COJOWorkflow::insertBAndZ(const std::vector<int>& indx, int insert_indx) {
    if (indx.size() < 1) {
        LOGGER.e(0,
                 "slct size is zero will cause Eigen Matrix of Vector "
                 "operation error.");
    }
    eigenVector x(_keep.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &x](int index) {
        makex_eigenVector(index, x, false, true);
        return x;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _include,
        _chr,
        _bp,
        static_cast<int>(_keep.size()),
        _windowSize,
        _actualGeno,
        _collinear,
        reader,
    };
    COJO::SparseInsertionState<eigenVector::Scalar> state{
        _B,
        _B_N,
        _B_i,
        _B_N_i,
        _D_N,
        _Z,
        _Z_N,
        _snpnumCollinear,
    };
    return COJO::insertBAndZ(input, indx, insert_indx, state);
}

void COJOWorkflow::eraseBAndZ(const std::vector<int>& indx, int erase_indx) {
    eigenVector x(_keep.size());
    COJO::GenotypeReader<eigenVector::Scalar> reader = [this, &x](int index) {
        makex_eigenVector(index, x, false, true);
        return x;
    };
    COJO::SparseInput<eigenVector::Scalar> input{
        _statistics.Nd,
        _statistics.MSX,
        _statistics.MSXB,
        _include,
        _chr,
        _bp,
        static_cast<int>(_keep.size()),
        _windowSize,
        _actualGeno,
        _collinear,
        reader,
    };
    COJO::SparseErasureState<eigenVector::Scalar> state{
        _B,
        _B_N,
        _B_i,
        _B_N_i,
        _D_N,
        _Z,
        _Z_N,
    };
    COJO::eraseBAndZ(input, indx, erase_indx, state);
}

void COJOWorkflow::ldRval(const std::vector<int>& indx, eigenMatrix& rval) {
    rval = COJO::ldCorrelation(_B, _statistics.MSXB, indx);
}

void COJOWorkflow::runMassocSblup() {
    _windowSize = _options.windowSize;
    init_summary_statistics(_options.summaryFile, false, -1, _options.frequencyThreshold, false, _statistics);

    int j = 0;
    eigenVector bJ;
    LOGGER << "\nPerforming joint analysis on all the " << _include.size() << " SNPs ..." << std::endl;
    LOGGER << "(Assuming complete linkage equilibrium between SNPs which are more than " << _windowSize / 1e6 << "Mb away from each other)" << std::endl;
    if (massocSblup(_options.sblupLambda, bJ)) {
        std::string filename = _out + ".sblup.cojo";
        LOGGER << "Saving the joint analysis result of " << _include.size() << " SNPs to [" + filename + "] ..." << std::endl;
        std::ofstream ofile(filename.c_str());
        if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
        for (j = 0; j < _include.size(); j++) {
            // change here: convert from u to b before writing to file
            ofile << _snp_name[_include[j]] << "\t" << _ref_A[_include[j]] << "\t" << _statistics.beta[j] << "\t" << bJ[j] / sqrt(_statistics.MSX[j]) << std::endl;
        }
        ofile.close();
    } else LOGGER.e(0, "Jacobi iteration cannot converge. You can increase the maximum number of iterations by the option --massoc-sblup-maxit.");
}

bool COJOWorkflow::massocSblup(double lambda, eigenVector& bJ) {
    SBLUP::StandardizedReader<eigenVector::Scalar> reader = [this](int index) {
        eigenVector x(_keep.size());
        makex_eigenVector_std(index, x, false, sqrt(_statistics.MSXB[index]));
        return x;
    };
    SBLUP::Input<eigenVector::Scalar> input{
        _statistics.MSX,
        _statistics.Nd,
        _statistics.MSXB,
        _statistics.originalN,
        _statistics.beta,
        _include,
        _chr,
        _bp,
        static_cast<int>(_keep.size()),
        _windowSize,
        lambda,
        reader,
    };
    bJ = SBLUP::estimate(input);
    return true;
}
