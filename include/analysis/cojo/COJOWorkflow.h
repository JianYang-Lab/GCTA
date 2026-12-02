#pragma once

#include "analysis/grm/SparseComponents.h"

#include "individual/GenotypeData.h"

#include <cstdint>
#include <string>
#include <vector>

// Terminal driver for the COJO analyses: stepwise, forward and backward model
// selection, conditional analysis on a given SNP list and SBLUP. It takes over
// the genotype data base slice so the conditional models operate on the same
// marker and sample state as the summary statistics they read.
class COJOWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Select,
        Conditional,
        Sblup,
    };

    struct Options {
        Operation operation = Operation::Select;
        std::string summaryFile;                // --cojo-file
        std::string givenSnplistFile;           // --cojo-cond list
        int windowSize = 10000000;              // --cojo-wind in bp
        double pCutoff = 5e-8;                  // --cojo-p
        double collinearity = 0.9;              // --cojo-collinear
        int64_t topSnps = -1;                   // --cojo-top-SNPs
        bool jointOnly = false;                 // --cojo-joint
        bool genomicControl = false;            // --cojo-gc
        double genomicControlValue = -1;        // --cojo-gc value
        bool actualGenotypes = false;           // --cojo-actual-geno
        int selectionAlgorithm = 0;             // 0 stepwise/slct, 1 forward, 2 backward
        double conditionalOutputThreshold = -1; // legacy g_massoc_out_thresh
        double frequencyThreshold = 0.2;        // legacy freq_thresh
        double sblupLambda = -1;                // --cojo-sblup value
    };

    COJOWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void runMassocSlct();
    void runMassocCond();
    void runMassocSblup();
    void readFixedSnp(std::string snplistfile, std::string msg, std::vector<int>& pgiven,
                      std::vector<int>& remain);
    void stepwiseSlct(std::vector<int>& slct, std::vector<int>& remain, eigenVector& conditionalBeta,
                      eigenVector& conditionalSe, eigenVector& conditionalP, int algorithm, uint64_t topSnps);
    bool slctEntry(std::vector<int>& slct, std::vector<int>& remain, eigenVector& conditionalBeta,
                   eigenVector& conditionalSe, eigenVector& conditionalP);
    void slctStay(std::vector<int>& slct, eigenVector& jointBeta, eigenVector& jointSe,
                  eigenVector& jointP);
    void massocJoint(const std::vector<int>& indx, eigenVector& jointBeta, eigenVector& jointSe,
                     eigenVector& jointP);
    void massocCond(const std::vector<int>& slct, const std::vector<int>& remain,
                    eigenVector& conditionalBeta, eigenVector& conditionalSe, eigenVector& conditionalP);
    bool initB(const std::vector<int>& indx);
    void initZ(const std::vector<int>& indx);
    bool insertBAndZ(const std::vector<int>& indx, int insert_indx);
    void eraseBAndZ(const std::vector<int>& indx, int erase_indx);
    void ldRval(const std::vector<int>& indx, eigenMatrix& rval);
    bool massocSblup(double lambda, eigenVector& jointBeta);
    void massocSlctOutput(bool joint_only, std::vector<int>& slct, eigenVector& jointBeta,
                          eigenVector& jointSe, eigenVector& jointP, eigenMatrix& rval);
    void massocCondOutput(std::vector<int>& remain, eigenVector& conditionalBeta, eigenVector& conditionalSe,
                          eigenVector& conditionalP);

    Options options_;
    GenotypeData::SummaryStatistics statistics_;
    bool actualGeno_ = false;
    int windowSize_ = 0;
    double pCutoff_ = 0.0;
    double collinear_ = 0.0;
    int snpnumBackward_ = 0;
    int snpnumCollinear_ = 0;
    eigenSparseMat sampleSizeWeightedLd_;
    eigenSparseMat ldMatrix_;
    eigenSparseMat inverseSampleSizeWeightedLd_;
    eigenSparseMat inverseLd_;
    eigenVector genotypeVarianceSampleSize_;
    eigenSparseMat sampleSizeWeightedReferenceLd_;
    eigenSparseMat referenceLd_;
};
