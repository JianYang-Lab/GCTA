#ifndef MBAT_WORKFLOW_H
#define MBAT_WORKFLOW_H

#include "data/GenotypeData.h"

#include <Eigen/Dense>

#include <cmath>
#include <string>
#include <vector>

// Terminal driver for the mBAT-combo set-based association tests: gene mapping
// and user supplied SNP sets. It takes over the genotype data base slice so the
// genotype readers operate on the same marker and sample state as the summary
// statistics they read.
class MBATWorkflow : public GenotypeData {
public:
    enum class Operation {
        Gene,
        Set,
    };

    struct Options {
        Operation operation = Operation::Gene;
        std::string summaryFile;              // --mBAT-combo
        std::string geneAnnotationFile;       // --mBAT-gene-list
        std::string snpsetFile;               // --mBAT-set-list
        int windowSize = 50000;               // --mBAT-wind in bp
        double svdGamma = 0.9;                // --mBAT-svd-gamma
        double ldCutoff = std::sqrt(0.9);     // --fastBAT-ld-cutoff (shared with fastBAT)
        bool writeSnpset = false;             // --mBAT-write-snpset
        bool printAllP = false;               // --mBAT-print-all-p
        bool genomicControl = false;          // --cojo-gc
        double genomicControlValue = -1;      // --cojo-gc value
        double frequencyThreshold = 0.2;      // legacy freq_thresh
    };

    MBATWorkflow(GenotypeData &&data, Options options);

    void run();

private:
    void runGene();
    void runSet();
    void calculateLambda(std::vector<int> &snp_indx, Eigen::MatrixXf &rval, Eigen::VectorXd &eigenval, int &snp_count, double ld_cutoff, std::vector<int> &sub_indx);

    Options _options;
};

#endif
