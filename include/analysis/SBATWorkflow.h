#ifndef SBAT_WORKFLOW_H
#define SBAT_WORKFLOW_H

#include "data/GenotypeData.h"

#include <Eigen/Dense>

#include <cmath>
#include <string>
#include <vector>

// Terminal driver for the fastBAT set-based association tests: gene mapping,
// user supplied SNP sets and genomic segments. It takes over the genotype data
// base slice so the genotype readers operate on the same marker and sample
// state as the summary statistics they read.
class SBATWorkflow : public GenotypeData {
public:
    enum class Operation {
        Gene,
        Set,
        Segment,
    };

    struct Options {
        Operation operation = Operation::Gene;
        std::string summaryFile;              // --fastBAT
        std::string geneAnnotationFile;       // --fastBAT-gene-list
        std::string snpsetFile;               // --fastBAT-set-list
        int windowSize = 50000;               // --fastBAT-wind in bp
        int segmentSize = 100000;             // --fastBAT-seg in bp
        double ldCutoff = std::sqrt(0.9);     // --fastBAT-ld-cutoff (legacy default sqrt(0.9))
        bool writeSnpset = false;             // --fastBAT-write-snpset
        bool genomicControl = false;          // --cojo-gc
        double genomicControlValue = -1;      // --cojo-gc value
        double frequencyThreshold = 0.2;      // legacy freq_thresh
    };

    SBATWorkflow(GenotypeData &&data, Options options);

    void run();

private:
    void runGene();
    void runSet();
    void runSegment();
    void segmentBlocks(int seg_size, std::vector<std::vector<int>> &snp_set_indx,
                       std::vector<int> &set_chr, std::vector<int> &set_start_bp,
                       std::vector<int> &set_end_bp);
    void calculateLambda(std::vector<int> &snp_indx, Eigen::VectorXd &eigenval, int &snp_count,
                         double ld_cutoff, std::vector<int> &sub_indx);

    Options _options;
};

#endif
