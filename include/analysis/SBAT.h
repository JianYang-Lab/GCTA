#ifndef SBAT_H
#define SBAT_H

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace SBAT {
    struct Result {
        Eigen::MatrixXf correlation;
        std::vector<int> subset;
        int count;
        Eigen::VectorXd eigenvalues;
    };

    struct Segment {
        std::vector<int> indices;
        int chromosome;
        int start;
        int end;
    };

    struct Locus {
        std::string name;
        int chromosome;
        int position;
    };

    struct GeneRegion {
        int chromosome;
        int start;
        int end;
    };

    struct GeneAnnotation {
        std::vector<std::string> names;
        std::vector<int> chromosomes;
        std::vector<int> starts;
        std::vector<int> ends;
    };

    struct GeneMapping {
        std::string start;
        std::string end;
    };

    struct FastBATResult {
        double chisq;
        double pvalue;
    };

    struct SetResult {
        int count;
        double chisq;
        double pvalue;
        double topPvalue;
        std::string topName;
        std::vector<int> subset;
        bool multiSNP;
    };

    struct SetRecord {
        std::string name;
        int count;
        double chisq;
        double pvalue;
        double topPvalue;
        std::string topName;
    };

    struct GeneRecord {
        std::string name;
        int chromosome;
        int start;
        int end;
        int count;
        std::string snpStart;
        std::string snpEnd;
        double chisq;
        double pvalue;
        double topPvalue;
        std::string topName;
    };

    struct SegmentRecord {
        int chromosome;
        int start;
        int end;
        int count;
        double chisq;
        double pvalue;
        double topPvalue;
        std::string topName;
    };

    struct RetainedSubset {
        std::string label;
        std::vector<std::string> snpNames;
    };

    GeneAnnotation readGeneAnnotation(const std::string &filename);
    void writeFastBAT(std::ostream &out, const std::vector<SetRecord> &records);
    void writeGeneFastBAT(std::ostream &out, const std::vector<GeneRecord> &records);
    void writeSegmentFastBAT(std::ostream &out, const std::vector<SegmentRecord> &records);
    void writeRetainedSubset(std::ostream &out, const RetainedSubset &subset);

    std::vector<int> removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff);
    Result calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff);
    FastBATResult evaluateFastBAT(const std::vector<double> &chisq, double initialChisq, double cutoff,
                                  const Result &lambda);
    SetResult evaluateSet(const std::vector<int> &indices, const std::vector<std::string> &snpNames,
                          const std::vector<double> &snpPvalues, const std::vector<double> &snpChisq,
                          double cutoff, const std::function<Result(const std::vector<int> &)> &lambdaCalculator);
    std::vector<GeneMapping> mapGenes(const std::vector<Locus> &snps, const std::vector<GeneRegion> &genes,
                                      int window);
    std::vector<Segment> makeSegments(const std::vector<int> &include, const std::vector<int> &chromosomes,
                                      const std::vector<int> &positions, int segmentSize);
}

#endif
