#ifndef MBAT_H
#define MBAT_H

#include "analysis/SBAT.h"

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace MBAT {
    struct AssociationResult {
        int eigenvalueCount;
        double chisq;
        double pvalue;
    };

    struct SetResult {
        int count;
        double fastbatChisq;
        double fastbatPvalue;
        int eigenvalueCount;
        double mbatChisq;
        double mbatPvalue;
        double combinedPvalue;
        double topPvalue;
        std::string topName;
        std::vector<int> subset;
        bool multiSNP;
    };

    struct SetOutputRecord {
        std::string name;
        int count;
        std::string topName;
        double topPvalue;
        int eigenvalueCount;
        double mbatChisq;
        double combinedPvalue;
        double mbatPvalue;
        double fastbatChisq;
        double fastbatPvalue;
    };

    struct GeneOutputRecord {
        std::string name;
        int chromosome;
        int start;
        int end;
        int count;
        std::string snpStart;
        std::string snpEnd;
        std::string topName;
        double topPvalue;
        int eigenvalueCount;
        double mbatChisq;
        double combinedPvalue;
        double mbatPvalue;
        double fastbatChisq;
        double fastbatPvalue;
    };

    void writeSetHeader(std::ostream &out, bool printAll);
    void writeSetRow(std::ostream &out, const SetOutputRecord &record, bool printAll);
    void writeGeneHeader(std::ostream &out, bool printAll);
    void writeGeneRow(std::ostream &out, const GeneOutputRecord &record, bool printAll);
    double combinedPvalue(double mbatPvalue, double fastbatPvalue);
    void svdDecomposition(Eigen::MatrixXf &matrix, double proportion, int &eigenvalueCount,
                          Eigen::VectorXd &eigenvaluesUsed, Eigen::MatrixXd &vectorsUsed);
    AssociationResult association(Eigen::MatrixXf &correlation, double proportion,
                                  const Eigen::VectorXd &zscores);
    AssociationResult singletonAssociation(double zscore);
    SetResult evaluateSet(const std::vector<int> &indices, const std::vector<std::string> &snpNames,
                          const std::vector<double> &snpPvalues, const std::vector<double> &beta,
                          const std::vector<double> &betaSe, const std::vector<double> &snpChisq,
                          double gamma, double cutoff,
                          const std::function<SBAT::Result(const std::vector<int> &)> &lambdaCalculator);
}

#endif
