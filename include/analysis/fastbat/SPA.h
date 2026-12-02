#pragma once

#include <Eigen/Core>

#include <cstdint>
#include <vector>

struct SPARes {
    double adjustedPvalue;
    double pval;
    double score;
    bool bConverge;
};

class SPA {
  public:
    SPA(
        const Eigen::VectorXd& initial_mu,
        double observedStatistic,
        double qinv,
        const Eigen::Ref<const Eigen::VectorXd>& rgen,
        const std::vector<uint32_t>& index);

    void saddleProb(SPARes* res);

  private:
    double observedStatisticValue, inverseObservedStatistic;
    double positiveGenotypeSum, negativeGenotypeSum;
    Eigen::ArrayXd mu;
    int sampleCount;
    Eigen::ArrayXd binomialVarianceGenotypeSquared;
    Eigen::ArrayXd geno;
    bool useSparseApproximation;
    Eigen::ArrayXd nonZeroMu;
    Eigen::ArrayXd nonZeroBinomialVarianceGenotypeSquared;
    Eigen::ArrayXd nonZeroGenotype;
    double missingGenotypeMu;
    double missingGenotypeSigma;

    double K1adj(double t1, double observedStatistic);
    double K2(double t1);
    double Korg(double t1);

    struct CumulantValues {
        double firstCumulant;
        double secondCumulant;
    };
    inline void KorgK2(double t1, CumulantValues* ks);
    double getSaddleProb(double zeta, double observedStatistic);

    struct RootSearchResult {
        double root;
        int nIter;
        bool bConverge;
    };
    RootSearchResult getRootK1(double init, double observedStatistic, double thresh = 0.0001220703, int maxIter = 1000);
};
