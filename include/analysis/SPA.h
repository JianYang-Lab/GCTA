#pragma once

#include <Eigen/Core>

#include <cstdint>
#include <vector>

struct SPARes {
    double p_adj;
    double pval;
    double score;
    bool bConverge;
};

class SPA {
  public:
    SPA(
        const Eigen::VectorXd& mu,
        double observedStatistic,
        double qinv,
        const Eigen::Ref<const Eigen::VectorXd>& rgen,
        const std::vector<uint32_t>& index);

    void saddleProb(SPARes* res);

  private:
    double observedStatisticValue, inverseObservedStatistic;
    double gPos, gNeg;
    Eigen::ArrayXd mu;
    int nSample;
    Eigen::ArrayXd mu1muG;
    Eigen::ArrayXd geno;
    bool bFast;
    Eigen::ArrayXd muNZ;
    Eigen::ArrayXd mu1muNZG;
    Eigen::ArrayXd gNZ;
    double NAmu;
    double NAsigma;

    double K1adj(double t1, double observedStatistic);
    double K2(double t1);
    double Korg(double t1);

    struct KS {
        double k1;
        double k2;
    };
    inline void KorgK2(double t1, KS* ks);
    double getSaddleProb(double zeta, double observedStatistic);

    struct K1Res {
        double root;
        int nIter;
        bool bConverge;
    };
    K1Res getRootK1(double init, double observedStatistic, double thresh = 0.0001220703, int maxIter = 1000);
};
