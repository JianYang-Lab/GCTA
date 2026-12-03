#include "analysis/fastbat/SPA.h"

#include "analysis/stat/StatLib.h"

#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

double SPA::K1adj(double t1, double observedStatistic) {
    if (useSparseApproximation) {
        double sumTerm = ((nonZeroMu * nonZeroGenotype) / ((1.0 - nonZeroMu) * (-nonZeroGenotype * t1).exp() + nonZeroMu)).sum();
        return sumTerm + missingGenotypeMu + missingGenotypeSigma * t1 - observedStatistic;
    } else {
        return ((mu * geno) / ((1.0 - mu) * (-geno * t1).exp() + mu)).sum() - observedStatistic;
    }
}

double SPA::K2(double t1) {
    if (useSparseApproximation) {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(nonZeroGenotype.size());
        div21.resize(nonZeroGenotype.size());
        genot1exp = (-nonZeroGenotype * t1).exp();
        div21 = (nonZeroBinomialVarianceGenotypeSquared * genot1exp) / ((1.0 - nonZeroMu) * genot1exp + nonZeroMu).square();
        return ((!div21.isNaN()).select(div21, 0)).sum() + missingGenotypeSigma;
    } else {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(geno.size());
        div21.resize(geno.size());
        genot1exp = (-geno * t1).exp();
        div21 = (binomialVarianceGenotypeSquared * genot1exp) / ((1.0 - mu) * genot1exp + mu).square();
        return ((!div21.isNaN()).select(div21, 0)).sum();
    }
}

double SPA::Korg(double t1) {
    return (1.0 - mu + mu * (geno * t1).exp()).log().sum();
}

inline void SPA::KorgK2(double t1, CumulantValues* ks) {
    if (useSparseApproximation) {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(nonZeroGenotype.size());
        div21.resize(nonZeroGenotype.size());
        genot1exp = (-nonZeroGenotype * t1).exp();
        div21 = (nonZeroBinomialVarianceGenotypeSquared * genot1exp) / ((1.0 - nonZeroMu) * genot1exp + nonZeroMu).square();
        ks->secondCumulant = ((!div21.isNaN()).select(div21, 0)).sum() + missingGenotypeSigma;
        ks->firstCumulant = (1.0 - nonZeroMu + nonZeroMu / genot1exp).log().sum() + missingGenotypeMu * t1 + 0.5 * missingGenotypeSigma * t1 * t1;
    } else {
        static thread_local Eigen::ArrayXd genot1exp, div21;
        genot1exp.resize(geno.size());
        div21.resize(geno.size());
        genot1exp = (-geno * t1).exp();
        div21 = (binomialVarianceGenotypeSquared * genot1exp) / ((1.0 - mu) * genot1exp + mu).square();
        ks->secondCumulant = ((!div21.isNaN()).select(div21, 0)).sum();
        ks->firstCumulant = (1.0 - mu + mu / genot1exp).log().sum();
    }
}

double SPA::getSaddleProb(double zeta, double observedStatistic) {
    CumulantValues ks;
    KorgK2(zeta, &ks);
    double firstCumulant = ks.firstCumulant;
    double secondCumulant = ks.secondCumulant;
    double pval = 0;
    if (std::isfinite(firstCumulant) && std::isfinite(secondCumulant)) {
        double scaledDiff = zeta * observedStatistic - firstCumulant;
        double rootTerm = sgn(zeta) * std::sqrt(2.0) * std::sqrt(scaledDiff);
        double wi = 1.0 / rootTerm;
        double secondTerm = zeta * std::sqrt(secondCumulant);
        double z_test = rootTerm + wi * std::log(secondTerm * wi);
        if (z_test > 0) {
            pval = StatLib::pnorm(z_test, false);
        } else {
            pval = StatLib::pnorm(z_test, true);
        }
    }
    return (pval);
}

SPA::RootSearchResult SPA::getRootK1(double init, double observedStatistic, double thresh, int maxIter) {
    RootSearchResult res;
    if (observedStatistic >= positiveGenotypeSum || observedStatistic <= negativeGenotypeSum) {
        res.root = std::numeric_limits<double>::infinity();
        res.nIter = 0;
        res.bConverge = true;
        return (res);
    } else {
        double t1 = init;
        double firstCumulantValue = K1adj(t1, observedStatistic);
        double prevJump = std::numeric_limits<double>::infinity();
        int nIter = 1;
        while (true) {
            double secondCumulantValue = K2(t1);
            double tnew = t1 - firstCumulantValue / secondCumulantValue;
            if (!std::isfinite(tnew)) {
                res.bConverge = false;
                break;
            }
            if (std::abs(tnew - t1) <= thresh) {
                res.bConverge = true;
                break;
            }
            if (nIter == maxIter) {
                res.bConverge = false;
                break;
            }
            double updatedFirstCumulant = K1adj(tnew, observedStatistic);
            if (sgn(firstCumulantValue) != sgn(updatedFirstCumulant)) {
                double absTnewT1 = std::abs(tnew - t1);
                if (absTnewT1 > prevJump - thresh) {
                    tnew = t1 + sgn(updatedFirstCumulant - firstCumulantValue) * prevJump * 0.5;
                    updatedFirstCumulant = K1adj(tnew, observedStatistic);
                    prevJump = prevJump * 0.5;
                } else {
                    prevJump = absTnewT1;
                }
            }
            nIter++;
            t1 = tnew;
            firstCumulantValue = updatedFirstCumulant;
        }
        res.root = t1;
        res.nIter = nIter;
        return (res);
    }
}

SPA::SPA(const Eigen::VectorXd& initial_mu, double observedStatistic, double qinv, const Eigen::Ref<const Eigen::VectorXd>& rgen, const std::vector<uint32_t>& index) {
    this->mu = initial_mu.array();
    sampleCount = initial_mu.size();
    this->observedStatisticValue = observedStatistic;
    this->inverseObservedStatistic = qinv;
    this->geno = rgen.array();
    positiveGenotypeSum = 0;
    negativeGenotypeSum = 0;
    for (int i = 0; i < sampleCount; i++) {
        double tgeno = geno[i];
        if (tgeno > 0) {
            positiveGenotypeSum += tgeno;
        } else {
            negativeGenotypeSum += tgeno;
        }
    }

    binomialVarianceGenotypeSquared = this->mu * (1.0 - this->mu) * geno.square();

    int nNZ = index.size();
    useSparseApproximation = false;
    if ((double)nNZ / sampleCount < 0.5) {
        useSparseApproximation = true;
        nonZeroMu.resize(nNZ);
        nonZeroBinomialVarianceGenotypeSquared.resize(nNZ);
        nonZeroGenotype.resize(nNZ);
        int curIndex = 0;
        for (int i = 0; i < nNZ; i++) {
            int tempIndex = index[i];
            nonZeroMu[curIndex] = this->mu[tempIndex];
            nonZeroBinomialVarianceGenotypeSquared[curIndex] = binomialVarianceGenotypeSquared[tempIndex];
            nonZeroGenotype[curIndex] = geno[tempIndex];
            curIndex++;
        }

        missingGenotypeMu = (qinv + observedStatistic) * 0.5 - (nonZeroGenotype * nonZeroMu).sum();
        missingGenotypeSigma = binomialVarianceGenotypeSquared.sum() - nonZeroBinomialVarianceGenotypeSquared.sum();
    }
}

void SPA::saddleProb(SPARes* res) {
    RootSearchResult observedRootResult = getRootK1(0, observedStatisticValue);
    RootSearchResult inverseRootResult = getRootK1(0, inverseObservedStatistic);
    if (observedRootResult.bConverge && inverseRootResult.bConverge) {
        double observedPvalue = getSaddleProb(observedRootResult.root, observedStatisticValue);
        double inversePvalue = getSaddleProb(inverseRootResult.root, inverseObservedStatistic);
        res->adjustedPvalue = std::abs(observedPvalue) + std::abs(inversePvalue);
        res->bConverge = true;
    } else {
        res->adjustedPvalue = std::numeric_limits<double>::quiet_NaN();
        res->bConverge = false;
    }

    if (res->adjustedPvalue != 0 && res->pval / res->adjustedPvalue > 1000) {
        res->adjustedPvalue = res->pval;
        res->bConverge = false;
    }
}
