#include "analysis/PCAdjust.h"

#include "infra/CommFunc.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <map>
#include <ostream>
#include <string>
#include <vector>

void PCAdjust::writeAdjusted(std::ostream &out, const std::vector<AdjustedRecord> &records) {
    out << "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx" << std::endl;
    for(const AdjustedRecord &record : records) {
        out << record.SNP << "\t" << record.A1 << "\t" << record.A2 << "\t" << record.freq
            << "\t" << record.b << "\t" << record.se << "\t" << record.p << "\t" << record.N
            << "\t" << record.bC << "\t" << record.bzx << std::endl;
    }
}

int PCAdjust::windowEnd(int start, const std::vector<int> &remain,
                        const std::vector<int> &chromosomes, const std::vector<int> &positions,
                        int windowSize) {
    int m = remain.size();
    if(start < 0 || start >= m) return m - 1;
    int snp_index = start, snp_test_start = remain[start], snp_test_end = 0;

    while(1) {
        snp_index++;
        if(snp_index>=m) break;
        snp_test_end = remain[snp_index];
        if(chromosomes[snp_test_end] == chromosomes[snp_test_start] && abs(positions[snp_test_end] - positions[snp_test_start]) < windowSize) {
            continue;
        }
        else break;
    }
    return --snp_index;
}

std::vector<std::string> PCAdjust::updateSnpFreq(const std::vector<std::string> &metaNames,
                                                 const std::vector<int> &remain,
                                                 const std::map<std::string, int> &snpNameMap,
                                                 const std::vector<double> &referenceFreq,
                                                 Eigen::MatrixXd &metaFreq,
                                                 const std::vector<std::vector<bool>> &snpFlags,
                                                 int npheno) {
    int nsnp = remain.size();
    std::vector<std::string> afsnps;

    for(int i = 0; i < nsnp; i++) {
        std::string snpbuf = metaNames[remain[i]];
        int refsnp_index = 0;
        double a1_freq = 0.0;
        bool freq_flag = false;
        std::map<std::string, int>::const_iterator iter_ref;
        iter_ref = snpNameMap.find(snpbuf);
        if(iter_ref != snpNameMap.end()) {
            refsnp_index = iter_ref->second;
            a1_freq = referenceFreq[refsnp_index]/2;
            freq_flag = true;
        }

        for(int j = 0; j < npheno; j++) {
            if(!snpFlags[j][remain[i]]) continue;
            if(!std::isnan(metaFreq(remain[i], j))) {
                if(!freq_flag) a1_freq = metaFreq(remain[i], j);
                freq_flag = true;
            }
            metaFreq(remain[i], j) = a1_freq;
        }

        for(int j = 0; (j < npheno) & freq_flag; j++) {
            if(!snpFlags[j][remain[i]]) continue;
            if(std::isnan(metaFreq(remain[i], j)))
                metaFreq(remain[i], j) = a1_freq;
        }

        if(!freq_flag) {
            afsnps.push_back(snpbuf);
        }
    }

    return afsnps;
}

void PCAdjust::restrictEffects(const std::map<std::string, int> &metaSnpNameMap,
                               const std::vector<std::string> &snpNames,
                               const std::vector<int> &remain, Eigen::MatrixXd &freq,
                               Eigen::MatrixXd &beta, Eigen::MatrixXd &se, Eigen::MatrixXd &N,
                               Eigen::VectorXd &bzy, Eigen::VectorXd &bzySe,
                               Eigen::VectorXd &bzyN, int ncovar) {
    int m = remain.size();
    Eigen::MatrixXd freqTmp(m, 1), betaTmp(m, ncovar), seTmp(m, ncovar), nTmp(m, ncovar);

    bzy.resize(m); bzySe.resize(m); bzyN.resize(m);
    #pragma omp parallel for
    for(int i = 0; i < m; i++) {
        std::map<std::string, int>::const_iterator iter = metaSnpNameMap.find(snpNames[remain[i]]);
        freqTmp(i, 0) = freq(iter->second, 1);
        bzy(i) = beta(iter->second, 0); bzySe(i) = se(iter->second, 0);
        bzyN(i) = N(iter->second, 0);
        for(int j = 0; j < ncovar; j++) {
            betaTmp(i, j) = beta(iter->second, j+1);
            seTmp(i, j) = se(iter->second, j+1);
            nTmp(i, j) = N(iter->second, j+1);
        }
    }

    freq.resize(m, 1); beta.resize(m, ncovar); se.resize(m, ncovar); N.resize(m,ncovar);
    freq = freqTmp; beta = betaTmp; se = seTmp; N = nTmp;
}

double PCAdjust::estimateSampleSize(const std::vector<int> &remain, const Eigen::VectorXd &freq,
                                    const Eigen::VectorXd &beta, const Eigen::VectorXd &se,
                                    Eigen::VectorXd &sampleSizes, double Vp) {
    int i = 0, m1 = remain.size(), m2 = sampleSizes.size();

    sampleSizes.resize(m2); sampleSizes.setZero(m2);
    for(i = 0; i < m1; i++) {
        double vf = 2*freq(remain[i])*(1-freq(remain[i]));
        sampleSizes(remain[i]) = (Vp - vf*beta(remain[i])*beta(remain[i]))/(vf*se(remain[i])*se(remain[i])) + 1.0;
    }

    Eigen::VectorXd sampleSizesSorted(sampleSizes);
    std::stable_sort(sampleSizesSorted.data(), sampleSizesSorted.data()+m2);
    double nO = CommFunc::quantile(sampleSizesSorted, 0.50);

    return nO;
}

double PCAdjust::estimatePcEffect(const std::vector<int> &remain, const Eigen::VectorXd &bzy,
                                  const Eigen::VectorXd &bzyFreq, Eigen::VectorXd &bzx,
                                  const Eigen::VectorXd &bzxFreq, const Eigen::VectorXd &bzxN,
                                  double nO, int totalMarkerCount, double eigenvalue) {
    int i = 0, m = remain.size();
    double bxy = 0.0;

    for(i = 0; i < m; i++) {
        double vf1 = 2*bzxFreq(remain[i])*(1-bzxFreq(remain[i]));
        double vf2 = 2*bzyFreq(remain[i])*(1-bzyFreq(remain[i]));
        double b1 = sqrt(vf1)*bzx(remain[i]), b2 = sqrt(vf2)*bzy(remain[i]);
        bxy += b1*b2*bzxN(remain[i]);
        bzx(remain[i]) = b1;
    }
    bxy *= nO/((double)totalMarkerCount*eigenvalue);

    return bxy;
}
