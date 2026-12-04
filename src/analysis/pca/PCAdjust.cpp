#include "analysis/pca/PCAdjust.h"

#include "analysis/stat/StatLib.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <functional>
#include <istream>
#include <iterator>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

void PCAdjust::writeAdjusted(std::ostream& out, const std::vector<AdjustedRecord>& records) {
    out << "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx" << std::endl;
    for (const AdjustedRecord& record : records) {
        out << record.SNP << "\t" << record.A1 << "\t" << record.A2 << "\t" << record.freq
            << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << "\t" << record.sampleSize
            << "\t" << record.adjustedBeta << "\t" << record.bzx << std::endl;
    }
}

void PCAdjust::readFirstColumn(std::istream& input, const std::function<void(int)>& warn,
                               const std::function<void(const std::string&)>& consume) {
    int lineNumber = 0;
    std::string line;
    while (std::getline(input, line)) {
        lineNumber++;
        std::istringstream linebuf(line);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> lineElements(begin, end);
        if (lineElements.size() > 1) warn(lineNumber);
        consume(lineElements[0]);
    }
}

int PCAdjust::windowEnd(int start, const std::vector<int>& remain,
                        const std::vector<int>& chromosomes, const std::vector<int>& positions,
                        int windowSize) {
    int numRemain = remain.size();
    if (start < 0 || start >= numRemain) return numRemain - 1;
    int snp_index = start, snp_test_start = remain[start], snp_test_end = 0;

    while (1) {
        snp_index++;
        if (snp_index >= numRemain) break;
        snp_test_end = remain[snp_index];
        if (chromosomes[snp_test_end] == chromosomes[snp_test_start] && abs(positions[snp_test_end] - positions[snp_test_start]) < windowSize) {
            continue;
        } else break;
    }
    return --snp_index;
}

void PCAdjust::adjust(const Input& input,
                      const std::function<void(int, Eigen::VectorXd&)>& readGenotype,
                      const Eigen::VectorXd& bzy, const Eigen::VectorXd& bxyHat,
                      Eigen::VectorXd& bzyAdj, Eigen::VectorXd& bzxHat) {
    int numSnp = input.include.size(), numSamples = input.sampleCount, ncovar = input.metaBeta.cols();

    // Estimate var(z)
    Eigen::VectorXd msx(numSnp);
    Eigen::VectorXd msxStd(numSnp);
    for (int i = 0; i < numSnp; i++) {
        Eigen::VectorXd genotypes(numSamples);
        // The callback reads include positions, not the genotype indices in include.
        readGenotype(i, genotypes);
        msx(i) = genotypes.squaredNorm() / (double)(numSamples - 1);
        // A monomorphic marker has no standardized genotype; keeping a unit
        // scale avoids the 0/0 that used to turn the whole window into NaN.
        msxStd(i) = msx(i) > 0.0 ? std::sqrt(msx(i)) : 1.0;
    }

    // Open the window
    int snp_start = -1, snp_end = -1, snp_buf1_start = -1, snp_buf1_end = -1, snp_buf2_start = -1, snp_buf2_end = -1;
    snp_start = 0;
    snp_end = PCAdjust::windowEnd(snp_start, input.include, input.chromosomes, input.positions, input.windowSize);
    snp_buf2_start = snp_end + 1;
    snp_buf2_end = PCAdjust::windowEnd(snp_buf2_start, input.include, input.chromosomes, input.positions, input.windowSize);
    // adjust SNP effects
    Eigen::VectorXd bxy_adj(ncovar);
    for (int i = 0; i < ncovar; i++) bxy_adj(i) = bxyHat(i) / input.eigenvalues[i];
    Eigen::VectorXd snp_delta = (input.metaBeta.array() * input.metaN.array()).matrix() * bxy_adj;

    Eigen::VectorXd bxy_adj2(ncovar);
    for (int i = 0; i < ncovar; i++) bxy_adj2(i) = 1 / input.eigenvalues[i];
    Eigen::VectorXd snp_delta2 = (input.metaBeta.array() * input.metaN.array()).matrix() * bxy_adj2;

    // determine start and end of each chromosome
    std::vector<int> chr_start_index, chr_end_index;
    chr_start_index.push_back(input.chromosomes[0]);
    for (int i = 1, j = 0; i < numSnp; i++) {
        if (input.chromosomes[i] == chr_start_index[j]) continue;
        chr_start_index.push_back(i);
        chr_end_index.push_back(i - 1);
    }
    chr_end_index.push_back(numSnp - 1);
    int nchr = chr_start_index.size();

    Eigen::MatrixXd x_sub, x_sub_buf2;
    Eigen::MatrixXd ztz_buf1, ztz_in, ztz_buf2;
    while (1) {
        int numSnpInLeftBuffer = snp_buf1_end - snp_buf1_start + 1, numSnpInWindow = snp_end - snp_start + 1, numSnpInRightBuffer = snp_buf2_end - snp_buf2_start + 1;

        Eigen::VectorXd genotypes(numSamples);

        if (numSnpInLeftBuffer == 1) {
            // the first iteration
            // re-code for SNPs in the window
            x_sub.resize(numSamples, numSnpInWindow);
            for (int i = snp_start; i <= snp_end; i++) {
                readGenotype(i, genotypes);
                genotypes = genotypes / msxStd(i);
                x_sub.col(i - snp_start) = genotypes;
            }
        } else {
            x_sub = x_sub_buf2;
        }
        // buf 1
        if (numSnpInLeftBuffer > 1) {
            ztz_buf1 = ztz_buf2.transpose();
        }
        // within window
        ztz_in = x_sub.transpose() * x_sub / (double)(numSamples - 1);
        // buf 2
        if (numSnpInRightBuffer > 1) {
            // re-code for SNPs in the left buf window
            x_sub_buf2.resize(numSamples, numSnpInRightBuffer);
            for (int i = snp_buf2_start; i <= snp_buf2_end; i++) {
                readGenotype(i, genotypes);
                genotypes = genotypes / msxStd(i);
                x_sub_buf2.col(i - snp_buf2_start) = genotypes;
            }
            ztz_buf2 = x_sub.transpose() * x_sub_buf2 / (double)(numSamples - 1);
        }
        // adjust SNP effect
        Eigen::VectorXd left_effect(numSnpInWindow), within_effect(numSnpInWindow), right_effect(numSnpInWindow);
        left_effect.setZero(numSnpInWindow);
        within_effect.setZero(numSnpInWindow);
        right_effect.setZero(numSnpInWindow);
        if (numSnpInLeftBuffer > 1) left_effect = (ztz_buf1 * snp_delta.segment(snp_buf1_start, numSnpInLeftBuffer)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        within_effect = (ztz_in * snp_delta.segment(snp_start, numSnpInWindow)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        if (numSnpInRightBuffer > 1) right_effect = (ztz_buf2 * snp_delta.segment(snp_buf2_start, numSnpInRightBuffer)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        Eigen::VectorXd bzy_delta(numSnpInWindow);
        int nsnp_region = numSnpInWindow;
        if (numSnpInLeftBuffer > 1) nsnp_region += numSnpInLeftBuffer;
        if (numSnpInRightBuffer > 1) nsnp_region += numSnpInRightBuffer;
        bzy_delta = bzy.segment(snp_start, numSnpInWindow) - (left_effect + within_effect + right_effect) / (double)nsnp_region;
        bzyAdj.segment(snp_start, numSnpInWindow) = bzy_delta;

        // Test bzx
        Eigen::VectorXd t1(numSnpInWindow), t2(numSnpInWindow), t3(numSnpInWindow);
        t1.setZero(numSnpInWindow);
        t2.setZero(numSnpInWindow);
        t3.setZero(numSnpInWindow);
        if (numSnpInLeftBuffer > 1) t1 = (ztz_buf1 * snp_delta2.segment(snp_buf1_start, numSnpInLeftBuffer)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        t2 = (ztz_in * snp_delta2.segment(snp_start, numSnpInWindow)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        if (numSnpInRightBuffer > 1) t3 = (ztz_buf2 * snp_delta2.segment(snp_buf2_start, numSnpInRightBuffer)).array() / msxStd.segment(snp_start, numSnpInWindow).array();
        Eigen::VectorXd bzx_delta(numSnpInWindow);
        bzx_delta = (t1 + t2 + t3) / (double)nsnp_region;
        bzxHat.segment(snp_start, numSnpInWindow) = bzx_delta;

        // move the window
        if (snp_end == numSnp - 1) break;
        bool end_chr_flag1 = false, end_chr_flag2 = false;
        for (int i = 0; i < nchr; i++) {
            if (snp_end == chr_end_index[i])
                end_chr_flag1 = true;
            if (snp_buf2_end == chr_end_index[i])
                end_chr_flag2 = true;
        }
        if (end_chr_flag1) {
            snp_buf1_start = snp_buf1_end = -1;
            snp_start = snp_end + 1;
            snp_end = PCAdjust::windowEnd(snp_start, input.include, input.chromosomes, input.positions, input.windowSize);
            snp_buf2_start = snp_end + 1;
            snp_buf2_end = PCAdjust::windowEnd(snp_buf2_start, input.include, input.chromosomes, input.positions, input.windowSize);
        } else if (end_chr_flag2) {
            snp_buf1_start = snp_start;
            snp_buf1_end = snp_end;
            snp_start = snp_buf2_start;
            snp_end = snp_buf2_end;
            snp_buf2_start = snp_buf2_end = -1;
        } else {
            snp_buf1_start = snp_start;
            snp_buf1_end = snp_end;
            snp_start = snp_buf2_start;
            snp_end = snp_buf2_end;
            snp_buf2_start = snp_end + 1;
            snp_buf2_end = PCAdjust::windowEnd(snp_buf2_start, input.include, input.chromosomes, input.positions, input.windowSize);
        }
    }
}

std::vector<std::string> PCAdjust::updateSnpFreq(const std::vector<std::string>& metaNames,
                                                 const std::vector<int>& remain,
                                                 const std::map<std::string, int>& snpNameMap,
                                                 const std::vector<double>& referenceFreq,
                                                 Eigen::MatrixXd& metaFreq,
                                                 const std::vector<std::vector<bool>>& snpFlags,
                                                 int npheno) {
    int nsnp = remain.size();
    std::vector<std::string> afsnps;

    for (int i = 0; i < nsnp; i++) {
        std::string snpbuf = metaNames[remain[i]];
        int refsnp_index = 0;
        double a1_freq = 0.0;
        bool freq_flag = false;
        std::map<std::string, int>::const_iterator iter_ref;
        iter_ref = snpNameMap.find(snpbuf);
        if (iter_ref != snpNameMap.end()) {
            refsnp_index = iter_ref->second;
            a1_freq = referenceFreq[refsnp_index] / 2;
            freq_flag = true;
        }

        for (int j = 0; j < npheno; j++) {
            if (!snpFlags[j][remain[i]]) continue;
            if (!std::isnan(metaFreq(remain[i], j))) {
                if (!freq_flag) a1_freq = metaFreq(remain[i], j);
                freq_flag = true;
            }
            metaFreq(remain[i], j) = a1_freq;
        }

        for (int j = 0; (j < npheno) & freq_flag; j++) {
            if (!snpFlags[j][remain[i]]) continue;
            if (std::isnan(metaFreq(remain[i], j)))
                metaFreq(remain[i], j) = a1_freq;
        }

        if (!freq_flag) {
            afsnps.push_back(snpbuf);
        }
    }

    return afsnps;
}

void PCAdjust::restrictEffects(const std::map<std::string, int>& metaSnpNameMap,
                               const std::vector<std::string>& snpNames,
                               const std::vector<int>& remain, Eigen::MatrixXd& freq,
                               Eigen::MatrixXd& beta, Eigen::MatrixXd& se, Eigen::MatrixXd& sampleSizes,
                               Eigen::VectorXd& bzy, Eigen::VectorXd& bzySe,
                               Eigen::VectorXd& bzyN, int ncovar) {
    int numRemain = remain.size();
    Eigen::MatrixXd freqTmp(numRemain, 1), betaTmp(numRemain, ncovar), seTmp(numRemain, ncovar), nTmp(numRemain, ncovar);

    bzy.resize(numRemain);
    bzySe.resize(numRemain);
    bzyN.resize(numRemain);
    #pragma omp parallel for
    for (int i = 0; i < numRemain; i++) {
        auto iter = metaSnpNameMap.find(snpNames[remain[i]]);
        freqTmp(i, 0) = freq(iter->second, 1);
        bzy(i) = beta(iter->second, 0);
        bzySe(i) = se(iter->second, 0);
        bzyN(i) = sampleSizes(iter->second, 0);
        for (int j = 0; j < ncovar; j++) {
            betaTmp(i, j) = beta(iter->second, j + 1);
            seTmp(i, j) = se(iter->second, j + 1);
            nTmp(i, j) = sampleSizes(iter->second, j + 1);
        }
    }

    freq.resize(numRemain, 1);
    beta.resize(numRemain, ncovar);
    se.resize(numRemain, ncovar);
    sampleSizes.resize(numRemain, ncovar);
    freq = freqTmp;
    beta = betaTmp;
    se = seTmp;
    sampleSizes = nTmp;
}

double PCAdjust::estimateSampleSize(const std::vector<int>& remain, const Eigen::VectorXd& freq,
                                    const Eigen::VectorXd& beta, const Eigen::VectorXd& se,
                                    Eigen::VectorXd& sampleSizes, double phenotypicVariance) {
    int i = 0, m1 = remain.size(), m2 = sampleSizes.size();

    sampleSizes.resize(m2);
    sampleSizes.setZero(m2);
    for (i = 0; i < m1; i++) {
        double vf = 2 * freq(remain[i]) * (1 - freq(remain[i]));
        // A monomorphic marker has no genetic variance and therefore no
        // sample-size estimate; leaving it at zero keeps the median finite.
        if (vf <= 0.0) continue;
        sampleSizes(remain[i]) = (phenotypicVariance - vf * beta(remain[i]) * beta(remain[i])) / (vf * se(remain[i]) * se(remain[i])) + 1.0;
    }

    Eigen::VectorXd sampleSizesSorted(sampleSizes);
    std::stable_sort(sampleSizesSorted.data(), sampleSizesSorted.data() + m2);
    double nO = StatLib::quantile(sampleSizesSorted, 0.50);

    return nO;
}

double PCAdjust::estimatePcEffect(const std::vector<int>& remain, const Eigen::VectorXd& bzy,
                                  const Eigen::VectorXd& bzyFreq, Eigen::VectorXd& bzx,
                                  const Eigen::VectorXd& bzxFreq, const Eigen::VectorXd& bzxN,
                                  double nO, int totalMarkerCount, double eigenvalue) {
    int i = 0, numRemain = remain.size();
    double bxy = 0.0;

    for (i = 0; i < numRemain; i++) {
        double vf1 = 2 * bzxFreq(remain[i]) * (1 - bzxFreq(remain[i]));
        double vf2 = 2 * bzyFreq(remain[i]) * (1 - bzyFreq(remain[i]));
        double b1 = sqrt(vf1) * bzx(remain[i]), b2 = sqrt(vf2) * bzy(remain[i]);
        bxy += b1 * b2 * bzxN(remain[i]);
        bzx(remain[i]) = b1;
    }
    bxy *= nO / ((double)totalMarkerCount * eigenvalue);

    return bxy;
}
