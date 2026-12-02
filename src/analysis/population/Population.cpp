#include "analysis/population/Population.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

Population::MuResult Population::calculateMu(const MuInput& input) {
    std::vector<double> autoFac(input.keep.size(), 1.0);
    std::vector<double> xFac(input.keep.size(), 1.0);
    std::vector<double> fac(input.keep.size(), 0.5);
    bool noSexInfo = false;
    for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
        if (input.sex[input.keep[i]] == 1) {
            xFac[i] = 0.5;
        } else if (input.sex[input.keep[i]] == 2) {
            xFac[i] = 1.0;
        } else {
            xFac[i] = 1.0;
            noSexInfo = true;
        }
    }

    MuResult result;
    result.mu.resize(input.snpCount);
    #pragma omp parallel for
    for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
        const int marker = input.include[j];
        const std::vector<double>* weights = &autoFac;
        if (input.chromosomes[marker] == input.autosomeCount + 1) {
            weights = &xFac;
        } else if (input.chromosomes[marker] > input.autosomeCount + 1) {
            weights = &fac;
        }

        double fcount = 0.0;
        if (input.dosage) {
            for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
                const float value = input.genoDose[input.keep[i]][marker];
                if (value < 1e5) {
                    result.mu[marker] += (*weights)[i] * value;
                    fcount += (*weights)[i];
                }
            }
        } else {
            for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
                const int sample = input.keep[i];
                if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                    double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                    if (input.secondAlleles[marker] == input.referenceAlleles[marker]) {
                        value = 2.0 - value;
                    }
                    result.mu[marker] += (*weights)[i] * value;
                    fcount += (*weights)[i];
                }
            }
        }
        if (fcount > 0.0) result.mu[marker] /= fcount;
    }

    if (noSexInfo) {
        for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
            if (input.chromosomes[input.include[j]] == input.autosomeCount + 1) {
                result.missingSexOnX = true;
                break;
            }
        }
    }
    return result;
}

void Population::writePaa(const std::string& ancestralAlleleFile, const PaaInput& input,
                          const std::string& outputPrefix) {
    std::ifstream ancestralFile(ancestralAlleleFile);
    if (!ancestralFile) LOGGER.e(0, "cannot open the file [" + ancestralAlleleFile + "] to read.");

    LOGGER << "Reading ancestral alleles of the SNPs from [" + ancestralAlleleFile + "]." << std::endl;
    std::vector<std::string> ancestral(input.snpNameMap.size(), ".");
    const auto end = input.snpNameMap.end();
    std::string snp;
    std::string allele = ".";
    int count = 0;
    while (ancestralFile) {
        ancestralFile >> snp;
        if (ancestralFile.eof()) break;
        const auto found = input.snpNameMap.find(snp);
        ancestralFile >> allele;
        if (found != end && allele != ".") {
            ancestral[found->second] = allele;
            count++;
        }
    }
    ancestralFile.close();
    LOGGER << "Ancestral alleles for " << count << " SNPs are included from [" + ancestralAlleleFile + "]." << std::endl;

    LOGGER << "Calculating proportion of ancestral alleles ..." << std::endl;
    const int sampleCount = input.keep.size();
    std::vector<double> homAaRare(sampleCount), homAaCommon(sampleCount);
    std::vector<double> homDaRare(sampleCount), homDaCommon(sampleCount);
    std::vector<double> hetAaRare(sampleCount), hetAaCommon(sampleCount), noMiss(sampleCount);
    for (int i = 0; i < sampleCount; i++) {
        for (int k = 0; k < static_cast<int>(input.include.size()); k++) {
            const int marker = input.include[k];
            if (ancestral[marker] == ".") continue;
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                const double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                if (value < 0.1) {
                    if (input.referenceAlleles[marker] == ancestral[marker]) {
                        if (input.mu[marker] > 1.0) homDaRare[i] += 1.0;
                        else homDaCommon[i] += 1.0;
                    } else {
                        if (input.mu[marker] > 1.0) homAaRare[i] += 1.0;
                        else homAaCommon[i] += 1.0;
                    }
                } else if (value > 1.9) {
                    if (input.referenceAlleles[marker] == ancestral[marker]) {
                        if (input.mu[marker] > 1.0) homAaCommon[i] += 1.0;
                        else homAaRare[i] += 1.0;
                    } else {
                        if (input.mu[marker] > 1.0) homDaCommon[i] += 1.0;
                        else homDaRare[i] += 1.0;
                    }
                } else {
                    if (input.referenceAlleles[marker] == ancestral[marker]) {
                        if (input.mu[marker] > 1.0) hetAaCommon[i] += 1.0;
                        else hetAaRare[i] += 1.0;
                    } else {
                        if (input.mu[marker] > 1.0) hetAaRare[i] += 1.0;
                        else hetAaCommon[i] += 1.0;
                    }
                }
                noMiss[i] += 1.0;
            }
        }
        homAaRare[i] /= noMiss[i];
        homAaCommon[i] /= noMiss[i];
        homDaRare[i] /= noMiss[i];
        homDaCommon[i] /= noMiss[i];
        hetAaRare[i] /= noMiss[i];
        hetAaCommon[i] /= noMiss[i];
        LOGGER << i + 1 << " of " << sampleCount << " individuals.\r";
    }

    const std::string outputFile = outputPrefix + ".paa";
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    output << "FID\tIID\tNOMISS\tHOM_AA_RARE\tHOM_AA_COMM\tHOM_DA_RARE\tHOM_DA_COMM\tHET_AA_RARE\tHET_AA_COMM" << std::endl;
    for (int i = 0; i < sampleCount; i++) {
        output << input.familyIds[i] << "\t" << input.individualIds[i] << "\t" << noMiss[i]
               << "\t" << homAaRare[i] << "\t" << homAaCommon[i] << "\t" << homDaRare[i]
               << "\t" << homDaCommon[i] << "\t" << hetAaRare[i] << "\t" << hetAaCommon[i] << std::endl;
    }
    output.close();
    LOGGER << "Proportion of ancestral alleles has been saved in file [" + outputFile + "]." << std::endl;
}

void Population::writeIbc(bool allEstimators, const IbcInput& input,
                          const std::string& outputPrefix) {
    LOGGER << "Calculating the inbreeding coefficients ..." << std::endl;
    const int markerCount = input.include.size();
    const int sampleCount = input.keep.size();
    std::vector<double> heterozygosity(markerCount), hInverse(markerCount), weight(markerCount);
    std::vector<double> alleleFreq(markerCount), pOverQ(markerCount), qOverP(markerCount);
    #pragma omp parallel for
    for (int j = 0; j < markerCount; j++) {
        const int marker = input.include[j];
        alleleFreq[j] = 0.5 * input.mu[marker];
        heterozygosity[j] = 2.0 * alleleFreq[j] * (1.0 - alleleFreq[j]);
        pOverQ[j] = alleleFreq[j] / (1.0 - alleleFreq[j]);
        if (std::fabs(pOverQ[j]) < 1.0e-50) qOverP[j] = 0.0;
        else qOverP[j] = 1.0 / pOverQ[j];
        weight[j] = heterozygosity[j] / (1.0 - heterozygosity[j]);
        if (std::fabs(heterozygosity[j]) < 1.0e-50) hInverse[j] = 0.0;
        else hInverse[j] = 1.0 / heterozygosity[j];
    }

    std::vector<double> f1(sampleCount), f2(sampleCount), f3(sampleCount), noMiss(sampleCount);
    std::vector<double> f1Weighted, f2Weighted, f4, f5, f6, f7, rareHom, commonHom;
    if (allEstimators) {
        f4.resize(sampleCount);
        f5.resize(sampleCount);
        f6.resize(sampleCount);
        f7.resize(sampleCount);
        f1Weighted.resize(sampleCount);
        f2Weighted.resize(sampleCount);
        rareHom.resize(sampleCount);
        commonHom.resize(sampleCount);
    }

    #pragma omp parallel for
    for (int i = 0; i < sampleCount; i++) {
        double sumWeight = 0.0;
        double sumH = 0.0;
        for (int k = 0; k < markerCount; k++) {
            const int marker = input.include[k];
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                if (input.secondAlleles[marker] == input.referenceAlleles[marker]) value = 2.0 - value;
                double term = (value - input.mu[marker]) * (value - input.mu[marker]);
                if (allEstimators) f4[i] += term;
                term *= hInverse[k];
                f1[i] += term;
                if (allEstimators) f1Weighted[i] += term * weight[k];
                term = heterozygosity[k] - value * (2.0 - value);
                if (allEstimators) f6[i] += term;
                term *= hInverse[k];
                f2[i] += term;
                if (allEstimators) f2Weighted[i] += term * weight[k];
                term = value * (value - 1.0 - input.mu[marker]) + input.mu[marker] * alleleFreq[k];
                f3[i] += term * hInverse[k];
                if (allEstimators) {
                    f5[i] += term;
                    sumWeight += weight[k];
                    sumH += heterozygosity[k];
                    if (value < 0.1) f7[i] += pOverQ[k];
                    else if (value > 1.9) f7[i] += qOverP[k];
                    if (value < 0.1) {
                        if (alleleFreq[k] > 0.5) rareHom[i] += 1.0;
                        else commonHom[i] += 1.0;
                    } else if (value > 1.9) {
                        if (alleleFreq[k] < 0.5) rareHom[i] += 1.0;
                        else commonHom[i] += 1.0;
                    }
                }
                noMiss[i] += 1.0;
            }
        }
        f1[i] /= noMiss[i];
        f2[i] /= noMiss[i];
        f3[i] /= noMiss[i];
        if (allEstimators) {
            f1Weighted[i] /= sumWeight;
            f2Weighted[i] /= sumWeight;
            f4[i] /= sumH;
            f5[i] /= sumH;
            f6[i] /= sumH;
            rareHom[i] /= noMiss[i];
            commonHom[i] /= noMiss[i];
            f7[i] /= noMiss[i];
        }
    }

    const std::string outputFile = outputPrefix + ".ibc";
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    if (allEstimators) {
        output << "FID\tIID\tNOMISS\tP_RARE_HOM\tP_COMM_HOM\tFhat1\tFhat1_w\tFhat2\tFhat2_w\tFhat3\tFhat4\tFhat5\tFhat6\tFhat7" << std::endl;
        for (int i = 0; i < sampleCount; i++) {
            const int sample = input.keep[i];
            output << input.familyIds[sample] << "\t" << input.individualIds[sample] << "\t" << noMiss[i]
                   << "\t" << rareHom[i] << "\t" << commonHom[i] << "\t" << f1[i] - 1.0
                   << "\t" << f1Weighted[i] - 1.0 << "\t" << f2[i] << "\t" << f2Weighted[i]
                   << "\t" << f3[i] << "\t" << f4[i] - 1.0 << "\t" << f5[i] << "\t" << f6[i]
                   << "\t" << f7[i] << std::endl;
        }
    } else {
        output << "FID\tIID\tNOMISS\tFhat1\tFhat2\tFhat3" << std::endl;
        for (int i = 0; i < sampleCount; i++) {
            const int sample = input.keep[i];
            output << input.familyIds[sample] << "\t" << input.individualIds[sample] << "\t" << noMiss[i]
                   << "\t" << f1[i] - 1.0 << "\t" << f2[i] << "\t" << f3[i] << std::endl;
        }
    }
    output.close();
    LOGGER << "Inbreeding coefficients have been saved in the file [" + outputFile + "]." << std::endl;
}

template <typename Scalar>
void Population::standardizeSubpopulations(Eigen::MatrixXf& genotypes, Vector<Scalar>& sdSNP,
                                           const Matrix<Scalar>& design,
                                           const std::vector<int>& include,
                                           const std::vector<double>& mu, bool dosage,
                                           bool divideByStd, bool missWithMu) {
    unsigned long i = 0, j = 0, numSamples = genotypes.rows(), numMarkers = include.size();
    sdSNP.resize(numMarkers);
    if (dosage) {
        for (j = 0; j < numMarkers; j++) {
            sdSNP[j] = (genotypes.col(j) - Eigen::VectorXf::Constant(numSamples, mu[include[j]])).squaredNorm() /
                       (numSamples - 1.0);
        }
    } else {
        for (j = 0; j < numMarkers; j++) sdSNP[j] = mu[include[j]] * (1.0 - 0.5 * mu[include[j]]);
    }
    if (divideByStd) {
        for (j = 0; j < numMarkers; j++) {
            if (std::fabs(sdSNP[j]) < 1.0e-50) sdSNP[j] = 0.0;
            else sdSNP[j] = std::sqrt(1.0 / sdSNP[j]);
        }
    }

    const int populationCount = design.cols();
    int popu = 0;
    std::vector<Vector<Scalar>> sdSNPSub(populationCount), muSNPSub(populationCount);
    for (popu = 0; popu < populationCount; popu++) {
        (muSNPSub[popu]).resize(numMarkers);
        (sdSNPSub[popu]).resize(numMarkers);
        #pragma omp parallel for private(i)
        for (j = 0; j < numMarkers; j++) {
            double mSub = 0.0;
            (muSNPSub[popu])(j) = 0.0;
            for (i = 0; i < numSamples; i++) {
                if (genotypes(i, j) < 1e5 && design(i, popu) > 0.0) {
                    mSub += 1.0;
                    (muSNPSub[popu])(j) += genotypes(i, j);
                }
            }
            (muSNPSub[popu])(j) /= mSub;
            if (divideByStd) {
                if (dosage) {
                    (sdSNPSub[popu])(j) = 0.0;
                    for (i = 0; i < numSamples; i++) {
                        if (genotypes(i, j) < 1e5 && design(i, popu) > 0.0) {
                            (sdSNPSub[popu])(j) += (genotypes(i, j) - (muSNPSub[popu])(j)) *
                                                   (genotypes(i, j) - (muSNPSub[popu])(j));
                        }
                    }
                    (sdSNPSub[popu])(j) /= (mSub - 1.0);
                } else {
                    (sdSNPSub[popu])(j) = (muSNPSub[popu])(j) *
                                          (1.0 - 0.5 * (muSNPSub[popu])(j));
                }
                if ((sdSNPSub[popu])(j) < 1.0e-50) (sdSNPSub[popu])(j) = 0.0;
                else (sdSNPSub[popu])(j) = 1.0 / std::sqrt((sdSNPSub[popu])(j));
            }
        }
    }

    for (popu = 0; popu < populationCount; popu++) {
        #pragma omp parallel for private(j)
        for (i = 0; i < numSamples; i++) {
            if (design(i, popu) > 0.0) {
                for (j = 0; j < numMarkers; j++) {
                    if (genotypes(i, j) < 1e5) {
                        genotypes(i, j) -= (muSNPSub[popu])(j);
                        if (divideByStd) genotypes(i, j) *= (sdSNPSub[popu])(j);
                    } else if (missWithMu) genotypes(i, j) = 0.0;
                }
            }
        }
    }
}

void Population::scaleChromosomeX(Eigen::MatrixXf& genotypes, const std::vector<int>& sex,
                                  const std::vector<int>& keep, bool missWithMu) {
    unsigned long i = 0, j = 0, numSamples = keep.size(), numMarkers = genotypes.cols();
    double fBuf = std::sqrt(0.5);

    #pragma omp parallel for private(j)
    for (i = 0; i < numSamples; i++) {
        if (sex[keep[i]] == 1) {
            for (j = 0; j < numMarkers; j++) {
                if (genotypes(i, j) < 1e5) genotypes(i, j) *= fBuf;
                else if (missWithMu) genotypes(i, j) = 0.0;
            }
        }
    }
}

Population::SubpopulationMapping Population::mapSubpopulations(
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds,
    const std::vector<int>& keep,
    const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& labelRows) {
    std::map<std::string, int> samplePositions;
    for (int i = 0; i < static_cast<int>(keep.size()); i++) {
        samplePositions.insert(std::make_pair(
            familyIds[keep[i]] + ":" + individualIds[keep[i]], i));
    }

    SubpopulationMapping mapping;
    mapping.labels.resize(keep.size());
    for (int i = 0; i < static_cast<int>(ids.size()); i++) {
        const auto found = samplePositions.find(ids[i]);
        if (found != samplePositions.end()) mapping.labels[found->second] = labelRows[i][0];
    }

    mapping.names = mapping.labels;
    std::stable_sort(mapping.names.begin(), mapping.names.end());
    mapping.names.erase(std::unique(mapping.names.begin(), mapping.names.end()), mapping.names.end());
    return mapping;
}

void Population::writeFst(const FstInput& input, const std::string& outputPrefix) {
    const int populationCount = input.subpopulationNames.size();
    Eigen::VectorXd nSub(populationCount);
    for (int i = 0; i < populationCount; i++) nSub[i] = input.design.col(i).sum();
    const double nBar = nSub.mean();
    const double nBarTotal = nBar * populationCount;
    const double nC = (nBarTotal - nSub.squaredNorm() / nBarTotal) / (populationCount - 1.0);

    const std::string outputFile = outputPrefix + ".fst";
    LOGGER << "\nSaving the Fst test results" << input.include.size() << " SNPs to [" + outputFile + "] ..." << std::endl;
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    output << "Chr\tSNP\tbp\trefA\t";
    for (int i = 0; i < populationCount; i++) {
        output << "freq_" << input.subpopulationNames[i] << "(n=" << nSub[i] << ")\t";
    }
    output << "Fst" << std::endl;

    for (int i = 0; i < static_cast<int>(input.include.size()); i++) {
        const int marker = input.include[i];
        output << input.chromosomes[marker] << "\t" << input.snpNames[marker] << "\t"
               << input.positions[marker] << "\t" << input.referenceAlleles[marker] << "\t";
        Eigen::VectorXd genotypes(input.keep.size());
        for (int sampleIndex = 0; sampleIndex < static_cast<int>(input.keep.size()); sampleIndex++) {
            const int sample = input.keep[sampleIndex];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                const double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                genotypes[sampleIndex] = input.firstAlleles[marker] == input.referenceAlleles[marker]
                                             ? value
                                             : 2.0 - value;
            } else {
                genotypes[sampleIndex] = input.mu[marker];
            }
        }

        Eigen::VectorXd pSub(populationCount);
        for (int j = 0; j < populationCount; j++) {
            pSub[j] = genotypes.dot(input.design.col(j)) * 0.5 / nSub[j];
            output << pSub[j] << "\t";
        }
        const double pBar = pSub.dot(nSub) / nBarTotal;
        const Eigen::VectorXd centered_freq = pSub.array() - pBar;
        const double sSq = (centered_freq.array() * centered_freq.array() * nSub.array()).sum() /
                           ((populationCount - 1.0) * nBar);
        const Eigen::VectorXd hSub = 2 * pSub.array() * (1.0 - pSub.array());
        const double hBar = hSub.dot(nSub) / nBarTotal;
        const double dBuf = pBar * (1.0 - pBar) - (populationCount - 1.0) * sSq / populationCount;
        const double componentA = (nBar / nC) * (sSq - (1.0 / (nBar - 1.0)) * (dBuf - 0.25 * hBar));
        const double componentB = (nBar / (nBar - 1.0)) *
                                  (dBuf - (2 * nBar - 1.0) * hBar / (4 * nBar));
        const double componentC = 0.5 * hBar;
        output << componentA / (componentA + componentB + componentC) << std::endl;
    }
    output.close();
}

template void Population::standardizeSubpopulations<float>(
    Eigen::MatrixXf&, Vector<float>&, const Matrix<float>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
template void Population::standardizeSubpopulations<double>(
    Eigen::MatrixXf&, Vector<double>&, const Matrix<double>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
