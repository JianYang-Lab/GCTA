#include "infra/cpu.h"

#include "analysis/SBAT.h"

#include "analysis/Distributions.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <ostream>
#include <string>
#include <vector>

SBAT::GeneAnnotation SBAT::readGeneAnnotation(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading physical positions of the genes from [" + filename + "]." << std::endl;
    GeneAnnotation annotation;
    std::string line;
    std::vector<std::string> fields;
    while (std::getline(input, line)) {
        if (split_legacy_string(line, fields) != 4) LOGGER.e(0, "in line \"" + line + "\".");
        annotation.chromosomes.push_back(atoi(fields[0].c_str()));
        annotation.starts.push_back(atoi(fields[1].c_str()));
        annotation.ends.push_back(atoi(fields[2].c_str()));
        annotation.names.push_back(fields[3]);
    }
    input.close();
    LOGGER << "Physical positions of " << annotation.names.size() << " genes have been include."
           << std::endl;
    return annotation;
}

void SBAT::writeFastBAT(std::ostream& out, const std::vector<SetRecord>& records) {
    out << "Set\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP" << std::endl;
    for (const SetRecord& record : records) {
        if (record.pvalue > 1.5) continue;
        out << record.name << "\t" << record.count << "\t" << record.chisq << "\t" << record.pvalue << "\t"
            << record.topPvalue << "\t" << record.topName << std::endl;
    }
}

void SBAT::writeGeneFastBAT(std::ostream& out, const std::vector<GeneRecord>& records) {
    out << "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP"
        << std::endl;
    for (const GeneRecord& record : records) {
        if (record.pvalue > 1.5) continue;
        out << record.name << "\t" << record.chromosome << "\t" << record.start << "\t" << record.end << "\t"
            << record.count << "\t" << record.snpStart << "\t" << record.snpEnd << "\t" << record.chisq << "\t"
            << record.pvalue << "\t" << record.topPvalue << "\t" << record.topName << std::endl;
    }
}

void SBAT::writeSegmentFastBAT(std::ostream& out, const std::vector<SegmentRecord>& records) {
    out << "Chr\tStart\tEnd\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP" << std::endl;
    for (const SegmentRecord& record : records) {
        if (record.pvalue > 1.5) continue;
        out << record.chromosome << "\t" << record.start << "\t" << record.end << "\t" << record.count << "\t"
            << record.chisq << "\t" << record.pvalue << "\t" << record.topPvalue << "\t" << record.topName
            << std::endl;
    }
}

void SBAT::writeRetainedSubset(std::ostream& out, const RetainedSubset& subset) {
    out << subset.label << std::endl;
    for (const std::string& name : subset.snpNames) out << name << std::endl;
    out << "END" << std::endl
        << std::endl;
}

std::vector<int> SBAT::removeCorrelated(const Eigen::MatrixXf& correlation, double cutoff) {
    const int numMarker = correlation.rows();
    std::vector<int> first;
    std::vector<int> second;
    for (int i = 0; i < numMarker; i++) {
        for (int j = 0; j < i; j++) {
            if (std::fabs(correlation(i, j)) > cutoff) {
                first.push_back(i);
                second.push_back(j);
            }
        }
    }

    std::vector<int> uniqueIds(first);
    uniqueIds.insert(uniqueIds.end(), second.begin(), second.end());
    std::stable_sort(uniqueIds.begin(), uniqueIds.end());
    uniqueIds.erase(std::unique(uniqueIds.begin(), uniqueIds.end()), uniqueIds.end());
    std::map<int, int> counts;
    for (int i = 0; i < static_cast<int>(uniqueIds.size()); i++) {
        const int count = std::count(first.begin(), first.end(), uniqueIds[i]) +
                          std::count(second.begin(), second.end(), uniqueIds[i]);
        counts.insert({uniqueIds[i], count});
    }

    for (int i = 0; i < static_cast<int>(first.size()); i++) {
        const auto firstCount = counts.find(first[i]);
        const auto secondCount = counts.find(second[i]);
        if (firstCount->second < secondCount->second) {
            const int swap_value = first[i];
            first[i] = second[i];
            second[i] = swap_value;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}

SBAT::Result SBAT::calculateLambda(const Eigen::MatrixXf& genotypes, double cutoff) {
    const int numMarker = genotypes.cols();
    Eigen::VectorXd sumSquares(numMarker);
    for (int j = 0; j < numMarker; j++) sumSquares[j] = genotypes.col(j).dot(genotypes.col(j));

    Eigen::MatrixXf correlation = genotypes.transpose() * genotypes;
    #pragma omp parallel for
    for (int i = 0; i < numMarker; i++) {
        for (int j = 0; j < numMarker; j++) {
            const double scale = std::sqrt(sumSquares[i] * sumSquares[j]);
            if (scale > 0.0) correlation(i, j) /= scale;
            else correlation(i, j) = 0.0;
        }
    }

    Result result;
    result.correlation = correlation;
    std::vector<int> removed;
    if (cutoff < 1.0) removed = removeCorrelated(correlation, cutoff);
    int alternate = 0;
    for (int i = 0; i < numMarker; i++) {
        if (removed.empty()) result.subset.push_back(i);
        else {
            if (removed[alternate] == i) alternate++;
            else result.subset.push_back(i);
        }
    }
    result.count = result.subset.size();
    if (result.subset.size() < correlation.size()) {
        Eigen::MatrixXf reduced(result.subset.size(), result.subset.size());
        for (int i = 0; i < static_cast<int>(result.subset.size()); i++) {
            for (int j = 0; j < static_cast<int>(result.subset.size()); j++) {
                reduced(i, j) = correlation(result.subset[i], result.subset[j]);
            }
        }
        correlation = reduced;
    }

    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(correlation);
    result.eigenvalues = solver.eigenvalues().cast<double>();
    return result;
}

SBAT::FastBATResult SBAT::evaluateFastBAT(const std::vector<double>& chisq, double initialChisq,
                                          double cutoff, const Result& lambda) {
    FastBATResult result;
    result.chisq = initialChisq;
    if (cutoff < 1.0) {
        result.chisq = 0.0;
        for (int index : lambda.subset) result.chisq += chisq[index];
    }
    if (lambda.count == 1 && result.chisq == 0.0) result.pvalue = 1.0;
    else result.pvalue = Distributions::weightedChiSquareUpper(result.chisq, lambda.eigenvalues);
    return result;
}

SBAT::SetResult SBAT::evaluateSet(const std::vector<int>& indices, const std::vector<std::string>& snpNames,
                                  const std::vector<double>& snpPvalues,
                                  const std::vector<double>& snpChisq, double cutoff,
                                  const std::function<Result(const std::vector<int>&)>& lambdaCalculator) {
    SetResult result;
    result.count = indices.size();
    result.chisq = 0.0;
    result.topPvalue = 2.0;
    result.topName = "na";
    result.multiSNP = false;
    for (int index : indices) {
        if (result.topPvalue > snpPvalues[index]) {
            result.topPvalue = snpPvalues[index];
            result.topName = snpNames[index];
        }
        result.chisq += snpChisq[index];
    }

    if (result.count == 1) {
        result.pvalue = Distributions::chiSquareUpperSentinel(result.chisq, 1.0);
        return result;
    }

    result.multiSNP = true;
    const Result lambda = lambdaCalculator(indices);
    std::vector<double> chisq;
    for (int index : indices) chisq.push_back(snpChisq[index]);
    const FastBATResult fastbat = evaluateFastBAT(chisq, result.chisq, cutoff, lambda);
    result.chisq = fastbat.chisq;
    result.count = lambda.count;
    result.pvalue = fastbat.pvalue;
    result.subset = lambda.subset;
    return result;
}

std::vector<SBAT::GeneMapping> SBAT::mapGenes(const std::vector<Locus>& snps,
                                              const std::vector<GeneRegion>& genes, int window) {
    std::map<int, std::string> chrEnd;
    for (int i = 1; i < static_cast<int>(snps.size()); i++) {
        if (snps[i].chromosome != snps[i - 1].chromosome) {
            chrEnd.insert({snps[i - 1].chromosome, snps[i - 1].name});
        }
    }
    chrEnd.insert({snps.back().chromosome, snps.back().name});

    std::vector<GeneMapping> mappings(genes.size());
    std::vector<Locus>::const_iterator iter;
    std::map<int, std::string>::const_iterator chrIter;
    #pragma omp parallel for private(iter, chrIter)
    for (int i = 0; i < static_cast<int>(genes.size()); i++) {
        iter = std::find_if(snps.begin(), snps.end(), [&genes, i, window](const Locus& snp) {
            return snp.chromosome == genes[i].chromosome && snp.position >= genes[i].start - window;
        });
        if (iter != snps.end()) mappings[i].start = iter->name;
        else mappings[i].start = "NA";
    }
    #pragma omp parallel for private(iter, chrIter)
    for (int i = 0; i < static_cast<int>(genes.size()); i++) {
        if (mappings[i].start == "NA") {
            mappings[i].end = "NA";
            continue;
        }
        iter = std::find_if(snps.begin(), snps.end(), [&genes, i, window](const Locus& snp) {
            return snp.chromosome == genes[i].chromosome && snp.position >= genes[i].end + window;
        });
        if (iter != snps.end()) {
            if (iter->position == genes[i].end + window) mappings[i].end = iter->name;
            else if (iter != snps.begin()) {
                iter--;
                mappings[i].end = iter->name;
            } else mappings[i].end = "NA";
        } else {
            chrIter = chrEnd.find(genes[i].chromosome);
            if (chrIter == chrEnd.end()) mappings[i].end = "NA";
            else mappings[i].end = chrIter->second;
        }
    }
    return mappings;
}

std::vector<SBAT::Segment> SBAT::makeSegments(const std::vector<int>& include,
                                              const std::vector<int>& chromosomes,
                                              const std::vector<int>& positions, int segmentSize) {
    const int numMarker = include.size();
    std::vector<int> breakpoints{0};
    for (int i = 1, j = 0; i < numMarker; i++) {
        if (i == numMarker - 1) breakpoints.push_back(numMarker - 1);
        else if (chromosomes[include[i]] != chromosomes[include[breakpoints[j]]]) {
            breakpoints.push_back(i - 1);
            j++;
            breakpoints.push_back(i);
            j++;
        } else if (positions[include[i]] - positions[include[breakpoints[j]]] > segmentSize) {
            breakpoints.push_back(i - 1);
            j++;
            breakpoints.push_back(i);
            j++;
        }
    }

    std::vector<Segment> segments;
    for (int i = 0; i < static_cast<int>(breakpoints.size()) - 1; i++) {
        const int size = breakpoints[i + 1] - breakpoints[i] + 1;
        if (size < 3 && i % 2 != 0) continue;
        Segment segment;
        segment.indices.resize(size);
        for (int j = breakpoints[i], k = 0; j <= breakpoints[i + 1]; j++, k++) {
            segment.indices[k] = j;
        }
        segment.chromosome = chromosomes[include[breakpoints[i]]];
        segment.start = positions[include[breakpoints[i]]];
        segment.end = positions[include[breakpoints[i + 1]]];
        segments.push_back(segment);
    }
    return segments;
}
