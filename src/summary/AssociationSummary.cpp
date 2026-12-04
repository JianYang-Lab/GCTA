#include "summary/AssociationSummary.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstdlib>
#include <functional>
#include <istream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

AssociationSummary::ParseResult AssociationSummary::parse(
    std::istream& input, const std::map<std::string, int>& genotypeNameMap, bool GC) {
    double freq = 0.0, beta = 0.0, se = 0.0, pval = 0.0, sampleSize = 0.0, phenotypicVariance = 0.0, genomicControl = 0.0, heterozygosity = 0.0;
    std::string allele1, allele2;
    std::string snpName, line, str_buf;
    std::map<std::string, int>::const_iterator iter;
    ParseResult result;

    while (input) {
        std::getline(input, line);
        std::stringstream iss(line);
        iss >> snpName >> allele1 >> allele2;
        for (char& allele : allele1) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        for (char& allele : allele2) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        iss >> str_buf;
        freq = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        beta = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == "." || str_buf == "0") continue;
        se = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        pval = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        sampleSize = atof(str_buf.c_str());
        if (sampleSize < 10) LOGGER.e(0, "invalid sample size in line:\n\"" + line + "\"");
        if (input.eof()) break;
        iter = genotypeNameMap.find(snpName);
        heterozygosity = 2.0 * freq * (1.0 - freq);
        phenotypicVariance = heterozygosity * sampleSize * se * se + heterozygosity * beta * beta * sampleSize / (sampleSize - 1.0);
        if (phenotypicVariance < 0.0) LOGGER.e(0, "in line:\n\"" + line + "\"");
        result.phenotypicVariance.push_back(phenotypicVariance);
        if (GC) {
            genomicControl = beta * beta / se / se;
            if (genomicControl < 0) LOGGER.e(0, "in line:\n\"" + line + "\"");
            result.GC.push_back(genomicControl);
        }
        result.count++;
        if (iter == genotypeNameMap.end()) continue;
        result.rows.push_back(Row{snpName, allele1, allele2, freq, beta, se, pval, sampleSize});
    }
    return result;
}

AssociationSummary::AlleleFilterResult AssociationSummary::filterAlleles(
    const std::vector<Row>& input, const std::map<std::string, int>& genotypeNameMap,
    const std::vector<std::string>& snpNames, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2) {
    AlleleFilterResult result;
    for (const Row& row : input) {
        const int i = genotypeNameMap.find(row.SNP)->second;
        if (row.A1 != allele1[i] && row.A1 != allele2[i]) {
            result.mismatches.push_back(AlleleMismatch{snpNames[i], allele1[i], allele2[i], row.A1});
            continue;
        }
        result.acceptedNames.push_back(row.SNP);
        result.rows.push_back(row);
    }
    return result;
}

AssociationSummary::FrequencyMatchResult AssociationSummary::matchFrequencies(
    const std::vector<Row>& rows, const std::vector<int>& include,
    const std::vector<std::string>& snpNames, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2, std::vector<std::string>& refA,
    std::vector<std::string>& otherA, std::vector<double>& mu, double frequencyThreshold) {
    FrequencyMatchResult result;
    std::map<std::string, int> rowByName;
    const int numRows = static_cast<int>(rows.size());
    for (int i = 0; i < numRows; i++) rowByName.insert(std::make_pair(rows[i].SNP, i));
    for (int includeI : include) {
        const std::string& currentName = snpNames[includeI];
        auto iter = rowByName.find(currentName);
        const Row& row = rows[iter->second];
        refA[includeI] = row.A1;
        otherA[includeI] = row.A2;
        bool flipped = false;
        if (!mu.empty() && row.A1 == allele2[includeI]) {
            mu[includeI] = 2.0 - mu[includeI];
            flipped = true;
        }
        double currentFrequency = mu[includeI] / 2.0;
        if (std::abs(currentFrequency - row.freq) < frequencyThreshold) {
            result.acceptedNames.push_back(currentName);
            result.acceptedRows.push_back(iter->second);
        } else {
            if (flipped) currentFrequency = 1.0 - currentFrequency;
            result.mismatches.push_back(FrequencyMismatch{
                currentName, refA[includeI], otherA[includeI], row.freq,
                allele1[includeI], allele2[includeI], currentFrequency});
        }
    }
    return result;
}

template <typename Scalar>
AssociationSummary::Statistics<Scalar> AssociationSummary::statistics(
    const std::vector<Row>& rows, const std::vector<int>& acceptedRows, bool GC,
    double GCVal, const std::function<double(double)>& pvalue) {
    Statistics<Scalar> result;
    result.freq.resize(acceptedRows.size());
    result.beta.resize(acceptedRows.size());
    result.se.resize(acceptedRows.size());
    result.pval.resize(acceptedRows.size());
    result.chisq.resize(acceptedRows.size());
    result.sampleSize.resize(acceptedRows.size());
    for (std::size_t i = 0; i < acceptedRows.size(); i++) {
        const Row& row = rows[acceptedRows[i]];
        result.freq[i] = row.freq;
        result.beta[i] = row.beta;
        result.se[i] = row.se;
        double chi = result.beta[i] / result.se[i];
        result.chisq[i] = chi * chi;
        if (GC) {
            result.pval[i] = pvalue(result.chisq[i] / GCVal);
        } else result.pval[i] = pvalue(result.chisq[i]);
        result.sampleSize[i] = row.sampleSize;
    }
    return result;
}

void AssociationSummary::writeAlleleMismatches(
    std::ostream& output, const std::vector<AlleleMismatch>& records) {
    output << "SNP\tA1\tA2\tRefA" << std::endl;
    for (const AlleleMismatch& record : records) {
        output << record.SNP << "\t" << record.A1 << "\t" << record.A2 << "\t" << record.RefA << std::endl;
    }
}

void AssociationSummary::writeFrequencyMismatches(
    std::ostream& output, const std::vector<FrequencyMismatch>& records) {
    output << "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq" << std::endl;
    for (const FrequencyMismatch& record : records) {
        output << record.SNP << "\t"
               << record.summary_a1 << "\t"
               << record.summary_a2 << "\t"
               << record.summary_a1_freq << "\t"
               << record.geno_a1 << "\t"
               << record.geno_a2 << "\t"
               << record.geno_a1_freq
               << std::endl;
    }
}

template AssociationSummary::Statistics<float> AssociationSummary::statistics<float>(
    const std::vector<AssociationSummary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
template AssociationSummary::Statistics<double> AssociationSummary::statistics<double>(
    const std::vector<AssociationSummary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
