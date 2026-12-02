#include "data/summary/AssociationSummary.h"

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
    double f_buf = 0.0, b_buf = 0.0, se_buf = 0.0, p_buf = 0.0, N_buf = 0.0, Vp_buf = 0.0, GC_buf = 0.0, h_buf = 0.0;
    std::string A1_buf, A2_buf;
    std::string snp_buf, str_buf0, str_buf;
    std::map<std::string, int>::const_iterator iter;
    ParseResult result;

    while (input) {
        std::getline(input, str_buf0);
        std::stringstream iss(str_buf0);
        iss >> snp_buf >> A1_buf >> A2_buf;
        for (char& allele : A1_buf) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        for (char& allele : A2_buf) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        iss >> str_buf;
        f_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        b_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == "." || str_buf == "0") continue;
        se_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        p_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        N_buf = atof(str_buf.c_str());
        if (N_buf < 10) LOGGER.e(0, "invalid sample size in line:\n\"" + str_buf0 + "\"");
        if (input.eof()) break;
        iter = genotypeNameMap.find(snp_buf);
        h_buf = 2.0 * f_buf * (1.0 - f_buf);
        Vp_buf = h_buf * N_buf * se_buf * se_buf + h_buf * b_buf * b_buf * N_buf / (N_buf - 1.0);
        if (Vp_buf < 0.0) LOGGER.e(0, "in line:\n\"" + str_buf0 + "\"");
        result.Vp.push_back(Vp_buf);
        if (GC) {
            GC_buf = b_buf * b_buf / se_buf / se_buf;
            if (GC_buf < 0) LOGGER.e(0, "in line:\n\"" + str_buf0 + "\"");
            result.GC.push_back(GC_buf);
        }
        result.count++;
        if (iter == genotypeNameMap.end()) continue;
        result.rows.push_back(Row{snp_buf, A1_buf, A2_buf, f_buf, b_buf, se_buf, p_buf, N_buf});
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
    for (int i = 0; i < rows.size(); i++) rowByName.insert(std::make_pair(rows[i].SNP, i));
    for (int includeI : include) {
        const std::string& currentName = snpNames[includeI];
        std::map<std::string, int>::const_iterator iter = rowByName.find(currentName);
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
    result.N.resize(acceptedRows.size());
    for (int i = 0; i < static_cast<int>(acceptedRows.size()); i++) {
        const Row& row = rows[acceptedRows[i]];
        result.freq[i] = row.freq;
        result.beta[i] = row.beta;
        result.se[i] = row.se;
        double chi = result.beta[i] / result.se[i];
        result.chisq[i] = chi * chi;
        if (GC) {
            result.pval[i] = pvalue(result.chisq[i] / GCVal);
        } else result.pval[i] = pvalue(result.chisq[i]);
        result.N[i] = row.N;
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
               << record.summary_A1 << "\t"
               << record.summary_A2 << "\t"
               << record.summary_A1_freq << "\t"
               << record.geno_A1 << "\t"
               << record.geno_A2 << "\t"
               << record.geno_A1_freq
               << std::endl;
    }
}

template AssociationSummary::Statistics<float> AssociationSummary::statistics<float>(
    const std::vector<AssociationSummary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
template AssociationSummary::Statistics<double> AssociationSummary::statistics<double>(
    const std::vector<AssociationSummary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
