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

association_summary::ParseResult association_summary::parse(
    std::istream& input, const std::map<std::string, int>& genotype_name_map, bool gc) {
    double freq = 0.0, beta = 0.0, se = 0.0, pval = 0.0, sample_size = 0.0, phenotypic_variance = 0.0, genomic_control = 0.0, heterozygosity = 0.0;
    std::string allele1, allele2;
    std::string snp_name, line, str_buf;
    std::map<std::string, int>::const_iterator iter;
    ParseResult result;

    while (input) {
        std::getline(input, line);
        std::stringstream iss(line);
        iss >> snp_name >> allele1 >> allele2;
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
        sample_size = atof(str_buf.c_str());
        if (sample_size < 10) LOGGER.e(0, "invalid sample size in line:\n\"" + line + "\"");
        if (input.eof()) break;
        iter = genotype_name_map.find(snp_name);
        heterozygosity = 2.0 * freq * (1.0 - freq);
        phenotypic_variance = heterozygosity * sample_size * se * se + heterozygosity * beta * beta * sample_size / (sample_size - 1.0);
        if (phenotypic_variance < 0.0) LOGGER.e(0, "in line:\n\"" + line + "\"");
        result.phenotypic_variance_.push_back(phenotypic_variance);
        if (gc) {
            genomic_control = beta * beta / se / se;
            if (genomic_control < 0) LOGGER.e(0, "in line:\n\"" + line + "\"");
            result.gc_.push_back(genomic_control);
        }
        result.count_++;
        if (iter == genotype_name_map.end()) continue;
        result.rows_.push_back(Row{snp_name, allele1, allele2, freq, beta, se, pval, sample_size});
    }
    return result;
}

association_summary::AlleleFilterResult association_summary::filter_alleles(
    const std::vector<Row>& input, const std::map<std::string, int>& genotype_name_map,
    const std::vector<std::string>& snp_names, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2) {
    AlleleFilterResult result;
    for (const Row& row : input) {
        const int i = genotype_name_map.find(row.snp_)->second;
        if (row.a1_ != allele1[i] && row.a1_ != allele2[i]) {
            result.mismatches_.push_back(AlleleMismatch{snp_names[i], allele1[i], allele2[i], row.a1_});
            continue;
        }
        result.accepted_names_.push_back(row.snp_);
        result.rows_.push_back(row);
    }
    return result;
}

association_summary::FrequencyMatchResult association_summary::match_frequencies(
    const std::vector<Row>& rows, const std::vector<int>& include,
    const std::vector<std::string>& snp_names, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2, std::vector<std::string>& ref_a,
    std::vector<std::string>& other_a, std::vector<double>& mu, double frequency_threshold) {
    FrequencyMatchResult result;
    std::map<std::string, int> row_by_name;
    const int num_rows = static_cast<int>(rows.size());
    for (int i = 0; i < num_rows; i++) row_by_name.insert(std::make_pair(rows[i].snp_, i));
    for (int include_i : include) {
        const std::string& current_name = snp_names[include_i];
        auto iter = row_by_name.find(current_name);
        const Row& row = rows[iter->second];
        ref_a[include_i] = row.a1_;
        other_a[include_i] = row.a2_;
        bool flipped = false;
        if (!mu.empty() && row.a1_ == allele2[include_i]) {
            mu[include_i] = 2.0 - mu[include_i];
            flipped = true;
        }
        double current_frequency = mu[include_i] / 2.0;
        if (std::abs(current_frequency - row.freq_) < frequency_threshold) {
            result.accepted_names_.push_back(current_name);
            result.accepted_rows_.push_back(iter->second);
        } else {
            if (flipped) current_frequency = 1.0 - current_frequency;
            result.mismatches_.push_back(FrequencyMismatch{
                current_name, ref_a[include_i], other_a[include_i], row.freq_,
                allele1[include_i], allele2[include_i], current_frequency});
        }
    }
    return result;
}

template <typename Scalar>
association_summary::Statistics<Scalar> association_summary::statistics(
    const std::vector<Row>& rows, const std::vector<int>& accepted_rows, bool gc,
    double gc_val, const std::function<double(double)>& pvalue) {
    Statistics<Scalar> result;
    result.freq_.resize(accepted_rows.size());
    result.beta_.resize(accepted_rows.size());
    result.se_.resize(accepted_rows.size());
    result.pval_.resize(accepted_rows.size());
    result.chisq_.resize(accepted_rows.size());
    result.sample_size_.resize(accepted_rows.size());
    for (std::size_t i = 0; i < accepted_rows.size(); i++) {
        const Row& row = rows[accepted_rows[i]];
        result.freq_[i] = row.freq_;
        result.beta_[i] = row.beta_;
        result.se_[i] = row.se_;
        double chi = result.beta_[i] / result.se_[i];
        result.chisq_[i] = chi * chi;
        if (gc) {
            result.pval_[i] = pvalue(result.chisq_[i] / gc_val);
        } else result.pval_[i] = pvalue(result.chisq_[i]);
        result.sample_size_[i] = row.sample_size_;
    }
    return result;
}

void association_summary::write_allele_mismatches(
    std::ostream& output, const std::vector<AlleleMismatch>& records) {
    output << "SNP\tA1\tA2\tRefA" << std::endl;
    for (const AlleleMismatch& record : records) {
        output << record.snp_ << "\t" << record.a1_ << "\t" << record.a2_ << "\t" << record.ref_a_ << std::endl;
    }
}

void association_summary::write_frequency_mismatches(
    std::ostream& output, const std::vector<FrequencyMismatch>& records) {
    output << "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq" << std::endl;
    for (const FrequencyMismatch& record : records) {
        output << record.snp_ << "\t"
               << record.summary_a1_ << "\t"
               << record.summary_a2_ << "\t"
               << record.summary_a1_freq_ << "\t"
               << record.geno_a1_ << "\t"
               << record.geno_a2_ << "\t"
               << record.geno_a1_freq_
               << std::endl;
    }
}

template association_summary::Statistics<float> association_summary::statistics<float>(
    const std::vector<association_summary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
template association_summary::Statistics<double> association_summary::statistics<double>(
    const std::vector<association_summary::Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
