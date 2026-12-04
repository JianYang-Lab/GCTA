#include "infra/numeric_backend.h"

#include "analysis/fastbat/SBAT.h"

#include "analysis/stat/Distributions.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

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

sbat::GeneAnnotation sbat::read_gene_annotation(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading physical positions of the genes from [" + filename + "]." << std::endl;
    GeneAnnotation annotation;
    std::string line;
    std::vector<std::string> fields;
    while (std::getline(input, line)) {
        if (split_fields(line, fields) != 4) LOGGER.e(0, "in line \"" + line + "\".");
        annotation.chromosomes_.push_back(atoi(fields[0].c_str()));
        annotation.starts_.push_back(atoi(fields[1].c_str()));
        annotation.ends_.push_back(atoi(fields[2].c_str()));
        annotation.names_.push_back(fields[3]);
    }
    input.close();
    LOGGER << "Physical positions of " << annotation.names_.size() << " genes have been include."
           << std::endl;
    return annotation;
}

void sbat::write_fast_bat(std::ostream& out, const std::vector<SetRecord>& records) {
    out << "Set\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP" << std::endl;
    for (const SetRecord& record : records) {
        if (record.pvalue_ > 1.5) continue;
        out << record.name_ << "\t" << record.count_ << "\t" << record.chisq_ << "\t" << record.pvalue_ << "\t"
            << record.top_pvalue_ << "\t" << record.top_name_ << std::endl;
    }
}

void sbat::write_gene_fast_bat(std::ostream& out, const std::vector<GeneRecord>& records) {
    out << "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP"
        << std::endl;
    for (const GeneRecord& record : records) {
        if (record.pvalue_ > 1.5) continue;
        out << record.name_ << "\t" << record.chromosome_ << "\t" << record.start_ << "\t" << record.end_ << "\t"
            << record.count_ << "\t" << record.snp_start_ << "\t" << record.snp_end_ << "\t" << record.chisq_ << "\t"
            << record.pvalue_ << "\t" << record.top_pvalue_ << "\t" << record.top_name_ << std::endl;
    }
}

void sbat::write_segment_fast_bat(std::ostream& out, const std::vector<SegmentRecord>& records) {
    out << "Chr\tStart\tEnd\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP" << std::endl;
    for (const SegmentRecord& record : records) {
        if (record.pvalue_ > 1.5) continue;
        out << record.chromosome_ << "\t" << record.start_ << "\t" << record.end_ << "\t" << record.count_ << "\t"
            << record.chisq_ << "\t" << record.pvalue_ << "\t" << record.top_pvalue_ << "\t" << record.top_name_
            << std::endl;
    }
}

void sbat::write_retained_subset(std::ostream& out, const RetainedSubset& subset) {
    out << subset.label_ << std::endl;
    for (const std::string& name : subset.snp_names_) out << name << std::endl;
    out << "END" << std::endl
        << std::endl;
}

std::vector<int> sbat::remove_correlated(const Eigen::MatrixXf& correlation, double cutoff) {
    const int num_marker = correlation.rows();
    std::vector<int> first;
    std::vector<int> second;
    for (int i = 0; i < num_marker; i++) {
        for (int j = 0; j < i; j++) {
            if (std::fabs(correlation(i, j)) > cutoff) {
                first.push_back(i);
                second.push_back(j);
            }
        }
    }

    std::vector<int> unique_ids(first);
    unique_ids.insert(unique_ids.end(), second.begin(), second.end());
    std::stable_sort(unique_ids.begin(), unique_ids.end());
    unique_ids.erase(std::unique(unique_ids.begin(), unique_ids.end()), unique_ids.end());
    std::map<int, int> counts;
    for (int id : unique_ids) {
        const int count = std::count(first.begin(), first.end(), id) +
                          std::count(second.begin(), second.end(), id);
        counts.insert({id, count});
    }

    for (std::size_t i = 0; i < first.size(); i++) {
        const auto first_count = counts.find(first[i]);
        const auto second_count = counts.find(second[i]);
        if (first_count->second < second_count->second) {
            const int swap_value = first[i];
            first[i] = second[i];
            second[i] = swap_value;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}

sbat::Result sbat::calculate_lambda(const Eigen::MatrixXf& genotypes, double cutoff) {
    const int num_marker = genotypes.cols();
    Eigen::VectorXd sum_squares(num_marker);
    for (int j = 0; j < num_marker; j++) sum_squares[j] = genotypes.col(j).dot(genotypes.col(j));

    Eigen::MatrixXf correlation = genotypes.transpose() * genotypes;
    #pragma omp parallel for
    for (int i = 0; i < num_marker; i++) {
        for (int j = 0; j < num_marker; j++) {
            const double scale = std::sqrt(sum_squares[i] * sum_squares[j]);
            if (scale > 0.0) correlation(i, j) /= scale;
            else correlation(i, j) = 0.0;
        }
    }

    Result result;
    result.correlation_ = correlation;
    std::vector<int> removed;
    if (cutoff < 1.0) removed = remove_correlated(correlation, cutoff);
    int alternate = 0;
    for (int i = 0; i < num_marker; i++) {
        if (removed.empty()) result.subset_.push_back(i);
        else {
            if (removed[alternate] == i) alternate++;
            else result.subset_.push_back(i);
        }
    }
    result.count_ = result.subset_.size();
    const int num_subset = static_cast<int>(result.subset_.size());
    if (num_subset < correlation.size()) {
        Eigen::MatrixXf reduced(num_subset, num_subset);
        for (int i = 0; i < num_subset; i++) {
            for (int j = 0; j < num_subset; j++) {
                reduced(i, j) = correlation(result.subset_[i], result.subset_[j]);
            }
        }
        correlation = reduced;
    }

    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(correlation);
    result.eigenvalues_ = solver.eigenvalues().cast<double>();
    return result;
}

sbat::FastBATResult sbat::evaluate_fast_bat(const std::vector<double>& chisq, double initial_chisq,
                                            double cutoff, const Result& lambda) {
    FastBATResult result;
    result.chisq_ = initial_chisq;
    if (cutoff < 1.0) {
        result.chisq_ = 0.0;
        for (int index : lambda.subset_) result.chisq_ += chisq[index];
    }
    if (lambda.count_ == 1 && result.chisq_ == 0.0) result.pvalue_ = 1.0;
    else result.pvalue_ = distributions::weighted_chi_square_upper(result.chisq_, lambda.eigenvalues_);
    return result;
}

sbat::SetResult sbat::evaluate_set(const std::vector<int>& indices, const std::vector<std::string>& snp_names,
                                   const std::vector<double>& snp_pvalues,
                                   const std::vector<double>& snp_chisq, double cutoff,
                                   const std::function<Result(const std::vector<int>&)>& lambda_calculator) {
    SetResult result;
    result.count_ = indices.size();
    result.chisq_ = 0.0;
    result.top_pvalue_ = 2.0;
    result.top_name_ = "na";
    result.multi_snp_ = false;
    for (int index : indices) {
        if (result.top_pvalue_ > snp_pvalues[index]) {
            result.top_pvalue_ = snp_pvalues[index];
            result.top_name_ = snp_names[index];
        }
        result.chisq_ += snp_chisq[index];
    }

    if (result.count_ == 1) {
        result.pvalue_ = distributions::chi_square_upper_sentinel(result.chisq_, 1.0);
        return result;
    }

    result.multi_snp_ = true;
    const Result lambda = lambda_calculator(indices);
    std::vector<double> chisq;
    for (int index : indices) chisq.push_back(snp_chisq[index]);
    const FastBATResult fastbat = evaluate_fast_bat(chisq, result.chisq_, cutoff, lambda);
    result.chisq_ = fastbat.chisq_;
    result.count_ = lambda.count_;
    result.pvalue_ = fastbat.pvalue_;
    result.subset_ = lambda.subset_;
    return result;
}

std::vector<sbat::GeneMapping> sbat::map_genes(const std::vector<Locus>& snps,
                                               const std::vector<GeneRegion>& genes, int window) {
    std::map<int, std::string> chr_end;
    const int num_snps = static_cast<int>(snps.size());
    for (int i = 1; i < num_snps; i++) {
        if (snps[i].chromosome_ != snps[i - 1].chromosome_) {
            chr_end.insert({snps[i - 1].chromosome_, snps[i - 1].name_});
        }
    }
    chr_end.insert({snps.back().chromosome_, snps.back().name_});

    std::vector<GeneMapping> mappings(genes.size());
    std::vector<Locus>::const_iterator iter;
    std::map<int, std::string>::const_iterator chr_iter;
    #pragma omp parallel for private(iter, chr_iter)
    for (std::size_t i = 0; i < genes.size(); i++) {
        iter = std::find_if(snps.begin(), snps.end(), [&genes, i, window](const Locus& snp) {
            return snp.chromosome_ == genes[i].chromosome_ && snp.position_ >= genes[i].start_ - window;
        });
        if (iter != snps.end()) mappings[i].start_ = iter->name_;
        else mappings[i].start_ = "NA";
    }
    #pragma omp parallel for private(iter, chr_iter)
    for (std::size_t i = 0; i < genes.size(); i++) {
        if (mappings[i].start_ == "NA") {
            mappings[i].end_ = "NA";
            continue;
        }
        iter = std::find_if(snps.begin(), snps.end(), [&genes, i, window](const Locus& snp) {
            return snp.chromosome_ == genes[i].chromosome_ && snp.position_ >= genes[i].end_ + window;
        });
        if (iter != snps.end()) {
            if (iter->position_ == genes[i].end_ + window) mappings[i].end_ = iter->name_;
            else if (iter != snps.begin()) {
                iter--;
                mappings[i].end_ = iter->name_;
            } else mappings[i].end_ = "NA";
        } else {
            chr_iter = chr_end.find(genes[i].chromosome_);
            if (chr_iter == chr_end.end()) mappings[i].end_ = "NA";
            else mappings[i].end_ = chr_iter->second;
        }
    }
    return mappings;
}

std::vector<sbat::Segment> sbat::make_segments(const std::vector<int>& include,
                                               const std::vector<int>& chromosomes,
                                               const std::vector<int>& positions, int segment_size) {
    const int num_marker = include.size();
    std::vector<int> breakpoints{0};
    for (int i = 1, j = 0; i < num_marker; i++) {
        if (i == num_marker - 1) breakpoints.push_back(num_marker - 1);
        else if (chromosomes[include[i]] != chromosomes[include[breakpoints[j]]]) {
            breakpoints.push_back(i - 1);
            j++;
            breakpoints.push_back(i);
            j++;
        } else if (positions[include[i]] - positions[include[breakpoints[j]]] > segment_size) {
            breakpoints.push_back(i - 1);
            j++;
            breakpoints.push_back(i);
            j++;
        }
    }

    std::vector<Segment> segments;
    const int num_breakpoints = static_cast<int>(breakpoints.size());
    for (int i = 0; i < num_breakpoints - 1; i++) {
        const int size = breakpoints[i + 1] - breakpoints[i] + 1;
        if (size < 3 && i % 2 != 0) continue;
        Segment segment;
        segment.indices_.resize(size);
        for (int j = breakpoints[i], k = 0; j <= breakpoints[i + 1]; j++, k++) {
            segment.indices_[k] = j;
        }
        segment.chromosome_ = chromosomes[include[breakpoints[i]]];
        segment.start_ = positions[include[breakpoints[i]]];
        segment.end_ = positions[include[breakpoints[i + 1]]];
        segments.push_back(segment);
    }
    return segments;
}
