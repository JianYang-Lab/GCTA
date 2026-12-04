#include "analysis/cojo/COJO.h"
#include "analysis/stat/Distributions.h"
#include "analysis/stat/StatLib.h"

#include "data/individual/GenotypeData.h"

#include "data/summary/AssociationSummary.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

void GenotypeData::read_summary_statistics(std::string metafile, bool gc, double gc_val, double frequency_threshold, SummaryStatistics& statistics) {
    double freq_diff_thresh = frequency_threshold;
    LOGGER << "\nReading GWAS summary-level statistics from [" + metafile + "] ..." << std::endl;
    std::ifstream meta(metafile.c_str());
    if (!meta) LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    std::string str_buf;

    std::vector<std::string> snplist, vs_buf;
    std::vector<association_summary::Row> rows;
    std::vector<association_summary::AlleleMismatch> allele_mismatches;
    std::getline(meta, str_buf); // the header line
    if (split_fields(str_buf, vs_buf) < 7) LOGGER.e(0, "format error in the input file [" + metafile + "].");
    statistics.phenotypic_variance_ = 0.0;
    statistics.gc_ = -1;
    const association_summary::ParseResult parsed = association_summary::parse(meta, snp_name_map_, gc);
    meta.close();
    const int count = parsed.count_;
    const std::vector<double>& phenotypic_variance_buffer = parsed.phenotypic_variance_;
    const std::vector<double>& gc_v_buf = parsed.gc_;
    association_summary::AlleleFilterResult allele_filter =
        association_summary::filter_alleles(parsed.rows_, snp_name_map_, snp_name_, allele1_, allele2_);
    rows = std::move(allele_filter.rows_);
    snplist = std::move(allele_filter.accepted_names_);
    allele_mismatches = std::move(allele_filter.mismatches_);
    LOGGER << "GWAS summary statistics of " << count << " SNPs read from [" + metafile + "]." << std::endl;
    statistics.phenotypic_variance_ = stat_lib::median(phenotypic_variance_buffer);
    LOGGER << "Phenotypic variance estimated from summary statistics of all " << count << " SNPs: " << statistics.phenotypic_variance_ << " (variance of logit for case-control studies)." << std::endl;
    if (gc) {
        if (gc_val > 0) {
            statistics.gc_ = gc_val;
            LOGGER << "User specified genomic inflation factor: " << statistics.gc_ << std::endl;
        } else {
            statistics.gc_ = stat_lib::median(gc_v_buf) / 0.455;
            LOGGER << "Genomic inflation factor calculated from " << count << " SNPs: " << statistics.gc_ << std::endl;
        }
        LOGGER << "p-values will be adjusted by the genomic control approach." << std::endl;
    }

    LOGGER << "Matching the GWAS meta-analysis results to the genotype data ..." << std::endl;
    update_id_map_kp(snplist, snp_name_map_, include_);
    if (mu_.empty()) calcu_mu();

    const association_summary::FrequencyMatchResult frequency_match =
        association_summary::match_frequencies(rows, include_, snp_name_, allele1_, allele2_,
                                               ref_a_, other_a_, mu_, freq_diff_thresh);
    const std::vector<int>& indx = frequency_match.accepted_rows_;
    const std::vector<association_summary::FrequencyMismatch>& frequency_mismatches = frequency_match.mismatches_;
    update_id_map_kp(frequency_match.accepted_names_, snp_name_map_, include_);

    if (!allele_mismatches.empty()) {
        std::string badsnpfile = out_ + ".badsnps";
        std::ofstream obadsnp(badsnpfile.c_str());
        association_summary::write_allele_mismatches(obadsnp, allele_mismatches);
        obadsnp.close();
        LOGGER << "Warning: can't match the reference alleles of " << allele_mismatches.size() << " SNPs to those in the genotype data. These SNPs have been saved in [" + badsnpfile + "]." << std::endl;
    }
    if (!frequency_mismatches.empty()) {
        std::string badsnpfile = out_ + ".freq.badsnps";
        std::ofstream obadsnp(badsnpfile.c_str());
        association_summary::write_frequency_mismatches(obadsnp, frequency_mismatches);
        obadsnp.close();
        LOGGER << frequency_mismatches.size() << " SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [" << badsnpfile << "]." << std::endl;
    }

    if (include_.empty()) LOGGER.e(0, "none of the SNPs in the GWAS summary data can be found in the genotype data.");
    else LOGGER << include_.size() << " SNPs are matched to the genotype data." << std::endl;

    if (mu_.empty()) calcu_mu();

    association_summary::Statistics<EigenVector::Scalar> summary_statistics =
        association_summary::statistics<EigenVector::Scalar>(
            rows, indx, gc, statistics.gc_,
            [](double value) { return distributions::chi_square_upper_sentinel(value, 1.0); });
    statistics.frequency_ = std::move(summary_statistics.freq_);
    statistics.beta_ = std::move(summary_statistics.beta_);
    statistics.beta_se_ = std::move(summary_statistics.se_);
    statistics.pvalue_ = std::move(summary_statistics.pval_);
    statistics.chisq_ = std::move(summary_statistics.chisq_);
    statistics.original_n_ = std::move(summary_statistics.sample_size_);
    statistics.residual_variance_ = statistics.phenotypic_variance_;
}

void GenotypeData::init_summary_statistics(std::string metafile, bool gc, double gc_val, double frequency_threshold, bool actual_genotypes, SummaryStatistics& statistics) {
    read_summary_statistics(metafile, gc, gc_val, frequency_threshold, statistics);

    int i = 0, j = 0, num_indi = keep_.size(), num_snp = include_.size();
    LOGGER << "Calculating the variance of SNP genotypes ..." << std::endl;
    statistics.reference_genotype_variance_.resize(num_snp);
    statistics.nd_.resize(num_snp);

    if (mu_.empty()) calcu_mu();
    #pragma omp parallel for
    for (i = 0; i < num_snp; i++) {
        EigenVector snp_genotypes;
        makex_eigen_vector(i, snp_genotypes, true, true);
        statistics.reference_genotype_variance_[i] = snp_genotypes.squaredNorm() / (double)num_indi;
    }
    cojo::summary_moments(statistics.frequency_, statistics.beta_, statistics.beta_se_, statistics.original_n_, statistics.reference_genotype_variance_, statistics.phenotypic_variance_, actual_genotypes, statistics.genotype_variance_, statistics.nd_);
}
