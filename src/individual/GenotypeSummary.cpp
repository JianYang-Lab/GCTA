#include "analysis/cojo/COJO.h"
#include "analysis/stat/Distributions.h"
#include "analysis/stat/StatLib.h"

#include "individual/GenotypeData.h"

#include "summary/AssociationSummary.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

void GenotypeData::read_summary_statistics(std::string metafile, bool GC, double GC_val, double frequency_threshold, SummaryStatistics& statistics) {
    double freq_diff_thresh = frequency_threshold;
    LOGGER << "\nReading GWAS summary-level statistics from [" + metafile + "] ..." << std::endl;
    std::ifstream Meta(metafile.c_str());
    if (!Meta) LOGGER.e(0, "cannot open the file [" + metafile + "] to read.");

    std::string str_buf;

    std::vector<std::string> snplist, vs_buf;
    std::vector<AssociationSummary::Row> rows;
    std::vector<AssociationSummary::AlleleMismatch> allele_mismatches;
    std::getline(Meta, str_buf); // the header line
    if (split_legacy_string(str_buf, vs_buf) < 7) LOGGER.e(0, "format error in the input file [" + metafile + "].");
    statistics.phenotypicVariance = 0.0;
    statistics.GC = -1;
    const AssociationSummary::ParseResult parsed = AssociationSummary::parse(Meta, snp_name_map_, GC);
    Meta.close();
    const int count = parsed.count;
    const std::vector<double>& phenotypicVarianceBuffer = parsed.phenotypicVariance;
    const std::vector<double>& GC_v_buf = parsed.GC;
    AssociationSummary::AlleleFilterResult allele_filter =
        AssociationSummary::filterAlleles(parsed.rows, snp_name_map_, snp_name_, allele1_, allele2_);
    rows = std::move(allele_filter.rows);
    snplist = std::move(allele_filter.acceptedNames);
    allele_mismatches = std::move(allele_filter.mismatches);
    LOGGER << "GWAS summary statistics of " << count << " SNPs read from [" + metafile + "]." << std::endl;
    statistics.phenotypicVariance = StatLib::median(phenotypicVarianceBuffer);
    LOGGER << "Phenotypic variance estimated from summary statistics of all " << count << " SNPs: " << statistics.phenotypicVariance << " (variance of logit for case-control studies)." << std::endl;
    if (GC) {
        if (GC_val > 0) {
            statistics.GC = GC_val;
            LOGGER << "User specified genomic inflation factor: " << statistics.GC << std::endl;
        } else {
            statistics.GC = StatLib::median(GC_v_buf) / 0.455;
            LOGGER << "Genomic inflation factor calculated from " << count << " SNPs: " << statistics.GC << std::endl;
        }
        LOGGER << "p-values will be adjusted by the genomic control approach." << std::endl;
    }

    LOGGER << "Matching the GWAS meta-analysis results to the genotype data ..." << std::endl;
    update_id_map_kp(snplist, snp_name_map_, include_);
    if (mu_.empty()) calcu_mu();

    const AssociationSummary::FrequencyMatchResult frequency_match =
        AssociationSummary::matchFrequencies(rows, include_, snp_name_, allele1_, allele2_,
                                             ref_A_, other_A_, mu_, freq_diff_thresh);
    const std::vector<int>& indx = frequency_match.acceptedRows;
    const std::vector<AssociationSummary::FrequencyMismatch>& frequency_mismatches = frequency_match.mismatches;
    update_id_map_kp(frequency_match.acceptedNames, snp_name_map_, include_);

    if (!allele_mismatches.empty()) {
        std::string badsnpfile = out_ + ".badsnps";
        std::ofstream obadsnp(badsnpfile.c_str());
        AssociationSummary::writeAlleleMismatches(obadsnp, allele_mismatches);
        obadsnp.close();
        LOGGER << "Warning: can't match the reference alleles of " << allele_mismatches.size() << " SNPs to those in the genotype data. These SNPs have been saved in [" + badsnpfile + "]." << std::endl;
    }
    if (!frequency_mismatches.empty()) {
        std::string badsnpfile = out_ + ".freq.badsnps";
        std::ofstream obadsnp(badsnpfile.c_str());
        AssociationSummary::writeFrequencyMismatches(obadsnp, frequency_mismatches);
        obadsnp.close();
        LOGGER << frequency_mismatches.size() << " SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [" << badsnpfile << "]." << std::endl;
    }

    if (include_.empty()) LOGGER.e(0, "none of the SNPs in the GWAS summary data can be found in the genotype data.");
    else LOGGER << include_.size() << " SNPs are matched to the genotype data." << std::endl;

    if (mu_.empty()) calcu_mu();

    AssociationSummary::Statistics<eigenVector::Scalar> summary_statistics =
        AssociationSummary::statistics<eigenVector::Scalar>(
            rows, indx, GC, statistics.GC,
            [](double value) { return Distributions::chiSquareUpperSentinel(value, 1.0); });
    statistics.frequency = std::move(summary_statistics.freq);
    statistics.beta = std::move(summary_statistics.beta);
    statistics.betaSe = std::move(summary_statistics.se);
    statistics.pvalue = std::move(summary_statistics.pval);
    statistics.chisq = std::move(summary_statistics.chisq);
    statistics.originalN = std::move(summary_statistics.sampleSize);
    statistics.residualVariance = statistics.phenotypicVariance;
}

void GenotypeData::init_summary_statistics(std::string metafile, bool GC, double GC_val, double frequency_threshold, bool actual_genotypes, SummaryStatistics& statistics) {
    read_summary_statistics(metafile, GC, GC_val, frequency_threshold, statistics);

    int i = 0, j = 0, num_indi = keep_.size(), num_snp = include_.size();
    LOGGER << "Calculating the variance of SNP genotypes ..." << std::endl;
    statistics.referenceGenotypeVariance.resize(num_snp);
    statistics.Nd.resize(num_snp);

    if (mu_.empty()) calcu_mu();
    #pragma omp parallel for
    for (i = 0; i < num_snp; i++) {
        eigenVector snp_genotypes;
        makex_eigenVector(i, snp_genotypes, true, true);
        statistics.referenceGenotypeVariance[i] = snp_genotypes.squaredNorm() / (double)num_indi;
    }
    COJO::summaryMoments(statistics.frequency, statistics.beta, statistics.betaSe, statistics.originalN, statistics.referenceGenotypeVariance, statistics.phenotypicVariance, actual_genotypes, statistics.genotypeVariance, statistics.Nd);
}
