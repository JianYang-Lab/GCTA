#include "analysis/fastbat/SBATWorkflow.h"

#include "analysis/stat/Distributions.h"
#include "analysis/fastbat/SBAT.h"

#include "individual/GenotypeData.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

SBATWorkflow::SBATWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void SBATWorkflow::run() {
    switch (options_.operation) {
    case Operation::Gene:
        runGene();
        break;
    case Operation::Set:
        runSet();
        break;
    case Operation::Segment:
        runSegment();
        break;
    }
}

void SBATWorkflow::runGene() {
    int i = 0;

    // read SNP association results
    std::vector<std::string> snp_name;
    std::vector<int> snp_chr, snp_bp;
    std::vector<double> snp_pval;
    GenotypeData::SummaryStatistics summary;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, false, summary);
    int snp_num = include_.size();
    // re-calculate chi-square
    std::vector<double> snp_chisq(snp_num);
    snp_pval.resize(snp_num);
    snp_name.resize(snp_num);
    snp_chr.resize(snp_num);
    snp_bp.resize(snp_num);
    for (i = 0; i < snp_num; i++) {
        snp_name[i] = snp_name_[include_[i]];
        snp_chr[i] = chr_[include_[i]];
        snp_bp[i] = bp_[include_[i]];
        snp_pval[i] = summary.pvalue[i];
        snp_chisq[i] = Distributions::chiSquareQuantile(summary.pvalue[i], 1.0);
    }

    // read gene list
    std::vector<std::string> gene_name;
    std::vector<int> gene_chr, gene_bp1, gene_bp2;
    SBAT::GeneAnnotation annotation = SBAT::readGeneAnnotation(options_.geneAnnotationFile);
    gene_name = std::move(annotation.names);
    gene_chr = std::move(annotation.chromosomes);
    gene_bp1 = std::move(annotation.starts);
    gene_bp2 = std::move(annotation.ends);

    // map genes to SNPs
    LOGGER << "Mapping the physical positions of genes to SNP data (gene boundaries: " << options_.windowSize / 1000 << "Kb away from UTRs) ..." << std::endl;
    int gene_num = gene_name.size();
    std::vector<SBAT::Locus> snps(snp_num);
    for (i = 0; i < snp_num; i++) snps[i] = {snp_name[i], snp_chr[i], snp_bp[i]};
    std::vector<SBAT::GeneRegion> genes(gene_num);
    for (i = 0; i < gene_num; i++) genes[i] = {gene_chr[i], gene_bp1[i], gene_bp2[i]};
    const std::vector<SBAT::GeneMapping> mappings = SBAT::mapGenes(snps, genes, options_.windowSize);
    int mapped = 0;
    for (i = 0; i < gene_num; i++) {
        if (mappings[i].start != "NA" && mappings[i].end != "NA") mapped++;
    }
    if (mapped < 1) LOGGER.e(0, "no gene can be mapped to the SNP data. Please check the input data regarding chromosome and bp.");
    else LOGGER << mapped << " genes have been mapped to SNP data." << std::endl;

    // run gene-based test
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nRunning fastBAT analysis for genes ..." << std::endl;
    if (options_.ldCutoff < 1) LOGGER << "Pruning SNPs with LD rsq cutoff = " << options_.ldCutoff * options_.ldCutoff << std::endl;
    std::vector<double> gene_pval(gene_num), chisq_o(gene_num), min_snp_pval(gene_num), eigenval_fastbat(gene_num);
    std::vector<std::string> min_snp_name(gene_num);
    std::vector<int> snp_num_in_gene(gene_num);
    std::map<std::string, int>::iterator iter1, iter2;
    std::map<std::string, int> snp_name_map;
    std::string rgoodsnpfile = out_ + ".gene.snpset";
    std::ofstream rogoodsnp;

    if (options_.writeSnpset) rogoodsnp.open(rgoodsnpfile.c_str());
    const int numSnps = static_cast<int>(snp_name.size());
    for (i = 0; i < numSnps; i++) snp_name_map.insert(std::pair<std::string, int>(snp_name[i], i));
    for (i = 0; i < gene_num; i++) {
        iter1 = snp_name_map.find(mappings[i].start);
        iter2 = snp_name_map.find(mappings[i].end);
        bool skip = false;
        if (iter1 == snp_name_map.end() || iter2 == snp_name_map.end() || iter1->second >= iter2->second) skip = true;
        snp_num_in_gene[i] = skip ? 0 : iter2->second - iter1->second + 1;
        if (!skip && snp_num_in_gene[i] > 10000) {
            LOGGER << "Warning: Too many SNPs in the gene region [" << gene_name[i] << "]. Maximum limit is 10000. This gene is ignored in the analysis." << std::endl;
            skip = true;
        }
        if (skip) {
            gene_pval[i] = 2.0;
            snp_num_in_gene[i] = 0;
            continue;
        }
        std::vector<int> snp_indx;
        for (int j = iter1->second; j <= iter2->second; j++) snp_indx.push_back(j);
        const SBAT::SetResult result = SBAT::evaluateSet(
            snp_indx, snp_name, snp_pval, snp_chisq, options_.ldCutoff,
            [this, cutoff = options_.ldCutoff](const std::vector<int>& indices) {
                std::vector<int> lambda_indices(indices);
                Eigen::VectorXd eigenval;
                int count = 0;
                std::vector<int> subset;
                calculateLambda(lambda_indices, eigenval, count, cutoff, subset);
                return SBAT::Result{Eigen::MatrixXf(), subset, count, eigenval};
            });
        chisq_o[i] = result.chisq;
        snp_num_in_gene[i] = result.count;
        gene_pval[i] = result.pvalue;
        min_snp_pval[i] = result.topPvalue;
        min_snp_name[i] = result.topName;

        if (options_.writeSnpset && result.multiSNP) {
            SBAT::RetainedSubset subset{gene_name[i], {}};
            for (int index : result.subset) {
                subset.snpNames.push_back(snp_name[snp_indx[index]]);
            }
            SBAT::writeRetainedSubset(rogoodsnp, subset);
        }

        if ((i + 1) % 100 == 0 || (i + 1) == gene_num) LOGGER << i + 1 << " of " << gene_num << " genes.\r";
    }

    std::string filename = out_ + ".gene.fastbat";
    LOGGER << "\nSaving the results of the fastBAT analysis to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<SBAT::GeneRecord> records;
    for (i = 0; i < gene_num; i++) {
        records.push_back({gene_name[i], gene_chr[i], gene_bp1[i], gene_bp2[i], snp_num_in_gene[i],
                           mappings[i].start, mappings[i].end, chisq_o[i], gene_pval[i], min_snp_pval[i],
                           min_snp_name[i]});
    }
    SBAT::writeGeneFastBAT(ofile, records);
    ofile.close();
    if (options_.writeSnpset) {
        LOGGER << "The SNP sets have been saved in file [" << rgoodsnpfile << "]." << std::endl;
        rogoodsnp.close();
    }
}

void SBATWorkflow::runSet() {
    int i = 0, j = 0;

    // read SNP set file
    std::vector<std::string> set_name;
    std::vector<std::vector<std::string>> snpset;
    read_snp_sets(options_.snpsetFile, set_name, snpset);
    int set_num = set_name.size();

    // read SNP association results
    std::vector<std::string> snp_name;
    std::vector<int> snp_chr, snp_bp;
    std::vector<double> snp_pval;
    GenotypeData::SummaryStatistics summary;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, false, summary);
    int snp_num = include_.size();
    // re-calculate chi-square
    std::vector<double> snp_chisq(snp_num);
    snp_pval.resize(snp_num);
    snp_name.resize(snp_num);
    snp_chr.resize(snp_num);
    snp_bp.resize(snp_num);
    for (i = 0; i < snp_num; i++) {
        snp_name[i] = snp_name_[include_[i]];
        snp_chr[i] = chr_[include_[i]];
        snp_bp[i] = bp_[include_[i]];
        snp_pval[i] = summary.pvalue[i];
        snp_chisq[i] = Distributions::chiSquareQuantile(summary.pvalue[i], 1.0);
    }
    // run gene-based test
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nRunning fastBAT analysis ..." << std::endl;
    if (options_.ldCutoff < 1) LOGGER << "Pruning SNPs with maximum LD cutoff " << options_.ldCutoff << std::endl;
    std::vector<double> set_pval(set_num), chisq_o(set_num), min_snp_pval(set_num);
    std::vector<std::string> min_snp_name(set_num);
    std::vector<int> snp_num_in_set(set_num);
    std::map<std::string, int>::iterator iter;
    std::map<std::string, int> snp_name_map;

    std::string rgoodsnpfile = out_ + ".snpset";
    std::ofstream rogoodsnp;
    if (options_.writeSnpset) rogoodsnp.open(rgoodsnpfile.c_str());

    const int numSnps = static_cast<int>(snp_name.size());
    for (i = 0; i < numSnps; i++) snp_name_map.insert(std::pair<std::string, int>(snp_name[i], i));
    for (i = 0; i < set_num; i++) {
        bool skip = false;
        if (snpset[i].size() < 1) skip = true;
        std::vector<int> snp_indx;
        const int numSetSnps = static_cast<int>(snpset[i].size());
        for (j = 0; j < numSetSnps; j++) {
            iter = snp_name_map.find(snpset[i][j]);
            if (iter != snp_name_map.end()) snp_indx.push_back(iter->second);
        }
        snp_num_in_set[i] = snp_indx.size();
        if (!skip && snp_num_in_set[i] > 20000) {
            LOGGER << "Warning: Too many SNPs in the set [" << set_name[i] << "]. Maximum limit is 20000. This gene is ignored in the analysis." << std::endl;
            skip = true;
        }
        if (skip) {
            set_pval[i] = 2.0;
            snp_num_in_set[i] = 0;
            continue;
        }
        const SBAT::SetResult result = SBAT::evaluateSet(
            snp_indx, snp_name, snp_pval, snp_chisq, options_.ldCutoff,
            [this, cutoff = options_.ldCutoff](const std::vector<int>& indices) {
                std::vector<int> lambda_indices(indices);
                Eigen::VectorXd eigenval;
                int count = 0;
                std::vector<int> subset;
                calculateLambda(lambda_indices, eigenval, count, cutoff, subset);
                return SBAT::Result{Eigen::MatrixXf(), subset, count, eigenval};
            });
        chisq_o[i] = result.chisq;
        snp_num_in_set[i] = result.count;
        set_pval[i] = result.pvalue;
        min_snp_pval[i] = result.topPvalue;
        min_snp_name[i] = result.topName;

        if (options_.writeSnpset && result.multiSNP) {
            SBAT::RetainedSubset subset{set_name[i], {}};
            for (int index : result.subset) {
                subset.snpNames.push_back(snp_name[snp_indx[index]]);
            }
            SBAT::writeRetainedSubset(rogoodsnp, subset);
        }

        if ((i + 1) % 100 == 0 || (i + 1) == set_num) LOGGER << i + 1 << " of " << set_num << " sets.\r";
    }

    std::string filename = out_ + ".fastbat";
    LOGGER << "\nSaving the results of the fastBAT analysis to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<SBAT::SetRecord> records;
    for (i = 0; i < set_num; i++) {
        records.push_back({set_name[i], snp_num_in_set[i], chisq_o[i], set_pval[i], min_snp_pval[i],
                           min_snp_name[i]});
    }
    SBAT::writeFastBAT(ofile, records);
    ofile.close();
    if (options_.writeSnpset) {
        LOGGER << "The SNP sets have been saved in file [" << rgoodsnpfile << "]." << std::endl;
        rogoodsnp.close();
    }
}

void SBATWorkflow::runSegment() {
    int i = 0;

    // read SNP association results

    std::vector<std::string> snp_name;
    std::vector<int> snp_chr, snp_bp;
    std::vector<double> snp_pval;
    GenotypeData::SummaryStatistics summary;
    init_summary_statistics(options_.summaryFile, options_.genomicControl, options_.genomicControlValue, options_.frequencyThreshold, false, summary);
    int snp_num = include_.size();
    // re-calculate chi-square
    std::vector<double> snp_chisq(snp_num);
    snp_pval.resize(snp_num);
    snp_name.resize(snp_num);
    snp_chr.resize(snp_num);
    snp_bp.resize(snp_num);
    for (i = 0; i < snp_num; i++) {
        snp_name[i] = snp_name_[include_[i]];
        snp_chr[i] = chr_[include_[i]];
        snp_bp[i] = bp_[include_[i]];
        snp_pval[i] = summary.pvalue[i];
        snp_chisq[i] = Distributions::chiSquareQuantile(summary.pvalue[i], 1.0);
    }

    // run gene-based test
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nRunning fastBAT analysis at genomic segments with a length of " << options_.segmentSize / 1000 << "Kb ..." << std::endl;
    if (options_.ldCutoff < 1) LOGGER << "Pruning SNPs with maximum LD cutoff " << options_.ldCutoff << std::endl;
    std::vector<std::vector<int>> snp_set_indx;
    std::vector<int> set_chr, set_start_bp, set_end_bp;
    segmentBlocks(options_.segmentSize, snp_set_indx, set_chr, set_start_bp, set_end_bp);
    int set_num = snp_set_indx.size();
    std::vector<double> set_pval(set_num), chisq_o(set_num), min_snp_pval(set_num);
    std::vector<std::string> min_snp_name(set_num);
    std::vector<int> snp_num_in_set(set_num);

    std::string rgoodsnpfile = out_ + ".seg.snpset";
    std::ofstream rogoodsnp;
    if (options_.writeSnpset) rogoodsnp.open(rgoodsnpfile.c_str());

    for (i = 0; i < set_num; i++) {
        bool skip = false;
        std::vector<int> snp_indx = snp_set_indx[i];
        if (snp_indx.size() < 1) skip = true;
        snp_num_in_set[i] = snp_indx.size();
        if (!skip && snp_num_in_set[i] > 20000) {
            LOGGER << "Warning: Too many SNPs in the set on [chr" << set_chr[i] << ":" << set_start_bp[i] << "-" << set_end_bp[i] << "]. Maximum limit is 20000. This gene is ignored in the analysis." << std::endl;
            skip = true;
        }
        if (skip) {
            set_pval[i] = 2.0;
            snp_num_in_set[i] = 0;
            continue;
        }
        const SBAT::SetResult result = SBAT::evaluateSet(
            snp_indx, snp_name, snp_pval, snp_chisq, options_.ldCutoff,
            [this, cutoff = options_.ldCutoff](const std::vector<int>& indices) {
                std::vector<int> lambda_indices(indices);
                Eigen::VectorXd eigenval;
                int count = 0;
                std::vector<int> subset;
                calculateLambda(lambda_indices, eigenval, count, cutoff, subset);
                return SBAT::Result{Eigen::MatrixXf(), subset, count, eigenval};
            });
        chisq_o[i] = result.chisq;
        snp_num_in_set[i] = result.count;
        set_pval[i] = result.pvalue;
        min_snp_pval[i] = result.topPvalue;
        min_snp_name[i] = result.topName;

        if (options_.writeSnpset && result.multiSNP) {
            SBAT::RetainedSubset subset{"SEG" + std::to_string(i) + ":" + std::to_string(set_start_bp[i]) + "-" +
                                            std::to_string(set_end_bp[i]),
                                        {}};
            for (int index : result.subset) {
                subset.snpNames.push_back(snp_name[snp_indx[index]]);
            }
            SBAT::writeRetainedSubset(rogoodsnp, subset);
        }

        if ((i + 1) % 100 == 0 || (i + 1) == set_num) LOGGER << i + 1 << " of " << set_num << " sets.\r";
    }

    std::string filename = out_ + ".seg.fastbat";
    LOGGER << "\nSaving the results of the segment-based fastBAT analysis to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    std::vector<SBAT::SegmentRecord> records;
    for (i = 0; i < set_num; i++) {
        records.push_back({set_chr[i], set_start_bp[i], set_end_bp[i], snp_num_in_set[i], chisq_o[i],
                           set_pval[i], min_snp_pval[i], min_snp_name[i]});
    }
    SBAT::writeSegmentFastBAT(ofile, records);
    ofile.close();
    if (options_.writeSnpset) {
        LOGGER << "The SNP sets have been saved in file [" << rgoodsnpfile << "]." << std::endl;
        rogoodsnp.close();
    }
}

void SBATWorkflow::segmentBlocks(int seg_size, std::vector<std::vector<int>>& snp_set_indx, std::vector<int>& set_chr, std::vector<int>& set_start_bp, std::vector<int>& set_end_bp) {
    const std::vector<SBAT::Segment> segments = SBAT::makeSegments(include_, chr_, bp_, seg_size);
    snp_set_indx.clear();
    set_chr.clear();
    set_start_bp.clear();
    set_end_bp.clear();
    for (const SBAT::Segment& segment : segments) {
        snp_set_indx.push_back(segment.indices);
        set_chr.push_back(segment.chromosome);
        set_start_bp.push_back(segment.start);
        set_end_bp.push_back(segment.end);
    }
}

void SBATWorkflow::calculateLambda(std::vector<int>& snp_indx, Eigen::VectorXd& eigenval, int& snp_count, double ld_cutoff, std::vector<int>& sub_indx) {
    Eigen::MatrixXf genotypes;
    make_x_mat_subset(genotypes, snp_indx, false);
    SBAT::Result result = SBAT::calculateLambda(genotypes, ld_cutoff);
    sub_indx = std::move(result.subset);
    snp_count = result.count;
    eigenval = std::move(result.eigenvalues);
}
