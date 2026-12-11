#include "analysis/fastbat/MBATWorkflow.h"

#include "analysis/stat/Distributions.h"
#include "analysis/fastbat/MBAT.h"
#include "analysis/fastbat/SBAT.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <string>
#include <utility>
#include <vector>

MBATWorkflow::MBATWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void MBATWorkflow::run() {
    switch (options_.operation_) {
    case Operation::Gene:
        run_gene();
        break;
    case Operation::Set:
        run_set();
        break;
    }
}

void MBATWorkflow::run_gene() {
    int i = 0, j = 0;
    std::vector<int> snp_chr;
    std::vector<std::string> gene_name;
    std::vector<int> gene_chr, gene_bp1, gene_bp2;
    /////////////////////////////////////////
    // Step 1. Read snp and gene files
    /////////////////////////////////////////
    // Step 1.1  Read SNP association results based cojo ma format
    //  GC:  If this option is specified, p-values will be adjusted by the genomic control method.
    //  By default, the genomic inflation factor will be calculated from the summary-level statistics
    //  of all the SNPs unless you specify a value, e.g. --cojo-gc 1.05.
    GenotypeData::SummaryStatistics summary;
    init_summary_statistics(options_.summary_file_, options_.genomic_control_, options_.genomic_control_value_, options_.frequency_threshold_, false, summary);
    int snp_num = include_.size();
    // re-calculate chi-square
    std::vector<double> snp_chisq(snp_num);
    for (i = 0; i < snp_num; i++) snp_chisq[i] = distributions::chi_square_quantile(summary.pvalue_[i], 1.0);
    std::vector<std::string> snp_names(snp_num);
    std::vector<double> pvalues(snp_num), beta(snp_num), beta_se(snp_num);
    for (i = 0; i < snp_num; i++) {
        snp_names[i] = snp_name_[include_[i]];
        pvalues[i] = summary.pvalue_[i];
        beta[i] = summary.beta_[i];
        beta_se[i] = summary.beta_se_[i];
    }

    // Step 1.2  Read gene file
    sbat::GeneAnnotation annotation = sbat::read_gene_annotation(options_.gene_annotation_file_);
    gene_name = std::move(annotation.names_);
    gene_chr = std::move(annotation.chromosomes_);
    gene_bp1 = std::move(annotation.starts_);
    gene_bp2 = std::move(annotation.ends_);

    /////////////////////////////////////////
    // Step 2. Map snps to genes
    /////////////////////////////////////////
    LOGGER << "Mapping the physical positions of genes to SNP data (gene boundaries: " << options_.window_size_ / 1000 << "Kb away from UTRs) ..." << std::endl;

    std::vector<int> gene_mapped_idx;
    int gene_num = gene_name.size();
    std::vector<std::string> gene2snp_1(gene_num), gene2snp_2(gene_num);
    std::vector<sbat::Locus> snps(snp_num);
    for (i = 0; i < snp_num; i++) snps[i] = {snp_name_[include_[i]], chr_[include_[i]], bp_[include_[i]]};
    std::vector<sbat::GeneRegion> genes(gene_num);
    for (i = 0; i < gene_num; i++) genes[i] = {gene_chr[i], gene_bp1[i], gene_bp2[i]};
    const std::vector<sbat::GeneMapping> mappings = sbat::map_genes(snps, genes, options_.window_size_);
    int mapped = 0;
    for (i = 0; i < gene_num; i++) {
        gene2snp_1[i] = mappings[i].start_;
        gene2snp_2[i] = mappings[i].end_;
        if (mappings[i].start_ != "NA" && mappings[i].end_ != "NA") {
            mapped++;
            gene_mapped_idx.push_back(i);
        }
    }
    if (mapped < 1) LOGGER.e(0, "no gene can be mapped to the SNP data. Please check the input data regarding chromosome and bp.");
    else LOGGER << mapped << " genes have been mapped to SNP data." << std::endl;

    /////////////////////////////////////////
    // Step 3. Run gene-based test.
    /////////////////////////////////////////
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nRunning mBAT-combo analysis for " << mapped << " gene(s) ..." << std::endl;

    LOGGER << "For computing fastBAT test statistics, SNPs are pruned with LD rsq cutoff of = " << options_.ld_cutoff_ * options_.ld_cutoff_
           << " (set by --ld-cutoff 0.9 as default)." << std::endl;
    LOGGER << "For computing mBAT test statistics, top principal components are selected to explain at least " << options_.svd_gamma_ * 100
           << "% of variance in LD (set by --svd-gamma 0.9 as default)." << std::endl;
    std::vector<std::string> min_snp_name(mapped);
    std::vector<double> min_snp_pval(mapped);
    std::vector<int> snp_num_in_gene(mapped);
    std::vector<int> snp_num_in_gene_mbat(mapped);
    std::map<std::string, int>::iterator iter1, iter2;
    std::string rgoodsnpfile = out_ + ".gene.snpset.mbat";
    std::ofstream rogoodsnp;
    if (options_.write_snpset_) {
        rogoodsnp.open(rgoodsnpfile.c_str());
        if (!rogoodsnp) LOGGER.e(0, "cannot open the file [" + rgoodsnpfile + "] to write.");
    }
    ////////////////////////////////////////////////////
    Eigen::VectorXd p_mbat_combo, p_mbat_svd_prop, fastbat_gene_pvalue, chisq_mbat, chisq_o;
    p_mbat_combo.resize(mapped);
    p_mbat_svd_prop.resize(mapped);
    fastbat_gene_pvalue.resize(mapped);
    chisq_mbat.resize(mapped);
    chisq_o.resize(mapped);
    std::map<int, int> include_in_gene;
    std::vector<int> eigenvalue_num_mbat(mapped);
    int gene_analyzed = 0;

    /// save output results
    std::string filename = out_ + ".gene.assoc.mbat";
    LOGGER << "Saving the results of the mBAT analysis to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    mbat::write_gene_header(ofile, options_.print_all_p_);

    // Dectecting gene with snp > 10,000
    for (j = 0; j < mapped; j++) {
        include_in_gene.clear();
        int gene_ori_idx = gene_mapped_idx[j];
        std::vector<int> snp_indx;
        iter1 = snp_name_map_.find(gene2snp_1[gene_ori_idx]);
        iter2 = snp_name_map_.find(gene2snp_2[gene_ori_idx]);
        bool skip = false;
        if (iter1 == snp_name_map_.end() || iter2 == snp_name_map_.end() || iter1->second >= iter2->second) skip = true;
        //
        std::vector<int>::iterator iter_include;
        int idx_include_in_gene;
        iter_include = std::find(include_.begin(), include_.end(), iter1->second);
        if (iter_include != include_.cend()) {
            idx_include_in_gene = std::distance(include_.begin(), iter_include);
        }
        for (int k = idx_include_in_gene; k < snp_num; k++) {
            if (include_[k] > iter2->second) {
                break;
            }
            snp_indx.push_back(include_[k]);
            include_in_gene.insert(std::pair<int, int>(include_[k], k));
        }

        snp_num_in_gene[j] = snp_indx.size(); // assume snp_name_index is ordered and continuous
        snp_num_in_gene_mbat[j] = snp_num_in_gene[j];
        if (!skip && snp_num_in_gene[j] > 10000) {
            LOGGER << "The following genes have > 10000 SNPs which may take at least a few minutes for each test. You may consider removing these genes from the input list if it takes too much time." << std::endl;
            LOGGER << gene_name[gene_ori_idx] << std::endl; // "\t"<< snp_name_[snp_indx[k]]<< std::endl;
        }
    }

    // Do mBAT analysis for each gene
    for (j = 0; j < mapped; j++) {
        include_in_gene.clear();
        int gene_ori_idx = gene_mapped_idx[j];
        std::vector<int> snp_indx;
        iter1 = snp_name_map_.find(gene2snp_1[gene_ori_idx]);
        iter2 = snp_name_map_.find(gene2snp_2[gene_ori_idx]);
        bool skip = false;
        if (iter1 == snp_name_map_.end() || iter2 == snp_name_map_.end() || iter1->second >= iter2->second) skip = true;
        //
        std::vector<int>::iterator iter_include;
        int idx_include_in_gene;
        iter_include = std::find(include_.begin(), include_.end(), iter1->second);
        if (iter_include != include_.cend()) {
            idx_include_in_gene = std::distance(include_.begin(), iter_include);
        }
        for (int k = idx_include_in_gene; k < snp_num; k++) {
            if (include_[k] > iter2->second) {
                break;
            }
            snp_indx.push_back(include_[k]);
            include_in_gene.insert(std::pair<int, int>(include_[k], k));
        }

        snp_num_in_gene[j] = snp_indx.size(); // assume snp_name_index is ordered and continuous
        snp_num_in_gene_mbat[j] = snp_num_in_gene[j];
        if (skip) {
            p_mbat_combo[j] = 2.0;
            snp_num_in_gene[j] = 0;
            continue;
        }

        if (options_.write_snpset_) {
            std::vector<std::string> retained_snps;
            for (int index : snp_indx) retained_snps.push_back(snp_name_[index]);
            sbat::write_retained_subset(rogoodsnp, {gene_name[gene_ori_idx], retained_snps});
        }
        // Step 3.1 run mBAT analysis
        // calculate LD matrix
        // Step 3.2 run fastBAT
        // actually both mBAT and fatBAT use LD matrix, it may be possible to use one LD matrix to speed up later.
        std::vector<int> snp_include_gene;
        if (mu_.empty()) calcu_mu();
        chisq_o[j] = 0;
        for (int index : snp_indx) {
            chisq_o[j] += snp_chisq[include_in_gene[index]];
            snp_include_gene.push_back(include_in_gene[index]);
        }
        const mbat::SetResult result = mbat::evaluate_set(
            snp_include_gene, snp_names, pvalues, beta, beta_se, snp_chisq, options_.svd_gamma_, options_.ld_cutoff_,
            [this, cutoff = options_.ld_cutoff_](const std::vector<int>& indices) {
                std::vector<int> lambda_indices(indices);
                Eigen::VectorXd eigenval;
                int count = 0;
                std::vector<int> subset;
                Eigen::MatrixXf rval(indices.size(), indices.size());
                calculate_lambda(lambda_indices, rval, eigenval, count, cutoff, subset);
                return sbat::Result{rval, subset, count, eigenval};
            });
        chisq_o[j] = result.fastbat_chisq_;
        snp_num_in_gene[j] = result.count_;
        fastbat_gene_pvalue[j] = result.fastbat_pvalue_;
        min_snp_pval[j] = result.top_pvalue_;
        min_snp_name[j] = result.top_name_;
        eigenvalue_num_mbat[j] = result.eigenvalue_count_;
        chisq_mbat[j] = result.mbat_chisq_;
        p_mbat_svd_prop[j] = result.mbat_pvalue_;
        p_mbat_combo[j] = result.combined_pvalue_;

        /////////////////////////////////////////
        // Step 4. output
        /////////////////////////////////////////
        if (p_mbat_combo[j] > 1.5) continue;
        gene_analyzed++;
        const mbat::GeneOutputRecord record = {
            gene_name[gene_ori_idx], gene_chr[gene_ori_idx], gene_bp1[gene_ori_idx], gene_bp2[gene_ori_idx],
            snp_num_in_gene_mbat[j], gene2snp_1[gene_ori_idx], gene2snp_2[gene_ori_idx], min_snp_name[j],
            min_snp_pval[j], eigenvalue_num_mbat[j], chisq_mbat[j], p_mbat_combo[j], p_mbat_svd_prop[j], chisq_o[j],
            fastbat_gene_pvalue[j]};
        mbat::write_gene_row(ofile, record, options_.print_all_p_);
    }
    ofile.close();
    rogoodsnp.close();
}

void MBATWorkflow::run_set() {
    /////////////////////////////////////////
    // Step 1. read snp set file and ma file.
    /////////////////////////////////////////
    int i = 0, j = 0;

    // read SNP set file
    std::vector<std::string> set_name;
    std::vector<std::vector<std::string>> snpset;
    read_snp_sets(options_.snpset_file_, set_name, snpset);
    int set_num = set_name.size();

    // read SNP association results
    std::vector<std::string> snp_name;
    std::vector<int> snp_chr, snp_bp;
    std::vector<double> snp_pval;
    std::vector<double> beta;
    std::vector<double> beta_se;
    GenotypeData::SummaryStatistics summary;
    init_summary_statistics(options_.summary_file_, options_.genomic_control_, options_.genomic_control_value_, options_.frequency_threshold_, false, summary);
    int snp_num = include_.size();
    // re-calculate chi-square
    std::vector<double> snp_chisq(snp_num);
    snp_pval.resize(snp_num);
    snp_name.resize(snp_num);
    snp_chr.resize(snp_num);
    snp_bp.resize(snp_num);
    beta.resize(snp_num);
    beta_se.resize(snp_num);
    for (i = 0; i < snp_num; i++) {
        snp_name[i] = snp_name_[include_[i]];
        snp_chr[i] = chr_[include_[i]];
        snp_bp[i] = bp_[include_[i]];
        snp_pval[i] = summary.pvalue_[i];
        beta[i] = summary.beta_[i];
        beta_se[i] = summary.beta_se_[i];
        snp_chisq[i] = distributions::chi_square_quantile(summary.pvalue_[i], 1.0);
    }
    /////////////////////////////////////////
    // Step 2. Map snp to gene cis-region.
    /////////////////////////////////////////
    // we don't have to do this like mbat_gene,

    /////////////////////////////////////////
    // Step 3. Run gene-based test.
    /////////////////////////////////////////
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nRunning mBAT-combo analysis for " << set_num << " gene(s) ..." << std::endl;

    LOGGER << "For computing fastBAT test statistics, SNPs are pruned with LD rsq cutoff of = " << options_.ld_cutoff_ * options_.ld_cutoff_
           << " (set by --ld-cutoff 0.9 as default)." << std::endl;
    LOGGER << "For computing mBAT test statistics, top principal components are selected to explain at least " << options_.svd_gamma_ * 100
           << "% of variance in LD (set by --svd-gamma 0.9 as default)." << std::endl;

    std::vector<std::string> min_snp_name(set_num);
    std::vector<double> min_snp_pval(set_num);
    std::vector<int> snp_num_in_set(set_num);      // = snp_num_in_set
    std::vector<int> snp_num_in_set_mbat(set_num); // = snp_num_in_set_mbat;
    std::map<std::string, int>::iterator iter;
    std::map<std::string, int> snp_name_map;
    std::string rgoodsnpfile = out_ + ".set.snpset.mbat";
    std::ofstream rogoodsnp;
    if (options_.write_snpset_) {
        rogoodsnp.open(rgoodsnpfile.c_str());
        if (!rogoodsnp) LOGGER.e(0, "cannot open the file [" + rgoodsnpfile + "] to write.");
    }
    const int num_snps = static_cast<int>(snp_name.size());
    for (i = 0; i < num_snps; i++) snp_name_map.insert(std::pair<std::string, int>(snp_name[i], i));
    ////////////////////////////////////////////////////
    Eigen::VectorXd p_mbat_combo, p_mbat_svd_prop, fastbat_set_pvalue, chisq_mbat, chisq_o;
    p_mbat_combo.resize(set_num);
    p_mbat_svd_prop.resize(set_num);
    fastbat_set_pvalue.resize(set_num);
    chisq_mbat.resize(set_num);
    chisq_o.resize(set_num);
    std::map<int, int> include_in_gene;
    std::vector<int> eigenvalue_num_mbat(set_num);
    int gene_analyzed = 0;

    /// save output results
    std::string filename = out_ + ".set.assoc.mbat";
    LOGGER << "Saving the results of the mBAT analysis to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    mbat::write_set_header(ofile, options_.print_all_p_);

    // Dectecting gene with snp > 10,000
    for (i = 0; i < set_num; i++) {
        bool skip = false;
        if (snpset[i].size() < 1) skip = true;
        std::vector<int> snp_indx;
        const int num_set_snps = static_cast<int>(snpset[i].size());
        for (j = 0; j < num_set_snps; j++) {
            iter = snp_name_map.find(snpset[i][j]);
            if (iter != snp_name_map.end()) snp_indx.push_back(iter->second);
        }
        snp_num_in_set[i] = snp_indx.size();
        snp_num_in_set_mbat[i] = snp_indx.size();
        if (!skip && snp_num_in_set[i] > 10000) {
            LOGGER << "The following sets have > 10000 SNPs which may take at least a few minutes for each test. You may consider removing these genes from the input list if it takes too much time." << std::endl;
            LOGGER << set_name[i] << std::endl; // "\t" << snp_name[snp_indx[k]] << std::endl;
        }
    }

    // Do mBAT analysis for each set
    for (i = 0; i < set_num; i++) {
        bool skip = false;
        if (snpset[i].size() < 1) skip = true;
        std::vector<int> snp_indx;
        const int num_set_snps = static_cast<int>(snpset[i].size());
        for (j = 0; j < num_set_snps; j++) {
            iter = snp_name_map.find(snpset[i][j]);
            if (iter != snp_name_map.end()) snp_indx.push_back(iter->second);
        }
        snp_num_in_set[i] = snp_indx.size();
        snp_num_in_set_mbat[i] = snp_indx.size();
        if (skip) {
            p_mbat_combo[i] = 2.0;
            snp_num_in_set[i] = 0;
            continue;
        }

        const mbat::SetResult result = mbat::evaluate_set(
            snp_indx, snp_name, snp_pval, beta, beta_se, snp_chisq, options_.svd_gamma_, options_.ld_cutoff_,
            [this, cutoff = options_.ld_cutoff_](const std::vector<int>& indices) {
                std::vector<int> lambda_indices(indices);
                Eigen::VectorXd eigenval;
                int count = 0;
                std::vector<int> subset;
                Eigen::MatrixXf rval(indices.size(), indices.size());
                calculate_lambda(lambda_indices, rval, eigenval, count, cutoff, subset);
                return sbat::Result{rval, subset, count, eigenval};
            });
        chisq_o[i] = result.fastbat_chisq_;
        snp_num_in_set[i] = result.count_;
        fastbat_set_pvalue[i] = result.fastbat_pvalue_;
        min_snp_pval[i] = result.top_pvalue_;
        min_snp_name[i] = result.top_name_;
        eigenvalue_num_mbat[i] = result.eigenvalue_count_;
        chisq_mbat[i] = result.mbat_chisq_;
        p_mbat_svd_prop[i] = result.mbat_pvalue_;
        p_mbat_combo[i] = result.combined_pvalue_;

        if (options_.write_snpset_ && result.multi_snp_) {
            std::vector<std::string> retained_snps;
            for (int index : snp_indx) retained_snps.push_back(snp_name[index]);
            sbat::write_retained_subset(rogoodsnp, {set_name[i], retained_snps});
        }

        /////////////////////////////////////////
        // Step 4. output
        /////////////////////////////////////////
        if (p_mbat_combo[i] > 1.5) continue;
        gene_analyzed++;
        const mbat::SetOutputRecord record = {
            set_name[i], snp_num_in_set_mbat[i], min_snp_name[i], min_snp_pval[i], eigenvalue_num_mbat[i],
            chisq_mbat[i], p_mbat_combo[i], p_mbat_svd_prop[i], chisq_o[i], fastbat_set_pvalue[i]};
        mbat::write_set_row(ofile, record, options_.print_all_p_);
    }
    ofile.close();
    rogoodsnp.close();
}

void MBATWorkflow::calculate_lambda(std::vector<int>& snp_indx, Eigen::MatrixXf& rval, Eigen::VectorXd& eigenval, int& snp_count, double ld_cutoff, std::vector<int>& sub_indx) {
    Eigen::MatrixXf genotypes;
    make_x_mat_subset(genotypes, snp_indx, false);
    sbat::Result result = sbat::calculate_lambda(genotypes, ld_cutoff);
    rval = std::move(result.correlation_);
    sub_indx = std::move(result.subset_);
    snp_count = result.count_;
    eigenval = std::move(result.eigenvalues_);
}
