#include "infra/numeric_backend.h"

#include "analysis/fastbat/MBAT.h"

#include "analysis/stat/Distributions.h"
#include "analysis/fastbat/SBAT.h"

#include "infra/Logger.h"
#include "infra/symmetric_eigen.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#if defined _WIN32 || defined _WIN64
#include <corecrt_math_defines.h>
#endif

void mbat::write_set_header(std::ostream& out, bool print_all) {
    out << "Set\tNo.SNPs\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo";
    if (print_all) out << "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    out << std::endl;
}

void mbat::write_set_row(std::ostream& out, const SetOutputRecord& record, bool print_all) {
    out << record.name_ << "\t" << record.count_ << "\t" << record.top_name_ << "\t" << record.top_pvalue_ << "\t"
        << record.eigenvalue_count_ << "\t" << record.mbat_chisq_ << "\t" << record.combined_pvalue_;
    if (print_all) out << "\t" << record.mbat_pvalue_ << "\t" << record.fastbat_chisq_ << "\t" << record.fastbat_pvalue_;
    out << std::endl;
}

void mbat::write_gene_header(std::ostream& out, bool print_all) {
    out << "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo";
    if (print_all) out << "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    out << std::endl;
}

void mbat::write_gene_row(std::ostream& out, const GeneOutputRecord& record, bool print_all) {
    out << record.name_ << "\t" << record.chromosome_ << "\t" << record.start_ << "\t" << record.end_ << "\t"
        << record.count_ << "\t" << record.snp_start_ << "\t" << record.snp_end_ << "\t" << record.top_name_ << "\t"
        << record.top_pvalue_ << "\t" << record.eigenvalue_count_ << "\t" << record.mbat_chisq_ << "\t"
        << record.combined_pvalue_;
    if (print_all) out << "\t" << record.mbat_pvalue_ << "\t" << record.fastbat_chisq_ << "\t" << record.fastbat_pvalue_;
    out << std::endl;
}

double mbat::combined_pvalue(double mbat_pvalue, double fastbat_pvalue) {
    double values[2] = {mbat_pvalue, fastbat_pvalue};
    int small[2] = {0, 0};
    for (int k = 0; k < 2; k++) {
        if (values[k] == 1.0) values[k] = 1.0 - 1e-16;
        if (values[k] < 1e-16) small[k] = 1;
    }

    double statistic = 0.0;
    const int small_count = small[0] + small[1];
    if (small_count == 0) {
        for (int k = 0; k < 2; k++) statistic += std::tan((0.5 - values[k]) * M_PI);
    } else if (small_count == 1) {
        for (int k = 0; k < 2; k++) {
            if (small[k] == 0) {
                statistic = 1.0 / values[1 - k] / M_PI + std::tan((0.5 - values[k]) * M_PI);
            } else {
                statistic = 1.0 / values[k] / M_PI + std::tan((0.5 - values[1 - k]) * M_PI);
            }
        }
    } else {
        for (int k = 0; k < 2; k++) statistic += 1.0 / values[k] / M_PI;
    }
    statistic /= 2.0;

    if (statistic > 1e15) return 1.0 / statistic / M_PI;
    return 0.5 - std::atan(statistic) / M_PI;
}

void mbat::svd_decomposition(Eigen::MatrixXf& matrix, double proportion, int& eigenvalue_count,
                             Eigen::VectorXd& eigenvalues_used, Eigen::MatrixXd& vectors_used) {
    Eigen::VectorXd cumulative;
    double sum = 0.0;
    const infra::SymmetricEigenFloat solver = infra::symmetric_eigen_float(matrix);
    const Eigen::VectorXd eigenvalues = solver.eigenvalues_.cast<double>();
    const Eigen::MatrixXd eigenvectors = solver.eigenvectors_.cast<double>();
    int reverse = eigenvalues.size();
    cumulative.resize(reverse);
    const int num_eigenvalues = static_cast<int>(eigenvalues.size());
    cumulative.setZero();
    reverse--;
    if (eigenvalues(reverse) < 0) LOGGER.e(0, "all eigenvector are negative");
    cumulative(reverse) = eigenvalues(reverse);
    sum = eigenvalues(reverse);
    reverse--;

    // A single eigenvalue leaves reverse at -1 here; the loop must not
    // read below the first eigenvalue.
    while (reverse >= 0 && eigenvalues(reverse) > 1e-10) {
        sum += eigenvalues(reverse);
        cumulative(reverse) = eigenvalues(reverse) + cumulative(reverse + 1);
        reverse--;
        if (reverse < 0) break;
    }
    cumulative *= 1.0 / sum;
    bool have_value = false;
    for (reverse = reverse + 1; reverse < num_eigenvalues; reverse++) {
        if (proportion >= cumulative(reverse)) {
            reverse--;
            have_value = true;
            break;
        }
    }
    if (!have_value) reverse = eigenvalues.size() - 1;
    // A proportion at or above 1 selects the whole spectrum instead of
    // stepping below the first column.
    reverse = std::max(reverse, 0);

    vectors_used = eigenvectors.rightCols(eigenvalues.size() - reverse);
    eigenvalues_used = eigenvalues.tail(eigenvalues.size() - reverse);
    eigenvalue_count = eigenvalues.size() - reverse;
}

mbat::AssociationResult mbat::association(Eigen::MatrixXf& correlation, double proportion,
                                          const Eigen::VectorXd& zscores) {
    AssociationResult result;
    Eigen::VectorXd eigenvalues;
    Eigen::MatrixXd vectors;
    svd_decomposition(correlation, proportion, result.eigenvalue_count_, eigenvalues, vectors);
    const Eigen::MatrixXd projected = vectors.transpose() * zscores;
    const Eigen::MatrixXd inverse = eigenvalues.asDiagonal().inverse();
    result.chisq_ = (projected.transpose() * inverse * projected)(0);
    result.pvalue_ = distributions::chi_square_upper_sentinel(result.chisq_, result.eigenvalue_count_);
    return result;
}

mbat::AssociationResult mbat::singleton_association(double zscore) {
    AssociationResult result;
    result.eigenvalue_count_ = 1;
    const float projected = 1.0f * static_cast<float>(zscore);
    const float inverse = 1.0f / 0.9999997f;
    result.chisq_ = projected * inverse * projected;
    result.pvalue_ = distributions::chi_square_upper_sentinel(result.chisq_, result.eigenvalue_count_);
    return result;
}

mbat::SetResult mbat::evaluate_set(const std::vector<int>& indices, const std::vector<std::string>& snp_names,
                                   const std::vector<double>& snp_pvalues, const std::vector<double>& beta,
                                   const std::vector<double>& beta_se, const std::vector<double>& snp_chisq,
                                   double gamma, double cutoff,
                                   const std::function<sbat::Result(const std::vector<int>&)>& lambda_calculator) {
    SetResult result;
    result.count_ = indices.size();
    result.fastbat_chisq_ = 0.0;
    result.top_pvalue_ = 2.0;
    result.top_name_ = "na";
    result.multi_snp_ = false;
    for (int index : indices) {
        if (result.top_pvalue_ > snp_pvalues[index]) {
            result.top_pvalue_ = snp_pvalues[index];
            result.top_name_ = snp_names[index];
        }
        result.fastbat_chisq_ += snp_chisq[index];
    }

    if (result.count_ == 1) {
        result.fastbat_pvalue_ = distributions::chi_square_upper_sentinel(result.fastbat_chisq_, 1.0);
        const AssociationResult association = singleton_association(beta[indices[0]] / beta_se[indices[0]]);
        result.eigenvalue_count_ = association.eigenvalue_count_;
        result.mbat_chisq_ = association.chisq_;
        result.mbat_pvalue_ = association.pvalue_;
    } else {
        result.multi_snp_ = true;
        sbat::Result lambda = lambda_calculator(indices);
        Eigen::VectorXd zscores(indices.size());
        for (std::size_t k = 0; k < indices.size(); k++) {
            zscores[k] = beta[indices[k]] / beta_se[indices[k]];
        }
        const AssociationResult association_result = association(lambda.correlation_, gamma, zscores);
        result.eigenvalue_count_ = association_result.eigenvalue_count_;
        result.mbat_chisq_ = association_result.chisq_;
        result.mbat_pvalue_ = association_result.pvalue_;

        std::vector<double> chisq;
        for (int index : indices) chisq.push_back(snp_chisq[index]);
        const sbat::FastBATResult fastbat = sbat::evaluate_fast_bat(chisq, result.fastbat_chisq_, cutoff, lambda);
        result.fastbat_chisq_ = fastbat.chisq_;
        result.count_ = lambda.count_;
        result.fastbat_pvalue_ = fastbat.pvalue_;
        result.subset_ = lambda.subset_;
    }
    result.combined_pvalue_ = combined_pvalue(result.mbat_pvalue_, result.fastbat_pvalue_);
    return result;
}
