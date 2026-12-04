#include "analysis/he/HE.h"

#include "analysis/stat/StatLib.h"

#include "analysis/grm/SparseGRM.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdint>
#include <limits>
#include <ostream>
#include <string>
#include <vector>

double he::regress(std::vector<double>& phenotype_products, std::vector<double>& relatedness_values, bool& is_sig) {
    double p_val;
    return regress(phenotype_products, relatedness_values, is_sig, p_val);
}

double he::regress(std::vector<double>& phenotype_products, std::vector<double>& relatedness_values, bool& is_sig, double& pvalue) {
    Eigen::Map<Eigen::VectorXd> z_vec(phenotype_products.data(), phenotype_products.size());
    Eigen::Map<Eigen::VectorXd> a_vec(relatedness_values.data(), relatedness_values.size());

    double z_mean = z_vec.mean();
    double a_mean = a_vec.mean();
    z_vec -= (Eigen::VectorXd::Ones(z_vec.size())) * z_mean;
    a_vec -= (Eigen::VectorXd::Ones(a_vec.size())) * a_mean;

    double a2v = (a_vec.transpose() * a_vec)(0, 0);
    if (a2v < 1e-6) {
        LOGGER.e(0, "can't solve the regression");
    }
    double az = (a_vec.transpose() * z_vec)(0, 0);
    double hsq = (1.0 / a2v) * az;

    Eigen::VectorXd rz_vec = z_vec - a_vec * hsq;

    double delta = rz_vec.array().square().sum() / (rz_vec.size() - 2);
    double se = std::sqrt(delta / a2v);

    double z_score = hsq / se;

    double p_value = stat_lib::pchisqd1(z_score * z_score);

    pvalue = p_value + 0.0;

    LOGGER.i(2, "Vg = " + std::to_string(hsq) + ", se = " + std::to_string(se) + ", P = " + std::to_string(p_value));

    if (p_value > 0.05) {
        is_sig = false;
    } else {
        is_sig = true;
    }

    return hsq;
}

double he::regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& is_sig) {
    double p_val;
    return regress(fam, pheno, is_sig, p_val);
}

double he::regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& is_sig, double& pvalue) {
    int num_covar = 1;
    int num_component = 1;
    int col_x = num_covar + num_component;
    Eigen::MatrixXd xt_x = Eigen::MatrixXd::Zero(col_x, col_x);
    Eigen::VectorXd xt_y = Eigen::VectorXd::Zero(col_x);
    double ssy = 0;

    if (fam.nonZeros() == 0) {
        LOGGER.w(0, "the XtX matrix is not invertible.");
        is_sig = false;
        return std::numeric_limits<double>::quiet_NaN();
    }

    uint64_t size = fam.cols() * fam.rows();
    xt_x(0, 0) = size;

    int num_indi = fam.cols();
    Eigen::VectorXd ssys = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd xt_y0s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd xt_y1s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd xt_x01s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd xt_x11s = Eigen::VectorXd::Zero(num_indi);
    #pragma omp parallel for
    for (int i = 1; i < num_indi; i++) {
        double phenotype_value = pheno[i];
        auto fam_block = fam.block(0, i, i, 1);
        auto pheno_block = pheno.head(i) * phenotype_value;
        ssys[i] = pheno_block.dot(pheno_block);
        xt_y0s[i] = pheno_block.sum();
        xt_y1s[i] = (pheno_block.transpose() * fam_block)[0];
        xt_x01s[i] = fam_block.sum();
        xt_x11s[i] = (fam_block.cwiseProduct(fam_block)).sum();
    }
    ssy = ssys.sum();
    xt_y[0] = xt_y0s.sum();
    xt_y[1] = xt_y1s.sum();
    xt_x(0, 1) = xt_x01s.sum();
    xt_x(1, 1) = xt_x11s.sum();

    xt_x(1, 0) = xt_x(0, 1);
    LOGGER << "XtX:" << std::endl;
    LOGGER << xt_x << std::endl;

    Eigen::FullPivLU<Eigen::MatrixXd> lu(xt_x);
    if (lu.rank() < xt_x.rows()) {
        LOGGER.w(0, "the XtX matrix is not invertible.");
        is_sig = false;
        return std::numeric_limits<double>::quiet_NaN();
    }

    Eigen::MatrixXd xt_xi = lu.inverse();

    Eigen::VectorXd betas = xt_xi * xt_y;
    LOGGER << "beta:" << std::endl;
    LOGGER << betas.transpose() << std::endl;

    double sse = (ssy - betas.dot(xt_y)) / (size - col_x);
    LOGGER << "SSE: " << sse << std::endl;

    Eigen::VectorXd sds = sse * xt_xi.diagonal();
    LOGGER << "SD: " << sds.transpose() << std::endl;

    double hsq = betas[betas.size() - 1];
    double sd = sds[sds.size() - 1];
    double z_sq = hsq * hsq / sd;
    double p_value = stat_lib::pchisqd1(z_sq);

    pvalue = p_value + 0.0;

    double variance_phenotypic = pheno.array().square().sum() / (pheno.size() - 1);
    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg\t" << hsq << "\t" << std::sqrt(sd) << std::endl;
    LOGGER << "Ve\t" << variance_phenotypic - hsq << std::endl;
    LOGGER << "Vp\t" << variance_phenotypic << std::endl;

    LOGGER << "\nHeritability = " << hsq / variance_phenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        is_sig = false;
    } else {
        is_sig = true;
    }
    return hsq;
}
