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

double HE::regress(std::vector<double>& phenotypeProducts, std::vector<double>& relatednessValues, bool& isSig) {
    double p_val;
    return regress(phenotypeProducts, relatednessValues, isSig, p_val);
}

double HE::regress(std::vector<double>& phenotypeProducts, std::vector<double>& relatednessValues, bool& isSig, double& pvalue) {
    Eigen::Map<Eigen::VectorXd> ZVec(phenotypeProducts.data(), phenotypeProducts.size());
    Eigen::Map<Eigen::VectorXd> AVec(relatednessValues.data(), relatednessValues.size());

    double Zmean = ZVec.mean();
    double Amean = AVec.mean();
    ZVec -= (Eigen::VectorXd::Ones(ZVec.size())) * Zmean;
    AVec -= (Eigen::VectorXd::Ones(AVec.size())) * Amean;

    double A2v = (AVec.transpose() * AVec)(0, 0);
    if (A2v < 1e-6) {
        LOGGER.e(0, "can't solve the regression");
    }
    double AZ = (AVec.transpose() * ZVec)(0, 0);
    double hsq = (1.0 / A2v) * AZ;

    Eigen::VectorXd RZVec = ZVec - AVec * hsq;

    double delta = RZVec.array().square().sum() / (RZVec.size() - 2);
    double se = std::sqrt(delta / A2v);

    double z_score = hsq / se;

    double p_value = StatLib::pchisqd1(z_score * z_score);

    pvalue = p_value + 0.0;

    LOGGER.i(2, "Vg = " + std::to_string(hsq) + ", se = " + std::to_string(se) + ", P = " + std::to_string(p_value));

    if (p_value > 0.05) {
        isSig = false;
    } else {
        isSig = true;
    }

    return hsq;
}

double HE::regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig) {
    double p_val;
    return regress(fam, pheno, isSig, p_val);
}

double HE::regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig, double& pvalue) {
    int num_covar = 1;
    int num_component = 1;
    int col_x = num_covar + num_component;
    Eigen::MatrixXd XtX = Eigen::MatrixXd::Zero(col_x, col_x);
    Eigen::VectorXd XtY = Eigen::VectorXd::Zero(col_x);
    double SSy = 0;

    if (fam.nonZeros() == 0) {
        LOGGER.w(0, "the XtX matrix is not invertible.");
        isSig = false;
        return std::numeric_limits<double>::quiet_NaN();
    }

    uint64_t size = fam.cols() * fam.rows();
    XtX(0, 0) = size;

    int num_indi = fam.cols();
    Eigen::VectorXd SSys = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd XtY0s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd XtY1s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd XtX01s = Eigen::VectorXd::Zero(num_indi);
    Eigen::VectorXd XtX11s = Eigen::VectorXd::Zero(num_indi);
    #pragma omp parallel for
    for (int i = 1; i < num_indi; i++) {
        double phenotype_value = pheno[i];
        auto fam_block = fam.block(0, i, i, 1);
        auto pheno_block = pheno.head(i) * phenotype_value;
        SSys[i] = pheno_block.dot(pheno_block);
        XtY0s[i] = pheno_block.sum();
        XtY1s[i] = (pheno_block.transpose() * fam_block)[0];
        XtX01s[i] = fam_block.sum();
        XtX11s[i] = (fam_block.cwiseProduct(fam_block)).sum();
    }
    SSy = SSys.sum();
    XtY[0] = XtY0s.sum();
    XtY[1] = XtY1s.sum();
    XtX(0, 1) = XtX01s.sum();
    XtX(1, 1) = XtX11s.sum();

    XtX(1, 0) = XtX(0, 1);
    LOGGER << "XtX:" << std::endl;
    LOGGER << XtX << std::endl;

    Eigen::FullPivLU<Eigen::MatrixXd> lu(XtX);
    if (lu.rank() < XtX.rows()) {
        LOGGER.w(0, "the XtX matrix is not invertible.");
        isSig = false;
        return std::numeric_limits<double>::quiet_NaN();
    }

    Eigen::MatrixXd XtXi = lu.inverse();

    Eigen::VectorXd betas = XtXi * XtY;
    LOGGER << "beta:" << std::endl;
    LOGGER << betas.transpose() << std::endl;

    double sse = (SSy - betas.dot(XtY)) / (size - col_x);
    LOGGER << "SSE: " << sse << std::endl;

    Eigen::VectorXd SDs = sse * XtXi.diagonal();
    LOGGER << "SD: " << SDs.transpose() << std::endl;

    double hsq = betas[betas.size() - 1];
    double SD = SDs[SDs.size() - 1];
    double Zsq = hsq * hsq / SD;
    double p_value = StatLib::pchisqd1(Zsq);

    pvalue = p_value + 0.0;

    double variancePhenotypic = pheno.array().square().sum() / (pheno.size() - 1);
    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg\t" << hsq << "\t" << std::sqrt(SD) << std::endl;
    LOGGER << "Ve\t" << variancePhenotypic - hsq << std::endl;
    LOGGER << "Vp\t" << variancePhenotypic << std::endl;

    LOGGER << "\nHeritability = " << hsq / variancePhenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        isSig = false;
    } else {
        isSig = true;
    }
    return hsq;
}
