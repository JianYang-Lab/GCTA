#include "analysis/HE.h"

#include "analysis/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <string>

double HE::regress(std::vector<double> &Zij, std::vector<double> &Aij, bool &isSig){
    double p_val;
    return regress(Zij, Aij, isSig, p_val);
}

double HE::regress(std::vector<double> &Zij, std::vector<double> &Aij, bool &isSig, double &pvalue){
    Eigen::Map<Eigen::VectorXd> ZVec(Zij.data(), Zij.size());
    Eigen::Map<Eigen::VectorXd> AVec(Aij.data(), Aij.size());

    double Zmean = ZVec.mean();
    double Amean = AVec.mean();
    ZVec -= (Eigen::VectorXd::Ones(ZVec.size())) * Zmean;
    AVec -= (Eigen::VectorXd::Ones(AVec.size())) * Amean;

    double A2v = (AVec.transpose() * AVec)(0, 0);
    if(A2v < 1e-6){
        LOGGER.e(0, "can't solve the regression");
    }
    double AZ = (AVec.transpose() * ZVec)(0, 0);
    double hsq = (1.0 / A2v) * AZ;

    Eigen::VectorXd RZVec = ZVec - AVec * hsq;

    double delta = RZVec.array().square().sum() / (RZVec.size() - 2);
    double se = std::sqrt(delta / A2v);

    double z = hsq / se;

    double p = StatLib::pchisqd1(z * z);

    pvalue = p + 0.0;

    LOGGER.i(2, "Vg = " + std::to_string(hsq) + ", se = " + std::to_string(se) +  ", P = " + std::to_string(p));

    if(p > 0.05){
        isSig = false;
    }else{
        isSig = true;
    }

    return hsq;
}
