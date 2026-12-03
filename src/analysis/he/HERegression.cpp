#include "infra/numeric_backend.h"

#include "analysis/he/HERegression.h"

#include "analysis/stat/Distributions.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

HERegression::GrmInputs HERegression::openGrmInputs(
    const std::vector<std::string>& prefixes, std::vector<std::string>& ids,
    const std::function<int(const std::string&, std::vector<std::string>&)>& readIds) {
    GrmInputs inputs{0, std::vector<std::ifstream*>(prefixes.size())};
    for (std::size_t i = 0; i < prefixes.size(); i++) {
        const int individuals = readIds(prefixes[i], ids);
        if (i == 0) {
            inputs.individuals = individuals;
        } else if (individuals != inputs.individuals) {
            LOGGER.e(0, "file [" + prefixes[i] + "] contains a different number of individuals from other GRM files.");
        }
        const std::string filename = prefixes[i] + ".grm.bin";
        inputs.streams[i] = new std::ifstream(filename.c_str(), std::ios::in | std::ios::binary);
        if ((*inputs.streams[i]).bad()) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    }
    return inputs;
}

template <typename Scalar>
void HERegression::run(const Input<Scalar>& input) {
    const int componentCount = input.readers.size();
    const int termCount = componentCount + 1;
    const int num_indi = input.phenotype.size();
    Vector<Scalar> phenotypes = input.phenotype;
    LOGGER << "\nPerforming Haseman-Elston regression ...\n"
           << std::endl;
    LOGGER << "Standardising the phenotype ..." << std::endl;
    phenotypes.array() -= phenotypes.mean();
    phenotypes.array() /= std::sqrt(phenotypes.squaredNorm() / (num_indi - 1.0));

    const long observations = 0.5 * static_cast<long>(num_indi) * (static_cast<long>(num_indi) - 1);
    double totalCp = 0.0;
    double totalSd = 0.0;
    Matrix<Scalar> lhs = Matrix<Scalar>::Zero(termCount, termCount);
    Vector<Scalar> rhsCp = Vector<Scalar>::Zero(termCount);
    Vector<Scalar> rhsSd = Vector<Scalar>::Zero(termCount);
    std::vector<Matrix<Scalar>> lhsIndividuals(num_indi);
    std::vector<Vector<Scalar>> rhsCpIndividuals(num_indi);
    std::vector<Vector<Scalar>> rhsSdIndividuals(num_indi);
    lhs(0, 0) = observations;
    for (int i = 0; i < num_indi; i++) {
        lhsIndividuals[i].setZero(termCount, termCount);
        lhsIndividuals[i](0, 0) = num_indi - 1;
        rhsCpIndividuals[i].setZero(termCount);
        rhsSdIndividuals[i].setZero(termCount);
        for (int j = 0; j < i; j++) {
            const double cross = phenotypes[i] * phenotypes[j];
            const double difference = (phenotypes[i] - phenotypes[j]) * (phenotypes[i] - phenotypes[j]);
            rhsCp[0] += cross;
            rhsSd[0] += difference;
            rhsCpIndividuals[i][0] += cross;
            rhsSdIndividuals[i][0] += difference;
            rhsCpIndividuals[j][0] += cross;
            rhsSdIndividuals[j][0] += difference;
            totalCp += cross * cross;
            totalSd += difference * difference;
        }
    }

    LOGGER << "Constructing ordinary least squares equations ..." << std::endl;
    Vector<Scalar> relationships(componentCount);
    for (int i = 0, ii = 0; i < input.grmIndividuals; i++) {
        if (i != input.grmKeep[ii]) {
            for (int j = 0; j <= i; j++) {
                for (int k = 0; k < componentCount; k++) input.readers[k]();
            }
        } else {
            for (int j = 0, jj = 0; j <= i; j++) {
                if (j != input.grmKeep[jj] || j == i) {
                    for (int k = 0; k < componentCount; k++) input.readers[k]();
                } else {
                    for (int k = 0; k < componentCount; k++) {
                        relationships[k] = input.readers[k]();
                        const int row = k + 1;
                        lhs(0, row) = lhs(row, 0) += relationships[k];
                        lhsIndividuals[ii](0, row) = lhsIndividuals[ii](row, 0) += relationships[k];
                        lhsIndividuals[jj](0, row) = lhsIndividuals[jj](row, 0) += relationships[k];
                        for (int componentIndex = 0; componentIndex <= k; componentIndex++) {
                            const int column = componentIndex + 1;
                            const float product = relationships[k] * relationships[componentIndex];
                            lhs(column, row) = lhs(row, column) += product;
                            lhsIndividuals[ii](column, row) = lhsIndividuals[ii](row, column) += product;
                            lhsIndividuals[jj](column, row) = lhsIndividuals[jj](row, column) += product;
                        }
                        const float cross = relationships[k] * phenotypes[ii] * phenotypes[jj];
                        const float difference = relationships[k] * (phenotypes[ii] - phenotypes[jj]) * (phenotypes[ii] - phenotypes[jj]);
                        rhsCp[row] += cross;
                        rhsSd[row] += difference;
                        rhsCpIndividuals[ii][row] += cross;
                        rhsCpIndividuals[jj][row] += cross;
                        rhsSdIndividuals[ii][row] += difference;
                        rhsSdIndividuals[jj][row] += difference;
                    }
                    jj++;
                }
            }
            ii++;
        }
    }
    input.closeInputs();

    const Matrix<Scalar> inverse = lhs.inverse();
    const Vector<Scalar> betaCp = inverse * rhsCp;
    const Vector<Scalar> betaSd = inverse * rhsSd;
    const double sseCp = totalCp - betaCp.dot(rhsCp);
    const double sseSd = totalSd - betaSd.dot(rhsSd);
    const long df = observations - termCount;
    const double varianceCp = sseCp / df;
    const double varianceSd = sseSd / df;
    const Vector<Scalar> seCp = (inverse.diagonal() * varianceCp).array().sqrt();
    const Vector<Scalar> seSd = (inverse.diagonal() * varianceSd).array().sqrt();
    LOGGER << "\nLeft-hand side of OLS equations (X'X)\n"
           << lhs << std::endl
           << std::endl;

    Vector<Scalar> pCp(termCount), pSd(termCount);
    for (int i = 0; i < termCount; i++) {
        float tCp = 0.0f;
        float tSd = 0.0f;
        if (seCp[i] > 0.0) tCp = std::fabs(betaCp[i] / seCp[i]);
        if (seSd[i] > 0.0) tSd = std::fabs(betaSd[i] / seSd[i]);
        pCp[i] = Distributions::studentT(df, tCp, true);
        pSd[i] = Distributions::studentT(df, tSd, true);
    }

    Vector<Scalar> components = Vector<Scalar>::Ones(termCount);
    components[0] = 0.0;
    const double betaSumCp = components.dot(betaCp);
    const double betaSumSd = components.dot(betaSd);
    const double seSumCp = std::sqrt((components.transpose() * inverse * components * varianceCp)(0, 0));
    const double seSumSd = std::sqrt((components.transpose() * inverse * components * varianceSd)(0, 0));
    const double pSumCp = Distributions::studentT(df, std::fabs(betaSumCp / seSumCp), true);
    const double pSumSd = Distributions::studentT(df, std::fabs(betaSumSd / seSumSd), true);

    Matrix<Scalar> betaCpIndividuals(num_indi, termCount);
    Matrix<Scalar> betaSdIndividuals(num_indi, termCount);
    for (int i = 0; i < num_indi; i++) {
        const Matrix<Scalar> individualInverse = (lhs - lhsIndividuals[i]).inverse();
        betaCpIndividuals.row(i) = individualInverse * (rhsCp - rhsCpIndividuals[i]);
        betaSdIndividuals.row(i) = individualInverse * (rhsSd - rhsSdIndividuals[i]);
    }
    const Vector<Scalar> ones = Vector<Scalar>::Ones(num_indi);
    const Vector<Scalar> meanCp = betaCpIndividuals.colwise().mean();
    const Vector<Scalar> meanSd = betaSdIndividuals.colwise().mean();
    Vector<Scalar> jackknifeCp = (betaCpIndividuals - ones * meanCp.transpose()).colwise().squaredNorm();
    Vector<Scalar> jackknifeSd = (betaSdIndividuals - ones * meanSd.transpose()).colwise().squaredNorm();
    jackknifeCp *= (num_indi - 1.0) / static_cast<double>(num_indi);
    jackknifeSd *= (num_indi - 1.0) / static_cast<double>(num_indi);
    jackknifeCp = jackknifeCp.array().sqrt();
    jackknifeSd = jackknifeSd.array().sqrt();

    Vector<Scalar> betaSumIndividualsCp = betaCpIndividuals.transpose().colwise().sum();
    Vector<Scalar> betaSumIndividualsSd = betaSdIndividuals.transpose().colwise().sum();
    betaSumIndividualsCp -= betaCpIndividuals.col(0);
    betaSumIndividualsSd -= betaSdIndividuals.col(0);
    const double jackknifeMeanCp = betaSumIndividualsCp.mean();
    const double jackknifeMeanSd = betaSumIndividualsSd.mean();
    double jackknifeSumCp = (betaSumIndividualsCp.array() - jackknifeMeanCp).matrix().squaredNorm();
    double jackknifeSumSd = (betaSumIndividualsSd.array() - jackknifeMeanSd).matrix().squaredNorm();
    jackknifeSumCp = std::sqrt((num_indi - 1.0) / static_cast<double>(num_indi) * jackknifeSumCp);
    jackknifeSumSd = std::sqrt((num_indi - 1.0) / static_cast<double>(num_indi) * jackknifeSumSd);

    Vector<Scalar> jackknifePCp(termCount), jackknifePSd(termCount);
    for (int i = 0; i < termCount; i++) {
        float tCp = 0.0f;
        float tSd = 0.0f;
        if (jackknifeCp[i] > 0.0) tCp = std::fabs(meanCp[i] / jackknifeCp[i]);
        if (jackknifeSd[i] > 0.0) tSd = std::fabs(meanSd[i] / jackknifeSd[i]);
        jackknifePCp[i] = Distributions::studentT(df, tCp, true);
        jackknifePSd[i] = Distributions::studentT(df, tSd, true);
    }
    const double jackknifePSumCp = Distributions::studentT(df, std::fabs(jackknifeMeanCp / jackknifeSumCp), true);
    const double jackknifePSumSd = Distributions::studentT(df, std::fabs(jackknifeMeanSd / jackknifeSumSd), true);

    std::stringstream output;
    output << "HE-CP\n";
    output << std::left << std::setw(16) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int i = 0; i < termCount; i++) {
        if (i == 0) output << std::setw(16) << "Intercept";
        else if (componentCount == 1) output << std::setw(16) << "V(G)/Vp";
        else {
            std::stringstream name;
            name << "V(G" << i << ")/Vp";
            output << std::setw(16) << name.str();
        }
        output << std::setw(16) << betaCp[i] << std::setw(16) << seCp[i]
               << std::setw(16) << jackknifeCp[i] << std::setw(16) << pCp[i]
               << std::setw(16) << jackknifePCp[i] << std::endl;
    }
    if (componentCount > 1) {
        output << std::setw(16) << "Sum of V(G)/Vp" << std::setw(16) << betaSumCp
               << std::setw(16) << seSumCp << std::setw(16) << jackknifeSumCp
               << std::setw(16) << pSumCp << std::setw(16) << jackknifePSumCp << std::endl;
    }
    output << std::endl;
    output << "HE-SD\n";
    output << std::setw(16) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int i = 0; i < termCount; i++) {
        if (i == 0) output << std::setw(16) << "Intercept";
        else if (componentCount == 1) output << std::setw(16) << "V(G)/Vp";
        else {
            std::stringstream name;
            name << "V(G" << i << ")/Vp";
            output << std::setw(16) << name.str();
        }
        output << std::setw(16) << -0.5 * betaSd[i] << std::setw(16) << 0.5 * seSd[i]
               << std::setw(16) << 0.5 * jackknifeSd[i] << std::setw(16) << pSd[i]
               << std::setw(16) << jackknifePSd[i] << std::endl;
    }
    if (componentCount > 1) {
        output << std::setw(16) << "Sum of V(G)/Vp" << std::setw(16) << -0.5 * betaSumSd
               << std::setw(16) << 0.5 * seSumSd << std::setw(16) << 0.5 * jackknifeSumSd
               << std::setw(16) << pSumSd << std::setw(16) << jackknifePSumSd << std::endl;
    }
    LOGGER << output.str() << std::endl;
    const std::string filename = input.outputPrefix + ".HEreg";
    std::ofstream file(filename.c_str());
    if (!file) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    file << output.str() << std::endl;
    LOGGER << "Results from Haseman-Elston regression have been saved in [" + filename + "]." << std::endl;
}

template void HERegression::run<float>(const Input<float>&);
template void HERegression::run<double>(const Input<double>&);
