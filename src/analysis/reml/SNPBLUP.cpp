#include "analysis/reml/SNPBLUP.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

template <typename Scalar>
SNPBLUP::Matrix<Scalar> SNPBLUP::hardCalls(const Input& input,
                                           const std::vector<std::vector<bool>>& snp1,
                                           const std::vector<std::vector<bool>>& snp2,
                                           const std::vector<std::string>& firstAlleles,
                                           const std::vector<std::string>& referenceAlleles,
                                           const Matrix<Scalar>& geneticValues) {
    const int columns = geneticValues.cols();
    LOGGER << "Calculating the BLUP solutions to SNP effects ..." << std::endl;
    std::vector<double> variances(input.include.size());
    Matrix<Scalar> effects = Matrix<Scalar>::Zero(input.include.size(), columns);
    for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
        variances[j] = input.mu[input.include[j]] * (1.0 - 0.5 * input.mu[input.include[j]]);
        if (std::fabs(variances[j]) < 1.0e-50) variances[j] = 0.0;
        else variances[j] = 1.0 / variances[j];
    }

    for (int k = 0; k < static_cast<int>(input.include.size()); k++) {
        double count = 0.0;
        const int marker = input.include[k];
        for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
            const int sample = input.keep[i];
            if (!snp1[marker][sample] || snp2[marker][sample]) {
                double value = 0.0;
                if (firstAlleles[marker] == referenceAlleles[marker]) value = snp1[marker][sample] + snp2[marker][sample];
                else value = 2.0 - (snp1[marker][sample] + snp2[marker][sample]);
                value -= input.mu[marker];
                for (int j = 0; j < columns; j++) effects(k, j) += value * geneticValues(i, j);
                count += 1.0;
            }
        }
        for (int j = 0; j < columns; j++) {
            effects(k, j) = (effects(k, j) * variances[k] / count) *
                            (static_cast<double>(input.keep.size()) / static_cast<double>(input.include.size()));
        }
    }
    return effects;
}

template <typename Scalar>
SNPBLUP::Matrix<Scalar> SNPBLUP::dosage(const Input& input,
                                        std::vector<std::vector<float>>& genoDose,
                                        const Matrix<Scalar>& geneticValues) {
    const int columns = geneticValues.cols();
    for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
        for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
            genoDose[input.keep[i]][input.include[j]] -= input.mu[input.include[j]];
        }
    }

    LOGGER << "Calculating the BLUP solutions to SNP effects using imputed dosage scores ... " << std::endl;
    std::vector<double> variances(input.include.size());
    Matrix<Scalar> effects = Matrix<Scalar>::Zero(input.include.size(), columns);
    for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
        for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
            const float value = genoDose[input.keep[i]][input.include[j]];
            variances[j] += value * value;
        }
        variances[j] /= static_cast<double>(input.keep.size() - 1);
        if (std::fabs(variances[j]) < 1.0e-50) variances[j] = 0.0;
        else variances[j] = 1.0 / variances[j];
    }
    for (int k = 0; k < static_cast<int>(input.include.size()); k++) {
        for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
            for (int j = 0; j < columns; j++) {
                effects(k, j) += genoDose[input.keep[i]][input.include[k]] * geneticValues(i, j);
            }
        }
        for (int j = 0; j < columns; j++) {
            effects(k, j) = effects(k, j) * variances[k] / static_cast<double>(input.include.size());
        }
    }
    return effects;
}

SNPBLUP::GeneticValues SNPBLUP::readGeneticValues(std::ifstream& input) {
    GeneticValues values;
    std::string str_buf, id_buf;
    std::vector<std::string> fields;
    while (input) {
        input >> str_buf;
        if (input.eof()) break;
        id_buf = str_buf + ":";
        input >> str_buf;
        id_buf += str_buf;
        std::getline(input, str_buf);
        values.columnCount = split_legacy_string(str_buf, fields, " \t\n");
        if (values.columnCount < 1) continue;
        values.ids.push_back(id_buf);
        values.rows.push_back(fields);
    }
    return values;
}

template <typename Scalar>
void SNPBLUP::alignGeneticValues(
    Matrix<Scalar>& destination, const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& rows,
    const std::map<std::string, int>& sampleRows, int columnCount) {
    for (int i = 0; i < static_cast<int>(ids.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            sampleRows.find(ids[i]);
        if (iter == sampleRows.end()) continue;
        for (int j = 0, k = 0; j < columnCount; j += 2, k++) {
            destination(iter->second, k) =
                static_cast<Scalar>(std::atof(rows[i][j].c_str()));
        }
    }
}

template <typename Scalar>
void SNPBLUP::write(const Matrix<Scalar>& effects, const std::vector<int>& include,
                    const std::vector<std::string>& snpNames,
                    const std::vector<std::string>& referenceAlleles,
                    const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".snp.blp";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file " + filename + " to write.");
    const int columns = effects.cols();
    LOGGER << "Writing BLUP solutions of SNP effects for " << include.size() << " SNPs to [" + filename + "]." << std::endl;
    for (int i = 0; i < static_cast<int>(include.size()); i++) {
        output << snpNames[include[i]] << "\t" << referenceAlleles[include[i]] << "\t";
        for (int j = 0; j < columns; j++) output << effects(i, j) << "\t";
        output << std::endl;
    }
    output.close();
    LOGGER << "BLUP solutions of SNP effects for " << include.size() << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template SNPBLUP::Matrix<float> SNPBLUP::hardCalls<float>(const Input&,
                                                          const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                          const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<float>&);
template SNPBLUP::Matrix<double> SNPBLUP::hardCalls<double>(const Input&,
                                                            const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                            const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<double>&);
template SNPBLUP::Matrix<float> SNPBLUP::dosage<float>(const Input&, std::vector<std::vector<float>>&,
                                                       const Matrix<float>&);
template SNPBLUP::Matrix<double> SNPBLUP::dosage<double>(const Input&, std::vector<std::vector<float>>&,
                                                         const Matrix<double>&);
template void SNPBLUP::alignGeneticValues<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
template void SNPBLUP::alignGeneticValues<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
template void SNPBLUP::write<float>(const Matrix<float>&, const std::vector<int>&,
                                    const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
template void SNPBLUP::write<double>(const Matrix<double>&, const std::vector<int>&,
                                     const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
