#include "analysis/reml/SNPBLUP.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

template <typename Scalar>
snp_blup::Matrix<Scalar> snp_blup::hard_calls(const Input& input,
                                              const std::vector<std::vector<bool>>& snp1,
                                              const std::vector<std::vector<bool>>& snp2,
                                              const std::vector<std::string>& first_alleles,
                                              const std::vector<std::string>& reference_alleles,
                                              const Matrix<Scalar>& genetic_values) {
    const int columns = genetic_values.cols();
    LOGGER << "Calculating the BLUP solutions to SNP effects ..." << std::endl;
    std::vector<double> variances(input.include_.size());
    Matrix<Scalar> effects = Matrix<Scalar>::Zero(input.include_.size(), columns);
    for (std::size_t j = 0; j < input.include_.size(); j++) {
        variances[j] = input.mu_[input.include_[j]] * (1.0 - 0.5 * input.mu_[input.include_[j]]);
        if (std::fabs(variances[j]) < 1.0e-50) variances[j] = 0.0;
        else variances[j] = 1.0 / variances[j];
    }

    for (std::size_t k = 0; k < input.include_.size(); k++) {
        double count = 0.0;
        const int marker = input.include_[k];
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            const int sample = input.keep_[i];
            if (!snp1[marker][sample] || snp2[marker][sample]) {
                double value = 0.0;
                if (first_alleles[marker] == reference_alleles[marker]) value = snp1[marker][sample] + snp2[marker][sample];
                else value = 2.0 - (snp1[marker][sample] + snp2[marker][sample]);
                value -= input.mu_[marker];
                for (int j = 0; j < columns; j++) effects(k, j) += value * genetic_values(i, j);
                count += 1.0;
            }
        }
        for (int j = 0; j < columns; j++) {
            effects(k, j) = (effects(k, j) * variances[k] / count) *
                            (static_cast<double>(input.keep_.size()) / static_cast<double>(input.include_.size()));
        }
    }
    return effects;
}

template <typename Scalar>
snp_blup::Matrix<Scalar> snp_blup::dosage(const Input& input,
                                          std::vector<std::vector<float>>& geno_dose,
                                          const Matrix<Scalar>& genetic_values) {
    const int columns = genetic_values.cols();
    for (std::size_t i = 0; i < input.keep_.size(); i++) {
        for (std::size_t j = 0; j < input.include_.size(); j++) {
            geno_dose[input.keep_[i]][input.include_[j]] -= input.mu_[input.include_[j]];
        }
    }

    LOGGER << "Calculating the BLUP solutions to SNP effects using imputed dosage scores ... " << std::endl;
    std::vector<double> variances(input.include_.size());
    Matrix<Scalar> effects = Matrix<Scalar>::Zero(input.include_.size(), columns);
    for (std::size_t j = 0; j < input.include_.size(); j++) {
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            const float value = geno_dose[input.keep_[i]][input.include_[j]];
            variances[j] += value * value;
        }
        variances[j] /= static_cast<double>(input.keep_.size() - 1);
        if (std::fabs(variances[j]) < 1.0e-50) variances[j] = 0.0;
        else variances[j] = 1.0 / variances[j];
    }
    for (std::size_t k = 0; k < input.include_.size(); k++) {
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            for (int j = 0; j < columns; j++) {
                effects(k, j) += geno_dose[input.keep_[i]][input.include_[k]] * genetic_values(i, j);
            }
        }
        for (int j = 0; j < columns; j++) {
            effects(k, j) = effects(k, j) * variances[k] / static_cast<double>(input.include_.size());
        }
    }
    return effects;
}

snp_blup::GeneticValues snp_blup::read_genetic_values(std::ifstream& input) {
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
        values.column_count_ = split_fields(str_buf, fields, " \t\n");
        if (values.column_count_ < 1) continue;
        values.ids_.push_back(id_buf);
        values.rows_.push_back(fields);
    }
    return values;
}

template <typename Scalar>
void snp_blup::align_genetic_values(
    Matrix<Scalar>& destination, const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& rows,
    const std::map<std::string, int>& sample_rows, int column_count) {
    for (std::size_t i = 0; i < ids.size(); i++) {
        const std::map<std::string, int>::const_iterator iter =
            sample_rows.find(ids[i]);
        if (iter == sample_rows.end()) continue;
        for (int j = 0, k = 0; j < column_count; j += 2, k++) {
            destination(iter->second, k) =
                static_cast<Scalar>(std::atof(rows[i][j].c_str()));
        }
    }
}

template <typename Scalar>
void snp_blup::write(const Matrix<Scalar>& effects, const std::vector<int>& include,
                     const std::vector<std::string>& snp_names,
                     const std::vector<std::string>& reference_alleles,
                     const std::string& output_prefix) {
    const std::string filename = output_prefix + ".snp.blp";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file " + filename + " to write.");
    const int columns = effects.cols();
    LOGGER << "Writing BLUP solutions of SNP effects for " << include.size() << " SNPs to [" + filename + "]." << std::endl;
    for (std::size_t i = 0; i < include.size(); i++) {
        output << snp_names[include[i]] << "\t" << reference_alleles[include[i]] << "\t";
        for (int j = 0; j < columns; j++) output << effects(i, j) << "\t";
        output << std::endl;
    }
    output.close();
    LOGGER << "BLUP solutions of SNP effects for " << include.size() << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template snp_blup::Matrix<float> snp_blup::hard_calls<float>(const Input&,
                                                             const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                             const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<float>&);
template snp_blup::Matrix<double> snp_blup::hard_calls<double>(const Input&,
                                                               const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                               const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<double>&);
template snp_blup::Matrix<float> snp_blup::dosage<float>(const Input&, std::vector<std::vector<float>>&,
                                                         const Matrix<float>&);
template snp_blup::Matrix<double> snp_blup::dosage<double>(const Input&, std::vector<std::vector<float>>&,
                                                           const Matrix<double>&);
template void snp_blup::align_genetic_values<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
template void snp_blup::align_genetic_values<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
template void snp_blup::write<float>(const Matrix<float>&, const std::vector<int>&,
                                     const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
template void snp_blup::write<double>(const Matrix<double>&, const std::vector<int>&,
                                      const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
