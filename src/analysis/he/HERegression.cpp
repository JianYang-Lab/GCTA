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
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

he_regression::GrmInputs he_regression::open_grm_inputs(
    const std::vector<std::string>& prefixes, std::vector<std::string>& ids,
    const std::function<int(const std::string&, std::vector<std::string>&)>& read_ids) {
    GrmInputs inputs{0, std::vector<std::unique_ptr<std::ifstream>>(prefixes.size())};
    for (std::size_t i = 0; i < prefixes.size(); i++) {
        const int individuals = read_ids(prefixes[i], ids);
        if (i == 0) {
            inputs.individuals_ = individuals;
        } else if (individuals != inputs.individuals_) {
            LOGGER.e(0, "file [" + prefixes[i] + "] contains a different number of individuals from other GRM files.");
        }
        const std::string filename = prefixes[i] + ".grm.bin";
        inputs.streams_[i] = std::make_unique<std::ifstream>(filename.c_str(), std::ios::in | std::ios::binary);
        if (inputs.streams_[i]->bad()) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    }
    return inputs;
}

template <typename Scalar>
void he_regression::run(const Input<Scalar>& input) {
    const int component_count = input.readers_.size();
    const int term_count = component_count + 1;
    const int num_indi = input.phenotype_.size();
    Vector<Scalar> phenotypes = input.phenotype_;
    LOGGER << "\nPerforming Haseman-Elston regression ...\n"
           << std::endl;
    LOGGER << "Standardising the phenotype ..." << std::endl;
    phenotypes.array() -= phenotypes.mean();
    phenotypes.array() /= std::sqrt(phenotypes.squaredNorm() / (num_indi - 1.0));

    const long observations = 0.5 * static_cast<long>(num_indi) * (static_cast<long>(num_indi) - 1);
    double total_cp = 0.0;
    double total_sd = 0.0;
    Matrix<Scalar> lhs = Matrix<Scalar>::Zero(term_count, term_count);
    Vector<Scalar> rhs_cp = Vector<Scalar>::Zero(term_count);
    Vector<Scalar> rhs_sd = Vector<Scalar>::Zero(term_count);
    std::vector<Matrix<Scalar>> lhs_individuals(num_indi);
    std::vector<Vector<Scalar>> rhs_cp_individuals(num_indi);
    std::vector<Vector<Scalar>> rhs_sd_individuals(num_indi);
    lhs(0, 0) = observations;
    for (int i = 0; i < num_indi; i++) {
        lhs_individuals[i].setZero(term_count, term_count);
        lhs_individuals[i](0, 0) = num_indi - 1;
        rhs_cp_individuals[i].setZero(term_count);
        rhs_sd_individuals[i].setZero(term_count);
        for (int j = 0; j < i; j++) {
            const double cross = phenotypes[i] * phenotypes[j];
            const double difference = (phenotypes[i] - phenotypes[j]) * (phenotypes[i] - phenotypes[j]);
            rhs_cp[0] += cross;
            rhs_sd[0] += difference;
            rhs_cp_individuals[i][0] += cross;
            rhs_sd_individuals[i][0] += difference;
            rhs_cp_individuals[j][0] += cross;
            rhs_sd_individuals[j][0] += difference;
            total_cp += cross * cross;
            total_sd += difference * difference;
        }
    }

    LOGGER << "Constructing ordinary least squares equations ..." << std::endl;
    const bool row_buffered = !input.row_readers_.empty();
    const int keep_count = static_cast<int>(input.grm_keep_.size());
    if (row_buffered && component_count == 1) {
        // Single-GRM fast path: accumulate per-individual jackknife terms in
        // contiguous L1-resident arrays instead of chasing num_indi separate
        // Eigen heap allocations on every pair, preserving the exact order of
        // floating-point operations.
        std::vector<float> row_scratch(static_cast<std::size_t>(input.grm_individuals_));
        std::vector<Scalar> ind_r(static_cast<std::size_t>(num_indi), Scalar(0));
        std::vector<Scalar> ind_r2(static_cast<std::size_t>(num_indi), Scalar(0));
        std::vector<Scalar> ind_cp(static_cast<std::size_t>(num_indi), Scalar(0));
        std::vector<Scalar> ind_sd(static_cast<std::size_t>(num_indi), Scalar(0));
        Scalar total_r = 0;
        Scalar total_r2 = 0;
        Scalar total_rhs_cp = 0;
        Scalar total_rhs_sd = 0;
        const Scalar* pheno_data = phenotypes.data();
        const int* keep_data = input.grm_keep_.data();
        const auto& row_reader = input.row_readers_[0];
        for (int i = 0, ii = 0; i < input.grm_individuals_; i++) {
            const float* rel_row = row_reader(row_scratch.data(), i + 1);
            if (ii >= keep_count || i != keep_data[ii]) continue;
            const Scalar pheno_ii = pheno_data[ii];
            Scalar ii_r = ind_r[static_cast<std::size_t>(ii)];
            Scalar ii_r2 = ind_r2[static_cast<std::size_t>(ii)];
            Scalar ii_cp = ind_cp[static_cast<std::size_t>(ii)];
            Scalar ii_sd = ind_sd[static_cast<std::size_t>(ii)];
            for (int jj = 0; jj < ii; jj++) {
                const Scalar rel = rel_row[keep_data[jj]];
                const float product = rel * rel;
                const Scalar pheno_jj = pheno_data[jj];
                const float cross = rel * pheno_ii * pheno_jj;
                const float difference = rel * (pheno_ii - pheno_jj) * (pheno_ii - pheno_jj);
                total_r += rel;
                ii_r += rel;
                ind_r[static_cast<std::size_t>(jj)] += rel;
                total_r2 += product;
                ii_r2 += product;
                ind_r2[static_cast<std::size_t>(jj)] += product;
                total_rhs_cp += cross;
                total_rhs_sd += difference;
                ii_cp += cross;
                ind_cp[static_cast<std::size_t>(jj)] += cross;
                ii_sd += difference;
                ind_sd[static_cast<std::size_t>(jj)] += difference;
            }
            ind_r[static_cast<std::size_t>(ii)] = ii_r;
            ind_r2[static_cast<std::size_t>(ii)] = ii_r2;
            ind_cp[static_cast<std::size_t>(ii)] = ii_cp;
            ind_sd[static_cast<std::size_t>(ii)] = ii_sd;
            ii++;
        }
        lhs(0, 1) = lhs(1, 0) = total_r;
        lhs(1, 1) = total_r2;
        rhs_cp[1] = total_rhs_cp;
        rhs_sd[1] = total_rhs_sd;
        for (int i = 0; i < num_indi; i++) {
            const std::size_t idx = static_cast<std::size_t>(i);
            lhs_individuals[i](0, 1) = lhs_individuals[i](1, 0) = ind_r[idx];
            lhs_individuals[i](1, 1) = ind_r2[idx];
            rhs_cp_individuals[i][1] = ind_cp[idx];
            rhs_sd_individuals[i][1] = ind_sd[idx];
        }
    } else {
        Vector<Scalar> relationships(component_count);
        std::vector<std::vector<float>> row_scratch(component_count,
                                                    std::vector<float>(static_cast<std::size_t>(input.grm_individuals_)));
        std::vector<const float*> row_ptrs(static_cast<std::size_t>(component_count), nullptr);
        // A cursor equal to the keep list length means every remaining individual
        // is dropped, which must never be looked up.
        for (int i = 0, ii = 0; i < input.grm_individuals_; i++) {
            if (ii >= keep_count || i != input.grm_keep_[ii]) {
                if (row_buffered) {
                    for (int k = 0; k < component_count; k++) {
                        (void)input.row_readers_[k](row_scratch[k].data(), i + 1);
                    }
                } else {
                    for (int j = 0; j <= i; j++) {
                        for (int k = 0; k < component_count; k++) input.readers_[k]();
                    }
                }
            } else {
                if (row_buffered) {
                    for (int k = 0; k < component_count; k++) {
                        row_ptrs[k] = input.row_readers_[k](row_scratch[k].data(), i + 1);
                    }
                }
                for (int j = 0, jj = 0; j <= i; j++) {
                    if (jj >= keep_count || j != input.grm_keep_[jj] || j == i) {
                        if (!row_buffered) {
                            for (int k = 0; k < component_count; k++) input.readers_[k]();
                        }
                    } else {
                        for (int k = 0; k < component_count; k++) {
                            relationships[k] = row_buffered ? row_ptrs[k][j] : input.readers_[k]();
                            const int row = k + 1;
                            lhs(0, row) = lhs(row, 0) += relationships[k];
                            lhs_individuals[ii](0, row) = lhs_individuals[ii](row, 0) += relationships[k];
                            lhs_individuals[jj](0, row) = lhs_individuals[jj](row, 0) += relationships[k];
                            for (int component_index = 0; component_index <= k; component_index++) {
                                const int column = component_index + 1;
                                const float product = relationships[k] * relationships[component_index];
                                lhs(column, row) = lhs(row, column) += product;
                                lhs_individuals[ii](column, row) = lhs_individuals[ii](row, column) += product;
                                lhs_individuals[jj](column, row) = lhs_individuals[jj](row, column) += product;
                            }
                            const float cross = relationships[k] * phenotypes[ii] * phenotypes[jj];
                            const float difference = relationships[k] * (phenotypes[ii] - phenotypes[jj]) * (phenotypes[ii] - phenotypes[jj]);
                            rhs_cp[row] += cross;
                            rhs_sd[row] += difference;
                            rhs_cp_individuals[ii][row] += cross;
                            rhs_cp_individuals[jj][row] += cross;
                            rhs_sd_individuals[ii][row] += difference;
                            rhs_sd_individuals[jj][row] += difference;
                        }
                        jj++;
                    }
                }
                ii++;
            }
        }
    }
    input.close_inputs_();

    const Matrix<Scalar> inverse = lhs.inverse();
    const Vector<Scalar> beta_cp = inverse * rhs_cp;
    const Vector<Scalar> beta_sd = inverse * rhs_sd;
    const double sse_cp = total_cp - beta_cp.dot(rhs_cp);
    const double sse_sd = total_sd - beta_sd.dot(rhs_sd);
    const long df = observations - term_count;
    const double variance_cp = sse_cp / df;
    const double variance_sd = sse_sd / df;
    const Vector<Scalar> se_cp = (inverse.diagonal() * variance_cp).array().sqrt();
    const Vector<Scalar> se_sd = (inverse.diagonal() * variance_sd).array().sqrt();
    LOGGER << "\nLeft-hand side of OLS equations (X'X)\n"
           << lhs << std::endl
           << std::endl;

    Vector<Scalar> p_cp(term_count), p_sd(term_count);
    for (int i = 0; i < term_count; i++) {
        float t_cp = 0.0f;
        float t_sd = 0.0f;
        if (se_cp[i] > 0.0) t_cp = std::fabs(beta_cp[i] / se_cp[i]);
        if (se_sd[i] > 0.0) t_sd = std::fabs(beta_sd[i] / se_sd[i]);
        p_cp[i] = distributions::student_t(df, t_cp, true);
        p_sd[i] = distributions::student_t(df, t_sd, true);
    }

    Vector<Scalar> components = Vector<Scalar>::Ones(term_count);
    components[0] = 0.0;
    const double beta_sum_cp = components.dot(beta_cp);
    const double beta_sum_sd = components.dot(beta_sd);
    const double se_sum_cp = std::sqrt((components.transpose() * inverse * components * variance_cp)(0, 0));
    const double se_sum_sd = std::sqrt((components.transpose() * inverse * components * variance_sd)(0, 0));
    const double p_sum_cp = distributions::student_t(df, std::fabs(beta_sum_cp / se_sum_cp), true);
    const double p_sum_sd = distributions::student_t(df, std::fabs(beta_sum_sd / se_sum_sd), true);

    Matrix<Scalar> beta_cp_individuals(num_indi, term_count);
    Matrix<Scalar> beta_sd_individuals(num_indi, term_count);
    for (int i = 0; i < num_indi; i++) {
        const Matrix<Scalar> individual_inverse = (lhs - lhs_individuals[i]).inverse();
        beta_cp_individuals.row(i) = individual_inverse * (rhs_cp - rhs_cp_individuals[i]);
        beta_sd_individuals.row(i) = individual_inverse * (rhs_sd - rhs_sd_individuals[i]);
    }
    const Vector<Scalar> ones = Vector<Scalar>::Ones(num_indi);
    const Vector<Scalar> mean_cp = beta_cp_individuals.colwise().mean();
    const Vector<Scalar> mean_sd = beta_sd_individuals.colwise().mean();
    Vector<Scalar> jackknife_cp = (beta_cp_individuals - ones * mean_cp.transpose()).colwise().squaredNorm();
    Vector<Scalar> jackknife_sd = (beta_sd_individuals - ones * mean_sd.transpose()).colwise().squaredNorm();
    jackknife_cp *= (num_indi - 1.0) / static_cast<double>(num_indi);
    jackknife_sd *= (num_indi - 1.0) / static_cast<double>(num_indi);
    jackknife_cp = jackknife_cp.array().sqrt();
    jackknife_sd = jackknife_sd.array().sqrt();

    Vector<Scalar> beta_sum_individuals_cp = beta_cp_individuals.transpose().colwise().sum();
    Vector<Scalar> beta_sum_individuals_sd = beta_sd_individuals.transpose().colwise().sum();
    beta_sum_individuals_cp -= beta_cp_individuals.col(0);
    beta_sum_individuals_sd -= beta_sd_individuals.col(0);
    const double jackknife_mean_cp = beta_sum_individuals_cp.mean();
    const double jackknife_mean_sd = beta_sum_individuals_sd.mean();
    double jackknife_sum_cp = (beta_sum_individuals_cp.array() - jackknife_mean_cp).matrix().squaredNorm();
    double jackknife_sum_sd = (beta_sum_individuals_sd.array() - jackknife_mean_sd).matrix().squaredNorm();
    jackknife_sum_cp = std::sqrt((num_indi - 1.0) / static_cast<double>(num_indi) * jackknife_sum_cp);
    jackknife_sum_sd = std::sqrt((num_indi - 1.0) / static_cast<double>(num_indi) * jackknife_sum_sd);

    Vector<Scalar> jackknife_p_cp(term_count), jackknife_p_sd(term_count);
    for (int i = 0; i < term_count; i++) {
        float t_cp = 0.0f;
        float t_sd = 0.0f;
        if (jackknife_cp[i] > 0.0) t_cp = std::fabs(mean_cp[i] / jackknife_cp[i]);
        if (jackknife_sd[i] > 0.0) t_sd = std::fabs(mean_sd[i] / jackknife_sd[i]);
        jackknife_p_cp[i] = distributions::student_t(df, t_cp, true);
        jackknife_p_sd[i] = distributions::student_t(df, t_sd, true);
    }
    const double jackknife_p_sum_cp = distributions::student_t(df, std::fabs(jackknife_mean_cp / jackknife_sum_cp), true);
    const double jackknife_p_sum_sd = distributions::student_t(df, std::fabs(jackknife_mean_sd / jackknife_sum_sd), true);

    std::stringstream output;
    output << "HE-CP\n";
    output << std::left << std::setw(16) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int i = 0; i < term_count; i++) {
        if (i == 0) output << std::setw(16) << "Intercept";
        else if (component_count == 1) output << std::setw(16) << "V(G)/Vp";
        else {
            std::stringstream name;
            name << "V(G" << i << ")/Vp";
            output << std::setw(16) << name.str();
        }
        output << std::setw(16) << beta_cp[i] << std::setw(16) << se_cp[i]
               << std::setw(16) << jackknife_cp[i] << std::setw(16) << p_cp[i]
               << std::setw(16) << jackknife_p_cp[i] << std::endl;
    }
    if (component_count > 1) {
        output << std::setw(16) << "Sum of V(G)/Vp" << std::setw(16) << beta_sum_cp
               << std::setw(16) << se_sum_cp << std::setw(16) << jackknife_sum_cp
               << std::setw(16) << p_sum_cp << std::setw(16) << jackknife_p_sum_cp << std::endl;
    }
    output << std::endl;
    output << "HE-SD\n";
    output << std::setw(16) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int i = 0; i < term_count; i++) {
        if (i == 0) output << std::setw(16) << "Intercept";
        else if (component_count == 1) output << std::setw(16) << "V(G)/Vp";
        else {
            std::stringstream name;
            name << "V(G" << i << ")/Vp";
            output << std::setw(16) << name.str();
        }
        output << std::setw(16) << -0.5 * beta_sd[i] << std::setw(16) << 0.5 * se_sd[i]
               << std::setw(16) << 0.5 * jackknife_sd[i] << std::setw(16) << p_sd[i]
               << std::setw(16) << jackknife_p_sd[i] << std::endl;
    }
    if (component_count > 1) {
        output << std::setw(16) << "Sum of V(G)/Vp" << std::setw(16) << -0.5 * beta_sum_sd
               << std::setw(16) << 0.5 * se_sum_sd << std::setw(16) << 0.5 * jackknife_sum_sd
               << std::setw(16) << p_sum_sd << std::setw(16) << jackknife_p_sum_sd << std::endl;
    }
    LOGGER << output.str() << std::endl;
    const std::string filename = input.output_prefix_ + ".HEreg";
    std::ofstream file(filename.c_str());
    if (!file) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    file << output.str() << std::endl;
    LOGGER << "Results from Haseman-Elston regression have been saved in [" + filename + "]." << std::endl;
}

template void he_regression::run<float>(const Input<float>&);
template void he_regression::run<double>(const Input<double>&);
