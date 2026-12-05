#include "analysis/eqtl/ERM.h"

#include "analysis/eqtl/ExpressionData.h"
#include "analysis/grm/RelationshipIO.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <map>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::map<std::string, std::string> options;
bool output_binary = true;
} // namespace

ERM::ERM(const ExpressionData& initial_data, int initial_algorithm) : data_(initial_data), algorithm_(initial_algorithm) {
    transform();
    calculate();
}

void ERM::transform() {
    transformed_ = data_.values();
    int sample_count = data_.sample_count();
    int probe_count = data_.probe_count();
    const std::vector<std::vector<bool>>& valid = data_.valid();

    if (algorithm_ < 2) {
        Eigen::VectorXd means = Eigen::VectorXd::Zero(probe_count);
        Eigen::VectorXd nonmissing = Eigen::VectorXd::Zero(probe_count);
        for (int probe = 0; probe < probe_count; probe++) {
            for (int sample = 0; sample < sample_count; sample++) {
                if (valid[sample][probe]) {
                    means(probe) += transformed_(sample, probe);
                    nonmissing(probe) += 1.0;
                }
            }
            means(probe) /= nonmissing(probe);
        }
        for (int sample = 0; sample < sample_count; sample++) {
            for (int probe = 0; probe < probe_count; probe++) {
                transformed_(sample, probe) = valid[sample][probe]
                                                  ? transformed_(sample, probe) - means(probe)
                                                  : 0.0;
            }
        }
        if (algorithm_ == 0) {
            Eigen::VectorXd scales(probe_count);
            for (int probe = 0; probe < probe_count; probe++) {
                scales(probe) = sqrt(transformed_.col(probe).dot(transformed_.col(probe)) / (nonmissing(probe) - 1.0));
            }
            for (int sample = 0; sample < sample_count; sample++) {
                for (int probe = 0; probe < probe_count; probe++) {
                    transformed_(sample, probe) /= scales(probe);
                }
            }
        }
    } else {
        Eigen::VectorXd means = Eigen::VectorXd::Zero(sample_count);
        Eigen::VectorXd nonmissing = Eigen::VectorXd::Zero(sample_count);
        for (int sample = 0; sample < sample_count; sample++) {
            for (int probe = 0; probe < probe_count; probe++) {
                if (valid[sample][probe]) {
                    means(sample) += transformed_(sample, probe);
                    nonmissing(sample) += 1.0;
                }
            }
            means(sample) /= nonmissing(sample);
        }
        for (int sample = 0; sample < sample_count; sample++) {
            for (int probe = 0; probe < probe_count; probe++) {
                transformed_(sample, probe) = valid[sample][probe]
                                                  ? transformed_(sample, probe) - means(sample)
                                                  : 0.0;
            }
        }
    }
}

void ERM::calculate() {
    LOGGER << "Recoding gene expression / methylation data ..." << std::endl;
    int sample_count = data_.sample_count();
    int probe_count = data_.probe_count();
    const std::vector<std::vector<bool>>& valid = data_.valid();
    std::vector<std::vector<int>> missing(sample_count);
    for (int sample = 0; sample < sample_count; sample++) {
        for (int probe = 0; probe < probe_count; probe++) {
            if (!valid[sample][probe]) missing[sample].push_back(probe);
        }
    }

    denominators_.setZero(sample_count, sample_count);
    if (algorithm_ == 0) {
        #pragma omp parallel for
        for (int row = 0; row < sample_count; row++) {
            for (int column = 0; column <= row; column++) {
                int shared_missing = 0;
                for (int probe : missing[column]) shared_missing += static_cast<int>(valid[row][probe]);
                denominators_(row, column) = probe_count - missing[row].size() - shared_missing;
            }
        }
    } else if (algorithm_ == 1) {
        Eigen::VectorXd nonmissing = Eigen::VectorXd::Zero(probe_count);
        for (int probe = 0; probe < probe_count; probe++) {
            for (int sample = 0; sample < sample_count; sample++) {
                nonmissing(probe) += static_cast<int>(valid[sample][probe]);
            }
        }
        Eigen::VectorXd variances(probe_count);
        for (int probe = 0; probe < probe_count; probe++) {
            variances(probe) = nonmissing(probe) > 1.0
                                   ? transformed_.col(probe).dot(transformed_.col(probe)) / (nonmissing(probe) - 1.0)
                                   : 0.0;
        }
        double sum_variances = variances.sum();
        #pragma omp parallel for
        for (int row = 0; row < sample_count; row++) {
            double row_missing = 0.0;
            for (int probe : missing[row]) row_missing += variances(probe);
            for (int column = 0; column <= row; column++) {
                double column_missing = 0.0;
                for (int probe : missing[column]) {
                    if (valid[row][probe]) column_missing += variances(probe);
                }
                denominators_(row, column) = sum_variances - row_missing - column_missing;
            }
        }
    } else {
        Eigen::VectorXd sum_squares(sample_count);
        for (int sample = 0; sample < sample_count; sample++) {
            sum_squares(sample) = transformed_.row(sample).dot(transformed_.row(sample));
        }
        #pragma omp parallel for
        for (int row = 0; row < sample_count; row++) {
            for (int column = 0; column <= row; column++) {
                double row_ssx = sum_squares(row);
                double column_ssx = sum_squares(column);
                for (int probe : missing[column]) {
                    if (valid[row][probe]) row_ssx -= transformed_(row, probe) * transformed_(row, probe);
                }
                for (int probe : missing[row]) {
                    if (valid[column][probe]) column_ssx -= transformed_(column, probe) * transformed_(column, probe);
                }
                denominators_(row, column) = sqrt(row_ssx * column_ssx);
            }
        }
    }

    LOGGER << "\nCalculating expression relationship matrix (ERM) ... " << std::endl;
    matrix_ = transformed_ * transformed_.transpose();
    for (int row = 0; row < sample_count; row++) {
        for (int column = 0; column <= row; column++) {
            matrix_(row, column) = denominators_(row, column) > 0.0
                                       ? matrix_(row, column) / denominators_(row, column)
                                       : 0.0;
        }
    }
    matrix_ = matrix_.array() / matrix_.diagonal().mean();
}

void ERM::write(const std::string& prefix, bool binary) const {
    relationship_io::write(prefix, data_.family_ids(), data_.individual_ids(), matrix_, denominators_, binary);
}

int ERM::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    int result = 0;
    options["out"] = options_in["out"][0];
    const std::string expression_flag = "--efile";
    const std::string erm_flag = "--make-erm";
    if (options_in.find(erm_flag) != options_in.end()) {
        options["algorithm"] = "1";
        output_binary = true;
        result++;
        options_in.erase(erm_flag);
    }
    const std::string gz_flag = "--make-erm-gz";
    if (options_in.find(gz_flag) != options_in.end()) {
        options["algorithm"] = "1";
        output_binary = false;
        result++;
        options_in.erase(gz_flag);
    }
    const std::string algorithm_flag = "--make-erm-alg";
    if (options_in.find(algorithm_flag) != options_in.end()) {
        if (options_in[algorithm_flag].size() == 1) options["algorithm"] = options_in[algorithm_flag][0];
        result++;
        options_in.erase(algorithm_flag);
    }
    if (result > 0 && options_in.find(expression_flag) != options_in.end()) {
        options["efile"] = options_in[expression_flag][0];
        options_in.erase(expression_flag);
    }
    return result;
}

void ERM::process_main() {
    if (options.find("efile") == options.end()) LOGGER.e(0, "please specify the expression data with --efile.");
    ErmOptions typed;
    typed.out_ = options["out"];
    typed.expression_file_given_ = options.find("efile") != options.end();
    if (typed.expression_file_given_) typed.expression_file_ = options["efile"];
    typed.output_binary_ = output_binary;
    typed.algorithm_ = 0;
    try {
        if (options.find("algorithm") != options.end()) typed.algorithm_ = std::stoi(options["algorithm"]);
    } catch (std::invalid_argument&) {
        LOGGER.e(0, "--make-erm-alg should be 1, 2 or 3.");
    }
    run_erm_analysis(typed);
}

void run_erm_analysis(const ErmOptions& options) {
    if (!options.expression_file_given_) LOGGER.e(0, "please specify the expression data with --efile.");
    if (options.algorithm_ < 1 || options.algorithm_ > 3) {
        LOGGER.e(0, "\n --make-erm-alg should be 1, 2 or 3.\n");
    }
    ExpressionData data(options.expression_file_);
    ERM erm(data, options.algorithm_ - 1);
    erm.write(options.out_ + ".E", options.output_binary_);
}
