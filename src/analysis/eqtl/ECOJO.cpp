#include "analysis/eqtl/ECOJO.h"

#include "analysis/stat/StatLib.h"

#include "analysis/eqtl/ExpressionData.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {
std::map<std::string, std::string> options;
std::string action;
} // namespace

ECOJO::ECOJO(std::string initial_output) : output_(std::move(initial_output)) {
}

void ECOJO::load_expression(const ExpressionData& data) {
    expression_data_ = &data;
    sample_count_ = data.sample_count();
    probe_names_ = data.probes();
    for (size_t index = 0; index < probe_names_.size(); index++) {
        probe_map_.insert(std::make_pair(probe_names_[index], index));
        include_.push_back(index);
    }
}

void ECOJO::load_correlation(const std::string& filename) {
    std::ifstream input(filename);
    if (!input.is_open()) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading correlation matrix of gene expression from [" + filename + "] ..." << std::endl;
    std::string line;
    std::getline(input, line);
    std::stringstream header(line);
    std::string name;
    while (header >> name) {
        probe_map_.insert(std::make_pair(name, static_cast<int>(probe_names_.size())));
        if (probe_map_.size() != probe_names_.size() + 1) LOGGER.e(0, "duplicated probe names found: \"" + name + "\".");
        probe_names_.push_back(name);
        include_.push_back(include_.size());
    }
    LOGGER << probe_names_.size() << " probes found in the file. \nReading correlation matrix ..." << std::endl;
    whole_correlation_.resize(probe_names_.size(), probe_names_.size());
    for (size_t row = 0; row < probe_names_.size(); row++) {
        for (size_t column = 0; column < probe_names_.size(); column++) {
            if (!(input >> whole_correlation_(row, column))) LOGGER.e(0, "incorrect format of [" + filename + "].");
        }
    }
    LOGGER << "Correlation matrix for " << probe_names_.size() << " probes have been included from the file [" + filename + "]." << std::endl;
}

void ECOJO::read_summary(const std::string& filename) {
    LOGGER << "\nReading expression-trait association summary-level statistics from [" + filename + "] ..." << std::endl;
    std::ifstream input(filename);
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::string line;
    std::getline(input, line);
    std::vector<std::string> header;
    std::stringstream header_stream(line);
    std::string item;
    while (header_stream >> item) header.push_back(item);
    if (header.size() < 3) LOGGER.e(0, "there needs to be at least 3 columns in the file [" + filename + "].");

    std::map<std::string, std::pair<double, double>> summary;
    int matched_rows = 0;
    int line_number = 1;
    while (std::getline(input, line)) {
        line_number++;
        std::stringstream stream(line);
        std::string probe;
        double z_value, n_value;
        if (!(stream >> probe)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
        if (probe_map_.find(probe) == probe_map_.end()) continue;
        if (!(stream >> z_value)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
        if (!(stream >> n_value)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
        summary.insert(std::make_pair(probe, std::make_pair(z_value, n_value)));
        matched_rows++;
    }
    if (matched_rows == 0) LOGGER.e(0, "no probe remains in the analysis.");
    LOGGER << "GWAS summary statistics of " << matched_rows << " probs read from [" + filename + "]." << std::endl;
    LOGGER << "Matching the summary data to the genotype data ..." << std::endl;

    include_.clear();
    for (size_t index = 0; index < probe_names_.size(); index++) {
        if (summary.find(probe_names_[index]) != summary.end()) include_.push_back(index);
    }
    int count = include_.size();
    z_values_.resize(count);
    b_values_.resize(count);
    se_values_.resize(count);
    n_values_.resize(count);
    p_values_.resize(count);
    for (int index = 0; index < count; index++) {
        const auto& values = summary[probe_names_[include_[index]]];
        z_values_(index) = values.first;
        n_values_(index) = values.second;
        p_values_(index) = stat_lib::pchisq(z_values_(index) * z_values_(index), 1);
        double scale = sqrt(z_values_(index) * z_values_(index) + n_values_(index));
        if (scale < 1e-30) {
            b_values_(index) = 0.0;
            se_values_(index) = -1.0;
        } else {
            b_values_(index) = z_values_(index) / scale;
            se_values_(index) = 1.0 / scale;
        }
    }
    if (expression_data_) calculate_correlation(*expression_data_);
}

void ECOJO::calculate_correlation(const ExpressionData& data) {
    int probe_count = include_.size();
    int individual_count = sample_count_;
    Eigen::MatrixXd centered(probe_count, individual_count);
    const std::vector<std::vector<bool>>& valid = data.valid();
    for (int probe = 0; probe < probe_count; probe++) {
        double mean = 0.0;
        double nonmissing = 0.0;
        int source_probe = include_[probe];
        for (int sample = 0; sample < individual_count; sample++) {
            if (valid[sample][source_probe]) {
                mean += data.values()(sample, source_probe);
                nonmissing += 1.0;
            }
        }
        mean /= nonmissing;
        for (int sample = 0; sample < individual_count; sample++) {
            centered(probe, sample) = valid[sample][source_probe]
                                          ? data.values()(sample, source_probe) - mean
                                          : 0.0;
        }
    }
    Eigen::VectorXd sumsquares(probe_count);
    for (int probe = 0; probe < probe_count; probe++) {
        sumsquares(probe) = centered.row(probe).dot(centered.row(probe));
    }
    whole_correlation_ = centered * centered.transpose();
    for (int row = 0; row < probe_count; row++) {
        whole_correlation_(row, row) = 1.0;
        for (int column = row + 1; column < probe_count; column++) {
            whole_correlation_(row, column) = whole_correlation_(column, row) =
                whole_correlation_(row, column) / sqrt(sumsquares(row) * sumsquares(column));
        }
    }
}

void ECOJO::joint(const std::vector<int>& selected, Eigen::VectorXd& b_joint, Eigen::VectorXd& se_joint, Eigen::VectorXd& p_joint) {
    int count = selected.size();
    Eigen::VectorXd effects(count), sample_sizes(count);
    for (int index = 0; index < count; index++) {
        effects(index) = b_values_(selected[index]);
        sample_sizes(index) = n_values_(selected[index]);
    }
    b_joint = correlation_ * effects;
    se_joint = Eigen::VectorXd::Constant(count, -1.0);
    p_joint = Eigen::VectorXd::Constant(count, 2.0);
    for (int index = 0; index < count; index++) {
        se_joint(index) = correlation_(index, index) / sample_sizes(index);
        if (se_joint(index) > 1e-30) {
            se_joint(index) = sqrt(se_joint(index));
            double z_value = b_joint(index) / se_joint(index);
            p_joint(index) = stat_lib::pchisq(z_value * z_value, 1);
        }
    }
}

void ECOJO::conditional(const std::vector<int>& selected, const std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond) {
    Eigen::VectorXd b1(selected.size()), b2(remain.size());
    for (size_t index = 0; index < selected.size(); index++) b1(index) = b_values_(selected[index]);
    for (size_t index = 0; index < remain.size(); index++) b2(index) = b_values_(remain[index]);
    b_cond = Eigen::VectorXd::Constant(remain.size(), 0.0);
    se_cond = Eigen::VectorXd::Constant(remain.size(), -1.0);
    p_cond = Eigen::VectorXd::Constant(remain.size(), 2.0);
    for (size_t index = 0; index < remain.size(); index++) {
        Eigen::VectorXd adjusted = correlation_ * cross_correlation_.col(index);
        b_cond(index) = b2(index) - adjusted.dot(b1);
        se_cond(index) = (1.0 - cross_correlation_.col(index).dot(adjusted)) / n_values_(remain[index]);
        if (se_cond(index) > 1e-30) {
            se_cond(index) = sqrt(se_cond(index));
            double z_value = b_cond(index) / se_cond(index);
            p_cond(index) = stat_lib::pchisq(z_value * z_value, 1);
        }
    }
}

bool ECOJO::init_correlation(const std::vector<int>& selected) {
    correlation_.resize(selected.size(), selected.size());
    for (size_t row = 0; row < selected.size(); row++) {
        for (size_t column = 0; column < selected.size(); column++) {
            correlation_(row, column) = whole_correlation_(selected[row], selected[column]);
        }
    }
    invert_correlation();
    return (1.0 - Eigen::VectorXd::Constant(selected.size(), 1.0).array() / correlation_.diagonal().array()).maxCoeff() <= collinear_;
}

void ECOJO::init_cross_correlation(const std::vector<int>& selected, const std::vector<int>& remain) {
    cross_correlation_.resize(selected.size(), remain.size());
    for (size_t row = 0; row < selected.size(); row++) {
        for (size_t column = 0; column < remain.size(); column++) {
            cross_correlation_(row, column) = whole_correlation_(selected[row], remain[column]);
        }
    }
}

bool ECOJO::insert_correlation(const std::vector<int>& selected, int insert_index) {
    Eigen::MatrixXd previous = correlation_;
    std::vector<int> indices = selected;
    indices.push_back(insert_index);
    std::stable_sort(indices.begin(), indices.end());
    correlation_.resize(indices.size(), indices.size());
    for (size_t row = 0; row < indices.size(); row++) {
        for (size_t column = 0; column < indices.size(); column++) {
            correlation_(row, column) = whole_correlation_(indices[row], indices[column]);
        }
    }
    invert_correlation();
    if ((1.0 - Eigen::VectorXd::Constant(indices.size(), 1.0).array() / correlation_.diagonal().array()).maxCoeff() > collinear_) {
        correlation_ = previous;
        return false;
    }
    return true;
}

void ECOJO::erase_correlation(const std::vector<int>& selected) {
    correlation_.resize(selected.size(), selected.size());
    for (size_t row = 0; row < selected.size(); row++) {
        for (size_t column = 0; column < selected.size(); column++) {
            correlation_(row, column) = whole_correlation_(selected[row], selected[column]);
        }
    }
    invert_correlation();
}

void ECOJO::invert_correlation() {
    double logdet = 0.0;
    if (!matrix_operations::inverse_llt(correlation_, logdet)) {
        LOGGER << "Note: no solution to LDLT decomposition. Switching to LU decomposition." << std::endl;
        correlation_ = correlation_.lu().solve(Eigen::MatrixXd::Identity(correlation_.rows(), correlation_.cols()));
    }
}

void ECOJO::stepwise(std::vector<int>& selected, std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond) {
    std::vector<double> p_buffer(p_values_.data(), p_values_.data() + p_values_.size());
    int best = std::min_element(p_buffer.begin(), p_buffer.end()) - p_buffer.begin();
    if (p_buffer[best] >= p_cutoff_) return;
    selected.push_back(best);
    const int num_include = static_cast<int>(include_.size());
    for (int index = 0; index < num_include; index++) {
        if (index != best) remain.push_back(index);
    }
    std::size_t previous_count = 0;
    init_correlation(selected);
    init_cross_correlation(selected, remain);
    if (p_cutoff_ > 1e-3) LOGGER << "Performing forward model selection because the significance level is too low..." << std::endl;
    while (!remain.empty()) {
        if (select_entry(selected, remain, b_cond, se_cond, p_cond)) {
            if (p_cutoff_ <= 1e-3) select_stay(selected, b_cond, se_cond, p_cond);
            init_cross_correlation(selected, remain);
        } else {
            break;
        }
        if (selected.size() % 5 == 0 && selected.size() > previous_count) {
            LOGGER << selected.size() << " associated probes have been selected." << std::endl;
        }
        if (selected.size() > previous_count) previous_count = selected.size();
    }
    if (p_cutoff_ > 1e-3) {
        LOGGER << "Performing backward elimination..." << std::endl;
        select_stay(selected, b_cond, se_cond, p_cond);
    }
    LOGGER << "Finally, " << selected.size() << " associated probes are selected." << std::endl;
}

bool ECOJO::select_entry(std::vector<int>& selected, std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond) {
    conditional(selected, remain, b_cond, se_cond, p_cond);
    std::vector<double> p_buffer(p_cond.data(), p_cond.data() + p_cond.size());
    while (!p_buffer.empty()) {
        int best = std::min_element(p_buffer.begin(), p_buffer.end()) - p_buffer.begin();
        if (p_buffer[best] >= p_cutoff_) {
            init_cross_correlation(selected, remain);
            conditional(selected, remain, b_cond, se_cond, p_cond);
            return false;
        }
        if (insert_correlation(selected, remain[best])) {
            selected.push_back(remain[best]);
            std::stable_sort(selected.begin(), selected.end());
            remain.erase(remain.begin() + best);
            return true;
        }
        p_buffer.erase(p_buffer.begin() + best);
        remain.erase(remain.begin() + best);
    }
    return false;
}

void ECOJO::select_stay(std::vector<int>& selected, Eigen::VectorXd& b_joint, Eigen::VectorXd& se_joint, Eigen::VectorXd& p_joint) {
    while (!selected.empty()) {
        joint(selected, b_joint, se_joint, p_joint);
        std::vector<double> p_buffer(p_joint.data(), p_joint.data() + p_joint.size());
        int worst = std::max_element(p_buffer.begin(), p_buffer.end()) - p_buffer.begin();
        if (p_joint(worst) > p_cutoff_) {
            selected.erase(selected.begin() + worst);
            erase_correlation(selected);
        } else {
            break;
        }
    }
}

void ECOJO::select(double p_cutoff_value, double collinear_value) {
    p_cutoff_ = p_cutoff_value;
    collinear_ = collinear_value;
    std::vector<int> selected, remain;
    Eigen::VectorXd b_cond, se_cond, p_cond;
    LOGGER << std::endl;
    LOGGER << "Performing stepwise model selection on " << include_.size() << " probes to select association signals ... (p-value cutoff = " << p_cutoff_ << "; ";
    LOGGER << "collinearity cutoff = " << collinear_ << ")" << std::endl;
    stepwise(selected, remain, b_cond, se_cond, p_cond);
    if (selected.empty()) {
        LOGGER << "No probe has been selected." << std::endl;
        return;
    }
    Eigen::VectorXd b_joint, se_joint, p_joint;
    LOGGER << "Performing joint analysis on all the " << selected.size() << " selected signals ..." << std::endl;
    if (selected.size() >= sample_count_) {
        LOGGER.e(0, "too many probes. The number of probes in a joint analysis should not be larger than the sample size.");
    }
    joint(selected, b_joint, se_joint, p_joint);
    write_selection(selected, b_joint, se_joint, p_joint);
}

void ECOJO::write_selection(const std::vector<int>& selected, const Eigen::VectorXd& b_joint, const Eigen::VectorXd& se_joint, const Eigen::VectorXd& p_joint) {
    std::string filename = output_ + ".slct.ecojo";
    LOGGER << "Saving the " << selected.size() << " independent signals to [" + filename + "] ..." << std::endl;
    std::ofstream output_file(filename);
    if (!output_file) LOGGER.e(0, "cannot open file [" + filename + "] to write.");
    output_file << "Probe\tb\tse\tz\tn\tbJ\tbJ_se\tzJ\tpJ" << std::endl;
    for (size_t index = 0; index < selected.size(); index++) {
        int probe = selected[index];
        output_file << probe_names_[include_[probe]] << "\t" << b_values_(probe) << "\t" << se_values_(probe)
                    << "\t" << z_values_(probe) << "\t" << n_values_(probe) << "\t" << b_joint(index)
                    << "\t" << se_joint(index) << "\t" << b_joint(index) / se_joint(index) << "\t" << p_joint(index) << "\t" << std::endl;
    }
}

void ECOJO::blup(double lambda) {
    LOGGER << "\nPerforming joint analysis on all the " << include_.size() << " probes ..." << std::endl;
    double mean_n = n_values_.mean();
    double diagonal = 1.0 + include_.size() * (1.0 / lambda - 1.0) / mean_n;
    for (std::size_t index = 0; index < include_.size(); index++) whole_correlation_(index, index) = diagonal;
    double logdet = 0.0;
    if (!matrix_operations::inverse_llt(whole_correlation_, logdet)) {
        LOGGER << "Note: no solution to LDLT decomposition. Switching to LU decomposition." << std::endl;
        whole_correlation_ = whole_correlation_.lu().solve(Eigen::MatrixXd::Identity(include_.size(), include_.size()));
    }
    Eigen::VectorXd b_blup = whole_correlation_ * b_values_;
    std::string filename = output_ + ".blup.ecojo";
    LOGGER << "Saving the BLUP analysis result of " << include_.size() << " probes to [" + filename + "] ..." << std::endl;
    std::ofstream output_file(filename);
    if (!output_file) LOGGER.e(0, "cannot open file [" + filename + "] to write.");
    output_file << "Probe\tb\tse\tz\tn\tb_blup" << std::endl;
    for (std::size_t index = 0; index < include_.size(); index++) {
        output_file << probe_names_[include_[index]] << "\t" << b_values_(index) << "\t" << se_values_(index)
                    << "\t" << z_values_(index) << "\t" << n_values_(index) << "\t" << b_blup(index) << std::endl;
    }
}

int ECOJO::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    options["out"] = options_in["out"][0];
    options["p"] = "5e-6";
    options["collinear"] = "0.9";
    action.clear();
    bool has_main = false;
    if (options_in.find("--ecojo-slct") != options_in.end()) {
        action = "select";
        has_main = true;
    }
    if (options_in.find("--ecojo-blup") != options_in.end()) {
        if (action.empty()) action = "blup";
        if (options_in["--ecojo-blup"].size() == 1) options["lambda"] = options_in["--ecojo-blup"][0];
        has_main = true;
    }
    if (!has_main) return 0;

    if (options_in.find("--efile") != options_in.end()) options["efile"] = options_in["--efile"][0];
    if (options_in.find("--e-cor") != options_in.end()) options["e-cor"] = options_in["--e-cor"][0];
    if (options_in.find("--ecojo") != options_in.end()) options["summary"] = options_in["--ecojo"][0];
    if (options_in.find("--ecojo-p") != options_in.end() && options_in["--ecojo-p"].size() == 1) options["p"] = options_in["--ecojo-p"][0];
    if (options_in.find("--ecojo-collinear") != options_in.end() && options_in["--ecojo-collinear"].size() == 1) {
        options["collinear"] = options_in["--ecojo-collinear"][0];
    }
    for (const std::string& flag : {std::string("--efile"), std::string("--e-cor"), std::string("--ecojo"), std::string("--ecojo-slct"), std::string("--ecojo-blup"), std::string("--ecojo-p"), std::string("--ecojo-collinear")}) {
        options_in.erase(flag);
    }
    return 1;
}

void ECOJO::process_main() {
    EcojoOptions typed;
    typed.out_ = options["out"];
    typed.p_cutoff_ = atof(options["p"].c_str());
    typed.collinear_ = atof(options["collinear"].c_str());
    typed.lambda_ = atof(options["lambda"].c_str());
    typed.action_ = action == "select" ? EcojoAction::Select : EcojoAction::Blup;
    typed.summary_file_given_ = options.find("summary") != options.end();
    typed.expression_file_given_ = options.find("efile") != options.end();
    typed.correlation_file_given_ = options.find("e-cor") != options.end();
    if (typed.summary_file_given_) typed.summary_file_ = options["summary"];
    if (typed.expression_file_given_) typed.expression_file_ = options["efile"];
    if (typed.correlation_file_given_) typed.correlation_file_ = options["e-cor"];
    run_ecojo_analysis(typed);
}

void run_ecojo_analysis(const EcojoOptions& options) {
    if (options.p_cutoff_ > 0.05 || options.p_cutoff_ <= 0.0) {
        LOGGER.e(0, "\n  --ecojo-p should be within the range from 0 to 0.05.\n");
    }
    if (options.collinear_ > 1.0 || options.collinear_ < 0.01) {
        LOGGER.e(0, "\n --ecojo-collinear should be within the range from 0.01 to 0.99.\n");
    }
    if (!options.summary_file_given_) LOGGER.e(0, "please specify the EWAS summary data with --ecojo.");

    ECOJO ecojo(options.out_);
    if (options.expression_file_given_) {
        ExpressionData data(options.expression_file_);
        ecojo.load_expression(data);
        ecojo.read_summary(options.summary_file_);
        if (options.action_ == EcojoAction::Select) {
            ecojo.select(options.p_cutoff_, options.collinear_);
        } else {
            if (options.lambda_ < 0.01 || options.lambda_ > 0.99) {
                LOGGER.e(0, "\n --ecojo-blup should be within the range from 0.01 to 0.99.\n");
            }
            ecojo.blup(options.lambda_);
        }
        return;
    }
    if (!options.correlation_file_given_) {
        LOGGER.e(0, "please specify expression data with --efile or --e-cor.");
    }
    ecojo.load_correlation(options.correlation_file_);
    ecojo.read_summary(options.summary_file_);
    if (options.lambda_ < 0.01 || options.lambda_ > 0.99) {
        LOGGER.e(0, "\n --ecojo-blup should be within the range from 0.01 to 0.99.\n");
    }
    ecojo.blup(options.lambda_);
}
