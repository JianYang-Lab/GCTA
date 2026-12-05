#pragma once

#include "analysis/eqtl/ExpressionData.h"

#include <Eigen/Dense>

#include <cstddef>
#include <map>
#include <string>
#include <vector>

enum class EcojoAction {
    Select,
    Blup,
};

struct EcojoOptions {
    std::string out_;
    std::string expression_file_;
    std::string correlation_file_;
    std::string summary_file_;
    // Legacy distinguished an absent option from a present but empty path.
    bool expression_file_given_ = false;
    bool correlation_file_given_ = false;
    bool summary_file_given_ = false;
    EcojoAction action_ = EcojoAction::Select;
    double p_cutoff_ = 5e-6;
    double collinear_ = 0.9;
    double lambda_ = 0.0;
};

class ECOJO {
  public:
    explicit ECOJO(std::string initial_output);

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();

    void load_expression(const ExpressionData& data);
    void load_correlation(const std::string& filename);
    void read_summary(const std::string& filename);
    void select(double p_cutoff, double collinear);
    void blup(double lambda);

  private:
    std::string output_;
    const ExpressionData* expression_data_ = nullptr;
    std::vector<std::string> probe_names_;
    std::map<std::string, int> probe_map_;
    std::vector<int> include_;
    size_t sample_count_ = 0;
    Eigen::MatrixXd whole_correlation_;
    Eigen::MatrixXd correlation_;
    Eigen::MatrixXd cross_correlation_;
    Eigen::VectorXd z_values_;
    Eigen::VectorXd b_values_;
    Eigen::VectorXd se_values_;
    Eigen::VectorXd n_values_;
    Eigen::VectorXd p_values_;
    double p_cutoff_ = 5e-6;
    double collinear_ = 0.9;

    void calculate_correlation(const ExpressionData& data);
    void joint(const std::vector<int>& selected, Eigen::VectorXd& b_joint, Eigen::VectorXd& se_joint, Eigen::VectorXd& p_joint);
    void conditional(const std::vector<int>& selected, const std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond);
    void stepwise(std::vector<int>& selected, std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond);
    bool select_entry(std::vector<int>& selected, std::vector<int>& remain, Eigen::VectorXd& b_cond, Eigen::VectorXd& se_cond, Eigen::VectorXd& p_cond);
    void select_stay(std::vector<int>& selected, Eigen::VectorXd& b_joint, Eigen::VectorXd& se_joint, Eigen::VectorXd& p_joint);
    bool init_correlation(const std::vector<int>& selected);
    void init_cross_correlation(const std::vector<int>& selected, const std::vector<int>& remain);
    bool insert_correlation(const std::vector<int>& selected, int insert_index);
    void erase_correlation(const std::vector<int>& selected);
    void invert_correlation();
    void write_selection(const std::vector<int>& selected, const Eigen::VectorXd& b_joint, const Eigen::VectorXd& se_joint, const Eigen::VectorXd& p_joint);
};

void run_ecojo_analysis(const EcojoOptions& options);
