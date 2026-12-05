#pragma once

#include "analysis/eqtl/ExpressionData.h"

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

struct ErmOptions {
    std::string out_;
    std::string expression_file_;
    // Presence is separate from the string so legacy empty-path diagnostics stay unchanged.
    bool expression_file_given_ = false;
    int algorithm_ = 1;
    bool output_binary_ = true;
};

class ERM {
  public:
    ERM(const ExpressionData& initial_data, int initial_algorithm);

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    void write(const std::string& prefix, bool binary) const;

  private:
    const ExpressionData& data_;
    int algorithm_;
    Eigen::MatrixXd transformed_;
    Eigen::MatrixXd matrix_;
    Eigen::MatrixXd denominators_;

    void transform();
    void calculate();
};

void run_erm_analysis(const ErmOptions& options);
