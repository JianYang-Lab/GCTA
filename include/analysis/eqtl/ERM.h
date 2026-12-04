#pragma once

#include "analysis/eqtl/ExpressionData.h"

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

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
