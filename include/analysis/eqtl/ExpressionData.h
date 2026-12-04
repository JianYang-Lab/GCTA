#pragma once

#include <Eigen/Dense>

#include <cstddef>
#include <string>
#include <vector>

class ExpressionData {
  public:
    explicit ExpressionData(const std::string& filename);

    size_t sample_count() const {
        return fid_.size();
    }
    size_t probe_count() const {
        return probe_names_.size();
    }
    const std::vector<std::string>& family_ids() const {
        return fid_;
    }
    const std::vector<std::string>& individual_ids() const {
        return pid_;
    }
    const std::vector<std::string>& probes() const {
        return probe_names_;
    }
    const Eigen::MatrixXd& values() const {
        return probe_data_;
    }
    const std::vector<std::vector<bool>>& valid() const {
        return valid_data_;
    }

  private:
    std::vector<std::string> fid_;
    std::vector<std::string> pid_;
    std::vector<std::string> probe_names_;
    Eigen::MatrixXd probe_data_;
    std::vector<std::vector<bool>> valid_data_;
};
