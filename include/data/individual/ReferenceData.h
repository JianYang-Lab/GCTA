#pragma once

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include <Eigen/Dense>

#include <map>
#include <memory>
#include <string>
#include <vector>

class ReferenceData {
  public:
    virtual ~ReferenceData() = default;

    std::map<std::string, int> snp_name_map_;
    std::vector<std::string> snp_name_;
    std::vector<int> chr_;
    std::vector<int> bp_;
    std::vector<std::string> allele1_;
    std::vector<std::string> allele2_;
    std::vector<std::string> ref_a_;
    std::vector<int> include_;
    std::vector<int> keep_;
    std::vector<double> mu_;

    void calcu_mu();
    bool make_x_mat_subset(Eigen::MatrixXf& matrix, std::vector<int>& snp_indices, bool divide_by_std);
    void makex_eigen_vector(int index, Eigen::VectorXd& values, bool resize = true, bool minus_2p = false);

  protected:
    virtual void load() = 0;
    std::map<int, GenoBufItem> geno_items_;
    bool loaded_ = false;
};

class V2ReferenceData : public ReferenceData {
  public:
    V2ReferenceData();

  private:
    std::unique_ptr<Pheno> pheno_;
    std::unique_ptr<Marker> marker_;
    std::unique_ptr<Geno> geno_;
    void load() override;
};
