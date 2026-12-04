#include "data/individual/ReferenceData.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

void ReferenceData::calcu_mu() {
    if (!loaded_) load();
}

bool ReferenceData::make_x_mat_subset(Eigen::MatrixXf& matrix, std::vector<int>& snp_indices, bool divide_by_std) {
    if (snp_indices.empty()) return false;
    calcu_mu();
    matrix.resize(keep_.size(), snp_indices.size());
    for (size_t column = 0; column < snp_indices.size(); column++) {
        int raw_index = include_[snp_indices[column]];
        const GenoBufItem& item = geno_items_.at(raw_index);
        for (size_t sample = 0; sample < keep_.size(); sample++) {
            float value = item.geno_[sample];
            if (!divide_by_std && item.sd_ > 1e-50) value /= sqrt(1.0 / item.sd_);
            matrix(sample, column) = value;
        }
    }
    return true;
}

void ReferenceData::makex_eigen_vector(int index, Eigen::VectorXd& values, bool resize, bool minus_2p) {
    calcu_mu();
    if (resize) values.resize(keep_.size());
    int raw_index = include_[index];
    const GenoBufItem& item = geno_items_.at(raw_index);
    for (size_t sample = 0; sample < keep_.size(); sample++) {
        values(sample) = item.geno_[sample];
        if (item.sd_ > 1e-50) values(sample) /= sqrt(1.0 / item.sd_);
        if (!minus_2p) values(sample) += mu_[raw_index];
    }
}

V2ReferenceData::V2ReferenceData() {
    pheno_ = std::make_unique<Pheno>();
    marker_ = std::make_unique<Marker>();
    geno_ = std::make_unique<Geno>(pheno_.get(), marker_.get());
    geno_->init_keep();

    int raw_count = marker_->count_raw();
    keep_.resize(pheno_->count_keep());
    const int num_keep = static_cast<int>(pheno_->count_keep());
    for (int index = 0; index < num_keep; index++) keep_[index] = index;
    for (int raw_index = 0; raw_index < raw_count; raw_index++) {
        std::string info = marker_->get_marker(raw_index);
        std::stringstream stream(info);
        std::string chr, name, position, a1, a2;
        stream >> chr >> name >> position >> a1 >> a2;
        chr_.push_back(std::stoi(chr));
        snp_name_.push_back(name);
        bp_.push_back(std::stoi(position));
        allele1_.push_back(a1);
        allele2_.push_back(a2);
        ref_a_.push_back(a1);
        snp_name_map_.insert(std::make_pair(name, raw_index));
        include_.push_back(raw_index);
    }
}

void V2ReferenceData::load() {
    if (loaded_) return;
    if (include_.empty()) LOGGER.e(0, "no SNP is retained for analysis.");
    std::vector<uint32_t> raw_include(include_.begin(), include_.end());
    marker_->keep_raw_index(raw_include);
    std::vector<uint32_t> extracted(include_.size());
    for (size_t index = 0; index < extracted.size(); index++) extracted[index] = index;
    mu_.assign(marker_->count_raw(), 0.0);
    geno_items_.clear();
    std::vector<GenoBufItem> items;
    items.reserve(include_.size());
    auto callback = [this, &raw_include](uintptr_t* genobuf, const std::vector<uint32_t>& indices) {
        for (size_t index = 0; index < indices.size(); index++) {
            GenoBufItem item;
            item.extracted_marker_index_ = indices[index];
            geno_->get_geno_double(genobuf, index, &item);
            int raw_index = raw_include[indices[index]];
            mu_[raw_index] = 2.0 * item.af_;
            geno_items_[raw_index] = std::move(item);
        }
    };
    geno_->loop_double(extracted, 128, true, true, true, true, {callback}, false);
    loaded_ = true;
}
