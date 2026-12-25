#include "infra/numeric_backend.h"

#include "analysis/cojo/COJO.h"

#include "analysis/stat/Distributions.h"
#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <ostream>
#include <string>
#include <vector>

void cojo::partition_given(const std::vector<std::string>& requested_snps,
                           const std::vector<std::string>& snp_names, const std::vector<int>& include,
                           std::vector<int>& given, std::vector<int>& remaining) {
    std::map<std::string, int> requested;
    given.clear();
    remaining.clear();
    for (size_t i = 0; i < requested_snps.size(); i++) requested.insert({requested_snps[i], i});
    for (size_t i = 0; i < include.size(); i++) {
        if (requested.find(snp_names[include[i]]) != requested.end()) given.push_back(i);
        else remaining.push_back(i);
    }
}

void cojo::write_given(std::ostream& out, const std::vector<GivenRecord>& records) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << std::endl;
    for (const GivenRecord& record : records) {
        out << record.chr_ << "\t" << record.snp_ << "\t" << record.bp_ << "\t" << record.ref_a_ << "\t"
            << record.freq_ << "\t" << record.beta_ << "\t" << record.se_ << "\t" << record.pval_ << std::endl;
    }
}

void cojo::write_conditional(std::ostream& out, const std::vector<ConditionalRecord>& records,
                             bool gc_adjusted, double p_threshold) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << (gc_adjusted ? "_GC" : "")
        << "\tn\tfreq_geno\tbC\tbC_se\tpC" << (gc_adjusted ? "_GC" : "") << std::endl;
    const bool write_all = p_threshold < 0;
    for (const ConditionalRecord& record : records) {
        if (!write_all && !(record.conditional_p_ < p_threshold)) continue;
        out << record.chr_ << "\t" << record.snp_ << "\t" << record.bp_ << "\t" << record.ref_a_ << "\t"
            << record.freq_ << "\t" << record.beta_ << "\t" << record.se_ << "\t" << record.pval_ << "\t"
            << record.sample_size_ << "\t" << record.freq_geno_ << "\t";
        if (write_all && record.conditional_p_ > 1.5) out << "NA\tNA\tNA" << std::endl;
        else out << record.conditional_beta_ << "\t" << record.conditional_se_ << "\t" << record.conditional_p_ << std::endl;
    }
}

void cojo::write_joint(std::ostream& out, const std::vector<JointRecord>& records, bool gc_adjusted) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << (gc_adjusted ? "_GC" : "")
        << "\tn\tfreq_geno\tbJ\tbJ_se\tpJ" << (gc_adjusted ? "_GC" : "") << "\tLD_r" << std::endl;
    for (size_t i = 0; i < records.size(); i++) {
        const JointRecord& record = records[i];
        out << record.chr_ << "\t" << record.snp_ << "\t" << record.bp_ << "\t" << record.ref_a_ << "\t"
            << record.freq_ << "\t" << record.beta_ << "\t" << record.se_ << "\t" << record.pval_ << "\t"
            << record.sample_size_ << "\t" << record.freq_geno_ << "\t" << record.joint_beta_ << "\t" << record.joint_se_ << "\t"
            << record.joint_p_ << "\t";
        if (i == records.size() - 1) out << 0 << std::endl;
        else out << record.next_ld_ << std::endl;
    }
}

template <typename Scalar>
void cojo::summary_moments(const Vector<Scalar>& frequency, const Vector<Scalar>& beta,
                           const Vector<Scalar>& beta_se, const Vector<Scalar>& original_n,
                           const Vector<Scalar>& genotype_variance, double phenotypic_variance,
                           bool actual_genotypes, Vector<Scalar>& computed_genotype_variance, Vector<Scalar>& nd) {
    if (actual_genotypes) {
        computed_genotype_variance = genotype_variance;
        nd = original_n;
    } else {
        computed_genotype_variance = 2.0 * frequency.array() * (1.0 - frequency.array());
        nd.resize(frequency.size());
        const int num_frequency = static_cast<int>(frequency.size());
        for (int i = 0; i < num_frequency; i++) {
            nd[i] = (phenotypic_variance - computed_genotype_variance[i] * beta[i] * beta[i]) /
                        (computed_genotype_variance[i] * beta_se[i] * beta_se[i]) +
                    1;
        }
    }
}

template <typename Scalar>
void cojo::write_ld(std::ostream& out, const std::vector<std::string>& names,
                    const Matrix<Scalar>& correlation) {
    out << "SNP\t";
    for (const std::string& name : names) out << name << "\t";
    out << std::endl;
    for (size_t i = 0; i < names.size(); i++) {
        out << names[i] << "\t";
        for (size_t j = 0; j < names.size(); j++) out << correlation(i, j) << "\t";
        out << std::endl;
    }
}

template <typename Scalar>
bool cojo::initialize_b(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                        Sparse<Scalar>& ld_matrix, Sparse<Scalar>& sample_size_weighted_ld, Sparse<Scalar>& inverse_ld,
                        Sparse<Scalar>& inverse_sample_size_weighted_ld, Vector<Scalar>& genotype_variance_sample_size) {
    const int num_samples = input.sample_count_;
    double ld_value = 0.0;
    Vector<Scalar> diag_b(indices.size());
    ld_matrix.resize(indices.size(), indices.size());
    sample_size_weighted_ld.resize(indices.size(), indices.size());
    genotype_variance_sample_size.resize(indices.size());
    const int num_indices = static_cast<int>(indices.size());
    for (int i = 0; i < num_indices; i++) {
        genotype_variance_sample_size[i] = input.genotype_variance_[indices[i]] * input.nd_[indices[i]];
        ld_matrix.startVec(i);
        sample_size_weighted_ld.startVec(i);
        ld_matrix.insertBack(i, i) = input.reference_genotype_variance_[indices[i]];
        sample_size_weighted_ld.insertBack(i, i) = genotype_variance_sample_size[i];
        diag_b[i] = input.reference_genotype_variance_[indices[i]];
        const Vector<Scalar> x_i = input.read_genotype_(indices[i]);
        for (int j = i + 1; j < num_indices; j++) {
            if (input.actual_genotypes_ ||
                (input.chromosomes_[input.include_[indices[i]]] == input.chromosomes_[input.include_[indices[j]]] &&
                 std::abs(input.positions_[input.include_[indices[i]]] - input.positions_[input.include_[indices[j]]]) < input.window_size_)) {
                const Vector<Scalar> x_j = input.read_genotype_(indices[j]);
                ld_value = x_i.dot(x_j) / static_cast<double>(num_samples);
                ld_matrix.insertBack(j, i) = ld_value;
                sample_size_weighted_ld.insertBack(j, i) = ld_value * std::min(input.nd_[indices[i]], input.nd_[indices[j]]) *
                                                           std::sqrt(input.genotype_variance_[indices[i]] * input.genotype_variance_[indices[j]] /
                                                                     (input.reference_genotype_variance_[indices[i]] * input.reference_genotype_variance_[indices[j]]));
            }
        }
    }
    ld_matrix.finalize();
    sample_size_weighted_ld.finalize();

    Eigen::SimplicialLDLT<Sparse<Scalar>> ld_decomposition(ld_matrix);
    if (ld_decomposition.vectorD().minCoeff() < 0 ||
        std::sqrt(ld_decomposition.vectorD().maxCoeff() / ld_decomposition.vectorD().minCoeff()) > 30) return false;
    inverse_ld.resize(indices.size(), indices.size());
    inverse_ld.setIdentity();
    inverse_ld = ld_decomposition.solve(inverse_ld).eval();
    if ((1 - Vector<Scalar>::Constant(indices.size(), 1).array() /
                 (diag_b.array() * inverse_ld.diagonal().array()))
            .maxCoeff() > input.collinear_) return false;
    Eigen::SimplicialLDLT<Sparse<Scalar>> sample_size_weighted_ld_decomposition(sample_size_weighted_ld);
    inverse_sample_size_weighted_ld.resize(indices.size(), indices.size());
    inverse_sample_size_weighted_ld.setIdentity();
    inverse_sample_size_weighted_ld = sample_size_weighted_ld_decomposition.solve(inverse_sample_size_weighted_ld).eval();
    return true;
}

template <typename Scalar>
void cojo::initialize_z(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                        Sparse<Scalar>& reference_ld, Sparse<Scalar>& sample_size_weighted_reference_ld) {
    const int num_samples = input.sample_count_;
    double ld_value = 0.0;
    reference_ld.resize(indices.size(), input.include_.size());
    sample_size_weighted_reference_ld.resize(indices.size(), input.include_.size());
    const int num_include_snps = static_cast<int>(input.include_.size());
    const int num_indices = static_cast<int>(indices.size());
    for (int j = 0; j < num_include_snps; j++) {
        reference_ld.startVec(j);
        sample_size_weighted_reference_ld.startVec(j);
        const Vector<Scalar> x_j = input.read_genotype_(j);
        for (int i = 0; i < num_indices; i++) {
            if (input.actual_genotypes_ ||
                (indices[i] != j &&
                 input.chromosomes_[input.include_[indices[i]]] == input.chromosomes_[input.include_[j]] &&
                 std::abs(input.positions_[input.include_[indices[i]]] - input.positions_[input.include_[j]]) < input.window_size_)) {
                const Vector<Scalar> x_i = input.read_genotype_(indices[i]);
                ld_value = x_j.dot(x_i) / static_cast<double>(num_samples);
                reference_ld.insertBack(i, j) = ld_value;
                sample_size_weighted_reference_ld.insertBack(i, j) = ld_value * std::min(input.nd_[indices[i]], input.nd_[j]) *
                                                                     std::sqrt(input.genotype_variance_[indices[i]] * input.genotype_variance_[j] /
                                                                               (input.reference_genotype_variance_[indices[i]] * input.reference_genotype_variance_[j]));
            }
        }
    }
    reference_ld.finalize();
    sample_size_weighted_reference_ld.finalize();
}

template <typename Scalar>
bool cojo::insert_b_and_z(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                          int insert_index, SparseInsertionState<Scalar>& state) {
    const int num_samples = input.sample_count_;
    double ld_value = 0.0;
    std::vector<int> ix(indices);
    ix.push_back(insert_index);
    std::stable_sort(ix.begin(), ix.end());
    Sparse<Scalar> ld_matrix_buffer(state.ld_matrix_), sample_size_weighted_ld_buffer(state.sample_size_weighted_ld_);
    Sparse<Scalar> inverse_ld_buffer(state.inverse_ld_);
    state.ld_matrix_.resize(ix.size(), ix.size());
    state.sample_size_weighted_ld_.resize(ix.size(), ix.size());
    bool get_insert_col = false, get_insert_row = false;
    Vector<Scalar> diag_b(ix.size());
    Vector<Scalar> x_i(input.sample_count_), x_j(input.sample_count_);
    const int num_ix = static_cast<int>(ix.size());
    for (int j = 0; j < num_ix; j++) {
        state.ld_matrix_.startVec(j);
        state.sample_size_weighted_ld_.startVec(j);
        state.ld_matrix_.insertBack(j, j) = input.reference_genotype_variance_[ix[j]];
        state.sample_size_weighted_ld_.insertBack(j, j) = input.genotype_variance_[ix[j]] * input.nd_[ix[j]];
        diag_b[j] = input.reference_genotype_variance_[ix[j]];
        if (insert_index == ix[j]) get_insert_col = true;
        get_insert_row = get_insert_col;
        x_j = input.read_genotype_(ix[j]);
        for (int i = j + 1; i < num_ix; i++) {
            if (insert_index == ix[i]) get_insert_row = true;
            if (insert_index == ix[j] || insert_index == ix[i]) {
                if (input.actual_genotypes_ ||
                    (input.chromosomes_[input.include_[ix[i]]] == input.chromosomes_[input.include_[ix[j]]] &&
                     std::abs(input.positions_[input.include_[ix[i]]] - input.positions_[input.include_[ix[j]]]) < input.window_size_)) {
                    x_i = input.read_genotype_(ix[i]);
                    ld_value = x_i.dot(x_j) / static_cast<double>(num_samples);
                    state.ld_matrix_.insertBack(i, j) = ld_value;
                    state.sample_size_weighted_ld_.insertBack(i, j) = ld_value * std::min(input.nd_[ix[i]], input.nd_[ix[j]]) *
                                                                      std::sqrt(input.genotype_variance_[ix[i]] * input.genotype_variance_[ix[j]] /
                                                                                (input.reference_genotype_variance_[ix[i]] * input.reference_genotype_variance_[ix[j]]));
                }
            } else {
                if (ld_matrix_buffer.coeff(i - get_insert_row, j - get_insert_col) != 0) {
                    state.ld_matrix_.insertBack(i, j) = ld_matrix_buffer.coeff(i - get_insert_row, j - get_insert_col);
                    state.sample_size_weighted_ld_.insertBack(i, j) = sample_size_weighted_ld_buffer.coeff(i - get_insert_row, j - get_insert_col);
                }
            }
        }
    }
    state.ld_matrix_.finalize();
    state.sample_size_weighted_ld_.finalize();
    Eigen::SimplicialLDLT<Sparse<Scalar>> ld_decomposition(state.ld_matrix_);
    state.inverse_ld_.resize(ix.size(), ix.size());
    state.inverse_ld_.setIdentity();
    state.inverse_ld_ = ld_decomposition.solve(state.inverse_ld_).eval();
    if (ld_decomposition.vectorD().minCoeff() < 0 ||
        std::sqrt(ld_decomposition.vectorD().maxCoeff() / ld_decomposition.vectorD().minCoeff()) > 30 ||
        (1 - Vector<Scalar>::Constant(ix.size(), 1).array() /
                 (diag_b.array() * state.inverse_ld_.diagonal().array()))
                .maxCoeff() > input.collinear_) {
        state.collinear_removals_++;
        state.ld_matrix_ = ld_matrix_buffer;
        state.sample_size_weighted_ld_ = sample_size_weighted_ld_buffer;
        state.inverse_ld_ = inverse_ld_buffer;
        return false;
    }
    Eigen::SimplicialLDLT<Sparse<Scalar>> sample_size_weighted_ld_decomposition(state.sample_size_weighted_ld_);
    state.inverse_sample_size_weighted_ld_.resize(ix.size(), ix.size());
    state.inverse_sample_size_weighted_ld_.setIdentity();
    state.inverse_sample_size_weighted_ld_ = sample_size_weighted_ld_decomposition.solve(state.inverse_sample_size_weighted_ld_).eval();
    state.genotype_variance_sample_size_.resize(ix.size());
    for (int j = 0; j < num_ix; j++) {
        state.genotype_variance_sample_size_[j] = input.genotype_variance_[ix[j]] * input.nd_[ix[j]];
    }

    if (state.sample_size_weighted_reference_ld_.cols() < 1) return true;
    Sparse<Scalar> reference_ld_buffer(state.reference_ld_), sample_size_weighted_reference_ld_buffer(state.sample_size_weighted_reference_ld_);
    state.reference_ld_.resize(ix.size(), input.include_.size());
    state.sample_size_weighted_reference_ld_.resize(ix.size(), input.include_.size());
    const int num_include_snps = static_cast<int>(input.include_.size());
    x_i = input.read_genotype_(insert_index);
    for (int j = 0; j < num_include_snps; j++) {
        state.reference_ld_.startVec(j);
        state.sample_size_weighted_reference_ld_.startVec(j);
        get_insert_row = false;
        for (int i = 0; i < num_ix; i++) {
            if (insert_index == ix[i]) {
                if (input.actual_genotypes_ ||
                    (ix[i] != j &&
                     input.chromosomes_[input.include_[ix[i]]] == input.chromosomes_[input.include_[j]] &&
                     std::abs(input.positions_[input.include_[ix[i]]] - input.positions_[input.include_[j]]) < input.window_size_)) {
                    x_j = input.read_genotype_(j);
                    ld_value = x_j.dot(x_i) / static_cast<double>(num_samples);
                    state.reference_ld_.insertBack(i, j) = ld_value;
                    state.sample_size_weighted_reference_ld_.insertBack(i, j) = ld_value * std::min(input.nd_[ix[i]], input.nd_[j]) *
                                                                                std::sqrt(input.genotype_variance_[ix[i]] * input.genotype_variance_[j] /
                                                                                          (input.reference_genotype_variance_[ix[i]] * input.reference_genotype_variance_[j]));
                }
                get_insert_row = true;
            } else {
                if (reference_ld_buffer.coeff(i - get_insert_row, j) != 0) {
                    state.reference_ld_.insertBack(i, j) = reference_ld_buffer.coeff(i - get_insert_row, j);
                    state.sample_size_weighted_reference_ld_.insertBack(i, j) = sample_size_weighted_reference_ld_buffer.coeff(i - get_insert_row, j);
                }
            }
        }
    }
    state.reference_ld_.finalize();
    state.sample_size_weighted_reference_ld_.finalize();
    return true;
}

template <typename Scalar>
void cojo::erase_b_and_z(const SparseInput<Scalar>& input, const std::vector<int>& selected_indices,
                         int erase_index, SparseErasureState<Scalar>& state) {
    Sparse<Scalar> ld_matrix_buffer(state.ld_matrix_), sample_size_weighted_ld_buffer(state.sample_size_weighted_ld_);
    state.ld_matrix_.resize(selected_indices.size() - 1, selected_indices.size() - 1);
    state.sample_size_weighted_ld_.resize(selected_indices.size() - 1, selected_indices.size() - 1);
    state.genotype_variance_sample_size_.resize(selected_indices.size() - 1);
    bool get_insert_col = false, get_insert_row = false;
    const int num_selected = static_cast<int>(selected_indices.size());
    const int num_include_snps = static_cast<int>(input.include_.size());
    for (int j = 0; j < num_selected; j++) {
        if (erase_index == selected_indices[j]) {
            get_insert_col = true;
            continue;
        }
        state.ld_matrix_.startVec(j - get_insert_col);
        state.sample_size_weighted_ld_.startVec(j - get_insert_col);
        state.genotype_variance_sample_size_[j - get_insert_col] = input.genotype_variance_[selected_indices[j]] * input.nd_[selected_indices[j]];
        get_insert_row = get_insert_col;
        for (int i = j; i < num_selected; i++) {
            if (erase_index == selected_indices[i]) {
                get_insert_row = true;
                continue;
            }
            if (ld_matrix_buffer.coeff(i, j) != 0) {
                state.ld_matrix_.insertBack(i - get_insert_row, j - get_insert_col) = ld_matrix_buffer.coeff(i, j);
                state.sample_size_weighted_ld_.insertBack(i - get_insert_row, j - get_insert_col) = sample_size_weighted_ld_buffer.coeff(i, j);
            }
        }
    }
    state.ld_matrix_.finalize();
    state.sample_size_weighted_ld_.finalize();

    if (state.sample_size_weighted_reference_ld_.cols() < 1) return;

    state.inverse_ld_.resize(selected_indices.size() - 1, selected_indices.size() - 1);
    state.inverse_ld_.setIdentity();
    state.inverse_sample_size_weighted_ld_.resize(selected_indices.size() - 1, selected_indices.size() - 1);
    state.inverse_sample_size_weighted_ld_.setIdentity();
    if (selected_indices.size() > 1) {
        Eigen::SimplicialLDLT<Sparse<Scalar>> ld_decomposition(state.ld_matrix_);
        state.inverse_ld_ = ld_decomposition.solve(state.inverse_ld_).eval();
        Eigen::SimplicialLDLT<Sparse<Scalar>> sample_size_weighted_ld_decomposition(state.sample_size_weighted_ld_);
        state.inverse_sample_size_weighted_ld_ = sample_size_weighted_ld_decomposition.solve(state.inverse_sample_size_weighted_ld_).eval();
    }

    if (selected_indices.size() > 1) {
        Sparse<Scalar> reference_ld_buffer(state.reference_ld_), sample_size_weighted_reference_ld_buffer(state.sample_size_weighted_reference_ld_);
        state.reference_ld_.resize(selected_indices.size() - 1, input.include_.size());
        state.sample_size_weighted_reference_ld_.resize(selected_indices.size() - 1, input.include_.size());
        for (int j = 0; j < num_include_snps; j++) {
            state.reference_ld_.startVec(j);
            state.sample_size_weighted_reference_ld_.startVec(j);
            get_insert_row = false;
            for (int i = 0; i < num_selected; i++) {
                if (erase_index == selected_indices[i]) {
                    get_insert_row = true;
                    continue;
                }
                if (reference_ld_buffer.coeff(i, j) != 0) {
                    state.reference_ld_.insertBack(i - get_insert_row, j) = reference_ld_buffer.coeff(i, j);
                    state.sample_size_weighted_reference_ld_.insertBack(i - get_insert_row, j) = sample_size_weighted_reference_ld_buffer.coeff(i, j);
                }
            }
        }
    } else {
        state.reference_ld_.resize(0, 0);
        state.sample_size_weighted_reference_ld_.resize(0, 0);
    }
    state.reference_ld_.finalize();
    state.sample_size_weighted_reference_ld_.finalize();
}

template <typename Scalar>
cojo::Matrix<Scalar> cojo::ld_correlation(const Sparse<Scalar>& ld_matrix, const Vector<Scalar>& reference_genotype_variance,
                                          const std::vector<int>& indices) {
    Vector<Scalar> sd(indices.size());
    const int num_indices = static_cast<int>(indices.size());
    for (int i = 0; i < num_indices; i++) sd[i] = std::sqrt(reference_genotype_variance[indices[i]]);
    Matrix<Scalar> correlation(indices.size(), indices.size());
    for (int j = 0; j < num_indices; j++) {
        correlation(j, j) = 1.0;
        for (int i = j + 1; i < num_indices; i++) {
            correlation(i, j) = correlation(j, i) = ld_matrix.coeff(i, j) / sd[i] / sd[j];
        }
    }
    return correlation;
}

template <typename Scalar>
double cojo::residual_variance(const Input<Scalar>& input, const std::vector<int>& selected,
                               const Vector<Scalar>& joint_effects, const Vector<Scalar>& marginal_effects) {
    double variance = 0.0;
    const int num_snp = joint_effects.size();
    std::vector<double> sample_sizes(num_snp);
    for (int k = 0; k < num_snp; k++) {
        sample_sizes[k] = input.nd_[selected[k]];
        variance += input.genotype_variance_sample_size_[k] * joint_effects[k] * marginal_effects[k];
    }
    const double median_sample_size = stat_lib::median(sample_sizes);
    if (median_sample_size - num_snp < 1) {
        LOGGER.e(0, "no degree of freedom is left for the residues. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    variance = ((median_sample_size - 1) * input.phenotypic_variance_ - variance) / (median_sample_size - num_snp);
    if (variance <= 0.0) {
        LOGGER.e(0, "residual variance is out of boundary. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    return variance;
}

template <typename Scalar>
void cojo::joint(const Input<Scalar>& input, const std::vector<int>& indices,
                 Vector<Scalar>& effects, Vector<Scalar>& standard_errors, Vector<Scalar>& pvalues) {
    if (input.sample_size_weighted_ld_.cols() < 1) {
        if (!input.initialize_b_(indices)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the cojo select command to remove one of each pair of highly correlated SNPs.");
        }
    }

    const int num_snp = indices.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(num_snp);
    for (int i = 0; i < num_snp; i++) marginal[i] = input.beta_[indices[i]];
    effects.resize(num_snp);
    standard_errors.resize(num_snp);
    pvalues.resize(num_snp);
    // Only the selected SNPs take part in the product: Eigen reads the dense
    // right-hand side up to the diagonal's length, so a longer variance vector
    // would read past marginal.
    effects = input.inverse_sample_size_weighted_ld_ * input.genotype_variance_sample_size_.head(num_snp).asDiagonal() * marginal;
    standard_errors = input.inverse_sample_size_weighted_ld_.diagonal();
    pvalues = Vector<Scalar>::Ones(num_snp);
    if (input.actual_genotypes_) input.residual_variance_ = residual_variance(input, indices, effects, marginal);
    standard_errors *= input.residual_variance_;
    for (int i = 0; i < num_snp; i++) {
        if (standard_errors[i] > 1.0e-30) {
            standard_errors[i] = std::sqrt(standard_errors[i]);
            chisq = effects[i] / standard_errors[i];
            if (input.gc_ > 0) pvalues[i] = distributions::chi_square_upper_sentinel(chisq * chisq / input.gc_, 1);
            else pvalues[i] = distributions::chi_square_upper_sentinel(chisq * chisq, 1);
        } else {
            effects[i] = 0.0;
            standard_errors[i] = 0.0;
        }
    }
}

template <typename Scalar>
void cojo::conditional(const Input<Scalar>& input, const std::vector<int>& selected,
                       const std::vector<int>& remaining, Vector<Scalar>& effects,
                       Vector<Scalar>& standard_errors, Vector<Scalar>& pvalues) {
    if (selected.size() < 1) LOGGER.e(0, "Warning, this should not happend");
    if (input.sample_size_weighted_ld_.cols() < 1) {
        if (!input.initialize_b_(selected)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the cojo select command to remove one of each pair of highly correlated SNPs.");
        }
    }
    if (input.sample_size_weighted_reference_ld_.cols() < 1) input.initialize_z_(selected);

    const int num_snp = selected.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(num_snp), marginal_se(num_snp);
    for (int i = 0; i < num_snp; i++) {
        marginal[i] = input.beta_[selected[i]];
        marginal_se[i] = input.beta_se_[selected[i]];
    }
    // Restrict the diagonal to the selected SNPs as in joint(): a longer
    // variance vector would make Eigen read past marginal.
    const Vector<Scalar> joint_effects = input.inverse_sample_size_weighted_ld_ * input.genotype_variance_sample_size_.head(num_snp).asDiagonal() * marginal;
    if (input.actual_genotypes_) input.residual_variance_ = residual_variance(input, selected, joint_effects, marginal);

    double diagonal_weight = 0.0;
    effects = Vector<Scalar>::Zero(remaining.size());
    standard_errors = Vector<Scalar>::Zero(remaining.size());
    pvalues = Vector<Scalar>::Constant(remaining.size(), 2.0);
    Vector<Scalar> weighted_reference_ld_inverse_product(num_snp), reference_ld_inverse_product(num_snp);
    const double cutoff = 1e-10 * input.phenotypic_variance_;
    const int num_remaining = static_cast<int>(remaining.size());
    for (int i = 0; i < num_remaining; i++) {
        const int j = remaining[i];
        diagonal_weight = input.genotype_variance_[j] * input.nd_[j];
        if (!stat_lib::nearly_equal(diagonal_weight, 0.0)) {
            weighted_reference_ld_inverse_product = input.sample_size_weighted_reference_ld_.col(j).transpose() * input.inverse_sample_size_weighted_ld_;
            reference_ld_inverse_product = input.reference_ld_.col(j).transpose() * input.inverse_ld_;
            if (input.reference_ld_.col(j).dot(reference_ld_inverse_product) / input.reference_genotype_variance_[j] < input.collinear_) {
                effects[i] = input.beta_[j] - weighted_reference_ld_inverse_product.cwiseProduct(input.genotype_variance_sample_size_.head(num_snp)).dot(marginal) / diagonal_weight;
                standard_errors[i] = 1 / diagonal_weight;
            }
        }
        if (input.actual_genotypes_) {
            standard_errors[i] *= input.residual_variance_ - (diagonal_weight * effects[i] * input.beta_[j]) / (input.nd_[j] - num_snp - 1);
        } else {
            standard_errors[i] *= input.residual_variance_;
        }
        if (standard_errors[i] > cutoff) {
            standard_errors[i] = std::sqrt(standard_errors[i]);
            chisq = effects[i] / standard_errors[i];
            if (input.gc_ > 0) pvalues[i] = distributions::chi_square_upper_sentinel(chisq * chisq / input.gc_, 1);
            else pvalues[i] = distributions::chi_square_upper_sentinel(chisq * chisq, 1);
        }
    }
}

template <typename Scalar>
bool cojo::select_entry(const EntryState<Scalar>& state, double p_cutoff) {
    state.conditional_callback_(state.selected_, state.remaining_, state.effects_,
                                state.standard_errors_, state.pvalues_);
    std::vector<double> pvalue_buffer;
    pvalue_buffer.resize(state.pvalues_.size());
    std::vector<double> absolute_z_buf(state.pvalues_.size());
    const int num_pvalues = static_cast<int>(state.pvalues_.size());
    for (int i = 0; i < num_pvalues; i++) {
        pvalue_buffer[i] = state.pvalues_[i];
        absolute_z_buf[i] = std::abs(state.effects_[i] / state.standard_errors_[i]);
    }
    while (!pvalue_buffer.empty()) {
        int min_index = static_cast<int>(
            std::min_element(pvalue_buffer.begin(), pvalue_buffer.end()) - pvalue_buffer.begin());
        if (pvalue_buffer[min_index] == 0.0) {
            // Underflow can tie unequal signals at zero; only then use conditional strength.
            const int num_candidates = static_cast<int>(pvalue_buffer.size());
            for (int i = 0; i < num_candidates; i++) {
                if (pvalue_buffer[i] != 0.0 || std::isnan(absolute_z_buf[i])) continue;
                if (std::isnan(absolute_z_buf[min_index]) || absolute_z_buf[i] > absolute_z_buf[min_index]) min_index = i;
            }
        }
        if (pvalue_buffer[min_index] >= p_cutoff) return false;
        if (state.insert_callback_(state.selected_, state.remaining_[min_index])) {
            state.selected_.push_back(state.remaining_[min_index]);
            std::stable_sort(state.selected_.begin(), state.selected_.end());
            state.remaining_.erase(state.remaining_.begin() + min_index);
            return true;
        }
        pvalue_buffer.erase(pvalue_buffer.begin() + min_index);
        absolute_z_buf.erase(absolute_z_buf.begin() + min_index);
        state.remaining_.erase(state.remaining_.begin() + min_index);
    }
    return false;
}

template <typename Scalar>
void cojo::select_backward(const BackwardState<Scalar>& state, double p_cutoff) {
    std::vector<double> pvalue_buffer;
    while (!state.selected_.empty()) {
        state.joint_callback_(state.selected_, state.effects_, state.standard_errors_, state.pvalues_);
        pvalue_buffer.resize(state.pvalues_.size());
        const int num_pvalues = static_cast<int>(state.pvalues_.size());
        for (int i = 0; i < num_pvalues; i++) pvalue_buffer[i] = state.pvalues_[i];
        const int worst = static_cast<int>(
            std::max_element(pvalue_buffer.begin(), pvalue_buffer.end()) - pvalue_buffer.begin());
        if (state.pvalues_[worst] > p_cutoff) {
            state.removals_++;
            state.erase_callback_(state.selected_, state.selected_[worst]);
            state.selected_.erase(state.selected_.begin() + worst);
        } else break;
    }
}

template <typename Scalar>
void cojo::select_stepwise(const StepwiseState<Scalar>& state) {
    int i = 0;
    std::vector<double> chisq;

    for (i = 0; i < state.include_count_; i++) {
        state.remaining_.push_back(i);
    }

    const int num_remaining = static_cast<int>(state.remaining_.size());
    for (i = 0; i < num_remaining; i++) {
        chisq.push_back(state.marginal_chisq_[state.remaining_[i]]);
    }

    int max_chisq_index = static_cast<int>(
        std::max_element(chisq.begin(), chisq.end()) - chisq.begin());
    if (state.marginal_pvalues_[state.remaining_[max_chisq_index]] >= state.p_cutoff_) {
        return;
    } else {
        state.selected_.push_back(state.remaining_[max_chisq_index]);
    }

    state.remaining_.erase(state.remaining_.begin() + max_chisq_index);

    int prev_num = 0;
    int algorithm = state.algorithm_;
    if (algorithm == 0 && state.p_cutoff_ > 1e-3) {
        LOGGER << "Switched to perform a forward model selection because the significance level is too low..." << std::endl;
        algorithm = 1;
    }
    bool slct_only_contain_remain = true;
    while (!state.remaining_.empty()) {
        if (state.selected_.size() > 0) {
            slct_only_contain_remain = false;
            if (state.entry_callback_(state.selected_, state.remaining_, state.effects_,
                                      state.standard_errors_, state.pvalues_)) {
                if (algorithm == 0) {
                    state.backward_callback_(state.selected_, state.effects_,
                                             state.standard_errors_, state.pvalues_);
                }
            } else {
                break;
            }
        } else {
            chisq.clear();
            const int num_remaining_now = static_cast<int>(state.remaining_.size());
            for (i = 0; i < num_remaining_now; i++) {
                chisq.push_back(state.marginal_chisq_[state.remaining_[i]]);
            }
            int max_candidate_chisq_index = static_cast<int>(
                std::max_element(chisq.begin(), chisq.end()) - chisq.begin());
            if (state.marginal_pvalues_[state.remaining_[max_candidate_chisq_index]] >= state.p_cutoff_) {
                break;
            } else {
                state.selected_.push_back(state.remaining_[max_candidate_chisq_index]);
            }
            state.remaining_.erase(state.remaining_.begin() + max_candidate_chisq_index);
            slct_only_contain_remain = true;
        }
        if (!slct_only_contain_remain) {
            if (state.selected_.size() % 5 == 0 && state.selected_.size() > static_cast<size_t>(prev_num))
                LOGGER << state.selected_.size() << " associated SNPs have been selected." << std::endl;
            if (state.selected_.size() > static_cast<size_t>(prev_num)) prev_num = state.selected_.size();
            if (state.selected_.size() >= state.top_snps_) break;
        }
    }
    if (slct_only_contain_remain) {
        if (algorithm == 0) {
            state.backward_callback_(state.selected_, state.effects_,
                                     state.standard_errors_, state.pvalues_);
        } else {
            LOGGER.e(0, "Warning, this should not happend");
        }
    }

    if (state.p_cutoff_ > 1e-3) {
        LOGGER << "Performing backward elimination..." << std::endl;
        state.backward_callback_(state.selected_, state.effects_,
                                 state.standard_errors_, state.pvalues_);
    }
    LOGGER << "Finally, " << state.selected_.size() << " associated SNPs are selected." << std::endl;
}

template void cojo::summary_moments<float>(const Vector<float>&, const Vector<float>&,
                                           const Vector<float>&, const Vector<float>&, const Vector<float>&, double, bool,
                                           Vector<float>&, Vector<float>&);
template void cojo::summary_moments<double>(const Vector<double>&, const Vector<double>&,
                                            const Vector<double>&, const Vector<double>&, const Vector<double>&, double, bool,
                                            Vector<double>&, Vector<double>&);
template bool cojo::initialize_b<float>(const SparseInput<float>&, const std::vector<int>&,
                                        Sparse<float>&, Sparse<float>&, Sparse<float>&, Sparse<float>&, Vector<float>&);
template bool cojo::initialize_b<double>(const SparseInput<double>&, const std::vector<int>&,
                                         Sparse<double>&, Sparse<double>&, Sparse<double>&, Sparse<double>&, Vector<double>&);
template void cojo::initialize_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                        Sparse<float>&, Sparse<float>&);
template void cojo::initialize_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                         Sparse<double>&, Sparse<double>&);
template bool cojo::insert_b_and_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                          int, SparseInsertionState<float>&);
template bool cojo::insert_b_and_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                           int, SparseInsertionState<double>&);
template void cojo::erase_b_and_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                         int, SparseErasureState<float>&);
template void cojo::erase_b_and_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                          int, SparseErasureState<double>&);
template cojo::Matrix<float> cojo::ld_correlation<float>(const Sparse<float>&, const Vector<float>&,
                                                         const std::vector<int>&);
template cojo::Matrix<double> cojo::ld_correlation<double>(const Sparse<double>&, const Vector<double>&,
                                                           const std::vector<int>&);
template double cojo::residual_variance<float>(const Input<float>&, const std::vector<int>&,
                                               const Vector<float>&, const Vector<float>&);
template double cojo::residual_variance<double>(const Input<double>&, const std::vector<int>&,
                                                const Vector<double>&, const Vector<double>&);
template void cojo::joint<float>(const Input<float>&, const std::vector<int>&,
                                 Vector<float>&, Vector<float>&, Vector<float>&);
template void cojo::joint<double>(const Input<double>&, const std::vector<int>&,
                                  Vector<double>&, Vector<double>&, Vector<double>&);
template void cojo::conditional<float>(const Input<float>&, const std::vector<int>&,
                                       const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&);
template void cojo::conditional<double>(const Input<double>&, const std::vector<int>&,
                                        const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&);
template bool cojo::select_entry<float>(const EntryState<float>&, double);
template bool cojo::select_entry<double>(const EntryState<double>&, double);
template void cojo::select_backward<float>(const BackwardState<float>&, double);
template void cojo::select_backward<double>(const BackwardState<double>&, double);
template void cojo::select_stepwise<float>(const StepwiseState<float>&);
template void cojo::select_stepwise<double>(const StepwiseState<double>&);
template void cojo::write_ld<float>(std::ostream&, const std::vector<std::string>&,
                                    const Matrix<float>&);
template void cojo::write_ld<double>(std::ostream&, const std::vector<std::string>&,
                                     const Matrix<double>&);
