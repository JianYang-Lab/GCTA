#pragma once

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <iosfwd>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cojo {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
using Initialize = std::function<bool(const std::vector<int>&)>;

void partition_given(const std::vector<std::string>& requested_snps,
                     const std::vector<std::string>& snp_names, const std::vector<int>& include,
                     std::vector<int>& given, std::vector<int>& remaining);

struct GivenRecord {
    int chr_;
    std::string snp_;
    int bp_;
    std::string ref_a_;
    double freq_;
    double beta_;
    double se_;
    double pval_;
};

void write_given(std::ostream& out, const std::vector<GivenRecord>& records);

struct ConditionalRecord {
    int chr_;
    std::string snp_;
    int bp_;
    std::string ref_a_;
    double freq_;
    double beta_;
    double se_;
    double pval_;
    double sample_size_;
    double freq_geno_;
    double conditional_beta_;
    double conditional_se_;
    double conditional_p_;
};

void write_conditional(std::ostream& out, const std::vector<ConditionalRecord>& records,
                       bool gc_adjusted, double p_threshold);

struct JointRecord {
    int chr_;
    std::string snp_;
    int bp_;
    std::string ref_a_;
    double freq_;
    double beta_;
    double se_;
    double pval_;
    double sample_size_;
    double freq_geno_;
    double joint_beta_;
    double joint_se_;
    double joint_p_;
    double next_ld_;
};

void write_joint(std::ostream& out, const std::vector<JointRecord>& records, bool gc_adjusted);

template <typename Scalar>
void summary_moments(const Vector<Scalar>& frequency, const Vector<Scalar>& beta,
                     const Vector<Scalar>& beta_se, const Vector<Scalar>& original_n,
                     const Vector<Scalar>& genotype_variance, double phenotypic_variance,
                     bool actual_genotypes, Vector<Scalar>& computed_genotype_variance, Vector<Scalar>& nd);

template <typename Scalar>
void write_ld(std::ostream& out, const std::vector<std::string>& names,
              const Matrix<Scalar>& correlation);

template <typename Scalar>
struct Input {
    const Vector<Scalar>& beta_;
    const Vector<Scalar>& beta_se_;
    const Vector<Scalar>& genotype_variance_sample_size_;
    const Vector<Scalar>& nd_;
    const Vector<Scalar>& genotype_variance_;
    const Vector<Scalar>& reference_genotype_variance_;
    const Sparse<Scalar>& sample_size_weighted_ld_;
    const Sparse<Scalar>& inverse_sample_size_weighted_ld_;
    const Sparse<Scalar>& inverse_ld_;
    const Sparse<Scalar>& sample_size_weighted_reference_ld_;
    const Sparse<Scalar>& reference_ld_;
    double& residual_variance_;
    double phenotypic_variance_;
    double collinear_;
    double gc_;
    bool actual_genotypes_;
    const Initialize& initialize_b_;
    const Initialize& initialize_z_;
};

template <typename Scalar>
using GenotypeReader = std::function<Vector<Scalar>(int)>;

constexpr std::size_t GENOTYPE_CACHE_BUDGET_BYTES = 256 * 1024 * 1024;

// The LD loops ask for the same SNP once per partner, so a FIFO cache turns the
// repeated decodes into copies. The access pattern is sequential, which makes
// evicting the oldest entry sufficient. The mutex covers the OpenMP-parallel
// SBLUP LD loop, whose threads share the reader.
template <typename Scalar>
class GenotypeCache {
  public:
    GenotypeCache(const GenotypeReader<Scalar>& reader, int sample_count,
                  std::size_t budget_bytes = GENOTYPE_CACHE_BUDGET_BYTES)
        : reader_(reader),
          capacity_(capacity_for(sample_count, budget_bytes)) {
    }

    Vector<Scalar> read(int index) {
        std::lock_guard<std::mutex> lock(mutex_);
        const auto entry = entries_.find(index);
        if (entry != entries_.end()) return entry->second;
        Vector<Scalar> values = reader_(index);
        if (entries_.size() >= capacity_) {
            entries_.erase(order_.front());
            order_.pop_front();
        }
        order_.push_back(index);
        const auto inserted = entries_.emplace(index, std::move(values));
        return inserted.first->second;
    }

    // A reader that goes through this cache, for the inputs that take one.
    GenotypeReader<Scalar> reader() {
        return [this](int index) { return read(index); };
    }

  private:
    static std::size_t capacity_for(int sample_count, std::size_t budget_bytes) {
        const std::size_t bytes_per_vector =
            std::max<std::size_t>(1, static_cast<std::size_t>(sample_count) * sizeof(Scalar));
        const std::size_t capacity = budget_bytes / bytes_per_vector;
        return capacity < 1 ? 1 : capacity;
    }

    GenotypeReader<Scalar> reader_;
    std::size_t capacity_;
    std::unordered_map<int, Vector<Scalar>> entries_;
    std::deque<int> order_;
    std::mutex mutex_;
};

template <typename Scalar>
struct SparseInput {
    const Vector<Scalar>& nd_;
    const Vector<Scalar>& genotype_variance_;
    const Vector<Scalar>& reference_genotype_variance_;
    const std::vector<int>& include_;
    const std::vector<int>& chromosomes_;
    const std::vector<int>& positions_;
    int sample_count_;
    int window_size_;
    bool actual_genotypes_;
    double collinear_;
    const GenotypeReader<Scalar>& read_genotype_;
};

template <typename Scalar>
bool initialize_b(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                  Sparse<Scalar>& ld_matrix, Sparse<Scalar>& sample_size_weighted_ld, Sparse<Scalar>& inverse_ld,
                  Sparse<Scalar>& inverse_sample_size_weighted_ld, Vector<Scalar>& genotype_variance_sample_size);

template <typename Scalar>
void initialize_z(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                  Sparse<Scalar>& reference_ld, Sparse<Scalar>& sample_size_weighted_reference_ld);

template <typename Scalar>
struct SparseInsertionState {
    Sparse<Scalar>& ld_matrix_;
    Sparse<Scalar>& sample_size_weighted_ld_;
    Sparse<Scalar>& inverse_ld_;
    Sparse<Scalar>& inverse_sample_size_weighted_ld_;
    Vector<Scalar>& genotype_variance_sample_size_;
    Sparse<Scalar>& reference_ld_;
    Sparse<Scalar>& sample_size_weighted_reference_ld_;
    int& collinear_removals_;
};

template <typename Scalar>
bool insert_b_and_z(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                    int insert_index, SparseInsertionState<Scalar>& state);

template <typename Scalar>
struct SparseErasureState {
    Sparse<Scalar>& ld_matrix_;
    Sparse<Scalar>& sample_size_weighted_ld_;
    Sparse<Scalar>& inverse_ld_;
    Sparse<Scalar>& inverse_sample_size_weighted_ld_;
    Vector<Scalar>& genotype_variance_sample_size_;
    Sparse<Scalar>& reference_ld_;
    Sparse<Scalar>& sample_size_weighted_reference_ld_;
};

template <typename Scalar>
void erase_b_and_z(const SparseInput<Scalar>& input, const std::vector<int>& selected_indices,
                   int erase_index, SparseErasureState<Scalar>& state);

template <typename Scalar>
Matrix<Scalar> ld_correlation(const Sparse<Scalar>& ld_matrix, const Vector<Scalar>& reference_genotype_variance,
                              const std::vector<int>& indices);

template <typename Scalar>
double residual_variance(const Input<Scalar>& input, const std::vector<int>& selected,
                         const Vector<Scalar>& joint_effects, const Vector<Scalar>& marginal_effects);

template <typename Scalar>
void joint(const Input<Scalar>& input, const std::vector<int>& indices,
           Vector<Scalar>& effects, Vector<Scalar>& standard_errors, Vector<Scalar>& pvalues);

template <typename Scalar>
void conditional(const Input<Scalar>& input, const std::vector<int>& selected,
                 const std::vector<int>& remaining, Vector<Scalar>& effects,
                 Vector<Scalar>& standard_errors, Vector<Scalar>& pvalues);

template <typename Scalar>
using EntryConditional = std::function<void(const std::vector<int>&, const std::vector<int>&,
                                            Vector<Scalar>&, Vector<Scalar>&, Vector<Scalar>&)>;

template <typename Scalar>
using EntryInsert = std::function<bool(const std::vector<int>&, int)>;

template <typename Scalar>
struct EntryState {
    std::vector<int>& selected_;
    std::vector<int>& remaining_;
    Vector<Scalar>& effects_;
    Vector<Scalar>& standard_errors_;
    Vector<Scalar>& pvalues_;
    const EntryConditional<Scalar>& conditional_callback_;
    const EntryInsert<Scalar>& insert_callback_;
};

template <typename Scalar>
bool select_entry(const EntryState<Scalar>& state, double p_cutoff);

template <typename Scalar>
using BackwardJoint = std::function<void(const std::vector<int>&, Vector<Scalar>&,
                                         Vector<Scalar>&, Vector<Scalar>&)>;

template <typename Scalar>
using BackwardErase = std::function<void(const std::vector<int>&, int)>;

template <typename Scalar>
struct BackwardState {
    std::vector<int>& selected_;
    Vector<Scalar>& effects_;
    Vector<Scalar>& standard_errors_;
    Vector<Scalar>& pvalues_;
    int& removals_;
    const BackwardJoint<Scalar>& joint_callback_;
    const BackwardErase<Scalar>& erase_callback_;
};

template <typename Scalar>
void select_backward(const BackwardState<Scalar>& state, double p_cutoff);

template <typename Scalar>
using StepwiseEntry = std::function<bool(std::vector<int>&, std::vector<int>&,
                                         Vector<Scalar>&, Vector<Scalar>&, Vector<Scalar>&)>;

template <typename Scalar>
using StepwiseBackward = std::function<void(std::vector<int>&, Vector<Scalar>&,
                                            Vector<Scalar>&, Vector<Scalar>&)>;

template <typename Scalar>
struct StepwiseState {
    std::vector<int>& selected_;
    std::vector<int>& remaining_;
    Vector<Scalar>& effects_;
    Vector<Scalar>& standard_errors_;
    Vector<Scalar>& pvalues_;
    const Vector<Scalar>& marginal_chisq_;
    const Vector<Scalar>& marginal_pvalues_;
    int include_count_;
    double p_cutoff_;
    int algorithm_;
    uint64_t top_snps_;
    const StepwiseEntry<Scalar>& entry_callback_;
    const StepwiseBackward<Scalar>& backward_callback_;
};

template <typename Scalar>
void select_stepwise(const StepwiseState<Scalar>& state);

extern template void summary_moments<float>(const Vector<float>&, const Vector<float>&,
                                            const Vector<float>&, const Vector<float>&, const Vector<float>&, double, bool,
                                            Vector<float>&, Vector<float>&);
extern template void summary_moments<double>(const Vector<double>&, const Vector<double>&,
                                             const Vector<double>&, const Vector<double>&, const Vector<double>&, double, bool,
                                             Vector<double>&, Vector<double>&);
extern template bool initialize_b<float>(const SparseInput<float>&, const std::vector<int>&,
                                         Sparse<float>&, Sparse<float>&, Sparse<float>&, Sparse<float>&, Vector<float>&);
extern template bool initialize_b<double>(const SparseInput<double>&, const std::vector<int>&,
                                          Sparse<double>&, Sparse<double>&, Sparse<double>&, Sparse<double>&, Vector<double>&);
extern template void initialize_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                         Sparse<float>&, Sparse<float>&);
extern template void initialize_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                          Sparse<double>&, Sparse<double>&);
extern template bool insert_b_and_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                           int, SparseInsertionState<float>&);
extern template bool insert_b_and_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                            int, SparseInsertionState<double>&);
extern template void erase_b_and_z<float>(const SparseInput<float>&, const std::vector<int>&,
                                          int, SparseErasureState<float>&);
extern template void erase_b_and_z<double>(const SparseInput<double>&, const std::vector<int>&,
                                           int, SparseErasureState<double>&);
extern template Matrix<float> ld_correlation<float>(const Sparse<float>&, const Vector<float>&,
                                                    const std::vector<int>&);
extern template Matrix<double> ld_correlation<double>(const Sparse<double>&, const Vector<double>&,
                                                      const std::vector<int>&);
extern template double residual_variance<float>(const Input<float>&, const std::vector<int>&,
                                                const Vector<float>&, const Vector<float>&);
extern template double residual_variance<double>(const Input<double>&, const std::vector<int>&,
                                                 const Vector<double>&, const Vector<double>&);
extern template void joint<float>(const Input<float>&, const std::vector<int>&,
                                  Vector<float>&, Vector<float>&, Vector<float>&);
extern template void joint<double>(const Input<double>&, const std::vector<int>&,
                                   Vector<double>&, Vector<double>&, Vector<double>&);
extern template void conditional<float>(const Input<float>&, const std::vector<int>&,
                                        const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&);
extern template void conditional<double>(const Input<double>&, const std::vector<int>&,
                                         const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&);
extern template bool select_entry<float>(const EntryState<float>&, double);
extern template bool select_entry<double>(const EntryState<double>&, double);
extern template void select_backward<float>(const BackwardState<float>&, double);
extern template void select_backward<double>(const BackwardState<double>&, double);
extern template void select_stepwise<float>(const StepwiseState<float>&);
extern template void select_stepwise<double>(const StepwiseState<double>&);
extern template void write_ld<float>(std::ostream&, const std::vector<std::string>&,
                                     const Matrix<float>&);
extern template void write_ld<double>(std::ostream&, const std::vector<std::string>&,
                                      const Matrix<double>&);
} // namespace cojo
