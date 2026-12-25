#include "analysis/cojo/COJO.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

std::string given_output(const std::vector<cojo::GivenRecord>& records) {
    std::ostringstream out;
    cojo::write_given(out, records);
    return out.str();
}

std::string conditional_output(const std::vector<cojo::ConditionalRecord>& records,
                               bool gc_adjusted, double p_threshold) {
    std::ostringstream out;
    cojo::write_conditional(out, records, gc_adjusted, p_threshold);
    return out.str();
}

std::string joint_output(const std::vector<cojo::JointRecord>& records, bool gc_adjusted) {
    std::ostringstream out;
    cojo::write_joint(out, records, gc_adjusted);
    return out.str();
}

template <typename Scalar>
std::string ld_output(const std::vector<std::string>& names, const cojo::Matrix<Scalar>& correlation) {
    std::ostringstream out;
    cojo::write_ld(out, names, correlation);
    return out.str();
}

bool test_partition_given() {
    const std::vector<std::string> names{"rs0", "rs1", "rs2", "rs3", "rs4", "rs5"};
    const std::vector<int> include{4, 1, 5, 2, 0, 3};
    const std::vector<std::string> requested{"rs2", "rs5", "rs2", "missing", "rs4"};
    std::vector<int> given{99}, remaining{98};
    cojo::partition_given(requested, names, include, given, remaining);
    return check(given == std::vector<int>{0, 2, 3},
                 "COJO given partition did not follow include order or handle duplicate/unmatched IDs") &&
           check(remaining == std::vector<int>{1, 4, 5}, "COJO remaining partition order differs");
}

bool test_write_given() {
    const std::string header = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\n";
    const cojo::GivenRecord first{2, "rsB", 202, "G", 0.4, 2.5, 0.25, 0.02};
    const cojo::GivenRecord second{1, "rsA", 101, "A", 0.25, 1.5, 0.5, 0.01};
    const std::string rows =
        "2\trsB\t202\tG\t0.4\t2.5\t0.25\t0.02\n"
        "1\trsA\t101\tA\t0.25\t1.5\t0.5\t0.01\n";
    return check(given_output({first, second}) == header + rows,
                 "COJO given output bytes or row order differ") &&
           check(given_output({}) == header, "COJO given empty output differs");
}

bool test_write_conditional() {
    const std::string header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbC\tbC_se\tpC\n";
    const std::string gc_header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp_GC\tn\tfreq_geno\tbC\tbC_se\tpC_GC\n";
    const cojo::ConditionalRecord record{
        1,
        "rs1",
        101,
        "A",
        0.25,
        1.5,
        0.5,
        0.01,
        1000,
        0.2,
        1.25,
        0.125,
        0.005,
    };
    const std::string row =
        "1\trs1\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t1.25\t0.125\t0.005\n";
    if (!check(conditional_output({record}, false, -1.0) == header + row,
               "COJO conditional non-GC output differs") ||
        !check(conditional_output({record}, true, -1.0) == gc_header + row,
               "COJO conditional GC output differs")) return false;

    cojo::ConditionalRecord boundary = record;
    boundary.snp_ = "boundary";
    boundary.conditional_beta_ = 2.5;
    boundary.conditional_se_ = 0.25;
    boundary.conditional_p_ = 1.5;
    cojo::ConditionalRecord sentinel = record;
    sentinel.snp_ = "sentinel";
    sentinel.conditional_p_ = 2.0;
    const std::string boundary_row =
        "1\tboundary\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t2.5\t0.25\t1.5\n";
    const std::string sentinel_prefix =
        "1\tsentinel\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t";
    if (!check(conditional_output({boundary, sentinel}, false, -1.0) ==
                   header + boundary_row + sentinel_prefix + "NA\tNA\tNA\n",
               "COJO conditional default sentinel or 1.5 boundary differs")) return false;

    cojo::ConditionalRecord zero = record;
    zero.snp_ = "zero";
    zero.conditional_beta_ = 3.5;
    zero.conditional_se_ = 0.35;
    zero.conditional_p_ = 0.0;
    cojo::ConditionalRecord equal = record;
    equal.snp_ = "equal";
    equal.conditional_p_ = 0.05;
    const std::string zero_row =
        "1\tzero\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t3.5\t0.35\t0\n";
    if (!check(conditional_output({zero, equal}, false, 0.05) == header + zero_row,
               "COJO conditional restricted zero or equality behavior differs") ||
        !check(conditional_output({zero, equal}, false, 0.0) == header,
               "COJO conditional zero threshold did not write only the header") ||
        !check(conditional_output({sentinel}, false, 2.5) ==
                   header + sentinel_prefix + "1.25\t0.125\t2\n",
               "COJO conditional restricted sentinel was not numeric") ||
        !check(conditional_output({}, true, -1.0) == gc_header,
               "COJO conditional empty input differs")) return false;
    return true;
}

bool test_write_joint() {
    const std::string header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r\n";
    const std::string gc_header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp_GC\tn\tfreq_geno\tbJ\tbJ_se\tpJ_GC\tLD_r\n";
    const cojo::JointRecord first{
        2,
        "rsB",
        202,
        "G",
        0.4,
        2.5,
        0.25,
        0.02,
        2000,
        0.3,
        1.75,
        0.125,
        0.005,
        0.75,
    };
    const cojo::JointRecord second{
        1,
        "rsA",
        101,
        "A",
        0.25,
        1.5,
        0.5,
        0.01,
        1000,
        0.2,
        1.25,
        0.0625,
        0.0025,
        0.875,
    };
    const std::string rows =
        "2\trsB\t202\tG\t0.4\t2.5\t0.25\t0.02\t2000\t0.3\t1.75\t0.125\t0.005\t0.75\n"
        "1\trsA\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t1.25\t0.0625\t0.0025\t0\n";
    return check(joint_output({first, second}, false) == header + rows,
                 "COJO joint non-GC output differs") &&
           check(joint_output({first, second}, true) == gc_header + rows,
                 "COJO joint GC output differs") &&
           check(joint_output({}, false) == header, "COJO joint empty output differs");
}

template <typename Scalar>
bool test_summary_moments() {
    cojo::Vector<Scalar> frequency(4), beta(4), beta_se(4), original_n(4), genotype_variance(4);
    frequency << 0.2, 0.35, 0.5, 0.75;
    beta << 0.4, -0.7, 1.2, 0.25;
    beta_se << 0.1, 0.2, 0.15, 0.3;
    original_n << 1000.0, 1200.0, 800.0, 1500.0;
    genotype_variance << 0.38, 0.46, 0.51, 0.37;
    const cojo::Vector<Scalar> frequency_copy = frequency, beta_copy = beta, beta_se_copy = beta_se;
    const cojo::Vector<Scalar> original_n_copy = original_n, genotype_variance_copy = genotype_variance;
    const double phenotypic_variance = 1.37;
    cojo::Vector<Scalar> computed_genotype_variance = cojo::Vector<Scalar>::Constant(5, Scalar(-1.0));
    cojo::Vector<Scalar> nd = cojo::Vector<Scalar>::Constant(5, Scalar(-2.0));

    cojo::summary_moments(frequency, beta, beta_se, original_n, genotype_variance,
                          phenotypic_variance, true, computed_genotype_variance, nd);
    if (!check(computed_genotype_variance.size() == 4 && nd.size() == 4, "COJO actual summary moment sizes differ")) {
        return false;
    }
    for (int i = 0; i < 4; i++) {
        if (!check(computed_genotype_variance[i] == genotype_variance[i], "COJO actual MSX is not an exact copy") ||
            !check(nd[i] == original_n[i], "COJO actual Nd is not an exact copy")) return false;
    }

    computed_genotype_variance = cojo::Vector<Scalar>::Constant(7, Scalar(-3.0));
    nd = cojo::Vector<Scalar>::Constant(7, Scalar(-4.0));
    cojo::summary_moments(frequency, beta, beta_se, original_n, genotype_variance,
                          phenotypic_variance, false, computed_genotype_variance, nd);
    if (!check(computed_genotype_variance.size() == 4 && nd.size() == 4, "COJO nonactual summary moment sizes differ")) {
        return false;
    }
    for (int i = 0; i < 4; i++) {
        const Scalar expected_genotype_variance = Scalar(2.0) * frequency[i] * (Scalar(1.0) - frequency[i]);
        const Scalar expected_nd = (phenotypic_variance - expected_genotype_variance * beta[i] * beta[i]) /
                                       (expected_genotype_variance * beta_se[i] * beta_se[i]) +
                                   1;
        if (!check(computed_genotype_variance[i] == expected_genotype_variance, "COJO nonactual MSX differs from its direct oracle") ||
            !check(nd[i] == expected_nd, "COJO nonactual Nd differs from its direct oracle")) return false;
    }
    return check((frequency.array() == frequency_copy.array()).all() &&
                     (beta.array() == beta_copy.array()).all() &&
                     (beta_se.array() == beta_se_copy.array()).all() &&
                     (original_n.array() == original_n_copy.array()).all() &&
                     (genotype_variance.array() == genotype_variance_copy.array()).all(),
                 "COJO summary moments modified an input");
}

template <typename Scalar>
bool test_write_ld() {
    cojo::Matrix<Scalar> correlation(2, 2);
    correlation << Scalar(1.0), Scalar(0.25), Scalar(0.5), Scalar(1.0);
    const std::string expected =
        "SNP\trsB\trsA\t\n"
        "rsB\t1\t0.25\t\n"
        "rsA\t0.5\t1\t\n";
    cojo::Matrix<Scalar> single(1, 1);
    single << Scalar(0.125);
    const cojo::Matrix<Scalar> empty(0, 0);
    return check(ld_output({"rsB", "rsA"}, correlation) == expected,
                 "COJO LD matrix output differs") &&
           check(ld_output({"only"}, single) == "SNP\tonly\t\nonly\t0.125\t\n",
                 "COJO one-SNP LD output differs") &&
           check(ld_output({}, empty) == "SNP\t\n", "COJO empty LD output differs");
}

template <typename Scalar>
bool test_genotype_cache() {
    int decode_count = 0;
    const cojo::GenotypeReader<Scalar> reader = [&decode_count](int index) {
        decode_count++;
        return cojo::Vector<Scalar>::Constant(4, Scalar(index));
    };
    cojo::GenotypeCache<Scalar> cache(reader, 4, 2 * 4 * sizeof(Scalar));
    if (!check(cache.read(3)[0] == Scalar(3.0) && decode_count == 1,
               "COJO genotype cache decoded its first request incorrectly")) return false;
    if (!check(cache.read(3)[0] == Scalar(3.0) && decode_count == 1,
               "COJO genotype cache re-decoded a repeated index")) return false;
    if (!check(cache.read(5)[0] == Scalar(5.0) && decode_count == 2,
               "COJO genotype cache did not decode a different index")) return false;
    if (!check(cache.read(7)[0] == Scalar(7.0) && decode_count == 3,
               "COJO genotype cache did not decode a new index after filling")) return false;
    if (!check(cache.read(7)[0] == Scalar(7.0) && decode_count == 3,
               "COJO genotype cache re-decoded the newest index")) return false;
    if (!check(cache.read(3)[0] == Scalar(3.0) && decode_count == 4,
               "COJO genotype cache did not decode an evicted index again")) return false;
    cojo::GenotypeCache<Scalar> single(reader, 4, 0);
    if (!check(single.read(1)[0] == Scalar(1.0) && decode_count == 5,
               "COJO genotype cache did not keep a minimum capacity of one")) return false;
    if (!check(single.read(1)[0] == Scalar(1.0) && decode_count == 5,
               "COJO genotype cache re-decoded its only entry")) return false;
    return check(single.read(2)[0] == Scalar(2.0) && decode_count == 6,
                 "COJO genotype cache did not decode after evicting its only entry");
}

template <typename Scalar>
bool matches(const cojo::Sparse<Scalar>& matrix, const cojo::Matrix<Scalar>& expected, bool lower) {
    if (matrix.rows() != expected.rows() || matrix.cols() != expected.cols()) return false;
    const int num_columns = static_cast<int>(expected.cols());
    const int num_rows = static_cast<int>(expected.rows());
    for (int j = 0; j < num_columns; j++) {
        for (int i = 0; i < num_rows; i++) {
            if (lower && i < j) continue;
            if (!close(matrix.coeff(i, j), expected(i, j))) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool same_sparse(const cojo::Sparse<Scalar>& actual, const cojo::Sparse<Scalar>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols() ||
        actual.nonZeros() != expected.nonZeros()) return false;
    const int num_columns = static_cast<int>(expected.cols());
    for (int j = 0; j <= num_columns; j++) {
        if (actual.outerIndexPtr()[j] != expected.outerIndexPtr()[j]) return false;
    }
    const int num_non_zeros = static_cast<int>(expected.nonZeros());
    for (int k = 0; k < num_non_zeros; k++) {
        if (actual.innerIndexPtr()[k] != expected.innerIndexPtr()[k] ||
            actual.valuePtr()[k] != expected.valuePtr()[k]) return false;
    }
    return true;
}

template <typename Scalar>
struct SparseFixture {
    cojo::Vector<Scalar> nd_, genotype_variance_, reference_genotype_variance_;
    std::vector<int> include_, chromosomes_, positions_;
    std::vector<cojo::Vector<Scalar>> genotypes_;
    std::vector<int> reads_;
    cojo::GenotypeReader<Scalar> reader_;

    SparseFixture() : nd_(8), genotype_variance_(8), reference_genotype_variance_(8),
                      include_{2, 4, 6, 1, 3, 5, 0, 7},
                      chromosomes_{3, 2, 1, 1, 1, 1, 1, 1},
                      positions_{500, 1200, 1000, 2500, 1500, 3000, 2000, 5000},
                      genotypes_(8, cojo::Vector<Scalar>(4)),
                      reader_([this](int index) {
                          reads_.push_back(index);
                          return genotypes_[index];
                      }) {
        nd_ << 100.0, 200.0, 150.0, 300.0, 50.0, 250.0, 400.0, 120.0;
        genotype_variance_ << 2.0, 0.5, 3.0, 1.5, 1.0, 2.5, 0.75, 4.0;
        reference_genotype_variance_ << 1.0, 2.0, 1.5, 1.0, 2.0, 1.0, 3.0, 2.5;
        genotypes_[0] << 1.0, -1.0, 1.0, -1.0;
        genotypes_[1] << 1.0, 1.0, 1.0, -1.0;
        genotypes_[2] << -1.0, -1.0, 1.0, 1.0;
        genotypes_[3] << 1.0, 1.0, 1.0, 1.0;
        genotypes_[4] << 0.0, 1.0, -1.0, 0.0;
        genotypes_[5] << 1.0, 0.0, 0.0, -1.0;
        genotypes_[6] << 2.0, -2.0, 1.0, -1.0;
        genotypes_[7] << -1.0, 2.0, -1.0, 2.0;
    }
};

template <typename Scalar>
bool test_initialize_b() {
    SparseFixture<Scalar> fixture;
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        false,
        0.9,
        fixture.reader_,
    };
    if (!check(cojo::initialize_b(input, {0, 1, 2, 3, 4}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO B initialization failed")) return false;
    if (!check(fixture.reads_ == std::vector<int>{0, 1, 1, 2, 2, 4, 3, 4},
               "COJO B reader calls differ")) return false;

    cojo::Matrix<Scalar> expected_b = cojo::Matrix<Scalar>::Zero(5, 5);
    expected_b(0, 0) = 1.0;
    expected_b(1, 1) = 2.0;
    expected_b(2, 2) = 1.5;
    expected_b(3, 3) = 1.0;
    expected_b(4, 4) = 2.0;
    expected_b(1, 0) = expected_b(0, 1) = 0.5;
    expected_b(2, 1) = expected_b(1, 2) = -0.5;
    expected_b(4, 2) = expected_b(2, 4) = -0.5;

    cojo::Matrix<Scalar> expected_sample_size_weighted_ld = cojo::Matrix<Scalar>::Zero(5, 5);
    expected_sample_size_weighted_ld(0, 0) = 200.0;
    expected_sample_size_weighted_ld(1, 1) = 100.0;
    expected_sample_size_weighted_ld(2, 2) = 450.0;
    expected_sample_size_weighted_ld(3, 3) = 450.0;
    expected_sample_size_weighted_ld(4, 4) = 50.0;
    expected_sample_size_weighted_ld(1, 0) = expected_sample_size_weighted_ld(0, 1) = 50.0 * std::sqrt(0.5);
    expected_sample_size_weighted_ld(2, 1) = expected_sample_size_weighted_ld(1, 2) = -75.0 * std::sqrt(0.5);
    expected_sample_size_weighted_ld(4, 2) = expected_sample_size_weighted_ld(2, 4) = -25.0;

    const cojo::Matrix<Scalar> expected_b_i = expected_b.inverse();
    const cojo::Matrix<Scalar> expected_inverse_sample_size_weighted_ld = expected_sample_size_weighted_ld.inverse();
    if (!check(matches(ld_matrix, expected_b, true), "COJO B matrix differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld, true), "COJO B_N matrix differs") ||
        !check(matches(inverse_ld, expected_b_i, false), "COJO B inverse differs") ||
        !check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld, false), "COJO B_N inverse differs")) return false;
    for (int i = 0; i < 5; i++) {
        if (!check(close(genotype_variance_sample_size[i], expected_sample_size_weighted_ld(i, i)), "COJO D_N differs")) return false;
    }

    fixture.reads_.clear();
    const cojo::SparseInput<Scalar> actual_input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    if (!check(cojo::initialize_b(actual_input, {0, 1, 2, 3}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO actual B initialization failed")) return false;
    if (!check(fixture.reads_ == std::vector<int>{0, 1, 2, 3, 1, 2, 3, 2, 3, 3},
               "COJO actual B reader calls differ")) return false;

    cojo::Matrix<Scalar> actual_b = cojo::Matrix<Scalar>::Zero(4, 4);
    actual_b(0, 0) = 1.0;
    actual_b(1, 1) = 2.0;
    actual_b(2, 2) = 1.5;
    actual_b(3, 3) = 1.0;
    actual_b(1, 0) = actual_b(0, 1) = 0.5;
    actual_b(2, 1) = actual_b(1, 2) = -0.5;
    actual_b(3, 1) = actual_b(1, 3) = 0.5;

    cojo::Matrix<Scalar> actual_sample_size_weighted_ld = cojo::Matrix<Scalar>::Zero(4, 4);
    actual_sample_size_weighted_ld(0, 0) = 200.0;
    actual_sample_size_weighted_ld(1, 1) = 100.0;
    actual_sample_size_weighted_ld(2, 2) = 450.0;
    actual_sample_size_weighted_ld(3, 3) = 450.0;
    actual_sample_size_weighted_ld(1, 0) = actual_sample_size_weighted_ld(0, 1) = 50.0 * std::sqrt(0.5);
    actual_sample_size_weighted_ld(2, 1) = actual_sample_size_weighted_ld(1, 2) = -75.0 * std::sqrt(0.5);
    actual_sample_size_weighted_ld(3, 1) = actual_sample_size_weighted_ld(1, 3) = 100.0 * std::sqrt(0.375);

    const cojo::Matrix<Scalar> actual_b_i = actual_b.inverse();
    const cojo::Matrix<Scalar> actual_inverse_sample_size_weighted_ld = actual_sample_size_weighted_ld.inverse();
    if (!check(matches(ld_matrix, actual_b, true), "COJO actual B matrix differs") ||
        !check(matches(sample_size_weighted_ld, actual_sample_size_weighted_ld, true), "COJO actual B_N matrix differs") ||
        !check(matches(inverse_ld, actual_b_i, false), "COJO actual B inverse differs") ||
        !check(matches(inverse_sample_size_weighted_ld, actual_inverse_sample_size_weighted_ld, false), "COJO actual B_N inverse differs")) return false;
    for (int i = 0; i < 4; i++) {
        if (!check(close(genotype_variance_sample_size[i], actual_sample_size_weighted_ld(i, i)), "COJO actual D_N differs")) return false;
    }

    cojo::Vector<Scalar> degenerate_msx_b = fixture.reference_genotype_variance_;
    degenerate_msx_b[1] = degenerate_msx_b[0];
    std::vector<cojo::Vector<Scalar>> degenerate_genotypes(2, cojo::Vector<Scalar>(4));
    degenerate_genotypes[0] << 1.0, -1.0, 1.0, -1.0;
    degenerate_genotypes[1] = degenerate_genotypes[0];
    const cojo::GenotypeReader<Scalar> degenerate_reader = [&](int index) {
        return degenerate_genotypes[index];
    };
    const cojo::SparseInput<Scalar> degenerate_input{
        fixture.nd_,
        fixture.genotype_variance_,
        degenerate_msx_b,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        false,
        0.9,
        degenerate_reader,
    };
    if (!check(!cojo::initialize_b(degenerate_input, {0, 1}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO duplicate B was accepted")) return false;
    degenerate_genotypes[1] << 1.0, -1.0, 1.0, -0.9;
    if (!check(!cojo::initialize_b(degenerate_input, {0, 1}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO collinear B was accepted")) return false;

    fixture.reads_.clear();
    if (!check(cojo::initialize_b(input, {0, 1, 2, 3, 4}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO B reinitialization failed")) return false;
    return check(fixture.reads_ == std::vector<int>{0, 1, 1, 2, 2, 4, 3, 4},
                 "COJO B repeated reader calls differ") &&
           check(matches(ld_matrix, expected_b, true), "COJO repeated B matrix differs") &&
           check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld, true), "COJO repeated B_N matrix differs") &&
           check(matches(inverse_ld, expected_b_i, false), "COJO repeated B inverse differs") &&
           check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld, false), "COJO repeated B_N inverse differs");
}

template <typename Scalar>
bool test_initialize_z() {
    SparseFixture<Scalar> fixture;
    cojo::Sparse<Scalar> reference_ld, sample_size_weighted_reference_ld;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        false,
        0.9,
        fixture.reader_,
    };
    cojo::initialize_z(input, {0, 1, 2, 3}, reference_ld, sample_size_weighted_reference_ld);
    if (!check(fixture.reads_ == std::vector<int>{0, 1, 1, 0, 2, 2, 1, 3, 4, 2, 5, 6, 7},
               "COJO Z reader calls differ")) return false;

    cojo::Matrix<Scalar> expected_z = cojo::Matrix<Scalar>::Zero(4, 8);
    expected_z(1, 0) = 0.5;
    expected_z(0, 1) = 0.5;
    expected_z(2, 1) = -0.5;
    expected_z(1, 2) = -0.5;
    expected_z(2, 4) = -0.5;

    cojo::Matrix<Scalar> expected_sample_size_weighted_reference_ld = cojo::Matrix<Scalar>::Zero(4, 8);
    expected_sample_size_weighted_reference_ld(1, 0) = 50.0 * std::sqrt(0.5);
    expected_sample_size_weighted_reference_ld(0, 1) = 50.0 * std::sqrt(0.5);
    expected_sample_size_weighted_reference_ld(2, 1) = -75.0 * std::sqrt(0.5);
    expected_sample_size_weighted_reference_ld(1, 2) = -75.0 * std::sqrt(0.5);
    expected_sample_size_weighted_reference_ld(2, 4) = -25.0;

    if (!check(matches(reference_ld, expected_z, false), "COJO Z matrix differs") ||
        !check(matches(sample_size_weighted_reference_ld, expected_sample_size_weighted_reference_ld, false), "COJO Z_N matrix differs")) return false;

    fixture.reads_.clear();
    const cojo::SparseInput<Scalar> actual_input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::initialize_z(actual_input, {0, 1, 2, 3}, reference_ld, sample_size_weighted_reference_ld);
    std::vector<int> expected_reads;
    for (int j = 0; j < 8; j++) {
        expected_reads.push_back(j);
        expected_reads.push_back(0);
        expected_reads.push_back(1);
        expected_reads.push_back(2);
        expected_reads.push_back(3);
    }
    if (!check(fixture.reads_ == expected_reads, "COJO actual Z reader calls differ")) return false;

    cojo::Matrix<Scalar> actual_z = cojo::Matrix<Scalar>::Zero(4, 8);
    actual_z(0, 0) = 1.0;
    actual_z(0, 1) = 0.5;
    actual_z(0, 4) = -0.5;
    actual_z(0, 5) = 0.5;
    actual_z(0, 6) = 1.5;
    actual_z(0, 7) = -1.5;
    actual_z(1, 0) = 0.5;
    actual_z(1, 1) = 1.0;
    actual_z(1, 2) = -0.5;
    actual_z(1, 3) = 0.5;
    actual_z(1, 5) = 0.5;
    actual_z(1, 6) = 0.5;
    actual_z(1, 7) = -0.5;
    actual_z(2, 1) = -0.5;
    actual_z(2, 2) = 1.0;
    actual_z(2, 4) = -0.5;
    actual_z(2, 5) = -0.5;
    actual_z(3, 1) = 0.5;
    actual_z(3, 3) = 1.0;
    actual_z(3, 7) = 0.5;

    cojo::Matrix<Scalar> actual_sample_size_weighted_reference_ld = actual_z;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 8; j++) {
            actual_sample_size_weighted_reference_ld(i, j) = actual_z(i, j) * std::min(fixture.nd_[i], fixture.nd_[j]) *
                                                             std::sqrt(fixture.genotype_variance_[i] * fixture.genotype_variance_[j] / (fixture.reference_genotype_variance_[i] * fixture.reference_genotype_variance_[j]));
        }
    }
    return check(matches(reference_ld, actual_z, false), "COJO actual Z matrix differs") &&
           check(matches(sample_size_weighted_reference_ld, actual_sample_size_weighted_reference_ld, false), "COJO actual Z_N matrix differs");
}

template <typename Scalar>
bool test_insert_b_and_z() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 2}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO insertion base B initialization failed")) return false;
    cojo::initialize_z(input, {0, 2}, reference_ld, sample_size_weighted_reference_ld);
    int collinear_removals = 0;
    cojo::SparseInsertionState<Scalar> state{
        ld_matrix,
        sample_size_weighted_ld,
        inverse_ld,
        inverse_sample_size_weighted_ld,
        genotype_variance_sample_size,
        reference_ld,
        sample_size_weighted_reference_ld,
        collinear_removals,
    };
    if (!check(cojo::insert_b_and_z(input, {0, 2}, 1, state),
               "COJO B and Z insertion failed")) return false;

    cojo::Sparse<Scalar> expected_b, expected_sample_size_weighted_ld, expected_b_i, expected_inverse_sample_size_weighted_ld, expected_z, expected_sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> expected_genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 1, 2}, expected_b, expected_sample_size_weighted_ld, expected_b_i,
                                  expected_inverse_sample_size_weighted_ld, expected_genotype_variance_sample_size),
               "COJO full B initialization failed")) return false;
    cojo::initialize_z(input, {0, 1, 2}, expected_z, expected_sample_size_weighted_reference_ld);
    const cojo::Matrix<Scalar> expected_b_dense(expected_b);
    const cojo::Matrix<Scalar> expected_sample_size_weighted_ld_dense(expected_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_b_i_dense(expected_b_i);
    const cojo::Matrix<Scalar> expected_inverse_sample_size_weighted_ld_dense(expected_inverse_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_z_dense(expected_z);
    const cojo::Matrix<Scalar> expected_sample_size_weighted_reference_ld_dense(expected_sample_size_weighted_reference_ld);
    if (!check(collinear_removals == 0, "COJO insertion counted a collinearity removal") ||
        !check(matches(ld_matrix, expected_b_dense, true), "COJO inserted B matrix differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld_dense, true), "COJO inserted B_N matrix differs") ||
        !check(matches(inverse_ld, expected_b_i_dense, false), "COJO inserted B inverse differs") ||
        !check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld_dense, false), "COJO inserted B_N inverse differs")) return false;
    if (!check(genotype_variance_sample_size.size() == expected_genotype_variance_sample_size.size(), "COJO inserted D_N size differs")) return false;
    const int num_variances =
        static_cast<int>(genotype_variance_sample_size.size());
    for (int i = 0; i < num_variances; i++) {
        if (!check(close(genotype_variance_sample_size[i], expected_genotype_variance_sample_size[i]), "COJO inserted D_N differs")) return false;
    }
    return check(matches(reference_ld, expected_z_dense, false), "COJO inserted Z matrix differs") &&
           check(matches(sample_size_weighted_reference_ld, expected_sample_size_weighted_reference_ld_dense, false), "COJO inserted Z_N matrix differs");
}

template <typename Scalar>
bool test_insert_b_and_z_collinear_failure() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 2}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO failed insertion base B initialization failed")) return false;
    cojo::initialize_z(input, {0, 2}, reference_ld, sample_size_weighted_reference_ld);
    const cojo::Sparse<Scalar> old_b(ld_matrix), old_sample_size_weighted_ld(sample_size_weighted_ld), old_inverse_ld(inverse_ld), old_inverse_sample_size_weighted_ld(inverse_sample_size_weighted_ld), old_z(reference_ld), old_sample_size_weighted_reference_ld(sample_size_weighted_reference_ld);
    const cojo::Vector<Scalar> old_genotype_variance_sample_size(genotype_variance_sample_size);
    int collinear_removals = 0;
    cojo::SparseInsertionState<Scalar> state{
        ld_matrix,
        sample_size_weighted_ld,
        inverse_ld,
        inverse_sample_size_weighted_ld,
        genotype_variance_sample_size,
        reference_ld,
        sample_size_weighted_reference_ld,
        collinear_removals,
    };
    const cojo::SparseInput<Scalar> failing_input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        -1.0,
        fixture.reader_,
    };
    if (!check(!cojo::insert_b_and_z(failing_input, {0, 2}, 1, state),
               "COJO collinear insertion was accepted")) return false;

    cojo::Sparse<Scalar> attempt_b, attempt_b_n, attempt_b_i, attempt_b_n_i;
    cojo::Vector<Scalar> attempt_d_n;
    if (!check(!cojo::initialize_b(failing_input, {0, 1, 2}, attempt_b, attempt_b_n, attempt_b_i,
                                   attempt_b_n_i, attempt_d_n),
               "COJO full collinear initialization was accepted")) return false;
    if (!check(collinear_removals == 1, "COJO failed insertion did not increment the counter") ||
        !check(same_sparse(ld_matrix, old_b), "COJO failed insertion did not restore B") ||
        !check(same_sparse(sample_size_weighted_ld, old_sample_size_weighted_ld), "COJO failed insertion did not restore B_N") ||
        !check(same_sparse(inverse_ld, old_inverse_ld), "COJO failed insertion did not restore B inverse") ||
        !check(same_sparse(inverse_sample_size_weighted_ld, old_inverse_sample_size_weighted_ld), "COJO failed insertion changed B_N inverse") ||
        !check(same_sparse(reference_ld, old_z), "COJO failed insertion changed Z") ||
        !check(same_sparse(sample_size_weighted_reference_ld, old_sample_size_weighted_reference_ld), "COJO failed insertion changed Z_N")) return false;
    if (!check(genotype_variance_sample_size.size() == old_genotype_variance_sample_size.size(), "COJO failed insertion changed D_N size")) return false;
    const int num_variances =
        static_cast<int>(genotype_variance_sample_size.size());
    for (int i = 0; i < num_variances; i++) {
        if (!check(genotype_variance_sample_size[i] == old_genotype_variance_sample_size[i], "COJO failed insertion changed D_N")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_insert_b_and_z_empty_z() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 2}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO insertion without Z base B initialization failed")) return false;
    int collinear_removals = 0;
    cojo::SparseInsertionState<Scalar> state{
        ld_matrix,
        sample_size_weighted_ld,
        inverse_ld,
        inverse_sample_size_weighted_ld,
        genotype_variance_sample_size,
        reference_ld,
        sample_size_weighted_reference_ld,
        collinear_removals,
    };
    if (!check(cojo::insert_b_and_z(input, {0, 2}, 1, state),
               "COJO insertion without Z failed")) return false;
    if (!check(collinear_removals == 0, "COJO insertion without Z counted a collinearity removal") ||
        !check(reference_ld.rows() == 0 && reference_ld.cols() == 0 && reference_ld.nonZeros() == 0,
               "COJO insertion without Z changed Z") ||
        !check(sample_size_weighted_reference_ld.rows() == 0 && sample_size_weighted_reference_ld.cols() == 0 && sample_size_weighted_reference_ld.nonZeros() == 0,
               "COJO insertion without Z changed Z_N")) return false;

    cojo::Sparse<Scalar> expected_b, expected_sample_size_weighted_ld, expected_b_i, expected_inverse_sample_size_weighted_ld;
    cojo::Vector<Scalar> expected_genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 1, 2}, expected_b, expected_sample_size_weighted_ld, expected_b_i,
                                  expected_inverse_sample_size_weighted_ld, expected_genotype_variance_sample_size),
               "COJO full B initialization without Z failed")) return false;
    const cojo::Matrix<Scalar> expected_b_dense(expected_b);
    const cojo::Matrix<Scalar> expected_sample_size_weighted_ld_dense(expected_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_b_i_dense(expected_b_i);
    const cojo::Matrix<Scalar> expected_inverse_sample_size_weighted_ld_dense(expected_inverse_sample_size_weighted_ld);
    if (!check(matches(ld_matrix, expected_b_dense, true), "COJO inserted B matrix without Z differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld_dense, true), "COJO inserted B_N matrix without Z differs") ||
        !check(matches(inverse_ld, expected_b_i_dense, false), "COJO inserted B inverse without Z differs") ||
        !check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld_dense, false), "COJO inserted B_N inverse without Z differs")) return false;
    if (!check(genotype_variance_sample_size.size() == expected_genotype_variance_sample_size.size(), "COJO inserted D_N size without Z differs")) return false;
    const int num_variances =
        static_cast<int>(genotype_variance_sample_size.size());
    for (int i = 0; i < num_variances; i++) {
        if (!check(close(genotype_variance_sample_size[i], expected_genotype_variance_sample_size[i]), "COJO inserted D_N without Z differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_erase_b_and_z() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    const std::vector<int> selected{0, 1, 2, 3};
    if (!check(cojo::initialize_b(input, selected, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO erasure base B initialization failed")) return false;
    cojo::initialize_z(input, selected, reference_ld, sample_size_weighted_reference_ld);
    fixture.reads_.clear();
    cojo::SparseErasureState<Scalar> state{ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size, reference_ld, sample_size_weighted_reference_ld};
    cojo::erase_b_and_z(input, selected, 1, state);
    if (!check(fixture.reads_.empty(), "COJO erasure read genotypes")) return false;

    cojo::Sparse<Scalar> expected_b, expected_sample_size_weighted_ld, expected_b_i, expected_inverse_sample_size_weighted_ld, expected_z, expected_sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> expected_genotype_variance_sample_size;
    const std::vector<int> retained{0, 2, 3};
    if (!check(cojo::initialize_b(input, retained, expected_b, expected_sample_size_weighted_ld, expected_b_i,
                                  expected_inverse_sample_size_weighted_ld, expected_genotype_variance_sample_size),
               "COJO erasure full B initialization failed")) return false;
    cojo::initialize_z(input, retained, expected_z, expected_sample_size_weighted_reference_ld);
    const cojo::Matrix<Scalar> expected_b_dense(expected_b), expected_sample_size_weighted_ld_dense(expected_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_b_i_dense(expected_b_i), expected_inverse_sample_size_weighted_ld_dense(expected_inverse_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_z_dense(expected_z), expected_sample_size_weighted_reference_ld_dense(expected_sample_size_weighted_reference_ld);
    if (!check(matches(ld_matrix, expected_b_dense, true), "COJO erased B matrix differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld_dense, true), "COJO erased B_N matrix differs") ||
        !check(matches(inverse_ld, expected_b_i_dense, false), "COJO erased B inverse differs") ||
        !check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld_dense, false), "COJO erased B_N inverse differs") ||
        !check(matches(reference_ld, expected_z_dense, false), "COJO erased Z matrix differs") ||
        !check(matches(sample_size_weighted_reference_ld, expected_sample_size_weighted_reference_ld_dense, false), "COJO erased Z_N matrix differs") ||
        !check(genotype_variance_sample_size.size() == expected_genotype_variance_sample_size.size(), "COJO erased D_N size differs")) return false;
    const int num_variances =
        static_cast<int>(genotype_variance_sample_size.size());
    for (int i = 0; i < num_variances; i++) {
        if (!check(genotype_variance_sample_size[i] == expected_genotype_variance_sample_size[i], "COJO erased D_N differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_erase_b_and_z_empty_z() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    const std::vector<int> selected{0, 1, 2};
    if (!check(cojo::initialize_b(input, selected, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO erasure without Z base B initialization failed")) return false;
    const cojo::Sparse<Scalar> old_b_i(inverse_ld), old_inverse_sample_size_weighted_ld(inverse_sample_size_weighted_ld);
    fixture.reads_.clear();
    cojo::SparseErasureState<Scalar> state{ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size, reference_ld, sample_size_weighted_reference_ld};
    cojo::erase_b_and_z(input, selected, 1, state);
    if (!check(fixture.reads_.empty(), "COJO erasure without Z read genotypes") ||
        !check(same_sparse(inverse_ld, old_b_i), "COJO erasure without Z changed B inverse") ||
        !check(same_sparse(inverse_sample_size_weighted_ld, old_inverse_sample_size_weighted_ld), "COJO erasure without Z changed B_N inverse") ||
        !check(inverse_ld.isCompressed() == old_b_i.isCompressed() &&
                   inverse_sample_size_weighted_ld.isCompressed() == old_inverse_sample_size_weighted_ld.isCompressed(),
               "COJO erasure without Z changed inverse compression") ||
        !check(reference_ld.rows() == 0 && reference_ld.cols() == 0 && reference_ld.nonZeros() == 0,
               "COJO erasure without Z changed Z") ||
        !check(sample_size_weighted_reference_ld.rows() == 0 && sample_size_weighted_reference_ld.cols() == 0 && sample_size_weighted_reference_ld.nonZeros() == 0,
               "COJO erasure without Z changed Z_N")) return false;

    cojo::Sparse<Scalar> expected_b, expected_sample_size_weighted_ld, expected_b_i, expected_inverse_sample_size_weighted_ld;
    cojo::Vector<Scalar> expected_genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 2}, expected_b, expected_sample_size_weighted_ld, expected_b_i,
                                  expected_inverse_sample_size_weighted_ld, expected_genotype_variance_sample_size),
               "COJO erasure without Z full B initialization failed")) return false;
    const cojo::Matrix<Scalar> expected_b_dense(expected_b), expected_sample_size_weighted_ld_dense(expected_sample_size_weighted_ld);
    if (!check(matches(ld_matrix, expected_b_dense, true), "COJO erased B matrix without Z differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld_dense, true), "COJO erased B_N matrix without Z differs") ||
        !check(genotype_variance_sample_size.size() == expected_genotype_variance_sample_size.size(), "COJO erased D_N size without Z differs")) return false;
    const int num_variances =
        static_cast<int>(genotype_variance_sample_size.size());
    for (int i = 0; i < num_variances; i++) {
        if (!check(genotype_variance_sample_size[i] == expected_genotype_variance_sample_size[i], "COJO erased D_N without Z differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_erase_b_and_z_to_empty() {
    SparseFixture<Scalar> fixture;
    const cojo::SparseInput<Scalar> input{
        fixture.nd_,
        fixture.genotype_variance_,
        fixture.reference_genotype_variance_,
        fixture.include_,
        fixture.chromosomes_,
        fixture.positions_,
        4,
        1000,
        true,
        0.9,
        fixture.reader_,
    };
    cojo::Sparse<Scalar> ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, reference_ld, sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {0, 2}, ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size),
               "COJO repeated erasure base B initialization failed")) return false;
    cojo::initialize_z(input, {0, 2}, reference_ld, sample_size_weighted_reference_ld);
    fixture.reads_.clear();
    cojo::SparseErasureState<Scalar> state{ld_matrix, sample_size_weighted_ld, inverse_ld, inverse_sample_size_weighted_ld, genotype_variance_sample_size, reference_ld, sample_size_weighted_reference_ld};
    cojo::erase_b_and_z(input, {0, 2}, 0, state);
    if (!check(fixture.reads_.empty(), "COJO first repeated erasure read genotypes")) return false;

    cojo::Sparse<Scalar> expected_b, expected_sample_size_weighted_ld, expected_b_i, expected_inverse_sample_size_weighted_ld, expected_z, expected_sample_size_weighted_reference_ld;
    cojo::Vector<Scalar> expected_genotype_variance_sample_size;
    if (!check(cojo::initialize_b(input, {2}, expected_b, expected_sample_size_weighted_ld, expected_b_i,
                                  expected_inverse_sample_size_weighted_ld, expected_genotype_variance_sample_size),
               "COJO repeated erasure full B initialization failed")) return false;
    cojo::initialize_z(input, {2}, expected_z, expected_sample_size_weighted_reference_ld);
    const cojo::Matrix<Scalar> expected_b_dense(expected_b), expected_sample_size_weighted_ld_dense(expected_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_b_i_dense(expected_b_i), expected_inverse_sample_size_weighted_ld_dense(expected_inverse_sample_size_weighted_ld);
    const cojo::Matrix<Scalar> expected_z_dense(expected_z), expected_sample_size_weighted_reference_ld_dense(expected_sample_size_weighted_reference_ld);
    if (!check(matches(ld_matrix, expected_b_dense, true), "COJO first repeated erasure B differs") ||
        !check(matches(sample_size_weighted_ld, expected_sample_size_weighted_ld_dense, true), "COJO first repeated erasure B_N differs") ||
        !check(matches(inverse_ld, expected_b_i_dense, false), "COJO first repeated erasure B inverse differs") ||
        !check(matches(inverse_sample_size_weighted_ld, expected_inverse_sample_size_weighted_ld_dense, false), "COJO first repeated erasure B_N inverse differs") ||
        !check(matches(reference_ld, expected_z_dense, false), "COJO first repeated erasure Z differs") ||
        !check(matches(sample_size_weighted_reference_ld, expected_sample_size_weighted_reference_ld_dense, false), "COJO first repeated erasure Z_N differs") ||
        !check(genotype_variance_sample_size.size() == 1 && genotype_variance_sample_size[0] == expected_genotype_variance_sample_size[0],
               "COJO first repeated erasure D_N differs")) return false;

    fixture.reads_.clear();
    cojo::erase_b_and_z(input, {2}, 2, state);
    return check(fixture.reads_.empty(), "COJO final erasure read genotypes") &&
           check(ld_matrix.rows() == 0 && ld_matrix.cols() == 0 && ld_matrix.nonZeros() == 0,
                 "COJO final erasure B is not empty") &&
           check(sample_size_weighted_ld.rows() == 0 && sample_size_weighted_ld.cols() == 0 && sample_size_weighted_ld.nonZeros() == 0,
                 "COJO final erasure B_N is not empty") &&
           check(inverse_ld.rows() == 0 && inverse_ld.cols() == 0 && inverse_ld.nonZeros() == 0,
                 "COJO final erasure B inverse is not empty") &&
           check(inverse_sample_size_weighted_ld.rows() == 0 && inverse_sample_size_weighted_ld.cols() == 0 && inverse_sample_size_weighted_ld.nonZeros() == 0,
                 "COJO final erasure B_N inverse is not empty") &&
           check(genotype_variance_sample_size.size() == 0, "COJO final erasure D_N is not empty") &&
           check(reference_ld.rows() == 0 && reference_ld.cols() == 0 && reference_ld.nonZeros() == 0,
                 "COJO final erasure Z dimensions differ") &&
           check(sample_size_weighted_reference_ld.rows() == 0 && sample_size_weighted_reference_ld.cols() == 0 && sample_size_weighted_reference_ld.nonZeros() == 0,
                 "COJO final erasure Z_N dimensions differ");
}

template <typename Scalar>
cojo::Sparse<Scalar> identity(int size) {
    cojo::Sparse<Scalar> matrix(size, size);
    matrix.setIdentity();
    return matrix;
}

template <typename Scalar>
cojo::Sparse<Scalar> z_matrix(bool normalized) {
    cojo::Sparse<Scalar> matrix(1, 2);
    matrix.insert(0, 1) = normalized ? 0.5 : 0.25;
    matrix.finalize();
    return matrix;
}

template <typename Scalar>
bool test_ld() {
    cojo::Sparse<Scalar> ld_matrix(2, 2);
    ld_matrix.insert(1, 0) = 1.5;
    ld_matrix.finalize();
    cojo::Vector<Scalar> variances(2);
    variances << 4.0, 9.0;
    const cojo::Matrix<Scalar> correlation = cojo::ld_correlation(ld_matrix, variances, {0, 1});
    return check(close(correlation(0, 0), 1.0) && close(correlation(1, 1), 1.0) &&
                     close(correlation(0, 1), 0.25) && close(correlation(1, 0), 0.25),
                 "COJO LD correlation differs");
}

template <typename Scalar>
bool test_precision() {
    cojo::Vector<Scalar> beta(2), beta_se(2), genotype_variance_sample_size(2), nd(2), genotype_variance(2), reference_genotype_variance(2);
    beta << 2.0, 4.0;
    beta_se << 0.5, 0.6;
    genotype_variance_sample_size << 9.0, 16.0;
    nd << 100.0, 120.0;
    genotype_variance << 2.0, 3.0;
    reference_genotype_variance << 1.0, 1.2;
    cojo::Sparse<Scalar> sample_size_weighted_ld, inverse_sample_size_weighted_ld, inverse_ld, sample_size_weighted_reference_ld, reference_ld;
    int initialize_b_count = 0;
    int initialize_z_count = 0;
    const cojo::Initialize initialize_b = [&](const std::vector<int>&) {
        initialize_b_count++;
        sample_size_weighted_ld = identity<Scalar>(1);
        inverse_sample_size_weighted_ld = identity<Scalar>(1);
        inverse_ld = identity<Scalar>(1);
        return true;
    };
    const cojo::Initialize initialize_z = [&](const std::vector<int>&) {
        initialize_z_count++;
        sample_size_weighted_reference_ld = z_matrix<Scalar>(true);
        reference_ld = z_matrix<Scalar>(false);
        return true;
    };
    double variance = 0.0;
    const cojo::Input<Scalar> input{
        beta,
        beta_se,
        genotype_variance_sample_size,
        nd,
        genotype_variance,
        reference_genotype_variance,
        sample_size_weighted_ld,
        inverse_sample_size_weighted_ld,
        inverse_ld,
        sample_size_weighted_reference_ld,
        reference_ld,
        variance,
        100.0,
        0.9,
        0.0,
        true,
        initialize_b,
        initialize_z,
    };

    cojo::Vector<Scalar> effects, standard_errors, pvalues;
    cojo::conditional(input, {0}, {1}, effects, standard_errors, pvalues);
    const double expected_variance = (99.0 * 100.0 - 324.0) / 99.0;
    const double expected_conditional_se = std::sqrt((1.0 / 360.0) *
                                                     (expected_variance - (360.0 * 3.975 * 4.0) / 118.0));
    if (!check(initialize_b_count == 1 && initialize_z_count == 1, "COJO initialization callbacks differ") ||
        !check(close(variance, expected_variance), "COJO residual variance differs") ||
        !check(effects.size() == 1 && close(effects[0], 3.975), "COJO conditional effect differs") ||
        !check(close(standard_errors[0], expected_conditional_se), "COJO conditional SE differs") ||
        !check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO conditional p-value is invalid")) return false;

    const cojo::Vector<Scalar> joint_effects = cojo::Vector<Scalar>::Constant(1, 18.0);
    const cojo::Vector<Scalar> marginal_effects = cojo::Vector<Scalar>::Constant(1, 2.0);
    const double direct_variance = cojo::residual_variance(input, {0}, joint_effects, marginal_effects);
    if (!check(close(direct_variance, expected_variance), "COJO direct residual variance differs")) return false;

    cojo::joint(input, {0}, effects, standard_errors, pvalues);
    return check(initialize_b_count == 1 && initialize_z_count == 1, "COJO repeated initialization differs") &&
           check(effects.size() == 1 && close(effects[0], 18.0), "COJO joint effect differs") &&
           check(close(standard_errors[0], std::sqrt(expected_variance)), "COJO joint SE differs") &&
           check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO joint p-value is invalid");
}

template <typename Scalar>
bool test_joint_zero_b_ni_diagonal() {
    cojo::Vector<Scalar> beta(1), beta_se(1), genotype_variance_sample_size(1), nd(1), genotype_variance(1), reference_genotype_variance(1);
    beta << Scalar(1.0);
    beta_se << Scalar(1.0);
    genotype_variance_sample_size << Scalar(1.0);
    nd << Scalar(100.0);
    genotype_variance << Scalar(1.0);
    reference_genotype_variance << Scalar(1.0);
    cojo::Sparse<Scalar> sample_size_weighted_ld(1, 1);
    sample_size_weighted_ld.insert(0, 0) = Scalar(1.0);
    sample_size_weighted_ld.finalize();
    // A zero inverseSampleSizeWeightedLd diagonal drives the joint standard error below the guard
    // threshold, so the effect and SE are reset to zero and the p-value stays
    // at the exact one from its initialization instead of becoming NaN.
    const cojo::Sparse<Scalar> inverse_sample_size_weighted_ld(1, 1);
    const cojo::Sparse<Scalar> inverse_ld = identity<Scalar>(1);
    const cojo::Sparse<Scalar> reference_ld = z_matrix<Scalar>(false);
    const cojo::Sparse<Scalar> sample_size_weighted_reference_ld = z_matrix<Scalar>(true);
    int initialize_b_count = 0;
    int initialize_z_count = 0;
    const cojo::Initialize initialize_b = [&](const std::vector<int>&) {
        initialize_b_count++;
        return true;
    };
    const cojo::Initialize initialize_z = [&](const std::vector<int>&) {
        initialize_z_count++;
        return true;
    };
    double variance = 1.0;
    const cojo::Input<Scalar> input{
        beta,
        beta_se,
        genotype_variance_sample_size,
        nd,
        genotype_variance,
        reference_genotype_variance,
        sample_size_weighted_ld,
        inverse_sample_size_weighted_ld,
        inverse_ld,
        sample_size_weighted_reference_ld,
        reference_ld,
        variance,
        100.0,
        0.9,
        0.0,
        false,
        initialize_b,
        initialize_z,
    };

    cojo::Vector<Scalar> effects, standard_errors, pvalues;
    cojo::joint(input, {0}, effects, standard_errors, pvalues);
    return check(initialize_b_count == 0 && initialize_z_count == 0,
                 "COJO zero B_N inverse diagonal initialized B or Z") &&
           check(variance == 1.0, "COJO zero B_N inverse diagonal changed residual variance") &&
           check(effects.size() == 1 && effects[0] == Scalar(0.0),
                 "COJO zero B_N inverse diagonal effect differs") &&
           check(standard_errors.size() == 1 && standard_errors[0] == Scalar(0.0),
                 "COJO zero B_N inverse diagonal SE differs") &&
           check(pvalues.size() == 1 && pvalues[0] == Scalar(1.0),
                 "COJO zero B_N inverse diagonal p-value differs");
}

template <typename Scalar>
bool test_select_entry() {
    const double cutoff = 0.05;
    {
        std::vector<int> selected{9, 2, 7};
        std::vector<int> remaining{12, 4, 8};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> events;
        std::vector<std::vector<int>> conditional_selected, conditional_remaining, insert_selected;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>& indices, const std::vector<int>& candidates,
                cojo::Vector<Scalar>& callback_effects, cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                events.push_back(1000);
                conditional_selected.push_back(indices);
                conditional_remaining.push_back(candidates);
                callback_effects.resize(3);
                se.resize(3);
                callback_pvalues.resize(3);
                callback_effects << Scalar(1.0), Scalar(2.0), Scalar(3.0);
                se << Scalar(4.0), Scalar(5.0), Scalar(6.0);
                callback_pvalues << Scalar(0.2), Scalar(0.001), Scalar(0.01);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>& indices, int insert_index) {
                events.push_back(insert_index);
                insert_selected.push_back(indices);
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO entry immediate insertion failed")) return false;
        if (!check(events == std::vector<int>{1000, 4}, "COJO entry immediate callback order differs") ||
            !check(conditional_selected == std::vector<std::vector<int>>{{9, 2, 7}},
                   "COJO entry conditional saw wrong selected indices") ||
            !check(conditional_remaining == std::vector<std::vector<int>>{{12, 4, 8}},
                   "COJO entry conditional saw wrong remaining indices") ||
            !check(insert_selected == std::vector<std::vector<int>>{{9, 2, 7}},
                   "COJO entry insert saw mutated selected indices")) return false;
        if (!check(selected == std::vector<int>{2, 4, 7, 9}, "COJO entry selection is not sorted") ||
            !check(remaining == std::vector<int>{12, 8}, "COJO entry remaining erasure differs")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(1.0) && effects[1] == Scalar(2.0) &&
                       effects[2] == Scalar(3.0),
                   "COJO entry immediate effects differ") ||
            !check(standard_errors.size() == 3 && standard_errors[0] == Scalar(4.0) &&
                       standard_errors[1] == Scalar(5.0) && standard_errors[2] == Scalar(6.0),
                   "COJO entry immediate SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.2) && pvalues[1] == Scalar(0.001) &&
                       pvalues[2] == Scalar(0.01),
                   "COJO entry immediate p-values differ")) return false;
    }

    {
        std::vector<int> selected{5};
        std::vector<int> remaining{11, 3, 7};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> inserted;
        int conditional_calls = 0;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                conditional_calls++;
                callback_effects = cojo::Vector<Scalar>::Constant(3, Scalar(7.0));
                se = cojo::Vector<Scalar>::Constant(3, Scalar(8.0));
                callback_pvalues.resize(3);
                callback_pvalues << Scalar(0.01), Scalar(0.001), Scalar(0.001);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>& indices, int insert_index) {
                if (!check(indices == std::vector<int>{5}, "COJO entry tie insert saw wrong selection")) return false;
                inserted.push_back(insert_index);
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO entry tie insertion failed")) return false;
        if (!check(conditional_calls == 1 && inserted == std::vector<int>{3},
                   "COJO entry tie did not choose the first minimum") ||
            !check(selected == std::vector<int>{3, 5}, "COJO entry tie selection differs") ||
            !check(remaining == std::vector<int>{11, 7}, "COJO entry tie remaining differs")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(7.0) && effects[2] == Scalar(7.0),
                   "COJO entry tie effects differ") ||
            !check(standard_errors.size() == 3 && standard_errors[0] == Scalar(8.0) &&
                       standard_errors[2] == Scalar(8.0),
                   "COJO entry tie SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.01) && pvalues[1] == Scalar(0.001) &&
                       pvalues[2] == Scalar(0.001),
                   "COJO entry tie p-values differ")) return false;
    }

    {
        std::vector<int> selected{5};
        std::vector<int> remaining{11, 3, 7, 13, 17};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> inserted;
        const Scalar nan = std::numeric_limits<Scalar>::quiet_NaN();
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                callback_effects.resize(5);
                callback_effects << nan, Scalar(-60.0), Scalar(60.0), Scalar(57.0), nan;
                se = cojo::Vector<Scalar>::Constant(5, Scalar(1.0));
                callback_pvalues = cojo::Vector<Scalar>::Zero(5);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int insert_index) {
                inserted.push_back(insert_index);
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO zero-p entry insertion failed")) return false;
        if (!check(inserted == std::vector<int>{3}, "COJO zero-p entry did not choose the largest absolute z") ||
            !check(selected == std::vector<int>{3, 5}, "COJO zero-p entry selection differs") ||
            !check(remaining == std::vector<int>{11, 7, 13, 17},
                   "COJO zero-p entry remaining differs or an exact tie did not keep the first candidate")) return false;
    }

    {
        std::vector<int> selected{5};
        std::vector<int> remaining{11, 3, 7};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> inserted;
        const Scalar infinity = std::numeric_limits<Scalar>::infinity();
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                callback_effects.resize(3);
                callback_effects << infinity, -infinity, Scalar(100.0);
                se = cojo::Vector<Scalar>::Constant(3, Scalar(1.0));
                callback_pvalues = cojo::Vector<Scalar>::Zero(3);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int insert_index) {
                inserted.push_back(insert_index);
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO infinite-z entry insertion failed")) return false;
        if (!check(inserted == std::vector<int>{11}, "COJO infinite-z entry did not keep the first exact tie") ||
            !check(remaining == std::vector<int>{3, 7}, "COJO infinite-z entry remaining differs")) return false;
    }

    {
        std::vector<int> selected{5};
        std::vector<int> remaining{11, 3, 7};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> inserted;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                callback_effects.resize(3);
                callback_effects << Scalar(100.0), Scalar(2.0), Scalar(3.0);
                se = cojo::Vector<Scalar>::Constant(3, Scalar(1.0));
                callback_pvalues.resize(3);
                callback_pvalues << Scalar(0.01), Scalar(0.001), Scalar(0.002);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int insert_index) {
                inserted.push_back(insert_index);
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO nonzero-p entry insertion failed")) return false;
        if (!check(inserted == std::vector<int>{3}, "COJO nonzero-p entry incorrectly used z as a tie-break") ||
            !check(remaining == std::vector<int>{11, 7}, "COJO nonzero-p entry remaining differs")) return false;
    }

    {
        std::vector<int> selected{6, 1};
        std::vector<int> remaining{10, 2, 8, 4};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> inserted;
        std::vector<std::vector<int>> insert_remaining;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                callback_effects.resize(4);
                callback_effects << Scalar(1.0), Scalar(4.0), Scalar(2.0), Scalar(3.0);
                se = cojo::Vector<Scalar>::Constant(4, Scalar(1.0));
                callback_pvalues = cojo::Vector<Scalar>::Zero(4);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int insert_index) {
                inserted.push_back(insert_index);
                insert_remaining.push_back(remaining);
                return insert_index == 4;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO zero-p entry retry failed")) return false;
        if (!check(inserted == std::vector<int>{2, 4},
                   "COJO zero-p entry retry did not synchronize p, z and remaining erasures") ||
            !check(insert_remaining == std::vector<std::vector<int>>{{10, 2, 8, 4}, {10, 8, 4}},
                   "COJO zero-p entry retry saw wrong remaining indices") ||
            !check(selected == std::vector<int>{1, 4, 6}, "COJO zero-p entry retry selection differs") ||
            !check(remaining == std::vector<int>{10, 8}, "COJO zero-p entry retry remaining differs")) return false;
    }

    {
        std::vector<int> selected{2, 6};
        std::vector<int> remaining{1, 3, 5};
        cojo::Vector<Scalar> effects = cojo::Vector<Scalar>::Constant(1, Scalar(40.0));
        cojo::Vector<Scalar> standard_errors = cojo::Vector<Scalar>::Constant(1, Scalar(41.0));
        cojo::Vector<Scalar> pvalues = cojo::Vector<Scalar>::Constant(1, Scalar(42.0));
        int conditional_calls = 0, insert_calls = 0;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                conditional_calls++;
                callback_effects.resize(3);
                se.resize(3);
                callback_pvalues.resize(3);
                callback_effects << Scalar(10.0), Scalar(11.0), Scalar(12.0);
                se << Scalar(13.0), Scalar(14.0), Scalar(15.0);
                callback_pvalues << Scalar(0.4), Scalar(0.25), Scalar(0.8);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int) {
                insert_calls++;
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(!cojo::select_entry(state, 0.25), "COJO entry accepted p-value equal to cutoff")) return false;
        if (!check(conditional_calls == 1 && insert_calls == 0, "COJO entry cutoff rejection made wrong calls") ||
            !check(selected == std::vector<int>{2, 6}, "COJO entry cutoff rejection changed selection") ||
            !check(remaining == std::vector<int>{1, 3, 5}, "COJO entry cutoff rejection changed remaining")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(10.0) && effects[1] == Scalar(11.0) &&
                       effects[2] == Scalar(12.0),
                   "COJO entry cutoff rejection effects differ") ||
            !check(standard_errors.size() == 3 && standard_errors[0] == Scalar(13.0) &&
                       standard_errors[1] == Scalar(14.0) && standard_errors[2] == Scalar(15.0),
                   "COJO entry cutoff rejection SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.4) && pvalues[1] == Scalar(0.25) &&
                       pvalues[2] == Scalar(0.8),
                   "COJO entry cutoff rejection p-values differ")) return false;
    }

    {
        std::vector<int> selected{6, 1};
        std::vector<int> remaining{10, 2, 8, 4};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> events;
        std::vector<std::vector<int>> insert_remaining;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                events.push_back(1000);
                callback_effects = cojo::Vector<Scalar>::Constant(4, Scalar(20.0));
                se = cojo::Vector<Scalar>::Constant(4, Scalar(1.0));
                callback_pvalues.resize(4);
                callback_pvalues << Scalar(0.004), Scalar(0.02), Scalar(0.001), Scalar(0.003);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int insert_index) {
                events.push_back(insert_index);
                insert_remaining.push_back(remaining);
                return false;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(!cojo::select_entry(state, cutoff), "COJO entry exhausted rejection accepted a candidate")) return false;
        if (!check(events == std::vector<int>{1000, 8, 4, 10, 2},
                   "COJO entry exhausted rejection callback order differs") ||
            !check(insert_remaining == std::vector<std::vector<int>>{
                                           {10, 2, 8, 4}, {10, 2, 4}, {10, 2}, {2}},
                   "COJO entry exhausted rejection saw wrong remaining indices") ||
            !check(selected == std::vector<int>{6, 1}, "COJO entry exhausted rejection changed selection") || !check(remaining.empty(), "COJO entry exhausted rejection did not drain remaining indices")) return false;
    }

    {
        std::vector<int> selected{2, 6};
        std::vector<int> remaining;
        cojo::Vector<Scalar> effects = cojo::Vector<Scalar>::Constant(1, Scalar(40.0));
        cojo::Vector<Scalar> standard_errors = cojo::Vector<Scalar>::Constant(1, Scalar(41.0));
        cojo::Vector<Scalar> pvalues = cojo::Vector<Scalar>::Constant(1, Scalar(42.0));
        int conditional_calls = 0, insert_calls = 0;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                conditional_calls++;
                callback_effects.resize(0);
                se.resize(0);
                callback_pvalues.resize(0);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>&, int) {
                insert_calls++;
                return true;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(!cojo::select_entry(state, cutoff), "COJO empty entry accepted a candidate") ||
            !check(conditional_calls == 1 && insert_calls == 0, "COJO empty entry made wrong callbacks") ||
            !check(selected == std::vector<int>{2, 6}, "COJO empty entry changed selection") ||
            !check(remaining.empty(), "COJO empty entry changed remaining indices")) return false;
    }

    {
        std::vector<int> selected{6, 1};
        std::vector<int> remaining{10, 2, 8, 4};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        std::vector<int> events;
        std::vector<std::vector<int>> insert_selected, insert_remaining;
        const cojo::EntryConditional<Scalar> conditional_callback =
            [&](const std::vector<int>&, const std::vector<int>&, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                events.push_back(1000);
                callback_effects.resize(4);
                se.resize(4);
                callback_pvalues.resize(4);
                callback_effects << Scalar(20.0), Scalar(21.0), Scalar(22.0), Scalar(23.0);
                se << Scalar(24.0), Scalar(25.0), Scalar(26.0), Scalar(27.0);
                callback_pvalues << Scalar(0.4), Scalar(0.02), Scalar(0.001), Scalar(0.003);
            };
        const cojo::EntryInsert<Scalar> insert_callback =
            [&](const std::vector<int>& indices, int insert_index) {
                events.push_back(insert_index);
                insert_selected.push_back(indices);
                insert_remaining.push_back(remaining);
                return insert_index == 2;
            };
        cojo::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standard_errors,
            pvalues,
            conditional_callback,
            insert_callback,
        };
        if (!check(cojo::select_entry(state, cutoff), "COJO entry insertion retry failed")) return false;
        if (!check(events == std::vector<int>{1000, 8, 4, 2}, "COJO entry retry callback order differs") ||
            !check(insert_selected == std::vector<std::vector<int>>{{6, 1}, {6, 1}, {6, 1}},
                   "COJO entry retry insert saw mutated selected indices") ||
            !check(insert_remaining == std::vector<std::vector<int>>{
                                           {10, 2, 8, 4}, {10, 2, 4}, {10, 2}},
                   "COJO entry retry insert saw wrong remaining indices")) return false;
        if (!check(selected == std::vector<int>{1, 2, 6}, "COJO entry retry selection differs") ||
            !check(remaining == std::vector<int>{10}, "COJO entry retry remaining erasure differs")) return false;
        return check(effects.size() == 4 && effects[0] == Scalar(20.0) && effects[1] == Scalar(21.0) &&
                         effects[2] == Scalar(22.0) && effects[3] == Scalar(23.0),
                     "COJO entry retry effects differ") &&
               check(standard_errors.size() == 4 && standard_errors[0] == Scalar(24.0) &&
                         standard_errors[1] == Scalar(25.0) && standard_errors[2] == Scalar(26.0) &&
                         standard_errors[3] == Scalar(27.0),
                     "COJO entry retry SE differ") &&
               check(pvalues.size() == 4 && pvalues[0] == Scalar(0.4) && pvalues[1] == Scalar(0.02) &&
                         pvalues[2] == Scalar(0.001) && pvalues[3] == Scalar(0.003),
                     "COJO entry retry p-values differ");
    }
}

template <typename Scalar>
bool test_select_backward() {
    const double cutoff = 0.05;
    {
        std::vector<int> selected{3, 7, 11, 15};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        int removals = 0;
        std::vector<int> events, erased;
        std::vector<std::vector<int>> joint_selected, erase_selected;
        const std::vector<std::vector<double>> sequence{
            {0.2, 0.001, 0.4, 0.01},
            {0.5, 0.01, 0.2},
            {0.3, 0.2},
            {0.4},
        };
        const cojo::BackwardJoint<Scalar> joint_callback =
            [&](const std::vector<int>& indices, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                const auto call = static_cast<int>(joint_selected.size());
                joint_selected.push_back(indices);
                events.push_back(1000 + call);
                callback_effects.resize(indices.size());
                se.resize(indices.size());
                callback_pvalues.resize(indices.size());
                const int num_indices = static_cast<int>(indices.size());
                for (int i = 0; i < num_indices; i++) {
                    callback_effects[i] = Scalar(call * 10 + i);
                    se[i] = Scalar(call * 100 + i);
                    callback_pvalues[i] = Scalar(sequence[call][i]);
                }
            };
        const cojo::BackwardErase<Scalar> erase_callback =
            [&](const std::vector<int>& indices, int erase_index) {
                erase_selected.push_back(indices);
                erased.push_back(erase_index);
                events.push_back(erase_index);
            };
        cojo::BackwardState<Scalar> state{
            selected,
            effects,
            standard_errors,
            pvalues,
            removals,
            joint_callback,
            erase_callback,
        };
        cojo::select_backward(state, cutoff);
        if (!check(events == std::vector<int>{1000, 11, 1001, 3, 1002, 7, 1003, 15},
                   "COJO backward callback order differs")) return false;
        if (!check(erased == std::vector<int>{11, 3, 7, 15}, "COJO backward erased IDs differ")) return false;
        if (!check(erase_selected == std::vector<std::vector<int>>{
                                         {3, 7, 11, 15}, {3, 7, 15}, {7, 15}, {15}},
                   "COJO backward erase saw wrong selected indices")) return false;
        if (!check(joint_selected == std::vector<std::vector<int>>{
                                         {3, 7, 11, 15}, {3, 7, 15}, {7, 15}, {15}},
                   "COJO backward joint saw wrong selected indices")) return false;
        if (!check(removals == 4, "COJO backward removal counter differs")) return false;
        if (!check(selected.empty(), "COJO backward final selection is not empty")) return false;
        if (!check(effects.size() == 1 && effects[0] == Scalar(30.0),
                   "COJO backward final effect differs") ||
            !check(standard_errors.size() == 1 && standard_errors[0] == Scalar(300.0),
                   "COJO backward final SE differs") ||
            !check(pvalues.size() == 1 && pvalues[0] == Scalar(0.4),
                   "COJO backward final p-value differs")) return false;
    }

    {
        std::vector<int> selected{5, 9, 13};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        int removals = 0;
        std::vector<int> erased;
        std::vector<std::vector<int>> erase_selected;
        const std::vector<std::vector<double>> sequence{{0.9, 0.9, 0.1}, {0.02, 0.03}};
        int joint_calls = 0;
        const cojo::BackwardJoint<Scalar> joint_callback =
            [&](const std::vector<int>& indices, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                const int call = joint_calls++;
                callback_effects.resize(indices.size());
                se.resize(indices.size());
                callback_pvalues.resize(indices.size());
                const int num_indices = static_cast<int>(indices.size());
                for (int i = 0; i < num_indices; i++) {
                    callback_effects[i] = Scalar(call * 10 + i);
                    se[i] = Scalar(call * 100 + i);
                    callback_pvalues[i] = Scalar(sequence[call][i]);
                }
            };
        const cojo::BackwardErase<Scalar> erase_callback =
            [&](const std::vector<int>& indices, int erase_index) {
                erase_selected.push_back(indices);
                erased.push_back(erase_index);
            };
        cojo::BackwardState<Scalar> state{
            selected,
            effects,
            standard_errors,
            pvalues,
            removals,
            joint_callback,
            erase_callback,
        };
        cojo::select_backward(state, cutoff);
        if (!check(erased == std::vector<int>{5}, "COJO backward tie erased the wrong ID") ||
            !check(erase_selected == std::vector<std::vector<int>>{{5, 9, 13}},
                   "COJO backward tie erase saw wrong selected indices")) return false;
        if (!check(removals == 1, "COJO backward tie removal counter differs")) return false;
        if (!check(selected == std::vector<int>{9, 13}, "COJO backward tie final selection differs")) return false;
        if (!check(effects.size() == 2 && effects[0] == Scalar(10.0) && effects[1] == Scalar(11.0),
                   "COJO backward tie final effect differs") ||
            !check(standard_errors.size() == 2 && standard_errors[0] == Scalar(100.0) &&
                       standard_errors[1] == Scalar(101.0),
                   "COJO backward tie final SE differs") ||
            !check(pvalues.size() == 2 && pvalues[0] == Scalar(0.02) && pvalues[1] == Scalar(0.03),
                   "COJO backward tie final p-value differs")) return false;
    }

    {
        std::vector<int> selected{2, 4};
        cojo::Vector<Scalar> effects, standard_errors, pvalues;
        int removals = 0;
        int joint_calls = 0, erase_calls = 0;
        const double exact_cutoff = 0.25;
        const cojo::BackwardJoint<Scalar> joint_callback =
            [&](const std::vector<int>& indices, cojo::Vector<Scalar>& callback_effects,
                cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
                joint_calls++;
                callback_effects.resize(indices.size());
                se.resize(indices.size());
                callback_pvalues.resize(indices.size());
                const int num_indices = static_cast<int>(indices.size());
                for (int i = 0; i < num_indices; i++) {
                    callback_effects[i] = Scalar(i + 1);
                    se[i] = Scalar(i + 2);
                    callback_pvalues[i] = Scalar(exact_cutoff);
                }
            };
        const cojo::BackwardErase<Scalar> erase_callback =
            [&](const std::vector<int>&, int) { erase_calls++; };
        cojo::BackwardState<Scalar> state{
            selected,
            effects,
            standard_errors,
            pvalues,
            removals,
            joint_callback,
            erase_callback,
        };
        cojo::select_backward(state, exact_cutoff);
        if (!check(joint_calls == 1 && erase_calls == 0, "COJO backward cutoff equality made calls") ||
            !check(removals == 0, "COJO backward cutoff equality removed SNPs") ||
            !check(selected == std::vector<int>{2, 4}, "COJO backward cutoff equality changed selection")) return false;
        if (!check(effects.size() == 2 && effects[0] == Scalar(1.0) && effects[1] == Scalar(2.0),
                   "COJO backward cutoff equality effect differs") ||
            !check(standard_errors.size() == 2 && standard_errors[0] == Scalar(2.0) &&
                       standard_errors[1] == Scalar(3.0),
                   "COJO backward cutoff equality SE differs") ||
            !check(pvalues.size() == 2 && pvalues[0] == Scalar(exact_cutoff) && pvalues[1] == Scalar(exact_cutoff),
                   "COJO backward cutoff equality p-value differs")) return false;
    }

    {
        std::vector<int> selected;
        cojo::Vector<Scalar> effects = cojo::Vector<Scalar>::Constant(2, Scalar(42.0));
        cojo::Vector<Scalar> standard_errors = cojo::Vector<Scalar>::Constant(2, Scalar(43.0));
        cojo::Vector<Scalar> pvalues = cojo::Vector<Scalar>::Constant(2, Scalar(44.0));
        int removals = 7;
        int joint_calls = 0, erase_calls = 0;
        const cojo::BackwardJoint<Scalar> joint_callback =
            [&](const std::vector<int>&, cojo::Vector<Scalar>&, cojo::Vector<Scalar>&,
                cojo::Vector<Scalar>&) { joint_calls++; };
        const cojo::BackwardErase<Scalar> erase_callback =
            [&](const std::vector<int>&, int) { erase_calls++; };
        cojo::BackwardState<Scalar> state{
            selected,
            effects,
            standard_errors,
            pvalues,
            removals,
            joint_callback,
            erase_callback,
        };
        cojo::select_backward(state, cutoff);
        return check(joint_calls == 0 && erase_calls == 0, "COJO backward empty selection made calls") &&
               check(removals == 7, "COJO backward empty selection changed the counter") &&
               check(effects.size() == 2 && effects[0] == Scalar(42.0) && effects[1] == Scalar(42.0),
                     "COJO backward empty selection changed effects") &&
               check(standard_errors.size() == 2 && standard_errors[0] == Scalar(43.0) &&
                         standard_errors[1] == Scalar(43.0),
                     "COJO backward empty selection changed SE") &&
               check(pvalues.size() == 2 && pvalues[0] == Scalar(44.0) && pvalues[1] == Scalar(44.0),
                     "COJO backward empty selection changed p-values");
    }
}

template <typename Scalar>
struct StepwiseFixture {
    std::vector<int> selected_, remaining_;
    cojo::Vector<Scalar> effects_, standard_errors_, pvalues_;
    cojo::Vector<Scalar> marginal_chisq_, marginal_pvalues_;
    int include_count_;
    double cutoff_;
    int algorithm_;
    uint64_t top_snps_;
    std::vector<int> events_;
    std::vector<std::vector<int>> entry_selected_, entry_remaining_, backward_selected_;
    bool aliases_ = true;
    std::function<bool(std::vector<int>&, std::vector<int>&)> entry_action_;
    std::function<void(std::vector<int>&)> backward_action_;
    cojo::StepwiseEntry<Scalar> entry_callback_;
    cojo::StepwiseBackward<Scalar> backward_callback_;

    StepwiseFixture(const std::vector<int>& initial_selected, const cojo::Vector<Scalar>& chisq,
                    const cojo::Vector<Scalar>& pvalue, int count, double p_cutoff,
                    int selection_algorithm, uint64_t top) : selected_(initial_selected), effects_(cojo::Vector<Scalar>::Constant(2, Scalar(-1.0))),
                                                             standard_errors_(cojo::Vector<Scalar>::Constant(2, Scalar(-2.0))),
                                                             pvalues_(cojo::Vector<Scalar>::Constant(2, Scalar(-3.0))),
                                                             marginal_chisq_(chisq), marginal_pvalues_(pvalue), include_count_(count), cutoff_(p_cutoff),
                                                             algorithm_(selection_algorithm), top_snps_(top) {
        entry_callback_ = [this](std::vector<int>& indices, std::vector<int>& candidates,
                                 cojo::Vector<Scalar>& callback_effects, cojo::Vector<Scalar>& se,
                                 cojo::Vector<Scalar>& callback_pvalues) {
            const auto call = static_cast<int>(entry_selected_.size());
            events_.push_back(1);
            entry_selected_.push_back(indices);
            entry_remaining_.push_back(candidates);
            aliases_ = aliases_ && &indices == &selected_ && &candidates == &remaining_ &&
                       &callback_effects == &effects_ && &se == &standard_errors_ && &callback_pvalues == &pvalues_;
            callback_effects = cojo::Vector<Scalar>::Constant(1, Scalar(10 + call));
            standard_errors_ = cojo::Vector<Scalar>::Constant(1, Scalar(20 + call));
            callback_pvalues = cojo::Vector<Scalar>::Constant(1, Scalar(30 + call));
            if (entry_action_) return entry_action_(indices, candidates);
            return false;
        };
        backward_callback_ = [this](std::vector<int>& indices, cojo::Vector<Scalar>& callback_effects,
                                    cojo::Vector<Scalar>& se, cojo::Vector<Scalar>& callback_pvalues) {
            const auto call = static_cast<int>(backward_selected_.size());
            events_.push_back(2);
            backward_selected_.push_back(indices);
            aliases_ = aliases_ && &indices == &selected_ && &callback_effects == &effects_ &&
                       &se == &standard_errors_ && &callback_pvalues == &pvalues_;
            callback_effects = cojo::Vector<Scalar>::Constant(1, Scalar(100 + call));
            standard_errors_ = cojo::Vector<Scalar>::Constant(1, Scalar(200 + call));
            callback_pvalues = cojo::Vector<Scalar>::Constant(1, Scalar(300 + call));
            if (backward_action_) backward_action_(indices);
        };
    }

    cojo::StepwiseState<Scalar> state() {
        return {selected_, remaining_, effects_, standard_errors_, pvalues_, marginal_chisq_,
                marginal_pvalues_, include_count_, cutoff_, algorithm_, top_snps_, entry_callback_,
                backward_callback_};
    }
};

template <typename Scalar>
bool test_select_stepwise() {
    {
        cojo::Vector<Scalar> chisq(8), pvalues(8);
        chisq << 8.0, 8.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0;
        pvalues << 0.05, 0.01, 0.01, 0.5, 0.5, 0.5, 0.5, 0.5;
        StepwiseFixture<Scalar> fixture({8}, chisq, pvalues, 3, 0.05, 1, 100);
        fixture.remaining_.push_back(7);
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_.empty(), "COJO stepwise initial rejection made callbacks") ||
            !check(fixture.selected_ == std::vector<int>{8},
                   "COJO stepwise initial rejection changed selection") ||
            !check(fixture.remaining_ == std::vector<int>{7, 0, 1, 2},
                   "COJO stepwise initial rejection did not append remaining indices") ||
            !check(fixture.aliases_ && state.algorithm_ == 1,
                   "COJO stepwise initial rejection changed aliases or algorithm")) return false;
        if (!check(fixture.effects_.size() == 2 && fixture.effects_[0] == Scalar(-1.0) &&
                       fixture.effects_[1] == Scalar(-1.0),
                   "COJO stepwise initial rejection changed effects") ||
            !check(fixture.standard_errors_.size() == 2 && fixture.standard_errors_[0] == Scalar(-2.0) &&
                       fixture.standard_errors_[1] == Scalar(-2.0),
                   "COJO stepwise initial rejection changed SE") ||
            !check(fixture.pvalues_.size() == 2 && fixture.pvalues_[0] == Scalar(-3.0) &&
                       fixture.pvalues_[1] == Scalar(-3.0),
                   "COJO stepwise initial rejection changed p-values")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues << 0.001, 0.001, 0.001;
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.05, 0, 100);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected != std::vector<int>{0}) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1, 1, 2},
                   "COJO stepwise forward switch callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}, {0, 1}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2}, {2}},
                   "COJO stepwise forward switch entry inputs differ") ||
            !check(fixture.backward_selected_ == std::vector<std::vector<int>>{{0, 1}},
                   "COJO stepwise forward switch did not make one final backward call") ||
            !check(state.algorithm_ == 0 && fixture.algorithm_ == 0,
                   "COJO stepwise forward switch wrote back the algorithm") ||
            !check(fixture.aliases_, "COJO stepwise forward switch changed output aliases")) return false;
        if (!check(fixture.selected_ == std::vector<int>{0, 1} &&
                       fixture.remaining_ == std::vector<int>{2},
                   "COJO stepwise forward switch selection differs") ||
            !check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(100.0) &&
                       fixture.standard_errors_[0] == Scalar(200.0) && fixture.pvalues_[0] == Scalar(300.0),
                   "COJO stepwise forward switch outputs differ")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(4), pvalues(4);
        chisq << 9.0, 8.0, 7.0, 6.0;
        pvalues = cojo::Vector<Scalar>::Constant(4, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 4, 0.001, 0, 100);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected.size() >= 3) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1, 2, 1, 2, 1},
                   "COJO true stepwise callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}, {0, 1}, {0, 1, 2}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2, 3}, {2, 3}, {3}},
                   "COJO true stepwise entry inputs differ") ||
            !check(fixture.backward_selected_ == std::vector<std::vector<int>>{{0, 1}, {0, 1, 2}},
                   "COJO true stepwise inner backward calls differ") ||
            !check(state.algorithm_ == 0 && fixture.aliases_,
                   "COJO true stepwise changed algorithm or aliases")) return false;
        if (!check(fixture.selected_ == std::vector<int>{0, 1, 2} &&
                       fixture.remaining_ == std::vector<int>{3},
                   "COJO true stepwise selection differs") ||
            !check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(12.0) &&
                       fixture.standard_errors_[0] == Scalar(22.0) && fixture.pvalues_[0] == Scalar(32.0),
                   "COJO true stepwise outputs differ")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues = cojo::Vector<Scalar>::Constant(3, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.001, 1, 100);
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1},
                   "COJO stepwise entry rejection did not break immediately") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2}} &&
                       fixture.backward_selected_.empty(),
                   "COJO stepwise entry rejection callback inputs differ") ||
            !check(fixture.selected_ == std::vector<int>{0} &&
                       fixture.remaining_ == std::vector<int>{1, 2},
                   "COJO stepwise entry rejection changed selection") ||
            !check(fixture.aliases_, "COJO stepwise entry rejection changed aliases")) return false;
        if (!check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(10.0) &&
                       fixture.standard_errors_[0] == Scalar(20.0) && fixture.pvalues_[0] == Scalar(30.0),
                   "COJO stepwise entry rejection outputs differ")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(4), pvalues(4);
        chisq << 9.0, 8.0, 6.0, 7.0;
        pvalues = cojo::Vector<Scalar>::Constant(4, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 4, 0.001, 0, 100);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected != std::vector<int>{0}) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        fixture.backward_action_ = [](std::vector<int>& selected) { selected.clear(); };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1, 2, 1},
                   "COJO stepwise reselection callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}, {3}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2, 3}, {2}},
                   "COJO stepwise reselection did not choose the largest remaining chisq") ||
            !check(fixture.backward_selected_ == std::vector<std::vector<int>>{{0, 1}},
                   "COJO stepwise reselection made an unexpected backward call") ||
            !check(fixture.selected_ == std::vector<int>{3} &&
                       fixture.remaining_ == std::vector<int>{2},
                   "COJO stepwise reselection final indices differ") ||
            !check(fixture.aliases_, "COJO stepwise reselection changed aliases")) return false;
        if (!check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(11.0) &&
                       fixture.standard_errors_[0] == Scalar(21.0) && fixture.pvalues_[0] == Scalar(31.0),
                   "COJO stepwise reselection outputs differ")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues = cojo::Vector<Scalar>::Constant(3, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.001, 0, 100);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        fixture.backward_action_ = [](std::vector<int>& selected) {
            if (selected == std::vector<int>{0, 1}) selected.clear();
        };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1, 2, 2},
                   "COJO stepwise remain-only post-loop callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2}},
                   "COJO stepwise remain-only reselection called entry") ||
            !check(fixture.backward_selected_ == std::vector<std::vector<int>>{{0, 1}, {2}},
                   "COJO stepwise remain-only post-loop backward inputs differ") ||
            !check(fixture.selected_ == std::vector<int>{2} && fixture.remaining_.empty(),
                   "COJO stepwise remain-only final indices differ") ||
            !check(fixture.aliases_, "COJO stepwise remain-only path changed aliases")) return false;
        if (!check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(101.0) &&
                       fixture.standard_errors_[0] == Scalar(201.0) && fixture.pvalues_[0] == Scalar(301.0),
                   "COJO stepwise remain-only outputs differ")) return false;
    }

    {
        // The fourth entry grows the selection from four to five SNPs, reaching the
        // periodic progress branch (5 % 5 == 0 with prev_num == 4).
        cojo::Vector<Scalar> chisq(6), pvalues(6);
        chisq << 9.0, 8.0, 7.0, 6.0, 5.0, 4.0;
        pvalues = cojo::Vector<Scalar>::Constant(6, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 6, 0.001, 1, 100);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected.size() >= 5) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1, 1, 1, 1, 1},
                   "COJO stepwise five-SNP progress callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{
                                                  {0}, {0, 1}, {0, 1, 2}, {0, 1, 2, 3}, {0, 1, 2, 3, 4}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2, 3, 4, 5}, {2, 3, 4, 5}, {3, 4, 5}, {4, 5}, {5}},
                   "COJO stepwise five-SNP progress entry inputs differ") ||
            !check(fixture.backward_selected_.empty(), "COJO stepwise five-SNP progress made a backward call") || !check(fixture.selected_ == std::vector<int>{0, 1, 2, 3, 4} && fixture.remaining_ == std::vector<int>{5}, "COJO stepwise five-SNP progress selection differs") || !check(state.algorithm_ == 1 && fixture.aliases_, "COJO stepwise five-SNP progress changed algorithm or aliases")) return false;
        if (!check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(14.0) &&
                       fixture.standard_errors_[0] == Scalar(24.0) && fixture.pvalues_[0] == Scalar(34.0),
                   "COJO stepwise five-SNP progress outputs differ")) return false;
    }

    {
        cojo::Vector<Scalar> chisq(5), pvalues(5);
        chisq << 9.0, 8.0, 7.0, 6.0, 5.0;
        pvalues = cojo::Vector<Scalar>::Constant(5, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 5, 0.001, 1, 2);
        fixture.entry_action_ = [](std::vector<int>& selected, std::vector<int>& remaining) {
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const cojo::StepwiseState<Scalar> state = fixture.state();
        cojo::select_stepwise(state);
        if (!check(fixture.events_ == std::vector<int>{1},
                   "COJO stepwise topSNPs termination callback order differs") ||
            !check(fixture.entry_selected_ == std::vector<std::vector<int>>{{0}} &&
                       fixture.entry_remaining_ == std::vector<std::vector<int>>{{1, 2, 3, 4}} &&
                       fixture.backward_selected_.empty(),
                   "COJO stepwise topSNPs termination inputs differ") ||
            !check(fixture.selected_ == std::vector<int>{0, 1} &&
                       fixture.remaining_ == std::vector<int>{2, 3, 4},
                   "COJO stepwise topSNPs termination indices differ") ||
            !check(fixture.aliases_, "COJO stepwise topSNPs termination changed aliases")) return false;
        return check(fixture.effects_.size() == 1 && fixture.effects_[0] == Scalar(10.0) &&
                         fixture.standard_errors_[0] == Scalar(20.0) && fixture.pvalues_[0] == Scalar(30.0),
                     "COJO stepwise topSNPs termination outputs differ");
    }
}

} // namespace

int main() {
    return test_partition_given() && test_write_given() && test_write_conditional() && test_write_joint() &&
                   test_summary_moments<float>() && test_summary_moments<double>() &&
                   test_write_ld<float>() && test_write_ld<double>() &&
                   test_genotype_cache<float>() && test_genotype_cache<double>() &&
                   test_ld<float>() && test_ld<double>() && test_precision<float>() && test_precision<double>() &&
                   test_joint_zero_b_ni_diagonal<float>() && test_joint_zero_b_ni_diagonal<double>() &&
                   test_select_entry<float>() && test_select_entry<double>() &&
                   test_select_backward<float>() && test_select_backward<double>() &&
                   test_select_stepwise<float>() && test_select_stepwise<double>() &&
                   test_initialize_b<float>() && test_initialize_b<double>() &&
                   test_initialize_z<float>() && test_initialize_z<double>() &&
                   test_insert_b_and_z<float>() && test_insert_b_and_z<double>() &&
                   test_insert_b_and_z_collinear_failure<float>() && test_insert_b_and_z_collinear_failure<double>() &&
                   test_insert_b_and_z_empty_z<float>() && test_insert_b_and_z_empty_z<double>() &&
                   test_erase_b_and_z<float>() && test_erase_b_and_z<double>() &&
                   test_erase_b_and_z_empty_z<float>() && test_erase_b_and_z_empty_z<double>() &&
                   test_erase_b_and_z_to_empty<float>() && test_erase_b_and_z_to_empty<double>()
               ? 0
               : 1;
}
