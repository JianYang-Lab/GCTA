#include "analysis/pca/PCAdjust.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance = 1e-12) {
    return std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected));
}

bool test_write_adjusted() {
    const std::vector<pc_adjust::AdjustedRecord> records{
        {"rsC", "A", "G", 0.25, -0.125, 0.05, 0.001, 1234, 0.5, -0.75},
        {"rsA", "C", "T", 0.4, 0.2, 0.1, 0.05, 2000, -0.3, 0.6}};
    std::ostringstream out;
    pc_adjust::write_adjusted(out, records);
    const std::string expected =
        "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx\n"
        "rsC\tA\tG\t0.25\t-0.125\t0.05\t0.001\t1234\t0.5\t-0.75\n"
        "rsA\tC\tT\t0.4\t0.2\t0.1\t0.05\t2000\t-0.3\t0.6\n";
    if (!check(out.str() == expected, "PC-adjust adjusted effect table differs")) return false;

    std::ostringstream empty;
    pc_adjust::write_adjusted(empty, {});
    return check(empty.str() == "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx\n",
                 "PC-adjust empty adjusted effect table header differs");
}

bool test_read_first_column() {
    std::istringstream input("rsA\t0.1\t0.2\nrsB 0.3\nrsC\n  rsD \t extra\nrsE\t\n");
    std::vector<int> warnings;
    std::vector<std::string> tokens;
    pc_adjust::read_first_column(
        input,
        [&warnings](int line_number) { warnings.push_back(line_number); },
        [&tokens](const std::string& token) { tokens.push_back(token); });
    if (!check(tokens == std::vector<std::string>({"rsA", "rsB", "rsC", "rsD", "rsE"}),
               "PC-adjust first-column token order differs")) return false;
    if (!check(warnings == std::vector<int>({1, 2, 4}),
               "PC-adjust first-column warning line numbers differ")) return false;

    std::istringstream single_column("rsF\nrsG \n\trsH\t\n");
    warnings.clear();
    tokens.clear();
    pc_adjust::read_first_column(
        single_column,
        [&warnings](int line_number) { warnings.push_back(line_number); },
        [&tokens](const std::string& token) { tokens.push_back(token); });
    if (!check(tokens == std::vector<std::string>({"rsF", "rsG", "rsH"}),
               "PC-adjust single-column token order differs")) return false;
    return check(warnings.empty(), "PC-adjust single-column input warned");
}

bool test_update_snp_freq() {
    const std::vector<std::string> meta_names{"rsA", "rsB", "rsC", "rsD", "rsE"};
    const std::vector<int> remain{2, 0, 4, 3, 1};
    const std::map<std::string, int> snp_name_map{{"rsC", 1}};
    const std::vector<double> reference_freq{0.8, 0.3};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Eigen::MatrixXd meta_freq = Eigen::MatrixXd::Constant(5, 3, nan);
    std::vector<std::vector<bool>> snp_flags(3, std::vector<bool>(5, false));

    meta_freq(2, 0) = 0.8;
    meta_freq(2, 2) = 0.7;
    snp_flags[0][2] = snp_flags[1][2] = snp_flags[2][2] = true;

    meta_freq(0, 0) = 0.2;
    meta_freq(0, 2) = 0.9;
    snp_flags[0][0] = snp_flags[1][0] = true;

    meta_freq(4, 2) = 0.9;
    snp_flags[0][4] = snp_flags[1][4] = true;

    meta_freq(3, 1) = 0.35;
    snp_flags[0][3] = snp_flags[1][3] = snp_flags[2][3] = true;

    meta_freq(1, 2) = 0.6;
    snp_flags[0][1] = snp_flags[1][1] = true;

    const auto meta_names_copy = meta_names;
    const auto remain_copy = remain;
    const auto snp_name_map_copy = snp_name_map;
    const auto reference_freq_copy = reference_freq;
    const auto snp_flags_copy = snp_flags;

    const std::vector<std::string> missing = pc_adjust::update_snp_freq(
        meta_names, remain, snp_name_map, reference_freq, meta_freq, snp_flags, 3);

    if (!check(missing == std::vector<std::string>({"rsE", "rsB"}),
               "PC-adjust missing-frequency SNP order differs")) return false;
    for (int j = 0; j < 3; j++) {
        if (!check(close(meta_freq(2, j), 0.15), "PC-adjust reference frequency did not take priority")) return false;
    }
    if (!check(close(meta_freq(0, 0), 0.2) && close(meta_freq(0, 1), 0.2) && close(meta_freq(0, 2), 0.9),
               "PC-adjust summary fallback, NaN filling, or invalid-flag preservation differs") ||
        !check(close(meta_freq(3, 0), 0.0) && close(meta_freq(3, 1), 0.35) && close(meta_freq(3, 2), 0.35),
               "PC-adjust first available summary frequency or NaN filling differs") ||
        !check(close(meta_freq(4, 0), 0.0) && close(meta_freq(4, 1), 0.0) && close(meta_freq(4, 2), 0.9),
               "PC-adjust no-information frequency update or invalid-flag preservation differs") ||
        !check(close(meta_freq(1, 0), 0.0) && close(meta_freq(1, 1), 0.0) && close(meta_freq(1, 2), 0.6),
               "PC-adjust no-information SNP mutation differs")) return false;
    return check(meta_names == meta_names_copy && remain == remain_copy && snp_name_map == snp_name_map_copy &&
                     reference_freq == reference_freq_copy && snp_flags == snp_flags_copy,
                 "PC-adjust frequency update modified an input other than metaFreq");
}

bool test_restrict_effects() {
    const std::vector<std::string> snp_names{"rsA", "rsB", "rsC", "rsD"};
    const std::vector<int> remain{2, 0, 3};
    const std::map<std::string, int> meta_snp_name_map{
        {"rsA", 4}, {"rsB", 1}, {"rsC", 0}, {"rsD", 2}};
    Eigen::MatrixXd freq(5, 3), beta(5, 3), se(5, 3), sample_sizes(5, 3);
    freq << 100, 101, 102,
        110, 111, 112,
        120, 121, 122,
        130, 131, 132,
        140, 141, 142;
    beta << 1, 11, 21,
        2, 12, 22,
        3, 13, 23,
        4, 14, 24,
        5, 15, 25;
    se << 0.1, 1.1, 2.1,
        0.2, 1.2, 2.2,
        0.3, 1.3, 2.3,
        0.4, 1.4, 2.4,
        0.5, 1.5, 2.5;
    sample_sizes << 1001, 1002, 1003,
        2001, 2002, 2003,
        3001, 3002, 3003,
        4001, 4002, 4003,
        5001, 5002, 5003;
    Eigen::VectorXd bzy = Eigen::VectorXd::Constant(7, 99.0);
    Eigen::VectorXd bzy_se = Eigen::VectorXd::Constant(6, 99.0);
    Eigen::VectorXd bzy_n = Eigen::VectorXd::Constant(5, 99.0);

    pc_adjust::restrict_effects(meta_snp_name_map, snp_names, remain, freq, beta, se, sample_sizes,
                                bzy, bzy_se, bzy_n, 2);

    Eigen::MatrixXd expected_freq(3, 1), expected_beta(3, 2), expected_se(3, 2), expected_n(3, 2);
    expected_freq << 101, 141, 121;
    expected_beta << 11, 21,
        15, 25,
        13, 23;
    expected_se << 1.1, 2.1,
        1.5, 2.5,
        1.3, 2.3;
    expected_n << 1002, 1003,
        5002, 5003,
        3002, 3003;
    Eigen::VectorXd expected_bzy(3), expected_bzy_se(3), expected_bzy_n(3);
    expected_bzy << 1, 5, 3;
    expected_bzy_se << 0.1, 0.5, 0.3;
    expected_bzy_n << 1001, 5001, 3001;

    if (!check(freq.rows() == 3 && freq.cols() == 1, "PC-adjust restricted frequency dimensions differ") ||
        !check(beta.rows() == 3 && beta.cols() == 2, "PC-adjust restricted beta dimensions differ") ||
        !check(se.rows() == 3 && se.cols() == 2, "PC-adjust restricted SE dimensions differ") ||
        !check(sample_sizes.rows() == 3 && sample_sizes.cols() == 2, "PC-adjust restricted sample-size dimensions differ") ||
        !check(bzy.size() == 3 && bzy_se.size() == 3 && bzy_n.size() == 3,
               "PC-adjust restricted target vector dimensions differ")) return false;
    for (int i = 0; i < 3; i++) {
        if (!check(close(freq(i, 0), expected_freq(i, 0)), "PC-adjust restricted frequency value differs") ||
            !check(close(bzy(i), expected_bzy(i)), "PC-adjust restricted target beta value differs") ||
            !check(close(bzy_se(i), expected_bzy_se(i)), "PC-adjust restricted target SE value differs") ||
            !check(close(bzy_n(i), expected_bzy_n(i)), "PC-adjust restricted target sample size differs")) return false;
        for (int j = 0; j < 2; j++) {
            if (!check(close(beta(i, j), expected_beta(i, j)), "PC-adjust restricted covariate beta value differs") ||
                !check(close(se(i, j), expected_se(i, j)), "PC-adjust restricted covariate SE value differs") ||
                !check(close(sample_sizes(i, j), expected_n(i, j)), "PC-adjust restricted covariate sample size differs")) return false;
        }
    }
    return true;
}

bool test_estimate_sample_size() {
    const std::vector<int> remain{4, 1, 3};
    Eigen::VectorXd freq(6), beta(6), se(6);
    freq << 0.3, 0.2, 0.45, 0.4, 0.1, 0.25;
    beta << 0.8, 0.4, -0.3, 0.3, 0.2, -0.5;
    se << 0.2, 0.1, 0.12, 0.15, 0.08, 0.11;
    const Eigen::VectorXd freq_copy = freq, beta_copy = beta, se_copy = se;
    Eigen::VectorXd sample_sizes = Eigen::VectorXd::Constant(6, 99.0);
    const double phenotypic_variance = 2.0;

    const double n_o = pc_adjust::estimate_sample_size(remain, freq, beta, se, sample_sizes, phenotypic_variance);

    Eigen::VectorXd expected = Eigen::VectorXd::Zero(6);
    for (int index : remain) {
        const double vf = 2 * freq_copy(index) * (1 - freq_copy(index));
        expected(index) = (phenotypic_variance - vf * beta_copy(index) * beta_copy(index)) /
                              (vf * se_copy(index) * se_copy(index)) +
                          1.0;
    }
    if (!check(sample_sizes.size() == 6, "PC-adjust sample-size vector was resized")) return false;
    const int num_sample_sizes = static_cast<int>(sample_sizes.size());
    for (int i = 0; i < num_sample_sizes; i++) {
        if (!check(close(sample_sizes(i), expected(i)), "PC-adjust per-SNP sample size differs")) return false;
    }
    for (int i : {0, 2, 5}) {
        if (!check(sample_sizes(i) == 0.0, "PC-adjust non-remaining sample size was not zeroed")) return false;
    }
    const double expected_median = (expected(2) + expected(3)) / 2.0;
    return check(close(n_o, expected_median), "PC-adjust median excluded zeroed entries") &&
           check((freq.array() == freq_copy.array()).all() && (beta.array() == beta_copy.array()).all() &&
                     (se.array() == se_copy.array()).all(),
                 "PC-adjust sample-size estimation modified an input");
}

bool test_estimate_pc_effect() {
    const std::vector<int> remain{3, 0, 2};
    Eigen::VectorXd bzy(5), bzy_freq(5), bzx(5), bzx_freq(5), bzx_n(5);
    bzy << 0.7, -0.2, 0.4, -0.6, 0.9;
    bzy_freq << 0.25, 0.4, 0.1, 0.3, 0.2;
    bzx << 1.1, 0.8, -0.5, 1.4, 0.6;
    bzx_freq << 0.2, 0.5, 0.3, 0.4, 0.1;
    bzx_n << 1000.0, 1100.0, 900.0, 1200.0, 1050.0;
    const Eigen::VectorXd bzy_copy = bzy, bzy_freq_copy = bzy_freq, bzx_copy = bzx;
    const Eigen::VectorXd bzx_freq_copy = bzx_freq, bzx_n_copy = bzx_n;
    const double n_o = 1400.0;
    const int total_marker_count = 7;
    const double eigenvalue = 2.5;

    double expected_sum = 0.0;
    Eigen::VectorXd expected_bzx = bzx_copy;
    for (int index : remain) {
        const double vf1 = 2 * bzx_freq_copy(index) * (1 - bzx_freq_copy(index));
        const double vf2 = 2 * bzy_freq_copy(index) * (1 - bzy_freq_copy(index));
        const double b1 = std::sqrt(vf1) * bzx_copy(index);
        const double b2 = std::sqrt(vf2) * bzy_copy(index);
        expected_sum += b1 * b2 * bzx_n_copy(index);
        expected_bzx(index) = b1;
    }
    const double expected = expected_sum * (n_o / ((double)total_marker_count * eigenvalue));
    const double actual = pc_adjust::estimate_pc_effect(
        remain, bzy, bzy_freq, bzx, bzx_freq, bzx_n, n_o, total_marker_count, eigenvalue);

    if (!check(close(actual, expected), "PC-adjust bxy sum or scaling differs")) return false;
    const int num_markers = static_cast<int>(bzx.size());
    for (int i = 0; i < num_markers; i++) {
        if (!check(close(bzx(i), expected_bzx(i)), "PC-adjust bzx standardization or mutation differs")) return false;
    }
    return check(bzx(1) == bzx_copy(1) && bzx(4) == bzx_copy(4),
                 "PC-adjust effect estimation modified a non-remaining bzx entry") &&
           check((bzy.array() == bzy_copy.array()).all() &&
                     (bzy_freq.array() == bzy_freq_copy.array()).all() &&
                     (bzx_freq.array() == bzx_freq_copy.array()).all() &&
                     (bzx_n.array() == bzx_n_copy.array()).all(),
                 "PC-adjust effect estimation modified an input other than bzx");
}

bool test_window_end() {
    const std::vector<int> remain{0, 1, 2};
    const std::vector<int> chromosomes{1, 1, 1};
    const std::vector<int> positions{100, 200, 300};
    if (!check(pc_adjust::window_end(-1, remain, chromosomes, positions, 1000) == 2,
               "PC-adjust negative window start did not return the final SNP") ||
        !check(pc_adjust::window_end(3, remain, chromosomes, positions, 1000) == 2,
               "PC-adjust too-large window start did not return the final SNP")) return false;

    const std::vector<int> singleton{0};
    if (!check(pc_adjust::window_end(0, singleton, chromosomes, positions, 1000) == 0,
               "PC-adjust singleton window end differs")) return false;

    const std::vector<int> contiguous_positions{100, 200, 300, 400};
    const std::vector<int> contiguous_remain{0, 1, 2, 3};
    const std::vector<int> contiguous_chromosomes{1, 1, 1, 1};
    if (!check(pc_adjust::window_end(0, contiguous_remain, contiguous_chromosomes, contiguous_positions, 150) == 1,
               "PC-adjust contiguous same-chromosome window end differs") ||
        !check(pc_adjust::window_end(0, remain, chromosomes, positions, 100) == 0,
               "PC-adjust window included a SNP at exactly the window size")) return false;

    const std::vector<int> chromosome_break{1, 2};
    const std::vector<int> chromosome_break_remain{0, 1};
    if (!check(pc_adjust::window_end(0, chromosome_break_remain, chromosome_break, positions, 1000) == 0,
               "PC-adjust window crossed a chromosome boundary")) return false;

    return check(pc_adjust::window_end(0, remain, chromosomes, positions, 1000) == 2,
                 "PC-adjust window did not stop at the end of data");
}

bool test_adjust_single_window() {
    const int sample_count = 6;
    Eigen::MatrixXd genotypes(3, 6);
    genotypes << 2, 2, 2, 0, 0, 0,
        0, 1, 2, 1, 0, 2,
        2, 1, 0, 2, 0, 1;
    const std::vector<int> include{0, 1, 2};
    const std::vector<int> chromosomes{1, 1, 1};
    const std::vector<int> positions{100, 200, 300};
    Eigen::MatrixXd meta_beta(3, 2), meta_n(3, 2);
    meta_beta << 0.10, 0.20,
        -0.15, 0.05,
        0.25, -0.10;
    meta_n << 1000, 900,
        1100, 950,
        1200, 1000;
    const std::vector<double> eigenvalues{2.0, 3.0};
    Eigen::VectorXd bzy(3), bxy_hat(2);
    bzy << 0.5, -0.3, 0.8;
    bxy_hat << 0.004, -0.0025;

    Eigen::VectorXd bzy_adj = Eigen::VectorXd::Constant(3, 12345.0);
    Eigen::VectorXd bzx_hat = Eigen::VectorXd::Constant(3, -12345.0);
    std::vector<int> calls, callback_sizes;
    const auto reader = [&](int marker, Eigen::VectorXd& values) {
        calls.push_back(marker);
        callback_sizes.push_back(values.size());
        values = genotypes.row(marker).transpose();
        values.array() -= values.mean();
    };

    const pc_adjust::Input input{include, chromosomes, positions, meta_beta, meta_n, eigenvalues,
                                 sample_count, 1000};
    pc_adjust::adjust(input, reader, bzy, bxy_hat, bzy_adj, bzx_hat);

    Eigen::VectorXd expected_adj(3), expected_bzx(3);
    expected_adj << 0.48478548451374537, -0.0985985995265814, 0.5109028085340115;
    expected_bzx << 33.47193406976015, -35.714974640621655, 49.690399499995344;
    if (!check(bzy_adj.size() == 3 && bzx_hat.size() == 3,
               "PC-adjust single-window output dimensions differ") ||
        !check(calls == std::vector<int>({0, 1, 2, 0, 1, 2}),
               "PC-adjust single-window callback marker order or count differs") ||
        !check(callback_sizes == std::vector<int>(6, sample_count),
               "PC-adjust single-window callback vector size differs")) return false;
    for (int i = 0; i < 3; i++) {
        if (!check(close(bzy_adj(i), expected_adj(i)),
                   "PC-adjust single-window adjusted beta differs") ||
            !check(close(bzx_hat(i), expected_bzx(i)),
                   "PC-adjust single-window covariate effect differs")) return false;
    }
    return true;
}

bool test_adjust_multiple_windows() {
    const int sample_count = 6;
    Eigen::MatrixXd genotypes(12, 6);
    genotypes << 2, 2, 2, 0, 0, 0,
        0, 1, 2, 1, 0, 2,
        2, 1, 0, 2, 0, 1,
        2, 2, 0, 1, 1, 0,
        2, 2, 1, 1, 0, 0,
        2, 2, 0, 0, 1, 1,
        1, 2, 1, 1, 0, 1,
        1, 1, 1, 2, 1, 0,
        2, 1, 0, 1, 2, 0,
        0, 2, 1, 1, 0, 2,
        1, 0, 2, 1, 2, 0,
        2, 0, 1, 0, 1, 2;
    const std::vector<int> include{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
    const std::vector<int> chromosomes{1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2};
    const std::vector<int> positions{100, 200, 1000, 1100, 2000, 2100,
                                     100, 200, 1000, 1100, 2000, 2100};
    Eigen::MatrixXd meta_beta(12, 2), meta_n(12, 2);
    meta_beta << 0.10, 0.20,
        -0.15, 0.05,
        0.25, -0.10,
        0.30, 0.15,
        -0.20, 0.08,
        0.12, -0.18,
        0.22, 0.11,
        -0.08, 0.24,
        0.18, -0.12,
        -0.05, 0.16,
        0.28, 0.06,
        0.14, -0.22;
    meta_n << 1000, 900,
        1100, 950,
        1200, 1000,
        1050, 1150,
        980, 1020,
        1120, 940,
        1010, 1080,
        990, 1060,
        1030, 970,
        1090, 1010,
        960, 1130,
        1140, 930;
    const std::vector<double> eigenvalues{2.0, 3.0};
    Eigen::VectorXd bzy(12), bxy_hat(2);
    bzy << 0.5, -0.3, 0.8, 0.1, -0.6, 0.4, 0.2, -0.9, 0.7, -0.4, 0.3, -0.2;
    bxy_hat << 0.004, -0.0025;

    Eigen::VectorXd bzy_adj = Eigen::VectorXd::Constant(12, 12345.0);
    Eigen::VectorXd bzx_hat = Eigen::VectorXd::Constant(12, -12345.0);
    std::vector<int> calls, callback_sizes;
    const auto reader = [&](int marker, Eigen::VectorXd& values) {
        calls.push_back(marker);
        callback_sizes.push_back(values.size());
        values = genotypes.row(marker).transpose();
        values.array() -= values.mean();
    };

    const pc_adjust::Input input{include, chromosomes, positions, meta_beta, meta_n, eigenvalues,
                                 sample_count, 150};
    pc_adjust::adjust(input, reader, bzy, bxy_hat, bzy_adj, bzx_hat);

    Eigen::VectorXd expected_adj(12), expected_bzx(12);
    expected_adj << 0.4432854444661727, -0.04701569457687921,
        0.633915274558711, -0.10271196883256845,
        -0.7261293739745858, 0.20006174886810862,
        0.19695260332906145, -0.8530170337336948,
        0.48454786265546546, -0.09875505868124701,
        0.031056924006212683, -0.47375062214541186;
    expected_bzx << 45.135392850755736, -71.8569761519464,
        38.78335680974636, 60.232337995560165,
        43.09555179135534, 46.34716730863628,
        59.47623592435933, 21.67983052908379,
        20.45652813790824, -37.58224668433242,
        87.76566811686676, 6.4845971347493965;
    if (!check(bzy_adj.size() == 12 && bzx_hat.size() == 12,
               "PC-adjust multi-window output dimensions differ") ||
        !check(calls == std::vector<int>({0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11,
                                          0, 1, 2, 3, 4, 5, 6, 7, 8, 9,
                                          8, 9, 10, 11, 10, 11}),
               "PC-adjust multi-window callback marker order or count differs") ||
        !check(callback_sizes == std::vector<int>(28, sample_count),
               "PC-adjust multi-window callback vector size differs")) return false;
    for (int i = 0; i < 12; i++) {
        if (!check(close(bzy_adj(i), expected_adj(i)),
                   "PC-adjust multi-window adjusted beta differs") ||
            !check(close(bzx_hat(i), expected_bzx(i)),
                   "PC-adjust multi-window covariate effect differs")) return false;
    }
    return true;
}

} // namespace

int main() {
    return test_write_adjusted() && test_read_first_column() && test_update_snp_freq() && test_restrict_effects() && test_estimate_sample_size() && test_estimate_pc_effect() && test_window_end() && test_adjust_single_window() && test_adjust_multiple_windows() ? 0 : 1;
}
