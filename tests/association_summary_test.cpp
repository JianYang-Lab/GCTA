#include "data/summary/AssociationSummary.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) <= 1e-12 * std::max(1.0, std::abs(expected));
}

double expected_vp(double freq, double beta, double se, double sample_size) {
    const double heterozygosity = 2.0 * freq * (1.0 - freq);
    return heterozygosity * sample_size * se * se + heterozygosity * beta * beta * sample_size / (sample_size - 1.0);
}

bool test_matched_rows_and_statistics() {
    std::istringstream input(
        "rs2 c t 0.2 1.0 0.5 0.01 100\n"
        "outside a g 0.4 2.0 0.25 0.02 200\n"
        "rs1 g a 0.3 -1.5 0.5 0.03 300\n");
    const std::map<std::string, int> genotype_name_map{{"rs1", 4}, {"rs2", 7}};
    const association_summary::ParseResult result =
        association_summary::parse(input, genotype_name_map, true);

    if (!check(result.rows_.size() == 2, "matched row count differs") ||
        !check(result.rows_[0].snp_ == "rs2" && result.rows_[1].snp_ == "rs1",
               "matched rows did not retain input order") ||
        !check(result.rows_[0].a1_ == "C" && result.rows_[0].a2_ == "T" &&
                   result.rows_[1].a1_ == "G" && result.rows_[1].a2_ == "A",
               "alleles were not uppercased")) return false;

    const association_summary::Row& row = result.rows_[0];
    if (!check(row.freq_ == 0.2 && row.beta_ == 1.0 && row.se_ == 0.5 &&
                   row.pval_ == 0.01 && row.sample_size_ == 100.0,
               "matched row numeric fields differ")) return false;

    const std::vector<double> expected_variance{
        expected_vp(0.2, 1.0, 0.5, 100.0),
        expected_vp(0.4, 2.0, 0.25, 200.0),
        expected_vp(0.3, -1.5, 0.5, 300.0),
    };
    const std::vector<double> expected_gc{4.0, 64.0, 9.0};
    if (!check(result.count_ == 3, "read count excluded an unmatched valid row") ||
        !check(result.phenotypic_variance_.size() == 3 && result.gc_.size() == 3,
               "Vp or GC vector excluded an unmatched valid row")) return false;
    for (std::size_t i = 0; i < 3; ++i) {
        if (!check(close(result.phenotypic_variance_[i], expected_variance[i]), "Vp arithmetic or membership differs") ||
            !check(close(result.gc_[i], expected_gc[i]), "GC arithmetic or membership differs")) return false;
    }
    return true;
}

bool test_skip_sentinels() {
    std::istringstream input(
        "beta_na A C 0.2 NA 0.5 0.01 100\n"
        "beta_dot A C 0.2 . 0.5 0.01 100\n"
        "se_na A C 0.2 1.0 NA 0.01 100\n"
        "se_dot A C 0.2 1.0 . 0.01 100\n"
        "se_zero A C 0.2 1.0 0 0.01 100\n"
        "p_na A C 0.2 1.0 0.5 NA 100\n"
        "p_dot A C 0.2 1.0 0.5 . 100\n"
        "n_na A C 0.2 1.0 0.5 0.01 NA\n"
        "n_dot A C 0.2 1.0 0.5 0.01 .\n");
    const std::map<std::string, int> genotype_name_map;
    const association_summary::ParseResult result =
        association_summary::parse(input, genotype_name_map, true);
    return check(result.rows_.empty(), "a sentinel row was returned") &&
           check(result.count_ == 0, "a sentinel row contributed to the read count") &&
           check(result.phenotypic_variance_.empty() && result.gc_.empty(), "a sentinel row contributed to Vp or GC");
}

bool test_frequency_uses_atof_without_sentinel_skip() {
    std::istringstream input(
        "freq_na a c NA 1.0 0.5 0.01 100\n"
        "freq_dot a c . 1.0 0.5 0.01 100\n");
    const std::map<std::string, int> genotype_name_map{{"freq_na", 0}, {"freq_dot", 1}};
    const association_summary::ParseResult result =
        association_summary::parse(input, genotype_name_map, true);
    return check(result.count_ == 2 && result.rows_.size() == 2,
                 "frequency NA or dot incorrectly skipped a row") &&
           check(result.rows_[0].freq_ == 0.0 && result.rows_[1].freq_ == 0.0,
                 "frequency did not use atof for NA and dot") &&
           check(result.phenotypic_variance_ == std::vector<double>{0.0, 0.0},
                 "zero frequency did not produce zero Vp") &&
           check(result.gc_ == std::vector<double>{4.0, 4.0},
                 "frequency sentinel changed GC membership or arithmetic");
}

bool test_final_newline_controls_last_row() {
    const std::string row = "rs1 a c 0.2 1.0 0.5 0.01 100";
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}};
    std::istringstream terminated(row + "\n");
    const association_summary::ParseResult with_newline =
        association_summary::parse(terminated, genotype_name_map, true);
    std::istringstream unterminated(row);
    const association_summary::ParseResult without_newline =
        association_summary::parse(unterminated, genotype_name_map, true);

    return check(with_newline.count_ == 1 && with_newline.rows_.size() == 1 &&
                     with_newline.phenotypic_variance_.size() == 1 && with_newline.gc_.size() == 1,
                 "terminated final row was not parsed") &&
           check(without_newline.count_ == 0 && without_newline.rows_.empty() &&
                     without_newline.phenotypic_variance_.empty() && without_newline.gc_.empty(),
                 "unterminated final row was not discarded");
}

bool test_gc_disabled() {
    std::istringstream input("rs1 A C 0.2 1.0 0.5 0.01 100\n");
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}};
    const association_summary::ParseResult result =
        association_summary::parse(input, genotype_name_map, false);
    return check(result.count_ == 1 && result.phenotypic_variance_.size() == 1 && result.gc_.empty(),
                 "disabled GC changed read count, Vp, or GC membership");
}

template <typename Scalar>
bool test_statistics_case(const std::vector<association_summary::Row>& rows,
                          const std::vector<int>& accepted_rows, bool gc, double gc_val) {
    std::vector<double> callback_inputs;
    const std::function<double(double)> pvalue = [&callback_inputs](double value) {
        callback_inputs.push_back(value);
        return 0.1 + 0.2 + 1e-6 * value;
    };
    const association_summary::Statistics<Scalar> result =
        association_summary::statistics<Scalar>(rows, accepted_rows, gc, gc_val, pvalue);

    const std::size_t expected_size = accepted_rows.size();
    if (!check(static_cast<std::size_t>(result.freq_.size()) == expected_size &&
                   static_cast<std::size_t>(result.beta_.size()) == expected_size &&
                   static_cast<std::size_t>(result.se_.size()) == expected_size &&
                   static_cast<std::size_t>(result.pval_.size()) == expected_size &&
                   static_cast<std::size_t>(result.chisq_.size()) == expected_size &&
                   static_cast<std::size_t>(result.sample_size_.size()) == expected_size,
               "statistics output size differs from the accepted row count") ||
        !check(callback_inputs.size() == expected_size,
               "p-value callback call count differs from the accepted row count")) return false;

    for (std::size_t i = 0; i < expected_size; ++i) {
        const association_summary::Row& row = rows[accepted_rows[i]];
        const auto beta = static_cast<Scalar>(row.beta_);
        const auto se = static_cast<Scalar>(row.se_);
        const Scalar chi = beta / se;
        const Scalar chisq =
            static_cast<Scalar>(static_cast<double>(chi) * static_cast<double>(chi));
        const double callback_input =
            gc ? static_cast<double>(chisq) / gc_val : static_cast<double>(chisq);
        const auto pval = static_cast<Scalar>(0.1 + 0.2 + 1e-6 * callback_input);

        if (!check(result.freq_[i] == static_cast<Scalar>(row.freq_),
                   "statistics frequency differs") ||
            !check(result.beta_[i] == beta, "statistics beta differs") ||
            !check(result.se_[i] == se, "statistics standard error differs") ||
            !check(result.sample_size_[i] == static_cast<Scalar>(row.sample_size_),
                   "statistics sample size differs") ||
            !check(result.chisq_[i] == chisq,
                   "statistics chi-square differs from the scalar-stage oracle") ||
            !check(callback_inputs[i] == callback_input,
                   "p-value callback input differs") ||
            !check(result.pval_[i] == pval,
                   "statistics p-value differs from the callback output")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_statistics() {
    const std::vector<association_summary::Row> rows{
        {"row0", "A", "C", 0.15, 0.30, 0.06, 0.40, 1000.0},
        {"row1", "C", "A", 0.35, 0.21, 0.07, 0.20, 2500.0},
        {"row2", "G", "T", 0.05, -1.20, 0.25, 0.90, 500.0},
        {"row3", "T", "G", 0.45, 0.12, 0.05, 0.01, 7500.0},
        {"row4", "A", "G", 0.25, -0.18, 0.06, 0.05, 3000.0},
    };
    const std::vector<int> accepted_rows{4, 1, 3};

    if (std::is_same<Scalar, float>::value) {
        bool distinguished = false;
        for (int index : accepted_rows) {
            const association_summary::Row& row = rows[index];
            const auto beta = static_cast<Scalar>(row.beta_);
            const auto se = static_cast<Scalar>(row.se_);
            const Scalar chi = beta / se;
            const Scalar scalar_stage =
                static_cast<Scalar>(static_cast<double>(chi) * static_cast<double>(chi));
            const auto double_stage = static_cast<Scalar>(
                (static_cast<double>(beta) / static_cast<double>(se)) *
                (static_cast<double>(beta) / static_cast<double>(se)));
            if (scalar_stage != double_stage) distinguished = true;
        }
        if (!check(distinguished,
                   "float test rows do not distinguish scalar-stage from double-stage evaluation"))
            return false;
    }

    if (!test_statistics_case<Scalar>(rows, accepted_rows, false, -1.0) ||
        !test_statistics_case<Scalar>(rows, accepted_rows, true, 1.1)) return false;

    bool callback_called = false;
    const association_summary::Statistics<Scalar> empty =
        association_summary::statistics<Scalar>(
            rows, {}, false, 1.0,
            [&callback_called](double) {
                callback_called = true;
                return 0.0;
            });
    return check(empty.freq_.size() == 0 && empty.beta_.size() == 0 &&
                     empty.se_.size() == 0 && empty.pval_.size() == 0 &&
                     empty.chisq_.size() == 0 && empty.sample_size_.size() == 0,
                 "empty selection produced non-empty statistics") &&
           check(!callback_called, "empty selection invoked the p-value callback");
}

bool test_frequency_matching() {
    const std::vector<association_summary::Row> rows{
        {"accepted-direct", "A", "C", 0.25},
        {"rejected-direct", "G", "T", 0.25},
        {"accepted-flip", "C", "A", 0.75},
        {"rejected-flip", "T", "G", 0.25},
    };
    const std::vector<int> include{2, 0, 3, 1};
    const std::vector<std::string> snp_names{
        "accepted-direct", "rejected-direct", "accepted-flip", "rejected-flip"};
    const std::vector<std::string> allele1{"A", "G", "A", "G"};
    const std::vector<std::string> allele2{"C", "T", "C", "T"};
    std::vector<std::string> ref_a(4);
    std::vector<std::string> other_a(4);
    std::vector<double> mu{0.5, 1.0, 0.5, 0.5};

    const association_summary::FrequencyMatchResult result = association_summary::match_frequencies(
        rows, include, snp_names, allele1, allele2, ref_a, other_a, mu, 0.05);

    if (!check(result.accepted_names_ == std::vector<std::string>{"accepted-flip", "accepted-direct"},
               "accepted names did not follow include order") ||
        !check(result.accepted_rows_ == std::vector<int>{2, 0},
               "accepted source-row indices differ") ||
        !check(result.mismatches_.size() == 2, "frequency mismatch count differs")) return false;

    const association_summary::FrequencyMismatch& rejected_flip = result.mismatches_[0];
    const association_summary::FrequencyMismatch& rejected_direct = result.mismatches_[1];
    if (!check(rejected_flip.snp_ == "rejected-flip" &&
                   rejected_flip.summary_a1_ == "T" && rejected_flip.summary_a2_ == "G" &&
                   rejected_flip.summary_a1_freq_ == 0.25 &&
                   rejected_flip.geno_a1_ == "G" && rejected_flip.geno_a2_ == "T" &&
                   rejected_flip.geno_a1_freq_ == 0.25,
               "rejected flip record or original genotype frequency differs") ||
        !check(rejected_direct.snp_ == "rejected-direct" &&
                   rejected_direct.summary_a1_ == "G" && rejected_direct.summary_a2_ == "T" &&
                   rejected_direct.summary_a1_freq_ == 0.25 &&
                   rejected_direct.geno_a1_ == "G" && rejected_direct.geno_a2_ == "T" &&
                   rejected_direct.geno_a1_freq_ == 0.5,
               "rejected nonflip record differs")) return false;

    return check(ref_a == std::vector<std::string>{"A", "G", "C", "T"},
                 "refA mutations differ") &&
           check(other_a == std::vector<std::string>{"C", "T", "A", "G"},
                 "otherA mutations differ") &&
           check(mu == std::vector<double>{0.5, 1.0, 1.5, 1.5},
                 "mu flip mutations differ");
}

bool test_frequency_matching_uses_first_duplicate_row() {
    const std::vector<association_summary::Row> rows{
        {"duplicate", "A", "C", 0.25},
        {"duplicate", "C", "A", 0.5},
    };
    const std::vector<int> include{0};
    const std::vector<std::string> snp_names{"duplicate"};
    const std::vector<std::string> allele1{"A"};
    const std::vector<std::string> allele2{"C"};
    std::vector<std::string> ref_a(1);
    std::vector<std::string> other_a(1);
    std::vector<double> mu{0.5};

    const association_summary::FrequencyMatchResult result = association_summary::match_frequencies(
        rows, include, snp_names, allele1, allele2, ref_a, other_a, mu, 0.05);
    return check(result.accepted_names_ == std::vector<std::string>{"duplicate"} &&
                     result.accepted_rows_ == std::vector<int>{0} && result.mismatches_.empty(),
                 "duplicate summary ID did not select the first row") &&
           check(ref_a == std::vector<std::string>{"A"} &&
                     other_a == std::vector<std::string>{"C"} && mu == std::vector<double>{0.5},
                 "duplicate summary ID changed allele or mu mutations");
}

bool test_frequency_matching_rejects_threshold_equality() {
    const std::vector<association_summary::Row> rows{{"threshold", "A", "C", 0.25}};
    const std::vector<int> include{0};
    const std::vector<std::string> snp_names{"threshold"};
    const std::vector<std::string> allele1{"A"};
    const std::vector<std::string> allele2{"C"};
    std::vector<std::string> ref_a(1);
    std::vector<std::string> other_a(1);
    std::vector<double> mu{1.0};

    const association_summary::FrequencyMatchResult result = association_summary::match_frequencies(
        rows, include, snp_names, allele1, allele2, ref_a, other_a, mu, 0.25);
    return check(result.accepted_names_.empty() && result.accepted_rows_.empty() &&
                     result.mismatches_.size() == 1,
                 "frequency difference equal to the threshold was accepted") &&
           check(result.mismatches_[0].snp_ == "threshold" &&
                     result.mismatches_[0].summary_a1_freq_ == 0.25 &&
                     result.mismatches_[0].geno_a1_freq_ == 0.5 &&
                     ref_a == std::vector<std::string>{"A"} &&
                     other_a == std::vector<std::string>{"C"} && mu == std::vector<double>{1.0},
                 "threshold rejection fields or mutations differ");
}

bool test_allele_filtering() {
    const std::vector<association_summary::Row> rows{
        {"rsB", "C", "A", 0.20, 0.21, 0.07, 0.03, 2000.0},
        {"rsC", "A", "C", 0.40, 0.31, 0.08, 0.04, 3000.0},
        {"rsA", "A", "C", 0.10, 0.41, 0.09, 0.05, 4000.0},
        {"rsC", "T", "G", 0.35, 0.51, 0.10, 0.06, 5000.0},
        {"rsB", "G", "A", 0.25, 0.61, 0.11, 0.07, 6000.0},
        {"rsA", "C", "A", 0.15, 0.71, 0.12, 0.08, 7000.0},
        {"rsC", "G", "T", 0.45, 0.81, 0.13, 0.09, 8000.0},
        {"rsB", "A", "G", 0.30, 0.91, 0.14, 0.10, 9000.0},
        {"rsA", "G", "T", 0.50, 1.01, 0.15, 0.11, 10000.0},
    };
    const std::map<std::string, int> genotype_name_map{{"rsA", 2}, {"rsB", 9}, {"rsC", 5}};
    std::vector<std::string> snp_names(10);
    std::vector<std::string> allele1(10);
    std::vector<std::string> allele2(10);
    snp_names[2] = "rsA";
    allele1[2] = "A";
    allele2[2] = "C";
    snp_names[5] = "rsC";
    allele1[5] = "G";
    allele2[5] = "T";
    snp_names[9] = "rsB";
    allele1[9] = "A";
    allele2[9] = "G";

    const association_summary::AlleleFilterResult result = association_summary::filter_alleles(
        rows, genotype_name_map, snp_names, allele1, allele2);

    const std::vector<std::string> expected_names{"rsA", "rsC", "rsB", "rsA", "rsC", "rsB"};
    if (!check(result.accepted_names_ == expected_names,
               "accepted names did not follow input order or lost duplicates") ||
        !check(result.rows_.size() == expected_names.size(),
               "accepted row count differs from accepted name count")) return false;

    for (std::size_t i = 0; i < expected_names.size(); ++i) {
        const association_summary::Row& source = rows[i + 2];
        const association_summary::Row& accepted = result.rows_[i];
        if (!check(accepted.snp_ == source.snp_ && accepted.a1_ == source.a1_ &&
                       accepted.a2_ == source.a2_ && accepted.freq_ == source.freq_ &&
                       accepted.beta_ == source.beta_ && accepted.se_ == source.se_ &&
                       accepted.pval_ == source.pval_ && accepted.sample_size_ == source.sample_size_,
                   "accepted row did not preserve the full source row")) return false;
    }

    if (!check(result.mismatches_.size() == 3, "allele mismatch count differs")) return false;
    const association_summary::AlleleMismatch& first = result.mismatches_[0];
    const association_summary::AlleleMismatch& second = result.mismatches_[1];
    const association_summary::AlleleMismatch& third = result.mismatches_[2];
    return check(first.snp_ == "rsB" && first.a1_ == "A" && first.a2_ == "G" && first.ref_a_ == "C",
                 "first mismatch record or input order differs") &&
           check(second.snp_ == "rsC" && second.a1_ == "G" && second.a2_ == "T" && second.ref_a_ == "A",
                 "second mismatch record or input order differs") &&
           check(third.snp_ == "rsA" && third.a1_ == "A" && third.a2_ == "C" && third.ref_a_ == "G",
                 "third mismatch record or input order differs");
}

bool test_allele_filtering_empty_input() {
    const association_summary::AlleleFilterResult result =
        association_summary::filter_alleles({}, {}, {}, {}, {});
    return check(result.rows_.empty() && result.accepted_names_.empty() &&
                     result.mismatches_.empty(),
                 "empty allele filtering input produced records");
}

bool test_allele_mismatch_writer() {
    std::ostringstream empty_output;
    association_summary::write_allele_mismatches(empty_output, {});
    if (!check(empty_output.str() == "SNP\tA1\tA2\tRefA\n",
               "empty allele mismatch output header differs")) return false;

    const std::vector<association_summary::AlleleMismatch> records{
        {"rs2", "A", "G", "T"},
        {"rs1", "C", "T", "G"},
    };
    std::ostringstream output;
    association_summary::write_allele_mismatches(output, records);
    return check(output.str() ==
                     "SNP\tA1\tA2\tRefA\n"
                     "rs2\tA\tG\tT\n"
                     "rs1\tC\tT\tG\n",
                 "allele mismatch bytes or record order differ");
}

bool test_frequency_mismatch_writer() {
    std::ostringstream empty_output;
    association_summary::write_frequency_mismatches(empty_output, {});
    if (!check(empty_output.str() ==
                   "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n",
               "empty frequency mismatch output header differs")) return false;

    const std::vector<association_summary::FrequencyMismatch> records{
        {"rs2", "A", "G", 0.123456789, "C", "T", 0.0000001},
        {"rs1", "C", "T", 0.25, "A", "G", 0.75},
    };
    std::ostringstream output;
    association_summary::write_frequency_mismatches(output, records);
    return check(output.str() ==
                     "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n"
                     "rs2\tA\tG\t0.123457\tC\tT\t1e-07\n"
                     "rs1\tC\tT\t0.25\tA\tG\t0.75\n",
                 "frequency mismatch bytes, numeric formatting, or record order differ");
}

} // namespace

int main() {
    const bool passed = test_matched_rows_and_statistics() &&
                        test_skip_sentinels() &&
                        test_frequency_uses_atof_without_sentinel_skip() &&
                        test_final_newline_controls_last_row() &&
                        test_gc_disabled() &&
                        test_statistics<float>() &&
                        test_statistics<double>() &&
                        test_frequency_matching() &&
                        test_frequency_matching_uses_first_duplicate_row() &&
                        test_frequency_matching_rejects_threshold_equality() &&
                        test_allele_filtering() &&
                        test_allele_filtering_empty_input() &&
                        test_allele_mismatch_writer() &&
                        test_frequency_mismatch_writer();
    if (!passed) return 1;
    std::cout << "AssociationSummary tests passed" << std::endl;
    return 0;
}
