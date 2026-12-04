#include "analysis/reml/REMLSampleLayout.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

class Capture {
  public:
    Capture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

template <typename Callback>
std::string capture_stdout(Callback callback) {
    Capture capture;
    callback();
    return strip_ansi(capture.str());
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

template <typename Scalar>
bool expect_values(const reml_sample_layout::Vector<Scalar>& actual,
                   const std::vector<double>& expected,
                   const std::string& label) {
    bool ok = check(actual.size() == static_cast<int>(expected.size()),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common =
        std::min(static_cast<std::size_t>(actual.size()), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        const auto value = static_cast<double>(actual(static_cast<int>(i)));
        if (value == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(value) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

bool expect_positions(const std::vector<int>& actual,
                      const std::vector<int>& expected,
                      const std::string& label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        if (actual[i] == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(actual[i]) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

bool expect_close(double actual, double expected, double tolerance,
                  const std::string& label) {
    if (std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected))) {
        return true;
    }
    std::cerr << label << " is " << actual << ", expected " << expected
              << std::endl;
    return false;
}

bool expect_map_unchanged(const std::map<std::string, int>& actual,
                          const std::map<std::string, int>& expected,
                          const std::string& label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    for (const auto& entry : expected) {
        const std::map<std::string, int>::const_iterator iter =
            actual.find(entry.first);
        if (iter == actual.end()) {
            ok = check(false, label + " lost \"" + entry.first + "\"");
            continue;
        }
        if (iter->second == entry.second) continue;
        ok = check(false, label + " row for \"" + entry.first + "\" is " + std::to_string(iter->second) + ", expected " + std::to_string(entry.second));
    }
    return ok;
}

// The map rows are a permutation, not the order in which the ids appear, and
// the phenotype records are shuffled. F1:A appears twice, so its later values
// replace the earlier ones while both records still increase n1 and n2.
// F1:B carries a numeric prefix in trait 1 and an empty trait 2, F3:E carries
// lowercase "na" in trait 1; none of these are missing and atof converts them
// to a number or zero. F2:D is missing trait 1 and GHOST:Z is not a sample.
// The duplicate raises each count above its nms size, so both stacked segments
// end in a zero tail.
template <typename Scalar>
bool test_stacking_and_variances() {
    const std::map<std::string, int> id_rows = {
        {"F3:E", 4}, {"F1:B", 2}, {"F1:A", 0}, {"F2:C", 3}, {"F2:D", 1}};
    const std::map<std::string, int> original_map = id_rows;
    const std::vector<std::string> phenotype_ids = {
        "F2:C", "GHOST:Z", "F1:A", "F2:D", "F3:E", "F1:B", "F1:A"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"2.5", "20.5"}, {"777", "888"}, {"5.5x", "50.5"}, {"-9", "10.5"}, {"na", "-9"}, {"2junk", ""}, {"7.5", "75.5"}};

    reml_sample_layout::BivariateLayout<Scalar> layout;
    const std::string log = capture_stdout([&]() {
        layout = reml_sample_layout::align_bivariate<Scalar>(
            id_rows, 5, phenotype_ids, phenotype_values, 1, 2, false);
    });

    bool ok = expect_values(layout.phenotype_,
                            {7.5, 2.0, 2.5, 0.0, 0.0, 75.5, 10.5, 0.0, 20.5,
                             0.0},
                            "stacked phenotype");
    ok = check(layout.n1_ == 5,
               "trait 1 record count is " + std::to_string(layout.n1_) + ", expected 5") &&
         ok;
    ok = check(layout.n2_ == 5,
               "trait 2 record count is " + std::to_string(layout.n2_) + ", expected 5") &&
         ok;
    ok = expect_positions(layout.nms1_, {0, 2, 3, 4},
                          "trait 1 keep positions") &&
         ok;
    ok = expect_positions(layout.nms2_, {0, 1, 2, 3},
                          "trait 2 keep positions") &&
         ok;
    ok = check(layout.two_tr_comm_ == 3,
               "both-trait count is " + std::to_string(layout.two_tr_comm_) + ", expected 3") &&
         ok;
    ok = check(!layout.ignore_ce_,
               "60% overlap unexpectedly suppressed the residual covariance") &&
         ok;
    ok = expect_close(layout.y_ssq_, 9.425, 1e-5,
                      "trait 1 variance") &&
         ok;
    ok = expect_close(layout.y2_ssq_, 990.575, 1e-5,
                      "trait 2 variance") &&
         ok;
    ok = expect_equal(log,
                      "4 non-missing phenotypes for trait #1 and 4 for trait #2\n",
                      "stacking log") &&
         ok;
    // The alignment only borrows the adapter's map; it must not copy a new id
    // set into it or renumber its rows.
    ok = expect_map_unchanged(id_rows, original_map,
                              "adapter-owned id map") &&
         ok;
    return ok;
}

// A NaN token is not missing, so it increases n1, and atof sees it. A later
// finite record for the same sample then wins. A lone NaN would reach the
// preserved infinite-variance error because the segment variance becomes NaN;
// that fatal path is deliberately outside this successful stacking oracle.
template <typename Scalar>
bool test_nan_token_is_accepted() {
    const std::map<std::string, int> id_rows = {{"D:x", 0}};
    const std::vector<std::string> phenotype_ids = {"D:x", "D:x"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"NaN", "1.5"}, {"4.5", "2.5"}};

    reml_sample_layout::BivariateLayout<Scalar> layout;
    const std::string log = capture_stdout([&]() {
        layout = reml_sample_layout::align_bivariate<Scalar>(
            id_rows, 1, phenotype_ids, phenotype_values, 1, 2, false);
    });

    bool ok = expect_values(layout.phenotype_, {4.5, 0.0, 2.5, 0.0},
                            "NaN-overwritten phenotype");
    ok = check(layout.n1_ == 2 && layout.n2_ == 2,
               "NaN records were not counted as observed") &&
         ok;
    ok = expect_positions(layout.nms1_, {0}, "NaN-overwritten trait 1 positions") && ok;
    ok = expect_positions(layout.nms2_, {0}, "NaN-overwritten trait 2 positions") && ok;
    ok = expect_close(layout.y_ssq_, 10.125, 1e-5,
                      "NaN-overwritten trait 1 variance") &&
         ok;
    ok = expect_close(layout.y2_ssq_, 3.125, 1e-5,
                      "NaN-overwritten trait 2 variance") &&
         ok;
    ok = expect_equal(log,
                      "1 non-missing phenotypes for trait #1 and 1 for trait #2\n",
                      "NaN-overwritten log") &&
         ok;
    return ok;
}

// A repeated record counts twice before the last raw string wins, so n1 and n2
// exceed the number of keep positions that contribute. The segment is zero
// initialized, and the extra slots are zero tails. This characterizes the
// legacy layout only: indexing downstream GRM rows by nms while iterating the
// record counts is not supported behavior.
template <typename Scalar>
bool test_duplicate_record_zero_tail() {
    const std::map<std::string, int> id_rows = {{"D:x", 0}, {"E:y", 1}};
    const std::vector<std::string> phenotype_ids = {"D:x", "D:x", "E:y"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"1.5", "2.5"}, {"3.5", "4.5"}, {"NA", "5.5"}};

    reml_sample_layout::BivariateLayout<Scalar> layout;
    const std::string log = capture_stdout([&]() {
        layout = reml_sample_layout::align_bivariate<Scalar>(
            id_rows, 2, phenotype_ids, phenotype_values, 1, 2, false);
    });

    bool ok = check(layout.n1_ == 2,
                    "duplicate trait 1 count is " + std::to_string(layout.n1_) + ", expected 2");
    ok = check(layout.n2_ == 3,
               "duplicate trait 2 count is " + std::to_string(layout.n2_) + ", expected 3") &&
         ok;
    ok = check(layout.nms1_.size() == 1,
               "duplicate trait 1 position count is " + std::to_string(layout.nms1_.size()) + ", expected 1") &&
         ok;
    ok = check(layout.nms2_.size() == 2,
               "duplicate trait 2 position count is " + std::to_string(layout.nms2_.size()) + ", expected 2") &&
         ok;
    ok = expect_values(layout.phenotype_, {3.5, 0.0, 4.5, 5.5, 0.0},
                       "duplicate-record phenotype") &&
         ok;
    ok = expect_close(layout.y_ssq_, 6.125, 1e-5,
                      "duplicate trait 1 variance") &&
         ok;
    ok = expect_close(layout.y2_ssq_, 103.0 / 12.0, 1e-5,
                      "duplicate trait 2 variance") &&
         ok;
    ok = expect_equal(log,
                      "1 non-missing phenotypes for trait #1 and 2 for trait #2\n",
                      "duplicate-record log") &&
         ok;
    return ok;
}

template <typename Scalar>
bool expect_overlap_log(const std::string& label,
                        const std::map<std::string, int>& id_rows, int keep_count,
                        const std::vector<std::string>& phenotype_ids,
                        const std::vector<std::vector<std::string>>& phenotype_values,
                        bool incoming_ignore, bool expected_ignore,
                        const std::string& expected_log) {
    reml_sample_layout::BivariateLayout<Scalar> layout;
    const std::string log = capture_stdout([&]() {
        layout = reml_sample_layout::align_bivariate<Scalar>(
            id_rows, keep_count, phenotype_ids, phenotype_values, 1, 2,
            incoming_ignore);
    });
    bool ok = check(layout.ignore_ce_ == expected_ignore,
                    label + " ignoreCe is " + (layout.ignore_ce_ ? "true" : "false") + ", expected " + (expected_ignore ? "true" : "false"));
    return expect_equal(log, expected_log, label + " log") && ok;
}

template <typename Scalar>
bool test_residual_covariance_policy() {
    bool ok = true;

    // No sample is measured for both traits: the zero-overlap note.
    {
        const std::map<std::string, int> id_rows = {
            {"A:x", 0}, {"B:y", 1}, {"C:z", 2}, {"D:w", 3}};
        const std::vector<std::string> ids = {"A:x", "B:y", "C:z", "D:w"};
        const std::vector<std::vector<std::string>> values = {
            {"1", "NA"}, {"2", "NA"}, {"NA", "3"}, {"NA", "4"}};
        ok = expect_overlap_log<Scalar>(
                 "zero overlap", id_rows, 4, ids, values, false, true,
                 "2 non-missing phenotypes for trait #1 and 2 for trait #2\n"
                 "Note: the residual covariance component is ignored because "
                 "no individuals were measured for both traits.\n") &&
             ok;
    }

    // 1 of 20 samples is measured for both traits: 5%, below 10%.
    {
        std::map<std::string, int> id_rows;
        std::vector<std::string> ids;
        std::vector<std::vector<std::string>> values;
        for (int i = 0; i < 20; i++) {
            const std::string id = "S" + std::to_string(i) + ":x";
            id_rows.insert(std::make_pair(id, i));
            ids.push_back(id);
            if (i == 0) values.push_back({"1", "1"});
            else if (i == 1) values.push_back({"NA", "2"});
            else values.push_back({std::to_string(i + 1), "NA"});
        }
        ok = expect_overlap_log<Scalar>(
                 "5% overlap", id_rows, 20, ids, values, false, true,
                 "19 non-missing phenotypes for trait #1 and 2 for trait #2\n"
                 "Note: the residual covariance component is ignored because "
                 "< 10% of individuals were measured for both traits.\n") &&
             ok;
    }

    // 1 of 10 samples is measured for both traits: exactly 10%, retained.
    {
        std::map<std::string, int> id_rows;
        std::vector<std::string> ids;
        std::vector<std::vector<std::string>> values;
        for (int i = 0; i < 10; i++) {
            const std::string id = "T" + std::to_string(i) + ":x";
            id_rows.insert(std::make_pair(id, i));
            ids.push_back(id);
            if (i == 0) values.push_back({"1", "2"});
            else if (i == 1) values.push_back({"NA", "3"});
            else values.push_back({std::to_string(i + 1), "NA"});
        }
        ok = expect_overlap_log<Scalar>(
                 "10% overlap", id_rows, 10, ids, values, false, false,
                 "9 non-missing phenotypes for trait #1 and 2 for trait #2\n") &&
             ok;
    }

    // An incoming suppression is retained even with zero overlap and logs no
    // note.
    {
        const std::map<std::string, int> id_rows = {
            {"A:x", 0}, {"B:y", 1}, {"C:z", 2}, {"D:w", 3}};
        const std::vector<std::string> ids = {"A:x", "B:y", "C:z", "D:w"};
        const std::vector<std::vector<std::string>> values = {
            {"1", "NA"}, {"2", "NA"}, {"NA", "3"}, {"NA", "4"}};
        ok = expect_overlap_log<Scalar>(
                 "already suppressed", id_rows, 4, ids, values, true, true,
                 "2 non-missing phenotypes for trait #1 and 2 for trait #2\n") &&
             ok;
    }
    return ok;
}

template <typename Scalar>
bool run_all() {
    bool ok = test_stacking_and_variances<Scalar>();
    ok = test_nan_token_is_accepted<Scalar>() && ok;
    ok = test_duplicate_record_zero_tail<Scalar>() && ok;
    ok = test_residual_covariance_policy<Scalar>() && ok;
    return ok;
}

} // namespace

int main() {
    bool success = run_all<float>();
    success = run_all<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_bivariate_layout failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_bivariate_layout passed" << std::endl;
    return 0;
}
