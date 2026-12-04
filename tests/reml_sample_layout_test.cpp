#include "analysis/reml/REMLSampleLayout.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expect_ids(const std::vector<std::string>& actual,
                const std::vector<std::string>& expected,
                const std::string& label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        if (actual[i] == expected[i]) continue;
        ok = check(false, label + " row " + std::to_string(i) + " is \"" + actual[i] + "\", expected \"" + expected[i] + "\"");
    }
    return ok;
}

bool expect_row(const std::map<std::string, int>& id_rows,
                const std::string& id, int expected_row,
                const std::string& label) {
    const auto iter = id_rows.find(id);
    if (iter == id_rows.end()) {
        return check(false, label + " has no row for \"" + id + "\"");
    }
    return check(iter->second == expected_row,
                 label + " row for \"" + id + "\" is " + std::to_string(iter->second) + ", expected " + std::to_string(expected_row));
}

bool expect_absent(const std::map<std::string, int>& id_rows,
                   const std::string& id, const std::string& label) {
    return check(id_rows.find(id) == id_rows.end(),
                 label + " unexpectedly has a row for \"" + id + "\"");
}

template <typename Scalar>
bool expect_phenotype(const reml_sample_layout::Vector<Scalar>& actual,
                      const std::vector<double>& expected,
                      const std::string& label) {
    bool ok = check(actual.size() == static_cast<int>(expected.size()),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common =
        std::min(static_cast<std::size_t>(actual.size()), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        if (static_cast<double>(actual(static_cast<int>(i))) == expected[i]) {
            continue;
        }
        ok = check(false, label + " row " + std::to_string(i) + " is " + std::to_string(actual(static_cast<int>(i))) + ", expected " + std::to_string(expected[i]));
    }
    return ok;
}

// keep = {3, 1, 4, 2} deliberately differs from both the sample order and the
// phenotype-file order, so every expected row is forced to come from keep.
// F1:B has no record and stays zero. GHOST:Z is not a sample at all, while
// F1:A is a known sample that was filtered out of keep; both are skipped.
// F2:C appears twice and the later record must win. F3:E carries a numeric
// prefix so atof is exercised rather than a whole-string conversion.
template <typename Scalar>
bool test_keep_order_and_alignment() {
    const std::vector<std::string> family_ids = {
        "F1", "F1", "F2", "F2", "F3"};
    const std::vector<std::string> individual_ids = {
        "A", "B", "C", "D", "E"};
    const std::vector<int> keep = {3, 1, 4, 2};
    const std::vector<std::string> phenotype_ids = {
        "F3:E", "F2:C", "GHOST:Z", "F1:A", "F2:D", "F2:C"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"9.5abc", "90.5tail"},
        {"2.5", "20.5"},
        {"777", "888"},
        {"5.5", "50.5"},
        {"1.5", "10.5"},
        {"3.75", "30.75"}};
    const std::vector<std::string> expected_ids = {
        "F2:D", "F1:B", "F3:E", "F2:C"};

    bool ok = true;
    {
        const reml_sample_layout::Layout<Scalar> layout =
            reml_sample_layout::align_phenotype<Scalar>(
                family_ids, individual_ids, keep, phenotype_ids, phenotype_values,
                1);
        ok = expect_ids(layout.ids_, expected_ids, "first-trait ids") && ok;
        ok = check(layout.id_rows_.size() == 4,
                   "first-trait id map has " + std::to_string(layout.id_rows_.size()) + " rows, expected 4") &&
             ok;
        ok = expect_row(layout.id_rows_, "F2:D", 0, "first-trait id map") && ok;
        ok = expect_row(layout.id_rows_, "F1:B", 1, "first-trait id map") && ok;
        ok = expect_row(layout.id_rows_, "F3:E", 2, "first-trait id map") && ok;
        ok = expect_row(layout.id_rows_, "F2:C", 3, "first-trait id map") && ok;
        ok = expect_absent(layout.id_rows_, "GHOST:Z", "first-trait id map") && ok;
        ok = expect_absent(layout.id_rows_, "F1:A", "first-trait id map") && ok;
        ok = expect_phenotype(layout.phenotype_, {1.5, 0.0, 9.5, 3.75},
                              "first-trait phenotype") &&
             ok;
    }
    {
        const reml_sample_layout::Layout<Scalar> layout =
            reml_sample_layout::align_phenotype<Scalar>(
                family_ids, individual_ids, keep, phenotype_ids, phenotype_values,
                2);
        ok = expect_ids(layout.ids_, expected_ids, "second-trait ids") && ok;
        ok = expect_phenotype(layout.phenotype_, {10.5, 0.0, 90.5, 30.75},
                              "second-trait phenotype") &&
             ok;
    }
    return ok;
}

// A repeated FID:IID in keep cannot add a second map row: insert keeps row 0,
// so the phenotype record fills row 0 and the repeated id string at row 1
// stays zero.
template <typename Scalar>
bool test_duplicate_keep_keeps_first_row() {
    const std::vector<std::string> family_ids = {"D", "D"};
    const std::vector<std::string> individual_ids = {"x", "x"};
    const std::vector<int> keep = {0, 1};
    const std::vector<std::string> phenotype_ids = {"D:x"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"12.5", "13.5"}};

    const reml_sample_layout::Layout<Scalar> layout =
        reml_sample_layout::align_phenotype<Scalar>(
            family_ids, individual_ids, keep, phenotype_ids, phenotype_values, 1);
    bool ok = expect_ids(layout.ids_, {"D:x", "D:x"}, "duplicate ids");
    ok = check(layout.id_rows_.size() == 1,
               "duplicate id map has " + std::to_string(layout.id_rows_.size()) + " rows, expected 1") &&
         ok;
    ok = expect_row(layout.id_rows_, "D:x", 0, "duplicate id map") && ok;
    return expect_phenotype(layout.phenotype_, {12.5, 0.0},
                            "duplicate phenotype") &&
           ok;
}

// Noncontiguous keep order, a shuffled phenotype file with an unknown ID, and
// a known sample filtered out of keep. F1:A is kept twice, so the map must keep
// row 2 and the phenotype must fill row 2 while row 4 stays zero; a later
// record for F1:A must overwrite its earlier value. F3:C carries a numeric
// prefix so atof is exercised rather than a whole-string conversion.
bool test_primitive_sample_map() {
    const std::vector<std::string> family_ids = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individual_ids = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};

    const reml_sample_layout::SampleMap samples =
        reml_sample_layout::make_sample_map(family_ids, individual_ids, keep);

    bool ok = expect_ids(samples.ids_,
                         {"F5:E", "F3:C", "F1:A", "F4:D", "F1:A"},
                         "primitive sample ids");
    ok = check(samples.id_rows_.size() == 4,
               "primitive sample map has " + std::to_string(samples.id_rows_.size()) + " rows, expected 4") &&
         ok;
    ok = expect_row(samples.id_rows_, "F5:E", 0, "primitive sample map") && ok;
    ok = expect_row(samples.id_rows_, "F3:C", 1, "primitive sample map") && ok;
    ok = expect_row(samples.id_rows_, "F1:A", 2, "primitive sample map") && ok;
    ok = expect_row(samples.id_rows_, "F4:D", 3, "primitive sample map") && ok;
    ok = expect_absent(samples.id_rows_, "F2:B", "primitive sample map") && ok;
    ok = expect_absent(samples.id_rows_, "GHOST:Z", "primitive sample map") && ok;
    return ok;
}

template <typename Scalar>
bool test_primitive_fill_phenotype() {
    const std::vector<std::string> family_ids = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individual_ids = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};
    const std::vector<std::string> phenotype_ids = {
        "F4:D", "GHOST:Z", "F1:A", "F3:C", "F2:B", "F5:E", "F1:A"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"1.25", "10"},
        {"777", "888"},
        {"2.5", "20"},
        {"3.75tail", "30"},
        {"9", "90"},
        {"4.5", "40"},
        {"5.25", "50"}};

    const reml_sample_layout::SampleMap samples =
        reml_sample_layout::make_sample_map(family_ids, individual_ids, keep);

    bool ok = true;
    {
        const reml_sample_layout::Vector<Scalar> phenotype =
            reml_sample_layout::fill_phenotype<Scalar>(
                samples.id_rows_, static_cast<int>(keep.size()), phenotype_ids,
                phenotype_values, 1);
        ok = expect_phenotype(phenotype, {4.5, 3.75, 5.25, 1.25, 0.0},
                              "primitive first-trait phenotype") &&
             ok;
    }
    {
        const reml_sample_layout::Vector<Scalar> phenotype =
            reml_sample_layout::fill_phenotype<Scalar>(
                samples.id_rows_, static_cast<int>(keep.size()), phenotype_ids,
                phenotype_values, 2);
        ok = expect_phenotype(phenotype, {40.0, 30.0, 50.0, 10.0, 0.0},
                              "primitive second-trait phenotype") &&
             ok;
    }
    return ok;
}

// alignPhenotype is makeSampleMap followed by fillPhenotype, so every field
// must match the primitives on the same inputs.
template <typename Scalar>
bool test_composition_equality() {
    const std::vector<std::string> family_ids = {
        "F1", "F2", "F3", "F4", "F5", "F1"};
    const std::vector<std::string> individual_ids = {
        "A", "B", "C", "D", "E", "A"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};
    const std::vector<std::string> phenotype_ids = {
        "F4:D", "GHOST:Z", "F1:A", "F3:C", "F2:B", "F5:E", "F1:A"};
    const std::vector<std::vector<std::string>> phenotype_values = {
        {"1.25", "10"},
        {"777", "888"},
        {"2.5", "20"},
        {"3.75tail", "30"},
        {"9", "90"},
        {"4.5", "40"},
        {"5.25", "50"}};

    const reml_sample_layout::SampleMap samples =
        reml_sample_layout::make_sample_map(family_ids, individual_ids, keep);

    bool ok = true;
    for (int trait = 1; trait <= 2; trait++) {
        const std::string label = "composition trait " + std::to_string(trait);
        const reml_sample_layout::Layout<Scalar> layout =
            reml_sample_layout::align_phenotype<Scalar>(
                family_ids, individual_ids, keep, phenotype_ids, phenotype_values,
                trait);
        const reml_sample_layout::Vector<Scalar> phenotype =
            reml_sample_layout::fill_phenotype<Scalar>(
                samples.id_rows_, static_cast<int>(keep.size()), phenotype_ids,
                phenotype_values, trait);
        ok = check(layout.ids_ == samples.ids_, label + " ids differ") && ok;
        ok = check(layout.id_rows_ == samples.id_rows_,
                   label + " id map differs") &&
             ok;
        ok = check(layout.phenotype_.size() == phenotype.size(),
                   label + " phenotype size differs") &&
             ok;
        ok = check((layout.phenotype_.array() == phenotype.array()).all(),
                   label + " phenotype differs") &&
             ok;
    }
    return ok;
}

// The former mlma::sampleMap expectations, now expressed on the shared
// primitive: repeated keep rows append ids but the map keeps the first row.
bool test_migrated_mlma_sample_map() {
    const std::vector<std::string> family_ids = {
        "f1", "f2", "f3", "f1", "f2"};
    const std::vector<std::string> individual_ids = {
        "i1", "i2", "i3", "i1", "i2"};
    const std::vector<int> keep = {4, 2, 0, 3, 0};

    const reml_sample_layout::SampleMap samples =
        reml_sample_layout::make_sample_map(family_ids, individual_ids, keep);

    bool ok = expect_ids(samples.ids_,
                         {"f2:i2", "f3:i3", "f1:i1", "f1:i1", "f1:i1"},
                         "migrated MLMA ids");
    ok = check(samples.id_rows_.size() == 3,
               "migrated MLMA sample map has " + std::to_string(samples.id_rows_.size()) + " rows, expected 3") &&
         ok;
    ok = expect_row(samples.id_rows_, "f2:i2", 0, "migrated MLMA sample map") && ok;
    ok = expect_row(samples.id_rows_, "f3:i3", 1, "migrated MLMA sample map") && ok;
    return expect_row(samples.id_rows_, "f1:i1", 2, "migrated MLMA sample map") && ok;
}

// The former mlma::phenotype expectations, now expressed on the shared
// primitive: the explicit sample count exceeds the map size for duplicate
// keep rows, and the last record for a known id wins.
template <typename Scalar>
bool test_migrated_mlma_phenotype() {
    const std::vector<std::string> phenotype_ids = {
        "f3:i3", "absent", "f1:i1", "f2:i2", "f1:i1"};
    const std::vector<std::vector<std::string>> values = {
        {"1.5", "3.5e2"},
        {"9.5", "99.5"},
        {"3.5", "4.5"},
        {"5.5", "-2.25"},
        {"7.5", "8.5"},
    };
    const std::map<std::string, int> sample_indices = {
        {"f2:i2", 0}, {"f3:i3", 1}, {"f1:i1", 2}};

    bool ok = true;
    {
        const reml_sample_layout::Vector<Scalar> second =
            reml_sample_layout::fill_phenotype<Scalar>(
                sample_indices, 5, phenotype_ids, values, 2);
        ok = check(second.size() == 5,
                   "migrated MLMA phenotype sample count differs") &&
             ok;
        ok = check(second[1] == 350.0 && second[0] == -2.25 && second[2] == 8.5,
                   "migrated MLMA selected column or conversion differs") &&
             ok;
        ok = check(second[3] == 0.0 && second[4] == 0.0,
                   "migrated MLMA untouched samples are not zero") &&
             ok;
    }
    {
        const reml_sample_layout::Vector<Scalar> first =
            reml_sample_layout::fill_phenotype<Scalar>(
                sample_indices, 5, phenotype_ids, values, 1);
        ok = check(first[1] == 1.5 && first[0] == 5.5 && first[2] == 7.5,
                   "migrated MLMA first column differs") &&
             ok;
        ok = check(first[3] == 0.0 && first[4] == 0.0,
                   "migrated MLMA first column untouched samples are not zero") &&
             ok;
    }
    return ok;
}

} // namespace

int main() {
    bool success = true;
    success = test_keep_order_and_alignment<float>() && success;
    success = test_keep_order_and_alignment<double>() && success;
    success = test_duplicate_keep_keeps_first_row<float>() && success;
    success = test_duplicate_keep_keeps_first_row<double>() && success;
    success = test_primitive_sample_map() && success;
    success = test_primitive_fill_phenotype<float>() && success;
    success = test_primitive_fill_phenotype<double>() && success;
    success = test_composition_equality<float>() && success;
    success = test_composition_equality<double>() && success;
    success = test_migrated_mlma_sample_map() && success;
    success = test_migrated_mlma_phenotype<float>() && success;
    success = test_migrated_mlma_phenotype<double>() && success;
    if (!success) {
        std::cerr << "analysis.reml_sample_layout failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_sample_layout passed" << std::endl;
    return 0;
}
