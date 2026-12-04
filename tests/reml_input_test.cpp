#include "analysis/reml/REMLInput.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <sched.h>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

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

long process_id() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto stamp = std::chrono::high_resolution_clock::now()
                               .time_since_epoch()
                               .count();
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_input_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
        std::filesystem::create_directories(path_);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path_);
    }

    std::filesystem::path path_;
};

bool write_file(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

bool expect_ids(const std::vector<std::string>& actual,
                const std::vector<std::string>& expected,
                const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " IDs differ" << std::endl;
    for (std::size_t i = 0; i < std::max(actual.size(), expected.size()); i++) {
        const std::string left = i < actual.size() ? actual[i] : "<missing>";
        const std::string right = i < expected.size() ? expected[i] : "<missing>";
        std::cerr << "  " << i << ": [" << left << "] != [" << right << "]"
                  << std::endl;
    }
    return false;
}

bool expect_rows(const reml_input::Rows& actual,
                 const std::vector<std::string>& ids,
                 const std::vector<std::vector<std::string>>& values,
                 int column_count, const std::string& label) {
    bool ok = expect_ids(actual.ids_, ids, label);
    ok = check(actual.column_count_ == column_count,
               label + " column count is not " + std::to_string(column_count)) &&
         ok;
    ok = check(actual.values_.size() == values.size(),
               label + " value row count differs") &&
         ok;
    for (std::size_t i = 0;
         i < std::min(actual.values_.size(), values.size()); i++) {
        ok = check(actual.values_[i] == values[i],
                   label + " row " + std::to_string(i) + " differs") &&
             ok;
    }
    return ok;
}

bool expect_weights(const reml_input::Weights& actual,
                    const std::vector<std::string>& ids,
                    const std::vector<double>& values, const std::string& label) {
    bool ok = expect_ids(actual.ids_, ids, label);
    ok = check(actual.values_.size() == values.size(),
               label + " weight count differs") &&
         ok;
    for (std::size_t i = 0; i < std::min(actual.values_.size(), values.size()); i++) {
        ok = check(actual.values_[i] == values[i],
                   label + " weight " + std::to_string(i) + " differs: " + std::to_string(actual.values_[i]) + " != " + std::to_string(values[i])) &&
             ok;
    }
    return ok;
}

#ifndef _WIN32
bool expect_fatal(const std::filesystem::path& directory,
                  const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    static int case_index = 0;
    const auto path = directory / ("fatal_" + std::to_string(process_id()) + "_" + std::to_string(case_index++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               label + " was accepted")) {
        return false;
    }
    return expect_equal(strip_ansi(contents), expected, label + " diagnostic");
}
#endif

std::string phen_log(const std::string& path, const std::string& middle,
                     int kept) {
    return "Reading phenotypes from [" + path + "].\n" + middle + "Non-missing phenotypes of " + std::to_string(kept) + " individuals are included from [" + path + "].\n";
}

bool test_phenotype_selection(const std::filesystem::path& directory) {
    const auto path = directory / "selection.phen";
    const std::string filename = path.string();
    if (!write_file(path,
                    "FID IID trait1 trait2\n"
                    "F1 I1 1.5 NaN\n"
                    "F2 I2 NA 2junk\n"
                    "F3 I3 -9 3.5\n"
                    "F4 I4 4.5 NA\n"
                    "F5 I5 -9 -9\n"
                    "F6 I6 NA -9\n"
                    "DUP I7 1.5 NaN\n"
                    "F1 I1 1.5 NaN\n")) {
        return false;
    }

    const std::vector<std::vector<std::string>> raw = {
        {"trait1", "trait2"},
        {"1.5", "NaN"},
        {"NA", "2junk"},
        {"-9", "3.5"},
        {"4.5", "NA"},
        {"1.5", "NaN"},
        {"1.5", "NaN"}};
    const std::vector<std::string> all_ids = {
        "FID:IID", "F1:I1", "F2:I2", "F3:I3", "F4:I4", "DUP:I7", "F1:I1"};

    reml_input::Phenotypes univariate;
    const std::string univariate_log = capture_stdout([&]() {
        univariate = reml_input::read_phenotypes(path, 1);
    });
    const std::vector<std::string> univariate_ids = {
        "FID:IID", "F1:I1", "F4:I4", "DUP:I7", "F1:I1"};
    const std::vector<std::vector<std::string>> univariate_values = {
        raw[0], raw[1], raw[4], raw[5], raw[6]};
    if (!expect_rows(univariate.rows_, univariate_ids, univariate_values, 2,
                     "univariate selection")) {
        return false;
    }
    if (!expect_ids(univariate.family_ids_,
                    {"FID", "F1", "F4", "DUP", "F1"},
                    "univariate family")) {
        return false;
    }
    if (!expect_ids(univariate.individual_ids_,
                    {"IID", "I1", "I4", "I7", "I1"},
                    "univariate individual")) {
        return false;
    }
    if (!expect_equal(univariate_log,
                      phen_log(filename,
                               "There are 2 traits specified in the file [" + filename + "].\nTrait #1 is included for analysis.\n",
                               5),
                      "univariate selection log")) {
        return false;
    }

    // Trait 2 keeps rows whose trait 1 is missing, but discards a row only when
    // both selected traits are exactly -9 or NA. NaN, 2junk and every raw
    // string, including duplicates, survive unchanged.
    reml_input::Phenotypes bivariate;
    const std::string bivariate_log = capture_stdout([&]() {
        bivariate = reml_input::read_phenotypes(path, 1, 2);
    });
    if (!expect_rows(bivariate.rows_, all_ids, raw, 2, "bivariate selection")) {
        return false;
    }
    if (!expect_equal(bivariate_log,
                      phen_log(filename,
                               "There are 2 traits specified in the file [" + filename + "].\nTraits 1 and 2 are included in the bivariate "
                                                                                         "analysis.\n",
                               7),
                      "bivariate selection log")) {
        return false;
    }

    // Selecting only the second trait keeps NA in column 1 and drops NA in
    // column 2; the filter must use the selected column.
    reml_input::Phenotypes second;
    capture_stdout([&]() {
        second = reml_input::read_phenotypes(path, 2);
    });
    const std::vector<std::string> second_ids = {
        "FID:IID", "F1:I1", "F2:I2", "F3:I3", "DUP:I7", "F1:I1"};
    const std::vector<std::vector<std::string>> second_values = {
        raw[0], raw[1], raw[2], raw[3], raw[5], raw[6]};
    if (!expect_rows(second.rows_, second_ids, second_values, 2,
                     "second trait selection")) {
        return false;
    }
    return true;
}

bool test_phenotype_delimiters(const std::filesystem::path& directory) {
    const auto path = directory / "delimiters.phen";
    if (!write_file(path,
                    "FID IID t1,t2\n"
                    "A I1 0.25;NA\n"
                    "B I2 NA,1.5\n"
                    "C I3 2;3\n")) {
        return false;
    }
    reml_input::Phenotypes parsed;
    capture_stdout([&]() {
        parsed = reml_input::read_phenotypes(path, 1);
    });
    return expect_rows(parsed.rows_, {"FID:IID", "A:I1", "C:I3"},
                       {{"t1", "t2"}, {"0.25", "NA"}, {"2", "3"}}, 2,
                       "delimiter phenotypes");
}

bool test_covariates(const std::filesystem::path& directory) {
    const auto path = directory / "covariates.txt";
    const std::string filename = path.string();
    if (!write_file(path,
                    "FID IID q1 q2\n"
                    "A I1 0.5 NaN\n"
                    "B I2 NA 1.0\n"
                    "C I3 -9 2.0\n"
                    "D I4 1.0 NA\n"
                    "E I5 2.0 -9\n"
                    "F I6 1.0 2.0\n"
                    "G I7 . na\n"
                    "H I8 1e-3 4\n")) {
        return false;
    }
    const std::vector<std::string> ids = {
        "FID:IID", "A:I1", "F:I6", "G:I7", "H:I8"};
    const std::vector<std::vector<std::string>> values = {
        {"q1", "q2"},
        {"0.5", "NaN"},
        {"1.0", "2.0"},
        {".", "na"},
        {"1e-3", "4"}};

    reml_input::Rows rows;
    rows.ids_ = {"STALE:I"};
    rows.values_ = {{"stale"}};
    rows.column_count_ = 99;
    const std::string quantitative_log = capture_stdout([&]() {
        const int count = reml_input::read_covariates(path, rows, true);
        check(count == 2, "quantitative covariate count is not 2");
    });
    if (!expect_rows(rows, ids, values, 2, "quantitative covariates")) {
        return false;
    }
    if (!expect_equal(quantitative_log,
                      "Reading quantitative covariate(s) from [" + filename + "].\n"
                                                                              "2 quantitative covariate(s) of 5 individuals are included "
                                                                              "from [" +
                          filename + "].\n",
                      "quantitative covariate log")) {
        return false;
    }

    // The same table read as discrete data clears the previous contents and
    // uses the discrete wording. Only the exact strings -9 and NA drop rows;
    // NaN, "." and "na" remain.
    rows.ids_ = {"STALE:I"};
    rows.values_ = {{"stale"}};
    rows.column_count_ = 99;
    const std::string discrete_log = capture_stdout([&]() {
        const int count = reml_input::read_covariates(path, rows, false);
        check(count == 2, "discrete covariate count is not 2");
    });
    if (!expect_rows(rows, ids, values, 2, "discrete covariates")) {
        return false;
    }
    if (!expect_equal(discrete_log,
                      "Reading discrete covariate(s) from [" + filename + "].\n"
                                                                          "2 discrete covariate(s) of 5 individuals are included from [" +
                          filename + "].\n",
                      "discrete covariate log")) {
        return false;
    }

    const auto delimiter_path = directory / "covariate_delimiters.txt";
    if (!write_file(delimiter_path,
                    "FAM1 IND1 1.0,2.0\n"
                    "FAM2 IND2 3.0;4.0\n")) {
        return false;
    }
    reml_input::Rows delimited;
    capture_stdout([&]() {
        reml_input::read_covariates(delimiter_path, delimited, true);
    });
    return expect_rows(delimited, {"FAM1:IND1", "FAM2:IND2"},
                       {{"1.0", "2.0"}, {"3.0", "4.0"}}, 2,
                       "delimiter covariates");
}

bool test_factor_append(const std::filesystem::path& directory) {
    const auto path = directory / "append.factor";
    if (!write_file(path,
                    "FAM1 IND1 X 0.1\n"
                    "FAM2 IND2 Y 0.2\n")) {
        return false;
    }
    reml_input::Rows rows;
    rows.ids_ = {"KEEP:I"};
    rows.values_ = {{"old"}};
    rows.column_count_ = 7;

    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open append factor")) {
        return false;
    }
    const int width = reml_input::read_factor(input, rows);
    if (!check(!input.is_open(), "readFactor did not close its stream")) {
        return false;
    }
    if (!check(width == 2, "readFactor returned the wrong width")) return false;
    return expect_rows(rows, {"KEEP:I", "FAM1:IND1", "FAM2:IND2"},
                       {{"old"}, {"X", "0.1"}, {"Y", "0.2"}}, 2,
                       "appended factor");
}

bool test_factors(const std::filesystem::path& directory) {
    const auto path = directory / "factors.txt";
    const std::string filename = path.string();
    if (!write_file(path,
                    "F1 I1 A\n"
                    "F2 I2 NA\n"
                    "F3 I3 B\n")) {
        return false;
    }

    reml_input::Rows continuous;
    const std::string continuous_log = capture_stdout([&]() {
        const int count = reml_input::read_environmental_factors(path, continuous, true);
        check(count == 1, "continuous GE count is not 1");
    });
    if (!expect_rows(continuous, {"F1:I1", "F3:I3"}, {{"A"}, {"B"}}, 1,
                     "continuous GE")) {
        return false;
    }
    if (!expect_equal(continuous_log,
                      "Reading continuous environmental factor(s) for the analysis "
                      "of GE interaction from [" +
                          filename + "].\n"
                                     "1 continuous environmental factor(s) for 2 individuals are "
                                     "included from [" +
                          filename + "].\n",
                      "continuous GE log")) {
        return false;
    }

    reml_input::Rows categorical;
    const std::string categorical_log = capture_stdout([&]() {
        const int count = reml_input::read_environmental_factors(path, categorical, false);
        check(count == 1, "categorical GE count is not 1");
    });
    if (!expect_rows(categorical, {"F1:I1", "F3:I3"}, {{"A"}, {"B"}}, 1,
                     "categorical GE")) {
        return false;
    }
    return expect_equal(categorical_log,
                        "Reading categorical environmental factor(s) for the "
                        "analysis of GE interaction from [" +
                            filename + "].\n"
                                       "1 categorical environmental factor(s) for 2 individuals "
                                       "are included from [" +
                            filename + "].\n",
                        "categorical GE log");
}

bool test_weights(const std::filesystem::path& directory) {
    const auto path = directory / "weights.txt";
    const std::string filename = path.string();
    if (!write_file(path,
                    "FID IID 1.0 junk\n"
                    "A 1 0.5 junk\n"
                    "B 2 -9 junk\n"
                    "C 3 -0.25 more\n"
                    "D 4 0 junk\n"
                    "E 5 1e-3 secondary\n"
                    "F 6 1.5abc junk\n"
                    "G 7 abc junk\n"
                    "H 8 nan junk\n"
                    "I 9 inf junk\n"
                    "J 10 4.0 5.0\n"
                    "A 1 0.75 junk\n"
                    "K 11 +2.5 junk\n")) {
        return false;
    }

    reml_input::Weights weights;
    const std::string log = capture_stdout([&]() {
        weights = reml_input::read_weights(path);
    });
    const std::vector<std::string> ids = {
        "FID:IID", "A:1", "B:2", "C:3", "D:4", "E:5", "J:10", "A:1", "K:11"};
    const std::vector<double> values = {
        1.0, 0.5, -9.0, -0.25, 0.0, 0.001, 4.0, 0.75, 2.5};
    if (!expect_weights(weights, ids, values, "weights")) return false;
    return expect_equal(log,
                        "Reading weights from [" + filename + "].\n"
                                                              "There are 2 weights specified in the file [" +
                            filename + "], however, only the first one is used.\n"
                                       "Warning: ignored line #8.\n"
                                       "Warning: ignored line #9.\n"
                                       "Warning: ignored line #10.\n"
                                       "Warning: ignored line #11.\n"
                                       "Non-missing weights of 9 individuals are included from [" +
                            filename + "].\n",
                        "weight log");
}

bool test_phenotype_errors(const std::filesystem::path& directory) {
#ifndef _WIN32
    const auto path = directory / "extra_column.phen";
    const std::string filename = path.string();
    if (!write_file(path,
                    "F1 I1 1 2\n"
                    "F2 I2 3 4 5\n")) {
        return false;
    }
    const std::string expected =
        "Reading phenotypes from [" + filename + "].\n"
                                                 "There are 2 traits specified in the file [" +
        filename + "].\n"
                   "Trait #1 is included for analysis.\n"
                   "Error: 1 phenotype values are missing in line #3 in the file [" +
        filename + "]\n"
                   "An error occurs, please check the options or data\n";
    if (!expect_fatal(directory, [&]() { reml_input::read_phenotypes(path, 1); }, expected, "phenotype extra column")) {
        return false;
    }

    const auto bounds_path = directory / "bounds.phen";
    const std::string bounds_filename = bounds_path.string();
    if (!write_file(bounds_path, "F1 I1 1 2\n")) return false;
    const std::string bounds_expected =
        "Reading phenotypes from [" + bounds_filename + "].\n"
                                                        "There are 2 traits specified in the file [" +
        bounds_filename + "].\n"
                          "Error: can not find the 3th trait in the file [" +
        bounds_filename + "].\n"
                          "An error occurs, please check the options or data\n";
    if (!expect_fatal(directory, [&]() { reml_input::read_phenotypes(bounds_path, 3); }, bounds_expected, "selected trait bound")) {
        return false;
    }
    const std::string second_expected =
        "Reading phenotypes from [" + bounds_filename + "].\n"
                                                        "There are 2 traits specified in the file [" +
        bounds_filename + "].\n"
                          "Error: can not find the 3th trait in the file [" +
        bounds_filename + "].\n"
                          "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { reml_input::read_phenotypes(bounds_path, 1, 3); }, second_expected, "second trait bound");
#else
    (void)directory;
    return true;
#endif
}

bool test_factor_errors(const std::filesystem::path& directory) {
#ifndef _WIN32
    // The third row has NA, so the width failure proves widths are checked
    // before missing values can drop the row.
    const auto mismatch = directory / "factor_mismatch.txt";
    const std::string mismatch_name = mismatch.string();
    if (!write_file(mismatch,
                    "F1 I1 A 1\n"
                    "F2 I2 NA 2\n"
                    "F3 I3 NA\n")) {
        return false;
    }
    const std::string mismatch_expected =
        "Reading quantitative covariate(s) from [" + mismatch_name + "].\n"
                                                                     "Error: each row should have the same number of columns.\n"
                                                                     "F3:I3\t NA\n"
                                                                     "An error occurs, please check the options or data\n";
    if (!expect_fatal(directory, [&]() {
                        reml_input::Rows rows;
                        reml_input::read_covariates(mismatch, rows, true); }, mismatch_expected, "factor width mismatch")) {
        return false;
    }

    const auto ids_only = directory / "ids_only.txt";
    const std::string ids_name = ids_only.string();
    if (!write_file(ids_only,
                    "F1 I1\n"
                    "F2 I2\n")) {
        return false;
    }
    const std::string continuous_expected =
        "Reading continuous environmental factor(s) for the analysis of GE "
        "interaction from [" +
        ids_name + "].\n"
                   "Error: no continuous environmental factor is specified. Please check "
                   "the format of the file: " +
        ids_name + ".\n"
                   "An error occurs, please check the options or data\n";
    if (!expect_fatal(directory, [&]() {
                        reml_input::Rows rows;
                        reml_input::read_environmental_factors(ids_only, rows, true); }, continuous_expected, "continuous GE zero column")) {
        return false;
    }
    const std::string categorical_expected =
        "Reading categorical environmental factor(s) for the analysis of GE "
        "interaction from [" +
        ids_name + "].\n"
                   "Error: no categorical environmental factor is specified. Please check "
                   "the format of the file: " +
        ids_name + ".\n"
                   "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() {
                           reml_input::Rows rows;
                           reml_input::read_environmental_factors(ids_only, rows, false); }, categorical_expected, "categorical GE zero column");
#else
    (void)directory;
    return true;
#endif
}

bool test_weight_errors(const std::filesystem::path& directory) {
#ifndef _WIN32
    const auto path = directory / "weight_columns.txt";
    const std::string filename = path.string();
    if (!write_file(path,
                    "F1 I1 1.0\n"
                    "F2 I2 2.0 extra\n")) {
        return false;
    }
    const std::string expected =
        "Reading weights from [" + filename + "].\n"
                                              "Error: 1 weight values are missing in line #3 in the file [" +
        filename + "]\n"
                   "An error occurs, please check the options or data\n";
    return expect_fatal(directory, [&]() { reml_input::read_weights(path); }, expected, "weight column count");
#else
    (void)directory;
    return true;
#endif
}

} // namespace

int main() {
    TempDirectory directory;
    if (!directory.valid()) {
        std::cerr << "could not create temporary directory" << std::endl;
        return 1;
    }

    if (!test_phenotype_selection(directory.path_) || !test_phenotype_delimiters(directory.path_) || !test_covariates(directory.path_) || !test_factor_append(directory.path_) || !test_factors(directory.path_) || !test_weights(directory.path_) || !test_phenotype_errors(directory.path_) || !test_factor_errors(directory.path_) || !test_weight_errors(directory.path_)) {
        return 1;
    }

    std::cout << "analysis.reml_input passed" << std::endl;
    return 0;
}
