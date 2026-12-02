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

std::string stripAnsi(std::string text) {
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
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return stripAnsi(capture.str());
}

long processId() {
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
        path = std::filesystem::temp_directory_path() / ("gcta_reml_input_test_" + std::to_string(stamp) + "_" + std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path);
    }

    std::filesystem::path path;
};

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

bool expectIds(const std::vector<std::string>& actual,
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

bool expectRows(const REMLInput::Rows& actual,
                const std::vector<std::string>& ids,
                const std::vector<std::vector<std::string>>& values,
                int columnCount, const std::string& label) {
    bool ok = expectIds(actual.ids, ids, label);
    ok = check(actual.columnCount == columnCount,
               label + " column count is not " + std::to_string(columnCount)) &&
         ok;
    ok = check(actual.values.size() == values.size(),
               label + " value row count differs") &&
         ok;
    for (std::size_t i = 0;
         i < std::min(actual.values.size(), values.size()); i++) {
        ok = check(actual.values[i] == values[i],
                   label + " row " + std::to_string(i) + " differs") &&
             ok;
    }
    return ok;
}

bool expectWeights(const REMLInput::Weights& actual,
                   const std::vector<std::string>& ids,
                   const std::vector<double>& values, const std::string& label) {
    bool ok = expectIds(actual.ids, ids, label);
    ok = check(actual.values.size() == values.size(),
               label + " weight count differs") &&
         ok;
    for (std::size_t i = 0; i < std::min(actual.values.size(), values.size()); i++) {
        ok = check(actual.values[i] == values[i],
                   label + " weight " + std::to_string(i) + " differs: " + std::to_string(actual.values[i]) + " != " + std::to_string(values[i])) &&
             ok;
    }
    return ok;
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path& directory,
                 const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    static int caseIndex = 0;
    const auto path = directory / ("fatal_" + std::to_string(processId()) + "_" + std::to_string(caseIndex++) + ".out");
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
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

std::string phenLog(const std::string& path, const std::string& middle,
                    int kept) {
    return "Reading phenotypes from [" + path + "].\n" + middle + "Non-missing phenotypes of " + std::to_string(kept) + " individuals are included from [" + path + "].\n";
}

bool testPhenotypeSelection(const std::filesystem::path& directory) {
    const auto path = directory / "selection.phen";
    const std::string filename = path.string();
    if (!writeFile(path,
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
    const std::vector<std::string> allIds = {
        "FID:IID", "F1:I1", "F2:I2", "F3:I3", "F4:I4", "DUP:I7", "F1:I1"};

    REMLInput::Phenotypes univariate;
    const std::string univariateLog = captureStdout([&]() {
        univariate = REMLInput::readPhenotypes(path, 1);
    });
    const std::vector<std::string> univariateIds = {
        "FID:IID", "F1:I1", "F4:I4", "DUP:I7", "F1:I1"};
    const std::vector<std::vector<std::string>> univariateValues = {
        raw[0], raw[1], raw[4], raw[5], raw[6]};
    if (!expectRows(univariate.rows, univariateIds, univariateValues, 2,
                    "univariate selection")) {
        return false;
    }
    if (!expectIds(univariate.familyIds,
                   {"FID", "F1", "F4", "DUP", "F1"},
                   "univariate family")) {
        return false;
    }
    if (!expectIds(univariate.individualIds,
                   {"IID", "I1", "I4", "I7", "I1"},
                   "univariate individual")) {
        return false;
    }
    if (!expectEqual(univariateLog,
                     phenLog(filename,
                             "There are 2 traits specified in the file [" + filename + "].\nTrait #1 is included for analysis.\n",
                             5),
                     "univariate selection log")) {
        return false;
    }

    // Trait 2 keeps rows whose trait 1 is missing, but discards a row only when
    // both selected traits are exactly -9 or NA. NaN, 2junk and every raw
    // string, including duplicates, survive unchanged.
    REMLInput::Phenotypes bivariate;
    const std::string bivariateLog = captureStdout([&]() {
        bivariate = REMLInput::readPhenotypes(path, 1, 2);
    });
    if (!expectRows(bivariate.rows, allIds, raw, 2, "bivariate selection")) {
        return false;
    }
    if (!expectEqual(bivariateLog,
                     phenLog(filename,
                             "There are 2 traits specified in the file [" + filename + "].\nTraits 1 and 2 are included in the bivariate "
                                                                                       "analysis.\n",
                             7),
                     "bivariate selection log")) {
        return false;
    }

    // Selecting only the second trait keeps NA in column 1 and drops NA in
    // column 2; the filter must use the selected column.
    REMLInput::Phenotypes second;
    captureStdout([&]() {
        second = REMLInput::readPhenotypes(path, 2);
    });
    const std::vector<std::string> secondIds = {
        "FID:IID", "F1:I1", "F2:I2", "F3:I3", "DUP:I7", "F1:I1"};
    const std::vector<std::vector<std::string>> secondValues = {
        raw[0], raw[1], raw[2], raw[3], raw[5], raw[6]};
    if (!expectRows(second.rows, secondIds, secondValues, 2,
                    "second trait selection")) {
        return false;
    }
    return true;
}

bool testPhenotypeDelimiters(const std::filesystem::path& directory) {
    const auto path = directory / "delimiters.phen";
    if (!writeFile(path,
                   "FID IID t1,t2\n"
                   "A I1 0.25;NA\n"
                   "B I2 NA,1.5\n"
                   "C I3 2;3\n")) {
        return false;
    }
    REMLInput::Phenotypes parsed;
    captureStdout([&]() {
        parsed = REMLInput::readPhenotypes(path, 1);
    });
    return expectRows(parsed.rows, {"FID:IID", "A:I1", "C:I3"},
                      {{"t1", "t2"}, {"0.25", "NA"}, {"2", "3"}}, 2,
                      "delimiter phenotypes");
}

bool testCovariates(const std::filesystem::path& directory) {
    const auto path = directory / "covariates.txt";
    const std::string filename = path.string();
    if (!writeFile(path,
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

    REMLInput::Rows rows;
    rows.ids = {"STALE:I"};
    rows.values = {{"stale"}};
    rows.columnCount = 99;
    const std::string quantitativeLog = captureStdout([&]() {
        const int count = REMLInput::readCovariates(path, rows, true);
        check(count == 2, "quantitative covariate count is not 2");
    });
    if (!expectRows(rows, ids, values, 2, "quantitative covariates")) {
        return false;
    }
    if (!expectEqual(quantitativeLog,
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
    rows.ids = {"STALE:I"};
    rows.values = {{"stale"}};
    rows.columnCount = 99;
    const std::string discreteLog = captureStdout([&]() {
        const int count = REMLInput::readCovariates(path, rows, false);
        check(count == 2, "discrete covariate count is not 2");
    });
    if (!expectRows(rows, ids, values, 2, "discrete covariates")) {
        return false;
    }
    if (!expectEqual(discreteLog,
                     "Reading discrete covariate(s) from [" + filename + "].\n"
                                                                         "2 discrete covariate(s) of 5 individuals are included from [" +
                         filename + "].\n",
                     "discrete covariate log")) {
        return false;
    }

    const auto delimiterPath = directory / "covariate_delimiters.txt";
    if (!writeFile(delimiterPath,
                   "FAM1 IND1 1.0,2.0\n"
                   "FAM2 IND2 3.0;4.0\n")) {
        return false;
    }
    REMLInput::Rows delimited;
    captureStdout([&]() {
        REMLInput::readCovariates(delimiterPath, delimited, true);
    });
    return expectRows(delimited, {"FAM1:IND1", "FAM2:IND2"},
                      {{"1.0", "2.0"}, {"3.0", "4.0"}}, 2,
                      "delimiter covariates");
}

bool testFactorAppend(const std::filesystem::path& directory) {
    const auto path = directory / "append.factor";
    if (!writeFile(path,
                   "FAM1 IND1 X 0.1\n"
                   "FAM2 IND2 Y 0.2\n")) {
        return false;
    }
    REMLInput::Rows rows;
    rows.ids = {"KEEP:I"};
    rows.values = {{"old"}};
    rows.columnCount = 7;

    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open append factor")) {
        return false;
    }
    const int width = REMLInput::readFactor(input, rows);
    if (!check(!input.is_open(), "readFactor did not close its stream")) {
        return false;
    }
    if (!check(width == 2, "readFactor returned the wrong width")) return false;
    return expectRows(rows, {"KEEP:I", "FAM1:IND1", "FAM2:IND2"},
                      {{"old"}, {"X", "0.1"}, {"Y", "0.2"}}, 2,
                      "appended factor");
}

bool testFactors(const std::filesystem::path& directory) {
    const auto path = directory / "factors.txt";
    const std::string filename = path.string();
    if (!writeFile(path,
                   "F1 I1 A\n"
                   "F2 I2 NA\n"
                   "F3 I3 B\n")) {
        return false;
    }

    REMLInput::Rows continuous;
    const std::string continuousLog = captureStdout([&]() {
        const int count = REMLInput::readEnvironmentalFactors(path, continuous, true);
        check(count == 1, "continuous GE count is not 1");
    });
    if (!expectRows(continuous, {"F1:I1", "F3:I3"}, {{"A"}, {"B"}}, 1,
                    "continuous GE")) {
        return false;
    }
    if (!expectEqual(continuousLog,
                     "Reading continuous environmental factor(s) for the analysis "
                     "of GE interaction from [" +
                         filename + "].\n"
                                    "1 continuous environmental factor(s) for 2 individuals are "
                                    "included from [" +
                         filename + "].\n",
                     "continuous GE log")) {
        return false;
    }

    REMLInput::Rows categorical;
    const std::string categoricalLog = captureStdout([&]() {
        const int count = REMLInput::readEnvironmentalFactors(path, categorical, false);
        check(count == 1, "categorical GE count is not 1");
    });
    if (!expectRows(categorical, {"F1:I1", "F3:I3"}, {{"A"}, {"B"}}, 1,
                    "categorical GE")) {
        return false;
    }
    return expectEqual(categoricalLog,
                       "Reading categorical environmental factor(s) for the "
                       "analysis of GE interaction from [" +
                           filename + "].\n"
                                      "1 categorical environmental factor(s) for 2 individuals "
                                      "are included from [" +
                           filename + "].\n",
                       "categorical GE log");
}

bool testWeights(const std::filesystem::path& directory) {
    const auto path = directory / "weights.txt";
    const std::string filename = path.string();
    if (!writeFile(path,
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

    REMLInput::Weights weights;
    const std::string log = captureStdout([&]() {
        weights = REMLInput::readWeights(path);
    });
    const std::vector<std::string> ids = {
        "FID:IID", "A:1", "B:2", "C:3", "D:4", "E:5", "J:10", "A:1", "K:11"};
    const std::vector<double> values = {
        1.0, 0.5, -9.0, -0.25, 0.0, 0.001, 4.0, 0.75, 2.5};
    if (!expectWeights(weights, ids, values, "weights")) return false;
    return expectEqual(log,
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

bool testPhenotypeErrors(const std::filesystem::path& directory) {
#ifndef _WIN32
    const auto path = directory / "extra_column.phen";
    const std::string filename = path.string();
    if (!writeFile(path,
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
    if (!expectFatal(directory, [&]() { REMLInput::readPhenotypes(path, 1); }, expected, "phenotype extra column")) {
        return false;
    }

    const auto boundsPath = directory / "bounds.phen";
    const std::string boundsFilename = boundsPath.string();
    if (!writeFile(boundsPath, "F1 I1 1 2\n")) return false;
    const std::string boundsExpected =
        "Reading phenotypes from [" + boundsFilename + "].\n"
                                                       "There are 2 traits specified in the file [" +
        boundsFilename + "].\n"
                         "Error: can not find the 3th trait in the file [" +
        boundsFilename + "].\n"
                         "An error occurs, please check the options or data\n";
    if (!expectFatal(directory, [&]() { REMLInput::readPhenotypes(boundsPath, 3); }, boundsExpected, "selected trait bound")) {
        return false;
    }
    const std::string secondExpected =
        "Reading phenotypes from [" + boundsFilename + "].\n"
                                                       "There are 2 traits specified in the file [" +
        boundsFilename + "].\n"
                         "Error: can not find the 3th trait in the file [" +
        boundsFilename + "].\n"
                         "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { REMLInput::readPhenotypes(boundsPath, 1, 3); }, secondExpected, "second trait bound");
#else
    (void)directory;
    return true;
#endif
}

bool testFactorErrors(const std::filesystem::path& directory) {
#ifndef _WIN32
    // The third row has NA, so the width failure proves widths are checked
    // before missing values can drop the row.
    const auto mismatch = directory / "factor_mismatch.txt";
    const std::string mismatchName = mismatch.string();
    if (!writeFile(mismatch,
                   "F1 I1 A 1\n"
                   "F2 I2 NA 2\n"
                   "F3 I3 NA\n")) {
        return false;
    }
    const std::string mismatchExpected =
        "Reading quantitative covariate(s) from [" + mismatchName + "].\n"
                                                                    "Error: each row should have the same number of columns.\n"
                                                                    "F3:I3\t NA\n"
                                                                    "An error occurs, please check the options or data\n";
    if (!expectFatal(directory, [&]() {
                        REMLInput::Rows rows;
                        REMLInput::readCovariates(mismatch, rows, true); }, mismatchExpected, "factor width mismatch")) {
        return false;
    }

    const auto idsOnly = directory / "ids_only.txt";
    const std::string idsName = idsOnly.string();
    if (!writeFile(idsOnly,
                   "F1 I1\n"
                   "F2 I2\n")) {
        return false;
    }
    const std::string continuousExpected =
        "Reading continuous environmental factor(s) for the analysis of GE "
        "interaction from [" +
        idsName + "].\n"
                  "Error: no continuous environmental factor is specified. Please check "
                  "the format of the file: " +
        idsName + ".\n"
                  "An error occurs, please check the options or data\n";
    if (!expectFatal(directory, [&]() {
                        REMLInput::Rows rows;
                        REMLInput::readEnvironmentalFactors(idsOnly, rows, true); }, continuousExpected, "continuous GE zero column")) {
        return false;
    }
    const std::string categoricalExpected =
        "Reading categorical environmental factor(s) for the analysis of GE "
        "interaction from [" +
        idsName + "].\n"
                  "Error: no categorical environmental factor is specified. Please check "
                  "the format of the file: " +
        idsName + ".\n"
                  "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() {
                           REMLInput::Rows rows;
                           REMLInput::readEnvironmentalFactors(idsOnly, rows, false); }, categoricalExpected, "categorical GE zero column");
#else
    (void)directory;
    return true;
#endif
}

bool testWeightErrors(const std::filesystem::path& directory) {
#ifndef _WIN32
    const auto path = directory / "weight_columns.txt";
    const std::string filename = path.string();
    if (!writeFile(path,
                   "F1 I1 1.0\n"
                   "F2 I2 2.0 extra\n")) {
        return false;
    }
    const std::string expected =
        "Reading weights from [" + filename + "].\n"
                                              "Error: 1 weight values are missing in line #3 in the file [" +
        filename + "]\n"
                   "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { REMLInput::readWeights(path); }, expected, "weight column count");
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

    if (!testPhenotypeSelection(directory.path) || !testPhenotypeDelimiters(directory.path) || !testCovariates(directory.path) || !testFactorAppend(directory.path) || !testFactors(directory.path) || !testWeights(directory.path) || !testPhenotypeErrors(directory.path) || !testFactorErrors(directory.path) || !testWeightErrors(directory.path)) {
        return 1;
    }

    std::cout << "analysis.reml_input passed" << std::endl;
    return 0;
}
