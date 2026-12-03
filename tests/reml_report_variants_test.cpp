#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSummary.h"

#include <Eigen/Dense>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#ifndef _WIN32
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

class CoutCapture {
  public:
    CoutCapture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
        std::cout.setf(std::ios::fmtflags(0), std::ios::floatfield);
        std::cout.precision(6);
    }
    ~CoutCapture() {
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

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
        path = std::filesystem::temp_directory_path() /
               ("gcta_reml_report_variants_" + std::to_string(stamp) + "_" +
                std::to_string(processId()));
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

std::string readFile(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

template <typename Scalar>
using Matrix = REMLReport::Matrix<Scalar>;

template <typename Scalar>
using Vector = REMLReport::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> makeVector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
Matrix<Scalar> makeMatrix(
    std::initializer_list<std::initializer_list<double>> rows) {
    const auto rowCount = static_cast<int>(rows.size());
    const int columnCount =
        rowCount == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(rowCount, columnCount);
    int row = 0;
    for (const auto& values : rows) {
        int column = 0;
        for (double value : values) {
            result(row, column++) = static_cast<Scalar>(value);
        }
        row++;
    }
    return result;
}

template <typename Scalar>
struct FixtureData {
    Vector<Scalar> varianceComponents;
    Matrix<Scalar> information;
    Vector<Scalar> fixedEffects;
    Matrix<Scalar> fixedEffectCovariance;
    REMLSummary::VarianceLayout varianceLayout;
    REMLSummary::VpEstimates phenotypicVariance;
    std::vector<REMLSummary::Estimate> heritability;
    std::optional<BivariateREML::CorrelationLayout> bivariate;
    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    REMLReport::CaseControl trait1;
    REMLReport::CaseControl trait2;
    bool printInformation = false;
    double logLikelihood = 0.0;
    double likelihoodRatio = 0.0;
    std::optional<REMLReport::ReducedModel> reducedModel;
    std::optional<REMLReport::FixedCorrelationModel> fixedCorrelationModel;
    int sampleCount = 0;
    bool estimateFixedEffects = false;
    bool estimateFixedEffectVariance = false;
};

template <typename Scalar>
REMLReport::Input<Scalar> inputOf(const FixtureData<Scalar>& data,
                                  const std::string& prefix) {
    return REMLReport::Input<Scalar>{
        data.varianceComponents, data.information, data.fixedEffects,
        data.fixedEffectCovariance, data.varianceLayout, data.phenotypicVariance,
        data.heritability, data.bivariate, data.variableNames,
        data.heritabilityNames, data.trait1, data.trait2, data.printInformation,
        data.logLikelihood, data.likelihoodRatio, data.reducedModel,
        data.fixedCorrelationModel, data.sampleCount, data.estimateFixedEffects,
        data.estimateFixedEffectVariance, prefix};
}

struct ReportRun {
    std::string console;
    std::string file;
};

template <typename Scalar>
bool runFixture(const FixtureData<Scalar>& data, const std::string& prefix,
                ReportRun& run, const std::string& label) {
    CoutCapture capture;
    REMLReport::write(inputOf(data, prefix));
    run.console = stripAnsi(capture.str());
    run.file = readFile(prefix + ".hsq");
    return check(std::filesystem::exists(prefix + ".hsq"),
                 label + " did not write its .hsq file");
}

// Three-component univariate case-control fixture with P = K = 0.5. The
// transformed values are the observed ones times 1.5707963299561007.
template <typename Scalar>
FixtureData<Scalar> fixtureMultiComponent() {
    FixtureData<Scalar> data;
    data.varianceComponents = makeVector<Scalar>({0.4, 0.1, 0.5});
    data.information = makeMatrix<Scalar>(
        {{0.014, 0.002, 0.0}, {0.002, 0.00375, 0.0}, {0.0, 0.0, 0.01625}});
    data.varianceLayout.trait1 = {0, 1, 2};
    data.phenotypicVariance.trait1 = REMLSummary::Estimate{1.0, 0.038};
    data.heritability = {REMLSummary::Estimate{0.4, 0.00728},
                         REMLSummary::Estimate{0.1, 0.00298}};
    data.variableNames = {"V(G1)", "V(G2)", "V(e)"};
    data.heritabilityNames = {"V(G1)/Vp", "V(G2)/Vp"};
    data.trait1 = REMLReport::CaseControl{true, 0.5, 0.5};
    data.logLikelihood = -3.25;
    data.sampleCount = 30;
    return data;
}

// One genetic pair with both traits case-control. The liability factors are
// C(0.5, 0.2) = 1.3064773620 and C(0.4, 0.1) = 1.0957922069.
template <typename Scalar>
FixtureData<Scalar> fixtureBivariateBoth() {
    FixtureData<Scalar> data;
    data.varianceComponents = makeVector<Scalar>({0.3, 0.2, 0.05, 0.7, 0.8});
    data.information = makeMatrix<Scalar>({{0.04, 0.0, 0.0, 0.0, 0.0},
                                           {0.0, 0.09, 0.0, 0.0, 0.0},
                                           {0.0, 0.0, 0.0025, 0.0, 0.0},
                                           {0.0, 0.0, 0.0, 0.16, 0.0},
                                           {0.0, 0.0, 0.0, 0.0, 0.25}});
    data.varianceLayout.trait1 = {0, 3};
    data.varianceLayout.trait2 = {1, 4};
    data.phenotypicVariance.trait1 = REMLSummary::Estimate{1.0, 0.20};
    data.phenotypicVariance.trait2 = REMLSummary::Estimate{1.0, 0.34};
    data.heritability = {REMLSummary::Estimate{0.3, 0.034},
                         REMLSummary::Estimate{0.2, 0.0676},
                         REMLSummary::Estimate{-2.0, -2.0},
                         REMLSummary::Estimate{-2.0, -2.0}};
    data.bivariate = BivariateREML::CorrelationLayout{{0, 3}, {1, 4}, {2}};
    data.variableNames = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1",
                          "V(e)_tr2"};
    data.heritabilityNames = {"V(G)/Vp_tr1", "V(G)/Vp_tr2"};
    data.trait1 = REMLReport::CaseControl{true, 0.5, 0.2};
    data.trait2 = REMLReport::CaseControl{true, 0.4, 0.1};
    data.logLikelihood = -12.345;
    data.sampleCount = 40;
    return data;
}

template <typename Scalar>
FixtureData<Scalar> fixtureBivariateTrait1Only() {
    FixtureData<Scalar> data = fixtureBivariateBoth<Scalar>();
    data.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    return data;
}

template <typename Scalar>
FixtureData<Scalar> fixtureBivariateInactive() {
    FixtureData<Scalar> data = fixtureBivariateBoth<Scalar>();
    data.trait1 = REMLReport::CaseControl{true, 0.5, -1.0};
    data.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    data.logLikelihood = -2.5;
    return data;
}

// Two fixed effects exercise the plural labels and the X_2 row.
template <typename Scalar>
FixtureData<Scalar> fixtureFixedEffects() {
    FixtureData<Scalar> data;
    data.varianceComponents = makeVector<Scalar>({0.25, 0.75});
    data.information = makeMatrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.varianceLayout.trait1 = {0, 1};
    data.phenotypicVariance.trait1 = REMLSummary::Estimate{1.0, 0.13};
    data.heritability = {REMLSummary::Estimate{0.25, 0.028125}};
    data.variableNames = {"V(G)", "V(e)"};
    data.heritabilityNames = {"V(G)/Vp"};
    data.fixedEffects = makeVector<Scalar>({0.5, -0.25});
    data.fixedEffectCovariance = makeMatrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.estimateFixedEffects = true;
    data.estimateFixedEffectVariance = true;
    data.logLikelihood = -8.5;
    data.sampleCount = 10;
    return data;
}

// Two-component univariate case-control: no sum of V(G) is reported.
template <typename Scalar>
FixtureData<Scalar> fixtureUnivariateCaseControl() {
    FixtureData<Scalar> data;
    data.varianceComponents = makeVector<Scalar>({0.25, 0.75});
    data.information = makeMatrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.varianceLayout.trait1 = {0, 1};
    data.phenotypicVariance.trait1 = REMLSummary::Estimate{1.0, 0.13};
    data.heritability = {REMLSummary::Estimate{0.25, 0.028125}};
    data.variableNames = {"V(G)", "V(e)"};
    data.heritabilityNames = {"V(G)/Vp"};
    data.trait1 = REMLReport::CaseControl{true, 0.5, 0.2};
    data.logLikelihood = -6.5;
    data.sampleCount = 10;
    return data;
}

std::string saved(const std::string& prefix) {
    return "\nSummary result of REML analysis has been saved in the file [" +
           prefix + ".hsq].\n";
}

std::string multiConsole(const std::string& prefix) {
    return "\n"
           "Summary result of REML analysis:\n"
           "Source\tVariance\tSE\n"
           "V(G1)\t0.400000\t0.118322\n"
           "V(G2)\t0.100000\t0.061237\n"
           "V(e)\t0.500000\t0.127475\n"
           "Vp\t1.000000\t0.194936\n"
           "V(G1)/Vp\t0.400000\t0.085323\n"
           "V(G2)/Vp\t0.100000\t0.054589\n"
           "\n"
           "Sum of V(G)/Vp\t0.500000\t0.097468\n"
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.500000)\n"
           "V(G1)/Vp_L\t0.628319\t0.134025\n"
           "V(G2)/Vp_L\t0.157080\t0.085749\n"
           "\n"
           "Sum of V(G)_L/Vp\t0.785398\t0.153102\n" +
           saved(prefix);
}

std::string multiFile() {
    return "Source\tVariance\tSE\n"
           "V(G1)\t0.400000\t0.118322\n"
           "V(G2)\t0.100000\t0.061237\n"
           "V(e)\t0.500000\t0.127475\n"
           "Vp\t1.000000\t0.194936\n"
           "V(G1)/Vp\t0.400000\t0.085323\n"
           "V(G2)/Vp\t0.100000\t0.054589\n"
           "\n"
           "Sum of V(G)/Vp\t0.500000\t0.097468\n"
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.500000)\n"
           "V(G1)/Vp_L\t0.628319\t0.134025\n"
           "V(G2)/Vp_L\t0.157080\t0.085749\n"
           "\n"
           "Sum of V(G)_L/Vp\t0.785398\t0.153102\n"
           "logL\t-3.250\n"
           "n\t30\n";
}

std::string bivariateRows() {
    return "Source\tVariance\tSE\n"
           "V(G)_tr1\t0.300000\t0.200000\n"
           "V(G)_tr2\t0.200000\t0.300000\n"
           "C(G)_tr12\t0.050000\t0.050000\n"
           "V(e)_tr1\t0.700000\t0.400000\n"
           "V(e)_tr2\t0.800000\t0.500000\n"
           "Vp_tr1\t1.000000\t0.447214\n"
           "Vp_tr2\t1.000000\t0.583095\n"
           "V(G)/Vp_tr1\t0.300000\t0.184391\n"
           "V(G)/Vp_tr2\t0.200000\t0.260000\n";
}

std::string bivariateBothConsole(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariateRows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "Proportion of cases in the sample = 0.500000 for trait #1; User-specified disease prevalence = 0.200000 for trait #1\n"
           "Proportion of cases in the sample = 0.400000 for trait #2; User-specified disease prevalence = 0.100000 for trait #2\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\t0.219158\t0.284906\n"
           "rG\t0.204124\t0.264072\n" +
           saved(prefix);
}

std::string bivariateBothFile() {
    return bivariateRows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000 for disease 1 and = 0.100000 for disease 2)\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\t0.219158\t0.284906\n"
           "rG\t0.204124\t0.264072\n"
           "logL\t-12.345\n"
           "n\t40\n";
}

std::string bivariateTrait1Console(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariateRows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "Proportion of cases in the sample = 0.500000 for trait #1; User-specified disease prevalence = 0.200000 for trait #1\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "rG\t0.204124\t0.264072\n" +
           saved(prefix);
}

std::string bivariateTrait1File() {
    return bivariateRows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000 for disease 1 and = -1.000000 for disease 2)\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\tinf\tinf\n"
           "rG\t0.204124\t0.264072\n"
           "logL\t-12.345\n"
           "n\t40\n";
}

std::string bivariateInactiveConsole(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariateRows() +
           "rG\t0.204124\t0.264072\n" + saved(prefix);
}

std::string bivariateInactiveFile() {
    return bivariateRows() +
           "rG\t0.204124\t0.264072\n"
           "logL\t-2.500\n"
           "n\t40\n";
}

std::string fixedEffectsConsole(const std::string& prefix) {
    return "\n"
           "Summary result of REML analysis:\n"
           "Source\tVariance\tSE\n"
           "V(G)\t0.250000\t0.200000\n"
           "V(e)\t0.750000\t0.300000\n"
           "Vp\t1.000000\t0.360555\n"
           "V(G)/Vp\t0.250000\t0.167705\n"
           "\n"
           "Estimates of fixed effects:\n"
           "\n"
           "Source\tEstimate\tSE\n"
           "mean\t0.500000\t0.200000\n"
           "X_2\t-0.250000\t0.300000\n"
           "\n"
           "Variance-covariance matrix of the estimated fixed effects:\n"
           "0.040000\t0.010000\t\n"
           "0.010000\t0.090000\t\n" +
           saved(prefix);
}

std::string fixedEffectsFile() {
    return "Source\tVariance\tSE\n"
           "V(G)\t0.250000\t0.200000\n"
           "V(e)\t0.750000\t0.300000\n"
           "Vp\t1.000000\t0.360555\n"
           "V(G)/Vp\t0.250000\t0.167705\n"
           "logL\t-8.500\n"
           "n\t10\n"
           "\n"
           "Fix_eff\tSE\n"
           "0.500000\t0.200000\n"
           "-0.250000\t0.300000\n";
}

std::string univariateCaseControlConsole(const std::string& prefix) {
    return "\n"
           "Summary result of REML analysis:\n"
           "Source\tVariance\tSE\n"
           "V(G)\t0.250000\t0.200000\n"
           "V(e)\t0.750000\t0.300000\n"
           "Vp\t1.000000\t0.360555\n"
           "V(G)/Vp\t0.250000\t0.167705\n"
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000)\n"
           "V(G)/Vp_L\t0.326619\t0.219103\n" +
           saved(prefix);
}

std::string univariateCaseControlFile() {
    return "Source\tVariance\tSE\n"
           "V(G)\t0.250000\t0.200000\n"
           "V(e)\t0.750000\t0.300000\n"
           "Vp\t1.000000\t0.360555\n"
           "V(G)/Vp\t0.250000\t0.167705\n"
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000)\n"
           "V(G)/Vp_L\t0.326619\t0.219103\n"
           "logL\t-6.500\n"
           "n\t10\n";
}

// The one-tailed probability at one fixed rG value is half the chi-square
// upper tail with one degree of freedom, which is 0.1586552539; a second value
// raises df to two and gives 0.3032653299.
std::string fixedCorrelationFile(double logL) {
    std::ostringstream stream;
    stream << bivariateRows()
           << "rG\t0.204124\t0.264072\n"
           << "logL\t" << std::fixed << std::setprecision(3) << logL << "\n"
           << "logL0\t-5.000 (when rG fixed at 0.500\t0.250)\n"
           << "LRT\t1.000\n"
           << "df\t2\n"
           << "Pval\t3.0327e-01 (one-tailed test)\n"
           << "n\t40\n";
    return stream.str();
}

std::string fixedCorrelationConsole(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariateRows() +
           "rG\t0.204124\t0.264072\n" + saved(prefix);
}

template <typename Scalar>
bool testMultiComponent(const TempDirectory& directory,
                        const std::string& label) {
    const std::string prefix = (directory.path / ("multi_" + label)).string();
    const FixtureData<Scalar> data = fixtureMultiComponent<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, multiConsole(prefix), label + " console");
    ok = expectEqual(run.file, multiFile(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool testBivariateBoth(const TempDirectory& directory,
                       const std::string& label) {
    const std::string prefix = (directory.path / ("both_" + label)).string();
    const FixtureData<Scalar> data = fixtureBivariateBoth<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, bivariateBothConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, bivariateBothFile(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool testBivariateTrait1Only(const TempDirectory& directory,
                             const std::string& label) {
    const std::string prefix = (directory.path / ("trait1_" + label)).string();
    const FixtureData<Scalar> data = fixtureBivariateTrait1Only<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, bivariateTrait1Console(prefix),
                          label + " console");
    ok = expectEqual(run.file, bivariateTrait1File(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool testBivariateInactive(const TempDirectory& directory,
                           const std::string& label) {
    const std::string prefix = (directory.path / ("inactive_" + label)).string();
    const FixtureData<Scalar> data = fixtureBivariateInactive<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, bivariateInactiveConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, bivariateInactiveFile(), label + " file") && ok;
    return check(run.console.find("liability") == std::string::npos,
                 label + " printed a liability block for inactive traits") &&
           ok;
}

template <typename Scalar>
bool testFixedEffects(const TempDirectory& directory,
                      const std::string& label) {
    const std::string prefix = (directory.path / ("fixed_" + label)).string();
    const FixtureData<Scalar> data = fixtureFixedEffects<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, fixedEffectsConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, fixedEffectsFile(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool testUnivariateCaseControl(const TempDirectory& directory,
                               const std::string& label) {
    const std::string prefix = (directory.path / ("uni_cc_" + label)).string();
    const FixtureData<Scalar> data = fixtureUnivariateCaseControl<Scalar>();
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, univariateCaseControlConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, univariateCaseControlFile(), label + " file") &&
         ok;
    return check(run.file.find("Sum of V(G)") == std::string::npos,
                 label + " reported a variance sum for two components") &&
           ok;
}

template <typename Scalar>
bool testFixedCorrelation(const TempDirectory& directory,
                          const std::string& label) {
    const std::string prefix = (directory.path / ("rg_" + label)).string();
    FixtureData<Scalar> data = fixtureBivariateBoth<Scalar>();
    data.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    data.trait2 = REMLReport::CaseControl{false, 0.0, -1.0};
    data.logLikelihood = -4.5;
    data.likelihoodRatio = 1.0;
    data.fixedCorrelationModel =
        REMLReport::FixedCorrelationModel{-5.0, {0.5, 0.25}};
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, fixedCorrelationConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, fixedCorrelationFile(-4.5), label + " file") &&
         ok;
    return ok;
}

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create the temporary directory")) {
        return 1;
    }

    bool passed = true;
    if (!testMultiComponent<double>(directory, "double")) passed = false;
    if (!testMultiComponent<float>(directory, "float")) passed = false;
    if (!testBivariateBoth<double>(directory, "double")) passed = false;
    if (!testBivariateBoth<float>(directory, "float")) passed = false;
    if (!testBivariateTrait1Only<double>(directory, "double")) passed = false;
    if (!testBivariateTrait1Only<float>(directory, "float")) passed = false;
    if (!testBivariateInactive<double>(directory, "double")) passed = false;
    if (!testBivariateInactive<float>(directory, "float")) passed = false;
    if (!testFixedEffects<double>(directory, "double")) passed = false;
    if (!testFixedEffects<float>(directory, "float")) passed = false;
    if (!testUnivariateCaseControl<double>(directory, "double")) passed = false;
    if (!testUnivariateCaseControl<float>(directory, "float")) passed = false;
    if (!testFixedCorrelation<double>(directory, "double")) passed = false;
    if (!testFixedCorrelation<float>(directory, "float")) passed = false;
    return passed ? 0 : 1;
}
