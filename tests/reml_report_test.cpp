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
#include <sys/types.h>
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

// The logger writes through std::cout, so the stream is redirected in place.
// Each fixture starts from the default float formatting; the report itself must
// leave its final format on the stream, which the assertions below observe.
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
    std::ios::fmtflags floatfield() const {
        return std::cout.flags() & std::ios::floatfield;
    }
    std::streamsize precision() const {
        return std::cout.precision();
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
        path = std::filesystem::temp_directory_path() / ("gcta_reml_report_test_" + std::to_string(stamp) + "_" + std::to_string(processId()));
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

bool expectFloatField(std::ios::fmtflags actual, std::ios::fmtflags expected,
                      const std::string& label) {
    return check(actual == expected, label + " left the wrong float format");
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
Matrix<Scalar> makeMatrix(std::initializer_list<std::initializer_list<double>> rows) {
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
        data.heritabilityNames, data.trait1, data.trait2,
        data.printInformation, data.logLikelihood, data.likelihoodRatio,
        data.reducedModel, data.fixedCorrelationModel, data.sampleCount,
        data.estimateFixedEffects, data.estimateFixedEffectVariance, prefix};
}

struct ReportRun {
    std::string console;
    std::ios::fmtflags floatfield = std::ios::fmtflags(0);
    std::streamsize precision = 0;
    std::string file;
};

// Ordinary univariate fixture: observed-scale summary with a reduced model, a
// fixed effect and its covariance matrix. In double the supplied Hi gives
// SE(V(G))=sqrt(.04)=.2, SE(V(e))=.3, SE(Vp)=sqrt(.13),
// SE(h2)=sqrt(.028125) and p=0.5*chi1upper(4)=0.0227501319.
template <typename Scalar>
FixtureData<Scalar> fixtureOrdinary(double logLikelihood, double reducedLogL,
                                    double likelihoodRatio, bool fixedOutput,
                                    bool information) {
    FixtureData<Scalar> data;
    data.varianceComponents = makeVector<Scalar>({0.25, 0.75});
    data.information = makeMatrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.varianceLayout.trait1 = {0, 1};
    data.phenotypicVariance.trait1 = REMLSummary::Estimate{1.0, 0.13};
    data.heritability = {REMLSummary::Estimate{0.25, 0.028125}};
    data.variableNames = {"V(G)", "V(e)"};
    data.heritabilityNames = {"V(G)/Vp"};
    data.printInformation = information;
    data.logLikelihood = logLikelihood;
    data.likelihoodRatio = likelihoodRatio;
    data.reducedModel = REMLReport::ReducedModel{reducedLogL, 1};
    data.sampleCount = 10;
    if (fixedOutput) {
        data.fixedEffects = makeVector<Scalar>({0.5});
        data.fixedEffectCovariance = makeMatrix<Scalar>({{0.04}});
        data.estimateFixedEffects = true;
        data.estimateFixedEffectVariance = true;
    }
    return data;
}

// Three-component univariate fixture with a case-control trait. C is the
// liability-scale factor for P=K=0.5; every transformed value below is
// hsq*C or sqrt(samplingVariance)*C with C=1.5707963299561007.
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

// Bivariate fixture with one genetic component and no residual covariance.
// The information matrix is diagonal, so Var(Vp_tr1)=.04+.16=.20 and
// Var(Vp_tr2)=.09+.25=.34; the h2 sampling variances are .034 and .0676 and
// rG=0.05/sqrt(.3*.2) has variance .0697337962962963.
template <typename Scalar>
FixtureData<Scalar> fixtureBivariate() {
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
    data.trait1 = REMLReport::CaseControl{false, 0.0, -1.0};
    data.trait2 = REMLReport::CaseControl{true, 0.5, 0.1};
    data.logLikelihood = -12.345;
    data.sampleCount = 40;
    return data;
}

std::string saved(const std::string& prefix) {
    return "\nSummary result of REML analysis has been saved in the file [" + prefix + ".hsq].\n";
}

std::string ordinaryConsole(const std::string& prefix, bool fixedOutput,
                            bool information) {
    std::string text =
        "\n"
        "Summary result of REML analysis:\n"
        "Source\tVariance\tSE\n"
        "V(G)\t0.250000\t0.200000\n"
        "V(e)\t0.750000\t0.300000\n"
        "Vp\t1.000000\t0.360555\n"
        "V(G)/Vp\t0.250000\t0.167705\n";
    if (information) {
        text +=
            "\n"
            "Sampling variance/covariance of the estimates of variance components:\n"
            "4.000000e-02\t1.000000e-02\t\n"
            "1.000000e-02\t9.000000e-02\t\n";
    }
    if (fixedOutput) {
        text +=
            "\n"
            "Estimate of fixed effect:\n"
            "\n"
            "Source\tEstimate\tSE\n"
            "mean\t0.500000\t0.200000\n"
            "\n"
            "Variance-covariance matrix of the estimated fixed effect:\n"
            "0.040000\t\n";
    }
    return text + saved(prefix);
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

std::string bivariateConsole(const std::string& prefix) {
    std::string text =
        "\n"
        "Summary result of REML analysis:\n"
        "Source\tVariance\tSE\n"
        "V(G)_tr1\t0.300000\t0.200000\n"
        "V(G)_tr2\t0.200000\t0.300000\n"
        "C(G)_tr12\t0.050000\t0.050000\n"
        "V(e)_tr1\t0.700000\t0.400000\n"
        "V(e)_tr2\t0.800000\t0.500000\n"
        "Vp_tr1\t1.000000\t0.447214\n"
        "Vp_tr2\t1.000000\t0.583095\n"
        "V(G)/Vp_tr1\t0.300000\t0.184391\n"
        "V(G)/Vp_tr2\t0.200000\t0.260000\n"
        "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
        "Proportion of cases in the sample = 0.500000 for trait #2; User-specified disease prevalence = 0.100000 for trait #2\n"
        "V(G)/Vp_tr2_L\t0.210392\t0.273510\n"
        "rG\t0.204124\t0.264072\n";
    return text + saved(prefix);
}

std::string bivariateFile(double logL, bool fixedModel) {
    std::ostringstream stream;
    stream << "Source\tVariance\tSE\n"
           << "V(G)_tr1\t0.300000\t0.200000\n"
           << "V(G)_tr2\t0.200000\t0.300000\n"
           << "C(G)_tr12\t0.050000\t0.050000\n"
           << "V(e)_tr1\t0.700000\t0.400000\n"
           << "V(e)_tr2\t0.800000\t0.500000\n"
           << "Vp_tr1\t1.000000\t0.447214\n"
           << "Vp_tr2\t1.000000\t0.583095\n"
           << "V(G)/Vp_tr1\t0.300000\t0.184391\n"
           << "V(G)/Vp_tr2\t0.200000\t0.260000\n"
           << "rG\t0.204124\t0.264072\n"
           << "logL\t" << std::fixed << std::setprecision(3) << logL << "\n";
    if (fixedModel) {
        stream << "logL0\t-5.000 (when rG fixed at 0.500)\n"
               << "LRT\t1.000\n"
               << "df\t1\n"
               << "Pval\t1.5866e-01 (one-tailed test)\n";
    }
    stream << "n\t40\n";
    return stream.str();
}

template <typename Scalar>
bool runFixture(const FixtureData<Scalar>& data, const std::string& prefix,
                ReportRun& run, const std::string& label) {
    CoutCapture capture;
    REMLReport::write(inputOf(data, prefix));
    run.console = stripAnsi(capture.str());
    run.floatfield = capture.floatfield();
    run.precision = capture.precision();
    run.file = readFile(prefix + ".hsq");
    return check(std::filesystem::exists(prefix + ".hsq"),
                 label + " did not write its .hsq file");
}

template <typename Scalar>
bool testOrdinary(const TempDirectory& directory, bool fixedOutput, bool information,
                  double logL, double logL0, double likelihoodRatio,
                  std::ios::fmtflags finalFormat, const std::string& label) {
    const std::string prefix = (directory.path / "ordinary").string();
    const FixtureData<Scalar> data = fixtureOrdinary<Scalar>(
        logL, logL0, likelihoodRatio, fixedOutput, information);
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console,
                          ordinaryConsole(prefix, fixedOutput, information),
                          label + " console");
    ok = expectEqual(run.file,
                     fixedOutput
                         ? std::string("Source\tVariance\tSE\n"
                                       "V(G)\t0.250000\t0.200000\n"
                                       "V(e)\t0.750000\t0.300000\n"
                                       "Vp\t1.000000\t0.360555\n"
                                       "V(G)/Vp\t0.250000\t0.167705\n"
                                       "logL\t-8.500\n"
                                       "logL0\t-10.500\n"
                                       "LRT\t4.000\n"
                                       "df\t1\n"
                                       "Pval\t2.2750e-02\n"
                                       "n\t10\n"
                                       "\n"
                                       "Fix_eff\tSE\n"
                                       "0.500000\t0.200000\n")
                         : std::string("Source\tVariance\tSE\n"
                                       "V(G)\t0.250000\t0.200000\n"
                                       "V(e)\t0.750000\t0.300000\n"
                                       "Vp\t1.000000\t0.360555\n"
                                       "V(G)/Vp\t0.250000\t0.167705\n"
                                       "logL\t-10.500\n"
                                       "logL0\t-8.500\n"
                                       "LRT\t0.000\n"
                                       "df\t1\n"
                                       "Pval\t5.0000e-01\n"
                                       "n\t10\n"),
                     label + " file") &&
         ok;
    ok = expectFloatField(run.floatfield, finalFormat, label) && ok;
    ok = check(run.precision == 6, label + " left the wrong precision") && ok;
    return ok;
}

bool testMulti(const TempDirectory& directory) {
    const std::string prefix = (directory.path / "multi").string();
    const FixtureData<double> data = fixtureMultiComponent<double>();
    ReportRun run;
    if (!runFixture(data, prefix, run, "multi")) return false;
    bool ok = expectEqual(run.console, multiConsole(prefix), "multi console");
    ok = expectEqual(run.file, multiFile(), "multi file") && ok;
    ok = expectFloatField(run.floatfield, std::ios::fixed, "multi") && ok;
    return check(run.precision == 6, "multi left the wrong precision") && ok;
}

template <typename Scalar>
bool testBivariate(const TempDirectory& directory, bool fixedModel,
                   const std::string& label) {
    const std::string prefix = (directory.path / "bivariate").string();
    FixtureData<Scalar> data = fixtureBivariate<Scalar>();
    if (fixedModel) {
        data.logLikelihood = -4.5;
        data.likelihoodRatio = 1.0;
        data.fixedCorrelationModel =
            REMLReport::FixedCorrelationModel{-5.0, {0.5}};
    }
    ReportRun run;
    if (!runFixture(data, prefix, run, label)) return false;
    bool ok = expectEqual(run.console, bivariateConsole(prefix),
                          label + " console");
    ok = expectEqual(run.file, bivariateFile(data.logLikelihood, fixedModel),
                     label + " file") &&
         ok;
    ok = expectFloatField(run.floatfield, std::ios::fixed, label) && ok;
    return check(run.precision == 6, label + " left the wrong precision") && ok;
}

std::string fatalConsole(const std::string& prefix) {
    return "\n"
           "Summary result of REML analysis:\n"
           "Source\tVariance\tSE\n"
           "V(G)\t0.250000\t0.200000\n"
           "V(e)\t0.750000\t0.300000\n"
           "Vp\t1.000000\t0.360555\n"
           "V(G)/Vp\t0.250000\t0.167705\n"
           "Error: cannot open the file [" +
           prefix + ".hsq] to write.\n"
                    "An error occurs, please check the options or data\n";
}

#ifndef _WIN32
bool testFatalOpen(const TempDirectory& directory) {
    const std::filesystem::path missing = directory.path / "missing" / "report";
    const std::string prefix = missing.string();
    const auto outputPath = directory.path / ("fatal_" + std::to_string(processId()) + ".out");
    const FixtureData<double> data =
        fixtureOrdinary<double>(-8.5, -10.5, 4.0, false, false);

    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork fatal open test");
    if (child == 0) {
        if (!freopen(outputPath.c_str(), "w", stdout)) _exit(2);
        const REMLReport::Input<double> input = inputOf(data, prefix);
        REMLReport::write(input);
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for fatal open test");
    }
    const std::string contents = readFile(outputPath);
    std::filesystem::remove(outputPath);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               "fatal open test was accepted")) {
        return false;
    }
    return expectEqual(stripAnsi(contents), fatalConsole(prefix),
                       "fatal open console") &&
           check(contents.find("has been saved") == std::string::npos,
                 "fatal open test printed the saved message");
}
#endif

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create the temporary directory")) {
        return 1;
    }

    bool passed = true;
    // Double fixtures: ordinary fixed output, ordinary negative raw LRT,
    // three-component liability, bivariate quantitative/case-control and
    // bivariate fixed correlation.
    if (!testOrdinary<double>(directory, true, true, -8.5, -10.5, 4.0,
                              std::ios::fixed, "ordinary double")) {
        passed = false;
    }
    if (!testOrdinary<double>(directory, false, true, -10.5, -8.5, 0.0,
                              std::ios::scientific, "negative raw LRT double")) {
        passed = false;
    }
    if (!testMulti(directory)) passed = false;
    if (!testBivariate<double>(directory, false, "bivariate double")) passed = false;
    if (!testBivariate<double>(directory, true, "fixed rG double")) passed = false;

    // Float paths. The hand-written expectations were also evaluated with
    // native float arithmetic: sqrtf(0.04f)=0.1999999955, sqrtf(0.09f)=
    // 0.3000000119, and the bivariate float rG/variance round as float, all
    // still formatting to the same six decimals as the double fixtures.
    if (!testOrdinary<float>(directory, true, true, -8.5, -10.5, 4.0,
                             std::ios::fixed, "ordinary float")) {
        passed = false;
    }
    if (!testBivariate<float>(directory, false, "bivariate float")) passed = false;

#ifndef _WIN32
    if (!testFatalOpen(directory)) passed = false;
#endif
    return passed ? 0 : 1;
}
