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
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_report_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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

std::string read_file(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

bool expect_float_field(std::ios::fmtflags actual, std::ios::fmtflags expected,
                        const std::string& label) {
    return check(actual == expected, label + " left the wrong float format");
}

template <typename Scalar>
using Matrix = reml_report::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_report::Vector<Scalar>;

template <typename Scalar>
Vector<Scalar> make_vector(std::initializer_list<double> values) {
    Vector<Scalar> result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) result[index++] = static_cast<Scalar>(value);
    return result;
}

template <typename Scalar>
Matrix<Scalar> make_matrix(std::initializer_list<std::initializer_list<double>> rows) {
    const auto row_count = static_cast<int>(rows.size());
    const int column_count =
        row_count == 0 ? 0 : static_cast<int>(rows.begin()->size());
    Matrix<Scalar> result(row_count, column_count);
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
    Vector<Scalar> variance_components_;
    Matrix<Scalar> information_;
    Vector<Scalar> fixed_effects_;
    Matrix<Scalar> fixed_effect_covariance_;
    reml_summary::VarianceLayout variance_layout_;
    reml_summary::VpEstimates phenotypic_variance_;
    std::vector<reml_summary::Estimate> heritability_;
    std::optional<bivariate_reml::CorrelationLayout> bivariate_;
    std::vector<std::string> variable_names_;
    std::vector<std::string> heritability_names_;
    reml_report::CaseControl trait1_;
    reml_report::CaseControl trait2_;
    bool print_information_ = false;
    double log_likelihood_ = 0.0;
    double likelihood_ratio_ = 0.0;
    std::optional<reml_report::ReducedModel> reduced_model_;
    std::optional<reml_report::FixedCorrelationModel> fixed_correlation_model_;
    int sample_count_ = 0;
    bool estimate_fixed_effects_ = false;
    bool estimate_fixed_effect_variance_ = false;
};

template <typename Scalar>
reml_report::Input<Scalar> input_of(const FixtureData<Scalar>& data,
                                    const std::string& prefix) {
    return reml_report::Input<Scalar>{
        data.variance_components_, data.information_, data.fixed_effects_,
        data.fixed_effect_covariance_, data.variance_layout_, data.phenotypic_variance_,
        data.heritability_, data.bivariate_, data.variable_names_,
        data.heritability_names_, data.trait1_, data.trait2_,
        data.print_information_, data.log_likelihood_, data.likelihood_ratio_,
        data.reduced_model_, data.fixed_correlation_model_, data.sample_count_,
        data.estimate_fixed_effects_, data.estimate_fixed_effect_variance_, prefix};
}

struct ReportRun {
    std::string console_;
    std::ios::fmtflags floatfield_ = std::ios::fmtflags(0);
    std::streamsize precision_ = 0;
    std::string file_;
};

// Ordinary univariate fixture: observed-scale summary with a reduced model, a
// fixed effect and its covariance matrix. In double the supplied Hi gives
// SE(V(G))=sqrt(.04)=.2, SE(V(e))=.3, SE(Vp)=sqrt(.13),
// SE(h2)=sqrt(.028125) and p=0.5*chi1upper(4)=0.0227501319.
template <typename Scalar>
FixtureData<Scalar> fixture_ordinary(double log_likelihood, double reduced_log_l,
                                     double likelihood_ratio, bool fixed_output,
                                     bool information) {
    FixtureData<Scalar> data;
    data.variance_components_ = make_vector<Scalar>({0.25, 0.75});
    data.information_ = make_matrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.variance_layout_.trait1_ = {0, 1};
    data.phenotypic_variance_.trait1_ = reml_summary::Estimate{1.0, 0.13};
    data.heritability_ = {reml_summary::Estimate{0.25, 0.028125}};
    data.variable_names_ = {"V(G)", "V(e)"};
    data.heritability_names_ = {"V(G)/Vp"};
    data.print_information_ = information;
    data.log_likelihood_ = log_likelihood;
    data.likelihood_ratio_ = likelihood_ratio;
    data.reduced_model_ = reml_report::ReducedModel{reduced_log_l, 1};
    data.sample_count_ = 10;
    if (fixed_output) {
        data.fixed_effects_ = make_vector<Scalar>({0.5});
        data.fixed_effect_covariance_ = make_matrix<Scalar>({{0.04}});
        data.estimate_fixed_effects_ = true;
        data.estimate_fixed_effect_variance_ = true;
    }
    return data;
}

// Three-component univariate fixture with a case-control trait. C is the
// liability-scale factor for P=K=0.5; every transformed value below is
// hsq*C or sqrt(samplingVariance)*C with C=1.5707963299561007.
template <typename Scalar>
FixtureData<Scalar> fixture_multi_component() {
    FixtureData<Scalar> data;
    data.variance_components_ = make_vector<Scalar>({0.4, 0.1, 0.5});
    data.information_ = make_matrix<Scalar>(
        {{0.014, 0.002, 0.0}, {0.002, 0.00375, 0.0}, {0.0, 0.0, 0.01625}});
    data.variance_layout_.trait1_ = {0, 1, 2};
    data.phenotypic_variance_.trait1_ = reml_summary::Estimate{1.0, 0.038};
    data.heritability_ = {reml_summary::Estimate{0.4, 0.00728},
                          reml_summary::Estimate{0.1, 0.00298}};
    data.variable_names_ = {"V(G1)", "V(G2)", "V(e)"};
    data.heritability_names_ = {"V(G1)/Vp", "V(G2)/Vp"};
    data.trait1_ = reml_report::CaseControl{true, 0.5, 0.5};
    data.log_likelihood_ = -3.25;
    data.sample_count_ = 30;
    return data;
}

// Bivariate fixture with one genetic component and no residual covariance.
// The information matrix is diagonal, so Var(Vp_tr1)=.04+.16=.20 and
// Var(Vp_tr2)=.09+.25=.34; the h2 sampling variances are .034 and .0676 and
// rG=0.05/sqrt(.3*.2) has variance .0697337962962963.
template <typename Scalar>
FixtureData<Scalar> fixture_bivariate() {
    FixtureData<Scalar> data;
    data.variance_components_ = make_vector<Scalar>({0.3, 0.2, 0.05, 0.7, 0.8});
    data.information_ = make_matrix<Scalar>({{0.04, 0.0, 0.0, 0.0, 0.0},
                                             {0.0, 0.09, 0.0, 0.0, 0.0},
                                             {0.0, 0.0, 0.0025, 0.0, 0.0},
                                             {0.0, 0.0, 0.0, 0.16, 0.0},
                                             {0.0, 0.0, 0.0, 0.0, 0.25}});
    data.variance_layout_.trait1_ = {0, 3};
    data.variance_layout_.trait2_ = {1, 4};
    data.phenotypic_variance_.trait1_ = reml_summary::Estimate{1.0, 0.20};
    data.phenotypic_variance_.trait2_ = reml_summary::Estimate{1.0, 0.34};
    data.heritability_ = {reml_summary::Estimate{0.3, 0.034},
                          reml_summary::Estimate{0.2, 0.0676},
                          reml_summary::Estimate{-2.0, -2.0},
                          reml_summary::Estimate{-2.0, -2.0}};
    data.bivariate_ = bivariate_reml::CorrelationLayout{{0, 3}, {1, 4}, {2}};
    data.variable_names_ = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1",
                            "V(e)_tr2"};
    data.heritability_names_ = {"V(G)/Vp_tr1", "V(G)/Vp_tr2"};
    data.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    data.trait2_ = reml_report::CaseControl{true, 0.5, 0.1};
    data.log_likelihood_ = -12.345;
    data.sample_count_ = 40;
    return data;
}

std::string saved(const std::string& prefix) {
    return "\nSummary result of REML analysis has been saved in the file [" + prefix + ".hsq].\n";
}

std::string ordinary_console(const std::string& prefix, bool fixed_output,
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
    if (fixed_output) {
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

std::string multi_console(const std::string& prefix) {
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

std::string multi_file() {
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

std::string bivariate_console(const std::string& prefix) {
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

std::string bivariate_file(double log_l, bool fixed_model) {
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
           << "logL\t" << std::fixed << std::setprecision(3) << log_l << "\n";
    if (fixed_model) {
        stream << "logL0\t-5.000 (when rG fixed at 0.500)\n"
               << "LRT\t1.000\n"
               << "df\t1\n"
               << "Pval\t1.5866e-01 (one-tailed test)\n";
    }
    stream << "n\t40\n";
    return stream.str();
}

template <typename Scalar>
bool run_fixture(const FixtureData<Scalar>& data, const std::string& prefix,
                 ReportRun& run, const std::string& label) {
    CoutCapture capture;
    reml_report::write(input_of(data, prefix));
    run.console_ = strip_ansi(capture.str());
    run.floatfield_ = capture.floatfield();
    run.precision_ = capture.precision();
    run.file_ = read_file(prefix + ".hsq");
    return check(std::filesystem::exists(prefix + ".hsq"),
                 label + " did not write its .hsq file");
}

template <typename Scalar>
bool test_ordinary(const TempDirectory& directory, bool fixed_output, bool information,
                   double log_l, double log_l0, double likelihood_ratio,
                   std::ios::fmtflags final_format, const std::string& label) {
    const std::string prefix = (directory.path_ / "ordinary").string();
    const FixtureData<Scalar> data = fixture_ordinary<Scalar>(
        log_l, log_l0, likelihood_ratio, fixed_output, information);
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_,
                           ordinary_console(prefix, fixed_output, information),
                           label + " console");
    ok = expect_equal(run.file_,
                      fixed_output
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
    ok = expect_float_field(run.floatfield_, final_format, label) && ok;
    ok = check(run.precision_ == 6, label + " left the wrong precision") && ok;
    return ok;
}

bool test_multi(const TempDirectory& directory) {
    const std::string prefix = (directory.path_ / "multi").string();
    const FixtureData<double> data = fixture_multi_component<double>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, "multi")) return false;
    bool ok = expect_equal(run.console_, multi_console(prefix), "multi console");
    ok = expect_equal(run.file_, multi_file(), "multi file") && ok;
    ok = expect_float_field(run.floatfield_, std::ios::fixed, "multi") && ok;
    return check(run.precision_ == 6, "multi left the wrong precision") && ok;
}

template <typename Scalar>
bool test_bivariate(const TempDirectory& directory, bool fixed_model,
                    const std::string& label) {
    const std::string prefix = (directory.path_ / "bivariate").string();
    FixtureData<Scalar> data = fixture_bivariate<Scalar>();
    if (fixed_model) {
        data.log_likelihood_ = -4.5;
        data.likelihood_ratio_ = 1.0;
        data.fixed_correlation_model_ =
            reml_report::FixedCorrelationModel{-5.0, {0.5}};
    }
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, bivariate_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, bivariate_file(data.log_likelihood_, fixed_model),
                      label + " file") &&
         ok;
    ok = expect_float_field(run.floatfield_, std::ios::fixed, label) && ok;
    return check(run.precision_ == 6, label + " left the wrong precision") && ok;
}

std::string fatal_console(const std::string& prefix) {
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
bool test_fatal_open(const TempDirectory& directory) {
    const std::filesystem::path missing = directory.path_ / "missing" / "report";
    const std::string prefix = missing.string();
    const auto output_path = directory.path_ / ("fatal_" + std::to_string(process_id()) + ".out");
    const FixtureData<double> data =
        fixture_ordinary<double>(-8.5, -10.5, 4.0, false, false);

    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork fatal open test");
    if (child == 0) {
        if (!freopen(output_path.c_str(), "w", stdout)) _exit(2);
        const reml_report::Input<double> input = input_of(data, prefix);
        reml_report::write(input);
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for fatal open test");
    }
    const std::string contents = read_file(output_path);
    std::filesystem::remove(output_path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               "fatal open test was accepted")) {
        return false;
    }
    return expect_equal(strip_ansi(contents), fatal_console(prefix),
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
    if (!test_ordinary<double>(directory, true, true, -8.5, -10.5, 4.0,
                               std::ios::fixed, "ordinary double")) {
        passed = false;
    }
    if (!test_ordinary<double>(directory, false, true, -10.5, -8.5, 0.0,
                               std::ios::scientific, "negative raw LRT double")) {
        passed = false;
    }
    if (!test_multi(directory)) passed = false;
    if (!test_bivariate<double>(directory, false, "bivariate double")) passed = false;
    if (!test_bivariate<double>(directory, true, "fixed rG double")) passed = false;

    // Float paths. The hand-written expectations were also evaluated with
    // native float arithmetic: sqrtf(0.04f)=0.1999999955, sqrtf(0.09f)=
    // 0.3000000119, and the bivariate float rG/variance round as float, all
    // still formatting to the same six decimals as the double fixtures.
    if (!test_ordinary<float>(directory, true, true, -8.5, -10.5, 4.0,
                              std::ios::fixed, "ordinary float")) {
        passed = false;
    }
    if (!test_bivariate<float>(directory, false, "bivariate float")) passed = false;

#ifndef _WIN32
    if (!test_fatal_open(directory)) passed = false;
#endif
    return passed ? 0 : 1;
}
