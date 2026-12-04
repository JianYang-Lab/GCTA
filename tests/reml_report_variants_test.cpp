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
        path_ = std::filesystem::temp_directory_path() /
                ("gcta_reml_report_variants_" + std::to_string(stamp) + "_" +
                 std::to_string(process_id()));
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
Matrix<Scalar> make_matrix(
    std::initializer_list<std::initializer_list<double>> rows) {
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
        data.heritability_names_, data.trait1_, data.trait2_, data.print_information_,
        data.log_likelihood_, data.likelihood_ratio_, data.reduced_model_,
        data.fixed_correlation_model_, data.sample_count_, data.estimate_fixed_effects_,
        data.estimate_fixed_effect_variance_, prefix};
}

struct ReportRun {
    std::string console_;
    std::string file_;
};

template <typename Scalar>
bool run_fixture(const FixtureData<Scalar>& data, const std::string& prefix,
                 ReportRun& run, const std::string& label) {
    CoutCapture capture;
    reml_report::write(input_of(data, prefix));
    run.console_ = strip_ansi(capture.str());
    run.file_ = read_file(prefix + ".hsq");
    return check(std::filesystem::exists(prefix + ".hsq"),
                 label + " did not write its .hsq file");
}

// Three-component univariate case-control fixture with P = K = 0.5. The
// transformed values are the observed ones times 1.5707963299561007.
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

// One genetic pair with both traits case-control. The liability factors are
// C(0.5, 0.2) = 1.3064773620 and C(0.4, 0.1) = 1.0957922069.
template <typename Scalar>
FixtureData<Scalar> fixture_bivariate_both() {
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
    data.trait1_ = reml_report::CaseControl{true, 0.5, 0.2};
    data.trait2_ = reml_report::CaseControl{true, 0.4, 0.1};
    data.log_likelihood_ = -12.345;
    data.sample_count_ = 40;
    return data;
}

template <typename Scalar>
FixtureData<Scalar> fixture_bivariate_trait1_only() {
    FixtureData<Scalar> data = fixture_bivariate_both<Scalar>();
    data.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    return data;
}

template <typename Scalar>
FixtureData<Scalar> fixture_bivariate_inactive() {
    FixtureData<Scalar> data = fixture_bivariate_both<Scalar>();
    data.trait1_ = reml_report::CaseControl{true, 0.5, -1.0};
    data.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    data.log_likelihood_ = -2.5;
    return data;
}

// Two fixed effects exercise the plural labels and the X_2 row.
template <typename Scalar>
FixtureData<Scalar> fixture_fixed_effects() {
    FixtureData<Scalar> data;
    data.variance_components_ = make_vector<Scalar>({0.25, 0.75});
    data.information_ = make_matrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.variance_layout_.trait1_ = {0, 1};
    data.phenotypic_variance_.trait1_ = reml_summary::Estimate{1.0, 0.13};
    data.heritability_ = {reml_summary::Estimate{0.25, 0.028125}};
    data.variable_names_ = {"V(G)", "V(e)"};
    data.heritability_names_ = {"V(G)/Vp"};
    data.fixed_effects_ = make_vector<Scalar>({0.5, -0.25});
    data.fixed_effect_covariance_ = make_matrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.estimate_fixed_effects_ = true;
    data.estimate_fixed_effect_variance_ = true;
    data.log_likelihood_ = -8.5;
    data.sample_count_ = 10;
    return data;
}

// Two-component univariate case-control: no sum of V(G) is reported.
template <typename Scalar>
FixtureData<Scalar> fixture_univariate_case_control() {
    FixtureData<Scalar> data;
    data.variance_components_ = make_vector<Scalar>({0.25, 0.75});
    data.information_ = make_matrix<Scalar>({{0.04, 0.01}, {0.01, 0.09}});
    data.variance_layout_.trait1_ = {0, 1};
    data.phenotypic_variance_.trait1_ = reml_summary::Estimate{1.0, 0.13};
    data.heritability_ = {reml_summary::Estimate{0.25, 0.028125}};
    data.variable_names_ = {"V(G)", "V(e)"};
    data.heritability_names_ = {"V(G)/Vp"};
    data.trait1_ = reml_report::CaseControl{true, 0.5, 0.2};
    data.log_likelihood_ = -6.5;
    data.sample_count_ = 10;
    return data;
}

std::string saved(const std::string& prefix) {
    return "\nSummary result of REML analysis has been saved in the file [" +
           prefix + ".hsq].\n";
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

std::string bivariate_rows() {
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

std::string bivariate_both_console(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariate_rows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "Proportion of cases in the sample = 0.500000 for trait #1; User-specified disease prevalence = 0.200000 for trait #1\n"
           "Proportion of cases in the sample = 0.400000 for trait #2; User-specified disease prevalence = 0.100000 for trait #2\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\t0.219158\t0.284906\n"
           "rG\t0.204124\t0.264072\n" +
           saved(prefix);
}

std::string bivariate_both_file() {
    return bivariate_rows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000 for disease 1 and = 0.100000 for disease 2)\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\t0.219158\t0.284906\n"
           "rG\t0.204124\t0.264072\n"
           "logL\t-12.345\n"
           "n\t40\n";
}

std::string bivariate_trait1_console(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariate_rows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying liability scale:\n"
           "Proportion of cases in the sample = 0.500000 for trait #1; User-specified disease prevalence = 0.200000 for trait #1\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "rG\t0.204124\t0.264072\n" +
           saved(prefix);
}

std::string bivariate_trait1_file() {
    return bivariate_rows() +
           "The estimate of variance explained on the observed scale is transformed to that on the underlying scale:\n"
           "(Proportion of cases in the sample = 0.500000; User-specified disease prevalence = 0.200000 for disease 1 and = -1.000000 for disease 2)\n"
           "V(G)/Vp_tr1_L\t0.391943\t0.240903\n"
           "V(G)/Vp_tr2_L\tinf\tinf\n"
           "rG\t0.204124\t0.264072\n"
           "logL\t-12.345\n"
           "n\t40\n";
}

std::string bivariate_inactive_console(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariate_rows() +
           "rG\t0.204124\t0.264072\n" + saved(prefix);
}

std::string bivariate_inactive_file() {
    return bivariate_rows() +
           "rG\t0.204124\t0.264072\n"
           "logL\t-2.500\n"
           "n\t40\n";
}

std::string fixed_effects_console(const std::string& prefix) {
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

std::string fixed_effects_file() {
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

std::string univariate_case_control_console(const std::string& prefix) {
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

std::string univariate_case_control_file() {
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
std::string fixed_correlation_file(double log_l) {
    std::ostringstream stream;
    stream << bivariate_rows()
           << "rG\t0.204124\t0.264072\n"
           << "logL\t" << std::fixed << std::setprecision(3) << log_l << "\n"
           << "logL0\t-5.000 (when rG fixed at 0.500\t0.250)\n"
           << "LRT\t1.000\n"
           << "df\t2\n"
           << "Pval\t3.0327e-01 (one-tailed test)\n"
           << "n\t40\n";
    return stream.str();
}

std::string fixed_correlation_console(const std::string& prefix) {
    return "\nSummary result of REML analysis:\n" + bivariate_rows() +
           "rG\t0.204124\t0.264072\n" + saved(prefix);
}

template <typename Scalar>
bool test_multi_component(const TempDirectory& directory,
                          const std::string& label) {
    const std::string prefix = (directory.path_ / ("multi_" + label)).string();
    const FixtureData<Scalar> data = fixture_multi_component<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, multi_console(prefix), label + " console");
    ok = expect_equal(run.file_, multi_file(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool test_bivariate_both(const TempDirectory& directory,
                         const std::string& label) {
    const std::string prefix = (directory.path_ / ("both_" + label)).string();
    const FixtureData<Scalar> data = fixture_bivariate_both<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, bivariate_both_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, bivariate_both_file(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool test_bivariate_trait1_only(const TempDirectory& directory,
                                const std::string& label) {
    const std::string prefix = (directory.path_ / ("trait1_" + label)).string();
    const FixtureData<Scalar> data = fixture_bivariate_trait1_only<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, bivariate_trait1_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, bivariate_trait1_file(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool test_bivariate_inactive(const TempDirectory& directory,
                             const std::string& label) {
    const std::string prefix = (directory.path_ / ("inactive_" + label)).string();
    const FixtureData<Scalar> data = fixture_bivariate_inactive<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, bivariate_inactive_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, bivariate_inactive_file(), label + " file") && ok;
    return check(run.console_.find("liability") == std::string::npos,
                 label + " printed a liability block for inactive traits") &&
           ok;
}

template <typename Scalar>
bool test_fixed_effects(const TempDirectory& directory,
                        const std::string& label) {
    const std::string prefix = (directory.path_ / ("fixed_" + label)).string();
    const FixtureData<Scalar> data = fixture_fixed_effects<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, fixed_effects_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, fixed_effects_file(), label + " file") && ok;
    return ok;
}

template <typename Scalar>
bool test_univariate_case_control(const TempDirectory& directory,
                                  const std::string& label) {
    const std::string prefix = (directory.path_ / ("uni_cc_" + label)).string();
    const FixtureData<Scalar> data = fixture_univariate_case_control<Scalar>();
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, univariate_case_control_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, univariate_case_control_file(), label + " file") &&
         ok;
    return check(run.file_.find("Sum of V(G)") == std::string::npos,
                 label + " reported a variance sum for two components") &&
           ok;
}

template <typename Scalar>
bool test_fixed_correlation(const TempDirectory& directory,
                            const std::string& label) {
    const std::string prefix = (directory.path_ / ("rg_" + label)).string();
    FixtureData<Scalar> data = fixture_bivariate_both<Scalar>();
    data.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    data.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    data.log_likelihood_ = -4.5;
    data.likelihood_ratio_ = 1.0;
    data.fixed_correlation_model_ =
        reml_report::FixedCorrelationModel{-5.0, {0.5, 0.25}};
    ReportRun run;
    if (!run_fixture(data, prefix, run, label)) return false;
    bool ok = expect_equal(run.console_, fixed_correlation_console(prefix),
                           label + " console");
    ok = expect_equal(run.file_, fixed_correlation_file(-4.5), label + " file") &&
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
    if (!test_multi_component<double>(directory, "double")) passed = false;
    if (!test_multi_component<float>(directory, "float")) passed = false;
    if (!test_bivariate_both<double>(directory, "double")) passed = false;
    if (!test_bivariate_both<float>(directory, "float")) passed = false;
    if (!test_bivariate_trait1_only<double>(directory, "double")) passed = false;
    if (!test_bivariate_trait1_only<float>(directory, "float")) passed = false;
    if (!test_bivariate_inactive<double>(directory, "double")) passed = false;
    if (!test_bivariate_inactive<float>(directory, "float")) passed = false;
    if (!test_fixed_effects<double>(directory, "double")) passed = false;
    if (!test_fixed_effects<float>(directory, "float")) passed = false;
    if (!test_univariate_case_control<double>(directory, "double")) passed = false;
    if (!test_univariate_case_control<float>(directory, "float")) passed = false;
    if (!test_fixed_correlation<double>(directory, "double")) passed = false;
    if (!test_fixed_correlation<float>(directory, "float")) passed = false;
    return passed ? 0 : 1;
}
