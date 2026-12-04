#include "analysis/reml/REMLPrediction.h"

#include <Eigen/Dense>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <iterator>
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

bool expect_equal(const std::string& actual, const std::string& expected,
                  const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

// The logger writes through std::cout, so the stream is redirected in place.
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
        path_ = std::filesystem::temp_directory_path() / ("gcta_reml_prediction_io_test_" + std::to_string(stamp) + "_" + std::to_string(process_id()));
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

template <typename Scalar>
using Matrix = reml_prediction::Matrix<Scalar>;

template <typename Scalar>
using Vector = reml_prediction::Vector<Scalar>;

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
bool test_individual(const TempDirectory& directory, const std::string& name,
                     const std::vector<std::string>& fid,
                     const std::vector<std::string>& pid,
                     const std::vector<int>& keep, const Vector<Scalar>& py,
                     const Vector<Scalar>& variance, const Matrix<Scalar>& blup_values,
                     const std::string& expected_file, const std::string& label) {
    const std::filesystem::path file = directory.path_ / (name + ".indi.blp");
    CoutCapture capture;
    reml_prediction::write_individual_effects<Scalar>(
        file.string(), fid, pid, keep, py, variance, blup_values);
    const std::string expected_console =
        "\nBLUP solutions of the genetic effects for 2 individuals have been "
        "saved in the file [" +
        file.string() + "].\n";
    bool ok = expect_equal(capture.str(), expected_console, label + " console");
    return expect_equal(read_file(file), expected_file, label + " file") && ok;
}

template <typename Scalar>
bool test_cross_validated(const TempDirectory& directory,
                          const std::string& name,
                          const std::vector<std::string>& fid,
                          const std::vector<std::string>& pid,
                          const std::vector<int>& keep,
                          const Matrix<Scalar>& b_blups,
                          const Matrix<Scalar>& cv_blups,
                          const std::string& expected_file,
                          const std::string& label) {
    const std::filesystem::path file = directory.path_ / (name + ".indi.cvblp");
    std::ofstream output(file.string());
    CoutCapture capture;
    reml_prediction::write_cross_validated_effects<Scalar>(
        output, file.string(), fid, pid, keep, b_blups, cv_blups);
    output.close();
    const std::string expected_console =
        "\ncvBLUP solutions of the genetic effects for 2 individuals have been "
        "saved in the file [" +
        file.string() + "].\n";
    bool ok = expect_equal(capture.str(), expected_console, label + " console");
    return expect_equal(read_file(file), expected_file, label + " file") && ok;
}

} // namespace

int main() {
    TempDirectory directory;
    if (!check(directory.valid(), "could not create the temporary directory")) {
        return 1;
    }

    // The kept IDs are 2 then 0 while the values come from rows 0 then 1 of
    // py, blupValues and the blup matrices, so an ID/value index mix-up changes the
    // file. Three components include the residual variance.
    const std::vector<std::string> fid = {"F0", "F1", "F2", "F3"};
    const std::vector<std::string> pid = {"I0", "I1", "I2", "I3"};
    const std::vector<int> keep = {2, 0};

    bool passed = true;
    if (!test_individual<double>(
            directory, "double",
            fid, pid, keep,
            make_vector<double>({1.2345678, -0.000123456789}),
            make_vector<double>({2.0, 0.5, 10.0}),
            make_matrix<double>({{10.0, 20.0, 30.0}, {-40.0, -50.0, -60.0}}),
            "F2\tI2\t2.46914\t10\t0.617284\t20\t12.3457\t30\t\n"
            "F0\tI0\t-0.000246914\t-40\t-6.17284e-05\t-50\t-0.00123457\t-60\t\n",
            "individual double")) {
        passed = false;
    }
    if (!test_individual<float>(
            directory, "float",
            fid, pid, keep,
            make_vector<float>({0.25, -3.5}),
            make_vector<float>({4.0, 0.5}),
            make_matrix<float>({{1.5, -2.25}, {8.0, 0.125}}),
            "F2\tI2\t1\t1.5\t0.125\t-2.25\t\n"
            "F0\tI0\t-14\t8\t-1.75\t0.125\t\n",
            "individual float")) {
        passed = false;
    }
    if (!test_cross_validated<double>(
            directory, "double",
            fid, pid, keep,
            make_matrix<double>({{0.1, 2.0}, {3.14159265, -7.5}}),
            make_matrix<double>({{-0.3333333333, 1000000.5},
                                 {0.00000123456789, -0.0000001}}),
            "F2\tI2\t0.1\t-0.333333\t2\t1e+06\t\n"
            "F0\tI0\t3.14159\t1.23457e-06\t-7.5\t-1e-07\t\n",
            "cross-validated double")) {
        passed = false;
    }
    if (!test_cross_validated<float>(
            directory, "float",
            fid, pid, keep,
            make_matrix<float>({{0.5, -1.25}, {2.0, 0.0625}}),
            make_matrix<float>({{-0.75, 3.5}, {0.375, -6.0}}),
            "F2\tI2\t0.5\t-0.75\t-1.25\t3.5\t\n"
            "F0\tI0\t2\t0.375\t0.0625\t-6\t\n",
            "cross-validated float")) {
        passed = false;
    }
    return passed ? 0 : 1;
}
