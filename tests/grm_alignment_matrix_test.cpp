#include "analysis/grm/GRMAlignment.h"

#include <Eigen/Dense>

#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
grm_alignment::Matrix<Scalar> make_source() {
    grm_alignment::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
        5.0, 6.0, 7.0, 8.0,
        9.0, 10.0, 11.0, 12.0,
        13.0, 14.0, 15.0, 16.0;
    return source;
}

template <typename Scalar>
bool check_matrix(const grm_alignment::Matrix<Scalar>& actual,
                  const grm_alignment::Matrix<Scalar>& expected, const char* label) {
    if (!check(actual.rows() == expected.rows() && actual.cols() == expected.cols(),
               "aligned GRM dimensions differ")) return false;
    for (int i = 0; i < expected.rows(); i++) {
        for (int j = 0; j < expected.cols(); j++) {
            if (!check(actual(i, j) == expected(i, j), label)) {
                std::cerr << "entry (" << i << ", " << j << "): " << actual(i, j)
                          << " != " << expected(i, j) << std::endl;
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_copy_matrix() {
    const std::vector<int> kp{2, 0, 3};

    // The source is deliberately non-symmetric: every upper entry differs from
    // its lower counterpart, so a swapped read cannot go unnoticed.
    const grm_alignment::Matrix<Scalar> source = make_source<Scalar>();
    if (!check(source(0, 2) != source(2, 0), "test source is symmetric at (0, 2)")) return false;
    if (!check(source(2, 3) != source(3, 2), "test source is symmetric at (2, 3)")) return false;

    const grm_alignment::Matrix<Scalar> actual = grm_alignment::copy_matrix<Scalar>(source, kp);

    // copyMatrix reads source(kp[i], kp[j]) directly for every output (i, j):
    // (0,0)=source(2,2)=11, (0,1)/(1,0)=source(0,2)=3,
    // (1,1)=source(0,0)=1, (0,2)/(2,0)=source(3,2)=15 (not the upper decoy
    // source(2,3)=12), (1,2)/(2,1)=source(3,0)=13, (2,2)=source(3,3)=16.
    grm_alignment::Matrix<Scalar> expected(3, 3);
    expected << 11.0, 3.0, 15.0,
        3.0, 1.0, 13.0,
        15.0, 13.0, 16.0;
    return check_matrix(actual, expected, "copied GRM differs");
}

template <typename Scalar>
bool test_align_matrix() {
    const std::vector<int> kp{2, 0, 3};

    // Same non-symmetric source; alignMatrix compares kp[j] and kp[k] and reads
    // the lower-triangular entry accordingly.
    const grm_alignment::Matrix<Scalar> source = make_source<Scalar>();
    if (!check(source(0, 2) != source(2, 0), "test source is symmetric at (0, 2)")) return false;

    const grm_alignment::Matrix<Scalar> actual = grm_alignment::align_matrix<Scalar>(source, kp);

    // j=0: k=0 -> source(2,2)=11.
    // j=1: k=0 -> kp[1]=0 < kp[0]=2 -> source(2,0)=9 (copyMatrix gives 3 here);
    //      k=1 -> source(0,0)=1.
    // j=2: k=0 -> kp[2]=3 >= 2 -> source(3,2)=15 (not the upper decoy 12);
    //      k=1 -> kp[2]=3 >= 0 -> source(3,0)=13;
    //      k=2 -> source(3,3)=16.
    grm_alignment::Matrix<Scalar> expected(3, 3);
    expected << 11.0, 9.0, 15.0,
        9.0, 1.0, 13.0,
        15.0, 13.0, 16.0;
    return check_matrix(actual, expected, "aligned GRM differs");
}

} // namespace

int main() {
    bool passed = true;
    passed = test_copy_matrix<float>() && passed;
    passed = test_copy_matrix<double>() && passed;
    passed = test_align_matrix<float>() && passed;
    passed = test_align_matrix<double>() && passed;
    return passed ? 0 : 1;
}
