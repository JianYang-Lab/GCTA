// Covers the SymmetricOperator base-class apply templates: dimension and
// context validation, and acceptance of an Eigen expression rather than a
// concrete matrix, for both the context-free and the context-aware overload.
#include "linalg/ExecutionContext.hpp"
#include "linalg/SymmetricOperator.hpp"
#include <Eigen/Dense>

#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

using Operator = gcta_linalg::SymmetricOperator<double>;
using gcta_linalg::ExecutionContext;
using Matrix = Eigen::MatrixXd;

class IdentityOperator final : public Operator {
  public:
    Eigen::Index size() const override {
        return 3;
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        return rhs;
    }
};

bool check(bool condition, const std::string& label) {
    if (!condition) std::cerr << label << std::endl;
    return condition;
}

bool throws_invalid_argument(const std::string& expected, const std::function<void()>& call) {
    try {
        call();
    } catch (const std::invalid_argument& error) {
        return error.what() == expected;
    }
    return false;
}

} // namespace

int main() {
    const IdentityOperator op;
    const Matrix rhs = Matrix::Ones(3, 2);
    const ExecutionContext one_thread{1};
    const ExecutionContext negative{-1};
    const ExecutionContext zero_threads{0};
    const std::string dimension_error = "SymmetricOperator: rhs rows do not match operator size";
    const std::string thread_error = "SymmetricOperator: context.num_threads must not be negative";

    bool ok = true;
    ok = check(op.apply(rhs) == rhs, "context-free apply returns the matrix") && ok;
    ok = check(op.apply(one_thread, rhs) == rhs, "context-aware apply returns the matrix") && ok;
    ok = check(op.apply(zero_threads, rhs) == rhs, "zero-thread context behaves like the default") && ok;

    // Eigen expressions must be evaluated through the non-Matrix branch of
    // both overloads, returning the same product as the matrix input.
    const Matrix doubled = 2.0 * rhs;
    ok = check(op.apply(2.0 * rhs) == doubled, "expression accepted by the context-free apply") && ok;
    ok = check(op.apply(one_thread, 2.0 * rhs) == doubled,
               "expression accepted by the context-aware apply") &&
         ok;

    const Matrix wrong_shape = Matrix::Ones(4, 1);
    ok = check(throws_invalid_argument(dimension_error, [&]() { op.apply(wrong_shape); }),
               "row mismatch rejected by the context-free apply") &&
         ok;
    ok = check(throws_invalid_argument(dimension_error, [&]() { op.apply(one_thread, wrong_shape); }),
               "row mismatch rejected by the context-aware apply") &&
         ok;
    ok = check(throws_invalid_argument(thread_error, [&]() { op.apply(negative, rhs); }),
               "negative thread count rejected before any backend work") &&
         ok;

    // The default context-aware hook of an operator that does not override it
    // must delegate to the context-free kernel, never to a null implementation.
    ok = check(op.apply(zero_threads, 2.0 * rhs) == doubled,
               "default context hook forwards an expression to the context-free kernel") &&
         ok;

    if (ok) std::cout << "symmetric_operator tests passed" << std::endl;
    return ok ? 0 : 1;
}
