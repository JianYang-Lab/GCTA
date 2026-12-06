// Check the MatrixView and Buffer contracts: raw padded strides, zero-copy
// Eigen wrapping (mutable, const and strided Map), the mutable-to-const
// conversion, the map() round-trip back to Eigen for contiguous, padded and
// const views, empty shapes, loud validation of negative dimensions, null
// pointers and short strides, deleted Eigen rvalue wrapping, move-only Buffer
// ownership, allocation overflow before any allocation, and value correctness
// in both precisions.
#include "linalg/Buffer.hpp"
#include "linalg/MatrixView.hpp"
#include <Eigen/Dense>

#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

// Views must never bind to an Eigen temporary: the deleted rvalue overloads
// turn a dangling view into a compile error, including const temporaries.
static_assert(!std::is_constructible<gcta_linalg::MatrixView<float>, Eigen::MatrixXf&&>::value,
              "MatrixView must not wrap Eigen rvalues");
static_assert(!std::is_constructible<gcta_linalg::MatrixView<float>, const Eigen::MatrixXf>::value,
              "MatrixView must not wrap const Eigen temporaries");
static_assert(!std::is_constructible<gcta_linalg::MatrixView<const float>, const Eigen::MatrixXf&&>::value,
              "ConstMatrixView must not wrap Eigen rvalues");
static_assert(!std::is_constructible<gcta_linalg::MatrixView<double>, Eigen::MatrixXd&&>::value,
              "MatrixView must not wrap Eigen rvalues");

// Buffer owns uniquely: copyable ownership would alias the view lifetimes.
static_assert(!std::is_copy_constructible<gcta_linalg::Buffer<float>>::value, "Buffer must not be copyable");
static_assert(!std::is_copy_assignable<gcta_linalg::Buffer<float>>::value, "Buffer must not be copyable");
static_assert(std::is_move_constructible<gcta_linalg::Buffer<float>>::value, "Buffer must be movable");
static_assert(std::is_move_assignable<gcta_linalg::Buffer<float>>::value, "Buffer must be movable");

/// True when the callable throws exactly the given exception type.
template <typename Exception, typename Callable>
bool throws(const Callable& callable) {
    try {
        callable();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

/// True when every invalid-shape construction throws std::invalid_argument.
/// Instantiated for all four view scalar cv-combinations so each
/// instantiation's validation is exercised: negative rows, columns and outer
/// stride, a null pointer with a nonzero extent, and an outer stride smaller
/// than the row count over a valid typed pointer.
template <typename Scalar>
bool rejects_invalid_shapes() {
    std::vector<std::remove_const_t<Scalar>> storage(9, Scalar(0));
    std::remove_const_t<Scalar>* valid_pointer = storage.data();
    bool rejected = true;
    rejected = rejected &&
               throws<std::invalid_argument>([valid_pointer] { (void)gcta_linalg::MatrixView<Scalar>(valid_pointer, -1, 2, 8); });
    rejected = rejected &&
               throws<std::invalid_argument>([valid_pointer] { (void)gcta_linalg::MatrixView<Scalar>(valid_pointer, 5, -2, 8); });
    rejected = rejected &&
               throws<std::invalid_argument>([valid_pointer] { (void)gcta_linalg::MatrixView<Scalar>(valid_pointer, 5, 2, -8); });
    rejected = rejected &&
               throws<std::invalid_argument>([] { (void)gcta_linalg::MatrixView<Scalar>(nullptr, 5, 2, 8); });
    rejected = rejected &&
               throws<std::invalid_argument>([valid_pointer] { (void)gcta_linalg::MatrixView<Scalar>(valid_pointer, 5, 2, 4); });
    return rejected;
}

/// Consume a view as read-only: the mutable-to-const conversion happens at the
/// call site without copying data.
template <typename Scalar>
double read_through_const_view(gcta_linalg::ConstMatrixView<Scalar> view) {
    double total = 0.0;
    for (Eigen::Index col = 0; col < view.cols(); ++col) {
        for (Eigen::Index row = 0; row < view.rows(); ++row) {
            total += static_cast<double>(view(row, col));
        }
    }
    return total;
}

/// Deterministic element pattern shared by the storage tests.
template <typename Scalar>
Scalar pattern_value(Eigen::Index row, Eigen::Index col) {
    return static_cast<Scalar>(static_cast<double>((row * 31 + col * 17) % 101) / 101.0 - 0.5);
}

// map() adapts a view back to Eigen with the pointer constness of the view:
// mutable views map to mutable strided Maps, const views to const Maps.
static_assert(
    std::is_same<std::decay_t<decltype(std::declval<const gcta_linalg::MatrixView<float>&>().map())>,
                 Eigen::Map<Eigen::MatrixXf, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>>>::value,
    "a mutable view must map to a mutable strided Map");
static_assert(
    std::is_same<std::decay_t<decltype(std::declval<const gcta_linalg::MatrixView<const float>&>().map())>,
                 Eigen::Map<const Eigen::MatrixXf, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>>>::value,
    "a const view must map to a const strided Map");
static_assert(
    std::is_assignable<decltype(std::declval<gcta_linalg::MatrixView<float>&>().map()(0, 0)), float>::value,
    "a mutable view's map must allow element writes");
static_assert(
    !std::is_assignable<decltype(std::declval<gcta_linalg::MatrixView<const float>&>().map()(0, 0)), float>::value,
    "a const view's map must reject element writes");

} // namespace

int main() {
    // Raw pointer with a padded outer stride: (row, col) lives at
    // col * outer_stride + row, and the padding elements stay untouched.
    const Eigen::Index PADDED_ROWS = 5;
    const Eigen::Index PADDED_COLS = 3;
    const Eigen::Index PADDED_STRIDE = 8;
    const Eigen::Index padded_extent = (PADDED_COLS - 1) * PADDED_STRIDE + PADDED_ROWS;
    std::vector<float> padded_storage(static_cast<std::size_t>(padded_extent), 0.0f);
    for (Eigen::Index col = 0; col < PADDED_COLS; ++col) {
        for (Eigen::Index row = 0; row < PADDED_ROWS; ++row) {
            padded_storage[static_cast<std::size_t>(col * PADDED_STRIDE + row)] = pattern_value<float>(row, col);
        }
    }
    const gcta_linalg::MatrixView<float> padded(padded_storage.data(), PADDED_ROWS, PADDED_COLS, PADDED_STRIDE);
    if (padded.rows() != PADDED_ROWS || padded.cols() != PADDED_COLS || padded.outer_stride() != PADDED_STRIDE ||
        padded.data() != padded_storage.data()) {
        std::cerr << "padded raw view has wrong shape\n";
        return 1;
    }
    for (Eigen::Index col = 0; col < PADDED_COLS; ++col) {
        for (Eigen::Index row = 0; row < PADDED_ROWS; ++row) {
            const float stored = padded_storage[static_cast<std::size_t>(col * PADDED_STRIDE + row)];
            if (padded(row, col) != stored) {
                std::cerr << "padded raw view addresses the wrong element\n";
                return 2;
            }
        }
    }

    // Zero-copy Eigen wrapping: same pointer, same shape, mutations visible.
    Eigen::MatrixXf matrix = Eigen::MatrixXf::Zero(6, 4);
    const gcta_linalg::MatrixView<float> wrapped(matrix);
    if (wrapped.data() != matrix.data() || wrapped.rows() != matrix.rows() || wrapped.cols() != matrix.cols() ||
        wrapped.outer_stride() != matrix.outerStride()) {
        std::cerr << "Eigen wrap is not zero-copy\n";
        return 3;
    }
    wrapped(2, 3) = 4.5f;
    if (matrix(2, 3) != 4.5f) {
        std::cerr << "mutation through the view missed the Eigen matrix\n";
        return 4;
    }

    // A const matrix wraps into a const view, and a mutable view converts to a
    // const view implicitly.
    const Eigen::MatrixXf& const_matrix = matrix;
    const gcta_linalg::MatrixView<const float> const_wrapped(const_matrix);
    if (const_wrapped.data() != const_matrix.data() || const_wrapped.rows() != 6 || const_wrapped.cols() != 4) {
        std::cerr << "const Eigen wrap has wrong shape\n";
        return 5;
    }
    if (read_through_const_view<float>(wrapped) != read_through_const_view<float>(const_wrapped)) {
        std::cerr << "mutable-to-const conversion changed the values\n";
        return 6;
    }

    // Strided Eigen::Map wrapping for both pointer constnesses.
    const Eigen::Index MAP_STRIDE = 8;
    std::vector<float> map_storage(static_cast<std::size_t>((2 - 1) * MAP_STRIDE + 6), 0.0f);
    for (Eigen::Index col = 0; col < 2; ++col) {
        for (Eigen::Index row = 0; row < 6; ++row) {
            map_storage[static_cast<std::size_t>(col * MAP_STRIDE + row)] = pattern_value<float>(row, col + 5);
        }
    }
    Eigen::Map<Eigen::MatrixXf, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>> strided_map(
        map_storage.data(), 6, 2, Eigen::OuterStride<Eigen::Dynamic>(MAP_STRIDE));
    const gcta_linalg::MatrixView<float> map_view(strided_map);
    if (map_view.rows() != 6 || map_view.cols() != 2 || map_view.outer_stride() != MAP_STRIDE ||
        map_view(1, 1) != map_storage[static_cast<std::size_t>(MAP_STRIDE + 1)]) {
        std::cerr << "strided Map wrap has wrong geometry\n";
        return 7;
    }
    const Eigen::Map<const Eigen::MatrixXf, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>> const_strided_map(
        map_storage.data(), 6, 2, Eigen::OuterStride<Eigen::Dynamic>(MAP_STRIDE));
    const gcta_linalg::MatrixView<const float> const_map_view(const_strided_map);
    if (const_map_view(0, 1) != const_strided_map(0, 1)) {
        std::cerr << "const strided Map wrap reads the wrong element\n";
        return 8;
    }

    // map() adapts views back to Eigen without copying: contiguous storage
    // keeps pointer, shape and values.
    std::vector<float> contiguous_storage(static_cast<std::size_t>(4 * 3), 0.0f);
    for (Eigen::Index col = 0; col < 3; ++col) {
        for (Eigen::Index row = 0; row < 4; ++row) {
            contiguous_storage[static_cast<std::size_t>(col * 4 + row)] = pattern_value<float>(row, col + 9);
        }
    }
    const gcta_linalg::MatrixView<float> contiguous(contiguous_storage.data(), 4, 3, 4);
    const auto contiguous_map = contiguous.map();
    if (contiguous_map.data() != contiguous_storage.data() || contiguous_map.rows() != 4 || contiguous_map.cols() != 3 ||
        contiguous_map.outerStride() != 4 || contiguous_map(2, 1) != contiguous(2, 1)) {
        std::cerr << "contiguous map has wrong geometry\n";
        return 18;
    }

    // A padded raw view maps with its outer stride, mutations through the map
    // land in the view's storage (the Map propagates its own constness, so it
    // must not be bound to a const name), and the GRM widening expression
    // view.map().cast<double>() reads exactly the stored values.
    auto padded_map = padded.map();
    if (padded_map.data() != padded_storage.data() || padded_map.rows() != PADDED_ROWS ||
        padded_map.cols() != PADDED_COLS || padded_map.outerStride() != PADDED_STRIDE ||
        padded_map(1, 2) != padded(1, 2)) {
        std::cerr << "padded map has wrong geometry\n";
        return 19;
    }
    padded_map(1, 2) = 7.25f;
    if (padded(1, 2) != 7.25f || padded_storage[static_cast<std::size_t>(2 * PADDED_STRIDE + 1)] != 7.25f) {
        std::cerr << "map mutation missed the view storage\n";
        return 19;
    }
    const double widened_sum = padded.map().cast<double>().sum();
    double reference_sum = 0.0;
    for (Eigen::Index col = 0; col < PADDED_COLS; ++col) {
        for (Eigen::Index row = 0; row < PADDED_ROWS; ++row) {
            reference_sum += padded(row, col);
        }
    }
    if (widened_sum != reference_sum) {
        std::cerr << "map().cast<double>() widened the wrong values\n";
        return 20;
    }

    // A const view maps to a const Map over the same storage.
    const auto const_back_map = const_wrapped.map();
    if (const_back_map.data() != const_matrix.data() || const_back_map.rows() != 6 || const_back_map.cols() != 4 ||
        const_back_map.outerStride() != const_wrapped.outer_stride() ||
        const_back_map(2, 3) != const_matrix(2, 3)) {
        std::cerr << "const view map has wrong geometry\n";
        return 21;
    }

    // Empty shapes accept a null pointer whenever the extent is zero.
    const gcta_linalg::MatrixView<float> empty_rows(nullptr, 0, 4, 0);
    const gcta_linalg::MatrixView<float> empty_cols(nullptr, 5, 0, 5);
    const gcta_linalg::MatrixView<float> empty_both(nullptr, 0, 0, 0);
    if (empty_rows.cols() != 4 || empty_cols.rows() != 5 || empty_both.rows() != 0 || empty_both.cols() != 0) {
        std::cerr << "empty views lost their shape\n";
        return 9;
    }

    // Invalid shapes throw std::invalid_argument in every view instantiation.
    if (!rejects_invalid_shapes<float>() || !rejects_invalid_shapes<double>() ||
        !rejects_invalid_shapes<const float>() || !rejects_invalid_shapes<const double>()) {
        std::cerr << "invalid view shapes were accepted\n";
        return 10;
    }

    // Buffer values round-trip through its views in both precisions.
    gcta_linalg::Buffer<float> float_buffer(9, 4);
    gcta_linalg::Buffer<double> double_buffer(8, 5);
    if (float_buffer.rows() != 9 || float_buffer.cols() != 4 || double_buffer.rows() != 8 || double_buffer.cols() != 5) {
        std::cerr << "Buffer lost its shape\n";
        return 11;
    }
    for (Eigen::Index col = 0; col < float_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < float_buffer.rows(); ++row) {
            float_buffer.view()(row, col) = pattern_value<float>(row, col);
        }
    }
    for (Eigen::Index col = 0; col < double_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < double_buffer.rows(); ++row) {
            double_buffer.view()(row, col) = pattern_value<double>(row, col);
        }
    }
    for (Eigen::Index col = 0; col < float_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < float_buffer.rows(); ++row) {
            if (float_buffer.const_view()(row, col) != pattern_value<float>(row, col)) {
                std::cerr << "float Buffer values do not round-trip\n";
                return 12;
            }
        }
    }
    for (Eigen::Index col = 0; col < double_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < double_buffer.rows(); ++row) {
            if (double_buffer.view()(row, col) != pattern_value<double>(row, col)) {
                std::cerr << "double Buffer values do not round-trip\n";
                return 12;
            }
        }
    }

    // An empty Buffer hands out views with a null, zero-extent shape.
    const gcta_linalg::Buffer<float> empty_buffer(0, 0);
    if (empty_buffer.view().data() != nullptr || empty_buffer.view().rows() != 0 || empty_buffer.view().cols() != 0) {
        std::cerr << "empty Buffer view is not empty\n";
        return 13;
    }

    // Move transfers the storage; the moved-from buffer is empty and the view
    // values survive the transfer.
    double moved_total = 0.0;
    for (Eigen::Index col = 0; col < double_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < double_buffer.rows(); ++row) {
            moved_total += double_buffer.view()(row, col);
        }
    }
    gcta_linalg::Buffer<double> moved_buffer(std::move(double_buffer));
    if (double_buffer.rows() != 0 || double_buffer.cols() != 0) {
        std::cerr << "moved-from Buffer kept its shape\n";
        return 14;
    }
    double reassigned_total = 0.0;
    for (Eigen::Index col = 0; col < moved_buffer.cols(); ++col) {
        for (Eigen::Index row = 0; row < moved_buffer.rows(); ++row) {
            reassigned_total += moved_buffer.view()(row, col);
        }
    }
    if (moved_total != reassigned_total) {
        std::cerr << "moved Buffer values changed\n";
        return 15;
    }
    gcta_linalg::Buffer<double> assigned_buffer(1, 1);
    assigned_buffer = std::move(moved_buffer);
    if (assigned_buffer.rows() != 8 || assigned_buffer.cols() != 5) {
        std::cerr << "move assignment lost the storage\n";
        return 16;
    }

    // Overflow fails before any allocation attempt.
    const Eigen::Index MAX_INDEX = std::numeric_limits<Eigen::Index>::max();
    bool overflow_ok = true;
    overflow_ok = overflow_ok && throws<std::invalid_argument>([] { gcta_linalg::Buffer<float>(-1, 3); });
    overflow_ok = overflow_ok && throws<std::invalid_argument>([] { gcta_linalg::Buffer<float>(3, -1); });
    overflow_ok = overflow_ok && throws<std::overflow_error>([] { gcta_linalg::Buffer<float>(MAX_INDEX, 2); });
    overflow_ok = overflow_ok && throws<std::overflow_error>([] { gcta_linalg::Buffer<float>(Eigen::Index(1) << 61, 4); });
    overflow_ok = overflow_ok && throws<std::overflow_error>([] { gcta_linalg::Buffer<float>(Eigen::Index(1) << 60, 4); });
    overflow_ok = overflow_ok && throws<std::overflow_error>([] { gcta_linalg::Buffer<double>(Eigen::Index(1) << 61, 4); });
    if (!overflow_ok) {
        std::cerr << "Buffer allocation overflow was not rejected\n";
        return 17;
    }

    std::cout << "buffer_view_test: all checks passed\n";
    return 0;
}
