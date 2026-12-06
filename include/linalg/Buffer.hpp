#pragma once

// Owning host storage handed out to kernels as views.
#include "linalg/MatrixView.hpp"

#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace gcta_linalg {

/// Move-only owner of one dense column-major host buffer for float or double.
/// The buffer allocates its $rows\times cols$ elements once and never grows;
/// callers work on it through MatrixView. The Eigen dynamic matrix is an
/// implementation detail and stays private: only views are handed out. A view
/// borrows the buffer and never keeps it alive.
template <typename Scalar>
class Buffer {
    static_assert(std::is_same<Scalar, float>::value || std::is_same<Scalar, double>::value,
                  "Buffer requires float or double");

  public:
    /// Allocate an uninitialized $rows\times cols$ host buffer.
    Buffer(Eigen::Index rows, Eigen::Index cols) {
        validate(rows, cols);
        storage_.resize(rows, cols);
    }

    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    Buffer(Buffer&&) = default;
    Buffer& operator=(Buffer&&) = default;

    /// Row count.
    Eigen::Index rows() const {
        return storage_.rows();
    }

    /// Column count.
    Eigen::Index cols() const {
        return storage_.cols();
    }

    /// Mutable view of the owned storage; the buffer must outlive the view.
    MatrixView<Scalar> view() {
        return MatrixView<Scalar>(storage_.data(), storage_.rows(), storage_.cols(), storage_.outerStride());
    }

    /// Const view of the owned storage; the buffer must outlive the view.
    MatrixView<const Scalar> view() const {
        return MatrixView<const Scalar>(storage_.data(), storage_.rows(), storage_.cols(), storage_.outerStride());
    }

    /// Const view spelled out on a mutable buffer.
    MatrixView<const Scalar> const_view() const {
        return view();
    }

  private:
    /// Validate the shape and the 64-bit allocation size before any allocation
    /// happens: negative dimensions are shape errors, and an element or byte
    /// count beyond the 64-bit index range is an overflow, never a wraparound.
    static void validate(Eigen::Index rows, Eigen::Index cols) {
        constexpr Eigen::Index MAX_INDEX = std::numeric_limits<Eigen::Index>::max();
        if (rows < 0 || cols < 0) {
            throw std::invalid_argument("Buffer: rows and cols must be nonnegative");
        }
        if (rows != 0 && cols > MAX_INDEX / rows) {
            throw std::overflow_error("Buffer: element count overflows a 64-bit index");
        }
        const Eigen::Index elements = rows * cols;
        if (elements > MAX_INDEX / static_cast<Eigen::Index>(sizeof(Scalar))) {
            throw std::overflow_error("Buffer: byte count overflows a 64-bit index");
        }
    }

    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> storage_;
};

} // namespace gcta_linalg
