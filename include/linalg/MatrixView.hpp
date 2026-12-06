#pragma once

// Non-owning column-major dense host views for backend-neutral kernels.
#include <Eigen/Core>

#include <stdexcept>
#include <type_traits>

namespace gcta_linalg {

/// Non-owning view of a dense host matrix in column-major layout with a padded
/// outer stride, for float or double. The view borrows the storage: it never
/// owns memory, never extends the producer's lifetime, and becomes dangling
/// when the backing buffer dies or moves. Rows, columns and the outer stride
/// use the 64-bit Eigen::Index. A mutable view is constructed from mutable
/// storage only; a const view wraps const storage, and a mutable view
/// converts to a const one.
template <typename Scalar>
class MatrixView {
    static_assert(std::is_same<std::remove_const_t<Scalar>, float>::value ||
                      std::is_same<std::remove_const_t<Scalar>, double>::value,
                  "MatrixView requires float or double");

  private:
    using EigenMatrix = Eigen::Matrix<std::remove_const_t<Scalar>, Eigen::Dynamic, Eigen::Dynamic>;
    using EigenMap = Eigen::Map<EigenMatrix, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>>;
    using ConstEigenMap = Eigen::Map<const EigenMatrix, Eigen::Unaligned, Eigen::OuterStride<Eigen::Dynamic>>;

  public:
    /// Wrap raw column-major storage; the element at $(i,j)$ lives at
    /// data $[j\cdot\mathrm{outer\_stride}+i]$.
    /// @param[in] data First stored element; must stay valid while the view lives.
    /// @param[in] rows Row count. @param[in] cols Column count.
    /// @param[in] outer_stride Distance between consecutive columns; must not be
    ///            smaller than rows.
    MatrixView(Scalar* data, Eigen::Index rows, Eigen::Index cols, Eigen::Index outer_stride)
        : data_(data), rows_(rows), cols_(cols), outer_stride_(outer_stride) {
        validate(data_, rows_, cols_, outer_stride_);
    }

    /// Wrap an Eigen matrix lvalue without copying. The matrix must outlive
    /// the view and keep its shape. A const matrix cannot back a mutable view:
    /// data() then hands out a const pointer that the ctor refuses.
    MatrixView(EigenMatrix& matrix)
        : MatrixView(matrix.data(), matrix.rows(), matrix.cols(), matrix.outerStride()) {
    }

    /// Wrap a const Eigen matrix lvalue; offered for const views only, so a
    /// const matrix can never back a mutable view.
    template <bool IsConstView = std::is_const<Scalar>::value, std::enable_if_t<IsConstView, bool> = true>
    MatrixView(const EigenMatrix& matrix)
        : MatrixView(matrix.data(), matrix.rows(), matrix.cols(), matrix.outerStride()) {
    }

    /// Wrap a strided Eigen::Map of mutable storage; a const view also wraps
    /// a mutable map through the same pointer constness rules.
    MatrixView(EigenMap& map)
        : MatrixView(map.data(), map.rows(), map.cols(), map.outerStride()) {
    }

    /// Wrap a strided Eigen::Map of const storage; offered for const views only.
    template <bool IsConstView = std::is_const<Scalar>::value, std::enable_if_t<IsConstView, bool> = true>
    MatrixView(const ConstEigenMap& map)
        : MatrixView(map.data(), map.rows(), map.cols(), map.outerStride()) {
    }

    /// A mutable view converts to a const view of the same storage.
    template <typename OtherScalar,
              std::enable_if_t<std::is_const<Scalar>::value &&
                                   std::is_same<std::remove_const_t<OtherScalar>, std::remove_const_t<Scalar>>::value,
                               bool> = true>
    MatrixView(const MatrixView<OtherScalar>& other)
        : data_(other.data()), rows_(other.rows()), cols_(other.cols()), outer_stride_(other.outer_stride()) {
    }

    /// Binding a view to an Eigen temporary would dangle once the expression
    /// ends, so rvalue wrapping is deleted, including const temporaries.
    MatrixView(EigenMatrix&&) = delete;
    MatrixView(const EigenMatrix&&) = delete;

    /// First stored element; never null for a nonzero extent.
    Scalar* data() const {
        return data_;
    }

    /// Row count.
    Eigen::Index rows() const {
        return rows_;
    }

    /// Column count.
    Eigen::Index cols() const {
        return cols_;
    }

    /// Distance in elements between consecutive columns.
    Eigen::Index outer_stride() const {
        return outer_stride_;
    }

    /// Stored element at (row, col); no bounds checking.
    Scalar& operator()(Eigen::Index row, Eigen::Index col) const {
        return data_[col * outer_stride_ + row];
    }

    /// Adapt the view back to Eigen without copying: a mutable view becomes a
    /// mutable strided Map, a const view a const one. The map borrows the same
    /// storage as the view and extends no lifetime, so it suits expression
    /// chains such as product.view().map().cast<double>().
    auto map() const {
        if constexpr (std::is_const<Scalar>::value) {
            return ConstEigenMap(data_, rows_, cols_, Eigen::OuterStride<Eigen::Dynamic>(outer_stride_));
        } else {
            return EigenMap(data_, rows_, cols_, Eigen::OuterStride<Eigen::Dynamic>(outer_stride_));
        }
    }

  private:
    /// Reject shapes that would silently address out of bounds: negative
    /// extents, a null pointer with a nonzero extent, and an outer stride
    /// smaller than the row count.
    static void validate(const Scalar* data, Eigen::Index rows, Eigen::Index cols, Eigen::Index outer_stride) {
        if (rows < 0 || cols < 0 || outer_stride < 0) {
            throw std::invalid_argument("MatrixView: rows, cols and outer_stride must be nonnegative");
        }
        if (outer_stride < rows) {
            throw std::invalid_argument("MatrixView: outer_stride must not be smaller than rows");
        }
        if (data == nullptr && rows != 0 && cols != 0) {
            throw std::invalid_argument("MatrixView: null data requires an empty extent");
        }
    }

    Scalar* data_;
    Eigen::Index rows_;
    Eigen::Index cols_;
    Eigen::Index outer_stride_;
};

/// Alias for a view of const scalars, the read-only operand type of kernels.
template <typename Scalar>
using ConstMatrixView = MatrixView<const Scalar>;

} // namespace gcta_linalg
