/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Eigendecomposition of a dense symmetric matrix.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include <Eigen/Dense>

namespace infra {

// The full eigendecomposition of a dense symmetric matrix: the eigenvalues in
// ascending order and the eigenvectors as a matrix whose column j belongs to
// eigenvalues_[j].
struct SymmetricEigen {
    Eigen::VectorXd eigenvalues_;
    Eigen::MatrixXd eigenvectors_;
};

struct SymmetricEigenFloat {
    Eigen::VectorXf eigenvalues_;
    Eigen::MatrixXf eigenvectors_;
};

// Only the lower triangle of matrix is read, as with
// Eigen::SelfAdjointEigenSolver's default option. The MKL pairs and the
// standalone Eigen fallback share src/infra/symmetric_eigen.cpp: Eigen's
// solver, which reaches MKL LAPACK under EIGEN_USE_MKL_ALL on the MKL pairs,
// whose numerics the pinned reference defines. Accelerate uses its own
// src/infra/backends/accelerate/symmetric_eigen.cpp with divide-and-conquer
// LAPACK routines (dsyevd/ssyevd and the 2-stage eigenvalues-only variants
// for large matrices).
SymmetricEigen symmetric_eigen(const Eigen::MatrixXd& matrix);
Eigen::VectorXd symmetric_eigen_values(const Eigen::MatrixXd& matrix);
SymmetricEigenFloat symmetric_eigen_float(const Eigen::MatrixXf& matrix);
Eigen::VectorXf symmetric_eigen_values_float(const Eigen::MatrixXf& matrix);

} // namespace infra
