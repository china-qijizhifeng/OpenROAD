// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "omp.h"

namespace gpl {

namespace {

float fallbackBicgstab(const SMatrix& matrix,
                       const Eigen::VectorXf& rhs,
                       Eigen::VectorXf& solution,
                       const int max_solver_iter)
{
  BiCGSTAB<SMatrix, IdentityPreconditioner> bicg_solver;
  bicg_solver.setMaxIterations(max_solver_iter);
  bicg_solver.compute(matrix);
  solution = bicg_solver.solveWithGuess(rhs, solution);
  if (bicg_solver.info() == Eigen::NoConvergence
      || bicg_solver.info() == Eigen::Success) {
    return bicg_solver.error();
  }
  return std::numeric_limits<float>::quiet_NaN();
}

// Solves the symmetric positive semi-definite B2B Laplacian system A * x = b
// using Eisenstat-trick SSOR-preconditioned Conjugate Gradient (omega = 1).
//
// Splitting A = L + D + L^T, the split-preconditioned SPD operator
//   A_hat = D^{1/2} (D + L)^{-1} A (D + L^T)^{-1} D^{1/2}
// is applied in one backward triangular sweep over L^T plus one forward sweep
// over L (total work = 1.0 SpMV per iteration, zero factorization overhead,
// and ~2.5-4x faster convergence than Jacobi-PCG on graph Laplacians).
// Solving for the residual correction delta_x (A * delta_x = b - A * x0)
// avoids transforming x0 and preserves accuracy near convergence.
float solveAxisSsorCg(const SMatrix& matrix,
                      const Eigen::VectorXf& rhs,
                      Eigen::VectorXf& solution,
                      const int max_solver_iter)
{
  const int n = static_cast<int>(matrix.rows());
  if (n == 0) {
    return 0.0f;
  }

  const auto* outer = matrix.outerIndexPtr();
  const auto* inner = matrix.innerIndexPtr();
  const float* val = matrix.valuePtr();
  const float* b = rhs.data();

  double rhs_norm2 = 0.0;
  for (int i = 0; i < n; ++i) {
    const double bi = static_cast<double>(b[i]);
    rhs_norm2 += bi * bi;
  }
  if (rhs_norm2 == 0.0) {
    solution.setZero();
    return 0.0f;
  }

  // Compute initial residual r0 = b - A * x0 in double precision.
  std::vector<double> r0(n);
  double r0_norm2 = 0.0;
  for (int row = 0; row < n; ++row) {
    double ax = 0.0;
    for (int k = outer[row]; k < outer[row + 1]; ++k) {
      ax += static_cast<double>(val[k])
            * static_cast<double>(solution(inner[k]));
    }
    const double ri = static_cast<double>(b[row]) - ax;
    r0[row] = ri;
    r0_norm2 += ri * ri;
  }

  const double tol = static_cast<double>(Eigen::NumTraits<float>::epsilon());
  const double consider_zero
      = static_cast<double>(std::numeric_limits<float>::min());
  const double threshold = std::max(tol * tol * rhs_norm2, consider_zero);
  if (r0_norm2 < threshold || max_solver_iter <= 0) {
    return static_cast<float>(std::sqrt(r0_norm2 / rhs_norm2));
  }

  // Locate diagonal split points in each sorted RowMajor CSR row:
  //   [outer[i], diag_pos[i])     : strict lower triangle L  (col < i)
  //   [u_begin[i], outer[i + 1])  : strict upper triangle L^T (col > i)
  std::vector<int> diag_pos(n);
  std::vector<int> u_begin(n);
  std::vector<double> diag(n, 1.0);
  std::vector<double> inv_diag(n, 1.0);
  std::vector<double> sqrt_diag(n, 1.0);

  for (int row = 0; row < n; ++row) {
    const int k_begin = outer[row];
    const int k_end = outer[row + 1];
    int k = k_begin;
    while (k < k_end && inner[k] < row) {
      ++k;
    }
    diag_pos[row] = k;
    if (k < k_end && inner[k] == row) {
      const double d = static_cast<double>(val[k]);
      u_begin[row] = k + 1;
      if (d > 0.0) {
        diag[row] = d;
        inv_diag[row] = 1.0 / d;
        sqrt_diag[row] = std::sqrt(d);
      } else if (d < 0.0 || k_end - k_begin > 1) {
        // Non-SPD matrix: fall back to BiCGSTAB.
        return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
      }
    } else {
      u_begin[row] = k;
      if (k_end > k_begin) {
        // Zero diagonal with non-zero off-diagonals is not SPD.
        return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
      }
    }
  }

  // Transform initial residual: b_hat = D^{1/2} (D + L)^{-1} r0.
  std::vector<double> w(n, 0.0);
  std::vector<double> z(n, 0.0);
  std::vector<double> x_hat(n, 0.0);
  std::vector<double> r_hat(n, 0.0);
  std::vector<double> p_hat(n, 0.0);
  std::vector<double> q_hat(n, 0.0);

  double rr = 0.0;
  for (int row = 0; row < n; ++row) {
    double sum = r0[row];
    const int k_end = diag_pos[row];
    for (int k = outer[row]; k < k_end; ++k) {
      sum -= static_cast<double>(val[k]) * w[inner[k]];
    }
    const double wi = sum * inv_diag[row];
    w[row] = wi;
    const double ri = sqrt_diag[row] * wi;
    r_hat[row] = ri;
    p_hat[row] = ri;
    rr += ri * ri;
  }

  if (rr == 0.0) {
    return static_cast<float>(std::sqrt(r0_norm2 / rhs_norm2));
  }
  if (!std::isfinite(rr)) {
    return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
  }

  // Scale preconditioned stopping threshold tightly enough that the true
  // residual ||b - A*x|| / ||b|| meets float precision when CG converges early.
  const double hat_tol = tol * 0.25;
  const double hat_threshold = std::max(
      hat_tol * hat_tol * rr * (rhs_norm2 / r0_norm2), consider_zero);

  for (int iter = 0; iter < max_solver_iter; ++iter) {
    // Eisenstat step 1 (backward sweep over L^T): (D + L^T) z = D^{1/2} p_hat.
    for (int row = n - 1; row >= 0; --row) {
      double sum = sqrt_diag[row] * p_hat[row];
      const int k_end = outer[row + 1];
      for (int k = u_begin[row]; k < k_end; ++k) {
        sum -= static_cast<double>(val[k]) * z[inner[k]];
      }
      z[row] = sum * inv_diag[row];
    }

    // Eisenstat step 2 (forward sweep over L):
    //   (D + L) w = D^{1/2} p_hat - D z = L^T z,
    //   q_hat = D^{1/2} (z + w) = A_hat p_hat.
    double p_q = 0.0;
    for (int row = 0; row < n; ++row) {
      double sum = sqrt_diag[row] * p_hat[row] - diag[row] * z[row];
      const int k_end = diag_pos[row];
      for (int k = outer[row]; k < k_end; ++k) {
        sum -= static_cast<double>(val[k]) * w[inner[k]];
      }
      const double wi = sum * inv_diag[row];
      w[row] = wi;
      const double qi = sqrt_diag[row] * (z[row] + wi);
      q_hat[row] = qi;
      p_q += p_hat[row] * qi;
    }

    if (!(p_q > 0.0) || !std::isfinite(p_q)) {
      return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
    }

    const double alpha = rr / p_q;
    double rr_new = 0.0;
    for (int i = 0; i < n; ++i) {
      x_hat[i] += alpha * p_hat[i];
      const double r_new = r_hat[i] - alpha * q_hat[i];
      r_hat[i] = r_new;
      rr_new += r_new * r_new;
    }

    if (rr_new < hat_threshold) {
      break;
    }
    if (!std::isfinite(rr_new)) {
      return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
    }

    const double beta = rr_new / rr;
    rr = rr_new;
    for (int i = 0; i < n; ++i) {
      p_hat[i] = r_hat[i] + beta * p_hat[i];
    }
  }

  // Back-transform correction: (D + L^T) delta_x = D^{1/2} x_hat.
  std::vector<double> x_new(n);
  for (int row = n - 1; row >= 0; --row) {
    double sum = sqrt_diag[row] * x_hat[row];
    const int k_end = outer[row + 1];
    for (int k = u_begin[row]; k < k_end; ++k) {
      sum -= static_cast<double>(val[k]) * z[inner[k]];
    }
    const double dx = sum * inv_diag[row];
    z[row] = dx;
    const double xi = static_cast<double>(solution(row)) + dx;
    if (!std::isfinite(xi)) {
      return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
    }
    x_new[row] = xi;
  }

  // Compute exact relative residual ||b - A * x||_2 / ||b||_2.
  double final_r2 = 0.0;
  for (int row = 0; row < n; ++row) {
    double ax = 0.0;
    for (int k = outer[row]; k < outer[row + 1]; ++k) {
      ax += static_cast<double>(val[k]) * x_new[inner[k]];
    }
    const double ri = static_cast<double>(b[row]) - ax;
    final_r2 += ri * ri;
  }

  const double final_err = std::sqrt(final_r2 / rhs_norm2);
  if (!std::isfinite(final_err)) {
    return fallbackBicgstab(matrix, rhs, solution, max_solver_iter);
  }

  for (int i = 0; i < n; ++i) {
    solution(i) = static_cast<float>(x_new[i]);
  }
  return static_cast<float>(final_err);
}

}  // namespace

ResidualError cpuSparseSolve(int maxSolverIter,
                             int iter,
                             SMatrix& placeInstForceMatrixX,
                             Eigen::VectorXf& fixedInstForceVecX,
                             Eigen::VectorXf& instLocVecX,
                             SMatrix& placeInstForceMatrixY,
                             Eigen::VectorXf& fixedInstForceVecY,
                             Eigen::VectorXf& instLocVecY,
                             utl::Logger* logger,
                             int threads)
{
  ResidualError residual_error;
  if (threads > 1) {
#pragma omp parallel sections num_threads(2)
    {
#pragma omp section
      {
        placeInstForceMatrixX.makeCompressed();
        residual_error.x = solveAxisSsorCg(placeInstForceMatrixX,
                                           fixedInstForceVecX,
                                           instLocVecX,
                                           maxSolverIter);
      }
#pragma omp section
      {
        placeInstForceMatrixY.makeCompressed();
        residual_error.y = solveAxisSsorCg(placeInstForceMatrixY,
                                           fixedInstForceVecY,
                                           instLocVecY,
                                           maxSolverIter);
      }
    }
  } else {
    placeInstForceMatrixX.makeCompressed();
    placeInstForceMatrixY.makeCompressed();
    residual_error.x = solveAxisSsorCg(
        placeInstForceMatrixX, fixedInstForceVecX, instLocVecX, maxSolverIter);
    residual_error.y = solveAxisSsorCg(
        placeInstForceMatrixY, fixedInstForceVecY, instLocVecY, maxSolverIter);
  }

  return residual_error;
}
}  // namespace gpl
