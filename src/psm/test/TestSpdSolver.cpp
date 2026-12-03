// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstddef>
#include <vector>

#include "Eigen/Sparse"
#include "gtest/gtest.h"

namespace psm {
namespace {

using SparseMat = Eigen::SparseMatrix<double>;
using Triplet = Eigen::Triplet<double>;

struct GridEdge
{
  int u;
  int v;
  double g;
};

// Reference solver matching the original MNA SparseLU formulation with
// auxiliary current unknowns for fixed voltage sources.
Eigen::VectorXd solveReferenceMna(int num_nodes,
                                  const std::vector<GridEdge>& edges,
                                  const Eigen::VectorXd& j_vec,
                                  const std::vector<int>& src_nodes,
                                  double v_src,
                                  double src_res)
{
  const int num_src = static_cast<int>(src_nodes.size());
  const int extra_nodes = (src_res > 0.0) ? num_src : 0;
  const int real_total = num_nodes + extra_nodes;
  const int mna_size = real_total + num_src;

  std::vector<Triplet> triplets;
  std::vector<double> diag(real_total, 0.0);
  for (const auto& e : edges) {
    diag[e.u] += e.g;
    diag[e.v] += e.g;
    triplets.emplace_back(e.u, e.v, -e.g);
    triplets.emplace_back(e.v, e.u, -e.g);
  }
  if (src_res > 0.0) {
    const double g_src = 1.0 / src_res;
    for (int s = 0; s < num_src; ++s) {
      const int u = src_nodes[s];
      const int w = num_nodes + s;
      diag[u] += g_src;
      diag[w] += g_src;
      triplets.emplace_back(u, w, -g_src);
      triplets.emplace_back(w, u, -g_src);
    }
  }
  for (int i = 0; i < real_total; ++i) {
    triplets.emplace_back(i, i, diag[i]);
  }
  Eigen::VectorXd rhs = Eigen::VectorXd::Zero(mna_size);
  rhs.head(num_nodes) = j_vec;
  for (int s = 0; s < num_src; ++s) {
    const int aux = real_total + s;
    const int target = (src_res > 0.0) ? (num_nodes + s) : src_nodes[s];
    triplets.emplace_back(aux, target, 1.0);
    triplets.emplace_back(target, aux, 1.0);
    rhs[aux] = v_src;
  }

  SparseMat g_mna(mna_size, mna_size);
  g_mna.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::SparseLU<SparseMat> lu;
  lu.compute(g_mna);
  EXPECT_EQ(lu.info(), Eigen::Success);
  const Eigen::VectorXd sol = lu.solve(rhs);
  EXPECT_EQ(lu.info(), Eigen::Success);
  return sol.head(num_nodes);
}

// SPD Dirichlet-eliminated solver mirroring IRSolver's
// solveSpdConductanceSystem.
Eigen::VectorXd solveDirichletSpd(int num_nodes,
                                  const std::vector<GridEdge>& edges,
                                  const Eigen::VectorXd& j_vec,
                                  const std::vector<int>& src_nodes,
                                  double v_src,
                                  double src_res)
{
  std::vector<bool> is_dirichlet(num_nodes, false);
  if (src_res == 0.0) {
    for (int u : src_nodes) {
      is_dirichlet[u] = true;
    }
  }

  std::vector<int> free_idx(num_nodes, -1);
  int num_free = 0;
  for (int i = 0; i < num_nodes; ++i) {
    if (!is_dirichlet[i]) {
      free_idx[i] = num_free++;
    }
  }

  std::vector<double> diag(num_free, 0.0);
  std::vector<Triplet> triplets;
  Eigen::VectorXd rhs_free(num_free);
  for (int i = 0; i < num_nodes; ++i) {
    if (free_idx[i] >= 0) {
      rhs_free[free_idx[i]] = j_vec[i];
    }
  }

  for (const auto& e : edges) {
    const int fu = free_idx[e.u];
    const int fv = free_idx[e.v];
    if (fu >= 0 && fv >= 0) {
      diag[fu] += e.g;
      diag[fv] += e.g;
      if (fu > fv) {
        triplets.emplace_back(fu, fv, -e.g);
      } else if (fv > fu) {
        triplets.emplace_back(fv, fu, -e.g);
      }
    } else if (fu >= 0) {
      diag[fu] += e.g;
    } else if (fv >= 0) {
      diag[fv] += e.g;
    }
  }
  if (src_res > 0.0) {
    const double g_src = 1.0 / src_res;
    for (int u : src_nodes) {
      if (free_idx[u] >= 0) {
        diag[free_idx[u]] += g_src;
      }
    }
  }
  for (int i = 0; i < num_free; ++i) {
    triplets.emplace_back(i, i, diag[i]);
  }

  SparseMat g_free(num_free, num_free);
  g_free.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::SimplicialLDLT<SparseMat, Eigen::Lower, Eigen::AMDOrdering<int>> ldlt;
  ldlt.compute(g_free);
  EXPECT_EQ(ldlt.info(), Eigen::Success);
  EXPECT_GT(ldlt.vectorD().minCoeff(), 0.0);
  const Eigen::VectorXd delta = ldlt.solve(rhs_free);
  EXPECT_EQ(ldlt.info(), Eigen::Success);

  Eigen::VectorXd v_full(num_nodes);
  for (int i = 0; i < num_nodes; ++i) {
    v_full[i] = (free_idx[i] >= 0) ? (v_src + delta[free_idx[i]]) : v_src;
  }
  return v_full;
}

std::vector<GridEdge> buildMeshGrid(int nx, int ny)
{
  std::vector<GridEdge> edges;
  for (int y = 0; y < ny; ++y) {
    for (int x = 0; x < nx; ++x) {
      const int id = y * nx + x;
      if (x + 1 < nx) {
        edges.push_back({id, id + 1, 1.0 / (0.05 + 0.01 * ((x + y) % 5))});
      }
      if (y + 1 < ny) {
        edges.push_back({id, id + nx, 1.0 / (0.08 + 0.02 * ((x + y) % 3))});
      }
    }
  }
  return edges;
}

TEST(TestSpdSolver, MatchesSparseLuDirectAndShuntedSources)
{
  constexpr int kNx = 16;
  constexpr int kNy = 16;
  constexpr int kNumNodes = kNx * kNy;
  const auto edges = buildMeshGrid(kNx, kNy);

  Eigen::VectorXd j_vdd = Eigen::VectorXd::Zero(kNumNodes);
  for (int i = 0; i < kNumNodes; ++i) {
    j_vdd[i] = -1.0e-4 * (1 + (i % 7));
  }
  const std::vector<int> sources = {0, kNx - 1, (kNy - 1) * kNx, kNumNodes - 1};

  // Case 1: VDD with exact Dirichlet sources (R_src = 0).
  const Eigen::VectorXd ref_vdd
      = solveReferenceMna(kNumNodes, edges, j_vdd, sources, 1.8, 0.0);
  const Eigen::VectorXd spd_vdd
      = solveDirichletSpd(kNumNodes, edges, j_vdd, sources, 1.8, 0.0);
  EXPECT_LT((ref_vdd - spd_vdd).cwiseAbs().maxCoeff(), 1.0e-11);

  // Case 2: VDD with resistive source shunts (R_src = 0.25 Ohm).
  const Eigen::VectorXd ref_shunt
      = solveReferenceMna(kNumNodes, edges, j_vdd, sources, 1.8, 0.25);
  const Eigen::VectorXd spd_shunt
      = solveDirichletSpd(kNumNodes, edges, j_vdd, sources, 1.8, 0.25);
  EXPECT_LT((ref_shunt - spd_shunt).cwiseAbs().maxCoeff(), 1.0e-11);

  // Case 3: Ground net (VSS = 0.0V, positive injected currents).
  const Eigen::VectorXd j_vss = -j_vdd;
  const Eigen::VectorXd ref_vss
      = solveReferenceMna(kNumNodes, edges, j_vss, sources, 0.0, 0.0);
  const Eigen::VectorXd spd_vss
      = solveDirichletSpd(kNumNodes, edges, j_vss, sources, 0.0, 0.0);
  EXPECT_LT((ref_vss - spd_vss).cwiseAbs().maxCoeff(), 1.0e-11);
}

}  // namespace
}  // namespace psm
