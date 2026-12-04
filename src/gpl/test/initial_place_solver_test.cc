// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Eigen/Core"
#include "Eigen/SparseCore"
#include "gpl/Replace.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/gpl/src/initialPlace.h"
#include "src/gpl/src/placerBase.h"
#include "src/gpl/src/solver.h"
#include "tst/db_fixture.h"
#include "utl/Logger.h"

namespace gpl {
namespace {

using Triplet = Eigen::Triplet<float>;

// Builds an anchored 2D grid B2B-like SPD Laplacian matrix with varying
// edge weights along X and Y so diagonal preconditioning is exercised.
void buildGridLaplacian(const int nx,
                        const int ny,
                        const float weight_scale,
                        SMatrix& matrix,
                        Eigen::VectorXf& rhs,
                        Eigen::VectorXf& exact)
{
  const int n = nx * ny;
  matrix.resize(n, n);
  rhs = Eigen::VectorXf::Zero(n);
  exact.resize(n);

  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const int idx = iy * nx + ix;
      exact(idx) = 100.0f + 17.5f * ix + 9.25f * iy;
    }
  }

  std::vector<Triplet> triplets;
  triplets.reserve(static_cast<size_t>(n) * 5);
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const int u = iy * nx + ix;
      if (ix == 0 || ix == nx - 1 || iy == 0 || iy == ny - 1) {
        const float anchor_w = 5.0f * weight_scale;
        triplets.emplace_back(u, u, anchor_w);
        rhs(u) += anchor_w * exact(u);
      }
      if (ix + 1 < nx) {
        const int v = iy * nx + (ix + 1);
        const float w
            = weight_scale * (1.0f + static_cast<float>((ix + iy) % 7));
        triplets.emplace_back(u, u, w);
        triplets.emplace_back(v, v, w);
        triplets.emplace_back(u, v, -w);
        triplets.emplace_back(v, u, -w);
        rhs(u) += w * (exact(u) - exact(v));
        rhs(v) += w * (exact(v) - exact(u));
      }
      if (iy + 1 < ny) {
        const int v = (iy + 1) * nx + ix;
        const float w
            = weight_scale * (1.0f + static_cast<float>((ix * 3 + iy) % 5));
        triplets.emplace_back(u, u, w);
        triplets.emplace_back(v, v, w);
        triplets.emplace_back(u, v, -w);
        triplets.emplace_back(v, u, -w);
        rhs(u) += w * (exact(u) - exact(v));
        rhs(v) += w * (exact(v) - exact(u));
      }
    }
  }
  matrix.setFromTriplets(triplets.begin(), triplets.end());
}

TEST(InitialPlaceSolverTest, SpdLaplacianConvergesAndIsThreadInvariant)
{
  SMatrix mat_x;
  SMatrix mat_y;
  Eigen::VectorXf rhs_x;
  Eigen::VectorXf rhs_y;
  Eigen::VectorXf exact_x;
  Eigen::VectorXf exact_y;
  buildGridLaplacian(20, 20, 1.0f, mat_x, rhs_x, exact_x);
  buildGridLaplacian(20, 20, 2.5f, mat_y, rhs_y, exact_y);

  const int n = exact_x.size();
  Eigen::VectorXf sol_x_1 = Eigen::VectorXf::Constant(n, 200.0f);
  Eigen::VectorXf sol_y_1 = Eigen::VectorXf::Constant(n, 200.0f);
  Eigen::VectorXf sol_x_8 = sol_x_1;
  Eigen::VectorXf sol_y_8 = sol_y_1;

  utl::Logger logger;
  const ResidualError err_1 = cpuSparseSolve(
      200, 1, mat_x, rhs_x, sol_x_1, mat_y, rhs_y, sol_y_1, &logger, 1);
  const ResidualError err_8 = cpuSparseSolve(
      200, 1, mat_x, rhs_x, sol_x_8, mat_y, rhs_y, sol_y_8, &logger, 8);

  EXPECT_LT(err_1.x, 1e-5f);
  EXPECT_LT(err_1.y, 1e-5f);
  EXPECT_FLOAT_EQ(err_1.x, err_8.x);
  EXPECT_FLOAT_EQ(err_1.y, err_8.y);

  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(sol_x_1(i), exact_x(i), 1e-2f);
    EXPECT_NEAR(sol_y_1(i), exact_y(i), 1e-2f);
    EXPECT_EQ(sol_x_1(i), sol_x_8(i));
    EXPECT_EQ(sol_y_1(i), sol_y_8(i));
  }
}

TEST(InitialPlaceSolverTest, IsolatedZeroRowStaysFinite)
{
  // Node 0 and 1 form an anchored SPD component; node 2 is an isolated zero
  // row.
  SMatrix mat_x(3, 3);
  SMatrix mat_y(3, 3);
  std::vector<Triplet> trips = {
      {0, 0, 3.0f},
      {0, 1, -1.0f},
      {1, 0, -1.0f},
      {1, 1, 2.0f},
  };
  mat_x.setFromTriplets(trips.begin(), trips.end());
  mat_y.setFromTriplets(trips.begin(), trips.end());

  Eigen::VectorXf rhs_x(3);
  rhs_x << 20.0f, 10.0f, 0.0f;
  Eigen::VectorXf rhs_y(3);
  rhs_y << 40.0f, 20.0f, 0.0f;

  Eigen::VectorXf sol_x(3);
  sol_x << 0.0f, 0.0f, 50.0f;
  Eigen::VectorXf sol_y(3);
  sol_y << 0.0f, 0.0f, 75.0f;

  utl::Logger logger;
  const ResidualError err = cpuSparseSolve(
      100, 1, mat_x, rhs_x, sol_x, mat_y, rhs_y, sol_y, &logger, 4);

  EXPECT_TRUE(std::isfinite(err.x));
  EXPECT_TRUE(std::isfinite(err.y));
  EXPECT_LT(err.x, 1e-5f);
  EXPECT_LT(err.y, 1e-5f);
  EXPECT_TRUE(sol_x.allFinite());
  EXPECT_TRUE(sol_y.allFinite());
  // Exact solution for [3 -1; -1 2] * [x0; x1] = [20; 10] is [10; 10].
  EXPECT_NEAR(sol_x(0), 10.0f, 1e-3f);
  EXPECT_NEAR(sol_x(1), 10.0f, 1e-3f);
  EXPECT_NEAR(sol_y(0), 20.0f, 1e-3f);
  EXPECT_NEAR(sol_y(1), 20.0f, 1e-3f);
}

class InitialPlaceParallelTest : public tst::DbFixture
{
 protected:
  struct RunResult
  {
    int64_t hpwl = 0;
    std::vector<std::pair<int, int>> coords;
  };

  RunResult runInitialPlace(const int threads)
  {
    odb::dbDatabase* db = odb::dbDatabase::create();
    db->setLogger(&logger_);
    db->setDbuPerMicron(1000);
    odb::dbTech* tech = odb::dbTech::create(db, "tech");
    tech->setLefUnits(1000);
    odb::dbTechLayer* m1
        = odb::dbTechLayer::create(tech, "M1", odb::dbTechLayerType::ROUTING);
    odb::dbLib* lib = odb::dbLib::create(db, "lib", tech, '/');
    lib->setLefUnits(1000);
    odb::dbSite* site = odb::dbSite::create(lib, "core");
    site->setWidth(200);
    site->setHeight(1000);

    odb::dbMaster* cell = odb::dbMaster::create(lib, "BUF");
    cell->setType(odb::dbMasterType::CORE);
    cell->setSite(site);
    cell->setWidth(600);
    cell->setHeight(1000);
    odb::dbMTerm* in_mt = odb::dbMTerm::create(cell, "A", odb::dbIoType::INPUT);
    odb::dbMPin* in_mp = odb::dbMPin::create(in_mt);
    odb::dbBox::create(in_mp, m1, 100, 200, 200, 300);
    odb::dbMTerm* out_mt
        = odb::dbMTerm::create(cell, "Y", odb::dbIoType::OUTPUT);
    odb::dbMPin* out_mp = odb::dbMPin::create(out_mt);
    odb::dbBox::create(out_mp, m1, 400, 700, 500, 800);
    cell->setFrozen();

    odb::dbChip* chip = odb::dbChip::create(db, tech);
    odb::dbBlock* block = odb::dbBlock::create(chip, "top");
    block->setDefUnits(1000);
    block->setDieArea(odb::Rect(0, 0, 100000, 100000));
    block->setCoreArea(odb::Rect(0, 0, 100000, 100000));
    for (int r = 0; r < 100; ++r) {
      odb::dbRow::create(block,
                         ("ROW_" + std::to_string(r)).c_str(),
                         site,
                         0,
                         r * 1000,
                         odb::dbOrientType::R0,
                         odb::dbRowDir::HORIZONTAL,
                         500,
                         200);
    }

    // Create 1200 movable instances and 1600 nets (> 1024 parallel threshold).
    constexpr int kNumInsts = 1200;
    std::vector<odb::dbInst*> insts;
    insts.reserve(kNumInsts);
    for (int i = 0; i < kNumInsts; ++i) {
      odb::dbInst* inst = odb::dbInst::create(
          block, cell, ("u_" + std::to_string(i)).c_str());
      insts.push_back(inst);
    }

    // Fixed boundary IO pins anchoring all four sides.
    auto make_io_net = [&](const std::string& name,
                           const int x,
                           const int y,
                           const std::vector<int>& connected_insts) {
      odb::dbNet* net = odb::dbNet::create(block, name.c_str());
      odb::dbBTerm* bterm = odb::dbBTerm::create(net, name.c_str());
      odb::dbBPin* bpin = odb::dbBPin::create(bterm);
      odb::dbBox::create(bpin, m1, x, y, x + 100, y + 100);
      bpin->setPlacementStatus(odb::dbPlacementStatus::FIRM);
      for (const int idx : connected_insts) {
        insts[idx]->findITerm("A")->connect(net);
      }
    };

    for (int k = 0; k < 20; ++k) {
      const int pos = 2000 + k * 4800;
      make_io_net("io_l_" + std::to_string(k), 0, pos, {k * 3, k * 3 + 1});
      make_io_net("io_r_" + std::to_string(k),
                  99800,
                  pos,
                  {kNumInsts - 1 - k * 3, kNumInsts - 2 - k * 3});
      make_io_net("io_b_" + std::to_string(k), pos, 0, {k * 5 + 2});
      make_io_net("io_t_" + std::to_string(k), pos, 99800, {k * 7 + 4});
    }

    // Internal 2-pin and 4-pin nets forming a well-connected mesh (> 1024
    // nets).
    for (int i = 0; i < kNumInsts - 1; ++i) {
      odb::dbNet* net
          = odb::dbNet::create(block, ("n_chain_" + std::to_string(i)).c_str());
      insts[i]->findITerm("Y")->connect(net);
      insts[i + 1]->findITerm("A")->connect(net);
    }
    for (int i = 0; i < 450; ++i) {
      odb::dbNet* net
          = odb::dbNet::create(block, ("n_fan_" + std::to_string(i)).c_str());
      insts[i]->findITerm("Y")->connect(net);
      insts[(i + 17) % kNumInsts]->findITerm("A")->connect(net);
      insts[(i + 53) % kNumInsts]->findITerm("A")->connect(net);
      insts[(i + 131) % kNumInsts]->findITerm("A")->connect(net);
    }

    PlaceOptions options;
    options.initialPlaceMaxIter = 8;
    options.initialPlaceMaxSolverIter = 100;
    options.forceCenterInitialPlace = true;

    PlacerBaseVars pb_vars(options);
    auto pbc = std::make_shared<PlacerBaseCommon>(db, pb_vars, &logger_);
    std::vector<std::shared_ptr<PlacerBase>> pb_vec;
    pb_vec.push_back(std::make_shared<PlacerBase>(db, pbc, &logger_, false));

    InitialPlaceVars ip_vars(options, /*debug=*/false);
    InitialPlace ip(ip_vars, pbc, pb_vec, /*graphics=*/nullptr, &logger_);
    ip.doBicgstabPlace(threads);

    RunResult result;
    result.hpwl = pbc->getHpwl();
    result.coords.reserve(kNumInsts);
    for (odb::dbInst* inst : insts) {
      int x = 0;
      int y = 0;
      inst->getLocation(x, y);
      result.coords.emplace_back(x, y);
    }
    odb::dbDatabase::destroy(db);
    return result;
  }
};

TEST_F(InitialPlaceParallelTest, ParallelB2bAssemblyAndSolveIsBitExact)
{
  const RunResult r1 = runInitialPlace(1);
  const RunResult r4 = runInitialPlace(4);
  const RunResult r8 = runInitialPlace(8);

  EXPECT_GT(r1.hpwl, 0);
  EXPECT_EQ(r1.hpwl, r4.hpwl);
  EXPECT_EQ(r1.hpwl, r8.hpwl);
  EXPECT_EQ(r1.coords, r4.coords);
  EXPECT_EQ(r1.coords, r8.coords);
}

}  // namespace
}  // namespace gpl
