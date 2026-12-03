// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "dpl/Opendp.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "optimization/detailed_mis.h"
#include "tst/nangate45_fixture.h"

namespace dpl {
namespace {

constexpr int64_t kForbidden = int64_t{1} << 50;

int64_t bruteForceMinAssignment(const int n, const std::vector<int64_t>& cost)
{
  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  int64_t best = std::numeric_limits<int64_t>::max();
  do {
    int64_t total = 0;
    bool ok = true;
    for (int i = 0; i < n; ++i) {
      const int64_t c = cost[static_cast<size_t>(i) * n + perm[i]];
      if (c >= kForbidden) {
        ok = false;
        break;
      }
      total += c;
    }
    if (ok && total < best) {
      best = total;
    }
  } while (std::next_permutation(perm.begin(), perm.end()));
  return best;
}

TEST(DetailedMisLapTest, MatchesBruteForceRandomAndSparse)
{
  std::mt19937 rng(42);
  std::uniform_int_distribution<int64_t> cost_dist(0, 100000);
  std::uniform_int_distribution<int> forb_dist(0, 4);

  for (int n = 1; n <= 8; ++n) {
    for (int trial = 0; trial < 25; ++trial) {
      std::vector<int64_t> cost(static_cast<size_t>(n) * n, kForbidden);
      for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
          // Always keep diagonal feasible, just like DetailedMis.
          if (i == j || forb_dist(rng) != 0) {
            cost[static_cast<size_t>(i) * n + j] = cost_dist(rng);
          }
        }
      }
      std::vector<int> assign;
      ASSERT_TRUE(
          DetailedMis::solveLapHungarian(n, cost.data(), kForbidden, assign));
      ASSERT_EQ(static_cast<int>(assign.size()), n);

      std::vector<bool> col_seen(n, false);
      int64_t hungarian_total = 0;
      for (int i = 0; i < n; ++i) {
        ASSERT_GE(assign[i], 0);
        ASSERT_LT(assign[i], n);
        EXPECT_FALSE(col_seen[assign[i]]);
        col_seen[assign[i]] = true;
        hungarian_total += cost[static_cast<size_t>(i) * n + assign[i]];
      }
      EXPECT_EQ(hungarian_total, bruteForceMinAssignment(n, cost));
    }
  }
}

TEST(DetailedMisLapTest, StackAndHeapSizesFindPlantedOptimum)
{
  for (int n : {16, 32, 33, 40}) {
    std::vector<int64_t> cost(static_cast<size_t>(n) * n, 1000);
    for (int i = 0; i < n; ++i) {
      const int target_j = (i * 7 + 3) % n;
      cost[static_cast<size_t>(i) * n + target_j] = 10 + i;
    }
    std::vector<int> assign;
    ASSERT_TRUE(
        DetailedMis::solveLapHungarian(n, cost.data(), kForbidden, assign));
    int64_t total = 0;
    for (int i = 0; i < n; ++i) {
      const int target_j = (i * 7 + 3) % n;
      EXPECT_EQ(assign[i], target_j);
      total += cost[static_cast<size_t>(i) * n + assign[i]];
    }
    EXPECT_EQ(total, static_cast<int64_t>(n) * 10 + (n * (n - 1)) / 2);
  }
}

TEST(DetailedMisLapTest, DetectsInfeasibleMatrix)
{
  std::vector<int64_t> cost = {
      10,
      kForbidden,
      kForbidden,
      kForbidden,
  };
  std::vector<int> assign;
  EXPECT_FALSE(
      DetailedMis::solveLapHungarian(2, cost.data(), kForbidden, assign));
}

class DplParallelTest : public tst::Nangate45Fixture
{
 protected:
  void buildSyntheticDesign(int num_rows, int sites_per_row, int num_cells)
  {
    auto* site = lib_->findSite("FreePDK45_38x28_10R_NP_162NW_34O");
    ASSERT_NE(site, nullptr);
    const int sw = site->getWidth();
    const int rh = site->getHeight();
    block_->setDieArea(
        odb::Rect(0, 0, (sites_per_row + 20) * sw, (num_rows + 4) * rh));
    for (int r = 0; r < num_rows; ++r) {
      odb::dbRow::create(
          block_,
          ("ROW_" + std::to_string(r)).c_str(),
          site,
          10 * sw,
          2 * rh + r * rh,
          (r % 2 == 0) ? odb::dbOrientType::R0 : odb::dbOrientType::MX,
          odb::dbRowDir::HORIZONTAL,
          sites_per_row,
          sw);
    }
    block_->setCoreArea(block_->computeCoreArea());

    auto* inv = lib_->findMaster("INV_X1");
    ASSERT_NE(inv, nullptr);

    std::mt19937 rng(12345);
    std::uniform_int_distribution<int> x_dist(0, sites_per_row - 10);
    std::uniform_int_distribution<int> y_dist(0, num_rows - 1);

    std::vector<odb::dbInst*> insts;
    insts.reserve(num_cells);
    for (int i = 0; i < num_cells; ++i) {
      const int gx = x_dist(rng);
      const int gy = y_dist(rng);
      auto* inst = makeInst(block_,
                            inv,
                            ("u_" + std::to_string(i)).c_str(),
                            {.location = {10 * sw + gx * sw, 2 * rh + gy * rh},
                             .status = odb::dbPlacementStatus::PLACED});
      inst->setOrient((gy % 2 == 0) ? odb::dbOrientType::R0
                                    : odb::dbOrientType::MX);
      insts.push_back(inst);
    }

    for (int i = 0; i + 1 < num_cells; ++i) {
      auto* net
          = odb::dbNet::create(block_, ("n_" + std::to_string(i)).c_str());
      insts[i]->findITerm("ZN")->connect(net);
      insts[i + 1]->findITerm("A")->connect(net);
    }
  }
};

TEST_F(DplParallelTest, ParallelLegalizeImproveAndMirrorPassCheckPlacement)
{
  buildSyntheticDesign(
      /*num_rows=*/60, /*sites_per_row=*/500, /*num_cells=*/400);

  Opendp dp(db_.get(), &logger_);
  dp.setNumThreads(4);
  ASSERT_NO_THROW(dp.detailedPlacement(0, 0));
  ASSERT_NO_THROW(dp.checkPlacement(false));

  ASSERT_NO_THROW(dp.improvePlacement(1, 0, 0));
  ASSERT_NO_THROW(dp.checkPlacement(false));

  // Snapshot orientations before mirror, verify 1-thread and 4-thread produce
  // identical mirrored orientations.
  std::vector<std::pair<odb::dbInst*, odb::dbOrientType>> before;
  for (odb::dbInst* inst : block_->getInsts()) {
    before.emplace_back(inst, inst->getOrient());
  }

  dp.setNumThreads(1);
  ASSERT_NO_THROW(dp.optimizeMirroring());
  std::vector<odb::dbOrientType> orients_1t;
  for (const auto& [inst, _] : before) {
    orients_1t.push_back(inst->getOrient());
  }

  for (const auto& [inst, orig] : before) {
    inst->setLocationOrient(orig);
  }
  dp.setNumThreads(4);
  ASSERT_NO_THROW(dp.optimizeMirroring());
  for (size_t i = 0; i < before.size(); ++i) {
    EXPECT_EQ(before[i].first->getOrient(), orients_1t[i]);
  }
  ASSERT_NO_THROW(dp.checkPlacement(false));
}

TEST_F(DplParallelTest, ParallelDiamondLegalizerPassesCheckPlacement)
{
  buildSyntheticDesign(
      /*num_rows=*/60, /*sites_per_row=*/500, /*num_cells=*/400);

  Opendp dp(db_.get(), &logger_);
  dp.setNumThreads(4);
  ASSERT_NO_THROW(dp.detailedPlacement(
      0, 0, "", /*incremental=*/false, /*use_diamond_legalizer=*/true));
  ASSERT_NO_THROW(dp.checkPlacement(false));
}

}  // namespace
}  // namespace dpl
