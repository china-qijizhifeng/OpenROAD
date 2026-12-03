// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Database-free tests of the Sec. 2.1 / Fig. 1 resource models
// (BonnRouteResources.h) and of the extra-space property format
// (grt/BonnRouteExtraSpace.h).

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "BonnRouteResources.h"
#include "grt/BonnRouteExtraSpace.h"
#include "grt/BonnRouteTiming.h"
#include "gtest/gtest.h"

namespace grt::bonnroute {
namespace {

SpaceLayerModel nangateLikeModel()
{
  SpaceLayerModel m;
  m.gap = 70.0;  // pitch 140, width 70 (DBU 1000/um)
  m.growth = 70.0;
  m.ground_capacitance = 0.03;
  m.coupling_capacitance = 0.05;
  m.defect_size = 65.0;
  m.wire_width = 70.0;
  return m;
}

TEST(BonnRouteResources, GammaFunctionsDecreaseAndAreConvex)
{
  const SpaceLayerModel m = nangateLikeModel();
  const double h = 0.05;
  for (double s = 0.0; s <= 4.0; s += h) {
    for (auto gamma :
         {&SpaceLayerModel::powerPerLength, &SpaceLayerModel::yieldPerLength}) {
      const double f0 = (m.*gamma)(s);
      const double f1 = (m.*gamma)(s + h);
      const double f2 = (m.*gamma)(s + 2 * h);
      EXPECT_GT(f0, 0.0);
      EXPECT_LT(f1, f0);                    // decreasing in s
      EXPECT_GE(f0 - 2 * f1 + f2, -1e-15);  // convex
    }
  }
  // At s = 0 the coupling capacitance is fully present; far away only the
  // ground part (and for yield the opens part) is left.
  EXPECT_DOUBLE_EQ(m.powerPerLength(0.0),
                   m.ground_capacitance + m.coupling_capacitance);
  EXPECT_NEAR(m.powerPerLength(1e9), m.ground_capacitance, 1e-9);
  EXPECT_DOUBLE_EQ(m.yieldPerLength(0.0),
                   m.defect_size * m.defect_size / m.gap
                       + m.defect_size * m.defect_size / (2 * m.wire_width));
  // The shapes are the coefficients of 1 / (g + a s).
  for (const double s : {0.0, 0.5, 1.5}) {
    EXPECT_NEAR(m.powerPerLength(s),
                m.ground_capacitance + m.powerShape() / (m.gap + m.growth * s),
                1e-15);
    EXPECT_NEAR(m.yieldPerLength(s),
                m.defect_size * m.defect_size / (2 * m.wire_width)
                    + m.yieldShape() / (m.gap + m.growth * s),
                1e-12);
  }
}

TEST(BonnRouteResources, LayerModelUsesEitherCapacitanceSource)
{
  // Nangate45 metal2 at 2000 DBU/um: width 140, pitch 380. set_layer_rc
  // leaves an area capacitance (8.081e-5 pF/um / 0.07 um) and no edge
  // capacitance; the LEF has both. Either way the wire's total capacitance
  // per length is split into ground and coupling by coupling_fraction, so
  // the power model depends on s.
  const double rc_area = 8.081e-5 / 0.07;
  for (const auto& [area, edge] :
       {std::pair{rc_area, 0.0}, std::pair{4.0896e-5, 2.5157e-5}}) {
    const SpaceLayerModel m
        = makeSpaceLayerModel(140, 380, 140, area, edge, 2000, 0.5, 140.0);
    const double per_um = area * 0.07 + 2.0 * edge;
    EXPECT_NEAR((m.ground_capacitance + m.coupling_capacitance) * 2000.0,
                per_um * 1000.0,
                1e-12);
    EXPECT_GT(m.coupling_capacitance, 0.0);
    EXPECT_DOUBLE_EQ(m.coupling_capacitance, m.ground_capacitance);
    EXPECT_DOUBLE_EQ(m.gap, 240.0);
    EXPECT_DOUBLE_EQ(m.growth, 190.0);
    EXPECT_LT(m.powerPerLength(2.0), m.powerPerLength(0.0));
  }
  // No data: unit coupling capacitance; no gap from pitch: spacing.
  const SpaceLayerModel none
      = makeSpaceLayerModel(100, 100, 40, 0.0, 0.0, 1000, 0.5, 10.0);
  EXPECT_GT(none.coupling_capacitance, 0.0);
  EXPECT_DOUBLE_EQ(none.gap, 40.0);
}

TEST(BonnRouteResources, SpaceGridPoints)
{
  EXPECT_EQ((SpaceGrid{0.5, 2.0}).points(), 5);
  EXPECT_EQ((SpaceGrid{0.3, 1.0}).points(), 4);
  EXPECT_EQ((SpaceGrid{1.0, 0.0}).points(), 1);
  EXPECT_EQ((SpaceGrid{0.0, 2.0}).points(), 1);
}

TEST(BonnRouteResources, MinimizeSpaceMatchesBruteForce)
{
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  int nonzero = 0;
  int interior = 0;
  for (int i = 0; i < 20000; i++) {
    const SpaceGrid grid{0.25 * (1 + static_cast<int>(rng() % 4)),
                         0.5 * static_cast<int>(rng() % 9)};
    const double gap = 10.0 + 200.0 * unit(rng);
    const double growth = 10.0 + 200.0 * unit(rng);
    const double price = (rng() % 10 == 0) ? 0.0 : std::exp(8 * unit(rng) - 6);
    const double shape = (rng() % 10 == 0) ? 0.0 : std::exp(12 * unit(rng) - 4);
    const SpaceChoice fast = minimizeSpace(price, shape, gap, growth, grid);
    const SpaceChoice slow
        = minimizeSpaceBruteForce(price, shape, gap, growth, grid);
    ASSERT_NEAR(fast.cost, slow.cost, 1e-12 * std::max(1.0, slow.cost))
        << "price " << price << " shape " << shape << " gap " << gap
        << " growth " << growth << " step " << grid.step << " max " << grid.max;
    if (std::abs(fast.space - slow.space) > 1e-12) {
      // Only an exact tie may pick a different grid point.
      ASSERT_NEAR(fast.cost, slow.cost, 1e-14 * std::max(1.0, slow.cost));
    }
    nonzero += slow.space > 0.0;
    interior += slow.space > 0.0 && slow.space < grid.max;
  }
  // The sample covers s = 0, interior optima and the upper bound.
  EXPECT_GT(nonzero, 1000);
  EXPECT_GT(interior, 1000);
}

TEST(BonnRouteResources, MinimizeSpaceLimits)
{
  const SpaceGrid grid{0.5, 2.0};
  // No benefit from space: s = 0.
  EXPECT_EQ(minimizeSpace(1.0, 0.0, 50.0, 50.0, grid).space, 0.0);
  // Free space: the largest grid value.
  EXPECT_EQ(minimizeSpace(0.0, 1.0, 50.0, 50.0, grid).space, 2.0);
  // Expensive space: s = 0.
  EXPECT_EQ(minimizeSpace(1e6, 1.0, 50.0, 50.0, grid).space, 0.0);
}

TEST(BonnRouteExtraSpace, PropertyRoundTrip)
{
  const std::vector<ExtraSpaceEdge> edges{
      {2, 0, 1, 0.5f}, {3, 17, 4, 2.0f}, {10, 1234, 5678, 1.25f}};
  const std::string text = encodeExtraSpace(edges);
  EXPECT_EQ(text, "v1 2,0,1,0.500 3,17,4,2.000 10,1234,5678,1.250");
  std::vector<ExtraSpaceEdge> back;
  ASSERT_TRUE(decodeExtraSpace(text, back));
  EXPECT_EQ(back, edges);
  ASSERT_TRUE(decodeExtraSpace("v1", back));
  EXPECT_TRUE(back.empty());
  EXPECT_FALSE(decodeExtraSpace("v2 1,2,3,1.0", back));
  EXPECT_FALSE(decodeExtraSpace("v1 1,2", back));
  EXPECT_FALSE(decodeExtraSpace("v1 1,2,3,1.0x", back));
  EXPECT_TRUE(back.empty());
}

TEST(BonnRouteTiming, PropertyRoundTrip)
{
  const NetTimingInfo info{-1.25e-10, 0.875, 0.765625, 4};
  const std::string encoded = encodeNetTiming(info);
  NetTimingInfo decoded;
  ASSERT_TRUE(decodeNetTiming(encoded, decoded));
  EXPECT_NEAR(decoded.slack, info.slack, 1e-18);
  EXPECT_NEAR(decoded.criticality, info.criticality, 1e-6);
  EXPECT_NEAR(decoded.weight, info.weight, 1e-6);
  EXPECT_EQ(decoded.min_layer, 4);

  EXPECT_FALSE(decodeNetTiming("v2 0 1 1 0", decoded));
  EXPECT_FALSE(decodeNetTiming("v1 0 1 1", decoded));
  EXPECT_FALSE(decodeNetTiming("v1 0 1 1 2x", decoded));
}

TEST(BonnRouteTiming, WeightsMonotonicNegativeAndPositiveSlack)
{
  // Negative-slack design: top 40% of 5 signal nets = 2 nets, plus 1 clock and
  // 1 unconstrained net.
  const std::vector<TimingNetInput> nets{
      {0, -300e-12, false},
      {1, -100e-12, false},
      {2, 50e-12, false},
      {3, 200e-12, false},
      {4, 500e-12, false},
      {5, 0.0, true},
      {6, kUnconstrainedSlack, false},
  };
  TimingWeightConfig cfg;
  cfg.critical_share = 0.40;
  cfg.slack_margin_ps = 0.0;
  cfg.weight_exponent = 2.0;
  cfg.clock_weight = 1.5;
  cfg.critical_min_layer = 4;

  const auto out = computeNetTimingWeights(nets, cfg);
  ASSERT_EQ(out.size(), nets.size());
  EXPECT_DOUBLE_EQ(out[0].criticality, 1.0);
  EXPECT_DOUBLE_EQ(out[0].weight, 1.0);
  EXPECT_EQ(out[0].min_layer, 4);
  EXPECT_GT(out[1].criticality, 0.0);
  EXPECT_LT(out[1].criticality, out[0].criticality);
  EXPECT_LT(out[1].weight, out[0].weight);
  EXPECT_EQ(out[1].min_layer, 4);
  // Non-critical signal nets keep their slack but get 0 criticality / weight.
  EXPECT_DOUBLE_EQ(out[2].criticality, 0.0);
  EXPECT_DOUBLE_EQ(out[2].weight, 0.0);
  EXPECT_DOUBLE_EQ(out[2].slack, 50e-12);
  EXPECT_DOUBLE_EQ(out[3].weight, 0.0);
  EXPECT_DOUBLE_EQ(out[4].weight, 0.0);
  // Clock net receives configured clock_weight.
  EXPECT_DOUBLE_EQ(out[5].criticality, 1.0);
  EXPECT_DOUBLE_EQ(out[5].weight, 1.5);
  // Unconstrained net stays zero-weight.
  EXPECT_DOUBLE_EQ(out[6].weight, 0.0);

  // Positive-slack design with slack_margin_ps = 100ps (no share): selects
  // nets within 100ps of worst slack (+50ps -> cutoff +150ps).
  const std::vector<TimingNetInput> pos_nets{
      {0, 50e-12, false},
      {1, 120e-12, false},
      {2, 300e-12, false},
  };
  TimingWeightConfig pos_cfg;
  pos_cfg.critical_share = 0.0;
  pos_cfg.slack_margin_ps = 100.0;
  pos_cfg.weight_exponent = 2.0;
  const auto pos_out = computeNetTimingWeights(pos_nets, pos_cfg);
  EXPECT_DOUBLE_EQ(pos_out[0].criticality, 1.0);
  EXPECT_GT(pos_out[1].criticality, 0.0);
  EXPECT_LT(pos_out[1].criticality, 1.0);
  EXPECT_DOUBLE_EQ(pos_out[2].criticality, 0.0);
  EXPECT_DOUBLE_EQ(pos_out[2].weight, 0.0);
}

TEST(BonnRouteTiming, WeightedExtraSpacePrefersCriticalNets)
{
  const SpaceLayerModel m = nangateLikeModel();
  const SpaceGrid grid{0.5, 2.0};
  const double edge_price = 0.02;
  const double timing_price = 0.5;
  const double length = 1000.0;

  // Non-critical net (weight = 0) gets zero extra space.
  const SpaceChoice non_crit
      = minimizeSpace(edge_price, 0.0, m.gap, m.growth, grid);
  EXPECT_DOUBLE_EQ(non_crit.space, 0.0);

  // Higher timing weight yields monotonically non-decreasing extra space.
  double prev_space = 0.0;
  for (const double w : {0.05, 0.25, 0.5, 1.0, 2.0}) {
    const double shape = length * timing_price * w * m.powerShape();
    const SpaceChoice c
        = minimizeSpace(edge_price, shape, m.gap, m.growth, grid);
    EXPECT_GE(c.space, prev_space);
    prev_space = c.space;
  }
  EXPECT_GT(prev_space, 0.0);
}

}  // namespace
}  // namespace grt::bonnroute
