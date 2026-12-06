// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstdint>

#include "fusion/CongestionGrid.h"
#include "fusion/FusionStore.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "src/odb/test/cpp/helper/helper.h"
#include "syn/PhysicalContext.h"
#include "syn/ir/Bundle.h"
#include "syn/ir/Graph.h"
#include "syn/ir/Instance.h"
#include "syn/ir/Net.h"

// ABC (via //src/syn/src/ir -> TritModel) defines its own main().
int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

namespace syn {
namespace {

TEST(PhysicalContextTest, TagsWordLevelDatapathBitSlices)
{
  Graph g;
  Bundle a = g.add<Input>("a", 8);
  Bundle b = g.add<Input>("b", 8);
  Bundle sum = g.add<Adc>(a, b, Net::zero());
  Bundle sel = g.add<Input>("sel", 1);
  Bundle chosen = g.add<Mux>(sel[0], sum.slice(0, 8), a);
  g.add<Output>("y", chosen);

  PhysicalContext ctx;
  const DatapathTagSummary summary = ctx.tagDatapathSlices(g);
  EXPECT_EQ(summary.num_groups, 2u);
  EXPECT_EQ(summary.num_tagged_nets, 9u + 8u);

  const uint32_t adc_group = ctx.annotation(sum[0]).datapath_group_id;
  EXPECT_GT(adc_group, 0u);
  for (uint32_t bit = 0; bit < sum.width(); ++bit) {
    EXPECT_EQ(ctx.annotation(sum[bit]).datapath_group_id, adc_group);
    EXPECT_EQ(ctx.annotation(sum[bit]).bit_slice_index, bit);
  }

  const uint32_t mux_group = ctx.annotation(chosen[0]).datapath_group_id;
  EXPECT_GT(mux_group, 0u);
  EXPECT_NE(mux_group, adc_group);
  for (uint32_t bit = 0; bit < chosen.width(); ++bit) {
    EXPECT_EQ(ctx.annotation(chosen[bit]).datapath_group_id, mux_group);
    EXPECT_EQ(ctx.annotation(chosen[bit]).bit_slice_index, bit);
  }
}

class PhysicalBackAnnotationFixture : public odb::SimpleDbFixture
{
 protected:
  PhysicalBackAnnotationFixture()
  {
    create2LevetDbNoBTerms();
    block_ = db_->getChip()->getBlock();
    block_->setDieArea(odb::Rect(0, 0, 4000, 4000));
    block_->findInst("i1")->setOrigin(200, 200);
    block_->findInst("i1")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    block_->findInst("i2")->setOrigin(200, 3200);
    block_->findInst("i2")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    block_->findInst("i3")->setOrigin(3200, 1800);
    block_->findInst("i3")->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  }

  odb::dbBlock* block_ = nullptr;
};

TEST_F(PhysicalBackAnnotationFixture, AnnotatesFromFusionStoreAndScoresCutCost)
{
  ord::fusion::FusionStore store(block_);
  ord::fusion::CongestionGrid::Config cfg;
  cfg.nx = 4;
  cfg.ny = 4;
  cfg.tile_wire_capacity = 0.25;
  ord::fusion::CongestionGrid grid(&store, cfg);

  Graph g;
  Bundle in_a = g.add<Input>("n1", 1);
  Bundle in_b = g.add<Input>("n2", 1);
  Bundle mid = g.add<And>(in_a, in_b);
  g.add<Name>("n5", mid);
  g.add<Output>("n7", mid);

  PhysicalContext pctx;
  const uint32_t count = pctx.annotateFromFusionStore(
      g, store, &grid, /*wire_cap_per_dbu=*/1e-17f, /*wire_res_per_dbu=*/1e-3f);
  EXPECT_GE(count, 1u);
  ASSERT_TRUE(pctx.hasAnnotation(mid[0]));

  const PhysicalNetAnnotation& ann = pctx.annotation(mid[0]);
  // n5 connects i1 (200, 200) and i3 (3200, 1800) -> HPWL = 4600 DBU.
  EXPECT_EQ(ann.bbox_hpwl, 4600);
  EXPECT_GT(ann.est_wire_cap, 0.0f);
  EXPECT_GT(ann.est_wire_delay, 0.0f);
  EXPECT_GT(ann.local_congestion, 0.0f);

  // Set tight required time and high congestion to verify physical cut cost
  // rewards faster/compact implementations over slow fragmented ones.
  pctx.mutableAnnotation(mid[0]).required_time = 0.5f;
  pctx.mutableAnnotation(mid[0]).local_congestion = 1.6f;

  PhysicalCostParams params;
  const PhysicalCutEval compact_fast
      = pctx.computePhysicalCutCost(mid[0],
                                    /*cell_area=*/2.0f,
                                    0.1f,
                                    /*cell_pin_count=*/3u,
                                    /*gate_delay=*/0.2f,
                                    /*max_leaf_arrival=*/0.1f,
                                    params);
  const PhysicalCutEval slow_many_pins
      = pctx.computePhysicalCutCost(mid[0],
                                    /*cell_area=*/2.0f,
                                    0.1f,
                                    /*cell_pin_count=*/6u,
                                    /*gate_delay=*/0.8f,
                                    /*max_leaf_arrival=*/0.1f,
                                    params);
  EXPECT_LT(compact_fast.total_cost, slow_many_pins.total_cost);
}

}  // namespace
}  // namespace syn
