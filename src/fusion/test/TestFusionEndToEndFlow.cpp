// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "br/BrIncrementalCore.h"
#include "br/BrPatchEco.h"
#include "cts/SinkSkewSchedule.h"
#include "dpl/Opendp.h"
#include "est/ParasiticCalibrator.h"
#include "fusion/CheckpointManager.h"
#include "fusion/ComputeBackend.h"
#include "fusion/CongestionGrid.h"
#include "fusion/FusionTx.h"
#include "fusion/ParetoExplorer.h"
#include "fusion/PatchEcoCoordinator.h"
#include "fusion/PinAccessRiskModel.h"
#include "fusion/SurrogateModel.h"
#include "fusion/TrackAssigner.h"
#include "fusion/UnifiedMoveEvaluator.h"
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

namespace ord::fusion {
namespace {

class FusionEndToEndFixture : public odb::SimpleDbFixture
{
 protected:
  FusionEndToEndFixture()
  {
    createSimpleDB();
    block_ = db_->getChip()->getBlock();
    lib_ = db_->findLib("lib1");
    tech_ = db_->getTech();

    site_ = odb::dbSite::create(lib_, "core_site");
    site_->setWidth(1000);
    site_->setHeight(1000);
    site_->setClass(odb::dbSiteClass::CORE);

    auto make_master = [&](const char* name, int width) {
      odb::dbMaster* m = odb::dbMaster::create(lib_, name);
      m->setWidth(width);
      m->setHeight(1000);
      m->setType(odb::dbMasterType::CORE);
      m->setSite(site_);
      auto* ma = odb::dbMTerm::create(
          m, "a", odb::dbIoType::INPUT, odb::dbSigType::SIGNAL);
      auto* my = odb::dbMTerm::create(
          m, "y", odb::dbIoType::OUTPUT, odb::dbSigType::SIGNAL);
      if (auto* layer = tech_->findLayer("L1")) {
        auto* pa = odb::dbMPin::create(ma);
        odb::dbBox::create(pa, layer, 100, 400, 200, 600);
        auto* py = odb::dbMPin::create(my);
        odb::dbBox::create(py, layer, width - 200, 400, width - 100, 600);
      }
      m->setFrozen();
      return m;
    };

    m_x1_ = make_master("cell_x1", 1000);
    m_x2_ = make_master("cell_x2", 2000);

    const odb::Rect area(0, 0, 12000, 4000);
    block_->setDieArea(area);
    block_->setCoreArea(area);
    for (int r = 0; r < 4; ++r) {
      odb::dbRow::create(block_,
                         ("row_" + std::to_string(r)).c_str(),
                         site_,
                         0,
                         r * 1000,
                         odb::dbOrientType::R0,
                         odb::dbRowDir::HORIZONTAL,
                         12,
                         1000);
    }
  }

  odb::dbBlock* block_ = nullptr;
  odb::dbLib* lib_ = nullptr;
  odb::dbTech* tech_ = nullptr;
  odb::dbSite* site_ = nullptr;
  odb::dbMaster* m_x1_ = nullptr;
  odb::dbMaster* m_x2_ = nullptr;
};

TEST_F(FusionEndToEndFixture, RunsCompleteFourPhaseFusionArchitecturePipeline)
{
  // -------------------------------------------------------------------------
  // 1. Build live design in ODB + attach Phase 1 FusionContext (FusionStore +
  //    dbDeltaBus) and Phase 2 CongestionGrid.
  // -------------------------------------------------------------------------
  odb::dbInst* u0 = odb::dbInst::create(block_, m_x1_, "u0");
  odb::dbInst* u1 = odb::dbInst::create(block_, m_x1_, "u1");
  odb::dbInst* u2 = odb::dbInst::create(block_, m_x1_, "u2");
  odb::dbInst* u3 = odb::dbInst::create(block_, m_x1_, "u3");
  odb::dbNet* n0 = odb::dbNet::create(block_, "dp_bus[0]");
  odb::dbNet* n1 = odb::dbNet::create(block_, "dp_bus[1]");
  odb::dbNet* n2 = odb::dbNet::create(block_, "crit_out");

  u0->findITerm("y")->connect(n0);
  u1->findITerm("a")->connect(n0);
  u1->findITerm("y")->connect(n1);
  u2->findITerm("a")->connect(n1);
  u2->findITerm("y")->connect(n2);
  u3->findITerm("a")->connect(n2);

  // Place u1 and u2 adjacent to create a deliberate boundary pin-access risk.
  u0->setOrigin(1000, 1000);
  u0->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u1->setOrigin(2000, 1000);
  u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u2->setOrigin(3000, 1000);
  u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  u3->setOrigin(8000, 1000);
  u3->setPlacementStatus(odb::dbPlacementStatus::PLACED);

  FusionContext ctx(block_);
  CongestionGrid::Config gcfg;
  gcfg.nx = 6;
  gcfg.ny = 2;
  gcfg.tile_wire_capacity = 1.0;
  gcfg.max_pins_per_tile = 4.0;
  CongestionGrid grid(&ctx.store(), gcfg);
  ctx.deltaBus().addSubscriber(&grid);

  // -------------------------------------------------------------------------
  // 2. Phase 2A: Physically-aware synthesis context over syn::Graph.
  // -------------------------------------------------------------------------
  syn::Graph syn_graph;
  syn::Bundle in0 = syn_graph.add<syn::Input>("dp_bus[0]", 1);
  syn::Bundle in1 = syn_graph.add<syn::Input>("dp_bus[1]", 1);
  syn::Bundle wide_a = syn_graph.add<syn::Input>("wide_a", 4);
  syn::Bundle wide_b = syn_graph.add<syn::Input>("wide_b", 4);
  syn::Bundle sum = syn_graph.add<syn::Adc>(wide_a, wide_b, syn::Net::zero());
  syn_graph.add<syn::Output>("crit_out", in0);
  syn_graph.add<syn::Output>("dp_sum", sum);
  (void) in1;

  syn::PhysicalContext phys_ctx;
  const syn::DatapathTagSummary dp_summary
      = phys_ctx.tagDatapathSlices(syn_graph);
  EXPECT_GE(dp_summary.num_groups, 1u);
  EXPECT_GE(dp_summary.num_tagged_nets, 4u);
  const uint32_t annotated_nets
      = phys_ctx.annotateFromFusionStore(syn_graph, ctx.store(), &grid);
  EXPECT_GE(annotated_nets, 2u);

  // -------------------------------------------------------------------------
  // 3. Phase 2B + 3A: UnifiedMoveEvaluator with on-the-fly dpl legalization,
  //    CongestionGrid, and PinAccessRiskModel.
  // -------------------------------------------------------------------------
  dpl::Opendp opendp(db_.get(), &logger_);
  auto legalizer = [&](const std::vector<odb::dbInst*>& insts) -> int64_t {
    return opendp.legalizeLocalWindow(insts).total_displacement;
  };
  PinAccessRiskModel::Config pa_cfg;
  pa_cfg.nx = 6;
  pa_cfg.ny = 2;
  pa_cfg.min_pin_pitch_dbu = 500;
  PinAccessRiskModel pa_model(pa_cfg);

  auto timing_probe = [&](MoveMetrics& m) {
    m.wns = (u0->getMaster() == m_x2_) ? -1.5 : -5.0;
    m.tns = m.wns * 2.0;
  };
  UnifiedMoveEvaluator move_eval(
      ctx, &grid, legalizer, timing_probe, &pa_model);
  UnifiedCostWeights weights;
  weights.alpha_tns = 1.0;
  weights.beta_wns = 2.0;
  weights.lambda_pa = 2.0;
  const MoveEvalResult move_res = move_eval.evaluateAndApply(
      [&]() {
        u0->swapMaster(m_x2_);
        return true;
      },
      weights);
  EXPECT_TRUE(move_res.accepted);
  EXPECT_EQ(u0->getMaster(), m_x2_);

  // -------------------------------------------------------------------------
  // 4. Phase 2C: Useful-skew CTS sink schedule.
  // -------------------------------------------------------------------------
  cts::SinkSkewSchedule skew_sched;
  skew_sched.setClusterWeight(1e12);
  skew_sched.setTargetLatencyById(u0->getId(), -0.1e-9);
  skew_sched.setTargetLatencyById(u3->getId(), 0.3e-9);
  skew_sched.normalizeOneSided();
  EXPECT_GT(skew_sched.skewPenalty(skew_sched.targetLatencyById(u0->getId()),
                                   skew_sched.targetLatencyById(u3->getId())),
            0.0);

  // -------------------------------------------------------------------------
  // 5. Phase 3B + 3D: SI TrackAssigner -> FusionStore Tier-2 -> Calibrator +
  //    in-loop SI delta-delay.
  // -------------------------------------------------------------------------
  TrackPanelConfig ta_cfg;
  ta_cfg.num_tracks = 8;
  ta_cfg.si_coupling_weight = 400.0;
  TrackAssigner assigner(ta_cfg);
  const TrackAssignResult ta_res = assigner.assignPanel({
      {.segment_id = 1,
       .net_db_id = n0->getId(),
       .layer = 2,
       .start = 1000,
       .end = 3000,
       .preferred_track = 2,
       .timing_window_earliest = 0.5,
       .timing_window_latest = 1.5,
       .criticality = 0.9},
      {.segment_id = 2,
       .net_db_id = n2->getId(),
       .layer = 2,
       .start = 1000,
       .end = 8000,
       .preferred_track = 2,
       .timing_window_earliest = 0.6,
       .timing_window_latest = 1.6,
       .criticality = 0.95},
  });
  EXPECT_EQ(ta_res.overflow_count, 0u);
  EXPECT_EQ(TrackAssigner::annotateFusionStore(ctx.store(), ta_res), 2u);

  est::ParasiticCalibrator calibrator({.damping = 1.0});
  est::CalibrationKey cal_key;
  cal_key.tech = tech_;
  cal_key.corner_idx = 0;
  cal_key.layer_idx = 2;
  cal_key.fanout_bucket = est::ParasiticCalibrator::fanoutBucket(1);
  cal_key.source_tier = ParasiticTier::kTrack;
  calibrator.recordSample({.key = cal_key,
                           .predicted_r = 10.0,
                           .predicted_c = 10.0,
                           .reference_r = 11.0,
                           .reference_c = 10.5});
  EXPECT_GE(calibrator.calibrateFusionStore(ctx.store(), tech_, 0, 2), 1u);

  const est::SiDelayResult si_delta
      = est::ParasiticCalibrator::estimateSiDeltaDelay(
          {.victim_driver_res = 150.0,
           .victim_window_earliest = 0.5,
           .victim_window_latest = 1.5,
           .window_margin = 0.0,
           .aggressors = {{.coupling_cap = 0.04,
                           .aggressor_slew = 0.1,
                           .window_earliest = 0.6,
                           .window_latest = 1.6}}});
  EXPECT_GT(si_delta.worst_setup_delta_delay, 0.0);

  // -------------------------------------------------------------------------
  // 6. Phase 3C: Patch Co-ECO resolving local pin-access conflict.
  // -------------------------------------------------------------------------
  u1->setLocation(1000, 2000);
  u2->setLocation(2000, 2000);
  u1->findITerm("y")->connect(n0);
  u2->findITerm("a")->connect(n2);
  (void) ctx.deltaBus().flush();

  auto dr_oracle = [&]() -> PatchDrOutcome {
    const auto s = pa_model.analyze(ctx.store());
    return PatchDrOutcome{.drc_count = s.total_conflict_pairs,
                          .timing_cost = 0.0,
                          .routable = true};
  };
  PatchEcoCoordinator patch_eco(ctx, legalizer, dr_oracle);
  PatchEcoSpec patch_spec;
  patch_spec.candidate_inst_ids = {u2->getId()};
  const PatchEcoResult eco_res = patch_eco.resolvePatch(patch_spec);
  EXPECT_TRUE(eco_res.improved);
  EXPECT_EQ(eco_res.final_drc, 0u);

  // -------------------------------------------------------------------------
  // 7. Phase 4: ComputeBackend (1T == NT), FastPhysicalSurrogate,
  //    CheckpointManager (CoW), and Multi-Fidelity ParetoExplorer + JSON.
  // -------------------------------------------------------------------------
  ComputeBackend backend_1t(BackendKind::kCpuScalar, 1);
  ComputeBackend backend_4t(BackendKind::kCpuSimd, 4);
  FastPhysicalSurrogate surrogate;
  CheckpointManager ckpt(ctx);

  const std::vector<RecipeKnobSet> recipes = {
      {.recipe_id = "balanced", .timing_weight = 1.0, .congestion_weight = 1.0},
      {.recipe_id = "timing_turbo",
       .timing_weight = 3.0,
       .congestion_weight = 0.5},
      {.recipe_id = "cong_safe",
       .timing_weight = 0.8,
       .congestion_weight = 2.5},
      {.recipe_id = "low_power",
       .timing_weight = 0.5,
       .congestion_weight = 1.0},
  };

  auto stage_eval = [&](const RecipeKnobSet& r,
                        const uint32_t stage) -> std::pair<PpaMetrics, double> {
    // Apply deterministic recipe-specific placement shift.
    const int32_t target_x = 4000
                             + static_cast<int32_t>(r.congestion_weight * 1000)
                             + static_cast<int32_t>(stage * 500);
    u3->setLocation(std::min(10000, target_x), 1000);
    (void) ctx.deltaBus().flush();

    pa_model.analyze(ctx.store());
    const SurrogatePrediction pred
        = surrogate.predictFromState(ctx.store(), grid, &pa_model);

    // Verify 1T == NT deterministic score aggregation over tile DRC risks.
    const double sum_1t = backend_1t.deterministicSum(
        pred.tile_drc_prob.size(),
        [&](const size_t i) { return pred.tile_drc_prob[i]; },
        4);
    const double sum_4t = backend_4t.deterministicSum(
        pred.tile_drc_prob.size(),
        [&](const size_t i) { return pred.tile_drc_prob[i]; },
        4);
    EXPECT_TRUE(
        ComputeBackend::compareVectors({sum_1t}, {sum_4t}, 0.0).bit_exact);

    PpaMetrics m;
    m.wns = -3.0 + 0.7 * r.timing_weight + 0.2 * stage;
    m.tns = m.wns * 3.0;
    m.power = 10.0 + 1.2 * r.timing_weight;
    m.area = 50.0 + 0.5 * r.timing_weight;
    m.drc_count = (r.congestion_weight < 0.7) ? 2u : 0u;
    m.surrogate_drc_risk = pred.max_drc_prob;

    const double scalar
        = -m.wns * 2.0 + m.power * 0.2 + m.drc_count * 10.0 + sum_4t;
    return {m, scalar};
  };

  ParetoExplorer::SearchConfig scfg;
  scfg.num_stages = 3;
  scfg.halving_ratio = 0.5;
  const ParetoExplorer::SearchResult search
      = ParetoExplorer::runMultiFidelitySearch(ckpt, recipes, stage_eval, scfg);

  EXPECT_FALSE(search.best_recipe_id.empty());
  EXPECT_FALSE(search.pareto_indices.empty());
  // 4 recipes -> 2 -> 1 => 4 + 2 + 1 = 7 telemetry records.
  EXPECT_EQ(search.telemetry.size(), 7u);
  const std::string json = search.telemetryJson();
  EXPECT_NE(json.find("\"best_recipe_id\""), std::string::npos);
  EXPECT_NE(json.find("\"records\":["), std::string::npos);

  // Final state after restoring winning CoW checkpoint must be 100% consistent.
  std::string err;
  EXPECT_TRUE(ctx.store().validateConsistency(&err)) << err;
  EXPECT_TRUE(grid.validateConsistency(1e-6, &err)) << err;

  ctx.deltaBus().removeSubscriber(&grid);
}

}  // namespace
}  // namespace ord::fusion

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
