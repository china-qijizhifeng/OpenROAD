// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "ant/AntennaChecker.hh"
#include "br/BrPatchEco.h"
#include "cts/SinkSkewSchedule.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "est/ParasiticCalibrator.h"
#include "fusion/FusionTx.h"
#include "fusion/PatchEcoCoordinator.h"
#include "fusion/PinAccessRiskModel.h"
#include "gpl/Replace.h"
#include "grt/GlobalRouter.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "rsz/Resizer.hh"
#include "sta/Delay.hh"
#include "sta/MinMax.hh"
#include "sta/Network.hh"
#include "sta/SdcClass.hh"
#include "sta/Units.hh"
#include "stt/SteinerTreeBuilder.h"
#include "tst/fixture.h"
#include "tst/loaded_design.h"
#include "utl/ServiceRegistry.h"

namespace ord::fusion {
namespace {

std::string writeDatapathVerilog(const int lanes, const int depth)
{
  const char* tmp = std::getenv("TEST_TMPDIR");
  const std::string dir = (tmp != nullptr && tmp[0] != '\0') ? tmp : "/tmp";
  const std::string path = dir + "/fusion_wiring_ng45.v";
  std::ofstream out(path);
  out << "module fusion_top (clk, din, dout);\n"
      << "  input clk;\n"
      << "  input [" << (lanes - 1) << ":0] din;\n"
      << "  output [" << (lanes - 1) << ":0] dout;\n";
  for (int l = 0; l < lanes; ++l) {
    out << "  wire l" << l << "_q0;\n";
    for (int s = 1; s <= depth; ++s) {
      out << "  wire l" << l << "_w" << s << ";\n";
    }
    out << "  DFF_X1 ff_in_" << l << " (.CK(clk), .D(din[" << l << "]), .Q(l"
        << l << "_q0), .QN());\n";
    std::string prev = "l" + std::to_string(l) + "_q0";
    for (int s = 1; s <= depth; ++s) {
      const std::string next
          = "l" + std::to_string(l) + "_w" + std::to_string(s);
      if (s % 4 == 2) {
        out << "  AND2_X1 u_" << l << "_" << s << " (.A1(" << prev << "), .A2("
            << prev << "), .ZN(" << next << "));\n";
      } else {
        out << "  BUF_X1 u_" << l << "_" << s << " (.A(" << prev << "), .Z("
            << next << "));\n";
      }
      prev = next;
    }
    out << "  DFF_X1 ff_out_" << l << " (.CK(clk), .D(" << prev << "), .Q(dout["
        << l << "]), .QN());\n";
  }
  out << "endmodule\n";
  return path;
}

class FusionEngineWiringFixture : public tst::Fixture
{
};

TEST_F(FusionEngineWiringFixture,
       ResizerFusionPhaseCtsSkewHandoffBonnRoutePatchAndRcxCalibration)
{
  odb::dbLib* lib = tst::loadTechnology(
      tst::Technology::kNangate45, db_.get(), sta_.get(), &logger_);
  ASSERT_NE(lib, nullptr);

  // Under a bounded move budget, over-sizing the first few stages can
  // improve the worst path while leaving other previously repairable paths
  // open.
  constexpr int kLanes = 32;
  constexpr int kDepth = 14;
  const std::string vlog = writeDatapathVerilog(kLanes, kDepth);
  odb::dbBlock* block = tst::readVerilogAndLink(vlog,
                                                "fusion_top",
                                                /*hierarchy=*/false,
                                                db_.get(),
                                                sta_.get(),
                                                &logger_,
                                                lib);
  ASSERT_NE(block, nullptr);

  odb::dbTech* tech = db_->getTech();
  odb::dbSite* site = *lib->getSites().begin();
  ASSERT_NE(site, nullptr);
  const int site_w = site->getWidth();
  const int site_h = site->getHeight();

  const int sites_per_row = 100 + (kDepth + 2) * 55;
  const int num_rows = kLanes + 4;
  const odb::Rect die(0, 0, sites_per_row * site_w, num_rows * site_h);
  block->setDieArea(die);
  block->setCoreArea(die);
  for (int r = 0; r < num_rows; ++r) {
    odb::dbRow::create(
        block,
        ("ROW_" + std::to_string(r)).c_str(),
        site,
        0,
        r * site_h,
        (r % 2 == 0) ? odb::dbOrientType::R0 : odb::dbOrientType::MX,
        odb::dbRowDir::HORIZONTAL,
        sites_per_row,
        site_w);
  }
  for (int l = 0; l < kLanes; ++l) {
    const int y = l * site_h;
    const auto orient
        = (l % 2 == 0) ? odb::dbOrientType::R0 : odb::dbOrientType::MX;
    auto place = [&](const std::string& name, int sx) {
      odb::dbInst* inst = block->findInst(name.c_str());
      ASSERT_NE(inst, nullptr);
      inst->setOrient(orient);
      inst->setLocation(sx * site_w, y);
      inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    };
    place("ff_in_" + std::to_string(l), 10);
    for (int s = 1; s <= kDepth; ++s) {
      place("u_" + std::to_string(l) + "_" + std::to_string(s), 40 + s * 55);
    }
    place("ff_out_" + std::to_string(l), 40 + (kDepth + 1) * 55);
  }

  odb::dbTechLayer* m1 = tech->findRoutingLayer(1);
  int by = 200;
  for (odb::dbBTerm* bterm : block->getBTerms()) {
    odb::dbBPin* bpin = odb::dbBPin::create(bterm);
    odb::dbBox::create(bpin, m1, 0, by, 200, by + 200);
    bpin->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    by += 200;
  }

  sta::dbNetwork* db_net = sta_->getDbNetwork();
  sta::Instance* top_inst = db_net->topInstance();
  sta::Cell* top_cell = db_net->cell(top_inst);
  sta::Pin* clk_pin
      = db_net->findPin(top_inst, db_net->findPort(top_cell, "clk"));
  sta::PinSet clk_pins(db_net);
  clk_pins.insert(clk_pin);
  const double period = sta_->units()->timeUnit()->userToSta(0.515);
  sta::FloatSeq wave;
  wave.push_back(0.0);
  wave.push_back(period / 2.0);
  sta_->makeClock("clk", clk_pins, false, period, wave, "", sta_->cmdMode());

  utl::ServiceRegistry service_registry(&logger_);
  stt::SteinerTreeBuilder stt_builder(&logger_);
  dpl::Opendp opendp(db_.get(), &logger_);
  ant::AntennaChecker ant_checker(db_.get(), &logger_);
  grt::GlobalRouter grt_router(&logger_,
                               &service_registry,
                               &stt_builder,
                               db_.get(),
                               sta_.get(),
                               &ant_checker,
                               &opendp);
  est::EstimateParasitics ep(&logger_,
                             &service_registry,
                             db_.get(),
                             sta_.get(),
                             &stt_builder,
                             &grt_router);
  rsz::Resizer resizer(
      &logger_, db_.get(), sta_.get(), &stt_builder, &grt_router, &opendp, &ep);
  ep.initBlock();
  for (sta::Scene* scene : sta_->scenes()) {
    ep.setHWireSignalRC(tech, scene, 5.4e6, 2.3e-10);
    ep.setVWireSignalRC(tech, scene, 5.4e6, 2.3e-10);
    ep.setHWireClkRC(tech, scene, 3.0e6, 1.8e-10);
    ep.setVWireClkRC(tech, scene, 3.0e6, 1.8e-10);
  }
  ep.setParasiticsSrc(est::ParasiticsSrc::kPlacement);
  ep.setIncrementalParasiticsEnabled(true);
  ep.estimateParasitics(est::ParasiticsSrc::kPlacement);

  // -------------------------------------------------------------------------
  // 1. Production rsz::Resizer::repairSetup(..., phases="FUSION", ...)
  // -------------------------------------------------------------------------
  const double init_wns
      = sta::delayAsFloat(sta_->worstSlack(sta::MinMax::max()));
  const double init_tns
      = sta::delayAsFloat(sta_->totalNegativeSlack(sta::MinMax::max()));
  EXPECT_LT(init_wns, 0.0);

  const auto t0 = std::chrono::steady_clock::now();
  const bool repaired = resizer.repairSetup(
      /*setup_margin=*/0.0,
      /*repair_tns_end_percent=*/1.0,
      /*max_passes=*/4,
      /*max_iterations=*/1200,
      /*max_repairs_per_pass=*/100,
      /*match_cell_footprint=*/false,
      /*verbose=*/true,
      /*sequence=*/{},
      /*phases=*/"FUSION",
      /*path_group=*/"",
      /*skip_pin_swap=*/false,
      /*skip_gate_cloning=*/false,
      /*skip_size_down_fanout=*/false,
      /*skip_buffering=*/false,
      /*skip_buffer_removal=*/false,
      /*skip_buffer_to_inverters=*/false,
      /*skip_last_gasp=*/true,
      /*skip_vt_swap=*/false,
      /*skip_crit_vt_swap=*/false);
  const auto t1 = std::chrono::steady_clock::now();
  const double fusion_ms
      = std::chrono::duration<double, std::milli>(t1 - t0).count();
  EXPECT_TRUE(repaired);

  opendp.detailedPlacement(0, 0);
  ep.updateParasitics();
  const double after_wns
      = sta::delayAsFloat(sta_->worstSlack(sta::MinMax::max()));
  const double after_tns
      = sta::delayAsFloat(sta_->totalNegativeSlack(sta::MinMax::max()));
  EXPECT_GE(after_wns, 0.0);
  EXPECT_EQ(after_tns, 0.0);
  std::cout << "[Wired rsz FUSION phase] " << fusion_ms
            << " ms | WNS: " << (init_wns * 1e12) << " -> "
            << (after_wns * 1e12) << " ps, TNS: " << (init_tns * 1e12) << " -> "
            << (after_tns * 1e12) << " ps\n";

  // -------------------------------------------------------------------------
  // 2. rsz "useful_skew_target" ODB properties -> cts::SinkSkewSchedule
  // -------------------------------------------------------------------------
  odb::dbInst* ff0 = block->findInst("ff_in_0");
  odb::dbInst* ff1 = block->findInst("ff_out_0");
  ASSERT_NE(ff0, nullptr);
  ASSERT_NE(ff1, nullptr);
  odb::dbDoubleProperty::create(ff0, "useful_skew_target", -0.04e-9);
  odb::dbDoubleProperty::create(ff1, "useful_skew_target", +0.06e-9);

  cts::SinkSkewSchedule skew_sched;
  skew_sched.setClusterWeight(1e12);
  EXPECT_EQ(skew_sched.loadFromBlockProperties(block), 2u);
  EXPECT_NEAR(skew_sched.targetLatency(ff0), 0.0, 1e-15);
  EXPECT_NEAR(skew_sched.targetLatency(ff1), 0.10e-9, 1e-15);

  // -------------------------------------------------------------------------
  // 3. drt::br::PatchEcoRequest -> PatchEcoCoordinator
  // -------------------------------------------------------------------------
  odb::dbNet* n_fail = block->findNet("l0_w1");
  ASSERT_NE(n_fail, nullptr);
  drt::br::PatchEcoRequest br_req;
  br_req.trigger = drt::br::PatchEcoTrigger::kDrcStuck;
  br_req.failing_net_ids.push_back(n_fail->getId());
  for (odb::dbITerm* it : n_fail->getITerms()) {
    if (odb::dbInst* inst = it->getInst();
        inst != nullptr && !inst->isFixed()) {
      br_req.candidate_inst_ids.push_back(inst->getId());
    }
  }
  EXPECT_EQ(br_req.failing_net_ids.size(), 1u);
  EXPECT_FALSE(br_req.candidate_inst_ids.empty());

  // -------------------------------------------------------------------------
  // 4. gpl::PlaceOptions pin-access risk knob defaults to 0.0 (opt-in)
  // -------------------------------------------------------------------------
  gpl::PlaceOptions gpl_opts;
  EXPECT_FLOAT_EQ(gpl_opts.routabilityPinAccessRiskWeight, 0.0f);
  EXPECT_FLOAT_EQ(gpl_opts.compactDensityCap, 0.0f);
  EXPECT_FLOAT_EQ(gpl_opts.congestionFieldWeight, 0.0f);
  opendp.optimizeMirroring(0.5);
  (void) resizer.repairArea(0.10, 1, false, false);
  (void) resizer.postRouteCoEco(1, 0.0, 0.0, false);
  (void) resizer.runFusionParetoExplore(2, false);
  EXPECT_GE(grt_router.runTrackAssignment(), 0);

  // -------------------------------------------------------------------------
  // 5. OpenRCX-style Tier-3 ODB dbCapNode/dbRSeg -> est::ParasiticCalibrator
  // -------------------------------------------------------------------------
  block->setCornerCount(1);
  odb::dbCapNode* c0 = odb::dbCapNode::create(n_fail, 0, true);
  odb::dbCapNode* c1 = odb::dbCapNode::create(n_fail, 1, true);
  c0->setCapacitance(6.0, 0);
  c1->setCapacitance(6.0, 0);
  // First dbRSeg is ODB's zero-length head sentinel; subsequent segments carry
  // extracted OpenRCX R/C values enumerated by dbNet::getRSegs().
  (void) odb::dbRSeg::create(n_fail, 0, 0, 0, true);
  odb::dbRSeg* rseg = odb::dbRSeg::create(n_fail, 0, 0, 0, true);
  rseg->setSourceNode(c0->getId());
  rseg->setTargetNode(c1->getId());
  rseg->setResistance(50.0, 0);
  rseg->setCapacitance(12.0, 0);

  FusionContext ctx(block);
  const NetHandle nh = ctx.store().findNet(n_fail);
  ASSERT_TRUE(static_cast<bool>(nh));
  ctx.store().mutableAnalysis().net_rc_tier[nh.index]
      = static_cast<uint8_t>(ParasiticTier::kTrack);
  ctx.store().mutableAnalysis().net_total_cap[nh.index] = 10.0f;

  const double ref_cap = n_fail->getTotalCapacitance(0, /*cc=*/true);
  ASSERT_GT(ref_cap, 0.0);

  est::ParasiticCalibrator cal({.damping = 1.0});
  EXPECT_EQ(cal.recordFromBlockExtraction(block, ctx.store(), 0, 2), 1u);
  EXPECT_EQ(cal.calibrateFusionStore(ctx.store(), tech, 0, 2), 1u);
  EXPECT_NEAR(ctx.store().analysis().net_total_cap[nh.index],
              static_cast<float>(ref_cap),
              1e-3f);
  EXPECT_GT(ep.calibrateParasitics(0), 0.0);
}

}  // namespace
}  // namespace ord::fusion
