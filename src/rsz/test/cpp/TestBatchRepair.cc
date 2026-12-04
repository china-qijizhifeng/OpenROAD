// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026-2026, The OpenROAD Authors

// Unit tests for batched RepairHold, batched RecoverPower, level-batched
// RepairDesign, and precomputed resizeWorstSlackNets ordering.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/defin.h"
#include "rsz/Resizer.hh"
#include "sta/Clock.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/NetworkClass.hh"
#include "sta/Sdc.hh"
#include "sta/Units.hh"
#include "tst/IntegratedFixture.h"

namespace rsz {

class BatchRepairTest : public tst::IntegratedFixture
{
 protected:
  BatchRepairTest()
      : tst::IntegratedFixture(tst::IntegratedFixture::Technology::kNangate45,
                               "_main/src/rsz/test/")
  {
  }

  void loadGcdWithClock(const double period_ns)
  {
    odb::dbChip* chip = odb::dbChip::create(db_.get(), db_->getTech());
    odb::defin def_reader(db_.get(), &logger_, odb::defin::DEFAULT);
    std::vector<odb::dbLib*> search_libs;
    for (odb::dbLib* lib : db_->getLibs()) {
      search_libs.push_back(lib);
    }
    def_reader.readChip(
        search_libs,
        getFilePath("_main/src/rsz/test/gcd_nangate45_placed.def").c_str(),
        chip);
    block_ = db_->getChip()->getBlock();
    sta_->postReadDef(block_);

    sta::Cell* top_cell = db_network_->cell(db_network_->topInstance());
    ASSERT_NE(top_cell, nullptr);
    sta::Port* clk_port = db_network_->findPort(top_cell, "clk");
    ASSERT_NE(clk_port, nullptr);
    sta::Pin* clk_pin
        = db_network_->findPin(db_network_->topInstance(), clk_port);
    sta::PinSet clk_pins(db_network_);
    clk_pins.insert(clk_pin);

    const double period = sta_->units()->timeUnit()->userToSta(period_ns);
    sta::FloatSeq waveform;
    waveform.push_back(0);
    waveform.push_back(period / 2.0);
    sta_->makeClock("clk",
                    clk_pins,
                    /*add_to_pins=*/false,
                    period,
                    waveform,
                    /*comment=*/"",
                    sta_->cmdMode());

    sta_->ensureGraph();
    sta_->ensureLevelized();
    resizer_.initBlock();
    ep_.setHWireSignalRC(db_->getTech(), sta_->cmdScene(), 1.0e3, 1.0e-12);
    ep_.setVWireSignalRC(db_->getTech(), sta_->cmdScene(), 1.0e3, 1.0e-12);
    ep_.estimateWireParasitics();
  }

  // Create a synthetic N-lane reg-to-reg design with N independent short paths
  // so hold repair exercises the batched endpoint chunk path (>= 64 endpoints).
  void buildIndependentHoldLanes(const int num_lanes, const double period_ns)
  {
    odb::dbChip* chip = odb::dbChip::create(db_.get(), db_->getTech());
    block_ = odb::dbBlock::create(chip, "hold_lanes");
    block_->setDefUnits(2000);
    block_->setDieArea(odb::Rect(0, 0, 200000, 200000));

    odb::dbMaster* dff_master = db_->findMaster("DFF_X1");
    ASSERT_NE(dff_master, nullptr);

    odb::dbNet* clk_net = odb::dbNet::create(block_, "clk");
    odb::dbBTerm* clk_bterm = odb::dbBTerm::create(clk_net, "clk");
    clk_bterm->setIoType(odb::dbIoType::INPUT);

    for (int i = 0; i < num_lanes; ++i) {
      const std::string src_name = "src_" + std::to_string(i);
      const std::string dst_name = "dst_" + std::to_string(i);
      const std::string d_in_name = "in_" + std::to_string(i);
      const std::string q_mid_name = "mid_" + std::to_string(i);
      const std::string q_out_name = "out_" + std::to_string(i);

      odb::dbInst* src
          = odb::dbInst::create(block_, dff_master, src_name.c_str());
      odb::dbInst* dst
          = odb::dbInst::create(block_, dff_master, dst_name.c_str());
      const int x = 2000 + (i % 16) * 8000;
      const int y = 2000 + (i / 16) * 8000;
      src->setLocation(x, y);
      src->setPlacementStatus(odb::dbPlacementStatus::PLACED);
      dst->setLocation(x + 2000, y);
      dst->setPlacementStatus(odb::dbPlacementStatus::PLACED);

      odb::dbNet* in_net = odb::dbNet::create(block_, d_in_name.c_str());
      odb::dbBTerm* in_bterm = odb::dbBTerm::create(in_net, d_in_name.c_str());
      in_bterm->setIoType(odb::dbIoType::INPUT);

      odb::dbNet* mid_net = odb::dbNet::create(block_, q_mid_name.c_str());
      odb::dbNet* out_net = odb::dbNet::create(block_, q_out_name.c_str());
      odb::dbBTerm* out_bterm
          = odb::dbBTerm::create(out_net, q_out_name.c_str());
      out_bterm->setIoType(odb::dbIoType::OUTPUT);

      src->findITerm("CK")->connect(clk_net);
      src->findITerm("D")->connect(in_net);
      src->findITerm("Q")->connect(mid_net);

      dst->findITerm("CK")->connect(clk_net);
      dst->findITerm("D")->connect(mid_net);
      dst->findITerm("Q")->connect(out_net);
    }

    sta_->postReadDef(block_);

    sta::Cell* top_cell = db_network_->cell(db_network_->topInstance());
    ASSERT_NE(top_cell, nullptr);
    sta::Port* clk_port = db_network_->findPort(top_cell, "clk");
    ASSERT_NE(clk_port, nullptr);
    sta::Pin* clk_pin
        = db_network_->findPin(db_network_->topInstance(), clk_port);
    sta::PinSet clk_pins(db_network_);
    clk_pins.insert(clk_pin);

    const double period = sta_->units()->timeUnit()->userToSta(period_ns);
    sta::FloatSeq waveform;
    waveform.push_back(0);
    waveform.push_back(period / 2.0);
    sta_->makeClock("clk",
                    clk_pins,
                    /*add_to_pins=*/false,
                    period,
                    waveform,
                    /*comment=*/"",
                    sta_->cmdMode());

    sta_->ensureGraph();
    sta_->ensureLevelized();
    resizer_.initBlock();
    ep_.setHWireSignalRC(db_->getTech(), sta_->cmdScene(), 1.0e3, 1.0e-12);
    ep_.setVWireSignalRC(db_->getTech(), sta_->cmdScene(), 1.0e3, 1.0e-12);
    ep_.estimateWireParasitics();
  }

  int bufferInstCount() const
  {
    int count = 0;
    for (odb::dbInst* inst : block_->getInsts()) {
      sta::LibertyCell* cell
          = db_network_->libertyCell(db_network_->dbToSta(inst));
      if (cell != nullptr && cell->isBuffer()) {
        ++count;
      }
    }
    return count;
  }

  double totalDesignArea() const
  {
    double area = 0.0;
    for (odb::dbInst* inst : block_->getInsts()) {
      sta::LibertyCell* cell
          = db_network_->libertyCell(db_network_->dbToSta(inst));
      if (cell != nullptr) {
        area += cell->area();
      }
    }
    return area;
  }
};

// Verify batched RepairHold fixes multi-endpoint hold violations while keeping
// setup slack non-negative and accurately accounting for inserted buffers.
TEST_F(BatchRepairTest, BatchedRepairHoldFixesViolationsAndPreservesSetup)
{
  loadGcdWithClock(/*period_ns=*/2.0);
  const int buffers_before = bufferInstCount();
  const double hold_margin = sta_->units()->timeUnit()->userToSta(0.25);

  const sta::Slack hold_before = sta_->worstSlack(sta::MinMax::min());
  ASSERT_LT(hold_before, hold_margin);

  resizer_.repairHold(/*setup_margin=*/0.0,
                      hold_margin,
                      /*allow_setup_violations=*/false,
                      /*max_buffer_percent=*/1.0,
                      /*max_passes=*/1000,
                      /*max_iterations=*/-1,
                      /*match_cell_footprint=*/false,
                      /*verbose=*/false,
                      /*path_group=*/"");

  const int buffers_added = bufferInstCount() - buffers_before;
  EXPECT_GT(buffers_added, 0);
  EXPECT_EQ(resizer_.holdBufferCount(), buffers_added);
  EXPECT_GE(sta_->worstSlack(sta::MinMax::min()), hold_margin - 1e-12);
  EXPECT_GE(sta_->worstSlack(sta::MinMax::max()), 0.0);
}

// Exercise batched RepairHold across >= 64 independent hold-violating
// endpoints.
TEST_F(BatchRepairTest, BatchedRepairHoldLargeEndpointBatch)
{
  buildIndependentHoldLanes(/*num_lanes=*/80, /*period_ns=*/2.0);
  const int buffers_before = bufferInstCount();
  const double hold_margin = sta_->units()->timeUnit()->userToSta(0.25);

  const sta::Slack hold_before = sta_->worstSlack(sta::MinMax::min());
  ASSERT_LT(hold_before, hold_margin);

  resizer_.repairHold(/*setup_margin=*/0.0,
                      hold_margin,
                      /*allow_setup_violations=*/false,
                      /*max_buffer_percent=*/5.0,
                      /*max_passes=*/1000,
                      /*max_iterations=*/-1,
                      /*match_cell_footprint=*/false,
                      /*verbose=*/false,
                      /*path_group=*/"");

  const int buffers_added = bufferInstCount() - buffers_before;
  EXPECT_GE(buffers_added, 80);
  EXPECT_EQ(resizer_.holdBufferCount(), buffers_added);
  EXPECT_GE(sta_->worstSlack(sta::MinMax::min()), hold_margin - 1e-12);
  EXPECT_GE(sta_->worstSlack(sta::MinMax::max()), 0.0);
}

// Verify batched RecoverPower downsizes cells across multiple endpoints without
// degrading worst setup slack beyond tolerance.
TEST_F(BatchRepairTest, BatchedRecoverPowerDownsizesWithoutSetupRegression)
{
  loadGcdWithClock(/*period_ns=*/4.0);
  const double area_before = totalDesignArea();
  const sta::Slack wns_before = sta_->worstSlack(sta::MinMax::max());
  ASSERT_GT(wns_before, 0.0);

  const bool recovered = resizer_.recoverPower(/*recover_power_percent=*/1.0f,
                                               /*match_cell_footprint=*/false,
                                               /*verbose=*/false);
  EXPECT_TRUE(recovered);
  EXPECT_LT(totalDesignArea(), area_before);
  EXPECT_GT(sta_->worstSlack(sta::MinMax::max()), wns_before * 0.5);
}

// Verify RepairDesign + findResizeSlacks + resizeWorstSlackNets preserve
// netlist state on journal restore and sort worst-slack nets deterministically
// by (slack, dbNet::getId()).
TEST_F(BatchRepairTest, FindResizeSlacksAndWorstSlackOrdering)
{
  loadGcdWithClock(/*period_ns=*/2.0);
  const size_t inst_count_before = block_->getInsts().size();

  resizer_.resizeSlackPreamble();
  resizer_.findResizeSlacks(/*run_journal_restore=*/true);

  // Journal restore must return the netlist to its original instance count.
  EXPECT_EQ(block_->getInsts().size(), inst_count_before);

  resizer_.setWorstSlackNetsPercent(25.0f);
  const sta::NetSeq worst_nets = resizer_.resizeWorstSlackNets();
  ASSERT_GT(worst_nets.size(), 1);

  for (size_t i = 1; i < worst_nets.size(); ++i) {
    const auto prev_slack = resizer_.resizeNetSlack(worst_nets[i - 1]);
    const auto curr_slack = resizer_.resizeNetSlack(worst_nets[i]);
    ASSERT_TRUE(prev_slack.has_value());
    ASSERT_TRUE(curr_slack.has_value());
    if (*prev_slack == *curr_slack) {
      const uint32_t prev_id = db_network_->staToDb(worst_nets[i - 1])->getId();
      const uint32_t curr_id = db_network_->staToDb(worst_nets[i])->getId();
      EXPECT_LT(prev_id, curr_id);
    } else {
      EXPECT_LT(*prev_slack, *curr_slack);
    }
  }
}

}  // namespace rsz
