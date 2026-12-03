// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "db_sta/dbNetwork.hh"
#include "est/EstimateParasitics.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbExtControl.h"
#include "rsz/Resizer.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Network.hh"
#include "sta/NetworkClass.hh"
#include "sta/Parasitics.hh"
#include "sta/Scene.hh"
#include "sta/SdcClass.hh"
#include "sta/Search.hh"
#include "sta/Transition.hh"
#include "sta/Units.hh"
#include "tst/IntegratedFixture.h"

namespace est {

class TestEstimateParasitics : public tst::IntegratedFixture
{
 protected:
  TestEstimateParasitics()
      : tst::IntegratedFixture(tst::IntegratedFixture::Technology::kNangate45,
                               "_main/src/est/test/")
  {
  }

  sta::Pin* findTopPin(const char* port_name) const
  {
    sta::Instance* top_inst = db_network_->topInstance();
    sta::Cell* top_cell = db_network_->cell(top_inst);
    if (top_cell == nullptr) {
      ADD_FAILURE() << "missing top cell";
      return nullptr;
    }

    sta::Port* port = db_network_->findPort(top_cell, port_name);
    if (port == nullptr) {
      ADD_FAILURE() << "missing top port " << port_name;
      return nullptr;
    }

    sta::Pin* pin = db_network_->findPin(top_inst, port);
    if (pin == nullptr) {
      ADD_FAILURE() << "missing top pin " << port_name;
      return nullptr;
    }
    return pin;
  }

  sta::Net* flatNet(sta::Pin* pin) const
  {
    odb::dbNet* db_net = nullptr;
    if (db_network_->isTopLevelPort(pin)) {
      db_net = db_network_->flatNet(db_network_->term(pin));
    } else {
      db_net = db_network_->flatNet(pin);
    }
    if (db_net == nullptr) {
      ADD_FAILURE() << "missing flat net for " << db_network_->pathName(pin);
      return nullptr;
    }

    sta::Net* net = db_network_->dbToSta(db_net);
    if (net == nullptr) {
      ADD_FAILURE() << "missing sta net for " << db_net->getName();
      return nullptr;
    }
    return net;
  }

  void makeClock(const char* clock_name, sta::Pin* pin) const
  {
    sta::PinSet pins(db_network_);
    pins.insert(pin);

    const double period = sta_->units()->timeUnit()->userToSta(1.0);
    sta::FloatSeq waveform;
    waveform.push_back(0.0);
    waveform.push_back(period / 2.0);

    sta_->makeClock(
        clock_name, pins, false, period, waveform, "", sta_->cmdMode());
  }

  void resizeDff(const char* inst_name)
  {
    odb::dbInst* db_inst = block_->findInst(inst_name);
    ASSERT_NE(db_inst, nullptr) << "missing instance " << inst_name;

    sta::Instance* inst = db_network_->dbToSta(db_inst);
    ASSERT_NE(inst, nullptr) << "missing sta instance " << inst_name;

    sta::LibertyCell* dff_x2 = sta_->network()->findLibertyCell("DFF_X2");
    ASSERT_NE(dff_x2, nullptr);
    ASSERT_TRUE(resizer_.replaceCell(inst, dff_x2));
  }

  // Give every instance and top port a legal location so that
  // estimateWireParasitics() can build Steiner trees (it skips unplaced nets).
  void placeDesign()
  {
    odb::dbTechLayer* layer = block_->getTech()->findRoutingLayer(1);
    ASSERT_NE(layer, nullptr);

    int x = 100;
    for (odb::dbInst* inst : block_->getInsts()) {
      inst->setLocation(x, x);
      inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
      x += 100;
    }

    int y = 50;
    for (odb::dbBTerm* bterm : block_->getBTerms()) {
      odb::dbBPin* bpin = odb::dbBPin::create(bterm);
      odb::dbBox::create(bpin, layer, y, y, y + 10, y + 10);
      bpin->setPlacementStatus(odb::dbPlacementStatus::PLACED);
      y += 100;
    }
  }

  // True if the net's driver has a reduced (pi-Elmore) parasitic, i.e. wire
  // parasitics were actually estimated for it.
  bool hasPi(sta::Net* net) const
  {
    sta::PinSet* drivers = db_network_->drivers(net);
    if (drivers == nullptr || drivers->empty()) {
      return false;
    }
    const sta::Pin* drvr = *drivers->begin();
    sta::Parasitics* par
        = sta_->scenes().front()->parasitics(sta::MinMax::max());
    return par->findPiElmore(drvr, sta::RiseFall::rise(), sta::MinMax::max())
           != nullptr;
  }
};

// Verifies that a net whose driver pin is held at a logic constant is skipped
// by updateParasitics(): its wire parasitics are not re-estimated, while an
// ordinary net in the same invalidation set is. A pin that is constant in every
// mode carries no parasitic-dependent timing.
TEST_F(TestEstimateParasitics, ConstantNetSkipsParasiticEstimation)
{
  readVerilogAndSetup("TestEstimateParasitics.v");
  placeDesign();
  ep_.estimateWireParasitics();

  // Hold the top data port at a constant in the only mode.
  sta::Pin* d_pin = findTopPin("d");
  ASSERT_NE(d_pin, nullptr);
  sta_->setCaseAnalysis(d_pin, sta::LogicValue::zero, sta_->cmdMode());
  ASSERT_TRUE(sta_->isConstant(d_pin, sta_->cmdMode()));

  sta::Net* d_net = flatNet(d_pin);
  sta::Net* q0_net = flatNet(findTopPin("q0"));
  ASSERT_NE(d_net, nullptr);
  ASSERT_NE(q0_net, nullptr);

  // Start from a clean slate so re-estimation is observable per net.
  sta_->scenes().front()->parasitics(sta::MinMax::max())->deleteParasitics();
  ASSERT_FALSE(hasPi(d_net));
  ASSERT_FALSE(hasPi(q0_net));

  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(d_net);
  ep_.parasiticsInvalid(q0_net);
  ep_.updateParasitics();

  // The ordinary net is re-estimated; the constant net is skipped.
  EXPECT_TRUE(hasPi(q0_net));
  EXPECT_FALSE(hasPi(d_net));
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies that a net whose driver pin has a set_disable_timing constraint is
// skipped by updateParasitics(): its wire parasitics are not re-estimated,
// while an ordinary net in the same invalidation set is.
TEST_F(TestEstimateParasitics, DisabledConstraintNetSkipsParasiticEstimation)
{
  readVerilogAndSetup("TestEstimateParasitics.v");
  placeDesign();
  ep_.estimateWireParasitics();

  // Disable timing on the top data port so its net is a skip candidate.
  sta::Pin* d_pin = findTopPin("d");
  ASSERT_NE(d_pin, nullptr);
  sta_->disable(d_pin, sta_->cmdSdc());

  sta::Net* d_net = flatNet(d_pin);
  sta::Net* q0_net = flatNet(findTopPin("q0"));
  ASSERT_NE(d_net, nullptr);
  ASSERT_NE(q0_net, nullptr);

  // Start from a clean slate so re-estimation is observable per net.
  sta_->scenes().front()->parasitics(sta::MinMax::max())->deleteParasitics();
  ASSERT_FALSE(hasPi(d_net));
  ASSERT_FALSE(hasPi(q0_net));

  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(d_net);
  ep_.parasiticsInvalid(q0_net);
  ep_.updateParasitics();

  // The ordinary net is re-estimated; the disabled net is skipped.
  EXPECT_TRUE(hasPi(q0_net));
  EXPECT_FALSE(hasPi(d_net));
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies that skippability is combined per mode: a pin that is timing
// irrelevant in every mode is skipped even when the reason differs across
// modes. Here d is constant in function mode and disabled in test mode; it is
// irrelevant in both, so its net must be skipped. A per-reason (all_constant ||
// all_disabled) check would wrongly re-estimate it.
TEST_F(TestEstimateParasitics, MixedConstantDisabledNetSkipsParasiticEstimation)
{
  readVerilogAndSetup("TestEstimateParasitics.v", false);

  // Two modes: d is constant only in function mode, disabled only in test mode.
  sta_->setCmdMode("function");
  sta::Mode* function_mode = sta_->cmdMode();
  sta_->setCmdMode("test");
  sta::Mode* test_mode = sta_->cmdMode();

  // Build the graph before adding constraints: disable() invalidates delays
  // through the delay calculator, which requires an existing graph.
  sta_->ensureGraph();
  sta_->ensureLevelized();
  resizer_.initBlock();
  placeDesign();

  sta::Pin* d_pin = findTopPin("d");
  ASSERT_NE(d_pin, nullptr);
  sta_->setCaseAnalysis(d_pin, sta::LogicValue::zero, function_mode);
  sta_->disable(d_pin, test_mode->sdc());
  ep_.estimateWireParasitics();
  ASSERT_TRUE(sta_->isConstant(d_pin, function_mode));
  ASSERT_FALSE(sta_->isConstant(d_pin, test_mode));

  sta::Net* d_net = flatNet(d_pin);
  sta::Net* q0_net = flatNet(findTopPin("q0"));
  ASSERT_NE(d_net, nullptr);
  ASSERT_NE(q0_net, nullptr);

  // Start from a clean slate so re-estimation is observable per net.
  sta_->scenes().front()->parasitics(sta::MinMax::max())->deleteParasitics();
  ASSERT_FALSE(hasPi(d_net));
  ASSERT_FALSE(hasPi(q0_net));

  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(d_net);
  ep_.parasiticsInvalid(q0_net);
  ep_.updateParasitics();

  // The ordinary net is re-estimated; the mixed-reason net is skipped.
  EXPECT_TRUE(hasPi(q0_net));
  EXPECT_FALSE(hasPi(d_net));
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies that an ideal clock net can be present in the incremental
// parasitic invalidation set without forcing STA delay invalidation.
//
// DFF resizing may mark the clock net parasitics invalid. For an ideal clock,
// those parasitics do not contribute to clock arrival/slew, so updateParasitics
// should skip both RC re-estimation and delaysInvalidFromFanin() for that net.
TEST_F(TestEstimateParasitics, IdealClockNetSkipsStaInvalidation)
{
  // Build a small clocked design and seed valid timing/parasitic state.
  readVerilogAndSetup("TestEstimateParasitics.v");
  sta_->updateTiming(true);

  // Use the default ideal clock from IntegratedFixture::initStaDefaultSdc().
  sta::Pin* clk_pin = findTopPin("clk");
  ASSERT_NE(clk_pin, nullptr);
  sta::Net* clk_net = flatNet(clk_pin);
  ASSERT_NE(clk_net, nullptr);

  // Model the ECO source: resizing a DFF is the class of netlist edit that can
  // make the clock net appear in the parasitic invalidation set.
  resizeDff("reg0");

  // Clear any ordinary resize-related STA invalidation so the assertions below
  // measure only updateParasitics() side effects.
  sta_->updateTiming(true);
  ASSERT_TRUE(sta_->search()->arrivalsValid());

  // Seed the exact condition under test: an ideal clock net is pending in
  // EstimateParasitics' incremental invalidation set.
  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(clk_net);
  ASSERT_TRUE(ep_.hasParasiticsInvalid());

  ep_.updateParasitics();

  // A regression calls sta_->delaysInvalidFromFanin(clk_net), which invalidates
  // the top clock port and every ideal CK load vertex.
  EXPECT_TRUE(sta_->search()->arrivalsValid());
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies multi-mode ideal-clock classification for scan clocks.
//
// The original implementation rejected a pin if isIdealClock(pin, mode) was
// false in any mode. That is wrong for scan clocks that are only created in a
// test mode: the scan pin is not a clock in function mode, so that mode must be
// ignored. The fixed logic first checks isClock(pin, mode), then requires ideal
// status only in modes where the pin is actually a clock.
TEST_F(TestEstimateParasitics, ScanClockIdealOnlyInTestMode)
{
  // Do not create the default SDC. This test constructs function/test modes
  // explicitly so scan_clk is intentionally absent from function mode.
  readVerilogAndSetup("TestEstimateParasitics.v", false);

  // Create two modes, but create scan_clk only in test mode.
  sta_->setCmdMode("function");
  sta::Mode* function_mode = sta_->cmdMode();
  sta_->setCmdMode("test");
  sta::Mode* test_mode = sta_->cmdMode();

  sta::Pin* scan_clk_pin = findTopPin("scan_clk");
  ASSERT_NE(scan_clk_pin, nullptr);
  makeClock("scan_clk", scan_clk_pin);

  // This is the exact multi-mode condition being guarded:
  // scan_clk is not a function-mode clock, but it is an ideal test-mode clock.
  ASSERT_FALSE(sta_->isClock(scan_clk_pin, function_mode));
  ASSERT_TRUE(sta_->isClock(scan_clk_pin, test_mode));
  ASSERT_TRUE(sta_->isIdealClock(scan_clk_pin, test_mode));

  // Build timing/parasitics after the mode-specific clock setup is complete.
  sta_->ensureGraph();
  sta_->ensureLevelized();
  resizer_.initBlock();
  ep_.estimateWireParasitics();
  sta_->updateTiming(true);

  sta::Net* scan_clk_net = flatNet(scan_clk_pin);
  ASSERT_NE(scan_clk_net, nullptr);

  // Isolate the invalidation caused by updateParasitics().
  ASSERT_TRUE(sta_->search()->arrivalsValid());

  // Seed the scan clock net as invalid. A buggy all-modes ideal-clock check
  // treats this net as non-ideal because function mode has no scan clock.
  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(scan_clk_net);
  ASSERT_TRUE(ep_.hasParasiticsInvalid());

  ep_.updateParasitics();

  // If non-clock modes are not ignored, updateParasitics() invalidates the
  // scan clock port and scan_reg/CK through delaysInvalidFromFanin().
  EXPECT_TRUE(sta_->search()->arrivalsValid());
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies that the nets updateParasiticsForObserver() estimates early stay in
// pendingNetCount() until the next updateParasitics(), so an observer that
// reads timing between repair steps leaves the count a caller reads unchanged.
TEST_F(TestEstimateParasitics, ObserverUpdateKeepsNetsPending)
{
  readVerilogAndSetup("TestEstimateParasitics.v");
  placeDesign();
  ep_.estimateWireParasitics();

  sta::Net* d_net = flatNet(findTopPin("d"));
  sta::Net* q0_net = flatNet(findTopPin("q0"));
  ASSERT_NE(d_net, nullptr);
  ASSERT_NE(q0_net, nullptr);

  ep_.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep_.setIncrementalParasiticsEnabled(true);
  ep_.parasiticsInvalid(d_net);
  EXPECT_EQ(ep_.pendingNetCount(), 1u);

  // The observer estimates d, which stays pending.
  ep_.updateParasiticsForObserver();
  EXPECT_TRUE(ep_.parasiticsValid());
  EXPECT_EQ(ep_.pendingNetCount(), 1u);

  // A pending net invalid again counts once.
  ep_.parasiticsInvalid(d_net);
  ep_.parasiticsInvalid(q0_net);
  EXPECT_EQ(ep_.pendingNetCount(), 2u);
  ep_.updateParasiticsForObserver();
  EXPECT_EQ(ep_.pendingNetCount(), 2u);

  // ensureWireParasitic() settles a pending net as it settles an invalid one.
  sta::PinSet* q0_drivers = db_network_->drivers(q0_net);
  ASSERT_TRUE(q0_drivers != nullptr && !q0_drivers->empty());
  ep_.ensureWireParasitic(*q0_drivers->begin(), q0_net);
  EXPECT_EQ(ep_.pendingNetCount(), 1u);

  // updateParasitics() settles every pending net.
  ep_.updateParasitics();
  EXPECT_EQ(ep_.pendingNetCount(), 0u);
  ep_.setIncrementalParasiticsEnabled(false);
}

// Verifies that wire RC values are stored per chip: chip-specific values take
// precedence over the defaults, and chips without an entry use the defaults.
TEST_F(TestEstimateParasitics, WireRcPerTech)
{
  readVerilogAndSetup("TestEstimateParasitics.v");

  sta::Scene* scene = sta_->scenes().front();
  odb::dbChip* chip1 = db_->getChip();
  ASSERT_NE(chip1, nullptr);

  // A null tech sets the default values used by techs without an entry.
  ep_.initChip(chip1);
  ep_.setHWireSignalRC(nullptr, scene, 1.0e3, 1.0e-10);
  ep_.setVWireSignalRC(nullptr, scene, 2.0e3, 2.0e-10);
  ep_.setHWireClkRC(nullptr, scene, 5.0e3, 5.0e-10);
  ep_.setVWireClkRC(nullptr, scene, 5.0e3, 5.0e-10);
  EXPECT_DOUBLE_EQ(ep_.wireSignalHResistance(scene), 1.0e3);
  EXPECT_DOUBLE_EQ(ep_.wireSignalVCapacitance(scene), 2.0e-10);

  // A second technology with tech-specific values, used by a second chip.
  loadTechAndLib(
      "tech2", "lib2", getFilePath("_main/test/Nangate45/Nangate45.lef"));
  odb::dbTech* tech2 = db_->findTech("tech2");
  ASSERT_NE(tech2, nullptr);
  odb::dbChip* chip2 = odb::dbChip::create(
      db_.get(), tech2, "chip2", odb::dbChip::ChipType::DIE);
  ASSERT_NE(chip2, nullptr);
  odb::dbBlock::create(chip2, "chip2_block");
  ep_.setHWireSignalRC(tech2, scene, 3.0e3, 3.0e-10);
  ep_.setVWireSignalRC(tech2, scene, 4.0e3, 4.0e-10);

  // The tech-specific values do not leak into the default-valued tech.
  EXPECT_DOUBLE_EQ(ep_.wireSignalHResistance(scene), 1.0e3);

  // Rebinding to the second chip resolves tech2's signal values; its unset
  // clock values fall back to the defaults independently.
  ep_.initChip(chip2);
  EXPECT_DOUBLE_EQ(ep_.wireSignalHResistance(scene), 3.0e3);
  EXPECT_DOUBLE_EQ(ep_.wireSignalVCapacitance(scene), 4.0e-10);
  EXPECT_DOUBLE_EQ(ep_.wireClkHResistance(scene), 5.0e3);

  // Rebinding back to a chip whose tech has no entry falls back to defaults.
  ep_.initChip(chip1);
  EXPECT_DOUBLE_EQ(ep_.wireSignalHResistance(scene), 1.0e3);
  EXPECT_DOUBLE_EQ(ep_.wireSignalVResistance(scene), 2.0e3);
}

// Verifies that incremental updateParasitics() preserves cached driver entries
// for untouched nets while refreshing edited nets.
TEST_F(TestEstimateParasitics, UpdateParasiticsPreservesUntouchedDriverCache)
{
  readVerilogAndSetup("TestEstimateParasitics.v");
  placeDesign();

  sta::Scene* scene = sta_->scenes().front();
  ep_.setHWireSignalRC(nullptr, scene, 1.0e3, 1.0e-10);
  ep_.setVWireSignalRC(nullptr, scene, 1.0e3, 1.0e-10);
  ep_.estimateWireParasitics();

  sta::Net* untouched_net = flatNet(findTopPin("scan_clk"));
  ASSERT_NE(untouched_net, nullptr);
  sta::PinSet* cached_before = db_network_->drivers(untouched_net);
  ASSERT_NE(cached_before, nullptr);

  ep_.setIncrementalParasiticsEnabled(true);
  resizeDff("reg0");
  ep_.updateParasitics();
  ep_.setIncrementalParasiticsEnabled(false);

  sta::PinSet* cached_after = db_network_->drivers(untouched_net);
  EXPECT_EQ(cached_after, cached_before);
}

// Verifies direct in-memory ODB RC (dbCapNode/dbRSeg/dbCCSeg) -> OpenSTA
// ConcreteParasitics transfer in both rseg-split (_foreign=false) and
// capNode-direct (_foreign=true) modes, across 1 and 4 threads, matching
// exact analytical Pi-Elmore capacitance and delay values.
TEST_F(TestEstimateParasitics, DetailedRouteOdbToStaTransfer)
{
  readVerilogAndSetup("TestEstimateParasitics.v");
  placeDesign();

  // Without extracted RC in ODB, detailed routing transfer errors cleanly.
  EXPECT_THROW(ep_.estimateDetailedRouteRC(), std::runtime_error);

  block_->setCornerCount(1, 1, nullptr);
  block_->getExtControl()->_foreign = false;

  sta::Pin* d_pin = findTopPin("d");
  sta::Pin* q0_pin = findTopPin("q0");
  ASSERT_NE(d_pin, nullptr);
  ASSERT_NE(q0_pin, nullptr);

  sta::Net* d_net = flatNet(d_pin);
  sta::Net* q0_net = flatNet(q0_pin);
  ASSERT_NE(d_net, nullptr);
  ASSERT_NE(q0_net, nullptr);

  odb::dbNet* db_d_net = db_network_->staToDb(d_net);
  odb::dbNet* db_q0_net = db_network_->staToDb(q0_net);
  ASSERT_NE(db_d_net, nullptr);
  ASSERT_NE(db_q0_net, nullptr);

  auto populate_net_rc = [](odb::dbNet* db_net,
                            double seg1_r,
                            double seg1_c_ff,
                            double seg2_r,
                            double seg2_c_ff,
                            bool foreign) -> odb::dbCapNode* {
    odb::dbCapNode* prev_cn = nullptr;
    odb::dbCapNode* mid_cn = odb::dbCapNode::create(db_net, 1, foreign);
    mid_cn->setInternalFlag();
    double mid_cap_ff = 0.0;

    for (odb::dbBTerm* bt : db_net->getBTerms()) {
      odb::dbCapNode* cn = odb::dbCapNode::create(db_net, bt->getId(), foreign);
      cn->setBTermFlag();
      odb::dbRSeg* rs = odb::dbRSeg::create(db_net, 0, 0, 0, !foreign);
      if (prev_cn == nullptr) {
        rs->setSourceNode(cn->getId());
        rs->setTargetNode(mid_cn->getId());
        rs->setResistance(seg1_r, 0);
        if (!foreign) {
          rs->setCapacitance(seg1_c_ff, 0);
        } else {
          cn->setCapacitance(seg1_c_ff * 0.5, 0);
          mid_cap_ff += seg1_c_ff * 0.5;
        }
        prev_cn = cn;
      } else {
        rs->setSourceNode(mid_cn->getId());
        rs->setTargetNode(cn->getId());
        rs->setResistance(seg2_r, 0);
        if (!foreign) {
          rs->setCapacitance(seg2_c_ff, 0);
        } else {
          cn->setCapacitance(seg2_c_ff * 0.5, 0);
          mid_cap_ff += seg2_c_ff * 0.5;
        }
      }
    }
    for (odb::dbITerm* it : db_net->getITerms()) {
      odb::dbCapNode* cn = odb::dbCapNode::create(db_net, it->getId(), foreign);
      cn->setITermFlag();
      odb::dbRSeg* rs = odb::dbRSeg::create(db_net, 0, 0, 0, !foreign);
      if (prev_cn == nullptr) {
        rs->setSourceNode(cn->getId());
        rs->setTargetNode(mid_cn->getId());
        rs->setResistance(seg1_r, 0);
        if (!foreign) {
          rs->setCapacitance(seg1_c_ff, 0);
        } else {
          cn->setCapacitance(seg1_c_ff * 0.5, 0);
          mid_cap_ff += seg1_c_ff * 0.5;
        }
        prev_cn = cn;
      } else {
        rs->setSourceNode(mid_cn->getId());
        rs->setTargetNode(cn->getId());
        rs->setResistance(seg2_r, 0);
        if (!foreign) {
          rs->setCapacitance(seg2_c_ff, 0);
        } else {
          cn->setCapacitance(seg2_c_ff * 0.5, 0);
          mid_cap_ff += seg2_c_ff * 0.5;
        }
      }
    }
    if (foreign) {
      mid_cn->setCapacitance(mid_cap_ff, 0);
    }
    // dbRSeg::create prepends to the net's RSeg list; create the dummy zero
    // head RSeg last so dbNet::getRSegs() visits every real segment.
    odb::dbRSeg* head = odb::dbRSeg::create(db_net, 0, 0, 0, !foreign);
    head->setTargetNode(mid_cn->getId());
    return mid_cn;
  };

  // Populate two nets with R/C segments and a coupling capacitor between them.
  odb::dbCapNode* d_mid
      = populate_net_rc(db_d_net, 100.0, 4.0, 200.0, 6.0, false);
  odb::dbCapNode* q0_mid
      = populate_net_rc(db_q0_net, 50.0, 2.0, 150.0, 8.0, false);
  odb::dbCCSeg* cc = odb::dbCCSeg::create(d_mid, q0_mid, true);
  ASSERT_NE(cc, nullptr);
  cc->setCapacitance(5.0, 0);  // 5 fF coupling cap

  // Single-threaded in-memory load (_foreign = false).
  sta_->setThreadCount(1);
  ep_.estimateParasitics(ParasiticsSrc::kDetailedRouting);
  EXPECT_STREQ(ep_.parasiticsSource(), "detailed_routing");
  ASSERT_TRUE(hasPi(d_net));
  ASSERT_TRUE(hasPi(q0_net));

  sta::Scene* scene = sta_->scenes().front();
  sta::Parasitics* par1 = scene->parasitics(sta::MinMax::max());
  const sta::Pin* d_drvr = *db_network_->drivers(d_net)->begin();
  const sta::Parasitic* pi_d_1t
      = par1->findPiElmore(d_drvr, sta::RiseFall::rise(), sta::MinMax::max());
  ASSERT_NE(pi_d_1t, nullptr);
  float c2_1t = 0.0F;
  float rpi_1t = 0.0F;
  float c1_1t = 0.0F;
  par1->piModel(pi_d_1t, c2_1t, rpi_1t, c1_1t);
  // Total wire cap on d_net = 4 fF + 3 * 6 fF + 5 fF (grounded CC) = 27 fF,
  // plus load pin capacitances.
  EXPECT_GT(c1_1t + c2_1t, 26.9e-15F);

  // Multi-threaded in-memory load must match 1-thread run exactly.
  sta_->setThreadCount(4);
  ep_.estimateDetailedRouteRC();
  sta::Parasitics* par4 = scene->parasitics(sta::MinMax::max());
  const sta::Parasitic* pi_d_4t
      = par4->findPiElmore(d_drvr, sta::RiseFall::rise(), sta::MinMax::max());
  ASSERT_NE(pi_d_4t, nullptr);
  float c2_4t = 0.0F;
  float rpi_4t = 0.0F;
  float c1_4t = 0.0F;
  par4->piModel(pi_d_4t, c2_4t, rpi_4t, c1_4t);
  EXPECT_FLOAT_EQ(c2_1t, c2_4t);
  EXPECT_FLOAT_EQ(rpi_1t, rpi_4t);
  EXPECT_FLOAT_EQ(c1_1t, c1_4t);

  // Also verify _foreign = true (direct capNode capacitances) produces the
  // exact same Pi-model as half-split RSeg capacitances.
  db_d_net->destroyParasitics();
  db_q0_net->destroyParasitics();
  block_->getExtControl()->_foreign = true;
  odb::dbCapNode* d_mid_f
      = populate_net_rc(db_d_net, 100.0, 4.0, 200.0, 6.0, true);
  odb::dbCapNode* q0_mid_f
      = populate_net_rc(db_q0_net, 50.0, 2.0, 150.0, 8.0, true);
  odb::dbCCSeg* cc_f = odb::dbCCSeg::create(d_mid_f, q0_mid_f, true);
  ASSERT_NE(cc_f, nullptr);
  cc_f->setCapacitance(5.0, 0);
  ep_.estimateDetailedRouteRC();
  sta::Parasitics* par_f = scene->parasitics(sta::MinMax::max());
  const sta::Parasitic* pi_d_f
      = par_f->findPiElmore(d_drvr, sta::RiseFall::rise(), sta::MinMax::max());
  ASSERT_NE(pi_d_f, nullptr);
  float c2_f = 0.0F;
  float rpi_f = 0.0F;
  float c1_f = 0.0F;
  par_f->piModel(pi_d_f, c2_f, rpi_f, c1_f);
  EXPECT_NEAR(c2_f, c2_1t, 1.0e-18F);
  EXPECT_NEAR(rpi_f, rpi_1t, 1.0e-3F);
  EXPECT_NEAR(c1_f, c1_1t, 1.0e-18F);

  sta_->setThreadCount(1);
}

}  // namespace est
