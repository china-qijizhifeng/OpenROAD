// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <vector>

#include "db_sta/dbNetwork.hh"
#include "est/EstimateParasitics.h"
#include "est/FusionParasiticsAdapter.h"
#include "fusion/FusionTx.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "sta/NetworkClass.hh"
#include "stt/SteinerTreeBuilder.h"
#include "tst/fixture.h"
#include "tst/loaded_design.h"
#include "utl/ServiceRegistry.h"

namespace est {
namespace {

class TestFusionParasitics : public tst::Fixture
{
};

TEST_F(TestFusionParasitics, CanonicalInvalidOrderAndTxRollback)
{
  odb::dbLib* lib = tst::loadTechnology(
      tst::Technology::kNangate45, db_.get(), sta_.get(), &logger_);
  ASSERT_NE(lib, nullptr);

  const std::string verilog
      = getFilePath("_main/src/est/test/cpp/TestEstimateParasitics.v");
  odb::dbBlock* block = tst::readVerilogAndLink(verilog,
                                                "top",
                                                /*hierarchy=*/false,
                                                db_.get(),
                                                sta_.get(),
                                                &logger_,
                                                lib);
  ASSERT_NE(block, nullptr);

  utl::ServiceRegistry service_registry(&logger_);
  stt::SteinerTreeBuilder stt_builder(&logger_);
  EstimateParasitics ep(&logger_,
                        &service_registry,
                        db_.get(),
                        sta_.get(),
                        &stt_builder,
                        nullptr);
  ep.initBlock();
  ep.setParasiticsSrc(ParasiticsSrc::kPlacement);
  ep.setIncrementalParasiticsEnabled(true);

  sta::dbNetwork* db_network = sta_->getDbNetwork();
  std::vector<odb::dbNet*> nets;
  for (odb::dbNet* net : block->getNets()) {
    nets.push_back(net);
  }
  ASSERT_GE(nets.size(), 2u);

  // Invalidate in reverse order; sortedInvalidNets() must return canonical
  // ascending network ID order regardless of insertion order.
  for (auto it = nets.rbegin(); it != nets.rend(); ++it) {
    ep.parasiticsInvalid(*it);
  }
  const std::vector<const sta::Net*> sorted = ep.sortedInvalidNets();
  ASSERT_EQ(sorted.size(), nets.size());
  for (size_t i = 1; i < sorted.size(); ++i) {
    EXPECT_LT(db_network->id(sorted[i - 1]), db_network->id(sorted[i]));
  }

  // Clear invalid set and bind FusionContext + FusionParasiticsAdapter.
  ep.restoreInvalidNets({}, {});
  EXPECT_FALSE(ep.hasParasiticsInvalid());

  ord::fusion::FusionContext ctx(block);
  FusionParasiticsAdapter adapter(&ep);
  ctx.deltaBus().addSubscriber(&adapter);
  ctx.registerParticipant(&adapter);

  odb::dbInst* inst = *block->getInsts().begin();
  ASSERT_NE(inst, nullptr);
  inst->setLocation(100, 200);
  inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
  (void) ctx.deltaBus().flush();
  ep.restoreInvalidNets({}, {});

  // Inside a rolled-back FusionTx, moving an instance invalidates its nets
  // when flushed mid-tx, then rollback restores pre-tx state and re-syncs.
  {
    ord::fusion::FusionTx tx(ctx);
    inst->setLocation(500, 600);
    (void) ctx.deltaBus().flush();
    EXPECT_TRUE(ep.hasParasiticsInvalid());
    tx.rollback();
  }
  EXPECT_EQ(inst->getLocation(), odb::Point(100, 200));

  // Committed FusionTx leaves connected nets marked dirty in canonical order.
  ep.restoreInvalidNets({}, {});
  {
    ord::fusion::FusionTx tx(ctx);
    inst->setLocation(300, 400);
    tx.commit();
  }
  EXPECT_EQ(inst->getLocation(), odb::Point(300, 400));
  const std::vector<const sta::Net*> after_commit = ep.sortedInvalidNets();
  EXPECT_FALSE(after_commit.empty());
  for (size_t i = 1; i < after_commit.size(); ++i) {
    EXPECT_LT(db_network->id(after_commit[i - 1]),
              db_network->id(after_commit[i]));
  }

  ctx.unregisterParticipant(&adapter);
  ctx.deltaBus().removeSubscriber(&adapter);
}

}  // namespace
}  // namespace est
