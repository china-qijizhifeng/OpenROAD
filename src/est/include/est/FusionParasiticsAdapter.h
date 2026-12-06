// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "fusion/FusionTx.h"
#include "odb/dbDeltaBus.h"

namespace sta {
class Net;
}  // namespace sta

namespace est {

class EstimateParasitics;

// Bridges est::EstimateParasitics onto odb::dbDeltaBus (canonical dirty-net
// invalidation) and ord::fusion::FusionTx (nested dirty-set save/restore).
class FusionParasiticsAdapter : public odb::IDeltaSubscriber,
                                public ord::fusion::IFusionTxParticipant
{
 public:
  explicit FusionParasiticsAdapter(EstimateParasitics* estimate_parasitics);

  // odb::IDeltaSubscriber
  uint32_t interestMask() const override
  {
    return odb::DeltaMask::kPlacement | odb::DeltaMask::kMasterSwap
           | odb::DeltaMask::kConnectivity | odb::DeltaMask::kGlobalRoute
           | odb::DeltaMask::kDetailRoute | odb::DeltaMask::kParasitics;
  }
  void onDeltaFlush(const odb::ChangeSet& delta) override;

  // ord::fusion::IFusionTxParticipant
  uint32_t scopeMask() const override
  {
    return ord::fusion::toScope(ord::fusion::TxScope::kParasitics);
  }
  void onTxBegin(uint32_t depth) override;
  void onTxCommit(uint32_t depth) override;
  void onTxRollback(uint32_t depth) override;

 private:
  struct SavedState
  {
    std::vector<const sta::Net*> invalid_nets;
    std::vector<const sta::Net*> observer_nets;
    std::vector<uint32_t> tx_dirty_net_ids;
  };

  EstimateParasitics* estimate_parasitics_ = nullptr;
  std::vector<SavedState> tx_stack_;
};

}  // namespace est
