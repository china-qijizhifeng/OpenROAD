// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "est/FusionParasiticsAdapter.h"

#include <cstdint>
#include <utility>

#include "est/EstimateParasitics.h"
#include "odb/db.h"

namespace est {

FusionParasiticsAdapter::FusionParasiticsAdapter(
    EstimateParasitics* estimate_parasitics)
    : estimate_parasitics_(estimate_parasitics)
{
}

void FusionParasiticsAdapter::onDeltaFlush(const odb::ChangeSet& delta)
{
  if (estimate_parasitics_ == nullptr) {
    return;
  }
  odb::dbBlock* block = estimate_parasitics_->getBlock();
  if (block == nullptr) {
    return;
  }
  for (const uint32_t net_id : delta.dirty_net_ids) {
    if (odb::dbNet* db_net = odb::dbNet::getValidNet(block, net_id)) {
      estimate_parasitics_->parasiticsInvalid(db_net);
      if (!tx_stack_.empty()) {
        tx_stack_.back().tx_dirty_net_ids.push_back(net_id);
      }
    }
  }
}

void FusionParasiticsAdapter::onTxBegin(uint32_t)
{
  if (estimate_parasitics_ == nullptr) {
    return;
  }
  SavedState saved;
  saved.invalid_nets = estimate_parasitics_->sortedInvalidNets();
  saved.observer_nets = estimate_parasitics_->snapshotObserverEstimatedNets();
  tx_stack_.push_back(std::move(saved));
}

void FusionParasiticsAdapter::onTxCommit(uint32_t)
{
  if (!tx_stack_.empty()) {
    SavedState committed = std::move(tx_stack_.back());
    tx_stack_.pop_back();
    if (!tx_stack_.empty()) {
      auto& parent = tx_stack_.back().tx_dirty_net_ids;
      parent.insert(parent.end(),
                    committed.tx_dirty_net_ids.begin(),
                    committed.tx_dirty_net_ids.end());
    }
  }
}

void FusionParasiticsAdapter::onTxRollback(uint32_t)
{
  if (estimate_parasitics_ == nullptr || tx_stack_.empty()) {
    return;
  }
  const SavedState saved = std::move(tx_stack_.back());
  tx_stack_.pop_back();
  // If parasitics were already updated mid-tx (draining the invalid net set),
  // speculative RC values were written into STA; keep the rolled-back nets
  // invalidated so restored geometry/masters are re-extracted cleanly.
  const bool drained_mid_tx = !saved.tx_dirty_net_ids.empty()
                              && !estimate_parasitics_->hasParasiticsInvalid();
  estimate_parasitics_->restoreInvalidNets(saved.invalid_nets,
                                           saved.observer_nets);
  if (drained_mid_tx) {
    if (odb::dbBlock* block = estimate_parasitics_->getBlock()) {
      for (const uint32_t net_id : saved.tx_dirty_net_ids) {
        if (odb::dbNet* db_net = odb::dbNet::getValidNet(block, net_id)) {
          estimate_parasitics_->parasiticsInvalid(db_net);
        }
      }
    }
  }
}

}  // namespace est
