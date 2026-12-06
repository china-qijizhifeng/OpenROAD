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
    tx_stack_.pop_back();
  }
}

void FusionParasiticsAdapter::onTxRollback(uint32_t)
{
  if (estimate_parasitics_ == nullptr || tx_stack_.empty()) {
    return;
  }
  const SavedState saved = std::move(tx_stack_.back());
  tx_stack_.pop_back();
  estimate_parasitics_->restoreInvalidNets(saved.invalid_nets,
                                           saved.observer_nets);
}

}  // namespace est
