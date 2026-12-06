// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/FusionTx.h"

#include <algorithm>
#include <cstdint>
#include <vector>

#include "odb/db.h"
#include "odb/dbDeltaBus.h"

namespace ord::fusion {

FusionContext::FusionContext(odb::dbBlock* block)
{
  bind(block);
}

FusionContext::~FusionContext()
{
  unbind();
}

void FusionContext::bind(odb::dbBlock* block)
{
  if (block_ == block) {
    return;
  }
  unbind();
  block_ = block;
  if (block_ != nullptr) {
    store_.syncFromBlock(block_);
    delta_bus_.attach(block_);
    delta_bus_.addSubscriber(&store_);
  }
}

void FusionContext::unbind()
{
  delta_bus_.removeSubscriber(&store_);
  delta_bus_.detach();
  block_ = nullptr;
}

void FusionContext::registerParticipant(IFusionTxParticipant* participant)
{
  if (participant == nullptr) {
    return;
  }
  if (std::find(participants_.begin(), participants_.end(), participant)
      == participants_.end()) {
    participants_.push_back(participant);
  }
}

void FusionContext::unregisterParticipant(IFusionTxParticipant* participant)
{
  participants_.erase(
      std::remove(participants_.begin(), participants_.end(), participant),
      participants_.end());
}

FusionTx::FusionTx(FusionContext& ctx, const uint32_t scope_mask)
    : ctx_(ctx), scope_mask_(scope_mask)
{
  depth_ = ++ctx_.tx_depth_;
  ctx_.delta_bus_.pushTxCapture();

  if (ctx_.block_ != nullptr && hasScope(scope_mask_, TxScope::kNetlistOnly)) {
    odb::dbDatabase::beginEco(ctx_.block_);
  }

  for (IFusionTxParticipant* p : ctx_.participants_) {
    if (p != nullptr && (p->scopeMask() & scope_mask_) != 0u) {
      active_participants_.push_back(p);
      p->onTxBegin(depth_);
    }
  }
}

FusionTx::~FusionTx()
{
  if (!finalized_) {
    rollback();
  }
}

void FusionTx::commit()
{
  if (finalized_) {
    return;
  }
  finalized_ = true;

  for (auto it = active_participants_.rbegin();
       it != active_participants_.rend();
       ++it) {
    (*it)->onTxCommit(depth_);
  }

  if (ctx_.block_ != nullptr && hasScope(scope_mask_, TxScope::kNetlistOnly)) {
    odb::dbDatabase::commitEco(ctx_.block_);
  }

  ctx_.delta_bus_.commitTxCapture();
  --ctx_.tx_depth_;

  // Top-level commit flushes pending deltas atomically to FusionStore and
  // downstream subscribers.
  if (ctx_.tx_depth_ == 0u && ctx_.delta_bus_.hasPending()) {
    (void) ctx_.delta_bus_.flush();
  }
}

void FusionTx::rollback()
{
  if (finalized_) {
    return;
  }
  finalized_ = true;

  const odb::dbDeltaBus::TxCapture captured = ctx_.delta_bus_.popTxCapture();

  // Revert downstream engine participants in strict reverse registration order
  // (e.g. DR -> GR -> Est -> DPL) before undoing ODB.
  for (auto it = active_participants_.rbegin();
       it != active_participants_.rend();
       ++it) {
    (*it)->onTxRollback(depth_);
  }

  if (ctx_.block_ != nullptr && hasScope(scope_mask_, TxScope::kNetlistOnly)) {
    odb::dbDatabase::undoEco(ctx_.block_);
  }

  // Re-inject all inst/net IDs touched during this transaction so subscribers
  // (including FusionStore) re-sync fields that dbJournal::undo restores
  // directly without firing ODB callbacks (e.g. orientation and placement
  // status flags in undo_updateInstField).
  const uint32_t resync_mask
      = captured.mask != 0u
            ? captured.mask
            : (odb::DeltaMask::kPlacement | odb::DeltaMask::kConnectivity);
  for (const uint32_t inst_id : captured.inst_ids) {
    ctx_.delta_bus_.markInstDirty(inst_id, resync_mask);
  }
  for (const uint32_t net_id : captured.net_ids) {
    ctx_.delta_bus_.markNetDirty(net_id, resync_mask);
  }

  --ctx_.tx_depth_;

  if (ctx_.delta_bus_.hasPending()) {
    (void) ctx_.delta_bus_.flush();
  }
}

}  // namespace ord::fusion
