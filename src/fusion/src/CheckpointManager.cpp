// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/CheckpointManager.h"

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

#include "odb/db.h"
#include "odb/dbTypes.h"

namespace ord::fusion {

CheckpointManager::CheckpointManager(FusionContext& ctx) : ctx_(ctx)
{
  ctx_.deltaBus().addSubscriber(this);
}

CheckpointManager::~CheckpointManager()
{
  ctx_.deltaBus().removeSubscriber(this);
}

void CheckpointManager::onDeltaFlush(const odb::ChangeSet& delta)
{
  if (restoring_ || !has_active_base_) {
    return;
  }
  dirty_inst_ids_since_active_.insert(dirty_inst_ids_since_active_.end(),
                                      delta.dirty_inst_ids.begin(),
                                      delta.dirty_inst_ids.end());
}

bool CheckpointManager::saveCheckpoint(const std::string& name,
                                       const std::string& parent_name)
{
  if (name.empty() || ctx_.block() == nullptr) {
    return false;
  }
  if (ctx_.deltaBus().hasPending()) {
    (void) ctx_.deltaBus().flush();
  }

  const FusionStore& store = ctx_.store();
  const auto& geom = store.geom();
  const auto& analysis = store.analysis();
  const uint32_t num_rows = geom.inst_alive.size();

  // Fast incremental CoW save when branching directly from the currently active
  // baseline with identical instance row table dimensions.
  const bool can_incremental
      = has_active_base_ && active_base_.inst_alive.size() == num_rows
        && active_base_.live_inst_count == store.liveInstCount();

  CheckpointRecord rec;
  if (can_incremental) {
    rec = active_base_;  // O(num_pages) zero-copy CoW clone
    if (!dirty_inst_ids_since_active_.empty()) {
      std::sort(dirty_inst_ids_since_active_.begin(),
                dirty_inst_ids_since_active_.end());
      dirty_inst_ids_since_active_.erase(
          std::unique(dirty_inst_ids_since_active_.begin(),
                      dirty_inst_ids_since_active_.end()),
          dirty_inst_ids_since_active_.end());
      for (const uint32_t db_id : dirty_inst_ids_since_active_) {
        const InstHandle h = store.findInst(db_id);
        if (h.index == 0u || h.index >= num_rows) {
          continue;
        }
        const uint32_t r = h.index;
        rec.inst_lx.set(r, geom.inst_lx[r]);
        rec.inst_ly.set(r, geom.inst_ly[r]);
        rec.inst_orient.set(r, geom.inst_orient[r]);
        rec.inst_status.set(r, geom.inst_status[r]);
        rec.inst_db_id.set(r, geom.inst_db_id[r]);
        rec.inst_alive.set(r, geom.inst_alive[r]);
        odb::dbMaster* m = nullptr;
        if (geom.inst_alive[r] != 0u) {
          if (odb::dbInst* inst
              = odb::dbInst::getValidInst(ctx_.block(), db_id)) {
            m = inst->getMaster();
          }
        }
        rec.inst_master.set(r, m);
      }
    }
  } else {
    if (!parent_name.empty()) {
      const auto pit = checkpoints_.find(parent_name);
      if (pit != checkpoints_.end()) {
        rec = pit->second;  // O(num_pages) zero-copy CoW clone
      }
    }
    rec.inst_lx.syncFromColumn(geom.inst_lx);
    rec.inst_ly.syncFromColumn(geom.inst_ly);
    rec.inst_orient.syncFromColumn(geom.inst_orient);
    rec.inst_status.syncFromColumn(geom.inst_status);
    rec.inst_db_id.syncFromColumn(geom.inst_db_id);
    rec.inst_alive.syncFromColumn(geom.inst_alive);
    rec.inst_master.resize(num_rows, nullptr);
    for (uint32_t r = 1u; r < num_rows; ++r) {
      odb::dbMaster* m = nullptr;
      if (geom.inst_alive[r] != 0u) {
        if (odb::dbInst* inst
            = odb::dbInst::getValidInst(ctx_.block(), geom.inst_db_id[r])) {
          m = inst->getMaster();
        }
      }
      rec.inst_master.set(r, m);
    }
  }

  // Page-level memcmp sync preserves shared analysis pages while catching any
  // direct writes into FusionStore::mutableAnalysis().
  rec.net_worst_slack.syncFromColumn(analysis.net_worst_slack);
  rec.net_hold_slack.syncFromColumn(analysis.net_hold_slack);
  rec.net_total_cap.syncFromColumn(analysis.net_total_cap);
  rec.net_coupling_cap.syncFromColumn(analysis.net_coupling_cap);
  rec.net_rc_tier.syncFromColumn(analysis.net_rc_tier);
  rec.inst_pin_access_cost.syncFromColumn(analysis.inst_pin_access_cost);
  rec.live_inst_count = store.liveInstCount();

  // Retain O(num_pages) handle as active baseline; note that storing both in
  // checkpoints_[name] and active_base_ keeps page sharing accurate relative to
  // sibling checkpoints, so clear active_base_ on drop only if needed.
  checkpoints_[name] = rec;
  active_base_ = std::move(rec);
  has_active_base_ = true;
  dirty_inst_ids_since_active_.clear();
  return true;
}

bool CheckpointManager::restoreCheckpoint(const std::string& name)
{
  const auto it = checkpoints_.find(name);
  if (it == checkpoints_.end() || ctx_.block() == nullptr) {
    return false;
  }
  if (ctx_.deltaBus().hasPending()) {
    (void) ctx_.deltaBus().flush();
  }

  const CheckpointRecord& rec = it->second;
  const uint32_t num_rows = rec.inst_alive.size();
  const uint32_t num_pages = rec.inst_alive.pageCount();

  // Determine which 64-row pages can potentially differ from live ODB state.
  std::vector<uint8_t> page_dirty(num_pages, 1u);
  const bool can_page_skip
      = has_active_base_ && active_base_.inst_alive.size() == num_rows
        && ctx_.store().geom().inst_alive.size() == num_rows;

  if (can_page_skip) {
    for (uint32_t p = 0u; p < num_pages; ++p) {
      const bool same
          = rec.inst_lx.sharesPageWith(active_base_.inst_lx, p)
            && rec.inst_ly.sharesPageWith(active_base_.inst_ly, p)
            && rec.inst_orient.sharesPageWith(active_base_.inst_orient, p)
            && rec.inst_status.sharesPageWith(active_base_.inst_status, p)
            && rec.inst_master.sharesPageWith(active_base_.inst_master, p)
            && rec.inst_alive.sharesPageWith(active_base_.inst_alive, p);
      page_dirty[p] = same ? 0u : 1u;
    }
    for (const uint32_t db_id : dirty_inst_ids_since_active_) {
      const InstHandle h = ctx_.store().findInst(db_id);
      if (h.index != 0u && h.index < num_rows) {
        page_dirty[h.index / CowSlab<int32_t>::kElementsPerPage] = 1u;
      }
    }
  }

  // Restore live instances from dirty pages in canonical dbId order.
  struct RestoreRow
  {
    uint32_t db_id;
    uint32_t row;
  };
  std::vector<RestoreRow> rows;
  for (uint32_t p = 0u; p < num_pages; ++p) {
    if (page_dirty[p] == 0u) {
      continue;
    }
    const uint32_t begin = std::max(1u, p * CowSlab<int32_t>::kElementsPerPage);
    const uint32_t end
        = std::min(num_rows, (p + 1u) * CowSlab<int32_t>::kElementsPerPage);
    for (uint32_t r = begin; r < end; ++r) {
      if (rec.inst_alive[r] != 0u) {
        rows.push_back({rec.inst_db_id[r], r});
      }
    }
  }
  std::sort(
      rows.begin(), rows.end(), [](const RestoreRow& a, const RestoreRow& b) {
        return a.db_id < b.db_id;
      });

  restoring_ = true;
  for (const RestoreRow& item : rows) {
    odb::dbInst* inst = odb::dbInst::getValidInst(ctx_.block(), item.db_id);
    if (inst == nullptr) {
      continue;
    }
    const odb::dbPlacementStatus target_status(
        static_cast<odb::dbPlacementStatus::Value>(rec.inst_status[item.row]));
    if (inst->isFixed() && !target_status.isFixed()) {
      inst->setPlacementStatus(target_status);
    }

    odb::dbMaster* target_master = rec.inst_master[item.row];
    if (target_master != nullptr && inst->getMaster() != target_master) {
      inst->swapMaster(target_master);
    }

    const odb::dbOrientType target_orient(
        static_cast<odb::dbOrientType::Value>(rec.inst_orient[item.row]));
    if (inst->getOrient() != target_orient) {
      inst->setLocationOrient(target_orient);
    }
    const int32_t lx = rec.inst_lx[item.row];
    const int32_t ly = rec.inst_ly[item.row];
    if (inst->getLocation().x() != lx || inst->getLocation().y() != ly) {
      inst->setLocation(lx, ly);
    }
    if (inst->getPlacementStatus() != target_status) {
      inst->setPlacementStatus(target_status);
    }
  }

  if (ctx_.deltaBus().hasPending()) {
    (void) ctx_.deltaBus().flush();
  }
  restoring_ = false;

  auto& analysis = ctx_.store().mutableAnalysis();
  rec.net_worst_slack.copyToColumn(analysis.net_worst_slack);
  rec.net_hold_slack.copyToColumn(analysis.net_hold_slack);
  rec.net_total_cap.copyToColumn(analysis.net_total_cap);
  rec.net_coupling_cap.copyToColumn(analysis.net_coupling_cap);
  rec.net_rc_tier.copyToColumn(analysis.net_rc_tier);
  rec.inst_pin_access_cost.copyToColumn(analysis.inst_pin_access_cost);

  active_base_ = rec;
  has_active_base_ = true;
  dirty_inst_ids_since_active_.clear();
  return true;
}

bool CheckpointManager::dropCheckpoint(const std::string& name)
{
  return checkpoints_.erase(name) > 0u;
}

bool CheckpointManager::hasCheckpoint(const std::string& name) const
{
  return checkpoints_.find(name) != checkpoints_.end();
}

std::vector<std::string> CheckpointManager::checkpointNames() const
{
  std::vector<std::string> names;
  names.reserve(checkpoints_.size());
  for (const auto& [name, _] : checkpoints_) {
    names.push_back(name);
  }
  return names;
}

CheckpointStats CheckpointManager::stats(const std::string& name) const
{
  CheckpointStats s;
  const auto it = checkpoints_.find(name);
  if (it == checkpoints_.end()) {
    return s;
  }
  const CheckpointRecord& rec = it->second;
  // Measure structural sharing strictly among named checkpoints (excluding
  // active_base_).
  auto count_named_sharing = [&](const auto& member_ptr) {
    const auto& slab = rec.*member_ptr;
    const uint32_t np = slab.pageCount();
    s.total_pages += np;
    for (uint32_t p = 0u; p < np; ++p) {
      bool shared_with_other_ckpt = false;
      for (const auto& [other_name, other_rec] : checkpoints_) {
        if (other_name == name) {
          continue;
        }
        if (slab.sharesPageWith(other_rec.*member_ptr, p)) {
          shared_with_other_ckpt = true;
          break;
        }
      }
      if (shared_with_other_ckpt) {
        ++s.shared_pages;
      } else {
        ++s.unique_pages;
      }
    }
  };
  count_named_sharing(&CheckpointRecord::inst_lx);
  count_named_sharing(&CheckpointRecord::inst_ly);
  count_named_sharing(&CheckpointRecord::inst_orient);
  count_named_sharing(&CheckpointRecord::inst_status);
  count_named_sharing(&CheckpointRecord::inst_db_id);
  count_named_sharing(&CheckpointRecord::inst_alive);
  count_named_sharing(&CheckpointRecord::inst_master);
  count_named_sharing(&CheckpointRecord::net_worst_slack);
  count_named_sharing(&CheckpointRecord::net_hold_slack);
  count_named_sharing(&CheckpointRecord::net_total_cap);
  count_named_sharing(&CheckpointRecord::net_coupling_cap);
  count_named_sharing(&CheckpointRecord::net_rc_tier);
  count_named_sharing(&CheckpointRecord::inst_pin_access_cost);
  s.live_inst_count = rec.live_inst_count;
  return s;
}

}  // namespace ord::fusion
