// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/CheckpointManager.h"

#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "odb/db.h"
#include "odb/dbTypes.h"

namespace ord::fusion {

CheckpointManager::CheckpointManager(FusionContext& ctx) : ctx_(ctx)
{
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

  CheckpointRecord rec;
  if (!parent_name.empty()) {
    const auto pit = checkpoints_.find(parent_name);
    if (pit != checkpoints_.end()) {
      rec = pit->second;  // O(num_pages) zero-copy CoW clone
      rec.inst_masters.clear();
    }
  }

  const FusionStore& store = ctx_.store();
  const auto& geom = store.geom();
  const auto& analysis = store.analysis();

  rec.inst_lx.syncFromColumn(geom.inst_lx);
  rec.inst_ly.syncFromColumn(geom.inst_ly);
  rec.inst_orient.syncFromColumn(geom.inst_orient);
  rec.inst_status.syncFromColumn(geom.inst_status);
  rec.inst_db_id.syncFromColumn(geom.inst_db_id);
  rec.inst_alive.syncFromColumn(geom.inst_alive);

  rec.net_worst_slack.syncFromColumn(analysis.net_worst_slack);
  rec.net_hold_slack.syncFromColumn(analysis.net_hold_slack);
  rec.net_total_cap.syncFromColumn(analysis.net_total_cap);
  rec.net_coupling_cap.syncFromColumn(analysis.net_coupling_cap);
  rec.net_rc_tier.syncFromColumn(analysis.net_rc_tier);
  rec.inst_pin_access_cost.syncFromColumn(analysis.inst_pin_access_cost);

  rec.live_inst_count = store.liveInstCount();
  const uint32_t num_rows = geom.inst_alive.size();
  rec.inst_masters.reserve(rec.live_inst_count);
  for (uint32_t r = 1u; r < num_rows; ++r) {
    if (geom.inst_alive[r] == 0u) {
      continue;
    }
    const uint32_t db_id = geom.inst_db_id[r];
    if (odb::dbInst* inst = odb::dbInst::getValidInst(ctx_.block(), db_id)) {
      rec.inst_masters.push_back({db_id, inst->getMaster()});
    }
  }
  std::sort(rec.inst_masters.begin(),
            rec.inst_masters.end(),
            [](const InstMasterEntry& a, const InstMasterEntry& b) {
              return a.db_inst_id < b.db_inst_id;
            });

  checkpoints_[name] = std::move(rec);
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
  std::unordered_map<uint32_t, odb::dbMaster*> master_by_id;
  master_by_id.reserve(rec.inst_masters.size());
  for (const InstMasterEntry& e : rec.inst_masters) {
    master_by_id[e.db_inst_id] = e.master;
  }

  // Restore live instances in canonical dbId order.
  struct RestoreRow
  {
    uint32_t db_id;
    uint32_t row;
  };
  std::vector<RestoreRow> rows;
  rows.reserve(rec.live_inst_count);
  for (uint32_t r = 1u; r < rec.inst_alive.size(); ++r) {
    if (rec.inst_alive[r] != 0u) {
      rows.push_back({rec.inst_db_id[r], r});
    }
  }
  std::sort(
      rows.begin(), rows.end(), [](const RestoreRow& a, const RestoreRow& b) {
        return a.db_id < b.db_id;
      });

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

    const auto mit = master_by_id.find(item.db_id);
    if (mit != master_by_id.end() && mit->second != nullptr
        && inst->getMaster() != mit->second) {
      inst->swapMaster(mit->second);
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

  auto& analysis = ctx_.store().mutableAnalysis();
  rec.net_worst_slack.copyToColumn(analysis.net_worst_slack);
  rec.net_hold_slack.copyToColumn(analysis.net_hold_slack);
  rec.net_total_cap.copyToColumn(analysis.net_total_cap);
  rec.net_coupling_cap.copyToColumn(analysis.net_coupling_cap);
  rec.net_rc_tier.copyToColumn(analysis.net_rc_tier);
  rec.inst_pin_access_cost.copyToColumn(analysis.inst_pin_access_cost);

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
  auto add_slab = [&](const auto& slab) {
    s.total_pages += slab.pageCount();
    s.shared_pages += slab.sharedPageCount();
    s.unique_pages += slab.uniquePageCount();
  };
  add_slab(rec.inst_lx);
  add_slab(rec.inst_ly);
  add_slab(rec.inst_orient);
  add_slab(rec.inst_status);
  add_slab(rec.inst_db_id);
  add_slab(rec.inst_alive);
  add_slab(rec.net_worst_slack);
  add_slab(rec.net_hold_slack);
  add_slab(rec.net_total_cap);
  add_slab(rec.net_coupling_cap);
  add_slab(rec.net_rc_tier);
  add_slab(rec.inst_pin_access_cost);
  s.live_inst_count = rec.live_inst_count;
  return s;
}

}  // namespace ord::fusion
