// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "fusion/CowSlab.h"
#include "fusion/FusionTx.h"
#include "odb/dbDeltaBus.h"

namespace odb {
class dbMaster;
}  // namespace odb

namespace ord::fusion {

struct CheckpointStats
{
  uint32_t total_pages = 0;
  uint32_t shared_pages = 0;
  uint32_t unique_pages = 0;
  uint32_t live_inst_count = 0;
};

// In-memory Copy-on-Write checkpoint manager for rapid multi-branch
// exploration without disk ODB serialization.
//
// Subscribes to ctx.deltaBus() to track dirty instance IDs since the last
// checkpoint save/restore. Saving a branch patches only dirty instance rows
// onto a zero-copy CoW clone of the parent, and restoring skips unmodified
// 64-element pages in O(1) via shared_ptr page-pointer comparison.
class CheckpointManager : public odb::IDeltaSubscriber
{
 public:
  explicit CheckpointManager(FusionContext& ctx);
  ~CheckpointManager() override;

  CheckpointManager(const CheckpointManager&) = delete;
  CheckpointManager& operator=(const CheckpointManager&) = delete;

  // odb::IDeltaSubscriber
  uint32_t interestMask() const override
  {
    return odb::DeltaMask::kPlacement | odb::DeltaMask::kMasterSwap
           | odb::DeltaMask::kConnectivity;
  }
  void onDeltaFlush(const odb::ChangeSet& delta) override;

  // Saves current ODB + FusionStore state under `name`. If `parent_name` names
  // an existing checkpoint, CoW column slabs start as zero-copy clones of the
  // parent and only copy pages whose values changed.
  bool saveCheckpoint(const std::string& name,
                      const std::string& parent_name = "");

  // Restores live ODB instance placement/orientation/master and FusionStore
  // analysis columns from checkpoint `name`, flushing dbDeltaBus cleanly.
  bool restoreCheckpoint(const std::string& name);

  bool dropCheckpoint(const std::string& name);
  bool hasCheckpoint(const std::string& name) const;
  std::vector<std::string> checkpointNames() const;
  CheckpointStats stats(const std::string& name) const;

 private:
  struct CheckpointRecord
  {
    CowSlab<int32_t> inst_lx;
    CowSlab<int32_t> inst_ly;
    CowSlab<uint8_t> inst_orient;
    CowSlab<uint8_t> inst_status;
    CowSlab<uint32_t> inst_db_id;
    CowSlab<uint8_t> inst_alive;
    CowSlab<odb::dbMaster*> inst_master;

    CowSlab<float> net_worst_slack;
    CowSlab<float> net_hold_slack;
    CowSlab<float> net_total_cap;
    CowSlab<float> net_coupling_cap;
    CowSlab<uint8_t> net_rc_tier;
    CowSlab<float> inst_pin_access_cost;

    uint32_t live_inst_count = 0;
  };

  FusionContext& ctx_;
  std::map<std::string, CheckpointRecord> checkpoints_;

  // Active CoW baseline corresponding to the last saved or restored state, plus
  // ODB instance IDs dirtied since that point.
  bool has_active_base_ = false;
  bool restoring_ = false;
  CheckpointRecord active_base_;
  std::vector<uint32_t> dirty_inst_ids_since_active_;
};

}  // namespace ord::fusion
