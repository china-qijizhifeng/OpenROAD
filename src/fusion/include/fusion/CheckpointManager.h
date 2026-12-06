// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "fusion/CowSlab.h"
#include "fusion/FusionTx.h"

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
// Each checkpoint branches structurally from an optional parent checkpoint so
// unmodified 64-element pages remain shared across sibling branches via
// CowSlab<T>, while restoring a checkpoint atomically brings both ODB and
// FusionStore (plus all dbDeltaBus subscribers) back to the saved state.
class CheckpointManager
{
 public:
  explicit CheckpointManager(FusionContext& ctx);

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
  struct InstMasterEntry
  {
    uint32_t db_inst_id = 0;
    odb::dbMaster* master = nullptr;
  };

  struct CheckpointRecord
  {
    CowSlab<int32_t> inst_lx;
    CowSlab<int32_t> inst_ly;
    CowSlab<uint8_t> inst_orient;
    CowSlab<uint8_t> inst_status;
    CowSlab<uint32_t> inst_db_id;
    CowSlab<uint8_t> inst_alive;

    CowSlab<float> net_worst_slack;
    CowSlab<float> net_hold_slack;
    CowSlab<float> net_total_cap;
    CowSlab<float> net_coupling_cap;
    CowSlab<uint8_t> net_rc_tier;
    CowSlab<float> inst_pin_access_cost;

    std::vector<InstMasterEntry> inst_masters;
    uint32_t live_inst_count = 0;
  };

  FusionContext& ctx_;
  std::map<std::string, CheckpointRecord> checkpoints_;
};

}  // namespace ord::fusion
