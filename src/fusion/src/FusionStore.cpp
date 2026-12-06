// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/FusionStore.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

namespace ord::fusion {

namespace {

uint8_t computeInstFlags(odb::dbInst* inst)
{
  uint8_t flags = kInstNone;
  const odb::dbPlacementStatus status = inst->getPlacementStatus();
  if (status.isPlaced()) {
    flags |= kInstPlaced;
  }
  if (status.isFixed()) {
    flags |= kInstFixed;
  }
  if (odb::dbMaster* master = inst->getMaster()) {
    if (master->isBlock()) {
      flags |= kInstMacro;
    }
  }
  if (inst->isDoNotTouch()) {
    flags |= kInstDontTouch;
  }
  return flags;
}

std::pair<int32_t, int32_t> computeITermLocation(odb::dbITerm* iterm,
                                                 odb::dbInst* inst)
{
  int x = 0;
  int y = 0;
  if (iterm->getAvgXY(&x, &y)) {
    return {x, y};
  }
  if (inst != nullptr) {
    const odb::Point loc = inst->getLocation();
    return {loc.x(), loc.y()};
  }
  return {0, 0};
}

}  // namespace

FusionStore::FusionStore(odb::dbBlock* block)
{
  syncFromBlock(block);
}

void FusionStore::initSentinelRows()
{
  geom_.inst_lx.resize(1, 0);
  geom_.inst_ly.resize(1, 0);
  geom_.inst_w.resize(1, 0);
  geom_.inst_h.resize(1, 0);
  geom_.inst_orient.resize(1, 0);
  geom_.inst_status.resize(1, 0);
  geom_.inst_flags.resize(1, 0);
  geom_.inst_master_id.resize(1, 0);
  geom_.inst_db_id.resize(1, 0);
  geom_.inst_generation.resize(1, 0);
  geom_.inst_alive.resize(1, 0);

  geom_.pin_x.resize(1, 0);
  geom_.pin_y.resize(1, 0);
  geom_.pin_db_id.resize(1, 0);
  geom_.pin_generation.resize(1, 0);
  geom_.pin_alive.resize(1, 0);

  geom_.net_db_id.resize(1, 0);
  geom_.net_generation.resize(1, 0);
  geom_.net_alive.resize(1, 0);

  analysis_.net_worst_slack.resize(1, std::numeric_limits<float>::infinity());
  analysis_.net_hold_slack.resize(1, std::numeric_limits<float>::infinity());
  analysis_.net_rs_weight.resize(1, 1.0f);
  analysis_.net_total_cap.resize(1, 0.0f);
  analysis_.net_coupling_cap.resize(1, 0.0f);
  analysis_.net_rc_tier.resize(1, static_cast<uint8_t>(ParasiticTier::kNone));
  analysis_.inst_ir_drop.resize(1, 0.0f);
  analysis_.inst_pin_access_cost.resize(1, 0.0f);
}

uint32_t FusionStore::allocateInstRow(const uint32_t db_inst_id)
{
  if (db_inst_id < db_inst_id_to_row_.size()
      && db_inst_id_to_row_[db_inst_id] != 0u) {
    return db_inst_id_to_row_[db_inst_id];
  }
  uint32_t row = 0;
  if (!free_inst_rows_.empty()) {
    row = free_inst_rows_.back();
    free_inst_rows_.pop_back();
    geom_.inst_generation[row] += 1u;
    geom_.inst_w[row] = 0;
    geom_.inst_h[row] = 0;
  } else {
    row = geom_.inst_db_id.size();
    geom_.inst_lx.push_back(0);
    geom_.inst_ly.push_back(0);
    geom_.inst_w.push_back(0);
    geom_.inst_h.push_back(0);
    geom_.inst_orient.push_back(0);
    geom_.inst_status.push_back(0);
    geom_.inst_flags.push_back(0);
    geom_.inst_master_id.push_back(0);
    geom_.inst_db_id.push_back(0);
    geom_.inst_generation.push_back(1u);
    geom_.inst_alive.push_back(0);
    analysis_.inst_ir_drop.push_back(0.0f);
    analysis_.inst_pin_access_cost.push_back(0.0f);
  }
  if (db_inst_id >= db_inst_id_to_row_.size()) {
    db_inst_id_to_row_.resize(db_inst_id + 1u, 0u);
  }
  db_inst_id_to_row_[db_inst_id] = row;
  geom_.inst_db_id[row] = db_inst_id;
  geom_.inst_alive[row] = 1u;
  ++live_inst_count_;
  return row;
}

void FusionStore::releaseInstRow(const uint32_t db_inst_id)
{
  if (db_inst_id >= db_inst_id_to_row_.size()) {
    return;
  }
  const uint32_t row = db_inst_id_to_row_[db_inst_id];
  if (row == 0u || geom_.inst_alive[row] == 0u) {
    return;
  }
  db_inst_id_to_row_[db_inst_id] = 0u;
  live_total_area_dbu2_
      -= static_cast<int64_t>(geom_.inst_w[row]) * geom_.inst_h[row];
  geom_.inst_w[row] = 0;
  geom_.inst_h[row] = 0;
  geom_.inst_alive[row] = 0u;
  geom_.inst_db_id[row] = 0u;
  geom_.inst_generation[row] += 1u;
  free_inst_rows_.push_back(row);
  --live_inst_count_;
}

uint32_t FusionStore::allocateNetRow(const uint32_t db_net_id)
{
  if (db_net_id < db_net_id_to_row_.size()
      && db_net_id_to_row_[db_net_id] != 0u) {
    return db_net_id_to_row_[db_net_id];
  }
  uint32_t row = 0;
  if (!free_net_rows_.empty()) {
    row = free_net_rows_.back();
    free_net_rows_.pop_back();
    geom_.net_generation[row] += 1u;
  } else {
    row = geom_.net_db_id.size();
    geom_.net_db_id.push_back(0);
    geom_.net_generation.push_back(1u);
    geom_.net_alive.push_back(0);
    analysis_.net_worst_slack.push_back(std::numeric_limits<float>::infinity());
    analysis_.net_hold_slack.push_back(std::numeric_limits<float>::infinity());
    analysis_.net_rs_weight.push_back(1.0f);
    analysis_.net_total_cap.push_back(0.0f);
    analysis_.net_coupling_cap.push_back(0.0f);
    analysis_.net_rc_tier.push_back(static_cast<uint8_t>(ParasiticTier::kNone));
  }
  if (db_net_id >= db_net_id_to_row_.size()) {
    db_net_id_to_row_.resize(db_net_id + 1u, 0u);
  }
  db_net_id_to_row_[db_net_id] = row;
  geom_.net_db_id[row] = db_net_id;
  geom_.net_alive[row] = 1u;
  ++live_net_count_;
  return row;
}

void FusionStore::releaseNetRow(const uint32_t db_net_id)
{
  if (db_net_id >= db_net_id_to_row_.size()) {
    return;
  }
  const uint32_t row = db_net_id_to_row_[db_net_id];
  if (row == 0u || geom_.net_alive[row] == 0u) {
    return;
  }
  db_net_id_to_row_[db_net_id] = 0u;
  geom_.net_alive[row] = 0u;
  geom_.net_db_id[row] = 0u;
  geom_.net_generation[row] += 1u;
  free_net_rows_.push_back(row);
  --live_net_count_;
}

void FusionStore::writeInstRow(const uint32_t row, odb::dbInst* inst)
{
  const int64_t prev_area
      = static_cast<int64_t>(geom_.inst_w[row]) * geom_.inst_h[row];
  const odb::Rect bbox = inst->getBBox()->getBox();
  geom_.inst_lx[row] = bbox.xMin();
  geom_.inst_ly[row] = bbox.yMin();
  geom_.inst_w[row] = bbox.dx();
  geom_.inst_h[row] = bbox.dy();
  live_total_area_dbu2_
      += (static_cast<int64_t>(bbox.dx()) * bbox.dy()) - prev_area;
  geom_.inst_orient[row] = static_cast<uint8_t>(inst->getOrient().getValue());
  geom_.inst_status[row]
      = static_cast<uint8_t>(inst->getPlacementStatus().getValue());
  geom_.inst_flags[row] = computeInstFlags(inst);
  odb::dbMaster* master = inst->getMaster();
  geom_.inst_master_id[row] = master != nullptr ? master->getId() : 0u;
}

void FusionStore::refreshInstPins(const uint32_t inst_row, odb::dbInst* inst)
{
  if (inst == nullptr || inst_row == 0u
      || inst_row + 1u >= topo_.inst_pin_offsets.size()) {
    return;
  }
  const uint32_t begin = topo_.inst_pin_offsets[inst_row];
  const uint32_t end = topo_.inst_pin_offsets[inst_row + 1u];
  uint32_t cursor = begin;
  for (odb::dbITerm* iterm : inst->getITerms()) {
    if (cursor >= end) {
      break;
    }
    const uint32_t pin_row = topo_.inst_pins[cursor++];
    const auto [px, py] = computeITermLocation(iterm, inst);
    geom_.pin_x[pin_row] = px;
    geom_.pin_y[pin_row] = py;
  }
}

void FusionStore::rebuildTopologyCSR()
{
  ++csr_rebuild_count_;
  const uint32_t num_inst_rows = geom_.inst_db_id.size();
  const uint32_t num_net_rows = geom_.net_db_id.size();

  topo_.inst_pin_offsets.resize(num_inst_rows + 1u, 0u);
  topo_.net_pin_offsets.resize(num_net_rows + 1u, 0u);
  std::fill_n(topo_.inst_pin_offsets.data(), num_inst_rows + 1u, 0u);
  std::fill_n(topo_.net_pin_offsets.data(), num_net_rows + 1u, 0u);

  geom_.pin_x.resize(1, 0);
  geom_.pin_y.resize(1, 0);
  geom_.pin_db_id.resize(1, 0);
  geom_.pin_generation.resize(1, 0);
  geom_.pin_alive.resize(1, 0);
  topo_.pin_to_inst.resize(1, 0);
  topo_.pin_to_net.resize(1, 0);
  live_pin_count_ = 0u;

  if (block_ == nullptr) {
    topo_.inst_pins.clear();
    topo_.net_pins.clear();
    topo_.topo_epoch = synced_epoch_;
    return;
  }

  // Gather live instances sorted by canonical dbId for deterministic pin rows.
  std::vector<std::pair<uint32_t, uint32_t>> insts;
  insts.reserve(live_inst_count_);
  for (uint32_t row = 1u; row < num_inst_rows; ++row) {
    if (geom_.inst_alive[row] != 0u) {
      insts.emplace_back(geom_.inst_db_id[row], row);
    }
  }
  std::sort(insts.begin(), insts.end());

  std::vector<uint32_t> net_degree(num_net_rows, 0u);
  std::vector<uint32_t> inst_degree(num_inst_rows, 0u);

  struct PinRecord
  {
    uint32_t inst_row;
    uint32_t net_row;
    uint32_t db_id;
    int32_t x;
    int32_t y;
  };
  std::vector<PinRecord> records;

  for (const auto& [inst_db_id, inst_row] : insts) {
    odb::dbInst* inst = odb::dbInst::getValidInst(block_, inst_db_id);
    if (inst == nullptr) {
      continue;
    }
    for (odb::dbITerm* iterm : inst->getITerms()) {
      uint32_t net_row = 0u;
      if (odb::dbNet* net = iterm->getNet()) {
        const uint32_t net_db_id = net->getId();
        if (net_db_id < db_net_id_to_row_.size()) {
          net_row = db_net_id_to_row_[net_db_id];
        }
      }
      const auto [px, py] = computeITermLocation(iterm, inst);
      records.push_back({inst_row, net_row, iterm->getId(), px, py});
      inst_degree[inst_row] += 1u;
      if (net_row != 0u) {
        net_degree[net_row] += 1u;
      }
    }
  }

  const uint32_t num_pins = static_cast<uint32_t>(records.size());
  geom_.pin_x.resize(num_pins + 1u, 0);
  geom_.pin_y.resize(num_pins + 1u, 0);
  geom_.pin_db_id.resize(num_pins + 1u, 0);
  geom_.pin_generation.resize(num_pins + 1u, 1u);
  geom_.pin_alive.resize(num_pins + 1u, 0);
  topo_.pin_to_inst.resize(num_pins + 1u, 0);
  topo_.pin_to_net.resize(num_pins + 1u, 0);

  uint32_t total_inst_pins = 0u;
  for (uint32_t r = 0u; r < num_inst_rows; ++r) {
    topo_.inst_pin_offsets[r] = total_inst_pins;
    total_inst_pins += inst_degree[r];
  }
  topo_.inst_pin_offsets[num_inst_rows] = total_inst_pins;
  topo_.inst_pins.resize(total_inst_pins, 0u);

  uint32_t total_net_pins = 0u;
  for (uint32_t r = 0u; r < num_net_rows; ++r) {
    topo_.net_pin_offsets[r] = total_net_pins;
    total_net_pins += net_degree[r];
  }
  topo_.net_pin_offsets[num_net_rows] = total_net_pins;
  topo_.net_pins.resize(total_net_pins, 0u);

  std::vector<uint32_t> inst_cursor(
      topo_.inst_pin_offsets.data(),
      topo_.inst_pin_offsets.data() + num_inst_rows);
  std::vector<uint32_t> net_cursor(topo_.net_pin_offsets.data(),
                                   topo_.net_pin_offsets.data() + num_net_rows);

  for (uint32_t i = 0u; i < num_pins; ++i) {
    const uint32_t pin_row = i + 1u;
    const PinRecord& rec = records[i];
    geom_.pin_x[pin_row] = rec.x;
    geom_.pin_y[pin_row] = rec.y;
    geom_.pin_db_id[pin_row] = rec.db_id;
    geom_.pin_generation[pin_row] = static_cast<uint32_t>(csr_rebuild_count_);
    geom_.pin_alive[pin_row] = 1u;
    topo_.pin_to_inst[pin_row] = rec.inst_row;
    topo_.pin_to_net[pin_row] = rec.net_row;

    topo_.inst_pins[inst_cursor[rec.inst_row]++] = pin_row;
    if (rec.net_row != 0u) {
      topo_.net_pins[net_cursor[rec.net_row]++] = pin_row;
    }
  }

  live_pin_count_ = num_pins;
  topo_.topo_epoch = synced_epoch_;
  geom_.pin_x.setVersionEpoch(synced_epoch_);
  geom_.pin_y.setVersionEpoch(synced_epoch_);
}

void FusionStore::syncFromBlock(odb::dbBlock* block)
{
  block_ = block;
  synced_epoch_ = 0u;
  db_inst_id_to_row_.clear();
  db_net_id_to_row_.clear();
  free_inst_rows_.clear();
  free_net_rows_.clear();
  live_inst_count_ = 0u;
  live_net_count_ = 0u;
  live_pin_count_ = 0u;
  live_total_area_dbu2_ = 0;

  initSentinelRows();
  if (block_ == nullptr) {
    rebuildTopologyCSR();
    return;
  }

  std::vector<odb::dbNet*> nets;
  for (odb::dbNet* net : block_->getNets()) {
    nets.push_back(net);
  }
  std::sort(nets.begin(), nets.end(), [](odb::dbNet* a, odb::dbNet* b) {
    return a->getId() < b->getId();
  });
  for (odb::dbNet* net : nets) {
    allocateNetRow(net->getId());
  }

  std::vector<odb::dbInst*> insts;
  for (odb::dbInst* inst : block_->getInsts()) {
    insts.push_back(inst);
  }
  std::sort(insts.begin(), insts.end(), [](odb::dbInst* a, odb::dbInst* b) {
    return a->getId() < b->getId();
  });
  for (odb::dbInst* inst : insts) {
    const uint32_t row = allocateInstRow(inst->getId());
    writeInstRow(row, inst);
  }

  geom_.geom_epoch = synced_epoch_;
  analysis_.timing_epoch = synced_epoch_;
  rebuildTopologyCSR();
}

void FusionStore::onDeltaFlush(const odb::ChangeSet& delta)
{
  if (block_ == nullptr || delta.empty()) {
    return;
  }

  synced_epoch_ = delta.to_epoch;
  ++incremental_update_count_;

  bool need_csr_rebuild
      = odb::hasDelta(delta.mask, odb::DeltaMask::kConnectivity)
        || !delta.created_inst_ids.empty() || !delta.destroyed_inst_ids.empty()
        || !delta.created_net_ids.empty() || !delta.destroyed_net_ids.empty();

  // Reconcile destroyed nets/insts first, checking live ODB state in case an
  // object ID was destroyed and recreated within the same batch or rollback.
  for (const uint32_t net_id : delta.destroyed_net_ids) {
    if (odb::dbNet::getValidNet(block_, net_id) == nullptr) {
      releaseNetRow(net_id);
      need_csr_rebuild = true;
    }
  }
  for (const uint32_t inst_id : delta.destroyed_inst_ids) {
    if (odb::dbInst::getValidInst(block_, inst_id) == nullptr) {
      releaseInstRow(inst_id);
      need_csr_rebuild = true;
    }
  }

  for (const uint32_t net_id : delta.created_net_ids) {
    if (odb::dbNet::getValidNet(block_, net_id) != nullptr) {
      allocateNetRow(net_id);
      need_csr_rebuild = true;
    }
  }
  for (const uint32_t inst_id : delta.created_inst_ids) {
    if (odb::dbInst* inst = odb::dbInst::getValidInst(block_, inst_id)) {
      const uint32_t row = allocateInstRow(inst_id);
      writeInstRow(row, inst);
      need_csr_rebuild = true;
    }
  }

  // Reconcile all dirty net IDs (handles rollback undo where IDs may appear or
  // disappear without explicit created/destroyed lists).
  for (const uint32_t net_id : delta.dirty_net_ids) {
    odb::dbNet* net = odb::dbNet::getValidNet(block_, net_id);
    const bool present_in_store
        = net_id < db_net_id_to_row_.size() && db_net_id_to_row_[net_id] != 0u;
    if (net != nullptr && !present_in_store) {
      allocateNetRow(net_id);
      need_csr_rebuild = true;
    } else if (net == nullptr && present_in_store) {
      releaseNetRow(net_id);
      need_csr_rebuild = true;
    }
  }

  // Reconcile all dirty instance IDs incrementally.
  for (const uint32_t inst_id : delta.dirty_inst_ids) {
    odb::dbInst* inst = odb::dbInst::getValidInst(block_, inst_id);
    const bool present_in_store = inst_id < db_inst_id_to_row_.size()
                                  && db_inst_id_to_row_[inst_id] != 0u;
    if (inst == nullptr) {
      if (present_in_store) {
        releaseInstRow(inst_id);
        need_csr_rebuild = true;
      }
      continue;
    }
    const uint32_t row = present_in_store ? db_inst_id_to_row_[inst_id]
                                          : allocateInstRow(inst_id);
    if (!present_in_store) {
      need_csr_rebuild = true;
    }

    const uint32_t prev_master_id = geom_.inst_master_id[row];
    writeInstRow(row, inst);

    // If a master swap changed the number of ITerms, trigger CSR rebuild.
    if (!need_csr_rebuild && prev_master_id != geom_.inst_master_id[row]) {
      const uint32_t current_degree = (row + 1u < topo_.inst_pin_offsets.size())
                                          ? (topo_.inst_pin_offsets[row + 1u]
                                             - topo_.inst_pin_offsets[row])
                                          : 0u;
      if (current_degree != static_cast<uint32_t>(inst->getITerms().size())) {
        need_csr_rebuild = true;
      }
    }
    if (!need_csr_rebuild) {
      refreshInstPins(row, inst);
    }
  }

  geom_.geom_epoch = synced_epoch_;
  geom_.inst_lx.setVersionEpoch(synced_epoch_);
  geom_.inst_ly.setVersionEpoch(synced_epoch_);
  if (need_csr_rebuild) {
    rebuildTopologyCSR();
  }
}

InstHandle FusionStore::findInst(const uint32_t db_inst_id) const
{
  if (db_inst_id >= db_inst_id_to_row_.size()) {
    return {};
  }
  const uint32_t row = db_inst_id_to_row_[db_inst_id];
  if (row == 0u || geom_.inst_alive[row] == 0u) {
    return {};
  }
  return InstHandle{row, geom_.inst_generation[row]};
}

InstHandle FusionStore::findInst(const odb::dbInst* inst) const
{
  return inst != nullptr ? findInst(inst->getId()) : InstHandle{};
}

NetHandle FusionStore::findNet(const uint32_t db_net_id) const
{
  if (db_net_id >= db_net_id_to_row_.size()) {
    return {};
  }
  const uint32_t row = db_net_id_to_row_[db_net_id];
  if (row == 0u || geom_.net_alive[row] == 0u) {
    return {};
  }
  return NetHandle{row, geom_.net_generation[row]};
}

NetHandle FusionStore::findNet(const odb::dbNet* net) const
{
  return net != nullptr ? findNet(net->getId()) : NetHandle{};
}

bool FusionStore::isAlive(const InstHandle handle) const
{
  return handle.index > 0u && handle.index < geom_.inst_alive.size()
         && geom_.inst_alive[handle.index] != 0u
         && geom_.inst_generation[handle.index] == handle.generation;
}

bool FusionStore::isAlive(const NetHandle handle) const
{
  return handle.index > 0u && handle.index < geom_.net_alive.size()
         && geom_.net_alive[handle.index] != 0u
         && geom_.net_generation[handle.index] == handle.generation;
}

bool FusionStore::isAlive(const PinHandle handle) const
{
  return handle.index > 0u && handle.index < geom_.pin_alive.size()
         && geom_.pin_alive[handle.index] != 0u
         && geom_.pin_generation[handle.index] == handle.generation;
}

FusionStore::Snapshot FusionStore::takeSnapshot() const
{
  Snapshot snap;
  snap.synced_epoch = synced_epoch_;
  snap.geom = geom_;
  snap.analysis = analysis_;
  snap.topo = topo_;
  snap.db_inst_id_to_row = db_inst_id_to_row_;
  snap.db_net_id_to_row = db_net_id_to_row_;
  snap.free_inst_rows = free_inst_rows_;
  snap.free_net_rows = free_net_rows_;
  snap.live_inst_count = live_inst_count_;
  snap.live_net_count = live_net_count_;
  snap.live_pin_count = live_pin_count_;
  snap.live_total_area_dbu2 = live_total_area_dbu2_;
  return snap;
}

void FusionStore::restoreSnapshot(const Snapshot& snapshot)
{
  synced_epoch_ = snapshot.synced_epoch;
  geom_ = snapshot.geom;
  analysis_ = snapshot.analysis;
  topo_ = snapshot.topo;
  db_inst_id_to_row_ = snapshot.db_inst_id_to_row;
  db_net_id_to_row_ = snapshot.db_net_id_to_row;
  free_inst_rows_ = snapshot.free_inst_rows;
  free_net_rows_ = snapshot.free_net_rows;
  live_inst_count_ = snapshot.live_inst_count;
  live_net_count_ = snapshot.live_net_count;
  live_pin_count_ = snapshot.live_pin_count;
  live_total_area_dbu2_ = snapshot.live_total_area_dbu2;
}

bool FusionStore::validateConsistency(std::string* error_out) const
{
  auto fail = [&](const std::string& msg) {
    if (error_out != nullptr) {
      *error_out = msg;
    }
    return false;
  };
  if (block_ == nullptr) {
    return live_inst_count_ == 0u && live_net_count_ == 0u;
  }

  uint32_t db_inst_count = 0u;
  uint32_t db_pin_count = 0u;
  for (odb::dbInst* inst : block_->getInsts()) {
    ++db_inst_count;
    const InstHandle h = findInst(inst);
    if (!h) {
      return fail("Missing instance in FusionStore: " + inst->getName());
    }
    const uint32_t row = h.index;
    const odb::Rect bbox = inst->getBBox()->getBox();
    if (geom_.inst_lx[row] != bbox.xMin() || geom_.inst_ly[row] != bbox.yMin()
        || geom_.inst_w[row] != bbox.dx() || geom_.inst_h[row] != bbox.dy()) {
      std::ostringstream oss;
      oss << "BBox mismatch for inst " << inst->getName() << ": store=("
          << geom_.inst_lx[row] << "," << geom_.inst_ly[row] << ","
          << geom_.inst_w[row] << "," << geom_.inst_h[row] << ") db=("
          << bbox.xMin() << "," << bbox.yMin() << "," << bbox.dx() << ","
          << bbox.dy() << ")";
      return fail(oss.str());
    }
    if (geom_.inst_orient[row]
        != static_cast<uint8_t>(inst->getOrient().getValue())) {
      return fail("Orient mismatch for inst " + inst->getName());
    }
    if (geom_.inst_status[row]
        != static_cast<uint8_t>(inst->getPlacementStatus().getValue())) {
      return fail("Placement status mismatch for inst " + inst->getName());
    }
    if (geom_.inst_flags[row] != computeInstFlags(inst)) {
      return fail("Flags mismatch for inst " + inst->getName());
    }
    const uint32_t master_id
        = inst->getMaster() != nullptr ? inst->getMaster()->getId() : 0u;
    if (geom_.inst_master_id[row] != master_id) {
      return fail("Master ID mismatch for inst " + inst->getName());
    }

    const uint32_t p_begin = topo_.inst_pin_offsets[row];
    const uint32_t p_end = topo_.inst_pin_offsets[row + 1u];
    const uint32_t iterm_count
        = static_cast<uint32_t>(inst->getITerms().size());
    db_pin_count += iterm_count;
    if (p_end - p_begin != iterm_count) {
      return fail("Inst CSR pin degree mismatch for " + inst->getName());
    }

    uint32_t cursor = p_begin;
    for (odb::dbITerm* iterm : inst->getITerms()) {
      const uint32_t pin_row = topo_.inst_pins[cursor++];
      if (topo_.pin_to_inst[pin_row] != row) {
        return fail("pin_to_inst mismatch for " + inst->getName());
      }
      const auto [px, py] = computeITermLocation(iterm, inst);
      if (geom_.pin_x[pin_row] != px || geom_.pin_y[pin_row] != py) {
        return fail("Pin location mismatch for " + inst->getName());
      }
      const uint32_t expected_net_row
          = iterm->getNet() != nullptr ? findNet(iterm->getNet()).index : 0u;
      if (topo_.pin_to_net[pin_row] != expected_net_row) {
        return fail("pin_to_net mismatch for " + inst->getName());
      }
    }
  }

  if (db_inst_count != live_inst_count_) {
    return fail("Live instance count mismatch");
  }
  if (db_pin_count != live_pin_count_) {
    return fail("Live pin count mismatch");
  }

  uint32_t db_net_count = 0u;
  for (odb::dbNet* net : block_->getNets()) {
    ++db_net_count;
    const NetHandle h = findNet(net);
    if (!h) {
      return fail("Missing net in FusionStore: " + net->getName());
    }
    const uint32_t row = h.index;
    const uint32_t p_begin = topo_.net_pin_offsets[row];
    const uint32_t p_end = topo_.net_pin_offsets[row + 1u];
    const uint32_t net_iterm_count
        = static_cast<uint32_t>(net->getITerms().size());
    if (p_end - p_begin != net_iterm_count) {
      return fail("Net CSR pin degree mismatch for " + net->getName());
    }
  }
  if (db_net_count != live_net_count_) {
    return fail("Live net count mismatch");
  }
  return true;
}

}  // namespace ord::fusion
