// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/CongestionGrid.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "odb/db.h"

namespace ord::fusion {

CongestionGrid::CongestionGrid(const FusionStore* store, const Config& config)
{
  configure(store, config);
}

void CongestionGrid::configure(const FusionStore* store, const Config& config)
{
  store_ = store;
  config_ = config;
  config_.nx = std::max(1, config_.nx);
  config_.ny = std::max(1, config_.ny);
  config_.tile_wire_capacity = std::max(1e-6, config_.tile_wire_capacity);
  config_.max_pins_per_tile = std::max(1e-6, config_.max_pins_per_tile);
  rebuildFromStore();
}

int32_t CongestionGrid::tileX(const int32_t x) const
{
  if (tile_w_ <= 0.0) {
    return 0;
  }
  const int32_t tx
      = static_cast<int32_t>(std::floor((x - area_.xMin()) / tile_w_));
  return std::clamp(tx, 0, config_.nx - 1);
}

int32_t CongestionGrid::tileY(const int32_t y) const
{
  if (tile_h_ <= 0.0) {
    return 0;
  }
  const int32_t ty
      = static_cast<int32_t>(std::floor((y - area_.yMin()) / tile_h_));
  return std::clamp(ty, 0, config_.ny - 1);
}

CongestionGrid::NetFootprint CongestionGrid::computeNetFootprint(
    const uint32_t net_row) const
{
  NetFootprint fp;
  if (store_ == nullptr || net_row == 0u
      || net_row >= store_->geom().net_alive.size()
      || store_->geom().net_alive[net_row] == 0u) {
    return fp;
  }
  const auto& topo = store_->topo();
  const auto& geom = store_->geom();
  if (net_row + 1u >= topo.net_pin_offsets.size()) {
    return fp;
  }
  const uint32_t begin = topo.net_pin_offsets[net_row];
  const uint32_t end = topo.net_pin_offsets[net_row + 1u];
  if (end - begin < 2u) {
    return fp;
  }

  int32_t xmin = std::numeric_limits<int32_t>::max();
  int32_t ymin = std::numeric_limits<int32_t>::max();
  int32_t xmax = std::numeric_limits<int32_t>::min();
  int32_t ymax = std::numeric_limits<int32_t>::min();
  for (uint32_t p = begin; p < end; ++p) {
    const uint32_t pin_row = topo.net_pins[p];
    const int32_t px = geom.pin_x[pin_row];
    const int32_t py = geom.pin_y[pin_row];
    xmin = std::min(xmin, px);
    ymin = std::min(ymin, py);
    xmax = std::max(xmax, px);
    ymax = std::max(ymax, py);
  }

  fp.active = true;
  fp.tx0 = tileX(xmin);
  fp.ty0 = tileY(ymin);
  fp.tx1 = tileX(xmax);
  fp.ty1 = tileY(ymax);

  // Normalized RUDY demand: net HPWL in tile units spread across bbox tiles.
  const double hpwl_tiles = (static_cast<double>(xmax - xmin) / tile_w_)
                            + (static_cast<double>(ymax - ymin) / tile_h_);
  const int32_t num_tiles = (fp.tx1 - fp.tx0 + 1) * (fp.ty1 - fp.ty0 + 1);
  // Ensure even intra-tile multi-pin nets contribute minimal local demand.
  fp.demand_per_tile = std::max(0.25, hpwl_tiles)
                       / static_cast<double>(std::max(1, num_tiles));
  return fp;
}

CongestionGrid::InstPinFootprint CongestionGrid::computeInstPinFootprint(
    const uint32_t inst_row) const
{
  InstPinFootprint fp;
  if (store_ == nullptr || inst_row == 0u
      || inst_row >= store_->geom().inst_alive.size()
      || store_->geom().inst_alive[inst_row] == 0u) {
    return fp;
  }
  const auto& topo = store_->topo();
  const auto& geom = store_->geom();
  if (inst_row + 1u >= topo.inst_pin_offsets.size()) {
    return fp;
  }
  const uint32_t begin = topo.inst_pin_offsets[inst_row];
  const uint32_t end = topo.inst_pin_offsets[inst_row + 1u];
  fp.active = true;
  fp.tile_indices.reserve(end - begin);
  for (uint32_t p = begin; p < end; ++p) {
    const uint32_t pin_row = topo.inst_pins[p];
    const int32_t tx = tileX(geom.pin_x[pin_row]);
    const int32_t ty = tileY(geom.pin_y[pin_row]);
    fp.tile_indices.push_back(tileIndex(tx, ty));
  }
  return fp;
}

void CongestionGrid::applyNetFootprint(const NetFootprint& fp,
                                       const double sign)
{
  if (!fp.active) {
    return;
  }
  const double delta = sign * fp.demand_per_tile;
  for (int32_t tx = fp.tx0; tx <= fp.tx1; ++tx) {
    for (int32_t ty = fp.ty0; ty <= fp.ty1; ++ty) {
      wire_demand_[tileIndex(tx, ty)] += delta;
    }
  }
}

void CongestionGrid::applyInstPinFootprint(const InstPinFootprint& fp,
                                           const double sign)
{
  if (!fp.active) {
    return;
  }
  for (const uint32_t idx : fp.tile_indices) {
    pin_count_[idx] += sign;
  }
}

void CongestionGrid::rebuildFromStore()
{
  const uint32_t total_tiles
      = static_cast<uint32_t>(config_.nx) * static_cast<uint32_t>(config_.ny);
  wire_demand_.assign(total_tiles, 0.0);
  pin_count_.assign(total_tiles, 0.0);
  net_footprints_.clear();
  inst_footprints_.clear();

  if (store_ == nullptr || store_->block() == nullptr) {
    area_ = odb::Rect(0, 0, config_.nx, config_.ny);
    tile_w_ = 1.0;
    tile_h_ = 1.0;
    return;
  }

  odb::Rect box = store_->block()->getDieArea();
  if (box.dx() <= 0 || box.dy() <= 0) {
    // Derive bounding box from live instances when die area is unset.
    int32_t xmin = std::numeric_limits<int32_t>::max();
    int32_t ymin = std::numeric_limits<int32_t>::max();
    int32_t xmax = std::numeric_limits<int32_t>::min();
    int32_t ymax = std::numeric_limits<int32_t>::min();
    const auto& geom = store_->geom();
    for (uint32_t r = 1u; r < geom.inst_alive.size(); ++r) {
      if (geom.inst_alive[r] == 0u) {
        continue;
      }
      xmin = std::min(xmin, geom.inst_lx[r]);
      ymin = std::min(ymin, geom.inst_ly[r]);
      xmax = std::max(xmax, geom.inst_lx[r] + std::max(1, geom.inst_w[r]));
      ymax = std::max(ymax, geom.inst_ly[r] + std::max(1, geom.inst_h[r]));
    }
    if (xmin < xmax && ymin < ymax) {
      box = odb::Rect(xmin, ymin, xmax, ymax);
    } else {
      box = odb::Rect(0, 0, config_.nx * 1000, config_.ny * 1000);
    }
  }
  area_ = box;
  tile_w_ = std::max(1.0, static_cast<double>(area_.dx()) / config_.nx);
  tile_h_ = std::max(1.0, static_cast<double>(area_.dy()) / config_.ny);

  const auto& geom = store_->geom();
  for (uint32_t r = 1u; r < geom.net_alive.size(); ++r) {
    if (geom.net_alive[r] == 0u) {
      continue;
    }
    const uint32_t net_id = geom.net_db_id[r];
    if (net_id >= net_footprints_.size()) {
      net_footprints_.resize(net_id + 1u);
    }
    net_footprints_[net_id] = computeNetFootprint(r);
    applyNetFootprint(net_footprints_[net_id], +1.0);
  }

  for (uint32_t r = 1u; r < geom.inst_alive.size(); ++r) {
    if (geom.inst_alive[r] == 0u) {
      continue;
    }
    const uint32_t inst_id = geom.inst_db_id[r];
    if (inst_id >= inst_footprints_.size()) {
      inst_footprints_.resize(inst_id + 1u);
    }
    inst_footprints_[inst_id] = computeInstPinFootprint(r);
    applyInstPinFootprint(inst_footprints_[inst_id], +1.0);
  }
}

void CongestionGrid::updateSingleNet(const uint32_t net_db_id)
{
  if (net_db_id < net_footprints_.size() && net_footprints_[net_db_id].active) {
    applyNetFootprint(net_footprints_[net_db_id], -1.0);
    net_footprints_[net_db_id] = {};
  }
  const NetHandle h = store_->findNet(net_db_id);
  if (h) {
    if (net_db_id >= net_footprints_.size()) {
      net_footprints_.resize(net_db_id + 1u);
    }
    net_footprints_[net_db_id] = computeNetFootprint(h.index);
    applyNetFootprint(net_footprints_[net_db_id], +1.0);
  }
}

void CongestionGrid::updateSingleInst(const uint32_t inst_db_id)
{
  if (inst_db_id < inst_footprints_.size()
      && inst_footprints_[inst_db_id].active) {
    applyInstPinFootprint(inst_footprints_[inst_db_id], -1.0);
    inst_footprints_[inst_db_id] = {};
  }
  const InstHandle h = store_->findInst(inst_db_id);
  if (h) {
    if (inst_db_id >= inst_footprints_.size()) {
      inst_footprints_.resize(inst_db_id + 1u);
    }
    inst_footprints_[inst_db_id] = computeInstPinFootprint(h.index);
    applyInstPinFootprint(inst_footprints_[inst_db_id], +1.0);
  }
}

void CongestionGrid::onDeltaFlush(const odb::ChangeSet& delta)
{
  if (store_ == nullptr || delta.empty()) {
    return;
  }
  ++incremental_updates_;
  for (const uint32_t net_id : delta.dirty_net_ids) {
    updateSingleNet(net_id);
  }
  for (const uint32_t inst_id : delta.dirty_inst_ids) {
    updateSingleInst(inst_id);
  }
}

double CongestionGrid::wireDemand(const int32_t tx, const int32_t ty) const
{
  if (tx < 0 || tx >= config_.nx || ty < 0 || ty >= config_.ny) {
    return 0.0;
  }
  return std::max(0.0, wire_demand_[tileIndex(tx, ty)]);
}

double CongestionGrid::pinCount(const int32_t tx, const int32_t ty) const
{
  if (tx < 0 || tx >= config_.nx || ty < 0 || ty >= config_.ny) {
    return 0.0;
  }
  return std::max(0.0, pin_count_[tileIndex(tx, ty)]);
}

double CongestionGrid::congestionRatioAt(const int32_t x, const int32_t y) const
{
  return wireDemand(tileX(x), tileY(y)) / config_.tile_wire_capacity;
}

double CongestionGrid::congestionEnergy() const
{
  double energy = 0.0;
  for (const double demand : wire_demand_) {
    const double overflow = std::max(0.0, demand - config_.tile_wire_capacity);
    energy += overflow * overflow;
  }
  return energy;
}

double CongestionGrid::pinDensityEnergy() const
{
  double energy = 0.0;
  for (const double pins : pin_count_) {
    const double overflow = std::max(0.0, pins - config_.max_pins_per_tile);
    energy += overflow * overflow;
  }
  return energy;
}

double CongestionGrid::maxCongestionRatio() const
{
  double max_ratio = 0.0;
  for (const double demand : wire_demand_) {
    max_ratio = std::max(max_ratio, demand / config_.tile_wire_capacity);
  }
  return max_ratio;
}

bool CongestionGrid::validateConsistency(const double tol,
                                         std::string* error_out) const
{
  CongestionGrid reference(store_, config_);
  if (reference.wire_demand_.size() != wire_demand_.size()
      || reference.pin_count_.size() != pin_count_.size()) {
    if (error_out != nullptr) {
      *error_out = "CongestionGrid tile dimensions differ from reference";
    }
    return false;
  }
  for (size_t i = 0; i < wire_demand_.size(); ++i) {
    const double w_diff = std::abs(wire_demand_[i] - reference.wire_demand_[i]);
    if (w_diff > tol) {
      if (error_out != nullptr) {
        std::ostringstream oss;
        oss << "Wire demand mismatch at tile " << i
            << ": live=" << wire_demand_[i]
            << " ref=" << reference.wire_demand_[i];
        *error_out = oss.str();
      }
      return false;
    }
    const double p_diff = std::abs(pin_count_[i] - reference.pin_count_[i]);
    if (p_diff > tol) {
      if (error_out != nullptr) {
        std::ostringstream oss;
        oss << "Pin count mismatch at tile " << i << ": live=" << pin_count_[i]
            << " ref=" << reference.pin_count_[i];
        *error_out = oss.str();
      }
      return false;
    }
  }
  return true;
}

}  // namespace ord::fusion
