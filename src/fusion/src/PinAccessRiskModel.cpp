// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/PinAccessRiskModel.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <tuple>
#include <utility>
#include <vector>

#include "odb/db.h"

namespace ord::fusion {

namespace {

bool pinOrderLess(const int32_t ax,
                  const int32_t ay,
                  const uint32_t ainst,
                  const uint32_t anet,
                  const int32_t bx,
                  const int32_t by,
                  const uint32_t binst,
                  const uint32_t bnet)
{
  return std::make_tuple(ax, ay, ainst, anet)
         < std::make_tuple(bx, by, binst, bnet);
}

}  // namespace

PinAccessRiskModel::PinAccessRiskModel(const Config& config)
{
  setConfig(config);
}

void PinAccessRiskModel::setConfig(const Config& config)
{
  config_ = config;
  config_.nx = std::max(1, config_.nx);
  config_.ny = std::max(1, config_.ny);
  config_.min_pin_pitch_dbu = std::max(1, config_.min_pin_pitch_dbu);
  config_.tracks_per_tile = std::max(0.0, config_.tracks_per_tile);
  config_.conflict_track_penalty
      = std::max(0.0, config_.conflict_track_penalty);
  initialized_ = false;
}

PinAccessRiskModel::Summary PinAccessRiskModel::attach(FusionStore* store)
{
  attached_store_ = store;
  if (store == nullptr) {
    initialized_ = false;
    return {};
  }
  return analyze(*store);
}

int32_t PinAccessRiskModel::tileX(const int32_t x) const
{
  const int32_t tx
      = static_cast<int32_t>(std::floor((x - area_.xMin()) / tile_w_));
  return std::clamp(tx, 0, config_.nx - 1);
}

int32_t PinAccessRiskModel::tileY(const int32_t y) const
{
  const int32_t ty
      = static_cast<int32_t>(std::floor((y - area_.yMin()) / tile_h_));
  return std::clamp(ty, 0, config_.ny - 1);
}

void PinAccessRiskModel::evaluateTilePair(const uint32_t t_a,
                                          const uint32_t t_b,
                                          const double sign,
                                          std::vector<uint32_t>* touched_insts,
                                          std::vector<uint32_t>* touched_tiles)
{
  const auto& pins_a = tile_pins_[t_a];
  if (pins_a.empty()) {
    return;
  }
  const int32_t pitch_dbu = config_.min_pin_pitch_dbu;
  const double pitch = static_cast<double>(pitch_dbu);
  const int64_t pair_delta = (sign > 0.0) ? 1 : -1;

  auto apply_conflict = [&](const PinEntry& a, const PinEntry& b) {
    if (a.inst_row == b.inst_row) {
      return;
    }
    if (a.net_row != 0u && a.net_row == b.net_row) {
      return;
    }
    const int32_t dx = std::abs(a.x - b.x);
    if (dx >= pitch_dbu) {
      return;
    }
    const int32_t dy = std::abs(a.y - b.y);
    const int64_t dist = static_cast<int64_t>(dx) + static_cast<int64_t>(dy);
    if (dist >= pitch_dbu) {
      return;
    }
    const double severity = 1.0 - (static_cast<double>(dist) / pitch);
    const double cost = sign * (severity * severity);
    inst_risk_[a.inst_row] += cost;
    inst_risk_[b.inst_row] += cost;
    total_energy_accum_ += 2.0 * cost;
    conflict_pairs_signed_ += pair_delta;

    const double track_loss
        = sign * (config_.conflict_track_penalty * severity);
    tile_blocked_raw_[a.tile_idx] += track_loss;
    if (b.tile_idx != a.tile_idx) {
      tile_blocked_raw_[b.tile_idx] += track_loss;
    }
    if (touched_insts != nullptr) {
      touched_insts->push_back(a.inst_row);
      touched_insts->push_back(b.inst_row);
    }
    if (touched_tiles != nullptr) {
      touched_tiles->push_back(a.tile_idx);
      if (b.tile_idx != a.tile_idx) {
        touched_tiles->push_back(b.tile_idx);
      }
    }
  };

  if (t_a == t_b) {
    // Pins are sorted by x: sweep-line early exit once x_j - x_i >= pitch.
    const size_t n = pins_a.size();
    for (size_t i = 0; i < n; ++i) {
      const PinEntry& a = pins_a[i];
      const int32_t x_limit = a.x + pitch_dbu;
      for (size_t j = i + 1; j < n; ++j) {
        if (pins_a[j].x >= x_limit) {
          break;
        }
        apply_conflict(a, pins_a[j]);
      }
    }
    return;
  }

  const auto& pins_b = tile_pins_[t_b];
  if (pins_b.empty()) {
    return;
  }

  // Two-pointer sweep across sorted x arrays: only evaluate pairs with
  // |a.x - b.x| < pitch_dbu (automatically skips interior pins far from shared
  // x boundaries).
  size_t j_lo = 0;
  const size_t nb = pins_b.size();
  for (const PinEntry& a : pins_a) {
    const int32_t min_bx = a.x - pitch_dbu + 1;
    const int32_t max_bx = a.x + pitch_dbu;
    while (j_lo < nb && pins_b[j_lo].x < min_bx) {
      ++j_lo;
    }
    for (size_t j = j_lo; j < nb && pins_b[j].x < max_bx; ++j) {
      apply_conflict(a, pins_b[j]);
    }
  }
}

PinAccessRiskModel::Summary PinAccessRiskModel::analyze(FusionStore& store)
{
  last_summary_ = {};
  conflict_pairs_signed_ = 0;
  total_energy_accum_ = 0.0;

  const uint32_t total_tiles
      = static_cast<uint32_t>(config_.nx) * static_cast<uint32_t>(config_.ny);
  tile_blocked_raw_.assign(total_tiles, 0.0);
  tile_blocked_tracks_.assign(total_tiles, 0.0);
  tile_pins_.assign(total_tiles, {});

  const auto& geom = store.geom();
  const auto& topo = store.topo();
  auto& analysis = store.mutableAnalysis();
  const uint32_t num_inst_rows = geom.inst_alive.size();
  inst_risk_.assign(num_inst_rows, 0.0);
  inst_tiles_.assign(num_inst_rows, {});
  analysis.inst_pin_access_cost.resize(num_inst_rows, 0.0f);
  std::fill_n(analysis.inst_pin_access_cost.data(), num_inst_rows, 0.0f);

  odb::Rect box;
  if (store.block() != nullptr) {
    box = store.block()->getDieArea();
  }
  if (box.dx() <= 0 || box.dy() <= 0) {
    int32_t xmin = std::numeric_limits<int32_t>::max();
    int32_t ymin = std::numeric_limits<int32_t>::max();
    int32_t xmax = std::numeric_limits<int32_t>::min();
    int32_t ymax = std::numeric_limits<int32_t>::min();
    for (uint32_t r = 1u; r < num_inst_rows; ++r) {
      if (geom.inst_alive[r] == 0u) {
        continue;
      }
      xmin = std::min(xmin, geom.inst_lx[r]);
      ymin = std::min(ymin, geom.inst_ly[r]);
      xmax = std::max(xmax, geom.inst_lx[r] + std::max(1, geom.inst_w[r]));
      ymax = std::max(ymax, geom.inst_ly[r] + std::max(1, geom.inst_h[r]));
    }
    box = (xmin < xmax && ymin < ymax)
              ? odb::Rect(xmin, ymin, xmax, ymax)
              : odb::Rect(0, 0, config_.nx * 1000, config_.ny * 1000);
  }
  area_ = box;
  tile_w_ = std::max(1.0, static_cast<double>(area_.dx()) / config_.nx);
  tile_h_ = std::max(1.0, static_cast<double>(area_.dy()) / config_.ny);

  const uint32_t num_pin_rows = geom.pin_alive.size();
  for (uint32_t p = 1u; p < num_pin_rows; ++p) {
    if (geom.pin_alive[p] == 0u) {
      continue;
    }
    const uint32_t inst_row = topo.pin_to_inst[p];
    const uint32_t net_row = topo.pin_to_net[p];
    if (inst_row == 0u || geom.inst_alive[inst_row] == 0u || net_row == 0u) {
      continue;
    }
    const int32_t px = geom.pin_x[p];
    const int32_t py = geom.pin_y[p];
    const uint32_t t_idx = tileIndex(tileX(px), tileY(py));
    tile_pins_[t_idx].push_back({px, py, inst_row, net_row, t_idx});
    auto& itiles = inst_tiles_[inst_row];
    if (std::find(itiles.begin(), itiles.end(), t_idx) == itiles.end()) {
      itiles.push_back(t_idx);
    }
  }

  for (auto& pins : tile_pins_) {
    std::sort(
        pins.begin(), pins.end(), [](const PinEntry& a, const PinEntry& b) {
          return pinOrderLess(
              a.x, a.y, a.inst_row, a.net_row, b.x, b.y, b.inst_row, b.net_row);
        });
  }

  // Intra-tile and immediate forward-neighbor tile pairs (no duplicate pairs).
  constexpr int32_t kNeighborDx[4] = {1, 0, 1, 1};
  constexpr int32_t kNeighborDy[4] = {0, 1, 1, -1};
  for (int32_t tx = 0; tx < config_.nx; ++tx) {
    for (int32_t ty = 0; ty < config_.ny; ++ty) {
      const uint32_t idx = tileIndex(tx, ty);
      evaluateTilePair(idx, idx, +1.0);
      for (int d = 0; d < 4; ++d) {
        const int32_t ntx = tx + kNeighborDx[d];
        const int32_t nty = ty + kNeighborDy[d];
        if (ntx < 0 || ntx >= config_.nx || nty < 0 || nty >= config_.ny) {
          continue;
        }
        evaluateTilePair(idx, tileIndex(ntx, nty), +1.0);
      }
    }
  }

  for (uint32_t t = 0u; t < total_tiles; ++t) {
    tile_blocked_tracks_[t] = std::min(config_.tracks_per_tile,
                                       std::max(0.0, tile_blocked_raw_[t]));
    last_summary_.max_tile_blocked_tracks = std::max(
        last_summary_.max_tile_blocked_tracks, tile_blocked_tracks_[t]);
  }

  for (uint32_t r = 1u; r < num_inst_rows; ++r) {
    if (geom.inst_alive[r] != 0u) {
      analysis.inst_pin_access_cost[r]
          = static_cast<float>(std::max(0.0, inst_risk_[r]));
    }
  }
  last_summary_.total_conflict_pairs
      = static_cast<uint32_t>(std::max<int64_t>(0, conflict_pairs_signed_));
  last_summary_.total_pin_access_energy = std::max(0.0, total_energy_accum_);
  initialized_ = true;
  return last_summary_;
}

void PinAccessRiskModel::onDeltaFlush(const odb::ChangeSet& delta)
{
  if (attached_store_ == nullptr) {
    return;
  }
  FusionStore& store = *attached_store_;
  const auto& geom = store.geom();
  const auto& topo = store.topo();
  const uint32_t num_inst_rows = geom.inst_alive.size();
  const uint32_t total_tiles
      = static_cast<uint32_t>(config_.nx) * static_cast<uint32_t>(config_.ny);

  // Fall back to full analysis if uninitialized or instance table grew.
  if (!initialized_ || inst_risk_.size() != num_inst_rows
      || tile_pins_.size() != total_tiles) {
    (void) analyze(store);
    return;
  }

  std::vector<uint32_t> dirty_inst_rows;
  dirty_inst_rows.reserve(delta.dirty_inst_ids.size() + 8u);
  for (const uint32_t inst_db_id : delta.dirty_inst_ids) {
    const InstHandle h = store.findInst(inst_db_id);
    if (h.index != 0u && h.index < num_inst_rows) {
      dirty_inst_rows.push_back(h.index);
    }
  }
  if ((delta.mask & odb::toMask(odb::DeltaMask::kConnectivity)) != 0u) {
    for (const uint32_t net_db_id : delta.dirty_net_ids) {
      const NetHandle nh = store.findNet(net_db_id);
      if (!store.isAlive(nh) || nh.index + 1u >= topo.net_pin_offsets.size()) {
        continue;
      }
      const uint32_t b = topo.net_pin_offsets[nh.index];
      const uint32_t e = topo.net_pin_offsets[nh.index + 1u];
      for (uint32_t k = b; k < e; ++k) {
        const uint32_t p = topo.net_pins[k];
        const uint32_t ir = topo.pin_to_inst[p];
        if (ir != 0u && ir < num_inst_rows) {
          dirty_inst_rows.push_back(ir);
        }
      }
    }
  }
  if (dirty_inst_rows.empty()) {
    return;
  }
  std::sort(dirty_inst_rows.begin(), dirty_inst_rows.end());
  dirty_inst_rows.erase(
      std::unique(dirty_inst_rows.begin(), dirty_inst_rows.end()),
      dirty_inst_rows.end());

  // Large bulk mutation -> full sweep is faster and avoids per-tile churn.
  if (dirty_inst_rows.size() > std::max<size_t>(64u, num_inst_rows / 8u)) {
    (void) analyze(store);
    return;
  }

  // Collect dirty tiles = old tiles of dirty insts U new tiles of dirty insts.
  std::vector<uint32_t> dirty_tiles;
  dirty_tiles.reserve(dirty_inst_rows.size() * 4u);
  for (const uint32_t ir : dirty_inst_rows) {
    for (const uint32_t old_t : inst_tiles_[ir]) {
      dirty_tiles.push_back(old_t);
    }
    if (geom.inst_alive[ir] != 0u && ir + 1u < topo.inst_pin_offsets.size()) {
      const uint32_t pb = topo.inst_pin_offsets[ir];
      const uint32_t pe = topo.inst_pin_offsets[ir + 1u];
      for (uint32_t k = pb; k < pe; ++k) {
        const uint32_t p = topo.inst_pins[k];
        if (geom.pin_alive[p] != 0u && topo.pin_to_net[p] != 0u) {
          dirty_tiles.push_back(
              tileIndex(tileX(geom.pin_x[p]), tileY(geom.pin_y[p])));
        }
      }
    }
  }
  std::sort(dirty_tiles.begin(), dirty_tiles.end());
  dirty_tiles.erase(std::unique(dirty_tiles.begin(), dirty_tiles.end()),
                    dirty_tiles.end());
  if (dirty_tiles.empty()) {
    return;
  }

  // Build unique canonical tile pairs (u <= v) touching any dirty tile.
  std::vector<std::pair<uint32_t, uint32_t>> affected_pairs;
  affected_pairs.reserve(dirty_tiles.size() * 9u);
  for (const uint32_t t : dirty_tiles) {
    const int32_t tx = static_cast<int32_t>(t) / config_.ny;
    const int32_t ty = static_cast<int32_t>(t) % config_.ny;
    for (int32_t dx = -1; dx <= 1; ++dx) {
      const int32_t ntx = tx + dx;
      if (ntx < 0 || ntx >= config_.nx) {
        continue;
      }
      for (int32_t dy = -1; dy <= 1; ++dy) {
        const int32_t nty = ty + dy;
        if (nty < 0 || nty >= config_.ny) {
          continue;
        }
        const uint32_t nt = tileIndex(ntx, nty);
        affected_pairs.emplace_back(std::min(t, nt), std::max(t, nt));
      }
    }
  }
  std::sort(affected_pairs.begin(), affected_pairs.end());
  affected_pairs.erase(
      std::unique(affected_pairs.begin(), affected_pairs.end()),
      affected_pairs.end());

  std::vector<uint32_t> touched_insts = dirty_inst_rows;
  std::vector<uint32_t> touched_tiles = dirty_tiles;

  // 1. Subtract old contributions of all affected tile pairs.
  for (const auto& [u, v] : affected_pairs) {
    evaluateTilePair(u, v, -1.0, &touched_insts, &touched_tiles);
  }

  // 2. Remove old pin entries of dirty instances from dirty tiles.
  for (const uint32_t t : dirty_tiles) {
    auto& pins = tile_pins_[t];
    pins.erase(std::remove_if(pins.begin(),
                              pins.end(),
                              [&](const PinEntry& pe) {
                                return std::binary_search(
                                    dirty_inst_rows.begin(),
                                    dirty_inst_rows.end(),
                                    pe.inst_row);
                              }),
               pins.end());
  }

  // 3. Insert fresh pin entries for dirty instances and refresh inst_tiles_.
  for (const uint32_t ir : dirty_inst_rows) {
    inst_tiles_[ir].clear();
    if (geom.inst_alive[ir] == 0u || ir + 1u >= topo.inst_pin_offsets.size()) {
      inst_risk_[ir] = 0.0;
      continue;
    }
    const uint32_t pb = topo.inst_pin_offsets[ir];
    const uint32_t pe = topo.inst_pin_offsets[ir + 1u];
    for (uint32_t k = pb; k < pe; ++k) {
      const uint32_t p = topo.inst_pins[k];
      const uint32_t net_row = topo.pin_to_net[p];
      if (geom.pin_alive[p] == 0u || net_row == 0u) {
        continue;
      }
      const int32_t px = geom.pin_x[p];
      const int32_t py = geom.pin_y[p];
      const uint32_t t_idx = tileIndex(tileX(px), tileY(py));
      tile_pins_[t_idx].push_back({px, py, ir, net_row, t_idx});
      auto& itiles = inst_tiles_[ir];
      if (std::find(itiles.begin(), itiles.end(), t_idx) == itiles.end()) {
        itiles.push_back(t_idx);
      }
    }
  }

  // Re-sort only the dirty tiles by x for sweep-line evaluation.
  for (const uint32_t t : dirty_tiles) {
    auto& pins = tile_pins_[t];
    std::sort(
        pins.begin(), pins.end(), [](const PinEntry& a, const PinEntry& b) {
          return pinOrderLess(
              a.x, a.y, a.inst_row, a.net_row, b.x, b.y, b.inst_row, b.net_row);
        });
  }

  // 4. Add new contributions of all affected tile pairs.
  for (const auto& [u, v] : affected_pairs) {
    evaluateTilePair(u, v, +1.0, &touched_insts, &touched_tiles);
  }

  // 5. Commit updated per-instance risk and per-tile blocked tracks.
  auto& analysis = store.mutableAnalysis();
  if (analysis.inst_pin_access_cost.size() < num_inst_rows) {
    analysis.inst_pin_access_cost.resize(num_inst_rows, 0.0f);
  }
  for (const uint32_t ir : touched_insts) {
    if (ir < num_inst_rows) {
      if (inst_risk_[ir] < 1e-12) {
        inst_risk_[ir] = 0.0;
      }
      analysis.inst_pin_access_cost[ir] = static_cast<float>(inst_risk_[ir]);
    }
  }
  for (const uint32_t t : touched_tiles) {
    if (t < total_tiles) {
      if (tile_blocked_raw_[t] < 1e-12) {
        tile_blocked_raw_[t] = 0.0;
      }
      tile_blocked_tracks_[t]
          = std::min(config_.tracks_per_tile, tile_blocked_raw_[t]);
    }
  }

  double max_blocked = 0.0;
  for (const double b : tile_blocked_tracks_) {
    max_blocked = std::max(max_blocked, b);
  }
  if (total_energy_accum_ < 1e-12) {
    total_energy_accum_ = 0.0;
  }
  last_summary_.total_conflict_pairs
      = static_cast<uint32_t>(std::max<int64_t>(0, conflict_pairs_signed_));
  last_summary_.total_pin_access_energy = total_energy_accum_;
  last_summary_.max_tile_blocked_tracks = max_blocked;
  ++incremental_updates_;
}

double PinAccessRiskModel::tileBlockedTracks(const int32_t tx,
                                             const int32_t ty) const
{
  if (tx < 0 || tx >= config_.nx || ty < 0 || ty >= config_.ny) {
    return 0.0;
  }
  const uint32_t idx = tileIndex(tx, ty);
  return idx < tile_blocked_tracks_.size() ? tile_blocked_tracks_[idx] : 0.0;
}

bool PinAccessRiskModel::validateConsistency(FusionStore& store,
                                             const double tol,
                                             std::string* error_out) const
{
  PinAccessRiskModel ref(config_);
  const Summary ref_sum = ref.analyze(store);
  if (ref_sum.total_conflict_pairs != last_summary_.total_conflict_pairs) {
    if (error_out != nullptr) {
      std::ostringstream oss;
      oss << "conflict pair mismatch: inc="
          << last_summary_.total_conflict_pairs
          << " ref=" << ref_sum.total_conflict_pairs;
      *error_out = oss.str();
    }
    return false;
  }
  if (std::abs(ref_sum.total_pin_access_energy
               - last_summary_.total_pin_access_energy)
      > tol) {
    if (error_out != nullptr) {
      std::ostringstream oss;
      oss << "energy mismatch: inc=" << last_summary_.total_pin_access_energy
          << " ref=" << ref_sum.total_pin_access_energy;
      *error_out = oss.str();
    }
    return false;
  }
  if (ref.tileTrackBlockage().size() != tile_blocked_tracks_.size()) {
    if (error_out != nullptr) {
      *error_out = "tile count mismatch";
    }
    return false;
  }
  for (size_t t = 0; t < tile_blocked_tracks_.size(); ++t) {
    if (std::abs(ref.tileTrackBlockage()[t] - tile_blocked_tracks_[t]) > tol) {
      if (error_out != nullptr) {
        std::ostringstream oss;
        oss << "tile " << t
            << " blocked tracks mismatch: inc=" << tile_blocked_tracks_[t]
            << " ref=" << ref.tileTrackBlockage()[t];
        *error_out = oss.str();
      }
      return false;
    }
  }
  return true;
}

}  // namespace ord::fusion
