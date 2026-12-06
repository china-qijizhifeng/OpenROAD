// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/PinAccessRiskModel.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "odb/db.h"

namespace ord::fusion {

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

PinAccessRiskModel::Summary PinAccessRiskModel::analyze(FusionStore& store)
{
  last_summary_ = {};
  const uint32_t total_tiles
      = static_cast<uint32_t>(config_.nx) * static_cast<uint32_t>(config_.ny);
  tile_blocked_tracks_.assign(total_tiles, 0.0);

  const auto& geom = store.geom();
  const auto& topo = store.topo();
  auto& analysis = store.mutableAnalysis();
  const uint32_t num_inst_rows = geom.inst_alive.size();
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

  struct PinEntry
  {
    int32_t x;
    int32_t y;
    uint32_t inst_row;
    uint32_t net_row;
    uint32_t tile_idx;
  };

  std::vector<std::vector<PinEntry>> tile_pins(total_tiles);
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
    tile_pins[t_idx].push_back({px, py, inst_row, net_row, t_idx});
  }

  std::vector<double> inst_risk(num_inst_rows, 0.0);
  const double pitch = static_cast<double>(config_.min_pin_pitch_dbu);

  auto evaluate_pair = [&](const PinEntry& a, const PinEntry& b) {
    // Pins on the same instance or same signal net do not block each other's
    // access as inter-net conflicts.
    if (a.inst_row == b.inst_row) {
      return;
    }
    if (a.net_row != 0u && a.net_row == b.net_row) {
      return;
    }
    const int64_t dist = static_cast<int64_t>(std::abs(a.x - b.x))
                         + static_cast<int64_t>(std::abs(a.y - b.y));
    if (dist >= config_.min_pin_pitch_dbu) {
      return;
    }
    // Smooth severity in (0, 1] peaking at 1.0 when pins coincide.
    const double severity = 1.0 - (static_cast<double>(dist) / pitch);
    const double cost = severity * severity;
    inst_risk[a.inst_row] += cost;
    inst_risk[b.inst_row] += cost;
    ++last_summary_.total_conflict_pairs;

    const double track_loss = config_.conflict_track_penalty * severity;
    tile_blocked_tracks_[a.tile_idx] += track_loss;
    if (b.tile_idx != a.tile_idx) {
      tile_blocked_tracks_[b.tile_idx] += track_loss;
    }
  };

  // Intra-tile and immediate forward-neighbor tile pairs (no duplicate pairs).
  constexpr int32_t kNeighborDx[4] = {1, 0, 1, 1};
  constexpr int32_t kNeighborDy[4] = {0, 1, 1, -1};
  for (int32_t tx = 0; tx < config_.nx; ++tx) {
    for (int32_t ty = 0; ty < config_.ny; ++ty) {
      const uint32_t idx = tileIndex(tx, ty);
      const auto& pins = tile_pins[idx];
      for (size_t i = 0; i < pins.size(); ++i) {
        for (size_t j = i + 1; j < pins.size(); ++j) {
          evaluate_pair(pins[i], pins[j]);
        }
      }
      for (int d = 0; d < 4; ++d) {
        const int32_t ntx = tx + kNeighborDx[d];
        const int32_t nty = ty + kNeighborDy[d];
        if (ntx < 0 || ntx >= config_.nx || nty < 0 || nty >= config_.ny) {
          continue;
        }
        const auto& npins = tile_pins[tileIndex(ntx, nty)];
        for (const PinEntry& a : pins) {
          for (const PinEntry& b : npins) {
            evaluate_pair(a, b);
          }
        }
      }
    }
  }

  for (uint32_t t = 0u; t < total_tiles; ++t) {
    tile_blocked_tracks_[t]
        = std::min(config_.tracks_per_tile, tile_blocked_tracks_[t]);
    last_summary_.max_tile_blocked_tracks = std::max(
        last_summary_.max_tile_blocked_tracks, tile_blocked_tracks_[t]);
  }

  for (uint32_t r = 1u; r < num_inst_rows; ++r) {
    if (geom.inst_alive[r] != 0u) {
      analysis.inst_pin_access_cost[r] = static_cast<float>(inst_risk[r]);
      last_summary_.total_pin_access_energy += inst_risk[r];
    }
  }
  return last_summary_;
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

}  // namespace ord::fusion
