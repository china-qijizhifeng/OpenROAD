// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/SurrogateModel.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <tuple>
#include <vector>

#include "odb/db.h"

namespace ord::fusion {

namespace {

double sigmoid(const double x)
{
  const double clamped = std::clamp(x, -30.0, 30.0);
  return 1.0 / (1.0 + std::exp(-clamped));
}

}  // namespace

std::vector<TileFeatures> FastPhysicalSurrogate::extractTileFeatures(
    const FusionStore& store,
    const CongestionGrid& grid,
    const PinAccessRiskModel* pa_model)
{
  const auto& gcfg = grid.config();
  const int32_t nx = gcfg.nx;
  const int32_t ny = gcfg.ny;
  const uint32_t total_tiles
      = static_cast<uint32_t>(nx) * static_cast<uint32_t>(ny);
  std::vector<TileFeatures> feats(total_tiles);

  const double wire_cap = std::max(1e-9, gcfg.tile_wire_capacity);
  const double pin_cap = std::max(1e-9, gcfg.max_pins_per_tile);

  for (int32_t tx = 0; tx < nx; ++tx) {
    for (int32_t ty = 0; ty < ny; ++ty) {
      const uint32_t idx = static_cast<uint32_t>(tx * ny + ty);
      TileFeatures& f = feats[idx];
      f.tx = tx;
      f.ty = ty;
      f.rudy_ratio = grid.wireDemand(tx, ty) / wire_cap;
      f.pin_density_ratio = grid.pinCount(tx, ty) / pin_cap;
      if (pa_model != nullptr) {
        // Map grid tile onto pa_model tile proportionally when resolutions
        // differ.
        const int32_t ptx = std::clamp(
            static_cast<int32_t>(
                (static_cast<int64_t>(tx) * pa_model->config().nx) / nx),
            0,
            pa_model->config().nx - 1);
        const int32_t pty = std::clamp(
            static_cast<int32_t>(
                (static_cast<int64_t>(ty) * pa_model->config().ny) / ny),
            0,
            pa_model->config().ny - 1);
        f.pin_access_blocked_tracks = pa_model->tileBlockedTracks(ptx, pty);
      }
      f.worst_net_slack = 0.0;
    }
  }

  // Project net-level coupling cap & worst slack from FusionStore onto tiles.
  odb::Rect area;
  if (store.block() != nullptr) {
    area = store.block()->getDieArea();
  }
  if (area.dx() > 0 && area.dy() > 0) {
    const double tile_w = std::max(1.0, static_cast<double>(area.dx()) / nx);
    const double tile_h = std::max(1.0, static_cast<double>(area.dy()) / ny);
    const auto& geom = store.geom();
    const auto& topo = store.topo();
    const auto& analysis = store.analysis();
    std::vector<bool> has_slack(total_tiles, false);

    for (uint32_t p = 1u; p < geom.pin_alive.size(); ++p) {
      if (geom.pin_alive[p] == 0u) {
        continue;
      }
      const uint32_t net_row = topo.pin_to_net[p];
      if (net_row == 0u || geom.net_alive[net_row] == 0u) {
        continue;
      }
      const int32_t tx
          = std::clamp(static_cast<int32_t>(
                           std::floor((geom.pin_x[p] - area.xMin()) / tile_w)),
                       0,
                       nx - 1);
      const int32_t ty
          = std::clamp(static_cast<int32_t>(
                           std::floor((geom.pin_y[p] - area.yMin()) / tile_h)),
                       0,
                       ny - 1);
      const uint32_t idx = static_cast<uint32_t>(tx * ny + ty);
      if (net_row < analysis.net_coupling_cap.size()) {
        feats[idx].max_net_coupling_cap
            = std::max(feats[idx].max_net_coupling_cap,
                       static_cast<double>(analysis.net_coupling_cap[net_row]));
      }
      if (net_row < analysis.net_worst_slack.size()) {
        const double slk
            = static_cast<double>(analysis.net_worst_slack[net_row]);
        if (!has_slack[idx]) {
          feats[idx].worst_net_slack = slk;
          has_slack[idx] = true;
        } else {
          feats[idx].worst_net_slack
              = std::min(feats[idx].worst_net_slack, slk);
        }
      }
    }
  }

  return feats;
}

SurrogatePrediction FastPhysicalSurrogate::predict(
    const std::vector<TileFeatures>& features) const
{
  SurrogatePrediction out;
  const size_t n = features.size();
  out.tile_drc_prob.resize(n, 0.0);
  out.tile_si_risk.resize(n, 0.0);
  if (n == 0u) {
    return out;
  }

  std::vector<uint32_t> order(n);
  double sum_drc = 0.0;
  for (size_t i = 0; i < n; ++i) {
    order[i] = static_cast<uint32_t>(i);
    const TileFeatures& f = features[i];
    const double drc_logit = config_.bias_drc + config_.w_rudy * f.rudy_ratio
                             + config_.w_pin * f.pin_density_ratio
                             + config_.w_pa * f.pin_access_blocked_tracks;
    const double drc_p = sigmoid(drc_logit);

    const double neg_slack = std::max(0.0, -f.worst_net_slack);
    const double si_logit = config_.bias_si
                            + config_.w_coupling * f.max_net_coupling_cap
                            + config_.w_neg_slack * neg_slack;
    const double si_p = sigmoid(si_logit);

    out.tile_drc_prob[i] = drc_p;
    out.tile_si_risk[i] = si_p;
    out.max_drc_prob = std::max(out.max_drc_prob, drc_p);
    out.max_si_risk = std::max(out.max_si_risk, si_p);
    sum_drc += drc_p;
    if (drc_p >= config_.hotspot_threshold) {
      ++out.hotspot_tile_count;
    }
  }
  out.mean_drc_prob = sum_drc / static_cast<double>(n);

  std::sort(
      order.begin(), order.end(), [&](const uint32_t a, const uint32_t b) {
        return std::make_tuple(-out.tile_drc_prob[a], a)
               < std::make_tuple(-out.tile_drc_prob[b], b);
      });
  const size_t k = std::min<size_t>(order.size(), config_.max_top_hotspots);
  out.top_hotspot_tiles.assign(order.begin(), order.begin() + k);
  return out;
}

SurrogatePrediction FastPhysicalSurrogate::predictFromState(
    const FusionStore& store,
    const CongestionGrid& grid,
    const PinAccessRiskModel* pa_model) const
{
  const std::vector<TileFeatures> feats
      = extractTileFeatures(store, grid, pa_model);
  return predict(feats);
}

}  // namespace ord::fusion
