// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrCore.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

#include "br/BrAccessFootprint.h"
#include "br/BrPotential.h"

namespace drt::br {

void TargetBoxBound::setup(const SearchRequest& request,
                           const std::vector<Cost>& via_prefix,
                           const Cost min_via_cost,
                           const Cost prune_rate)
{
  const size_t raw_n = request.target_boxes.size();
  const size_t layers = via_prefix.size();
  auto via_gap = [&](const int z0, const int z1) -> Cost {
    const int lo = std::min(z0, z1);
    const int hi = std::max(z0, z1);
    return request.exact_future_cost ? (via_prefix[hi] - via_prefix[lo])
                                     : (hi - lo) * min_via_cost;
  };
  // Exact dominance pruning: drop any box B that is everywhere >= another
  // kept box A under pi_H (zero heuristic loosening).
  std::vector<size_t> kept;
  kept.reserve(raw_n);
  if (prune_rate > 0 && raw_n > 1 && raw_n <= 128) {
    std::vector<size_t> order(raw_n);
    for (size_t b = 0; b < raw_n; b++) {
      order[b] = b;
    }
    std::ranges::sort(order, [&](const size_t a, const size_t b) {
      const Cost ca
          = request.exact_future_cost ? request.target_boxes[a].cost : 0;
      const Cost cb
          = request.exact_future_cost ? request.target_boxes[b].cost : 0;
      return ca < cb;
    });
    for (const size_t bi : order) {
      const TargetBox& b = request.target_boxes[bi];
      const Cost cb = request.exact_future_cost ? b.cost : 0;
      bool dominated = false;
      for (const size_t ai : kept) {
        const TargetBox& a = request.target_boxes[ai];
        const Cost ca = request.exact_future_cost ? a.cost : 0;
        const Cost dx = std::max<Cost>({0, a.xlo - b.xlo, b.xhi - a.xhi});
        const Cost dy = std::max<Cost>({0, a.ylo - b.ylo, b.yhi - a.yhi});
        Cost dz = 0;
        if (a.zlo > b.zlo) {
          dz = std::max(dz, via_gap(b.zlo, a.zlo));
        }
        if (b.zhi > a.zhi) {
          dz = std::max(dz, via_gap(a.zhi, b.zhi));
        }
        if (ca + (dx + dy) * prune_rate + dz <= cb) {
          dominated = true;
          break;
        }
      }
      if (!dominated) {
        kept.push_back(bi);
      }
    }
  } else {
    for (size_t b = 0; b < raw_n; b++) {
      kept.push_back(b);
    }
  }
  const size_t n = kept.size();
  xlo_.resize(n);
  xhi_.resize(n);
  ylo_.resize(n);
  yhi_.resize(n);
  constant_.resize(n * layers);
  min_xlo_ = std::numeric_limits<Coord>::max();
  max_xhi_ = std::numeric_limits<Coord>::min();
  min_ylo_ = std::numeric_limits<Coord>::max();
  max_yhi_ = std::numeric_limits<Coord>::min();
  for (size_t idx = 0; idx < n; idx++) {
    const TargetBox& box = request.target_boxes[kept[idx]];
    xlo_[idx] = box.xlo;
    xhi_[idx] = box.xhi;
    ylo_[idx] = box.ylo;
    yhi_[idx] = box.yhi;
    min_xlo_ = std::min(min_xlo_, box.xlo);
    max_xhi_ = std::max(max_xhi_, box.xhi);
    min_ylo_ = std::min(min_ylo_, box.ylo);
    max_yhi_ = std::max(max_yhi_, box.yhi);
    for (size_t z = 0; z < layers; z++) {
      // Via bound from z to the box's layer range (exact: the cheapest via
      // stack; otherwise layers * cheapest via).
      Cost via = 0;
      const int iz = static_cast<int>(z);
      if (iz < box.zlo) {
        via = request.exact_future_cost ? via_prefix[box.zlo] - via_prefix[iz]
                                        : (box.zlo - iz) * min_via_cost;
      } else if (iz > box.zhi) {
        via = request.exact_future_cost ? via_prefix[iz] - via_prefix[box.zhi]
                                        : (iz - box.zhi) * min_via_cost;
      }
      constant_[z * n + idx] = via + (request.exact_future_cost ? box.cost : 0);
    }
  }
}

Cost PathSearch::futureCost(const int z, const Coord x, const Coord y) const
{
  if (simple_oracle_ != nullptr) {
    return simple_oracle_->query(z, x, y);
  }
  if (req_->future_cost != nullptr) {
    return req_->future_cost->query(z, x, y);
  }
  if (boxes_.empty()) {
    return 0;
  }
  return boxes_.at(z, x, y, min_wire_rate_);
}

Cost PathSearch::jogFactor(const int z, const int i, const int j) const
{
  const TrackLayer& layer = graph_.layers[z];
  if (req_->jog_low_tiles == nullptr) {
    return layer.jog_factor;
  }
  const int t = layer.track_tile[i];
  const int p = layer.pos_tile[j];
  const int tx = layer.horizontal ? p : t;
  const int ty = layer.horizontal ? t : p;
  return (*req_->jog_low_tiles)[z]
                               [static_cast<size_t>(tx) * graph_.tiles_y + ty]
                 != 0
             ? layer.jog_factor_low
             : layer.jog_factor;
}

Cost PathSearch::spreadCost(const int z, const int i, const int j) const
{
  if (req_->spread_cost == 0 || req_->spread_tiles == nullptr) {
    return 0;
  }
  const TrackLayer& layer = graph_.layers[z];
  const int t = layer.track_tile[i];
  const int p = layer.pos_tile[j];
  const int tx = layer.horizontal ? p : t;
  const int ty = layer.horizontal ? t : p;
  if ((*req_->spread_tiles)[z][static_cast<size_t>(tx) * graph_.tiles_y + ty]
      == 0) {
    return 0;
  }
  // A neighbouring track is occupied where its wire vertex has rip-up level
  // at least spread_min_level (fast grid, not counted as a legality query of
  // the path).
  const RipupLevel min_level = std::max<RipupLevel>(1, req_->spread_min_level);
  for (const int di : {-1, 1}) {
    const int i2 = i + di;
    if (i2 >= 0 && i2 < layer.numTracks()
        && reader_.level(z, i2, j, kWire, req_->wire_type) >= min_level) {
      return req_->spread_cost;
    }
  }
  return 0;
}

Cost PathSearch::corridorCost(const int z,
                              const int i,
                              const int j,
                              const Cost base) const
{
  if (req_->corridor_cost_percent == 0
      || !req_->region->widened(graph_.layers[z], z, i, j)) {
    return 0;
  }
  return base * req_->corridor_cost_percent / 100;
}

Cost PathSearch::wireCost(const int z,
                          const int i,
                          const int j,
                          const int j2) const
{
  const TrackLayer& layer = graph_.layers[z];
  const Cost length = std::abs(layer.positions[j2] - layer.positions[j]);
  const Cost spread = spreadCost(z, i, j2);
  const Cost pen = layerPenalty(z);
  if (req_->discounts.empty()) {
    const Cost base = length * (graph_.wire_unit + pen);
    return base + corridorCost(z, i, j2, base) + spread;
  }
  size_t li = 0;
  const bool discounted = local(z, i, std::min(j, j2), li)
                          && (labels_[li].marks & kMarkDiscount) != 0;
  const Cost base
      = length * ((discounted ? req_->discount_rate : graph_.wire_unit) + pen);
  return base + corridorCost(z, i, j2, base) + spread;
}

Cost PathSearch::penalty(const At a, const RipupLevel l) const
{
  if (l == kLegal) {
    return 0;
  }
  return req_->ripup_cost
         * (1 + static_cast<Cost>(grid_.history(graph_.vertex(a.z, a.i, a.j))));
}

bool PathSearch::relax(const int z,
                       const int i,
                       const int j,
                       const Cost g,
                       const Parent parent,
                       const int8_t dir)
{
  size_t li = 0;
  if (!local(z, i, j, li)) {
    return false;
  }
  Label& label = labels_[li];
  if (g >= label.dist) {
    return false;
  }
  label.dist = g;
  label.parent = parent;
  const auto [x, y] = graph_.layers[z].point(i, j);
  push(makeItem(g + futureCost(z, x, y), g, z, i, j, 0, dir));
  return true;
}

bool PathSearch::relaxLocal(const int z,
                            const int i,
                            const int j,
                            const size_t li,
                            const Cost g,
                            const Parent parent,
                            const int8_t dir,
                            Cost& out_key)
{
  Label& label = labelAt(li);
  if (g >= label.dist) {
    return false;
  }
  label.dist = g;
  label.parent = parent;
  const auto [x, y] = graph_.layers[z].point(i, j);
  out_key = g + futureCost(z, x, y);
  push(makeItem(out_key, g, z, i, j, 0, dir));
  return true;
}

bool PathSearch::enteringVia(const int z,
                             const int i,
                             const int j,
                             const Coord reach,
                             At& via) const
{
  const TrackLayer& layer = graph_.layers[z];
  const auto [x0, y0] = layer.point(i, j);
  int ci = i;
  int cj = j;
  while (true) {
    size_t li = 0;
    if (!local(z, ci, cj, li)) {
      return false;
    }
    switch (static_cast<Parent>(labels_[li].parent)) {
      case kSource:
        return false;
      case kFromLower:
        cj--;
        break;
      case kFromHigher:
        cj++;
        break;
      case kFromTrackBelow:
        ci--;
        break;
      case kFromTrackAbove:
        ci++;
        break;
      case kFromLayerBelow:
        via = {z - 1, layer.down_track[cj], layer.down_pos[ci]};
        return true;
      case kFromLayerAbove:
        via = {z, ci, cj};
        return true;
    }
    const auto [x, y] = layer.point(ci, cj);
    if (std::abs(x - x0) > reach || std::abs(y - y0) > reach) {
      return false;
    }
  }
}

void PathSearch::settle(const int z, const int i, const int j, const Cost g)
{
  res_->settled++;
  size_t li = 0;
  local(z, i, j, li);
  const Label& label = labels_[li];
  const bool is_source = (label.marks & kMarkSource) != 0;
  if ((label.marks & kMarkTarget) != 0) {
    const auto& t = req_->targets[label.target_index];
    push(makeItem(g + t.cost, g, z, i, j, label.target_index, 2));
  }
  const TrackLayer& layer = graph_.layers[z];
  const Region& region = *req_->region;
  const At av{z, i, j};
  // Jogs (non-preferred direction, adjacent tracks).
  RipupLevel jog_level = kLegal;
  if (layer.jogs && (is_source || usable(jog_level = level(av, kJog)))) {
    const Cost own = is_source ? 0 : penalty(av, jog_level);
    for (const int di : {-1, 1}) {
      const int i2 = i + di;
      if (i2 < 0 || i2 >= layer.numTracks()
          || !region.contains(layer, z, i2, j)) {
        continue;
      }
      const At aw{z, i2, j};
      const At edge = di > 0 ? av : aw;
      const RipupLevel lw = level(aw, kJog);
      if (!usable(lw)) {
        continue;
      }
      const RipupLevel le = level(edge, kJogEdge);
      if (!usable(le)) {
        continue;
      }
      const Cost jog = (jogFactor(z, i, j) + layerPenalty(z))
                       * std::abs(layer.tracks[i2] - layer.tracks[i]);
      const Cost c = jog + corridorCost(z, i2, j, jog) + penalty(aw, lw)
                     + penalty(edge, le) + own;
      relax(z, i2, j, g + c, di > 0 ? kFromTrackBelow : kFromTrackAbove, 0);
    }
  }
  // Same-net via rules (Lef58Rules.md) on the via layers that have them;
  // the via that entered this layer is looked up once, when needed.
  const SameNetVias* same_net = req_->same_net_vias;
  At entered{-1, 0, 0};
  bool walked = false;
  auto via_ok = [&](const int zv, const int vi, const int vj) {
    if (same_net == nullptr || !same_net->active(zv)) {
      return true;
    }
    if (!same_net->allowed(zv, vi, vj)) {
      return false;
    }
    if (!walked) {
      walked = true;
      if (!is_source) {
        enteringVia(z, i, j, same_net->reach, entered);
      }
    }
    return entered.z != zv
           || same_net->pairAllowed(zv, vi, vj, entered.i, entered.j, z);
  };
  // Via up.
  if (z + 1 < graph_.numLayers()) {
    const int i2 = layer.up_track[j];
    const int j2 = layer.up_pos[i];
    if (i2 >= 0 && j2 >= 0
        && region.contains(graph_.layers[z + 1], z + 1, i2, j2)
        && via_ok(z, i, j)) {
      const At aw{z + 1, i2, j2};
      const RipupLevel pad = level(av, kViaUpPad);
      if (usable(pad)) {
        const RipupLevel cut = level(av, kCutUp);
        if (usable(cut)) {
          const RipupLevel top = level(aw, kViaDownPad);
          if (usable(top)) {
            const Cost c = graph_.via_cost[z] + penalty(av, pad)
                           + penalty(av, cut) + penalty(aw, top);
            relax(z + 1, i2, j2, g + c, kFromLayerBelow, 0);
          }
        }
      }
    }
  }
  // Via down.
  if (z > 0) {
    const int i2 = layer.down_track[j];
    const int j2 = layer.down_pos[i];
    if (i2 >= 0 && j2 >= 0
        && region.contains(graph_.layers[z - 1], z - 1, i2, j2)
        && via_ok(z - 1, i2, j2)) {
      const At aw{z - 1, i2, j2};
      const RipupLevel pad = level(aw, kViaUpPad);
      if (usable(pad)) {
        const RipupLevel cut = level(aw, kCutUp);
        if (usable(cut)) {
          const RipupLevel top = level(av, kViaDownPad);
          if (usable(top)) {
            const Cost c = graph_.via_cost[z - 1] + penalty(aw, pad)
                           + penalty(aw, cut) + penalty(av, top);
            relax(z - 1, i2, j2, g + c, kFromLayerAbove, 0);
          }
        }
      }
    }
  }
}

void PathSearch::setupWindow(const SearchRequest& request)
{
  const Region& region = *request.region;
  int bx_lo = region.bx_lo;
  int by_lo = region.by_lo;
  int bx_hi = region.bx_hi;
  int by_hi = region.by_hi;
  auto include = [&](size_t v) {
    int z, i, j;
    graph_.decode(v, z, i, j);
    const TrackLayer& l = graph_.layers[z];
    const int t = l.track_tile[i];
    const int p = l.pos_tile[j];
    const int tx = l.horizontal ? p : t;
    const int ty = l.horizontal ? t : p;
    bx_lo = std::min(bx_lo, tx);
    bx_hi = std::max(bx_hi, tx);
    by_lo = std::min(by_lo, ty);
    by_hi = std::max(by_hi, ty);
  };
  for (const auto& [v, c] : request.sources) {
    include(v);
  }
  for (const auto& t : request.targets) {
    include(t.vertex);
  }
  window_.assign(graph_.numLayers(), Window{});
  size_t total = 0;
  for (int z = 0; z < graph_.numLayers(); z++) {
    const TrackLayer& l = graph_.layers[z];
    const int tlo = l.horizontal ? by_lo : bx_lo;
    const int thi = l.horizontal ? by_hi : bx_hi;
    const int plo = l.horizontal ? bx_lo : by_lo;
    const int phi = l.horizontal ? bx_hi : by_hi;
    Window& w = window_[z];
    w.i0 = static_cast<int>(
        std::lower_bound(l.track_tile.begin(), l.track_tile.end(), tlo)
        - l.track_tile.begin());
    const int i1 = static_cast<int>(
        std::upper_bound(l.track_tile.begin(), l.track_tile.end(), thi)
        - l.track_tile.begin());
    w.j0 = static_cast<int>(
        std::lower_bound(l.pos_tile.begin(), l.pos_tile.end(), plo)
        - l.pos_tile.begin());
    const int j1 = static_cast<int>(
        std::upper_bound(l.pos_tile.begin(), l.pos_tile.end(), phi)
        - l.pos_tile.begin());
    w.ni = std::max(0, i1 - w.i0);
    w.nj = std::max(0, j1 - w.j0);
    w.wbase = total;
    total += static_cast<size_t>(w.ni) * w.nj;
  }
  epoch_ = labels_.reset(total, request.label_limit);
  label_page_ = std::numeric_limits<size_t>::max();
  label_ptr_ = nullptr;
  for (const DiscountRun& run : request.discounts) {
    for (int j = run.jlo; j < run.jhi; j++) {
      size_t li = 0;
      if (local(run.z, run.i, j, li)) {
        labels_[li].marks |= kMarkDiscount;
      }
    }
  }
}

bool PathSearch::settleFast(const int z,
                            const int i,
                            const int j,
                            const size_t li,
                            const Cost g,
                            const Cost key,
                            const uint64_t own_word,
                            const bool has_below,
                            const uint64_t below_word,
                            const bool has_above,
                            const uint64_t above_word,
                            bool& sink_pushed)
{
  const SearchRequest& request = *req_;
  const Region& region = *request.region;
  const TrackLayer& layer = graph_.layers[z];
  const int tiles_y = region.tiles_y;
  const bool horiz = layer.horizontal;
  const int wire_type = request.wire_type;
  const int s_jog = FastGrid::wiringShift(wire_type, 1);
  const int s_via_up = FastGrid::wiringShift(wire_type, 2);
  const int s_via_down = FastGrid::wiringShift(wire_type, 3);
  const int s_cut0 = FastGrid::viaShift(wire_type, 0);
  const int s_cut1 = FastGrid::viaShift(wire_type, 1);

  bool tie_pushed = false;
  sink_pushed = false;
  res_->settled++;
  const Label& lbl = labelAt(li);
  const bool is_source = (lbl.marks & kMarkSource) != 0;
  if ((lbl.marks & kMarkTarget) != 0) [[unlikely]] {
    const auto& t = request.targets[lbl.target_index];
    const Cost skey = g + t.cost;
    push(makeItem(skey, g, z, i, j, lbl.target_index, 2));
    if (skey <= key) {
      tie_pushed = true;
      sink_pushed = true;
    }
  }
  const At av{z, i, j};

  // Jogs (non-preferred direction, adjacent tracks).
  if (layer.jogs) {
    const RipupLevel own_jog = FastGrid::field(own_word, s_jog);
    if (is_source || usable(own_jog)) {
      const Cost own_pen = is_source ? 0 : penaltyFast(av, own_jog);
      const int pt = layer.pos_tile[j];
      const int tt = layer.track_tile[i];
      const size_t own_tile = horiz ? static_cast<size_t>(pt) * tiles_y + tt
                                    : static_cast<size_t>(tt) * tiles_y + pt;
      const Cost jog_fac = (request.jog_low_tiles != nullptr
                            && (*request.jog_low_tiles)[z][own_tile] != 0)
                               ? layer.jog_factor_low
                               : layer.jog_factor;
      const uint8_t* const reg_z = region.allowed[z].data();
      const Window& win = window_[z];
      const bool has_corridor = request.corridor_cost_percent != 0;
      if (i > 0 && i - 1 >= win.i0) {
        const int tt2 = layer.track_tile[i - 1];
        const uint8_t cell2
            = reg_z[horiz ? static_cast<size_t>(pt) * tiles_y + tt2
                          : static_cast<size_t>(tt2) * tiles_y + pt];
        if (cell2 != 0) {
          const Cost jog
              = jog_fac * std::abs(layer.tracks[i - 1] - layer.tracks[i]);
          const Cost corr
              = (has_corridor && cell2 == 2)
                    ? (jog * request.corridor_cost_percent / 100)
                    : 0;
          const Cost base_c = jog + corr + own_pen;
          const size_t li2 = li - win.nj;
          if (g + base_c < peekDist(li2)) {
            uint64_t w2;
            if (has_below) {
              w2 = below_word;
            } else {
              w2 = reader_.wiringWordUnchecked(z, i - 1, j);
              counters_.fast_grid++;
            }
            const RipupLevel lw = FastGrid::field(w2, s_jog);
            if (usable(lw)) {
              const RipupLevel le = ((w2 >> FastGrid::kJogEdgeBit) & 1)
                                        ? oracleEdgeLevel(z, i - 1, j, kJogEdge)
                                        : std::max(own_jog, lw);
              if (usable(le)) {
                const At aw{z, i - 1, j};
                const Cost c
                    = base_c + penaltyFast(aw, lw) + penaltyFast(aw, le);
                Cost pkey = 0;
                if (relaxLocal(
                        z, i - 1, j, li2, g + c, kFromTrackAbove, 0, pkey)
                    && pkey <= key) {
                  tie_pushed = true;
                }
              }
            }
          }
        }
      }
      if (i + 1 < layer.numTracks() && i + 1 < win.i0 + win.ni) {
        const int tt2 = layer.track_tile[i + 1];
        const uint8_t cell2
            = reg_z[horiz ? static_cast<size_t>(pt) * tiles_y + tt2
                          : static_cast<size_t>(tt2) * tiles_y + pt];
        if (cell2 != 0) {
          const Cost jog
              = jog_fac * std::abs(layer.tracks[i + 1] - layer.tracks[i]);
          const Cost corr
              = (has_corridor && cell2 == 2)
                    ? (jog * request.corridor_cost_percent / 100)
                    : 0;
          const Cost base_c = jog + corr + own_pen;
          const size_t li2 = li + win.nj;
          if (g + base_c < peekDist(li2)) {
            uint64_t w2;
            if (has_above) {
              w2 = above_word;
            } else {
              w2 = reader_.wiringWordUnchecked(z, i + 1, j);
              counters_.fast_grid++;
            }
            const RipupLevel lw = FastGrid::field(w2, s_jog);
            if (usable(lw)) {
              const RipupLevel le = ((own_word >> FastGrid::kJogEdgeBit) & 1)
                                        ? oracleEdgeLevel(z, i, j, kJogEdge)
                                        : std::max(own_jog, lw);
              if (usable(le)) {
                const At aw{z, i + 1, j};
                const Cost c
                    = base_c + penaltyFast(aw, lw) + penaltyFast(av, le);
                Cost pkey = 0;
                if (relaxLocal(
                        z, i + 1, j, li2, g + c, kFromTrackBelow, 0, pkey)
                    && pkey <= key) {
                  tie_pushed = true;
                }
              }
            }
          }
        }
      }
    }
  }

  // Same-net via rules: looked up lazily only if a via is otherwise legal.
  const SameNetVias* same_net = request.same_net_vias;
  At entered{-1, 0, 0};
  bool walked = false;
  auto via_ok = [&](const int zv, const int vi, const int vj) {
    if (same_net == nullptr || !same_net->active(zv)) {
      return true;
    }
    if (!same_net->allowed(zv, vi, vj)) {
      return false;
    }
    if (!walked) {
      walked = true;
      if (!is_source) {
        enteringVia(z, i, j, same_net->reach, entered);
      }
    }
    return entered.z != zv
           || same_net->pairAllowed(zv, vi, vj, entered.i, entered.j, z);
  };

  // Via up: check own pad and destination lower-bound before reading FastGrid
  // words or walking enteringVia.
  if (z + 1 < graph_.numLayers()) {
    const RipupLevel pad = FastGrid::field(own_word, s_via_up);
    if (usable(pad)) {
      const int i2 = layer.up_track[j];
      if (i2 >= 0) {
        const int j2 = layer.up_pos[i];
        size_t li2 = 0;
        if (j2 >= 0 && region.contains(graph_.layers[z + 1], z + 1, i2, j2)
            && local(z + 1, i2, j2, li2)) {
          const Cost base_c = graph_.via_cost[z] + penaltyFast(av, pad);
          if (g + base_c < peekDist(li2)) {
            const int c_idx = grid_.viaIndex(z, j);
            if (c_idx >= 0) {
              const uint64_t vw = reader_.viaWordUnchecked(z, i, c_idx);
              counters_.fast_grid++;
              const RipupLevel cut = std::max(FastGrid::field(vw, s_cut0),
                                              FastGrid::field(vw, s_cut1));
              if (usable(cut)) {
                const Cost c_cut = base_c + penaltyFast(av, cut);
                if (g + c_cut < peekDist(li2)) {
                  const uint64_t tw
                      = reader_.wiringWordUnchecked(z + 1, i2, j2);
                  counters_.fast_grid++;
                  const RipupLevel top = FastGrid::field(tw, s_via_down);
                  if (usable(top) && via_ok(z, i, j)) {
                    const At aw{z + 1, i2, j2};
                    const Cost c = c_cut + penaltyFast(aw, top);
                    Cost pkey = 0;
                    if (relaxLocal(z + 1,
                                   i2,
                                   j2,
                                   li2,
                                   g + c,
                                   kFromLayerBelow,
                                   0,
                                   pkey)
                        && pkey <= key) {
                      tie_pushed = true;
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }

  // Via down: check own pad and destination lower-bound before reading FastGrid
  // words or walking enteringVia.
  if (z > 0) {
    const RipupLevel top = FastGrid::field(own_word, s_via_down);
    if (usable(top)) {
      const int i2 = layer.down_track[j];
      if (i2 >= 0) {
        const int j2 = layer.down_pos[i];
        size_t li2 = 0;
        if (j2 >= 0 && region.contains(graph_.layers[z - 1], z - 1, i2, j2)
            && local(z - 1, i2, j2, li2)) {
          const Cost base_c = graph_.via_cost[z - 1] + penaltyFast(av, top);
          if (g + base_c < peekDist(li2)) {
            const int c_idx = grid_.viaIndex(z - 1, j2);
            if (c_idx >= 0) {
              const uint64_t pw = reader_.wiringWordUnchecked(z - 1, i2, j2);
              counters_.fast_grid++;
              const RipupLevel pad = FastGrid::field(pw, s_via_up);
              if (usable(pad)) {
                const At aw{z - 1, i2, j2};
                const Cost c_pad = base_c + penaltyFast(aw, pad);
                if (g + c_pad < peekDist(li2)) {
                  const uint64_t vw
                      = reader_.viaWordUnchecked(z - 1, i2, c_idx);
                  counters_.fast_grid++;
                  const RipupLevel cut = std::max(FastGrid::field(vw, s_cut0),
                                                  FastGrid::field(vw, s_cut1));
                  if (usable(cut) && via_ok(z - 1, i2, j2)) {
                    const Cost c = c_pad + penaltyFast(aw, cut);
                    Cost pkey = 0;
                    if (relaxLocal(z - 1,
                                   i2,
                                   j2,
                                   li2,
                                   g + c,
                                   kFromLayerAbove,
                                   0,
                                   pkey)
                        && pkey <= key) {
                      tie_pushed = true;
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  return tie_pushed;
}

void PathSearch::runFastLoop()
{
  const SearchRequest& request = *req_;
  SearchResult& result = *res_;
  const Region& region = *request.region;
  const int tiles_y = region.tiles_y;
  const int wire_type = request.wire_type;
  const int s_wire = FastGrid::wiringShift(wire_type, 0);
  const bool has_spread
      = request.spread_cost != 0 && request.spread_tiles != nullptr;
  const bool has_corridor = request.corridor_cost_percent != 0;
  const bool has_discounts = !request.discounts.empty();
  const bool use_oracle = request.future_cost != nullptr;
  const bool has_boxes = !boxes_.empty();

  struct RayStep
  {
    int j = 0;
    size_t li = 0;
    Cost g = 0;
    Cost h = 0;
    Cost key = 0;
    uint64_t own_word = 0;
    RipupLevel own_wire = kLegal;
    bool has_below = false;
    uint64_t below_word = 0;
    bool has_above = false;
    uint64_t above_word = 0;
  };

  while (!queue_.empty()) {
    if (labels_.overflow()) [[unlikely]] {
      result.aborted = true;
      break;
    }
    const Item item = queue_.pop();
    result.heap_pops++;
    const int item_dir = VertexOrder::dir(item.order);
    if (item_dir == 1 || item_dir == -1) {
      result.run_label_pops++;
    }
    const int z = order_.z(item.order);
    const int i = order_.i(item.order);
    int cj = order_.j(item.order);
    if (item_dir == 2) [[unlikely]] {
      result.found = true;
      result.cost = item.key;
      result.target_id = request.targets[item.aux].id;
      result.target_vertex = graph_.vertex(z, i, cj);
      break;
    }
    size_t cli = 0;
    local(z, i, cj, cli);
    if (item.g > labelAt(cli).dist) {
      continue;
    }

    const TrackLayer& layer = graph_.layers[z];
    const Window& win = window_[z];
    const int num_tracks = layer.numTracks();
    const int num_pos = layer.numPositions();
    const bool horiz = layer.horizontal;
    const int track_tile = layer.track_tile[i];
    const uint8_t* const reg_z = region.allowed[z].data();
    const uint8_t* const spread_z
        = has_spread ? (*request.spread_tiles)[z].data() : nullptr;

    Cost cur_g = item.g;
    Cost cur_key = item.key;
    Cost cur_h
        = (simple_oracle_ != nullptr || !use_oracle) ? (cur_key - cur_g) : 0;
    int cur_dir = item_dir;
    uint64_t own_word = reader_.wiringWordUnchecked(z, i, cj);
    counters_.fast_grid++;
    RipupLevel own_wire = FastGrid::field(own_word, s_wire);
    bool has_below = false;
    uint64_t below_word = 0;
    bool has_above = false;
    uint64_t above_word = 0;

    auto eval_step = [&](const int d, RayStep& out) -> bool {
      const int j2 = cj + d;
      if (j2 < 0 || j2 >= num_pos) {
        return false;
      }
      const int pt2 = layer.pos_tile[j2];
      const size_t tidx = horiz
                              ? static_cast<size_t>(pt2) * tiles_y + track_tile
                              : static_cast<size_t>(track_tile) * tiles_y + pt2;
      const uint8_t cell2 = reg_z[tidx];
      if (cell2 == 0) {
        return false;
      }
      const int dj2 = j2 - win.j0;
      if (dj2 < 0 || dj2 >= win.nj) {
        return false;
      }
      const size_t li2 = static_cast<size_t>(static_cast<ptrdiff_t>(cli) + d);
      const Cost length = d > 0 ? (layer.positions[j2] - layer.positions[cj])
                                : (layer.positions[cj] - layer.positions[j2]);
      Cost rate = graph_.wire_unit;
      if (has_discounts) [[unlikely]] {
        const size_t disc_li = d > 0 ? cli : li2;
        if ((labelAt(disc_li).marks & kMarkDiscount) != 0) {
          rate = request.discount_rate;
        }
      }
      const Cost base = length * rate;
      const Cost corr = (has_corridor && cell2 == 2)
                            ? (base * request.corridor_cost_percent / 100)
                            : 0;
      const Cost min_ng = cur_g + base + corr;
      // Exact pre-check: all remaining terms (spread, rip-up penalties) are
      // non-negative, so skip fast-grid and neighbor-track reads when the
      // vertex already has a label <= min_ng.
      if (min_ng >= peekDist(li2)) {
        return false;
      }
      const uint64_t next_word = reader_.wiringWordUnchecked(z, i, j2);
      counters_.fast_grid++;
      const RipupLevel lw = FastGrid::field(next_word, s_wire);
      if (!usable(lw)) {
        return false;
      }
      const uint64_t lower_word = d > 0 ? own_word : next_word;
      RipupLevel le;
      if ((lower_word >> FastGrid::kWireEdgeBit) & 1) [[unlikely]] {
        le = oracleEdgeLevel(z, i, d > 0 ? cj : j2, kWireEdge);
        if (!usable(le)) {
          return false;
        }
      } else {
        le = std::max(own_wire, lw);
        if (!usable(le)) {
          return false;
        }
      }
      Cost spread = 0;
      bool hb = false;
      uint64_t bw = 0;
      bool ha = false;
      uint64_t aw_word = 0;
      if (has_spread && spread_z[tidx] != 0) {
        if (i > 0) {
          bw = reader_.wiringWordUnchecked(z, i - 1, j2);
          hb = true;
          if (FastGrid::field(bw, s_wire) != kLegal) {
            spread = request.spread_cost;
          }
        }
        if (spread == 0 && i + 1 < num_tracks) {
          aw_word = reader_.wiringWordUnchecked(z, i + 1, j2);
          ha = true;
          if (FastGrid::field(aw_word, s_wire) != kLegal) {
            spread = request.spread_cost;
          }
        }
      }
      const Cost ng = min_ng + spread + penaltyFast(At{z, i, j2}, lw)
                      + penaltyFast(At{z, i, d > 0 ? cj : j2}, le);
      Label& next_lbl = labelAt(li2);
      if (ng >= next_lbl.dist) {
        return false;
      }
      next_lbl.dist = ng;
      next_lbl.parent = d > 0 ? kFromLower : kFromHigher;
      Cost nh = 0;
      if (simple_oracle_ != nullptr) {
        Cost delta = 0;
        if (cur_h < kInfCost
            && simple_oracle_->rayDelta(
                z, horiz, layer.positions[cj], layer.positions[j2], delta)) {
          nh = cur_h + delta;
        } else {
          const auto [x2, y2] = layer.point(i, j2);
          nh = simple_oracle_->query(z, x2, y2);
        }
      } else if (use_oracle) {
        const auto [x2, y2] = layer.point(i, j2);
        nh = request.future_cost->query(z, x2, y2);
      } else if (has_boxes) {
        Cost delta = 0;
        if (boxes_.rayDelta(horiz,
                            layer.positions[cj],
                            layer.positions[j2],
                            min_wire_rate_,
                            delta)) {
          nh = cur_h + delta;
        } else {
          const auto [x2, y2] = layer.point(i, j2);
          nh = boxes_.at(z, x2, y2, min_wire_rate_);
        }
      }
      out.j = j2;
      out.li = li2;
      out.g = ng;
      out.h = nh;
      out.key = ng + nh;
      out.own_word = next_word;
      out.own_wire = lw;
      out.has_below = hb;
      out.below_word = bw;
      out.has_above = ha;
      out.above_word = aw_word;
      return true;
    };

    auto advance_to = [&](const RayStep& s, const int d) {
      cj = s.j;
      cli = s.li;
      cur_g = s.g;
      cur_h = s.h;
      cur_key = s.key;
      cur_dir = d;
      own_word = s.own_word;
      own_wire = s.own_wire;
      has_below = s.has_below;
      below_word = s.below_word;
      has_above = s.has_above;
      above_word = s.above_word;
      result.ray_inline_steps++;
    };

    bool aborted = false;
    while (true) {
      bool sink_pushed = false;
      const bool tie_pushed = settleFast(z,
                                         i,
                                         cj,
                                         cli,
                                         cur_g,
                                         cur_key,
                                         own_word,
                                         has_below,
                                         below_word,
                                         has_above,
                                         above_word,
                                         sink_pushed);
      if (cur_dir == 0) {
        const bool is_source = (labelAt(cli).marks & kMarkSource) != 0;
        if (!is_source && !usable(own_wire)) {
          break;
        }
        RayStep s_lo;
        RayStep s_hi;
        const bool ok_lo = eval_step(-1, s_lo);
        const bool ok_hi = eval_step(1, s_hi);
        if (!ok_lo && !ok_hi) {
          break;
        }
        if (ok_lo && ok_hi) {
          const Item it_lo = makeItem(s_lo.key, s_lo.g, z, i, s_lo.j, 0, -1);
          const Item it_hi = makeItem(s_hi.key, s_hi.g, z, i, s_hi.j, 0, 1);
          if (it_lo > it_hi) {
            push(it_lo);
            if (!labels_.overflow()
                && ((use_oracle && !sink_pushed && s_hi.key <= cur_key
                     && s_hi.g > cur_g)
                    || queue_.beatsTop(it_hi))) {
              advance_to(s_hi, 1);
              continue;
            }
            push(it_hi);
          } else {
            push(it_hi);
            if (!labels_.overflow()
                && ((use_oracle && !sink_pushed && s_lo.key <= cur_key
                     && s_lo.g > cur_g)
                    || queue_.beatsTop(it_lo))) {
              advance_to(s_lo, -1);
              continue;
            }
            push(it_lo);
          }
          break;
        }
        const int d = ok_hi ? 1 : -1;
        const RayStep& s = ok_hi ? s_hi : s_lo;
        if (labels_.overflow()) [[unlikely]] {
          aborted = true;
          break;
        }
        if (((!tie_pushed) || (use_oracle && !sink_pushed)) && s.key <= cur_key
            && s.g > cur_g) {
          advance_to(s, d);
          continue;
        }
        const Item next_item = makeItem(s.key, s.g, z, i, s.j, 0, d);
        if (queue_.beatsTop(next_item)) {
          advance_to(s, d);
          continue;
        }
        push(next_item);
        break;
      }

      RayStep s;
      if (!eval_step(cur_dir, s)) {
        break;
      }
      if (labels_.overflow()) [[unlikely]] {
        aborted = true;
        break;
      }
      if (((!tie_pushed) || (use_oracle && !sink_pushed)) && s.key <= cur_key
          && s.g > cur_g) {
        advance_to(s, cur_dir);
        continue;
      }
      const Item next_item = makeItem(s.key, s.g, z, i, s.j, 0, cur_dir);
      if (queue_.beatsTop(next_item)) {
        advance_to(s, cur_dir);
        continue;
      }
      push(next_item);
      break;
    }
    if (aborted) [[unlikely]] {
      result.aborted = true;
      break;
    }
  }
}

void PathSearch::initSearchState(const SearchRequest& request)
{
  {
    // Item::order field widths from the largest track and position counts.
    int tracks = 1;
    int positions = 1;
    for (const TrackLayer& l : graph_.layers) {
      tracks = std::max(tracks, l.numTracks());
      positions = std::max(positions, l.numPositions());
    }
    if (!order_.setup(graph_.numLayers(), tracks, positions)) {
      throw std::length_error("PathSearch: track graph too large for Item");
    }
  }
  boxes_.setup(request,
               via_prefix_,
               min_via_cost_,
               request.ray_fast_forward ? min_wire_rate_ : 0);
  setupWindow(request);
  window_ready_ = true;
}

bool PathSearch::tryFastPatternPath(const SearchRequest& request,
                                    SearchResult& result)
{
  bool any_unidir = false;
  for (int z = 0; z < graph_.numLayers(); z++) {
    if (!graph_.layers[z].jogs) {
      any_unidir = true;
      break;
    }
  }
  const size_t max_ep = any_unidir ? 32 : 8;
  if (!request.pattern_fast_path || request.ripup
      || request.wire_type >= grid_.numWireTypes()
      || AccessFootprint::currentForRead() != nullptr
      || !request.discounts.empty() || !request.layer_wire_penalty.empty()
      || request.spread_min_level > 1 || request.sources.empty()
      || request.targets.empty() || request.sources.size() > max_ep
      || request.targets.size() > max_ep
      || (request.label_limit > 0 && request.label_limit < 4096)) {
    return false;
  }

  const int num_layers = graph_.numLayers();
  const Cost wu = graph_.wire_unit;
  for (int z = 0; z < num_layers; z++) {
    const TrackLayer& l = graph_.layers[z];
    if (l.jogs && (l.jog_factor < wu || l.jog_factor_low < wu)) {
      return false;
    }
  }
  const Region& region = *request.region;
  const int tiles_y = region.tiles_y;
  const int wire_type = request.wire_type;
  const int s_wire = FastGrid::wiringShift(wire_type, 0);
  const int s_via_up = FastGrid::wiringShift(wire_type, 2);
  const int s_via_down = FastGrid::wiringShift(wire_type, 3);
  const int s_cut0 = FastGrid::viaShift(wire_type, 0);
  const int s_cut1 = FastGrid::viaShift(wire_type, 1);
  const bool has_spread
      = request.spread_cost != 0 && request.spread_tiles != nullptr;
  const bool has_corridor = request.corridor_cost_percent != 0;
  const SameNetVias* same_net = request.same_net_vias;

  struct Endpoint
  {
    size_t vertex;
    int z;
    int i;
    int j;
    Coord x;
    Coord y;
    Cost cost;
    int aux;
  };
  std::array<Endpoint, 32> srcs{};
  int n_src = 0;
  for (size_t k = 0; k < request.sources.size(); k++) {
    const auto [v, c] = request.sources[k];
    bool dup = false;
    for (int s = 0; s < n_src; s++) {
      if (srcs[s].vertex == v) {
        if (c < srcs[s].cost) {
          srcs[s].cost = c;
          srcs[s].aux = static_cast<int>(k);
        }
        dup = true;
        break;
      }
    }
    if (!dup) {
      int z, i, j;
      graph_.decode(v, z, i, j);
      const auto [x, y] = graph_.layers[z].point(i, j);
      srcs[n_src++] = {v, z, i, j, x, y, c, static_cast<int>(k)};
    }
  }
  std::array<Endpoint, 32> tgts{};
  int n_tgt = 0;
  for (size_t k = 0; k < request.targets.size(); k++) {
    const SearchRequest::Target& t = request.targets[k];
    bool dup = false;
    for (int q = 0; q < n_tgt; q++) {
      if (tgts[q].vertex == t.vertex) {
        if (t.cost < tgts[q].cost) {
          tgts[q].cost = t.cost;
          tgts[q].aux = static_cast<int>(k);
        }
        dup = true;
        break;
      }
    }
    if (!dup) {
      int z, i, j;
      graph_.decode(t.vertex, z, i, j);
      const auto [x, y] = graph_.layers[z].point(i, j);
      tgts[n_tgt++] = {t.vertex, z, i, j, x, y, t.cost, static_cast<int>(k)};
    }
  }

  // Exact admissible lower bound for every (source, target) pair.
  auto two_via_lb = [&](const int z) -> Cost {
    Cost c = kInfCost;
    if (z + 1 < num_layers) {
      c = std::min(c, 2 * graph_.via_cost[z]);
    }
    if (z > 0) {
      c = std::min(c, 2 * graph_.via_cost[z - 1]);
    }
    return c;
  };
  auto pair_lb = [&](const Endpoint& s, const Endpoint& t) -> Cost {
    const Cost dx = std::abs(s.x - t.x);
    const Cost dy = std::abs(s.y - t.y);
    const Cost via = std::abs(via_prefix_[t.z] - via_prefix_[s.z]);
    Cost lb = s.cost + t.cost + (dx + dy) * wu + via;
    if (s.z == t.z && s.i != t.i) {
      const TrackLayer& l = graph_.layers[s.z];
      const Cost d_perp = l.horizontal ? dy : dx;
      Cost extra = two_via_lb(s.z);
      if (l.jogs) {
        const Cost min_jf
            = request.jog_low_tiles != nullptr
                  ? std::min(l.jog_factor, l.jog_factor_low)
                  : l.jog_factor;
        if (min_jf > wu) {
          extra = std::min(extra, d_perp * (min_jf - wu));
        } else {
          extra = 0;
        }
      }
      if (extra >= kInfCost) {
        return kInfCost;
      }
      lb += extra;
    }
    return lb;
  };

  Cost global_min_lb = kInfCost;
  struct PairCand
  {
    int si;
    int ti;
  };
  std::array<PairCand, 32> tied{};
  const int max_tied = any_unidir ? 32 : 8;
  int n_tied = 0;
  for (int si = 0; si < n_src; si++) {
    for (int ti = 0; ti < n_tgt; ti++) {
      const Cost lb = pair_lb(srcs[si], tgts[ti]);
      if (lb < global_min_lb) {
        global_min_lb = lb;
        n_tied = 0;
        tied[n_tied++] = {si, ti};
      } else if (lb == global_min_lb && n_tied < max_tied) {
        tied[n_tied++] = {si, ti};
      }
    }
  }
  if (global_min_lb >= kInfCost || n_tied == 0) {
    return false;
  }
  if (n_tied > 1) {
    std::sort(tied.begin(),
              tied.begin() + n_tied,
              [&](const PairCand& a, const PairCand& b) {
                const Endpoint& ta = tgts[a.ti];
                const Endpoint& tb = tgts[b.ti];
                if (ta.vertex != tb.vertex) {
                  return ta.vertex < tb.vertex;
                }
                return srcs[a.si].vertex < srcs[b.si].vertex;
              });
  }

  std::vector<size_t> path_fwd;
  path_fwd.reserve(64);

  auto check_wire_run = [&](const int z,
                            const int i,
                            const int j0,
                            const int j1,
                            const bool start_is_source,
                            Cost& cost_acc) -> bool {
    if (j0 == j1) {
      return true;
    }
    const TrackLayer& layer = graph_.layers[z];
    const int d = j1 > j0 ? 1 : -1;
    const bool horiz = layer.horizontal;
    const int tt = layer.track_tile[i];
    const uint8_t* const reg_z = region.allowed[z].data();
    const uint8_t* const spread_z
        = has_spread ? (*request.spread_tiles)[z].data() : nullptr;
    const int num_tracks = layer.numTracks();

    uint64_t own_word = reader_.wiringWordUnchecked(z, i, j0);
    counters_.fast_grid++;
    RipupLevel own_wire = FastGrid::field(own_word, s_wire);
    if (!start_is_source && own_wire != kLegal) {
      return false;
    }
    for (int cj = j0; cj != j1;) {
      const int j2 = cj + d;
      const int pt2 = layer.pos_tile[j2];
      const size_t tidx
          = horiz ? static_cast<size_t>(pt2) * tiles_y + tt
                  : static_cast<size_t>(tt) * tiles_y + pt2;
      const uint8_t cell2 = reg_z[tidx];
      if (cell2 == 0 || (has_corridor && cell2 == 2)) {
        return false;
      }
      const uint64_t next_word = reader_.wiringWordUnchecked(z, i, j2);
      counters_.fast_grid++;
      const RipupLevel lw = FastGrid::field(next_word, s_wire);
      if (lw != kLegal) {
        return false;
      }
      const uint64_t lower_word = d > 0 ? own_word : next_word;
      if ((lower_word >> FastGrid::kWireEdgeBit) & 1) [[unlikely]] {
        if (oracleEdgeLevel(z, i, d > 0 ? cj : j2, kWireEdge) != kLegal) {
          return false;
        }
      }
      if (has_spread && spread_z[tidx] != 0) {
        if (i > 0
            && FastGrid::field(reader_.wiringWordUnchecked(z, i - 1, j2), s_wire)
                   != kLegal) {
          return false;
        }
        if (i + 1 < num_tracks
            && FastGrid::field(reader_.wiringWordUnchecked(z, i + 1, j2), s_wire)
                   != kLegal) {
          return false;
        }
      }
      cost_acc += (d > 0 ? (layer.positions[j2] - layer.positions[cj])
                         : (layer.positions[cj] - layer.positions[j2]))
                  * wu;
      path_fwd.push_back(graph_.vertex(z, i, j2));
      own_word = next_word;
      own_wire = lw;
      cj = j2;
    }
    return true;
  };

  auto check_via = [&](const int z_from,
                       const int i_from,
                       const int j_from,
                       const int z_to,
                       int& i_to,
                       int& j_to,
                       At& last_via,
                       Cost& cost_acc) -> bool {
    const TrackLayer& l_from = graph_.layers[z_from];
    int zv = 0;
    int vi = 0;
    int vj = 0;
    if (z_to == z_from + 1) {
      i_to = l_from.up_track[j_from];
      j_to = l_from.up_pos[i_from];
      if (i_to < 0 || j_to < 0
          || !region.contains(graph_.layers[z_to], z_to, i_to, j_to)) {
        return false;
      }
      const uint64_t pw = reader_.wiringWordUnchecked(z_from, i_from, j_from);
      counters_.fast_grid++;
      if (FastGrid::field(pw, s_via_up) != kLegal) {
        return false;
      }
      const int c_idx = grid_.viaIndex(z_from, j_from);
      if (c_idx < 0) {
        return false;
      }
      const uint64_t vw = reader_.viaWordUnchecked(z_from, i_from, c_idx);
      counters_.fast_grid++;
      if (FastGrid::field(vw, s_cut0) != kLegal
          || FastGrid::field(vw, s_cut1) != kLegal) {
        return false;
      }
      const uint64_t tw = reader_.wiringWordUnchecked(z_to, i_to, j_to);
      counters_.fast_grid++;
      if (FastGrid::field(tw, s_via_down) != kLegal) {
        return false;
      }
      zv = z_from;
      vi = i_from;
      vj = j_from;
    } else if (z_to == z_from - 1) {
      i_to = l_from.down_track[j_from];
      j_to = l_from.down_pos[i_from];
      if (i_to < 0 || j_to < 0
          || !region.contains(graph_.layers[z_to], z_to, i_to, j_to)) {
        return false;
      }
      const uint64_t tw = reader_.wiringWordUnchecked(z_from, i_from, j_from);
      counters_.fast_grid++;
      if (FastGrid::field(tw, s_via_down) != kLegal) {
        return false;
      }
      const int c_idx = grid_.viaIndex(z_to, j_to);
      if (c_idx < 0) {
        return false;
      }
      const uint64_t pw = reader_.wiringWordUnchecked(z_to, i_to, j_to);
      counters_.fast_grid++;
      if (FastGrid::field(pw, s_via_up) != kLegal) {
        return false;
      }
      const uint64_t vw = reader_.viaWordUnchecked(z_to, i_to, c_idx);
      counters_.fast_grid++;
      if (FastGrid::field(vw, s_cut0) != kLegal
          || FastGrid::field(vw, s_cut1) != kLegal) {
        return false;
      }
      zv = z_to;
      vi = i_to;
      vj = j_to;
    } else {
      return false;
    }
    if (same_net != nullptr && same_net->active(zv)) {
      if (!same_net->allowed(zv, vi, vj)) {
        return false;
      }
      if (last_via.z == zv) {
        const auto [x0, y0] = graph_.layers[zv].point(last_via.i, last_via.j);
        const auto [x1, y1] = graph_.layers[zv].point(vi, vj);
        if (std::abs(x1 - x0) <= same_net->reach
            && std::abs(y1 - y0) <= same_net->reach
            && !same_net->pairAllowed(
                zv, vi, vj, last_via.i, last_via.j, z_from)) {
          return false;
        }
      }
    }
    last_via = At{zv, vi, vj};
    cost_acc += graph_.via_cost[zv];
    path_fwd.push_back(graph_.vertex(z_to, i_to, j_to));
    return true;
  };

  auto accept = [&](const Endpoint& t, const Cost total_cost) -> bool {
    if (path_fwd.empty() || path_fwd.back() != t.vertex
        || total_cost > global_min_lb) {
      return false;
    }
    result.found = true;
    result.cost = total_cost;
    result.target_id = request.targets[t.aux].id;
    result.target_vertex = t.vertex;
    result.path.assign(path_fwd.rbegin(), path_fwd.rend());
    result.fast_grid_queries = counters_.fast_grid;
    result.checker_queries = counters_.checker;
    result.pattern_fast_hits = 1;
    return true;
  };

  for (int p = 0; p < n_tied; p++) {
    const Endpoint& s = srcs[tied[p].si];
    const Endpoint& t = tgts[tied[p].ti];

    // Pattern 0: 0-hop (source == target).
    if (s.vertex == t.vertex) {
      path_fwd.clear();
      path_fwd.push_back(s.vertex);
      if (accept(t, s.cost + t.cost)) {
        return true;
      }
      continue;
    }

    // Pattern 1: 0-bend straight preferred-direction run (same layer & track).
    if (s.z == t.z && s.i == t.i) {
      path_fwd.clear();
      path_fwd.push_back(s.vertex);
      Cost c = s.cost;
      if (check_wire_run(s.z, s.i, s.j, t.j, true, c) && accept(t, c + t.cost)) {
        return true;
      }
      continue;
    }

    // Pattern 2: pure vertical via stack (same (x, y), different layers).
    if (s.x == t.x && s.y == t.y && s.z != t.z) {
      path_fwd.clear();
      path_fwd.push_back(s.vertex);
      Cost c = s.cost;
      At last_via{-1, 0, 0};
      int cz = s.z;
      int ci = s.i;
      int cj = s.j;
      const int dz = t.z > s.z ? 1 : -1;
      bool ok = true;
      while (cz != t.z) {
        int ni = 0;
        int nj = 0;
        if (!check_via(cz, ci, cj, cz + dz, ni, nj, last_via, c)) {
          ok = false;
          break;
        }
        cz += dz;
        ci = ni;
        cj = nj;
      }
      if (ok && accept(t, c + t.cost)) {
        return true;
      }
      continue;
    }

    // Pattern 3: 1-bend L-shape across adjacent orthogonal layers.
    if (std::abs(s.z - t.z) == 1
        && graph_.layers[s.z].horizontal != graph_.layers[t.z].horizontal) {
      const int j_corner = t.z > s.z ? graph_.layers[t.z].down_pos[t.i]
                                     : graph_.layers[t.z].up_pos[t.i];
      if (j_corner >= 0) {
        path_fwd.clear();
        path_fwd.push_back(s.vertex);
        Cost c = s.cost;
        At last_via{-1, 0, 0};
        int ni = 0;
        int nj = 0;
        if (check_wire_run(s.z, s.i, s.j, j_corner, true, c)
            && check_via(s.z, s.i, j_corner, t.z, ni, nj, last_via, c)
            && ni == t.i
            && check_wire_run(t.z, t.i, nj, t.j, false, c)
            && accept(t, c + t.cost)) {
          return true;
        }
      }
      continue;
    }

    // Pattern 4: same layer, different tracks (2-bend Z-shape on
    // unidirectional layers where jogs are forbidden and Z is the unique
    // minimum-via family; on bidirectional layers let A* preserve its exact
    // VertexOrder tie-breaking so via placement does not cluster at sources).
    if (s.z == t.z && s.i != t.i) {
      const TrackLayer& l = graph_.layers[s.z];
      if (l.jogs) {
        continue;
      }
      const Cost two_v = two_via_lb(s.z);
      // 2-bend Z-shape via adjacent orthogonal layer z_mid.
      int adj[2] = {-1, -1};
      int n_adj = 0;
      if (s.z + 1 < num_layers
          && graph_.layers[s.z + 1].horizontal != l.horizontal
          && 2 * graph_.via_cost[s.z] == two_v) {
        adj[n_adj++] = s.z + 1;
      }
      if (s.z > 0 && graph_.layers[s.z - 1].horizontal != l.horizontal
          && 2 * graph_.via_cost[s.z - 1] == two_v) {
        adj[n_adj++] = s.z - 1;
      }
      for (int a = 0; a < n_adj; a++) {
        const int zm = adj[a];
        const int j_m1 = zm > s.z ? l.up_pos[t.i] : l.down_pos[t.i];
        if (j_m1 < 0) {
          continue;
        }
        // Z1: via at source, run on zm, via back to s.z, run to target.
        {
          path_fwd.clear();
          path_fwd.push_back(s.vertex);
          Cost c = s.cost;
          At last_via{-1, 0, 0};
          int im = 0;
          int jm0 = 0;
          int il = 0;
          int jl = 0;
          if (check_via(s.z, s.i, s.j, zm, im, jm0, last_via, c)
              && check_wire_run(zm, im, jm0, j_m1, false, c)
              && check_via(zm, im, j_m1, s.z, il, jl, last_via, c)
              && il == t.i
              && check_wire_run(s.z, t.i, jl, t.j, false, c)
              && accept(t, c + t.cost)) {
            return true;
          }
        }
        // Z2: run on s.z to t.j, via to zm, run on zm, via at target.
        if (s.j != t.j) {
          path_fwd.clear();
          path_fwd.push_back(s.vertex);
          Cost c = s.cost;
          At last_via{-1, 0, 0};
          int im = 0;
          int jm0 = 0;
          int il = 0;
          int jl = 0;
          if (check_wire_run(s.z, s.i, s.j, t.j, true, c)
              && check_via(s.z, s.i, t.j, zm, im, jm0, last_via, c)
              && check_wire_run(zm, im, jm0, j_m1, false, c)
              && check_via(zm, im, j_m1, s.z, il, jl, last_via, c)
              && il == t.i && jl == t.j
              && accept(t, c + t.cost)) {
            return true;
          }
        }
      }
      continue;
    }

    // Pattern 5: 2-layer separation (|s.z - t.z| == 2, middle layer zm) on
    // unidirectional stacks.
    if (std::abs(s.z - t.z) == 2 && !graph_.layers[s.z].jogs) {
      const int zm = (s.z + t.z) / 2;
      if (graph_.layers[s.z].horizontal == graph_.layers[t.z].horizontal
          && graph_.layers[s.z].horizontal != graph_.layers[zm].horizontal) {
        const int j_m1 = t.z > zm ? graph_.layers[t.z].down_pos[t.i]
                                  : graph_.layers[t.z].up_pos[t.i];
        if (j_m1 >= 0) {
          // 5a: via at source -> run on zm -> via to t.z -> run on t.z.
          {
            path_fwd.clear();
            path_fwd.push_back(s.vertex);
            Cost c = s.cost;
            At last_via{-1, 0, 0};
            int im = 0;
            int jm0 = 0;
            int il = 0;
            int jl = 0;
            if (check_via(s.z, s.i, s.j, zm, im, jm0, last_via, c)
                && check_wire_run(zm, im, jm0, j_m1, false, c)
                && check_via(zm, im, j_m1, t.z, il, jl, last_via, c)
                && il == t.i
                && check_wire_run(t.z, t.i, jl, t.j, false, c)
                && accept(t, c + t.cost)) {
              return true;
            }
          }
          // 5b: run on s.z -> via to zm -> run on zm -> via at target.
          const int im_t = t.z > zm ? graph_.layers[t.z].down_track[t.j]
                                    : graph_.layers[t.z].up_track[t.j];
          if (im_t >= 0) {
            const int j_turn = s.z < zm ? graph_.layers[zm].down_pos[im_t]
                                        : graph_.layers[zm].up_pos[im_t];
            if (j_turn >= 0 && j_turn != s.j) {
              path_fwd.clear();
              path_fwd.push_back(s.vertex);
              Cost c = s.cost;
              At last_via{-1, 0, 0};
              int im = 0;
              int jm0 = 0;
              int il = 0;
              int jl = 0;
              if (check_wire_run(s.z, s.i, s.j, j_turn, true, c)
                  && check_via(s.z, s.i, j_turn, zm, im, jm0, last_via, c)
                  && check_wire_run(zm, im, jm0, j_m1, false, c)
                  && check_via(zm, im, j_m1, t.z, il, jl, last_via, c)
                  && il == t.i && jl == t.j
                  && accept(t, c + t.cost)) {
                return true;
              }
            }
          }
        }
      }
    }
  }
  return false;
}

SearchResult PathSearch::run(const SearchRequest& request)
{
  SearchResult result = runPlain(request);
  if (request.same_net_labels != nullptr && result.found) {
    applySameNetLabels(request, result);
  }
  return result;
}

SearchResult PathSearch::runPlain(const SearchRequest& request)
{
  SearchResult result;
  req_ = &request;
  res_ = &result;
  window_ready_ = false;
  simple_oracle_ = request.future_cost != nullptr
                       ? request.future_cost->asSimplePotential()
                       : nullptr;
  counters_ = {};
  reader_.reset(&grid_, request.overlay);
  min_via_cost_ = graph_.minViaCost();
  via_prefix_.assign(graph_.numLayers(), 0);
  for (int z = 1; z < graph_.numLayers(); z++) {
    via_prefix_[z] = via_prefix_[z - 1] + graph_.via_cost[z - 1];
  }
  const Cost base_wire_rate
      = request.discounts.empty()
            ? graph_.wire_unit
            : std::min(graph_.wire_unit, request.discount_rate);
  min_wire_rate_ = kInfCost;
  for (int z = 0; z < graph_.numLayers(); z++) {
    min_wire_rate_ = std::min(min_wire_rate_, base_wire_rate + layerPenalty(z));
  }
  if (min_wire_rate_ == kInfCost) {
    min_wire_rate_ = base_wire_rate;
  }
  if (tryFastPatternPath(request, result)) {
    return result;
  }
  queue_.clear();
  const int64_t held_before = queue_.heldPops();
  initSearchState(request);

  for (size_t t = 0; t < request.targets.size(); t++) {
    int z, i, j;
    graph_.decode(request.targets[t].vertex, z, i, j);
    size_t li = 0;
    if (!local(z, i, j, li)) {
      continue;
    }
    if ((labels_[li].marks & kMarkTarget) != 0
        && request.targets[labels_[li].target_index].cost
               <= request.targets[t].cost) {
      continue;
    }
    labels_[li].marks |= kMarkTarget;
    labels_[li].target_index = static_cast<int32_t>(t);
  }
  for (const auto& [v, c] : request.sources) {
    int z, i, j;
    graph_.decode(v, z, i, j);
    size_t li = 0;
    if (!local(z, i, j, li)) {
      continue;
    }
    Label& label = labels_[li];
    label.marks |= kMarkSource;
    if (label.dist <= c) {
      continue;
    }
    label.dist = c;
    label.parent = kSource;
    const auto [x, y] = graph_.layers[z].point(i, j);
    push(makeItem(c + futureCost(z, x, y), c, z, i, j, 0, 0));
  }

  if (request.ray_fast_forward && request.wire_type < grid_.numWireTypes()
      && AccessFootprint::currentForRead() == nullptr
      && request.layer_wire_penalty.empty() && request.spread_min_level <= 1) {
    runFastLoop();
  } else {
    // The continuation pushed by the last popped run label (statistics only).
    bool continuation_pushed = false;
    Item continuation{};
    while (!queue_.empty()) {
      if (labels_.overflow()) {
        result.aborted = true;
        break;
      }
      const Item item = queue_.pop();
      result.heap_pops++;
      if (continuation_pushed && item.key == continuation.key
          && item.g == continuation.g && item.order == continuation.order) {
        result.run_continuations++;
      }
      continuation_pushed = false;
      const int item_dir = VertexOrder::dir(item.order);
      if (item_dir == 1 || item_dir == -1) {
        result.run_label_pops++;
      }
      const int z = order_.z(item.order);
      const int i = order_.i(item.order);
      const int j = order_.j(item.order);
      if (item_dir == 2) {
        result.found = true;
        result.cost = item.key;
        result.target_id = request.targets[item.aux].id;
        result.target_vertex = graph_.vertex(z, i, j);
        break;
      }
      size_t li = 0;
      local(z, i, j, li);
      if (item.g > labels_[li].dist) {
        continue;
      }
      const TrackLayer& layer = graph_.layers[z];
      const Region& region = *request.region;
      settle(z, i, j, item.g);
      const bool is_source = (labels_[li].marks & kMarkSource) != 0;
      if (item_dir == 0) {
        // Vertex label: start runs in both preferred directions.
        if (!is_source && !enter(At{z, i, j}, kWire)) {
          continue;
        }
        for (const int d : {-1, 1}) {
          const int j2 = j + d;
          if (j2 < 0 || j2 >= layer.numPositions()
              || !region.contains(layer, z, i, j2)) {
            continue;
          }
          const At aw{z, i, j2};
          const At edge{z, i, std::min(j, j2)};
          const RipupLevel lw = level(aw, kWire);
          if (!usable(lw)) {
            continue;
          }
          const RipupLevel le = level(edge, kWireEdge);
          if (!usable(le)) {
            continue;
          }
          const Cost c
              = wireCost(z, i, j, j2) + penalty(aw, lw) + penalty(edge, le);
          relax(z,
                i,
                j2,
                item.g + c,
                d > 0 ? kFromLower : kFromHigher,
                static_cast<int8_t>(d));
        }
        continue;
      }
      // Run label: continue along the track.
      const int d = item_dir;
      const int j2 = j + d;
      if (j2 < 0 || j2 >= layer.numPositions()
          || !region.contains(layer, z, i, j2)) {
        continue;
      }
      const At aw{z, i, j2};
      const At edge{z, i, std::min(j, j2)};
      const RipupLevel lw = level(aw, kWire);
      if (!usable(lw)) {
        continue;
      }
      const RipupLevel le = level(edge, kWireEdge);
      if (!usable(le)) {
        continue;
      }
      const Cost ng = item.g + wireCost(z, i, j, j2) + penalty(aw, lw)
                      + penalty(edge, le);
      size_t lw_index = 0;
      if (!local(z, i, j2, lw_index)) {
        continue;
      }
      Label& next = labels_[lw_index];
      if (ng >= next.dist) {
        continue;
      }
      next.dist = ng;
      next.parent = d > 0 ? kFromLower : kFromHigher;
      const auto [x, y] = layer.point(i, j2);
      continuation = makeItem(ng + futureCost(z, x, y), ng, z, i, j2, 0, d);
      continuation_pushed = true;
      push(continuation);
    }
  }
  result.fast_grid_queries = counters_.fast_grid;
  result.checker_queries = counters_.checker;
  result.held_pops = queue_.heldPops() - held_before;
  if (labels_.overflow()) {
    result.aborted = true;
    result.found = false;
  }
  if (!result.found) {
    return result;
  }
  // Backtrack.
  size_t v = result.target_vertex;
  while (true) {
    result.path.push_back(v);
    int z, i, j;
    graph_.decode(v, z, i, j);
    size_t li = 0;
    local(z, i, j, li);
    const TrackLayer& l = graph_.layers[z];
    switch (static_cast<Parent>(labels_[li].parent)) {
      case kSource:
        return result;
      case kFromLower:
        v = graph_.vertex(z, i, j - 1);
        break;
      case kFromHigher:
        v = graph_.vertex(z, i, j + 1);
        break;
      case kFromTrackBelow:
        v = graph_.vertex(z, i - 1, j);
        break;
      case kFromTrackAbove:
        v = graph_.vertex(z, i + 1, j);
        break;
      case kFromLayerBelow:
        v = graph_.vertex(z - 1, l.down_track[j], l.down_pos[i]);
        break;
      case kFromLayerAbove:
        v = graph_.vertex(z + 1, l.up_track[j], l.up_pos[i]);
        break;
    }
  }
}

}  // namespace drt::br
