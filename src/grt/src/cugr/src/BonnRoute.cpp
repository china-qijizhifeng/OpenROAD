// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "BonnRoute.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "BonnRouteCapacity.h"
#include "BonnRouteResources.h"
#include "Design.h"
#include "GRNet.h"
#include "GRTree.h"
#include "GridGraph.h"
#include "Layers.h"
#include "geo.h"
#include "odb/db.h"
#include "utl/Logger.h"
#include "utl/timer.h"

namespace grt {

using utl::GRT;

BonnRouteGlobal::BonnRouteGlobal(GridGraph* grid_graph,
                                 std::vector<GRNet*> nets,
                                 const BonnRouteParams& params,
                                 utl::Logger* logger)
    : grid_graph_(grid_graph),
      nets_(std::move(nets)),
      params_(params),
      logger_(logger)
{
  x_size_ = grid_graph_->getXSize();
  y_size_ = grid_graph_->getYSize();
  num_layers_ = grid_graph_->getNumLayers();
  m2_pitch_ = std::max(1, grid_graph_->getM2Pitch());
  via_demand_ = grid_graph_->isViaDemandEnabled();
  via_pad_lower_.assign(num_layers_, 0.0);
  via_pad_upper_.assign(num_layers_, 0.0);
  for (int l = 0; l + 1 < num_layers_; l++) {
    via_pad_lower_[l] = grid_graph_->getStackPadLength(l, l, l + 1);
    via_pad_upper_[l] = grid_graph_->getStackPadLength(l + 1, l, l + 1);
  }
  // Same expressions as GridGraph's getters, evaluated once.
  for (int direction = 0; direction < 2; direction++) {
    const int size = grid_graph_->getSize(direction);
    wire_objective_[direction].assign(std::max(size, 1), 0.0);
    edge_length_[direction].assign(std::max(size, 1), 0.0);
    for (int c = 0; c + 1 < size; c++) {
      edge_length_[direction][c] = grid_graph_->getEdgeLength(direction, c);
      wire_objective_[direction][c] = params_.wire_weight
                                      * grid_graph_->getEdgeLength(direction, c)
                                      / m2_pitch_;
    }
  }
  layer_direction_.resize(num_layers_);
  pad_flank_.resize(num_layers_);
  for (int l = 0; l < num_layers_; l++) {
    const int direction = grid_graph_->getLayerDirection(l);
    layer_direction_[l] = direction;
    const int size = grid_graph_->getSize(direction);
    pad_flank_[l].resize(size);
    for (int c = 0; c < size; c++) {
      const int lower_len
          = c > 0 ? grid_graph_->getEdgeLength(direction, c - 1) : 0;
      const int higher_len
          = c < size - 1 ? grid_graph_->getEdgeLength(direction, c) : 0;
      pad_flank_[l][c]
          = {lower_len + higher_len, lower_len > 0, higher_len > 0};
    }
  }
  // pad / flank sum per layer, pad kind and index: the same quotient
  // padCostFactor() divides out per call.
  pad_quotient_.resize(num_layers_);
  for (int l = 0; l < num_layers_; l++) {
    const double lower = via_pad_lower_[l];
    const double upper = l > 0 ? via_pad_upper_[l - 1] : 0.0;
    std::array<double, kPadKinds> pads{};
    pads[static_cast<int>(PadKind::kLower)] = lower;
    if (l > 0) {
      pads[static_cast<int>(PadKind::kUpper)] = upper;
      pads[static_cast<int>(PadKind::kColumnFromBelow)]
          = std::max(upper, lower) - upper;
      pads[static_cast<int>(PadKind::kColumnFromAbove)]
          = std::max(upper, lower) - lower;
    }
    const std::vector<PadFlank>& flanks = pad_flank_[l];
    pad_quotient_[l].assign(flanks.size() * kPadKinds, 0.0);
    for (size_t c = 0; c < flanks.size(); c++) {
      for (int k = 0; k < kPadKinds; k++) {
        const double pad = pads[k];
        if (!via_demand_ || pad <= 0.0 || flanks[c].sum == 0) {
          continue;
        }
        pad_quotient_[l][c * kPadKinds + k] = pad / flanks[c].sum;
      }
    }
  }
  buildViaSteps();
  detailed_timing_
      = logger_ != nullptr && logger_->debugCheck(GRT, "bonnroute_timing", 1);
}

BonnRouteGlobal::~BonnRouteGlobal() = default;

void BonnRouteGlobal::prepareNets()
{
  states_.clear();
  states_.resize(nets_.size());
  order_.clear();
  const int threads = std::max(1, params_.threads);
  const size_t n = nets_.size();
#pragma omp parallel for num_threads(threads) schedule(dynamic, 32) \
    if (threads > 1 && n >= 128)
  for (size_t i = 0; i < n; i++) {
    NetState& state = states_[i];
    GRNet* net = nets_[i];
    state.net = net;
    const LayerRange& range = net->getLayerRange();
    const int top_limit = std::min(range.max_layer, num_layers_ - 1);
    // Also records CUGR's preferred access point per pin (the fallback).
    const AccessPointMap selected = grid_graph_->selectAccessPoints(net);
    if (selected.size() <= 1) {
      state.trivial = true;
      if (!selected.empty()) {
        const auto& [point, layers] = *selected.begin();
        state.trivial_point = point;
        state.trivial_top = std::clamp(
            std::max(layers.high(), range.min_layer), 0, top_limit);
        state.trivial_low
            = std::min(std::max(layers.low(), 0), state.trivial_top);
      } else {
        state.trivial_low = state.trivial_top = -1;
      }
      continue;
    }
    const auto& preferred = net->getPreferredAccessPoints();
    for (int p = 0; p < net->getNumPins(); p++) {
      Terminal t;
      t.pin_index = p;
      if (params_.pin_sets) {
        // Sec. 2.1: "Each pin p has shapes in one or more tiles, and is
        // represented by the respective set V_p of vertices." The tiles of
        // the pin's access points are those the detailed router can use;
        // a pin without access points uses the tiles of its shapes.
        for (const GRPoint& g : grid_graph_->pinAccessCells(net, p)) {
          t.cells.push_back(
              {std::clamp(g.getLayerIdx(), 0, top_limit), g.x(), g.y()});
        }
        if (t.cells.empty()) {
          for (const GRPoint& g : net->getPinAccessPoints()[p]) {
            t.cells.push_back(
                {std::clamp(g.getLayerIdx(), 0, top_limit), g.x(), g.y()});
          }
        }
      }
      if (t.cells.empty()) {
        if (auto it = preferred.find(p); it != preferred.end()) {
          t.cells.push_back({std::clamp(it->second.layers.low(), 0, top_limit),
                             it->second.point.x(),
                             it->second.point.y()});
        }
      }
      std::ranges::sort(t.cells);
      t.cells.erase(std::ranges::unique(t.cells).begin(), t.cells.end());
      if (!t.cells.empty()) {
        state.terminals.push_back(std::move(t));
      }
    }
    if (state.terminals.size() <= 1) {
      state.trivial = true;
      const auto& [point, layers] = *selected.begin();
      state.trivial_point = point;
      state.trivial_top
          = std::clamp(std::max(layers.high(), range.min_layer), 0, top_limit);
      state.trivial_low
          = std::min(std::max(layers.low(), 0), state.trivial_top);
      state.terminals.clear();
      continue;
    }
    // Driver first: path composition grows the tree from it.
    if (const auto driver = net->getDriverAccessPoint()) {
      auto it = std::ranges::find_if(state.terminals, [&](const Terminal& t) {
        return std::ranges::any_of(t.cells, [&](const auto& c) {
          return c[1] == driver->x() && c[2] == driver->y();
        });
      });
      if (it != state.terminals.end()) {
        std::rotate(state.terminals.begin(), it, it + 1);
      }
    }
    int lx = std::numeric_limits<int>::max();
    int ly = lx;
    int hx = std::numeric_limits<int>::min();
    int hy = hx;
    for (const Terminal& t : state.terminals) {
      for (const auto& c : t.cells) {
        lx = std::min(lx, c[1]);
        hx = std::max(hx, c[1]);
        ly = std::min(ly, c[2]);
        hy = std::max(hy, c[2]);
      }
    }
    const int extent = std::max(hx - lx, hy - ly);
    const int margin
        = params_.margin
          + static_cast<int>(std::ceil(params_.margin_ratio * extent));
    state.region = BoxT(std::max(0, lx - margin),
                        std::max(0, ly - margin),
                        std::min(x_size_ - 1, hx + margin),
                        std::min(y_size_ - 1, hy + margin));
  }
  order_.reserve(n);
  for (size_t i = 0; i < n; i++) {
    if (!states_[i].trivial) {
      order_.push_back(static_cast<int>(i));
    }
  }
}


bonnroute::CapacityGrid capacityGridFromCugr(const GridGraph& grid_graph)
{
  const Design* design = grid_graph.getDesign();
  bonnroute::CapacityGrid grid;
  for (int d = 0; d < 2; d++) {
    for (int i = 0; i <= grid_graph.getSize(d); i++) {
      grid.gridlines[d].push_back(grid_graph.getGridline(d, i));
    }
  }
  const BoxT die = design->getDieRegion();
  grid.die = odb::Rect(die.lx(), die.ly(), die.hx(), die.hy());
  grid.linear_via_demand = grid_graph.isViaDemandEnabled();
  std::vector<std::vector<BoxT>> obstacles;
  design->getAllObstacles(obstacles, true);
  const int num_layers = design->getNumLayers();
  for (int l = 0; l < num_layers; l++) {
    const MetalLayer& metal = design->getLayer(l);
    bonnroute::CapacityLayer layer;
    layer.name = metal.getName();
    layer.direction = metal.getDirection() == MetalLayer::H
                          ? bonnroute::kHorizontal
                          : bonnroute::kVertical;
    for (int t = 0; t < metal.getNumTracks(); t++) {
      layer.tracks.push_back(metal.getTrackLocation(t));
    }
    layer.pitch = metal.getPitch();
    layer.width = metal.getWidth();
    layer.spacing_widths = metal.getParallelWidths();
    layer.spacing_lengths = metal.getParallelLengths();
    layer.spacing = metal.getParallelSpacingTable();
    layer.routable = l >= grid_graph.getMinRoutingLayer();
    layer.adjustment = metal.getAdjustment();
    if (l >= 1 && l + 1 < num_layers) {
      // A column through l puts the larger of the pads of the vias below
      // and above on it (GridGraph::stackPadLength).
      const double lower = design->getViaDemandLengthLower(l);
      const double upper = design->getViaDemandLengthUpper(l - 1);
      const bool use_lower = lower >= upper;
      layer.through_pad_length = std::max(lower, upper);
      layer.through_pad_along = use_lower ? design->getViaPadAlongLower(l)
                                          : design->getViaPadAlongUpper(l - 1);
      layer.through_pad_tracks = use_lower
                                     ? design->getViaPadTracksLower(l)
                                     : design->getViaPadTracksUpper(l - 1);
    }
    if (l < static_cast<int>(obstacles.size())) {
      for (const BoxT& box : obstacles[l]) {
        layer.obstacles.emplace_back(box.lx(), box.ly(), box.hx(), box.hy());
      }
    }
    grid.layers.push_back(std::move(layer));
  }
  return grid;
}

void BonnRouteGlobal::estimateCapacities()
{
  utl::Timer timer;
  if (params_.compare_cugr_capacity) {
    cugr_capacity_.assign(static_cast<size_t>(num_layers_) * x_size_ * y_size_,
                          0.0);
    for (int l = 0; l < num_layers_; l++) {
      for (int x = 0; x < x_size_; x++) {
        for (int y = 0; y < y_size_; y++) {
          cugr_capacity_[grid_graph_->edgeFlatIndex(l, x, y)]
              = grid_graph_->getEdge(l, x, y).capacity;
        }
      }
    }
  } else {
    cugr_capacity_.clear();
  }
  bonnroute::CapacityEstimatorOptions options;
  options.blockage_extension = params_.capacity_blockage_extension;
  options.single_tile_nets = params_.capacity_single_tile;
  options.intra_tile = params_.capacity_intra_tile;
  options.stacked_vias = params_.capacity_stacked_vias;
  options.single_tile_layers = params_.capacity_single_tile_layers;
  options.single_tile_margin = params_.capacity_single_tile_margin;
  options.parallel_single_tile = params_.capacity_parallel_single_tile;
  options.threads = std::max(1, params_.threads);
  estimator_ = std::make_unique<bonnroute::CapacityEstimator>(
      capacityGridFromCugr(*grid_graph_), options);
  estimator_->buildTrackGraph();
  const int num_states = static_cast<int>(states_.size());
  const int threads = std::max(1, params_.threads);
  std::vector<bonnroute::EstimatorNet> per_state(num_states);
  std::vector<uint8_t> valid(num_states, 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64) \
    if (threads > 1 && num_states >= 256)
  for (int idx = 0; idx < num_states; idx++) {
    const NetState& state = states_[idx];
    if (state.trivial && state.trivial_low < 0) {
      continue;
    }
    const GRNet* net = state.net;
    bonnroute::EstimatorNet en;
    en.single_tile = state.trivial;
    en.tile_x = state.trivial_point.x();
    en.tile_y = state.trivial_point.y();
    en.min_layer = net->getLayerRange().min_layer;
    en.max_layer = std::min(net->getLayerRange().max_layer, num_layers_ - 1);
    const auto& preferred = net->getPreferredAccessPoints();
    en.pins.reserve(net->getNumPins());
    for (int p = 0; p < net->getNumPins(); p++) {
      bonnroute::EstimatorPin pin;
      pin.points = grid_graph_->pinAccessLocations(net, p);
      if (auto it = preferred.find(p); it != preferred.end()) {
        pin.cell_x = it->second.point.x();
        pin.cell_y = it->second.point.y();
        if (pin.points.empty()) {
          pin.points.emplace_back(
              odb::Point(grid_graph_->getGridCenter(0, pin.cell_x),
                         grid_graph_->getGridCenter(1, pin.cell_y)),
              it->second.layers.low());
        }
      }
      en.pins.push_back(std::move(pin));
    }
    per_state[idx] = std::move(en);
    valid[idx] = 1;
  }
  std::vector<bonnroute::EstimatorNet> nets;
  nets.reserve(num_states);
  for (int idx = 0; idx < num_states; idx++) {
    if (valid[idx]) {
      nets.push_back(std::move(per_state[idx]));
    }
  }
  estimator_->addNets(nets);
  estimate_time_ = timer.elapsed();
}

void BonnRouteGlobal::applyCapacities(const std::vector<double>& capacities)
{
  for (int l = std::max(0, grid_graph_->getMinRoutingLayer()); l < num_layers_;
       l++) {
    for (int x = 0; x < x_size_; x++) {
      for (int y = 0; y < y_size_; y++) {
        grid_graph_->setEdgeCapacity(
            l, x, y, capacities[grid_graph_->edgeFlatIndex(l, x, y)]);
      }
    }
  }
}

void BonnRouteGlobal::reportCapacities() const
{
  if (!params_.verbose || !estimator_) {
    return;
  }
  const bonnroute::CapacityTotals& totals = estimator_->totals();
  const bool have_cugr = !cugr_capacity_.empty();
  std::vector<double> cugr_layer(num_layers_, 0.0);
  if (have_cugr) {
    for (int l = 0; l < num_layers_; l++) {
      for (int x = 0; x < x_size_; x++) {
        for (int y = 0; y < y_size_; y++) {
          cugr_layer[l] += cugr_capacity_[grid_graph_->edgeFlatIndex(l, x, y)];
        }
      }
    }
  }
  double cugr = 0.0;
  double estimate = 0.0;
  for (int l = std::max(0, grid_graph_->getMinRoutingLayer()); l < num_layers_;
       l++) {
    cugr += cugr_layer[l];
    estimate += totals.estimate[l];
    if (have_cugr) {
      logger_->report(
          "BonnRoute capacity {}: CUGR {:.1f}, estimate {:.1f} (tracks "
          "{:.1f}, single-tile nets -{:.1f}, intra-tile -{:.1f}, stacked vias "
          "-{:.1f}, adjustment {:.2f}).",
          grid_graph_->getLayerName(l),
          cugr_layer[l],
          totals.estimate[l],
          totals.tracks[l],
          totals.single_tile[l],
          totals.intra_tile[l],
          totals.stacked_vias[l],
          grid_graph_->getDesign()->getLayer(l).getAdjustment());
    } else {
      logger_->report(
          "BonnRoute capacity {}: estimate {:.1f} (tracks {:.1f}, single-tile "
          "nets -{:.1f}, intra-tile -{:.1f}, stacked vias -{:.1f}, adjustment "
          "{:.2f}).",
          grid_graph_->getLayerName(l),
          totals.estimate[l],
          totals.tracks[l],
          totals.single_tile[l],
          totals.intra_tile[l],
          totals.stacked_vias[l],
          grid_graph_->getDesign()->getLayer(l).getAdjustment());
    }
  }
  if (have_cugr) {
    logger_->report(
        "BonnRoute capacity total: CUGR {:.1f}, estimate {:.1f}; single-tile "
        "nets routed {}, unroutable {}, vertices {}; estimation {:.2f}s.",
        cugr,
        estimate,
        totals.single_tile_routed,
        totals.single_tile_failed,
        totals.single_tile_vertices,
        estimate_time_);
  } else {
    logger_->report(
        "BonnRoute capacity total: estimate {:.1f}; single-tile nets routed "
        "{}, unroutable {}, vertices {}; estimation {:.2f}s.",
        estimate,
        totals.single_tile_routed,
        totals.single_tile_failed,
        totals.single_tile_vertices,
        estimate_time_);
  }
}

// Resource sharing optimizes fractional usage. A nearly feasible solution
// can still have a few saturated edges for which none of the sampled trees
// is a good integral choice. Search just those nets at snapshot prices,
// then accept in net order against the live demand. Keep the dual state
// for incremental routing independent of these temporary costs.
void BonnRouteGlobal::repairOverflow(std::vector<double>& demand)
{
  if (use_space_) {
    return;
  }
  const int threads = std::max(1, params_.threads);
  std::vector<Scratch> scratch(threads);
  std::vector<double> prices;
  const double saved_objective = objective_weight_;
  const bool saved_landmarks = landmarks_valid_;
  const auto saved_min = min_weight_;
  for (int pass = 0; pass < params_.overflow_passes; ++pass) {
    std::vector<int> active;
    for (int index : order_) {
      const NetState& net = states_[index];
      if (net.chosen >= 0
          && std::ranges::any_of(
              net.candidates[net.chosen].usage, [&](const auto& edge) {
                return demand[edge.first] > capacity_[edge.first] + 1e-9;
              })) {
        active.push_back(index);
      }
    }
    if (active.empty()) {
      break;
    }
    if (pass == 0) {
      prices = weight_;
      objective_weight_ = 1.0;
      // The previous landmark bounds do not apply at the new prices.
      landmarks_valid_ = false;
      min_weight_ = {0.0, 0.0};
    }
    // In the sparse tail each search can see the actual slack after
    // removing its own tree. In particular, a saturated edge already
    // used by the net is not necessarily expensive for it to keep.
    const bool live
        = marginal_penalty_ > 0.0 || (pass >= 2 && active.size() <= 256);
    const double penalty = std::max(1.0, params_.via_weight)
                           * (live ? (32 << std::min(pass, 8)) : pass + 1);
    auto reprice = [&](size_t r) {
      const double slack = capacity_[r] - demand[r];
      if (marginal_penalty_ > 0.0) {
        weight_[r] = std::max(0.0, slack);
        return;
      }
      weight_[r] = slack < -1e-9 ? 4 * penalty
                   : slack < 1.0 ? penalty * (1.0 - slack)
                                 : 0.0;
    };
    for (size_t r = 0; r < demand.size(); ++r) {
      reprice(r);
    }
    std::vector<OracleResult> trial(active.size());
    if (!live) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
      for (int i = 0; i < static_cast<int>(active.size()); ++i) {
        trial[i] = oracle(
            states_[active[i]], scratch[omp_get_thread_num()], false, false);
      }
    }
    auto change = [&](const auto& usage, double factor) {
      double delta = 0;
      for (const auto& [r, d] : usage) {
        const double excess = demand[r] - capacity_[r];
        delta += std::max(0.0, excess + factor * d) - std::max(0.0, excess);
        demand[r] += factor * d;
        if (live) {
          reprice(r);
        }
      }
      return delta;
    };
    int accepted = 0;
    for (size_t i = 0; i < active.size(); ++i) {
      NetState& net = states_[active[i]];
      const auto& old = net.candidates[net.chosen].usage;
      const double removed = change(old, -1.0);
      OracleResult& result = trial[i];
      if (live && removed < -1e-9) {
        result = oracle(net, scratch.front(), false, false);
      }
      if (result.ok && result.known != net.chosen) {
        const auto& next = resultUsage(net, result);
        if (removed + change(next, 1.0) < -1e-9) {
          net.chosen = storeResult(net, std::move(result));
          ++accepted;
          continue;
        }
        change(next, -1.0);
      }
      change(old, 1.0);
    }
    if (params_.verbose) {
      logger_->report("BonnRoute overflow pass {}: {} nets, {} improved.",
                      pass + 1,
                      active.size(),
                      accepted);
    }
    if (accepted == 0) {
      if (marginal_penalty_ > 0.0) {
        marginal_penalty_ = 0.0;
        if (pass + 1 < params_.overflow_passes) {
          exchangeOverflow(
              demand, scratch.front(), params_.overflow_passes - pass - 1);
        }
        break;
      }
      if (active.size() > 256) {
        break;
      }
      if (live) {
        // Pricing every pad like a wire can strand sub-track overflow.
        // On a plateau, charge the excess for each actual resource use.
        marginal_penalty_ = penalty;
      }
    }
  }
  marginal_penalty_ = 0.0;
  if (!prices.empty()) {
    weight_.swap(prices);
    objective_weight_ = saved_objective;
    landmarks_valid_ = saved_landmarks;
    min_weight_ = saved_min;
  }
}

// An overloaded edge can be relieved only by moving another net first.
// Negotiate a small set of changes at temporary prices. Keep a journal
// back to the best integral assignment, not the last search result.
void BonnRouteGlobal::exchangeOverflow(std::vector<double>& demand,
                                       Scratch& scratch,
                                       int passes)
{
  constexpr double tol = 1e-9;
  const double penalty = 256 * std::max(1.0, params_.via_weight);
  std::unordered_map<uint32_t, double> history;
  const uint32_t plane = x_size_ * y_size_;
  std::vector<double> landing(num_layers_, 1.0);
  std::vector<std::pair<int, int>> undo;
  auto excess
      = [&](uint32_t r) { return std::max(0.0, demand[r] - capacity_[r]); };
  auto reprice = [&](uint32_t r, double footprint) {
    const auto it = history.find(r);
    const double previous = it == history.end() ? 0.0 : it->second;
    const double shortage
        = std::clamp(footprint + demand[r] - capacity_[r], 0.0, 1.0);
    weight_[r] = previous + penalty * shortage;
  };
  double delta = 0.0;
  auto change = [&](const Candidate& tree, double scale) {
    for (const auto& [r, d] : tree.usage) {
      const double before = excess(r);
      demand[r] += scale * d;
      delta += excess(r) - before;
      reprice(r, landing[r / plane]);
    }
  };
  for (uint32_t r = 0; r < num_edges_; ++r) {
    reprice(r, 1.0);
  }
  for (int pass = 0; pass < passes; ++pass) {
    std::vector<int> active;
    for (const int id : order_) {
      const auto& net = states_[id];
      if (net.chosen < 0) {
        continue;
      }
      const auto& usage = net.candidates[net.chosen].usage;
      if (std::ranges::any_of(
              usage, [&](const auto& e) { return excess(e.first) > tol; })) {
        active.push_back(id);
      }
    }
    if (active.empty() || active.size() > 256) {
      break;
    }
    // One net may keep sliding a via along a row where a wire fits
    // but the wire and its own landing pad together do not. Reprice
    // other equally tight edges for the combined demand before looking
    // for the next detour. Acceptance still uses exact tree demand.
    if (active.size() == 1 && pass > 0) {
      const auto& net = states_[active.front()];
      for (const auto& [r, d] : net.candidates[net.chosen].usage) {
        const auto layer = r / plane;
        if (excess(r) > tol && d > net.net->getNdrCost(layer) + tol
            && d > landing[layer] + tol) {
          landing[layer] = d;
          for (uint32_t edge = layer * plane; edge < (layer + 1) * plane;
               ++edge) {
            reprice(edge, d);
          }
        }
      }
    }
    // A past bottleneck stays expensive even after temporarily removing
    // the current net. Price each edge once, irrespective of fanout.
    for (uint32_t r = 0; r < num_edges_; ++r) {
      if (excess(r) > tol) {
        history[r] += 2 * penalty;
        reprice(r, landing[r / plane]);
      }
    }
    int moves = 0;
    for (const int id : active) {
      auto& net = states_[id];
      const Candidate& old = net.candidates[net.chosen];
      if (!std::ranges::any_of(old.usage, [&](const auto& e) {
            return excess(e.first) > tol;
          })) {
        continue;
      }
      change(old, -1);
      auto result = oracle(net, scratch, false, false);
      if (!result.ok || result.known == net.chosen) {
        change(old, 1);
        continue;
      }
      const int next = storeResult(net, std::move(result));
      undo.emplace_back(id, net.chosen);
      net.chosen = next;
      change(net.candidates[next], 1);
      ++moves;
      if (delta < -tol) {
        undo.clear();
        delta = 0.0;
      }
    }
    if (params_.verbose) {
      logger_->report(
          "BonnRoute overflow exchange {}: {} nets, {} moves, {} pending.",
          pass + 1,
          active.size(),
          moves,
          undo.size());
    }
  }
  for (auto it = undo.rbegin(); it != undo.rend(); ++it) {
    auto& net = states_[it->first];
    change(net.candidates[net.chosen], -1);
    net.chosen = it->second;
    change(net.candidates[net.chosen], 1);
  }
}

void BonnRouteGlobal::roundAndRepair()
{
  std::vector<double> demand(capacity_.size(), 0.0);
  std::mt19937_64 rng(params_.seed);
  for (const int index : order_) {
    NetState& state = states_[index];
    int total = 0;
    for (const Candidate& c : state.candidates) {
      total += c.count;
    }
    if (total == 0) {
      state.chosen = -1;
      continue;
    }
    std::uniform_int_distribution<int> pick(0, total - 1);
    int draw = pick(rng);
    for (size_t i = 0; i < state.candidates.size(); i++) {
      draw -= state.candidates[i].count;
      if (draw < 0) {
        state.chosen = static_cast<int>(i);
        break;
      }
    }
    for (const auto& [r, d] : state.candidates[state.chosen].usage) {
      demand[r] += d;
    }
  }
  auto overflow
      = [&](uint32_t r, double d) { return std::max(0.0, d - capacity_[r]); };
  auto report = [&](const char* tag) {
    double total = 0.0;
    int edges = 0;
    for (size_t r = 0; r < demand.size(); r++) {
      const double o = overflow(r, demand[r]);
      if (o > 1e-9) {
        total += o;
        edges++;
      }
    }
    if (params_.verbose) {
      logger_->report(
          "BonnRoute {}: overflow {:.2f} on {} edges.", tag, total, edges);
    }
  };
  report("after rounding");

  int changes = 0;
  for (int pass = 0; pass < params_.repair_passes; pass++) {
    int pass_changes = 0;
    for (const int index : order_) {
      NetState& state = states_[index];
      if (state.chosen < 0 || state.candidates.size() < 2) {
        continue;
      }
      const auto& current = state.candidates[state.chosen].usage;
      bool on_overflow = false;
      for (const auto& [r, d] : current) {
        if (demand[r] > capacity_[r] + 1e-9) {
          on_overflow = true;
          break;
        }
      }
      if (!on_overflow) {
        continue;
      }
      // Overflow change of replacing the current candidate by `alt`.
      auto delta = [&](const std::vector<std::pair<uint32_t, double>>& alt) {
        double change = 0.0;
        size_t i = 0;
        size_t j = 0;
        while (i < current.size() || j < alt.size()) {
          uint32_t r;
          double before_d = 0.0;
          double after_d = 0.0;
          if (j == alt.size()
              || (i < current.size() && current[i].first < alt[j].first)) {
            r = current[i].first;
            before_d = current[i++].second;
          } else if (i == current.size() || alt[j].first < current[i].first) {
            r = alt[j].first;
            after_d = alt[j++].second;
          } else {
            r = current[i].first;
            before_d = current[i++].second;
            after_d = alt[j++].second;
          }
          const double base = demand[r] - before_d;
          change += overflow(r, base + after_d) - overflow(r, demand[r]);
        }
        return change;
      };
      int best = state.chosen;
      double best_delta = 0.0;
      double best_objective = state.candidates[state.chosen].objective;
      for (size_t i = 0; i < state.candidates.size(); i++) {
        const Candidate& c = state.candidates[i];
        if (static_cast<int>(i) == state.chosen || c.count == 0) {
          continue;
        }
        const double d = delta(c.usage);
        if (d < best_delta - 1e-9
            || (d < -1e-9 && std::abs(d - best_delta) <= 1e-9
                && c.objective < best_objective)) {
          best = static_cast<int>(i);
          best_delta = d;
          best_objective = c.objective;
        }
      }
      if (best != state.chosen) {
        for (const auto& [r, d] : current) {
          demand[r] -= d;
        }
        state.chosen = best;
        for (const auto& [r, d] : state.candidates[best].usage) {
          demand[r] += d;
        }
        pass_changes++;
      }
    }
    changes += pass_changes;
    if (pass_changes == 0) {
      break;
    }
  }
  if (params_.verbose) {
    logger_->report("BonnRoute re-choose: {} candidate changes.", changes);
  }
  report("after re-choose");
  if (params_.overflow_passes > 0) {
    repairOverflow(demand);
    report("after overflow repair");
  }

  if (params_.objective_polish_passes > 0) {
    int polish_changes = 0;
    double obj_before = 0.0;
    for (const int index : order_) {
      const NetState& state = states_[index];
      if (state.chosen >= 0) {
        obj_before += state.candidates[state.chosen].objective;
      }
    }
    for (int pass = 0; pass < params_.objective_polish_passes; pass++) {
      int pass_changes = 0;
      for (const int index : order_) {
        NetState& state = states_[index];
        if (state.chosen < 0 || state.candidates.size() < 2) {
          continue;
        }
        const auto& current = state.candidates[state.chosen].usage;
        auto delta = [&](const std::vector<std::pair<uint32_t, double>>& alt) {
          double change = 0.0;
          size_t i = 0;
          size_t j = 0;
          while (i < current.size() || j < alt.size()) {
            uint32_t r;
            double before_d = 0.0;
            double after_d = 0.0;
            if (j == alt.size()
                || (i < current.size() && current[i].first < alt[j].first)) {
              r = current[i].first;
              before_d = current[i++].second;
            } else if (i == current.size() || alt[j].first < current[i].first) {
              r = alt[j].first;
              after_d = alt[j++].second;
            } else {
              r = current[i].first;
              before_d = current[i++].second;
              after_d = alt[j++].second;
            }
            const double base = demand[r] - before_d;
            change += overflow(r, base + after_d) - overflow(r, demand[r]);
          }
          return change;
        };
        int best = state.chosen;
        double best_objective = state.candidates[state.chosen].objective;
        for (size_t i = 0; i < state.candidates.size(); i++) {
          const Candidate& c = state.candidates[i];
          if (static_cast<int>(i) == state.chosen || c.count == 0
              || c.objective >= best_objective - 1e-9) {
            continue;
          }
          if (delta(c.usage) <= 1e-9) {
            best = static_cast<int>(i);
            best_objective = c.objective;
          }
        }
        if (best != state.chosen) {
          for (const auto& [r, d] : current) {
            demand[r] -= d;
          }
          state.chosen = best;
          for (const auto& [r, d] : state.candidates[best].usage) {
            demand[r] += d;
          }
          pass_changes++;
        }
      }
      polish_changes += pass_changes;
      if (pass_changes == 0) {
        break;
      }
    }
    if (params_.verbose && polish_changes > 0) {
      double obj_after = 0.0;
      for (const int index : order_) {
        const NetState& state = states_[index];
        if (state.chosen >= 0) {
          obj_after += state.candidates[state.chosen].objective;
        }
      }
      logger_->report(
          "BonnRoute objective polish: {} candidate changes (objective {:.1f} "
          "-> {:.1f}).",
          polish_changes,
          obj_before,
          obj_after);
    }
  }
}

void BonnRouteGlobal::commit()
{
  const int n = static_cast<int>(order_.size());
  const int threads = std::max(1, params_.threads);
  std::vector<std::shared_ptr<GRTreeNode>> trees(n);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64) \
    if (threads > 1 && n >= 256)
  for (int i = 0; i < n; i++) {
    const NetState& state = states_[order_[i]];
    if (state.chosen >= 0) {
      trees[i] = buildTree(state.candidates[state.chosen]);
    }
  }
  int failed = 0;
  for (int i = 0; i < n; i++) {
    NetState& state = states_[order_[i]];
    if (state.chosen < 0) {
      failed++;
      state.net->clearRoutingTree();
      continue;
    }
    const Candidate& chosen = state.candidates[state.chosen];
    std::shared_ptr<GRTreeNode> tree = std::move(trees[i]);
    state.net->setRoutingTree(tree);
    // The oracle chose the access cell of every pin.
    for (size_t t = 0; t < state.terminals.size(); t++) {
      const auto& c = chosen.pin_cells[t];
      state.net->addPreferredAccessPoint(
          state.terminals[t].pin_index,
          AccessPoint{PointT(c[1], c[2]), IntervalT(c[0])});
    }
    grid_graph_->addTreeUsage(tree, state.net->getNdrCosts());
  }
  if (use_space_) {
    trimAndExportSpace();
  }
  if (failed > 0 && !params_.native_only) {
    logger_->warn(GRT,
                  760,
                  "BonnRoute found no route for {} nets; they fall back to "
                  "pattern routing.",
                  failed);
  }
}

void BonnRouteGlobal::run()
{
  utl::Timer timer;
  // Wall seconds of the stages, reported with verbose.
  SteadyClock::time_point mark = SteadyClock::now();
  auto lap = [&mark]() {
    const SteadyClock::time_point now = SteadyClock::now();
    const double seconds = secondsBetween(mark, now);
    mark = now;
    return seconds;
  };
  prepareNets();
  const double prepare_time = lap();
  min_layer_ = num_layers_;
  for (const GRNet* net : nets_) {
    min_layer_ = std::min(min_layer_, net->getLayerRange().min_layer);
  }
  const bool estimate = params_.capacity_model == 1;
  if (estimate) {
    estimateCapacities();
  }
  const double capacity_time = lap();
  // Single-gcell nets keep their pin stack; their usage is background.
  // With the Sec. 2.5 estimate, their routes inside the tile are already
  // part of the capacities, so they keep only the pin's cell.
  const bool single_tile_in_capacity = estimate && params_.capacity_single_tile;
  for (NetState& state : states_) {
    if (!state.trivial || state.trivial_low < 0) {
      continue;
    }
    const PointT& pt = state.trivial_point;
    auto node = std::make_shared<GRTreeNode>(state.trivial_low, pt.x(), pt.y());
    if (state.trivial_top != state.trivial_low && !single_tile_in_capacity) {
      node->addChild(
          std::make_shared<GRTreeNode>(state.trivial_top, pt.x(), pt.y()));
    }
    state.net->setRoutingTree(node);
    grid_graph_->addTreeUsage(node, state.net->getNdrCosts());
  }
  ndr_min_.assign(num_layers_, std::numeric_limits<double>::infinity());
  for (const int index : order_) {
    for (int l = 0; l < num_layers_; l++) {
      ndr_min_[l] = std::min(ndr_min_[l], states_[index].net->getNdrCost(l));
    }
  }
  for (double& f : ndr_min_) {
    if (!std::isfinite(f)) {
      f = 1.0;
    }
  }
  initSpaceModels();
  const double trivial_time = lap();
  std::vector<double> stack_counts;
  const bool count_stacks = estimate && params_.capacity_stacked_vias;
  pilot(count_stacks ? &stack_counts : nullptr);
  const double pilot_time = lap();
  if (estimate) {
    utl::Timer stack_timer;
    if (count_stacks) {
      estimator_->addStackedVias(stack_counts);
    }
    applyCapacities(estimator_->capacities());
    estimate_time_ += stack_timer.elapsed();
    reportCapacities();
  }
  const double stacked_vias_time = lap();
  // Edge resources, then power, yield and timing capacitance (used with
  // extra_space / timing_extra_space only).
  const size_t num_resources = static_cast<size_t>(num_edges_) + 3;
  capacity_.assign(num_resources, 0.0);
  norm_capacity_.assign(num_resources, params_.min_capacity);
  log_price_.assign(num_resources, 0.0);
  weight_.assign(num_resources, 0.0);
  for (int l = 0; l < num_layers_; l++) {
    for (int x = 0; x < x_size_; x++) {
      for (int y = 0; y < y_size_; y++) {
        const GraphEdge edge = grid_graph_->getEdge(l, x, y);
        const uint32_t r = edgeIndex(l, x, y);
        if (l < min_layer_) {
          // Pin layers: via pads there are not a routing resource.
          capacity_[r] = std::numeric_limits<double>::max();
          norm_capacity_[r] = 1e30;
          continue;
        }
        capacity_[r] = edge.capacity - edge.demand;
        norm_capacity_[r] = std::max(capacity_[r], params_.min_capacity);
      }
    }
  }
  // Power, yield and timing never count as overflow in rounding (Sec. 2.4
  // repairs edge capacities); their bounds u_r normalize the prices.
  for (const uint32_t r :
       {power_resource_, yield_resource_, timing_resource_}) {
    capacity_[r] = std::numeric_limits<double>::max();
    norm_capacity_[r] = 1e30;
  }
  initial_log_price_.clear();
  if (use_space_) {
    double power = 0.0;
    double yield = 0.0;
    double timing = 0.0;
    int timing_nets = 0;
    for (size_t i = 0; i < base_power_.size(); i++) {
      power += base_power_[i];
      yield += base_yield_[i];
      timing += base_timing_[i];
      if (states_[order_[i]].timing_weight > 0.0) {
        timing_nets++;
      }
    }
    use_power_ = use_power_ && power > 0.0;
    use_yield_ = use_yield_ && yield > 0.0;
    use_timing_ = use_timing_ && timing > 0.0;
    if (use_power_) {
      norm_capacity_[power_resource_] = params_.power_target * power;
    }
    if (use_yield_) {
      norm_capacity_[yield_resource_] = params_.yield_target * yield;
    }
    if (use_timing_) {
      norm_capacity_[timing_resource_] = params_.timing_target * timing;
    }
    if (params_.verbose) {
      logger_->report(
          "BonnRoute extra space: step {:.2f}, max {:.2f} tracks; power "
          "bound {:.4g} fF ({:.2f} x {:.4g}), yield bound {:.4g} ({:.2f} x "
          "{:.4g}), timing bound {:.4g} fF ({:.2f} x {:.4g}, {} weighted "
          "nets).",
          space_grid_.step,
          space_grid_.max,
          use_power_ ? norm_capacity_[power_resource_] : 0.0,
          params_.power_target,
          power,
          use_yield_ ? norm_capacity_[yield_resource_] : 0.0,
          params_.yield_target,
          yield,
          use_timing_ ? norm_capacity_[timing_resource_] : 0.0,
          params_.timing_target,
          timing,
          timing_nets);
    }
  }
  const double resources_time = lap();
  resourceSharing();
  const double sharing_time = timer.elapsed();
  const double sharing_proper_time = lap();
  roundAndRepair();
  const double rounding_time = lap();
  commit();
  const double commit_time = lap();
  if (params_.verbose) {
    logger_->report(
        "BonnRoute stage timing: prepare nets {:.3f}s, capacity estimate "
        "{:.3f}s, trivial nets {:.3f}s, pilot {:.3f}s (build {:.3f}s thread "
        "time), stacked vias {:.3f}s, resources {:.3f}s, resource sharing "
        "{:.3f}s, rounding {:.3f}s, commit {:.3f}s.",
        prepare_time,
        capacity_time,
        trivial_time,
        pilot_time,
        pilot_build_time_,
        stacked_vias_time,
        resources_time,
        sharing_proper_time,
        rounding_time,
        commit_time);
    size_t candidates = 0;
    for (const int index : order_) {
      candidates += states_[index].candidates.size();
    }
    logger_->report(
        "BonnRoute: oracle cost check {} of {} two-pin searches differ "
        "from the committed demand cost.",
        cost_mismatches_,
        cost_checks_);
    logger_->report(
        "BonnRoute search: goal orientation {}, {} heap pops, {} settled; "
        "{} landmarks, {} landmark updates {:.2f}s.",
        params_.goal_orientation,
        search_pops_,
        search_settled_,
        params_.goal_orientation != 0 ? params_.landmarks : 0,
        landmark_updates_,
        landmark_time_);
    if (params_.goal_check && params_.goal_orientation != 0) {
      logger_->report(
          "BonnRoute goal check: {} oracle calls, {} connections compared, "
          "{} equal-cost ties, {} mismatches.",
          goal_checked_.load(),
          goal_segments_.load(),
          goal_ties_.load(),
          goal_mismatches_.load());
    }
    logger_->report(
        "BonnRoute: {} oracle calls, {} reuses, {:.2f} candidates/net, "
        "resource sharing {:.2f}s, total {:.2f}s.",
        oracle_calls_,
        reuses_,
        order_.empty() ? 0.0 : static_cast<double>(candidates) / order_.size(),
        sharing_time,
        timer.elapsed());
  }
}

BonnRouteDualState BonnRouteGlobal::exportDualState() const
{
  BonnRouteDualState state;
  state.x_size = x_size_;
  state.y_size = y_size_;
  state.num_layers = num_layers_;
  state.min_layer = min_layer_;
  state.epsilon = params_.epsilon;
  state.phases_done = phases_done_;
  state.log_price = log_price_;
  state.log_objective_price = log_objective_price_;
  state.objective_bound = objective_bound_;
  state.shift = shift_;
  state.valid = !log_price_.empty() && phases_done_ > 0;
  return state;
}

void BonnRouteGlobal::runIncremental(BonnRouteDualState& dual_state)
{
  utl::Timer timer;
  incremental_mode_ = true;
  prepareNets();
  min_layer_ = std::max(0, grid_graph_->getMinRoutingLayer());
  for (const GRNet* net : nets_) {
    min_layer_ = std::min(min_layer_, net->getLayerRange().min_layer);
  }
  // Trivial (single-gcell) nets commit their pin stack directly.
  for (NetState& state : states_) {
    if (!state.trivial || state.trivial_low < 0) {
      continue;
    }
    const PointT& pt = state.trivial_point;
    auto node = std::make_shared<GRTreeNode>(state.trivial_low, pt.x(), pt.y());
    if (state.trivial_top != state.trivial_low) {
      node->addChild(
          std::make_shared<GRTreeNode>(state.trivial_top, pt.x(), pt.y()));
    }
    state.net->setRoutingTree(node);
    grid_graph_->addTreeUsage(node, state.net->getNdrCosts());
  }
  if (order_.empty()) {
    return;
  }
  ndr_min_.assign(num_layers_, std::numeric_limits<double>::infinity());
  for (const int index : order_) {
    for (int l = 0; l < num_layers_; l++) {
      ndr_min_[l] = std::min(ndr_min_[l], states_[index].net->getNdrCost(l));
    }
  }
  for (double& f : ndr_min_) {
    if (!std::isfinite(f)) {
      f = 1.0;
    }
  }
  const BonnRouteParams saved_params = params_;
  params_.phases
      = std::min(params_.phases, std::max(1, params_.incremental_phases));
  params_.early_stop = true;
  params_.min_phases = std::min(params_.phases, 2);
  params_.stop_max_load = std::max(params_.stop_max_load, 1.0);
  params_.stop_call_ratio = std::max(params_.stop_call_ratio, 0.01);
  params_.extra_space = false;
  params_.timing_extra_space = false;
  params_.verbose = false;

  initSpaceModels();
  pilot(nullptr);

  const size_t num_resources = static_cast<size_t>(num_edges_) + 3;
  capacity_.assign(num_resources, 0.0);
  norm_capacity_.assign(num_resources, params_.min_capacity);
  log_price_.assign(num_resources, 0.0);
  weight_.assign(num_resources, 0.0);

  const bool have_dual = dual_state.valid && dual_state.x_size == x_size_
                         && dual_state.y_size == y_size_
                         && dual_state.num_layers == num_layers_
                         && dual_state.log_price.size() == num_resources;
  const double dual_scale
      = have_dual
            ? std::max(1e-9,
                       dual_state.epsilon * std::max(1, dual_state.phases_done))
            : 1.0;
  // Warm-start dual prices from the retained full-route dual state blended with
  // live background utilization so congested and overflowed edges carry high
  // initial prices while freed edges relax naturally.
  constexpr double kWarmWeight = 4.0;
  for (int l = 0; l < num_layers_; l++) {
    for (int x = 0; x < x_size_; x++) {
      for (int y = 0; y < y_size_; y++) {
        const GraphEdge edge = grid_graph_->getEdge(l, x, y);
        const uint32_t r = edgeIndex(l, x, y);
        if (l < min_layer_) {
          capacity_[r] = std::numeric_limits<double>::max();
          norm_capacity_[r] = 1e30;
          continue;
        }
        capacity_[r] = edge.capacity - edge.demand;
        norm_capacity_[r] = std::max(capacity_[r], params_.min_capacity);
        const double denom = std::max(edge.capacity, params_.min_capacity);
        const double util_now = std::clamp(edge.demand / denom, 0.0, 4.0);
        double lambda_init = util_now;
        if (have_dual) {
          const double lambda_prev
              = std::clamp(dual_state.log_price[r] / dual_scale, 0.0, 4.0);
          lambda_init = std::max(0.5 * lambda_prev, util_now);
        }
        log_price_[r] = params_.epsilon * kWarmWeight * lambda_init;
      }
    }
  }
  for (const uint32_t r :
       {power_resource_, yield_resource_, timing_resource_}) {
    capacity_[r] = std::numeric_limits<double>::max();
    norm_capacity_[r] = 1e30;
  }
  initial_log_price_ = log_price_;

  resourceSharing();
  roundAndRepair();
  commit();

  // Refresh the persistent dual state on edges touched by committed incremental
  // nets so subsequent incremental rounds see updated congestion prices.
  if (have_dual) {
    for (const int index : order_) {
      const NetState& state = states_[index];
      if (state.chosen < 0) {
        continue;
      }
      for (const auto& [r, d] : state.candidates[state.chosen].usage) {
        if (r >= num_edges_) {
          continue;
        }
        const int y = static_cast<int>(r % y_size_);
        const int x = static_cast<int>((r / y_size_) % x_size_);
        const int l = static_cast<int>(r / y_size_ / x_size_);
        const GraphEdge edge = grid_graph_->getEdge(l, x, y);
        const double denom = std::max(edge.capacity, saved_params.min_capacity);
        const double util = std::clamp(edge.demand / denom, 0.0, 4.0);
        dual_state.log_price[r]
            = std::max(dual_state.log_price[r] * 0.5, util * dual_scale);
      }
    }
  }
  params_ = saved_params;
  if (params_.verbose) {
    logger_->report(
        "BonnRoute incremental: {} nets, {} phases, {} oracle calls, {:.3f}s.",
        order_.size(),
        phases_done_,
        oracle_calls_,
        timer.elapsed());
  }
}

}  // namespace grt
