// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Future cost of the vertex search from the potentials of Ahrens et al.,
// arXiv:2111.06169 (BrPotential.h). The track graph is a subgraph of the
// grid graph G of Section 1.1 with the same per-DBU rates: preferred wires
// cost wire_unit (discount_rate on reserved runs), jogs jog_factor, vias
// via_cost. Distances in G are therefore feasible potentials for the
// track graph search. With the general model the routing area of the search
// (Region) gives infinite costs outside, as in the blockage-aware future
// cost of Peyer et al. that Gester et al. 2013, Sec. 4.1, use on detours.

#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <vector>

#include "br/BrCore.h"
#include "br/BrPotential.h"

namespace drt::br {

class PotentialOracle : public FutureCostOracle
{
 public:
  enum class Model : uint8_t
  {
    kL1,       // Table 3 baseline
    kSimple,   // Theorem 3
    kGeneral,  // Section 4 with the search's Region and discounts
  };

  void prepare(Model model,
               const TrackGraph& graph,
               const SearchRequest& request,
               const GCellGrid& grid,
               int64_t discount_numerator,
               int64_t discount_denominator)
  {
    model_ = model;
    const int num_layers = graph.numLayers();
    rates_.horizontal.assign(num_layers, kInfCost);
    rates_.vertical.assign(num_layers, kInfCost);
    rates_.via_up.assign(std::max(0, num_layers - 1), kInfCost);
    // Discounts apply to preferred-direction runs only. The simple models
    // have one rate per layer and direction, so they take the discounted
    // rate where the request has discounted runs (arXiv:2111.06169,
    // Sec. 5.2: the l1 bound has to be multiplied by delta).
    discounted_.assign(num_layers, 0);
    for (const DiscountRun& run : request.discounts) {
      discounted_[run.z] = 1;
    }
    for (int z = 0; z < num_layers; z++) {
      const TrackLayer& layer = graph.layers[z];
      const Cost layer_pen
          = z < static_cast<int>(request.layer_wire_penalty.size())
                ? request.layer_wire_penalty[z]
                : 0;
      Cost preferred = graph.wire_unit + layer_pen;
      if (model != Model::kGeneral && discounted_[z]) {
        preferred = std::min(preferred, request.discount_rate + layer_pen);
      }
      // The cheapest jog rate keeps the bound feasible with jog_low_tiles.
      const Cost jog
          = layer.jogs
                ? std::min(layer.jog_factor, layer.jog_factor_low) + layer_pen
                : kInfCost;
      rates_.horizontal[z] = layer.horizontal ? preferred : jog;
      rates_.vertical[z] = layer.horizontal ? jog : preferred;
      if (z + 1 < num_layers) {
        rates_.via_up[z] = graph.via_cost[z];
      }
    }
    targets_.clear();
    if (!request.target_boxes.empty()) {
      for (const TargetBox& box : request.target_boxes) {
        const Cost tc = request.exact_future_cost ? box.cost : 0;
        for (int z = box.zlo; z <= box.zhi; z++) {
          targets_.push_back({box.xlo, box.ylo, box.xhi, box.yhi, z, tc});
        }
      }
    } else {
      for (const SearchRequest::Target& target : request.targets) {
        int z, i, j;
        graph.decode(target.vertex, z, i, j);
        const auto [x, y] = graph.layers[z].point(i, j);
        const Cost tc = request.exact_future_cost ? target.cost : 0;
        targets_.push_back({x, y, x, y, z, tc});
      }
    }
    switch (model) {
      case Model::kL1:
        l1_.prepare(rates_, targets_);
        break;
      case Model::kSimple:
        simple_.prepare(rates_, targets_);
        break;
      case Model::kGeneral:
        wires_.clear();
        for (const DiscountRun& run : request.discounts) {
          const TrackLayer& layer = graph.layers[run.z];
          const auto [x1, y1] = layer.point(run.i, run.jlo);
          const auto [x2, y2] = layer.point(run.i, run.jhi);
          wires_.push_back({run.z,
                            x1,
                            y1,
                            x2,
                            y2,
                            discount_numerator,
                            discount_denominator});
        }
        {
          const auto start = std::chrono::steady_clock::now();
          builder_.build(*request.region, grid, rates_, wires_, tiles_);
          const auto built = std::chrono::steady_clock::now();
          general_.prepare(tiles_, targets_);
          const auto done = std::chrono::steady_clock::now();
          build_seconds_
              += std::chrono::duration<double>(built - start).count();
          propagation_seconds_
              += std::chrono::duration<double>(done - built).count();
          tile_columns_ += tiles_.numColumns();
          tile_rows_ += tiles_.numRows();
          break;
        }
    }
    prepares_[static_cast<int>(model)]++;
  }

  Cost query(const int z, const Coord x, const Coord y) const override
  {
    switch (model_) {
      case Model::kL1:
        return l1_.query(z, x, y);
      case Model::kSimple:
        return simple_.query(z, x, y);
      case Model::kGeneral:
        return general_.query(z, x, y);
    }
    return 0;
  }
  const SimplePotential* asSimplePotential() const override
  {
    return model_ == Model::kSimple ? &simple_ : nullptr;
  }

  int64_t prepares(Model model) const
  {
    return prepares_[static_cast<int>(model)];
  }
  // General model: thread time building tile cost models and propagating
  // the potential, summed tile model columns and rows, and the counters of
  // the propagation (boundary elements, heap pops).
  double buildSeconds() const { return build_seconds_; }
  double propagationSeconds() const { return propagation_seconds_; }
  int64_t tileColumns() const { return tile_columns_; }
  int64_t tileRows() const { return tile_rows_; }
  const PotentialCounters& generalCounters() const
  {
    return general_.counters();
  }

 private:
  Model model_ = Model::kL1;
  LayerCostRates rates_;
  std::vector<char> discounted_;
  std::vector<TargetRectangle> targets_;
  std::vector<DiscountedWire> wires_;
  L1Potential l1_;
  SimplePotential simple_;
  TileCostModelBuilder builder_;
  TileCostModel tiles_;
  GeneralPotential general_;
  int64_t prepares_[3] = {0, 0, 0};
  double build_seconds_ = 0;
  double propagation_seconds_ = 0;
  int64_t tile_columns_ = 0;
  int64_t tile_rows_ = 0;
};

}  // namespace drt::br
