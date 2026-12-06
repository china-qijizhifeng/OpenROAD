// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <limits>
#include <vector>

#include "syn/ir/Net.h"

namespace ord::fusion {
class CongestionGrid;
class FusionStore;
}  // namespace ord::fusion

namespace syn {

class Graph;

// Per-bit physical back-annotation attached to syn::Graph nets during the
// proto-physical synthesis loop. Indexed continuously by Net::rawId().
struct PhysicalNetAnnotation
{
  int32_t drv_x = 0;
  int32_t drv_y = 0;
  int32_t bbox_hpwl = 0;
  float est_wire_cap = 0.0f;
  float est_wire_delay = 0.0f;
  float arrival_time = 0.0f;
  float required_time = std::numeric_limits<float>::infinity();
  float local_congestion = 0.0f;
  uint32_t datapath_group_id = 0;  // 0 = random logic
  uint16_t bit_slice_index = 0;
  bool has_physical = false;
};

// Tuning weights for physical-aware NPN technology mapping cost evaluation.
struct PhysicalCostParams
{
  float weight_area = 1.0f;
  float weight_leakage = 0.0f;
  float weight_timing = 10.0f;
  float congestion_threshold = 0.85f;
  float congestion_area_scale = 0.5f;
  // Extra penalty per external pin in congested tiles to prefer compact
  // multi-input complex gates (e.g. AOI/OAI) over fragmented 2-input gates.
  float pin_congestion_penalty = 0.25f;
};

struct PhysicalCutEval
{
  float arrival_time = 0.0f;
  float total_cost = 0.0f;
};

struct DatapathTagSummary
{
  uint32_t num_groups = 0;
  uint32_t num_tagged_nets = 0;
};

// Side-table carrying proto-physical coordinates, Elmore wire RC, local RUDY
// congestion, timing budgets, and word-level datapath bit-slice tags for a
// syn::Graph without bloating IR nodes.
class PhysicalContext
{
 public:
  PhysicalContext() = default;

  void clear();
  void ensureCapacity(uint32_t max_net_id);

  bool hasAnnotation(Net net) const;
  const PhysicalNetAnnotation& annotation(Net net) const;
  PhysicalNetAnnotation& mutableAnnotation(Net net);

  // Walks word-level arithmetic/mux/shift operations (width >= 2) in `graph`
  // before bitblasting and assigns deterministic (datapath_group_id,
  // bit_slice_index) metadata to each output bit net.
  DatapathTagSummary tagDatapathSlices(const Graph& graph);

  // Back-annotates named nets in `graph` from a resident FusionStore and
  // optional CongestionGrid using linear-cap / quadratic-Elmore wire RC.
  // Returns the number of syn::Net bits annotated from physical nets.
  uint32_t annotateFromFusionStore(
      const Graph& graph,
      const ord::fusion::FusionStore& store,
      const ord::fusion::CongestionGrid* congestion_grid = nullptr,
      float wire_cap_per_dbu = 1e-18f,
      float wire_res_per_dbu = 1e-3f);

  // Computes physical arrival time and congestion/timing-aware NPN mapping
  // cost for implementing `root` with a candidate library cell.
  PhysicalCutEval computePhysicalCutCost(
      Net root,
      float cell_area,
      float cell_leakage,
      uint32_t cell_pin_count,
      float gate_delay,
      float max_leaf_arrival,
      const PhysicalCostParams& params) const;

 private:
  static const PhysicalNetAnnotation kDefaultAnnotation;
  std::vector<PhysicalNetAnnotation> annotations_;
};

}  // namespace syn
