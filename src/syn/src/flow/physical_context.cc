// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>

#include "fusion/CongestionGrid.h"
#include "fusion/FusionStore.h"
#include "odb/db.h"
#include "syn/PhysicalContext.h"
#include "syn/ir/Bundle.h"
#include "syn/ir/Graph.h"
#include "syn/ir/Instance.h"

namespace syn {

const PhysicalNetAnnotation PhysicalContext::kDefaultAnnotation{};

namespace {

bool isWordLevelDatapathOp(const Instance* inst)
{
  if (inst == nullptr || inst->outputWidth() < 2u) {
    return false;
  }
  return inst->is<Adc>() || inst->is<Mul>() || inst->is<Mux>()
         || inst->is<Shl>() || inst->is<UShr>() || inst->is<SShr>()
         || inst->is<XShr>();
}

}  // namespace

void PhysicalContext::clear()
{
  annotations_.clear();
}

void PhysicalContext::ensureCapacity(const uint32_t max_net_id)
{
  if (max_net_id >= annotations_.size()) {
    annotations_.resize(static_cast<size_t>(max_net_id) + 1u);
  }
}

bool PhysicalContext::hasAnnotation(const Net net) const
{
  if (net.isConst() || net.isSentinel()) {
    return false;
  }
  const uint32_t id = net.rawId();
  return id < annotations_.size() && annotations_[id].has_physical;
}

const PhysicalNetAnnotation& PhysicalContext::annotation(const Net net) const
{
  if (net.isSentinel()) {
    return kDefaultAnnotation;
  }
  const uint32_t id = net.rawId();
  if (id >= annotations_.size()) {
    return kDefaultAnnotation;
  }
  return annotations_[id];
}

PhysicalNetAnnotation& PhysicalContext::mutableAnnotation(const Net net)
{
  const uint32_t id = net.rawId();
  ensureCapacity(id);
  return annotations_[id];
}

DatapathTagSummary PhysicalContext::tagDatapathSlices(const Graph& graph)
{
  DatapathTagSummary summary;
  uint32_t next_group_id = 1u;

  graph.forEachInstance([&](const Instance* inst) {
    if (!isWordLevelDatapathOp(inst)) {
      return;
    }
    const BundleView outs = graph.output(inst);
    const uint32_t width = outs.width();
    if (width < 2u) {
      return;
    }
    const uint32_t group_id = next_group_id++;
    ++summary.num_groups;
    for (uint32_t bit = 0; bit < width; ++bit) {
      const Net bit_net = outs[bit];
      if (bit_net.isConst() || bit_net.isSentinel()) {
        continue;
      }
      PhysicalNetAnnotation& ann = mutableAnnotation(bit_net);
      ann.datapath_group_id = group_id;
      ann.bit_slice_index = static_cast<uint16_t>(bit);
      ++summary.num_tagged_nets;
    }
  });

  return summary;
}

uint32_t PhysicalContext::annotateFromFusionStore(
    const Graph& graph,
    const ord::fusion::FusionStore& store,
    const ord::fusion::CongestionGrid* congestion_grid,
    const float wire_cap_per_dbu,
    const float wire_res_per_dbu)
{
  odb::dbBlock* block = store.block();
  if (block == nullptr) {
    return 0u;
  }

  // Build name -> FusionStore net row map for fast deterministic lookup.
  std::unordered_map<std::string, uint32_t> name_to_net_row;
  const auto& geom = store.geom();
  const auto& topo = store.topo();
  const auto& analysis = store.analysis();
  for (uint32_t r = 1u; r < geom.net_alive.size(); ++r) {
    if (geom.net_alive[r] == 0u) {
      continue;
    }
    if (odb::dbNet* net = odb::dbNet::getValidNet(block, geom.net_db_id[r])) {
      name_to_net_row.emplace(net->getName(), r);
    }
  }

  auto annotate_bit = [&](const Net bit_net, const uint32_t net_row) {
    if (bit_net.isConst() || bit_net.isSentinel()
        || net_row + 1u >= topo.net_pin_offsets.size()) {
      return false;
    }
    const uint32_t p_begin = topo.net_pin_offsets[net_row];
    const uint32_t p_end = topo.net_pin_offsets[net_row + 1u];
    if (p_begin == p_end) {
      return false;
    }

    int32_t xmin = std::numeric_limits<int32_t>::max();
    int32_t ymin = std::numeric_limits<int32_t>::max();
    int32_t xmax = std::numeric_limits<int32_t>::min();
    int32_t ymax = std::numeric_limits<int32_t>::min();
    const uint32_t first_pin = topo.net_pins[p_begin];
    const int32_t drv_x = geom.pin_x[first_pin];
    const int32_t drv_y = geom.pin_y[first_pin];
    for (uint32_t p = p_begin; p < p_end; ++p) {
      const uint32_t pin_row = topo.net_pins[p];
      xmin = std::min(xmin, geom.pin_x[pin_row]);
      ymin = std::min(ymin, geom.pin_y[pin_row]);
      xmax = std::max(xmax, geom.pin_x[pin_row]);
      ymax = std::max(ymax, geom.pin_y[pin_row]);
    }
    const int32_t hpwl = (xmax - xmin) + (ymax - ymin);
    const float len = static_cast<float>(hpwl);

    PhysicalNetAnnotation& ann = mutableAnnotation(bit_net);
    // Do not downgrade an already-annotated multi-pin net with a 1-pin alias.
    if (ann.has_physical && hpwl == 0 && ann.bbox_hpwl > 0) {
      return false;
    }
    ann.drv_x = drv_x;
    ann.drv_y = drv_y;
    ann.bbox_hpwl = hpwl;
    ann.est_wire_cap = wire_cap_per_dbu * len;
    ann.est_wire_delay = 0.5f * wire_res_per_dbu * wire_cap_per_dbu * len * len;
    ann.local_congestion
        = congestion_grid != nullptr
              ? static_cast<float>(
                    congestion_grid->congestionRatioAt(drv_x, drv_y))
              : 0.0f;
    if (net_row < analysis.net_worst_slack.size()
        && std::isfinite(analysis.net_worst_slack[net_row])) {
      ann.required_time = ann.arrival_time + analysis.net_worst_slack[net_row];
    }
    ann.has_physical = true;
    return true;
  };

  uint32_t annotated_count = 0u;
  auto match_bundle = [&](const std::string& base_name,
                          const BundleView bundle,
                          const uint32_t bit_base,
                          const bool is_vector) {
    const uint32_t width = bundle.width();
    for (uint32_t i = 0; i < width; ++i) {
      std::string query = base_name;
      if (is_vector || width > 1u) {
        query = base_name + "[" + std::to_string(bit_base + i) + "]";
      }
      auto it = name_to_net_row.find(query);
      if (it == name_to_net_row.end() && width == 1u) {
        it = name_to_net_row.find(base_name);
      }
      if (it != name_to_net_row.end()) {
        if (annotate_bit(bundle[i], it->second)) {
          ++annotated_count;
        }
      }
    }
  };

  graph.forEachInstance([&](const Instance* inst) {
    if (const auto* name_inst = inst->try_as<Name>()) {
      match_bundle(name_inst->nameStr(),
                   name_inst->value(),
                   name_inst->from(),
                   name_inst->isVector());
    } else if (const auto* in_inst = inst->try_as<Input>()) {
      match_bundle(in_inst->name(),
                   graph.output(in_inst),
                   0u,
                   in_inst->outputWidth() > 1);
    } else if (const auto* out_inst = inst->try_as<Output>()) {
      match_bundle(out_inst->name(),
                   out_inst->value(),
                   0u,
                   out_inst->value().width() > 1);
    }
  });

  return annotated_count;
}

PhysicalCutEval PhysicalContext::computePhysicalCutCost(
    const Net root,
    const float cell_area,
    const float cell_leakage,
    const uint32_t cell_pin_count,
    const float gate_delay,
    const float max_leaf_arrival,
    const PhysicalCostParams& params) const
{
  const PhysicalNetAnnotation& ann = annotation(root);
  PhysicalCutEval eval;
  eval.arrival_time = max_leaf_arrival + gate_delay + ann.est_wire_delay;

  const float cong_excess
      = std::max(0.0f, ann.local_congestion - params.congestion_threshold);
  const float area_term = params.weight_area * cell_area
                          * (1.0f + params.congestion_area_scale * cong_excess);
  const float pin_term = params.pin_congestion_penalty * cong_excess
                         * static_cast<float>(cell_pin_count);
  const float leakage_term = params.weight_leakage * cell_leakage;
  float timing_term = 0.0f;
  if (std::isfinite(ann.required_time)) {
    const float violation
        = std::max(0.0f, eval.arrival_time - ann.required_time);
    timing_term = params.weight_timing * violation;
  }

  eval.total_cost = area_term + pin_term + leakage_term + timing_term;
  return eval;
}

}  // namespace syn
