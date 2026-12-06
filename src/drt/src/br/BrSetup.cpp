// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrDrtRules.h"
#include "br/BrFixedShapes.h"
#include "br/BrGeometry.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlock.h"
#include "db/obj/frGCellPattern.h"
#include "db/obj/frGuide.h"
#include "db/obj/frInst.h"
#include "db/obj/frInstBlockage.h"
#include "db/obj/frInstTerm.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/obj/frVia.h"
#include "db/tech/frConstraint.h"
#include "db/tech/frLayer.h"
#include "db/tech/frTechObject.h"
#include "db/tech/frViaDef.h"
#include "drt-global.h"
#include "frDesign.h"
#include "frRegionQuery.h"
#include "grt/BonnRouteExtraSpace.h"
#include "grt/BonnRouteTiming.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "utl/Logger.h"
#include "utl/timer.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

void BonnRouteDRImpl::loadExtraSpace()
{
  extra_space_nets_ = 0;
  extra_space_tiles_ = 0;
  odb::dbGCellGrid* gcells
      = block_ != nullptr ? block_->getGCellGrid() : nullptr;
  if (gcells == nullptr) {
    return;
  }
  std::vector<int> grid_x;
  std::vector<int> grid_y;
  gcells->getGridX(grid_x);
  gcells->getGridY(grid_y);
  odb::dbTech* tech = block_->getDb()->getTech();
  std::vector<grt::bonnroute::ExtraSpaceEdge> edges;
  for (NetData& net : nets_) {
    net.extra_space_tiles.clear();
    if (net.skip) {
      continue;
    }
    odb::dbNet* db_net = block_->findNet(net.net->getName().c_str());
    if (db_net == nullptr) {
      continue;
    }
    odb::dbStringProperty* property = odb::dbStringProperty::find(
        db_net, grt::bonnroute::kExtraSpaceProperty);
    if (property == nullptr
        || !grt::bonnroute::decodeExtraSpace(property->getValue(), edges)) {
      continue;
    }
    for (const grt::bonnroute::ExtraSpaceEdge& e : edges) {
      odb::dbTechLayer* layer = tech->findRoutingLayer(e.level);
      if (layer == nullptr || e.space <= 0) {
        continue;
      }
      frLayer* fr_layer = design_->getTech()->getLayer(layer->getName());
      if (fr_layer == nullptr) {
        continue;
      }
      const frLayerNum fr = fr_layer->getLayerNum();
      if (fr < 0 || fr >= static_cast<int>(z_of_fr_.size())
          || z_of_fr_[fr] < 0) {
        continue;
      }
      const int z = z_of_fr_[fr];
      if (!spreadLayer(z)) {
        continue;
      }
      // Both gcells of the edge, mapped through their centres.
      const bool horizontal
          = layer->getDirection() == odb::dbTechLayerDir::HORIZONTAL;
      for (int k = 0; k < 2; k++) {
        const int gx = e.x + (horizontal ? k : 0);
        const int gy = e.y + (horizontal ? 0 : k);
        if (gx < 0 || gy < 0 || gx >= static_cast<int>(grid_x.size())
            || gy >= static_cast<int>(grid_y.size())) {
          continue;
        }
        const int cx = gx + 1 < static_cast<int>(grid_x.size())
                           ? (grid_x[gx] + grid_x[gx + 1]) / 2
                           : grid_x[gx] + tile_dx_ / 2;
        const int cy = gy + 1 < static_cast<int>(grid_y.size())
                           ? (grid_y[gy] + grid_y[gy + 1]) / 2
                           : grid_y[gy] + tile_dy_ / 2;
        net.extra_space_tiles.emplace_back(z, tileX(cx) * tiles_y_ + tileY(cy));
      }
    }
    std::ranges::sort(net.extra_space_tiles);
    net.extra_space_tiles.erase(
        std::ranges::unique(net.extra_space_tiles).begin(),
        net.extra_space_tiles.end());
    if (!net.extra_space_tiles.empty()) {
      extra_space_nets_++;
      extra_space_tiles_ += static_cast<int64_t>(net.extra_space_tiles.size());
    }
  }
}

bool BonnRouteDRImpl::timingAware() const
{
  return params_.spread_critical_only || params_.spread_protect_critical
         || (params_.clock_min_layer > 0 && params_.clock_layer_penalty > 0)
         || params_.critical_layer_penalty > 0
         || params_.critical_signal_priority > 0
         || params_.critical_signal_priority_share > 0.0;
}

void BonnRouteDRImpl::applyLayerPenalty(NetData& net,
                                    const int min_level,
                                    const int penalty_mult) const
{
  if (min_level <= 0 || penalty_mult <= 0 || layers_.empty()) {
    return;
  }
  const int nz = graph_.numLayers();
  const Cost max_pen = br::kMaxFiniteRate / 4;
  std::vector<Cost> penalty(nz, 0);
  bool any = false;
  int preferred_z = -1;
  for (int z = 0; z < nz; z++) {
    odb::dbTechLayer* db_layer = layers_[z].layer->getDbLayer();
    const int level = db_layer != nullptr ? db_layer->getRoutingLevel() : z + 1;
    if (level < min_level) {
      const Cost p
          = static_cast<Cost>(penalty_mult) * (min_level - level) * unit();
      penalty[z] = std::min(p, max_pen);
      if (penalty[z] > 0) {
        any = true;
      }
    } else if (preferred_z < 0) {
      preferred_z = z;
    }
  }
  if (!any) {
    return;
  }
  if (net.layer_wire_penalty.size() != static_cast<size_t>(nz)) {
    net.layer_wire_penalty = std::move(penalty);
  } else {
    for (int z = 0; z < nz; z++) {
      net.layer_wire_penalty[z]
          = std::max(net.layer_wire_penalty[z], penalty[z]);
    }
  }
  if (preferred_z >= 0) {
    net.preferred_min_z = std::max(net.preferred_min_z, preferred_z);
  }
}

void BonnRouteDRImpl::loadTimingInfo()
{
  timing_annotated_nets_ = 0;
  spread_critical_nets_ = 0;
  layer_penalty_nets_ = 0;
  timing_priority_nets_ = 0;

  std::vector<int> timed_signals;
  for (NetData& net : nets_) {
    net.has_timing = false;
    net.timing_slack = grt::bonnroute::kUnconstrainedSlack;
    net.timing_criticality = 0.0;
    net.timing_weight = 0.0;
    net.timing_min_layer = 0;
    net.spread_critical = false;
    net.timing_priority = false;
    net.preferred_min_z = -1;
    net.layer_wire_penalty.clear();
    if (net.skip) {
      continue;
    }
    if (block_ != nullptr) {
      odb::dbNet* db_net = block_->findNet(net.net->getName().c_str());
      if (db_net != nullptr) {
        odb::dbStringProperty* prop = odb::dbStringProperty::find(
            db_net, grt::bonnroute::kTimingProperty);
        grt::bonnroute::NetTimingInfo info;
        if (prop != nullptr
            && grt::bonnroute::decodeNetTiming(prop->getValue(), info)) {
          net.has_timing = true;
          net.timing_slack = info.slack;
          net.timing_criticality = info.criticality;
          net.timing_weight = info.weight;
          net.timing_min_layer = info.min_layer;
          timing_annotated_nets_++;
          if (!net.net->isClock()
              && info.slack < grt::bonnroute::kUnconstrainedSlack) {
            timed_signals.push_back(net.id);
          }
        }
      }
    }
  }

  std::ranges::sort(timed_signals, [&](int a, int b) {
    if (nets_[a].timing_slack != nets_[b].timing_slack) {
      return nets_[a].timing_slack < nets_[b].timing_slack;
    }
    return a < b;
  });
  const double worst_slack
      = timed_signals.empty() ? 0.0 : nets_[timed_signals.front()].timing_slack;

  // 1. Targeted spreading selection (spread_critical_only).
  if (params_.spread_critical_only) {
    for (NetData& net : nets_) {
      if (net.skip) {
        continue;
      }
      if ((params_.spread_critical_clocks && net.net->isClock())
          || !net.extra_space_tiles.empty()) {
        net.spread_critical = true;
      }
    }
    const bool has_share = params_.spread_critical_share > 0.0;
    const bool has_margin = params_.spread_slack_margin_ps > 0.0;
    if (!timed_signals.empty()) {
      const size_t share_count
          = has_share ? std::clamp(static_cast<size_t>(std::ceil(
                                       timed_signals.size()
                                       * params_.spread_critical_share)),
                                   size_t{1},
                                   timed_signals.size())
                      : 0;
      const double margin_cut
          = std::max(0.0, worst_slack) + params_.spread_slack_margin_ps * 1e-12;
      for (size_t rank = 0; rank < timed_signals.size(); rank++) {
        NetData& net = nets_[timed_signals[rank]];
        bool selected = false;
        if (has_share || has_margin) {
          selected = (has_share && rank < share_count)
                     || (has_margin && net.timing_slack <= margin_cut);
        } else {
          selected = net.timing_criticality > 0.0;
        }
        if (selected) {
          net.spread_critical = true;
        }
      }
    }
    for (const NetData& net : nets_) {
      if (!net.skip && net.spread_critical) {
        spread_critical_nets_++;
      }
    }
  }

  // 2. Critical-signal priority routing step.
  if (!timed_signals.empty()
      && (params_.critical_signal_priority > 0
          || params_.critical_signal_priority_share > 0.0)) {
    size_t count
        = static_cast<size_t>(std::max(0, params_.critical_signal_priority));
    if (params_.critical_signal_priority_share > 0.0) {
      const size_t share_count = static_cast<size_t>(std::ceil(
          timed_signals.size() * params_.critical_signal_priority_share));
      count = std::max(count, share_count);
    }
    count = std::min(count, timed_signals.size());
    for (size_t rank = 0; rank < count; rank++) {
      nets_[timed_signals[rank]].timing_priority = true;
      timing_priority_nets_++;
    }
  }

  // 3. Per-net layer-range additive penalty (P24 Sec. 5.1).
  const double dbu_per_um
      = static_cast<double>(design_->getTech()->getDBUPerUU());
  const int64_t clock_min_hpwl_dbu
      = static_cast<int64_t>(params_.clock_layer_min_hpwl * dbu_per_um);
  const int64_t critical_min_hpwl_dbu
      = static_cast<int64_t>(params_.critical_layer_min_hpwl * dbu_per_um);
  if (params_.clock_min_layer > 0 && params_.clock_layer_penalty > 0) {
    for (NetData& net : nets_) {
      if (!net.skip && net.net->isClock()
          && (clock_min_hpwl_dbu <= 0 || net.hpwl >= clock_min_hpwl_dbu)) {
        applyLayerPenalty(
            net, params_.clock_min_layer, params_.clock_layer_penalty);
      }
    }
  }
  if (params_.critical_layer_penalty > 0 && !timed_signals.empty()) {
    const bool has_share = params_.critical_layer_share > 0.0;
    const size_t share_count
        = has_share
              ? std::clamp(
                    static_cast<size_t>(std::ceil(
                        timed_signals.size() * params_.critical_layer_share)),
                    size_t{1},
                    timed_signals.size())
              : 0;
    for (size_t rank = 0; rank < timed_signals.size(); rank++) {
      NetData& net = nets_[timed_signals[rank]];
      const bool selected
          = has_share ? (rank < share_count) : (net.timing_criticality > 0.0);
      if (!selected
          || (critical_min_hpwl_dbu > 0 && net.hpwl < critical_min_hpwl_dbu)) {
        continue;
      }
      const int min_level = params_.critical_min_layer > 0
                                ? params_.critical_min_layer
                                : net.timing_min_layer;
      if (min_level > 0) {
        applyLayerPenalty(net, min_level, params_.critical_layer_penalty);
      }
    }
  }
  for (const NetData& net : nets_) {
    if (!net.skip && !net.layer_wire_penalty.empty()) {
      layer_penalty_nets_++;
    }
  }
}

void BonnRouteDRImpl::buildSpreadTiles()
{
  spread_tiles_.clear();
  spread_tile_count_ = 0;
  odb::dbGCellGrid* gcells
      = block_ != nullptr ? block_->getGCellGrid() : nullptr;
  if (gcells == nullptr) {
    logger_->warn(utl::DRT,
                  9104,
                  "BonnRoute: no global routing congestion in the database; "
                  "wire spreading is disabled.");
    return;
  }
  spread_tiles_.assign(
      graph_.numLayers(),
      std::vector<uint8_t>(static_cast<size_t>(tiles_x_) * tiles_y_, 0));
  for (int z = 0; z < graph_.numLayers(); z++) {
    if (!spreadLayer(z)) {
      continue;
    }
    odb::dbTechLayer* layer = layers_[z].layer->getDbLayer();
    for (int tx = 0; tx < tiles_x_; tx++) {
      for (int ty = 0; ty < tiles_y_; ty++) {
        const int cx = tile_x0_ + tx * tile_dx_ + tile_dx_ / 2;
        const int cy = tile_y0_ + ty * tile_dy_ + tile_dy_ / 2;
        const uint32_t gx = gcells->getXIdx(cx);
        const uint32_t gy = gcells->getYIdx(cy);
        const float capacity = gcells->getCapacity(layer, gx, gy);
        const float usage = gcells->getUsage(layer, gx, gy);
        if (capacity > 0
            && usage * 100 <= capacity * params_.spread_utilization) {
          spread_tiles_[z][static_cast<size_t>(tx) * tiles_y_ + ty] = 1;
          spread_tile_count_++;
        }
      }
    }
  }
}

void BonnRouteDRImpl::buildJogTiles()
{
  jog_low_tiles_.clear();
  jog_low_tile_count_ = 0;
  odb::dbGCellGrid* gcells
      = block_ != nullptr ? block_->getGCellGrid() : nullptr;
  if (gcells == nullptr) {
    return;
  }
  jog_low_tiles_.assign(
      graph_.numLayers(),
      std::vector<uint8_t>(static_cast<size_t>(tiles_x_) * tiles_y_, 0));
  for (int z = 0; z < graph_.numLayers(); z++) {
    if (!graph_.layers[z].jogs) {
      continue;
    }
    odb::dbTechLayer* layer = layers_[z].layer->getDbLayer();
    for (int tx = 0; tx < tiles_x_; tx++) {
      for (int ty = 0; ty < tiles_y_; ty++) {
        const int cx = tile_x0_ + tx * tile_dx_ + tile_dx_ / 2;
        const int cy = tile_y0_ + ty * tile_dy_ + tile_dy_ / 2;
        const uint32_t gx = gcells->getXIdx(cx);
        const uint32_t gy = gcells->getYIdx(cy);
        const float capacity = gcells->getCapacity(layer, gx, gy);
        const float usage = gcells->getUsage(layer, gx, gy);
        if (capacity > 0
            && usage * 100 <= capacity * params_.jog_low_utilization) {
          jog_low_tiles_[z][static_cast<size_t>(tx) * tiles_y_ + ty] = 1;
          jog_low_tile_count_++;
        }
      }
    }
  }
}

bool BonnRouteDRImpl::spreadLayer(const int z) const
{
  // Layers whose wires stay on tracks in the preferred direction have no
  // jogs to leave a free track beside a wire; spreading there only moved
  // wires to other layers (aes_asap7: +7% vias, worse slack, more nets left
  // to FlexDR, no coupling gain).
  return params_.spread_unidirectional || !onTracksOnly(layers_[z].fr);
}

frCoord BonnRouteDRImpl::spacing(const int z,
                             const frCoord width1,
                             const frCoord width2,
                             const frCoord prl) const
{
  return layers_[z].layer->getMinSpacingValue(width1, width2, prl, false);
}

void BonnRouteDRImpl::buildTrackGraph()
{
  frTechObject* tech = design_->getTech();
  frBlock* block = design_->getTopBlock();
  const int num_fr = static_cast<int>(tech->getLayers().size());
  // Routing range: the layers the guides use, within drt's routing range.
  int lo = std::numeric_limits<int>::max();
  int hi = -1;
  for (const auto& net : block->getNets()) {
    for (const auto& guide : net->getGuides()) {
      lo = std::min(lo, static_cast<int>(guide->getLayerNum()));
      hi = std::max(hi, static_cast<int>(guide->getLayerNum()));
    }
  }
  lo = std::max(lo, router_cfg_->BOTTOM_ROUTING_LAYER);
  hi = std::min({hi, router_cfg_->TOP_ROUTING_LAYER, num_fr - 1});
  z_of_fr_.assign(num_fr, -1);
  cut_z_of_fr_.assign(num_fr, -1);
  layers_.clear();
  graph_.layers.clear();
  graph_.via_cost.clear();
  graph_.wire_unit = params_.reservations ? params_.discount_denominator : 1;
  for (int fr = lo; fr <= hi; fr++) {
    frLayer* layer = tech->getLayer(fr);
    if (layer->getType() != odb::dbTechLayerType::ROUTING) {
      continue;
    }
    LayerInfo info;
    info.fr = fr;
    info.layer = layer;
    info.width = static_cast<frCoord>(layer->getWidth());
    info.horizontal = layer->isHorizontal();
    const auto& eol = layer->getDrEolSpacingConstraint();
    info.eol_width = eol.eolWidth;
    info.eol_space = eol.eolSpace;
    br::TrackLayer tl;
    tl.horizontal = info.horizontal;
    for (const auto& tp : block->getTrackPatterns(fr)) {
      // X patterns (isHorizontal) hold x coordinates of vertical tracks.
      if (tp->isHorizontal() == info.horizontal) {
        continue;
      }
      for (frUInt4 k = 0; k < tp->getNumTracks(); k++) {
        tl.tracks.push_back(tp->getStartCoord()
                            + static_cast<frCoord>(k * tp->getTrackSpacing()));
      }
    }
    std::ranges::sort(tl.tracks);
    tl.tracks.erase(std::ranges::unique(tl.tracks).begin(), tl.tracks.end());
    if (tl.tracks.size() < 2) {
      continue;
    }
    info.pitch = layer->getPitch() > 0 ? static_cast<frCoord>(layer->getPitch())
                                       : tl.tracks[1] - tl.tracks[0];
    tl.jogs = !layer->isUnidirectional();
    tl.jog_factor = static_cast<Cost>(params_.jog_factor) * graph_.wire_unit;
    tl.jog_factor_low = params_.jog_factor_low > 0
                            ? static_cast<Cost>(std::min(params_.jog_factor_low,
                                                         params_.jog_factor))
                                  * graph_.wire_unit
                            : tl.jog_factor;
    if (!layers_.empty() && layers_.back().horizontal == info.horizontal) {
      logger_->warn(utl::DRT,
                    9100,
                    "BonnRoute: layers {} and {} share a preferred direction; "
                    "detailed routing is skipped.",
                    layers_.back().layer->getName(),
                    layer->getName());
      layers_.clear();
      graph_.layers.clear();
      return;
    }
    z_of_fr_[fr] = static_cast<int>(layers_.size());
    layers_.push_back(info);
    graph_.layers.push_back(std::move(tl));
  }
  const int num_z = static_cast<int>(layers_.size());
  for (int z = 0; z < num_z; z++) {
    std::vector<br::Coord> pos;
    for (const int nz : {z - 1, z + 1}) {
      if (nz >= 0 && nz < num_z) {
        pos.insert(pos.end(),
                   graph_.layers[nz].tracks.begin(),
                   graph_.layers[nz].tracks.end());
      }
    }
    std::ranges::sort(pos);
    pos.erase(std::ranges::unique(pos).begin(), pos.end());
    graph_.layers[z].positions = std::move(pos);
  }
  for (int z = 0; z + 1 < num_z; z++) {
    LayerInfo& info = layers_[z];
    frLayer* cut = tech->getLayer(info.fr + 1);
    info.up_via = cut->getDefaultViaDef();
    if (info.up_via == nullptr) {
      logger_->warn(utl::DRT,
                    9101,
                    "BonnRoute: no default via on {}; detailed routing is "
                    "skipped.",
                    cut->getName());
      layers_.clear();
      graph_.layers.clear();
      return;
    }
    frVia via(info.up_via);
    info.up_pad = via.getLayer1BBox();
    info.up_cut = via.getCutBBox();
    layers_[z + 1].down_pad = via.getLayer2BBox();
    info.cut_spacing = cut->hasCutSpacing() ? cut->getCutSpacingValue() : 0;
    if (info.cut_spacing <= 0) {
      info.cut_spacing = info.up_cut.minDXDY();
    }
    cut_z_of_fr_[info.fr + 1] = z;
    graph_.via_cost.push_back(static_cast<Cost>(params_.via_cost)
                              * std::max(info.pitch, 1) * graph_.wire_unit);
  }
  die_ = block->getDieBox();
  const auto& gp = block->getGCellPatterns();
  tile_x0_ = gp[0].getStartCoord();
  tile_dx_ = std::max<frCoord>(1, gp[0].getSpacing());
  tiles_x_ = std::max(1, static_cast<int>(gp[0].getCount()));
  tile_y0_ = gp[1].getStartCoord();
  tile_dy_ = std::max<frCoord>(1, gp[1].getSpacing());
  tiles_y_ = std::max(1, static_cast<int>(gp[1].getCount()));
  graph_.tiles_x = tiles_x_;
  graph_.tiles_y = tiles_y_;
  graph_.finalize([this](br::Coord x) { return tileX(x); },
                  [this](br::Coord y) { return tileY(y); });
}

void BonnRouteDRImpl::buildRoutingSpace()
{
  frTechObject* tech = design_->getTech();
  const int num_z = graph_.numLayers();
  // Shape-grid layers: wiring layer z is 2z, the via layer above it 2z + 1.
  std::vector<br::LayerRules> rules;
  for (int z = 0; z < num_z; z++) {
    const LayerInfo& info = layers_[z];
    // Spacing and line-end rules (Sec. 3.1) from the drt tech (BrDrtRules).
    rules.push_back(br::drtWiringRules(info.layer, params_.lef58_rules));
    if (z + 1 == num_z) {
      continue;
    }
    // Cut spacing and the inter-layer via rule with the cut layer below
    // (Sec. 3.1, 3.2).
    rules.push_back(
        br::drtViaRules(tech->getLayer(info.fr + 1),
                        z > 0 ? tech->getLayer(layers_[z - 1].fr + 1) : nullptr,
                        info.cut_spacing,
                        info.horizontal,
                        params_.lef58_rules));
  }
  // Wire types (Sec. 3.2): the default rule, then the NDRs by their number
  // of nets; the most frequent ones become fast wire types (Sec. 3.6).
  std::vector<frNonDefaultRule*> ndrs;
  std::unordered_map<const frNonDefaultRule*, int> ndr_nets;
  for (const auto& ndr : tech->getNondefaultRules()) {
    ndrs.push_back(ndr.get());
    ndr_nets[ndr.get()] = 0;
  }
  int64_t all_nets = 0;
  for (const auto& net : design_->getTopBlock()->getNets()) {
    all_nets++;
    if (net->getNondefaultRule() != nullptr) {
      ndr_nets[net->getNondefaultRule()]++;
    }
  }
  std::ranges::stable_sort(ndrs, [&](const auto* a, const auto* b) {
    return ndr_nets[a] > ndr_nets[b];
  });
  // Shape classes carry the NDR index in 8 bits; spacing of later NDRs is
  // not modelled (their nets are not routed, see buildNets).
  constexpr size_t kMaxNdrs = 255;
  for (int z = 0; z < num_z; z++) {
    std::vector<br::Coord>& spacing = rules[br::wiringGridLayer(z)].ndr_spacing;
    for (size_t k = 0; k < ndrs.size() && k < kMaxNdrs; k++) {
      spacing.push_back(ndrs[k]->getSpacing(layers_[z].fr / 2 - 1));
    }
  }
  track_grid_layers_ = static_cast<int>(rules.size());
  const int num_fr = static_cast<int>(tech->getLayers().size());
  grid_of_fr_.assign(num_fr, -1);
  for (int z = 0; z < num_z; z++) {
    grid_of_fr_[layers_[z].fr] = br::wiringGridLayer(z);
    if (z + 1 < num_z) {
      grid_of_fr_[layers_[z].fr + 1] = br::viaGridLayer(z);
    }
  }
  // The pin layer and the cut directly below the lowest track layer (Sec.
  // 4.3 off-track pin access and its vias): further shape-grid layers, not
  // part of the fast grid.
  const frLayerNum bottom = layers_.front().fr;
  for (const frLayerNum fr : {bottom - 2, bottom - 1}) {
    if (fr < 0 || fr >= num_fr) {
      continue;
    }
    frLayer* layer = tech->getLayer(fr);
    br::LayerRules low;
    if (fr == bottom - 2 && layer->getType() == odb::dbTechLayerType::ROUTING) {
      low = br::drtWiringRules(layer, params_.lef58_rules);
    } else if (fr == bottom - 1
               && layer->getType() == odb::dbTechLayerType::CUT) {
      frCoord s = layer->hasCutSpacing() ? layer->getCutSpacingValue() : 0;
      if (s <= 0 && layer->getDefaultViaDef() != nullptr) {
        const frVia via(layer->getDefaultViaDef());
        s = via.getCutBBox().minDXDY();
      }
      low = br::drtViaRules(
          layer, nullptr, s, layers_.front().horizontal, params_.lef58_rules);
    } else {
      continue;
    }
    grid_of_fr_[fr] = static_cast<int>(rules.size());
    rules.push_back(low);
  }
  // Side rules (Lef58Rules.md): preferred wires carry no line-end sides and
  // corners when every wire type's via pads on the layer cover their ends.
  for (int z = 0; z < num_z; z++) {
    br::LayerRules& r = rules[br::wiringGridLayer(z)];
    if (!r.sideRules()) {
      continue;
    }
    bool covered = true;
    for (size_t k = 0; k <= std::min(ndrs.size(), kMaxNdrs); k++) {
      frNonDefaultRule* ndr = k == 0 ? nullptr : ndrs[k - 1];
      frCoord w = layers_[z].width;
      if (ndr != nullptr) {
        w = std::max(w, ndr->getWidth(layers_[z].fr / 2 - 1));
      }
      auto via_of = [&](const int vz) {
        const frViaDef* def = layers_[vz].up_via;
        if (ndr != nullptr
            && ndr->getPrefVia(layers_[vz].fr / 2 - 1) != nullptr) {
          def = ndr->getPrefVia(layers_[vz].fr / 2 - 1);
        }
        return def;
      };
      std::vector<br::Rect> pads;
      if (z + 1 < num_z) {
        pads.push_back(brRect(frVia(via_of(z)).getLayer1BBox()));
      }
      if (z > 0) {
        pads.push_back(brRect(frVia(via_of(z - 1)).getLayer2BBox()));
      }
      covered = covered && br::padsCoverWireEnd(w, pads);
    }
    r.wire_ends_covered = covered;
  }
  if (params_.lef58_rules) {
    for (int g = 0; g < static_cast<int>(rules.size()); g++) {
      const br::LayerRules& r = rules[g];
      if (!r.sideRules() && r.cut_classes.empty()) {
        continue;
      }
      std::string text;
      for (const br::SideRule& rule : r.side_rules) {
        static const char* kKinds[]
            = {"keepout", "keepout-corner", "eol", "end-to-end"};
        text += fmt::format(" {}(eol<{} fwd {} back {} side {})",
                            kKinds[static_cast<int>(rule.kind)],
                            r.eol_widths[rule.eol],
                            rule.forward,
                            rule.backward,
                            rule.side);
      }
      if (r.corner_spacing > 0) {
        text += fmt::format(" corner {}", r.corner_spacing);
      }
      if (r.sideRules()) {
        text += r.wire_ends_covered ? " wire-ends-covered" : " wire-ends-real";
      }
      if (!r.cut_classes.empty()) {
        text += fmt::format(" cut classes {} spacing", r.cut_classes.size());
        for (const br::Coord c : r.cut_class_spacing) {
          text += fmt::format(" {}", c);
        }
      }
      frLayerNum fr = -1;
      for (int l = 0; l < static_cast<int>(grid_of_fr_.size()); l++) {
        if (grid_of_fr_[l] == g) {
          fr = l;
        }
      }
      logger_->report("BonnRoute DR LEF58 rules {}:{}",
                      fr >= 0 ? tech->getLayer(fr)->getName() : "?",
                      text);
    }
  }
  static std::atomic<uint64_t> generations{0};
  class_generation_ = ++generations;
  shape_classes_.setLayers(rules);
  // Wire types (Sec. 3.2): default widths and vias, then the NDRs.
  auto geometry
      = [&](const std::string& name, frNonDefaultRule* ndr, const int index) {
          br::WireTypeGeometry g;
          g.name = name;
          g.ndr = index;
          std::vector<frCoord> widths;
          std::vector<const frViaDef*> vias;
          for (int z = 0; z < num_z; z++) {
            frCoord w = layers_[z].width;
            if (ndr != nullptr) {
              w = std::max(w, ndr->getWidth(layers_[z].fr / 2 - 1));
            }
            g.width.push_back(w);
            widths.push_back(w);
          }
          for (int z = 0; z + 1 < num_z; z++) {
            const frViaDef* def = layers_[z].up_via;
            if (ndr != nullptr
                && ndr->getPrefVia(layers_[z].fr / 2 - 1) != nullptr) {
              def = ndr->getPrefVia(layers_[z].fr / 2 - 1);
            }
            vias.push_back(def);
            const frVia via(def);
            g.via.push_back({true,
                             brRect(via.getLayer1BBox()),
                             brRect(via.getCutBBox()),
                             brRect(via.getLayer2BBox())});
          }
          type_widths_.push_back(std::move(widths));
          type_vias_.push_back(std::move(vias));
          return g;
        };
  wire_types_.clear();
  type_widths_.clear();
  type_vias_.clear();
  type_nets_.clear();
  ndr_type_.clear();
  wire_types_.push_back(
      br::makeWireType(geometry("default", nullptr, 0), shape_classes_));
  type_nets_.push_back(0);
  for (size_t k = 0; k < ndrs.size() && k < kMaxNdrs; k++) {
    const int index = static_cast<int>(k) + 1;
    wire_types_.push_back(br::makeWireType(
        geometry(ndrs[k]->getName(), ndrs[k], index), shape_classes_));
    type_nets_.push_back(ndr_nets[ndrs[k]]);
    ndr_type_[ndrs[k]] = index;
  }
  // Fast wire types: the default rule and the NDRs with at least
  // fast_ndr_permille / 1000 of the nets, most frequent first, up to
  // fast_wire_types.
  fast_types_ = 1;
  while (fast_types_ < static_cast<int>(wire_types_.size())
         && fast_types_ < params_.fast_wire_types && type_nets_[fast_types_] > 0
         && int64_t{type_nets_[fast_types_]} * 1000
                >= int64_t{params_.fast_ndr_permille} * all_nets
         && params_.route_ndr_nets) {
    fast_types_++;
  }
  // Shape grid cells (Sec. 3.3): the largest edge whose diagonal stays
  // below the smallest diff-net spacing, reduced to a divisor of the track
  // pitch when one is at least half as large, and anchored so that tracks
  // lie at cell centres; equal geometry on different tracks then has equal
  // configurations.
  const odb::Rect die = design_->getTopBlock()->getDieBox();
  std::vector<br::ShapeGridLayerGeometry> geometries;
  frCoord max_pitch = 0;
  for (const LayerInfo& info : layers_) {
    max_pitch = std::max(max_pitch, info.pitch);
  }
  int64_t need = 0;
  need_by_grid_layer_.assign(shape_classes_.numLayers(), 0);
  narrow_need_by_grid_layer_.assign(shape_classes_.numLayers(), 0);
  for (int g = 0; g < shape_classes_.numLayers(); g++) {
    const bool low = g >= track_grid_layers_;
    const int z = low ? 0 : g / 2;
    const bool via_layer = shape_classes_.layer(g).via_layer;
    const br::TrackLayer& tl = graph_.layers[z];
    const frCoord bound = br::maximalCellSize(shape_classes_, g);
    auto cell = [&](frCoord pitch) -> frCoord {
      if (bound <= 0) {
        return std::max<frCoord>(1, pitch / 4);
      }
      for (int k = 1; k <= 64 && pitch > 0; k++) {
        if (pitch % k == 0 && pitch / k <= bound) {
          return pitch / k >= bound / 2 ? pitch / k : bound;
        }
      }
      return bound;
    };
    const frCoord cross_pitch = layers_[z].pitch;
    const frCoord along_pitch
        = z + 1 < num_z ? layers_[z + 1].pitch
                        : (z > 0 ? layers_[z - 1].pitch : cross_pitch);
    br::ShapeGridLayerGeometry geom;
    geom.horizontal = shape_classes_.layer(g).horizontal;
    geom.cross_cell = cell(cross_pitch);
    geom.along_cell = cell(along_pitch);
    const frCoord margin = shape_classes_.ruleReach(g) + 4 * max_pitch;
    const bool h = geom.horizontal;
    const frCoord cross_lo = (h ? die.yMin() : die.xMin()) - margin;
    const frCoord cross_hi = (h ? die.yMax() : die.xMax()) + margin;
    const frCoord along_lo = (h ? die.xMin() : die.yMin()) - margin;
    const frCoord along_hi = (h ? die.xMax() : die.yMax()) + margin;
    auto origin = [](frCoord anchor, frCoord lo, frCoord size) {
      const frCoord start = anchor - size / 2;
      return static_cast<frCoord>(
          start - br::floorDivide(start - lo + size - 1, size) * size);
    };
    // Anchors: the track layer's tracks across, its positions along (a low
    // layer of the other direction swaps them).
    const bool same = geom.horizontal == tl.horizontal;
    const std::vector<br::Coord>& across = same ? tl.tracks : tl.positions;
    const std::vector<br::Coord>& along = same ? tl.positions : tl.tracks;
    geom.cross_origin = origin(
        across.empty() ? cross_lo : across.front(), cross_lo, geom.cross_cell);
    geom.along_origin = origin(
        along.empty() ? along_lo : along.front(), along_lo, geom.along_cell);
    geom.cross_cells = static_cast<int>(
        (int64_t{cross_hi} - geom.cross_origin) / geom.cross_cell + 1);
    geom.along_cells = static_cast<int>(
        (int64_t{along_hi} - geom.along_origin) / geom.along_cell + 1);
    geometries.push_back(geom);
    // Largest distance from a location at which an update or query of this
    // layer can read or write (model, interaction distance, one cell).
    br::Coord model = 0;
    auto extent = [&](const br::WireModel& m) {
      if (m.valid) {
        model = std::max({model,
                          std::abs(m.rect.xlo),
                          std::abs(m.rect.ylo),
                          std::abs(m.rect.xhi),
                          std::abs(m.rect.yhi)});
      }
    };
    for (const br::WireType& w : wire_types_) {
      if (low) {
        model = std::max(model, layers_[0].pitch);
      } else if (!via_layer) {
        extent(w.preferred[z]);
        if (z + 1 < num_z) {
          extent(w.via[z].bottom);
        }
        if (z > 0) {
          extent(w.via[z - 1].top);
        }
      } else {
        extent(w.via[z].cut);
      }
    }
    need_by_grid_layer_[g] = int64_t{shape_classes_.ruleReach(g)} + model
                             + std::max(geom.cross_cell, geom.along_cell);
    narrow_need_by_grid_layer_[g]
        = int64_t{shape_classes_.narrowRuleReach(g)} + model
          + std::max(geom.cross_cell, geom.along_cell);
    need = std::max(need, need_by_grid_layer_[g]);
  }
  shape_grid_.init(&shape_classes_,
                   geometries,
                   br::ChunkAxis{tile_x0_, tile_dx_, tiles_x_},
                   br::ChunkAxis{tile_y0_, tile_dy_, tiles_y_});
  checker_.init(&shape_grid_);
  // Sec. 3.6: the fast grid holds the most frequent wire types.
  grid_.init(&graph_, fast_types_);
  if (params_.fast_grid_dense) {
    // Dense layers bottom-up while their arrays fit the budget.
    const size_t budget
        = static_cast<size_t>(params_.fast_grid_memory_mb) * (size_t{1} << 20);
    size_t used = 0;
    std::string dense_layers;
    std::string run_layers;
    for (int z = 0; z < graph_.numLayers(); z++) {
      const size_t b = grid_.denseBytes(z);
      std::string& list = used + b <= budget ? dense_layers : run_layers;
      if (used + b <= budget) {
        grid_.setDense(z, true);
        used += b;
      }
      list += (list.empty() ? "" : " ") + std::to_string(z);
    }
    logger_->report(
        "BonnRoute DR fast grid dense: track layers [{}] dense ({:.1f} MB of "
        "{} MB), layers [{}] in runs.",
        dense_layers,
        used / 1e6,
        params_.fast_grid_memory_mb,
        run_layers);
  }
  fast_builder_.init(&graph_, &wire_types_, fast_types_, &checker_, &grid_);
  // Removal recomputations of a batch (flush) run their tile groups on the
  // router's threads; inside a parallel region (partition workers) serially.
  const int flush_threads = std::max(1, router_cfg_->MAX_THREADS);
  fast_builder_.setParallelFor(
      [flush_threads](const int count, const std::function<void(int)>& body) {
        if (omp_in_parallel()) {
          for (int k = 0; k < count; k++) {
            body(k);
          }
          return;
        }
#pragma omp parallel for num_threads(flush_threads) schedule(dynamic, 1)
        for (int k = 0; k < count; k++) {
          body(k);
        }
      });
  // A shape change writes up to need + one pitch beyond the shape and
  // reads up to 2 * need + one pitch (fast-grid recomputation); a query
  // reads up to need. netTileBox adds this many tiles beyond the largest
  // routing area, so threads of disjoint regions (Sec. 5.1) never touch
  // the same tile chunk.
  const int64_t tile = std::max<int64_t>(1, std::min(tile_dx_, tile_dy_));
  interaction_reach_ = need + max_pitch;
  halo_tiles_ = static_cast<int>(
      std::max<int64_t>(1, (2 * need + max_pitch + tile - 1) / tile));
  // Per net halos follow in buildPartitionHalos(), once tau is known.
  area_halo_tiles_.assign(num_z, halo_tiles_);
  access_halo_tiles_.assign(num_z, halo_tiles_);
  narrow_area_halo_tiles_.assign(num_z, halo_tiles_);
  narrow_access_halo_tiles_.assign(num_z, halo_tiles_);
  // Search label budget: a label count, search_label_mb MiB of 32-byte
  // labels (the vertex-search label size when the budget was introduced;
  // the count is kept so that searches stop at the same label).
  label_limit_ = static_cast<size_t>(std::max(0, params_.search_label_mb))
                 * (size_t{1} << 20) / 32;
  if (params_.layer_blocked_track_costs && !wire_types_.empty()) {
    std::vector<br::Coord> pitches(num_z);
    std::vector<bool> jogs_allowed(num_z);
    for (int z = 0; z < num_z; z++) {
      pitches[z] = std::max(layers_[z].pitch, 1);
      jogs_allowed[z] = graph_.layers[z].jogs;
    }
    const br::BlockedTrackCosts costs = br::computeBlockedTrackCosts(
        shape_classes_, wire_types_[0], pitches, jogs_allowed);
    for (int z = 0; z < num_z; z++) {
      graph_.layers[z].jog_factor = costs.jog_factor[z] * graph_.wire_unit;
      graph_.layers[z].jog_factor_low
          = params_.jog_factor_low > 0
                ? std::min(static_cast<Cost>(params_.jog_factor_low)
                               * graph_.wire_unit,
                           graph_.layers[z].jog_factor)
                : graph_.layers[z].jog_factor;
    }
    for (int z = 0; z + 1 < num_z; z++) {
      graph_.via_cost[z] = costs.via_cost[z] * graph_.wire_unit;
    }
    if (params_.verbose) {
      std::string summary;
      for (int z = 0; z + 1 < num_z; z++) {
        summary += fmt::format("{}{}->{}:via={}({:.1f}p,k={}/{},t={}/{})",
                               z == 0 ? "" : " ",
                               layers_[z].layer->getName(),
                               layers_[z + 1].layer->getName(),
                               costs.via_cost[z],
                               double(costs.via_cost[z]) / pitches[z],
                               costs.bridge_crossover_up[z],
                               costs.bridge_crossover_down[z],
                               costs.bridge_tracks_lower[z],
                               costs.bridge_tracks_upper[z]);
      }
      logger_->report("BonnRoute DR blocked-track costs: jog_factor={}x; {}",
                      costs.jog_factor.empty() ? 10 : costs.jog_factor[0],
                      summary);
    }
  }
}

void BonnRouteDRImpl::buildPartitionHalos()
{
  const int num_z = graph_.numLayers();
  const int64_t tile = std::max<int64_t>(1, std::min(tile_dx_, tile_dy_));
  auto tiles = [tile](const int64_t distance) {
    return static_cast<int>(
        std::max<int64_t>(1, (distance + tile - 1) / tile));
  };
  // Access paths start within this many pitches of the pin (catalogue
  // radius, stub jogs); dynamic generation looks two pitches farther and
  // collects obstacles one pitch plus 2 tau beyond its targets.
  const int64_t radius
      = std::max(params_.offtrack_radius, params_.max_access_jog);
  int64_t reach = 0;
  int64_t narrow_reach = 0;
  frCoord pitch = 0;
  int64_t tau = 0;
  for (int z = 0; z < num_z; z++) {
    // Grid layers of a net up to track layer z: wires up to z, vias up to
    // the one between z - 1 and z, whose cut projects into the cut layer
    // above z; the low layers hold pins and access vias.
    for (int g = 0; g < shape_classes_.numLayers(); g++) {
      if (g >= track_grid_layers_ || g <= 2 * z + 1) {
        reach = std::max(reach, need_by_grid_layer_[g]);
        // The narrow distance holds where the fast grid's models are narrow
        // (FastGridBuilder::modelReach); the low layers have no models.
        const bool narrow_models
            = g >= track_grid_layers_ || !fast_builder_.wideModels(g);
        narrow_reach = std::max(narrow_reach,
                                narrow_models ? narrow_need_by_grid_layer_[g]
                                              : need_by_grid_layer_[g]);
      }
    }
    // Pitches of the jog pairs and edges the updates recompute: layer z and
    // its positions, the tracks of layer z + 1.
    pitch = std::max(pitch, layers_[std::min(z + 1, num_z - 1)].pitch);
    pitch = std::max(pitch, layers_[z].pitch);
    tau = std::max<int64_t>(tau, z < static_cast<int>(tau_.size()) ? tau_[z] : 1);
    // A shape change writes up to reach + one pitch beyond the shape and
    // reads up to 2 * reach + one pitch; a query reads up to reach.
    area_halo_tiles_[z] = tiles(2 * reach + pitch);
    narrow_area_halo_tiles_[z] = tiles(2 * narrow_reach + pitch);
    // Around a pin. Its access paths, also the dynamically generated ones,
    // lie within (radius + 3) pitches + 2 tau of it (targets up to radius +
    // 2 pitches, paths inside the window one pitch + 2 tau beyond them) and
    // are committed and released like any shape: 2 * distance + pitch
    // beyond them. Dynamic generation collects obstacles up to the layer's
    // whole rule distance beyond that window (Legality::blockages).
    const int64_t paths = (radius + 3) * pitch + 2 * tau;
    access_halo_tiles_[z] = tiles(paths + 2 * reach + pitch);
    narrow_access_halo_tiles_[z]
        = tiles(std::max(paths + 2 * narrow_reach + pitch, paths + reach));
  }
}

void BonnRouteDRImpl::markWideNets()
{
  // Nets whose own shapes can be wide: nondefault wire types; pins and
  // reservations (the overlay of the net's own shapes reads up to
  // classReach() around a wide one); access path shapes, which a partition
  // thread commits and releases.
  const int threads = static_cast<int>(workers_.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 256)
  for (int k = 0; k < static_cast<int>(nets_.size()); k++) {
    nets_[k].wide_shapes = netHasWideShapes(nets_[k]);
  }
  wide_nets_marked_ = true;
}

bool BonnRouteDRImpl::netHasWideShapes(const NetData& net) const
{
  {
    bool wide = net.wire_type != 0;
    auto check = [&](const RShape& shape) {
      const int g = gridLayer(shape.layer);
      if (g < 0) {
        return;
      }
      wide = wide || shape_classes_.wide(shapeClass(shape, g));
      const int above = projectionLayer(g);
      if (above >= 0) {
        RShape projection = shape;
        projection.role = br::ShapeRole::kCutProjection;
        wide = wide || shape_classes_.wide(shapeClass(projection, above));
      }
    };
    for (const RShape& pin : net.pins) {
      check(pin);
    }
    for (const RShape& shape : net.input_reservation) {
      check(shape);
    }
    std::vector<RShape> shapes;
    for (const Term& term : net.terms) {
      for (const RShape& shape : term.reservation) {
        check(shape);
      }
      for (size_t o = 0; o < term.options.size() && !wide; o++) {
        accessShapes(term.options[o], shapes);
        for (const RShape& shape : shapes) {
          check(shape);
        }
      }
    }
    return wide;
  }
}

void BonnRouteDRImpl::rebuildFastGrid(const std::vector<uint8_t>* layers)
{
  // Whole tile rows per job: a tile's run lists are written by one thread.
  std::vector<std::array<int, 3>> jobs = fast_builder_.rebuildJobs();
  if (layers != nullptr) {
    std::erase_if(jobs, [layers](const std::array<int, 3>& job) {
      return job[0] < 0 || job[0] >= static_cast<int>(layers->size())
             || (*layers)[job[0]] == 0;
    });
  }
  if (jobs.empty()) {
    return;
  }
  const int threads = std::max(1, router_cfg_->MAX_THREADS);
  // Vertex data first; jog bits read both tracks of a pair.
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int k = 0; k < static_cast<int>(jobs.size()); k++) {
    fast_builder_.rebuildVertices(jobs[k][0], jobs[k][1], jobs[k][2]);
  }
  // Jog bits read the next tile row: compute all, then write.
  std::vector<std::vector<br::FastGridBuilder::JogBits>> bits(jobs.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int k = 0; k < static_cast<int>(jobs.size()); k++) {
    fast_builder_.computeJogBits(jobs[k][0], jobs[k][1], jobs[k][2], bits[k]);
  }
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int k = 0; k < static_cast<int>(jobs.size()); k++) {
    fast_builder_.writeJogBits(bits[k]);
  }
}

br::ClassId BonnRouteDRImpl::shapeClass(const RShape& shape,
                                    const int grid_layer) const
{
  br::ShapeRole role = shape.role;
  if (shape_classes_.layer(grid_layer).via_layer
      && role != br::ShapeRole::kCutProjection) {
    role = br::ShapeRole::kCut;
  }
  const br::ShapeClass c = shape_classes_.describe(
      grid_layer, brRect(shape.rect), role, shape.ndr);
  // Per-thread cache; class ids belong to one routing-space build.
  struct Cache
  {
    uint64_t generation = 0;
    std::unordered_map<br::ShapeClass, br::ClassId, br::ShapeClassHash> ids;
  };
  thread_local Cache cache;
  if (cache.generation != class_generation_) {
    cache.ids.clear();
    cache.generation = class_generation_;
  }
  const auto it = cache.ids.find(c);
  if (it != cache.ids.end()) {
    return it->second;
  }
  const br::ClassId id = shape_classes_.intern(c);
  cache.ids.emplace(c, id);
  return id;
}

void BonnRouteDRImpl::resetDeferredDirtyTiles()
{
  const size_t num_tiles = static_cast<size_t>(tiles_x_) * tiles_y_;
  const size_t words_per_layer = (num_tiles + 63) / 64;
  const size_t total = static_cast<size_t>(graph_.numLayers()) * words_per_layer;
  if (total > deferred_dirty_total_words_) {
    deferred_dirty_tiles_ = std::make_unique<std::atomic<uint64_t>[]>(total);
    deferred_dirty_total_words_ = total;
  }
  deferred_dirty_words_per_layer_ = words_per_layer;
  for (size_t i = 0; i < total; ++i) {
    deferred_dirty_tiles_[i].store(0, std::memory_order_relaxed);
  }
}

void BonnRouteDRImpl::markDeferredDirtyTiles(const int z,
                                             const br::Rect& rect,
                                             const int64_t need)
{
  if (z < 0 || z >= graph_.numLayers() || deferred_dirty_words_per_layer_ == 0) {
    return;
  }
  const int64_t xlo = static_cast<int64_t>(rect.xlo) - need;
  const int64_t xhi = static_cast<int64_t>(rect.xhi) + need;
  const int64_t ylo = static_cast<int64_t>(rect.ylo) - need;
  const int64_t yhi = static_cast<int64_t>(rect.yhi) + need;
  const auto clamp_coord = [](const int64_t c) -> frCoord {
    return static_cast<frCoord>(std::clamp<int64_t>(
        c,
        std::numeric_limits<frCoord>::min() / 2,
        std::numeric_limits<frCoord>::max() / 2));
  };
  const int tx0 = tileX(clamp_coord(xlo));
  const int tx1 = tileX(clamp_coord(xhi));
  const int ty0 = tileY(clamp_coord(ylo));
  const int ty1 = tileY(clamp_coord(yhi));
  const size_t base = static_cast<size_t>(z) * deferred_dirty_words_per_layer_;
  for (int ty = ty0; ty <= ty1; ++ty) {
    const size_t row_off = static_cast<size_t>(ty) * tiles_x_;
    for (int tx = tx0; tx <= tx1; ++tx) {
      const size_t bit = row_off + static_cast<size_t>(tx);
      deferred_dirty_tiles_[base + (bit >> 6)].fetch_or(
          uint64_t{1} << (bit & 63), std::memory_order_relaxed);
    }
  }
}

bool BonnRouteDRImpl::deferredTileDirty(const int z,
                                        const int tx,
                                        const int ty) const
{
  if (z < 0 || z >= graph_.numLayers() || deferred_dirty_words_per_layer_ == 0) {
    return true;
  }
  const size_t bit = static_cast<size_t>(ty) * tiles_x_ + static_cast<size_t>(tx);
  const size_t base = static_cast<size_t>(z) * deferred_dirty_words_per_layer_;
  return (deferred_dirty_tiles_[base + (bit >> 6)].load(
              std::memory_order_relaxed)
          & (uint64_t{1} << (bit & 63)))
         != 0;
}

bool BonnRouteDRImpl::usable(const size_t v,
                         const br::Kind kind,
                         const int net) const
{
  // The net's wire type (Sec. 3.2); its own shapes are ignored.
  const int type = net >= 0 ? nets_[net].wire_type : 0;
  if (type < fast_types_ && grid_.level(v, kind, type) == br::kLegal) {
    if (!fast_grid_deferred_) {
      return true;
    }
    int z, i, j;
    graph_.decode(v, z, i, j);
    const br::TrackLayer& tl = graph_.layers[z];
    const frCoord x = tl.horizontal ? tl.positions[j] : tl.tracks[i];
    const frCoord y = tl.horizontal ? tl.tracks[i] : tl.positions[j];
    const int tx = tileX(x);
    const int ty = tileY(y);
    bool dirty = deferredTileDirty(z, tx, ty);
    if (!dirty && kind == br::kWireEdge && j + 1 < tl.numPositions()) {
      const frCoord x2 = tl.horizontal ? tl.positions[j + 1] : tl.tracks[i];
      const frCoord y2 = tl.horizontal ? tl.tracks[i] : tl.positions[j + 1];
      dirty = deferredTileDirty(z, tileX(x2), tileY(y2));
    } else if (!dirty && kind == br::kJogEdge && i + 1 < tl.numTracks()) {
      const frCoord x2 = tl.horizontal ? tl.positions[j] : tl.tracks[i + 1];
      const frCoord y2 = tl.horizontal ? tl.tracks[i + 1] : tl.positions[j];
      dirty = deferredTileDirty(z, tileX(x2), tileY(y2));
    }
    if (!dirty) {
      return true;
    }
    return fast_builder_.exactLevel(z, i, j, type, kind, net) == br::kLegal;
  }
  int z, i, j;
  graph_.decode(v, z, i, j);
  return fast_builder_.exactLevel(z, i, j, type, kind, net) == br::kLegal;
}

void BonnRouteDRImpl::changeShape(const RShape& shape,
                              const br::ShapeType type,
                              const int owner,
                              const bool insert,
                              Worker* local,
                              br::FastGridBuilder::PendingRemovals* pending,
                              const bool update_fast_grid)
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return;
  }
  br::ShapeGridWriteCache& cache
      = local != nullptr ? local->cache : serial_cache_;
  const br::Rect r = brRect(shape.rect);
  auto apply = [&](const int layer, const br::ClassId cls) {
    const bool ok = insert
                        ? shape_grid_.insert(layer, r, cls, type, owner, cache)
                        : shape_grid_.remove(layer, r, cls, type, owner, cache);
    if (!ok) {
      inconsistent_updates_++;
    }
    // Sec. 5.1: the halo of a net without wide shapes covers narrow classes.
    if (local != nullptr && wide_nets_marked_ && owner >= 0
        && !nets_[owner].wide_shapes && shape_classes_.wide(cls)) {
      unexpected_wide_updates_++;
    }
    // Sec. 3.6: the fast grid follows every change of the shape grid of
    // the track layers and their cuts, incrementally.
    if (update_fast_grid && layer < track_grid_layers_) {
      if (insert && fast_grid_deferred_) {
        uint64_t mask = 0;
        const int64_t need = layer < static_cast<int>(need_by_grid_layer_.size())
                                 ? need_by_grid_layer_[layer]
                                 : interaction_reach_;
        if (layer % 2 == 0) {
          const int z = layer / 2;
          if (z < 64) {
            mask |= uint64_t{1} << z;
          }
          markDeferredDirtyTiles(z, r, need);
        } else {
          const int z = (layer - 1) / 2;
          if (z < 64) {
            mask |= uint64_t{1} << z;
          }
          markDeferredDirtyTiles(z, r, need);
          if (z > 0 && z - 1 < 64) {
            mask |= uint64_t{1} << (z - 1);
          }
          if (z > 0) {
            markDeferredDirtyTiles(z - 1, r, need);
          }
        }
        deferred_fast_layers_.fetch_or(mask, std::memory_order_relaxed);
      } else {
        const br::PlacedShape placed{r, cls, 3};
        const br::RipupLevel level = shape_grid_.level(type, owner);
        if (insert) {
          fast_builder_.shapeInserted(layer, placed, level);
        } else if (pending != nullptr) {
          fast_builder_.shapeRemoved(layer, placed, level, *pending);
        } else {
          fast_builder_.shapeRemoved(layer, placed, level);
        }
      }
    }
  };
  apply(g, shapeClass(shape, g));
  const int above = projectionLayer(g);
  if (above >= 0) {
    RShape projection = shape;
    projection.role = br::ShapeRole::kCutProjection;
    apply(above, shapeClass(projection, above));
  }
}

void BonnRouteDRImpl::ownShapes(
    const NetData& net,
    std::vector<br::FastGridBuilder::OwnShape>& out) const
{
  out.clear();
  auto add = [&](const RShape& shape, const br::ShapeType type) {
    const int g = gridLayer(shape.layer);
    if (g < 0 || g >= track_grid_layers_) {
      return;
    }
    const br::RipupLevel level = shape_grid_.level(type, net.id);
    out.push_back({g,
                   br::PlacedShape{brRect(shape.rect), shapeClass(shape, g), 3},
                   level});
    const int above = projectionLayer(g);
    if (above >= 0) {
      RShape projection = shape;
      projection.role = br::ShapeRole::kCutProjection;
      out.push_back({above,
                     br::PlacedShape{
                         brRect(shape.rect), shapeClass(projection, above), 3},
                     level});
    }
  };
  for (const RShape& pin : net.pins) {
    add(pin, br::ShapeType::kPin);
  }
  for (const Term& term : net.terms) {
    if (term.reservation_active) {
      for (const RShape& s : term.reservation) {
        add(s, br::ShapeType::kReservation);
      }
    }
  }
  if (net.input_reserved) {
    for (const RShape& s : net.input_reservation) {
      add(s, br::ShapeType::kReservation);
    }
  }
  // D1 S2: the shapes of the connections the net closed so far.
  if (net.partial) {
    for (const RShape& s : net.shapes) {
      add(s, routedType(s.role));
    }
  }
  // Incremental mode: kept input routing is a component of the net.
  if (net.input_present) {
    for (const RShape& s : net.input_shapes) {
      add(s, routedType(s.role));
    }
  }
}

void BonnRouteDRImpl::buildNets()
{
  nets_.clear();
  net_index_.clear();
  for (const auto& uptr : design_->getTopBlock()->getNets()) {
    frNet* net = uptr.get();
    NetData data;
    data.net = net;
    data.id = static_cast<int>(nets_.size());
    const auto type = net->getType();
    const size_t num_terms
        = net->getInstTerms().size() + net->getBTerms().size();
    // NDR nets: with their wire type (Sec. 3.2) if route_ndr_nets and the
    // NDR has a wire type.
    const auto ndr = ndr_type_.find(net->getNondefaultRule());
    const bool ndr_routable = params_.route_ndr_nets && ndr != ndr_type_.end();
    if (net->hasNDR() && ndr_routable) {
      data.wire_type = ndr->second;
    }
    data.skip = net->isSpecial() || net->isFake() || net->isFixed()
                || net->hasInitialRouting() || (net->hasNDR() && !ndr_routable)
                || type == odb::dbSigType::POWER
                || type == odb::dbSigType::GROUND || num_terms < 2
                || !net->hasGuides();
    odb::Rect box;
    box.mergeInit();
    for (const auto* it : net->getInstTerms()) {
      box.merge(it->getBBox());
    }
    for (const auto* bt : net->getBTerms()) {
      box.merge(bt->getBBox());
    }
    data.hpwl = box.isInverted() ? 0 : box.dx() + box.dy();
    net_index_[net] = data.id;
    nets_.push_back(std::move(data));
  }
}

void BonnRouteDRImpl::buildFixed()
{
  // Blockages and pins (Sec. 3.3 shape types); pins are owned by their net
  // and removed temporarily while it is connected (Sec. 4.4).
  utl::Timer timer;
  frRegionQuery* rq = design_->getRegionQuery();
  const odb::Rect die = design_->getTopBlock()->getDieBox();
  const int num_fr = static_cast<int>(z_of_fr_.size());
  const int threads = std::max(1, router_cfg_->MAX_THREADS);
  // The fixed shapes of each drt layer in region-query order, with their
  // owner net (-1: blockage).
  struct FixedShape
  {
    odb::Rect rect;
    int owner;
    const frBlockObject* obj = nullptr;
    br::ClassId cls = 0;
    br::ClassId projection_cls = 0;
  };
  std::vector<std::vector<FixedShape>> fixed(num_fr);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int fr = 0; fr < num_fr; fr++) {
    if (gridLayer(fr) < 0) {
      continue;
    }
    frRegionQuery::Objects<frBlockObject> result;
    rq->query(die, fr, result);
    fixed[fr].reserve(result.size());
    for (const auto& [rect, obj] : result) {
      frNet* owner_net = nullptr;
      if (obj->typeId() == frcInstTerm) {
        owner_net = static_cast<frInstTerm*>(obj)->getNet();
      } else if (obj->typeId() == frcBTerm) {
        owner_net = static_cast<frBTerm*>(obj)->getNet();
      }
      int owner = -1;
      if (owner_net != nullptr) {
        auto it = net_index_.find(owner_net);
        if (it != net_index_.end()) {
          owner = it->second;
        }
      }
      fixed[fr].push_back({rect, owner, obj});
    }
  }
  setup_phases_.fixed_query = timer.elapsed();
  // Shape classes in the order of the serial drt-layer loop (a shape, then
  // its cut projection), so that class ids are those of that loop.
  for (int fr = 0; fr < num_fr; fr++) {
    const int g = gridLayer(fr);
    if (g < 0) {
      continue;
    }
    const int above = projectionLayer(g);
    for (FixedShape& f : fixed[fr]) {
      RShape shape{static_cast<frLayerNum>(fr), f.rect};
      f.cls = shapeClass(shape, g);
      if (above >= 0) {
        shape.role = br::ShapeRole::kCutProjection;
        f.projection_cls = shapeClass(shape, above);
      }
    }
  }
  // Shape-grid layer g receives the shapes of its drt layer and the
  // projections of the cut layer below (changeShape), in the order of the
  // drt-layer loop: the cut below comes first. insertFixedShapes inserts
  // them in tile-row bands in parallel, with the result of that order.
  setup_phases_.fixed_classes = timer.elapsed() - setup_phases_.fixed_query;
  std::vector<std::vector<br::FixedShapeInsert>> inserts(
      shape_classes_.numLayers());
  for (int fr = 0; fr < num_fr; fr++) {
    const int g = gridLayer(fr);
    if (g < 0) {
      continue;
    }
    const int above = projectionLayer(g);
    for (const FixedShape& f : fixed[fr]) {
      const br::ShapeType type
          = f.owner >= 0 ? br::ShapeType::kPin : br::ShapeType::kBlockage;
      inserts[g].push_back({brRect(f.rect), f.cls, type, f.owner});
      if (above >= 0) {
        inserts[above].push_back(
            {brRect(f.rect), f.projection_cls, type, f.owner});
      }
    }
  }
  inconsistent_updates_ += br::insertFixedShapes(
      shape_grid_,
      inserts,
      br::ChunkAxis{tile_x0_, tile_dx_, tiles_x_},
      br::ChunkAxis{tile_y0_, tile_dy_, tiles_y_},
      2 * threads,
      [threads](const int count, const std::function<void(int)>& body) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (int k = 0; k < count; k++) {
          body(k);
        }
      });
  for (int fr = 0; fr < num_fr; fr++) {
    for (const FixedShape& f : fixed[fr]) {
      if (f.owner >= 0) {
        nets_[f.owner].pins.push_back({static_cast<frLayerNum>(fr), f.rect});
      }
      // Incremental mode: the fixed shapes of each instance.
      if (record_fixed_) {
        recordFixedShape(
            f.obj,
            {static_cast<frLayerNum>(fr), f.rect},
            f.owner >= 0 ? br::ShapeType::kPin : br::ShapeType::kBlockage,
            f.owner);
      }
    }
  }
  setup_phases_.fixed_insert = timer.elapsed();
  shape_grid_.freezeFixedWide();
  rebuildFastGrid();
  setup_phases_.fast_grid_rebuild
      = timer.elapsed() - setup_phases_.fixed_insert;
  shape_grid_.compact();
  grid_.compact();
  setup_phases_.compaction = timer.elapsed() - setup_phases_.fixed_insert
                             - setup_phases_.fast_grid_rebuild;
}

bool BonnRouteDRImpl::treeConflicts(const RTree<int>& tree,
                                const RShape& shape,
                                const int net) const
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return false;
  }
  // The pairwise rule of the shape grid on preferred-direction wires.
  const br::Rect r = brRect(shape.rect);
  const br::ClassId cls = shapeClass(shape, g);
  const br::Coord reach = shape_classes_.reach(g);
  odb::Rect query = shape.rect;
  query.bloat(reach, query);
  for (auto it = tree.qbegin(bgi::intersects(query)); it != tree.qend(); ++it) {
    if (it->second == net && net >= 0) {
      continue;
    }
    const br::Rect o = brRect(it->first);
    const br::ClassId other = shapeClass(
        RShape{shape.layer, it->first, br::ShapeRole::kPreferredWire}, g);
    if (br::shapesViolate(shape_classes_,
                          br::PlacedShape{r, cls, 3},
                          br::PlacedShape{o, other, 3})) {
      return true;
    }
  }
  return false;
}

bool BonnRouteDRImpl::shapeConflicts(const RShape& shape,
                                 const int net,
                                 const Worker* worker) const
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return false;
  }
  // Sec. 3.4 / 4.4: everything but the net's own shapes.
  (void) worker;
  const br::Rect r = brRect(shape.rect);
  if (checker_.shapeLevel(g, r, shapeClass(shape, g), 3, net) != br::kLegal) {
    return true;
  }
  const int above = projectionLayer(g);
  if (above >= 0) {
    RShape projection = shape;
    projection.role = br::ShapeRole::kCutProjection;
    return checker_.shapeLevel(above, r, shapeClass(projection, above), 3, net)
           != br::kLegal;
  }
  return false;
}

BonnRouteDRImpl::RShape BonnRouteDRImpl::wireShape(const OutWire& wire) const
{
  // Sec. 3.2: the stick figure plus the wire model of wire type 0.
  const int z = z_of_fr_[wire.layer];
  const bool horizontal = wire.begin.y() == wire.end.y();
  if (z < 0) {
    // A layer below the track graph (pin access): the layer's width.
    const frCoord w = design_->getTech()->getLayer(wire.layer)->getWidth();
    const frCoord half = w / 2;
    return {wire.layer,
            odb::Rect(std::min(wire.begin.x(), wire.end.x()) - half,
                      std::min(wire.begin.y(), wire.end.y()) - half,
                      std::max(wire.begin.x(), wire.end.x()) + w - half,
                      std::max(wire.begin.y(), wire.end.y()) + w - half),
            br::ShapeRole::kFixed};
  }
  const bool preferred
      = wire.begin == wire.end || horizontal == layers_[z].horizontal;
  const br::WireType& type = wire_types_[wire.wire_type];
  const br::Rect& m
      = (preferred ? type.preferred[z] : type.non_preferred[z]).rect;
  odb::Rect r(std::min(wire.begin.x(), wire.end.x()) + m.xlo,
              std::min(wire.begin.y(), wire.end.y()) + m.ylo,
              std::max(wire.begin.x(), wire.end.x()) + m.xhi,
              std::max(wire.begin.y(), wire.end.y()) + m.yhi);
  br::ShapeRole role = preferred ? br::ShapeRole::kPreferredWire
                                 : br::ShapeRole::kNonPreferredWire;
  if (wire.patch && preferred
      && shape_classes_.layer(br::wiringGridLayer(z)).sideRules()) {
    // Side rules: a patch ends where no via pad covers its end; its ends
    // and corners are real (Lef58Rules.md).
    role = br::ShapeRole::kRealWire;
  }
  return {wire.layer, r, role, wire.wire_type};
}

void BonnRouteDRImpl::viaShapes(const OutVia& via,
                            std::vector<RShape>& shapes) const
{
  frVia v(via.def, via.point);
  shapes.push_back({via.def->getLayer1Num(),
                    v.getLayer1BBox(),
                    br::ShapeRole::kViaPad,
                    via.wire_type});
  const auto& cut_figs = via.def->getCutFigs();
  if (cut_figs.size() <= 1) {
    shapes.push_back(
        {via.def->getCutLayerNum(), v.getCutBBox(), br::ShapeRole::kCut});
  } else {
    const odb::dbTransform xform(via.point);
    for (const auto& fig : cut_figs) {
      odb::Rect r = fig->getBBox();
      xform.apply(r);
      shapes.push_back({via.def->getCutLayerNum(), r, br::ShapeRole::kCut});
    }
  }
  shapes.push_back({via.def->getLayer2Num(),
                    v.getLayer2BBox(),
                    br::ShapeRole::kViaPad,
                    via.wire_type});
}

void BonnRouteDRImpl::shapesOf(const NetData& net,
                           std::vector<RShape>& shapes) const
{
  shapes.clear();
  for (const OutWire& w : net.wires) {
    shapes.push_back(wireShape(w));
  }
  for (const OutVia& v : net.vias) {
    viaShapes(v, shapes);
  }
}

void BonnRouteDRImpl::applyCriticalRipupLevels()
{
  if (params_.critical_ripup_level <= 1 || !params_.critical_nets
      || nets_.empty()) {
    return;
  }
  bool any = false;
  for (const NetData& net : nets_) {
    if (!net.dead && net.net != nullptr
        && (net.net->isClock() || net.wire_type != 0)) {
      any = true;
      break;
    }
  }
  if (!any) {
    return;
  }
  shape_grid_.setNetRipupLevel(static_cast<int32_t>(nets_.size()) - 1, 1);
  for (const NetData& net : nets_) {
    if (!net.dead && net.net != nullptr
        && (net.net->isClock() || net.wire_type != 0)) {
      shape_grid_.setNetRipupLevel(
          net.id, static_cast<br::RipupLevel>(params_.critical_ripup_level));
    }
  }
}

}  // namespace drt
