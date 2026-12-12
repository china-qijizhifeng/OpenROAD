// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "br/BrAccessFootprint.h"
#include "br/BrBusyThreads.h"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrOrderedBoxSchedule.h"
#include "br/BrPartialRipup.h"
#include "db/obj/frNet.h"
#include "db/tech/frViaDef.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

void BonnRouteDRImpl::ripupNet(NetData& net, Worker* local)
{
  // One exact fast-grid recomputation for all shapes of the net.
  br::FastGridBuilder::PendingRemovals pending;
  for (const RShape& s : net.shapes) {
    changeShape(s, routedType(s.role), net.id, false, local, &pending);
  }
  // Incremental mode: input routing is ripped up with the net.
  if (net.input_present) {
    setInputShapes(net, false, &pending);
    net.input_removed = true;
  }
  fast_builder_.flush(pending);
  net.shapes.clear();
  net.wires.clear();
  net.vias.clear();
  net.routed = false;
  net.partial = false;
  net.partial_state = PartialState{};
}

void BonnRouteDRImpl::componentTrackVertices(const NetData& net,
                                         const br::PartialComponent& comp,
                                         std::vector<size_t>& out) const
{
  out.clear();
  std::unordered_set<size_t> seen;
  auto add_vertex = [&](const size_t v) {
    if (seen.insert(v).second) {
      out.push_back(v);
    }
  };
  auto add_point = [&](const frLayerNum layer, const odb::Point& p) {
    if (layer < 0 || layer >= static_cast<int>(z_of_fr_.size())) {
      return;
    }
    const int z = z_of_fr_[layer];
    if (z < 0) {
      return;
    }
    const br::TrackLayer& lg = graph_.layers[z];
    const br::Coord cross = lg.horizontal ? p.y() : p.x();
    const br::Coord along = lg.horizontal ? p.x() : p.y();
    const auto ti = std::ranges::lower_bound(lg.tracks, cross);
    if (ti == lg.tracks.end() || *ti != cross) {
      return;
    }
    const auto pj = std::ranges::lower_bound(lg.positions, along);
    if (pj == lg.positions.end() || *pj != along) {
      return;
    }
    add_vertex(graph_.vertex(z,
                             static_cast<int>(ti - lg.tracks.begin()),
                             static_cast<int>(pj - lg.positions.begin())));
  };

  for (const int wi : comp.wires) {
    const OutWire& w = net.wires[wi];
    if (w.patch || w.layer < 0
        || w.layer >= static_cast<int>(z_of_fr_.size())) {
      continue;
    }
    const int z = z_of_fr_[w.layer];
    if (z < 0) {
      continue;
    }
    const br::TrackLayer& lg = graph_.layers[z];
    const bool horiz = w.begin.y() == w.end.y();
    const bool vert = w.begin.x() == w.end.x();
    if (!horiz && !vert) {
      continue;
    }
    if ((horiz && lg.horizontal) || (vert && !lg.horizontal)) {
      const br::Coord cross = lg.horizontal ? w.begin.y() : w.begin.x();
      const br::Coord lo = lg.horizontal ? std::min(w.begin.x(), w.end.x())
                                         : std::min(w.begin.y(), w.end.y());
      const br::Coord hi = lg.horizontal ? std::max(w.begin.x(), w.end.x())
                                         : std::max(w.begin.y(), w.end.y());
      const auto ti = std::ranges::lower_bound(lg.tracks, cross);
      if (ti == lg.tracks.end() || *ti != cross) {
        continue;
      }
      const int i = static_cast<int>(ti - lg.tracks.begin());
      auto pj = std::ranges::lower_bound(lg.positions, lo);
      for (; pj != lg.positions.end() && *pj <= hi; ++pj) {
        add_vertex(
            graph_.vertex(z, i, static_cast<int>(pj - lg.positions.begin())));
      }
    } else {
      const br::Coord along = lg.horizontal ? w.begin.x() : w.begin.y();
      const br::Coord lo = lg.horizontal ? std::min(w.begin.y(), w.end.y())
                                         : std::min(w.begin.x(), w.end.x());
      const br::Coord hi = lg.horizontal ? std::max(w.begin.y(), w.end.y())
                                         : std::max(w.begin.x(), w.end.x());
      const auto pj = std::ranges::lower_bound(lg.positions, along);
      if (pj == lg.positions.end() || *pj != along) {
        continue;
      }
      const int j = static_cast<int>(pj - lg.positions.begin());
      auto ti = std::ranges::lower_bound(lg.tracks, lo);
      for (; ti != lg.tracks.end() && *ti <= hi; ++ti) {
        add_vertex(
            graph_.vertex(z, static_cast<int>(ti - lg.tracks.begin()), j));
      }
    }
  }
  for (const int vi : comp.vias) {
    const OutVia& v = net.vias[vi];
    add_point(v.def->getLayer1Num(), v.point);
    add_point(v.def->getLayer2Num(), v.point);
  }
}

bool BonnRouteDRImpl::partialRipupVictim(
    NetData& victim,
    const std::vector<RShape>& aggressor_shapes,
    Worker* local,
    RipupState& state)
{
  if (!victim.routed || victim.input_present || victim.partial
      || victim.terms.size() < 2 || aggressor_shapes.empty()) {
    return false;
  }
  // Prepare aggressor shapes by grid layer (including cut projections) for
  // exact pairwise violation checks against individual victim wires/vias.
  struct AggPlaced
  {
    int grid_layer;
    br::PlacedShape placed;
    odb::Rect bloated;
  };
  std::vector<AggPlaced> agg;
  agg.reserve(aggressor_shapes.size() * 2);
  odb::Rect agg_bbox;
  agg_bbox.mergeInit();
  auto add_agg = [&](const RShape& s, const int g) {
    const br::Coord reach = shape_classes_.reach(g);
    const br::ClassId cls = shapeClass(s, g);
    odb::Rect b = s.rect;
    b.bloat(static_cast<int>(reach), b);
    agg.push_back({g, br::PlacedShape{brRect(s.rect), cls, 3}, b});
    agg_bbox.merge(b);
  };
  for (const RShape& s : aggressor_shapes) {
    const int g = gridLayer(s.layer);
    if (g < 0) {
      continue;
    }
    add_agg(s, g);
    const int above = projectionLayer(g);
    if (above >= 0) {
      RShape proj = s;
      proj.role = br::ShapeRole::kCutProjection;
      add_agg(proj, above);
    }
  }
  if (agg.empty() || agg_bbox.isInverted()) {
    return false;
  }
  auto shape_conflicts_agg = [&](const RShape& s) {
    if (!agg_bbox.intersects(s.rect)) {
      return false;
    }
    auto check_layer = [&](const RShape& sh, const int g) {
      const br::PlacedShape placed{brRect(sh.rect), shapeClass(sh, g), 3};
      for (const AggPlaced& a : agg) {
        if (a.grid_layer == g && a.bloated.intersects(sh.rect)
            && br::shapesViolate(shape_classes_, placed, a.placed)) {
          return true;
        }
      }
      return false;
    };
    const int g = gridLayer(s.layer);
    if (g < 0) {
      return false;
    }
    if (check_layer(s, g)) {
      return true;
    }
    const int above = projectionLayer(g);
    if (above >= 0) {
      RShape proj = s;
      proj.role = br::ShapeRole::kCutProjection;
      if (check_layer(proj, above)) {
        return true;
      }
    }
    return false;
  };

  std::vector<br::PartialWire> pwires;
  pwires.reserve(victim.wires.size());
  for (const OutWire& w : victim.wires) {
    const bool hit = shape_conflicts_agg(wireShape(w));
    pwires.push_back({w.layer,
                      w.begin.x(),
                      w.begin.y(),
                      w.end.x(),
                      w.end.y(),
                      w.patch,
                      hit});
  }
  std::vector<br::PartialVia> pvias;
  pvias.reserve(victim.vias.size());
  std::vector<RShape> vshapes;
  for (const OutVia& v : victim.vias) {
    vshapes.clear();
    viaShapes(v, vshapes);
    bool hit = false;
    for (const RShape& s : vshapes) {
      if (shape_conflicts_agg(s)) {
        hit = true;
        break;
      }
    }
    pvias.push_back({v.def->getLayer1Num(),
                     v.def->getLayer2Num(),
                     v.point.x(),
                     v.point.y(),
                     hit});
  }
  std::vector<br::PartialTerm> pterms;
  pterms.reserve(victim.terms.size());
  for (const Term& term : victim.terms) {
    if (term.chosen < 0
        || term.chosen >= static_cast<int>(term.options.size())) {
      return false;
    }
    const AccessOption& opt = term.options[term.chosen];
    if (!opt.route.empty()) {
      pterms.push_back({opt.route.front().layer,
                        opt.route.front().p.x,
                        opt.route.front().p.y,
                        true});
    } else if (opt.planar) {
      pterms.push_back({opt.ap_layer, opt.ap.x(), opt.ap.y(), true});
    } else if (!opt.vias.empty()) {
      pterms.push_back({opt.vias.front().def->getLayer1Num(),
                        opt.vias.front().point.x(),
                        opt.vias.front().point.y(),
                        true});
    } else {
      return false;
    }
  }

  const br::PartialRipupResult res
      = br::computePartialRipup(pwires, pvias, pterms);
  if (!res.usable) {
    return false;
  }

  // If reconnection is needed, every surviving multi-terminal component must
  // expose at least one on-track vertex for the reconnection search.
  std::vector<std::vector<size_t>> comp_vertices;
  if (!res.still_connected) {
    comp_vertices.resize(res.components.size());
    for (size_t c = 0; c < res.components.size(); c++) {
      componentTrackVertices(victim, res.components[c], comp_vertices[c]);
      if (comp_vertices[c].empty()) {
        return false;
      }
    }
  }

  // Remove only the removed wires and vias from the routing space (the
  // surviving shapes stay untouched in shape_grid_ and grid_).
  br::FastGridBuilder::PendingRemovals pending;
  int64_t removed_shapes = 0;
  std::vector<OutWire> kept_wires;
  std::vector<OutVia> kept_vias;
  kept_wires.reserve(victim.wires.size());
  kept_vias.reserve(victim.vias.size());
  for (size_t i = 0; i < victim.wires.size(); i++) {
    if (res.keep_wire[i]) {
      kept_wires.push_back(victim.wires[i]);
    } else {
      const RShape s = wireShape(victim.wires[i]);
      changeShape(s, routedType(s.role), victim.id, false, local, &pending);
      removed_shapes++;
    }
  }
  for (size_t j = 0; j < victim.vias.size(); j++) {
    if (res.keep_via[j]) {
      kept_vias.push_back(victim.vias[j]);
    } else {
      vshapes.clear();
      viaShapes(victim.vias[j], vshapes);
      for (const RShape& s : vshapes) {
        changeShape(s, routedType(s.role), victim.id, false, local, &pending);
        removed_shapes++;
      }
    }
  }
  fast_builder_.flush(pending);

  state.partial_victims++;
  state.partial_shapes_removed += removed_shapes;

  if (res.still_connected) {
    victim.wires = std::move(kept_wires);
    victim.vias = std::move(kept_vias);
    shapesOf(victim, victim.shapes);
    state.partial_shapes_kept += static_cast<int64_t>(victim.shapes.size());
    state.partial_no_reconnect++;
    victim.routed = true;
    victim.partial = false;
    victim.partial_state = PartialState{};
    return true;
  }

  // Populate PartialState for multi-component reconnection.
  PartialState partial;
  partial.valid = true;
  partial.net = victim.id;
  partial.connected.assign(victim.terms.size(), 0);
  partial.consumed.assign(victim.terms.size(), 0);
  partial.chosen.assign(victim.terms.size(), -1);
  for (const int t : res.components[0].terms) {
    partial.connected[t] = 1;
    partial.consumed[t] = 1;
    partial.chosen[t] = victim.terms[t].chosen;
  }
  partial.joined = static_cast<int>(res.components[0].terms.size());
  partial.tree = std::move(comp_vertices[0]);
  for (size_t c = 1; c < res.components.size(); c++) {
    for (const int t : res.components[c].terms) {
      partial.consumed[t] = 1;
      partial.chosen[t] = victim.terms[t].chosen;
    }
    partial.extra_components.push_back(std::move(comp_vertices[c]));
    partial.extra_component_terms.push_back(res.components[c].terms);
  }
  partial.wires = std::move(kept_wires);
  partial.vias = std::move(kept_vias);

  victim.wires = partial.wires;
  victim.vias = partial.vias;
  shapesOf(victim, victim.shapes);
  state.partial_shapes_kept += static_cast<int64_t>(victim.shapes.size());
  victim.wires.clear();
  victim.vias.clear();
  victim.pin_points.clear();
  victim.routed = false;
  victim.partial = true;
  victim.partial_state = std::move(partial);
  return true;
}

void BonnRouteDRImpl::collectVictims(const NetData& net,
                                 std::vector<int>& victims) const
{
  // Sec. 3.4: "the distance rule checking module can report nets whose
  // (partial) removal increases the set of allowed wire or via models";
  // Sec. 4.2 / 4.4: those nets are ripped up.
  std::vector<RShape> shapes;
  shapesOf(net, shapes);
  std::unordered_set<int> found;
  std::vector<br::BlockingNet> nets;
  auto report = [&](const RShape& shape, const int g) {
    checker_.shapeLevel(
        g, brRect(shape.rect), shapeClass(shape, g), 3, net.id, &nets);
    for (const br::BlockingNet& b : nets) {
      if (b.net != net.id && b.net >= 0) {
        found.insert(b.net);
      }
    }
  };
  for (const RShape& shape : shapes) {
    const int g = gridLayer(shape.layer);
    if (g < 0) {
      continue;
    }
    report(shape, g);
    const int above = projectionLayer(g);
    if (above >= 0) {
      RShape projection = shape;
      projection.role = br::ShapeRole::kCutProjection;
      report(projection, above);
    }
  }
  victims.assign(found.begin(), found.end());
  std::ranges::sort(victims);
}

BonnRouteDRImpl::SavedRouting BonnRouteDRImpl::saveRouting(const NetData& net) const
{
  SavedRouting saved;
  saved.net = net.id;
  saved.was_routed = net.routed;
  saved.wires = net.wires;
  saved.vias = net.vias;
  saved.pin_points = net.pin_points;
  saved.input_reserved = net.input_reserved;
  saved.input_present = net.input_present;
  for (const Term& term : net.terms) {
    saved.chosen.push_back(term.chosen);
    saved.reserved.push_back(term.reservation_active);
    if (params_.ripup_regenerate_access) {
      saved.option_counts.push_back(term.options.size());
    }
  }
  saved.was_partial = net.partial;
  saved.partial_state = net.partial_state;
  return saved;
}

void BonnRouteDRImpl::restoreRouting(const SavedRouting& saved, Worker* local)
{
  NetData& net = nets_[saved.net];
  if (net.routed || net.partial) {
    ripupNet(net, local);
  }
  net.wires = saved.wires;
  net.vias = saved.vias;
  net.pin_points = saved.pin_points;
  for (size_t t = 0; t < net.terms.size(); t++) {
    if (t < saved.option_counts.size()
        && saved.option_counts[t] < net.terms[t].options.size()) {
      net.terms[t].options.resize(saved.option_counts[t]);
    }
    net.terms[t].chosen = saved.chosen[t];
    setReservation(net.terms[t], net.id, saved.reserved[t] != 0, local);
  }
  setInputReservation(net, saved.input_reserved, local);
  if (saved.input_present && !net.input_present) {
    setInputShapes(net, true);
  }
  if (saved.was_routed) {
    commitNet(net, local);
  } else {
    net.wires.clear();
    net.vias.clear();
    if (saved.was_partial) {
      commitPartial(net, saved.partial_state, local);
    }
  }
}

bool BonnRouteDRImpl::ripupSequence(const int id,
                                const int depth,
                                const int dilation,
                                std::vector<SavedRouting>& journal,
                                const bool try_plain,
                                Worker& worker,
                                RipupState& state,
                                const br::TileBox* resident,
                                RipupCandidate* candidate)
{
  NetData& net = nets_[id];
  Worker* local = resident != nullptr ? &worker : nullptr;
  journal.push_back(saveRouting(net));
  if (try_plain) {
    const double start = omp_get_wtime();
    const bool ok = connect(net, false, worker, dilation);
    state.plain_seconds += omp_get_wtime() - start;
    state.plain_connects++;
    if (ok) {
      commitNet(net, local);
      setReservations(net, false, local);
      return true;
    }
  }
  if (depth >= params_.ripup_depth + std::min(2, worker.conflict_pass)) {
    state.outcome = kRipupDepth;
    state.outcome_depth = depth;
    return false;
  }
  const double start = omp_get_wtime();
  bool found;
  if (candidate != nullptr) {
    net = std::move(*candidate->net);
    found = candidate->found;
    for (const size_t vertex : candidate->history) {
      grid_.bumpHistory(vertex);
    }
    state.mode_seconds += candidate->seconds;
  } else {
    found = connect(net, true, worker, dilation);
    state.mode_seconds += omp_get_wtime() - start;
  }
  state.mode_connects++;
  if (!found) {
    state.outcome = kRipupNoPath;
    state.outcome_depth = depth;
    return false;
  }
  std::vector<int> victims;
  collectVictims(net, victims);
  for (const int victim : victims) {
    if (worker.conflict_pass > 1
        && std::ranges::any_of(journal, [victim](const auto& saved) {
             return saved.net == victim;
           })) {
      state.outcome = kRipupVictimFailed;
      state.outcome_depth = depth;
      return false;
    }
    if (nets_[victim].ripups >= params_.max_ripups + worker.conflict_pass) {
      state.outcome = kRipupVictimLimit;
      state.outcome_depth = depth;
      return false;
    }
    // Sec. 3.3: shapes above the pass's level stay (an access path or a
    // post-processing shape of the new route can meet them).
    if (shape_grid_.netRipupLevel(victim) > worker.max_ripup_level) {
      state.outcome = kRipupVictimLevel;
      state.outcome_depth = depth;
      state.victim_level_failures++;
      return false;
    }
    // Sec. 5.1: a region's sequence changes routing only inside the region.
    if (resident != nullptr
        && !resident->contains(
            netAreaTileBox(nets_[victim], params_.retry_dilation))) {
      state.outcome = kRipupVictimOutside;
      state.outcome_depth = depth;
      state.victim_outside_failures++;
      return false;
    }
    if (!prepareVictim(victim)) {
      state.outcome = kRipupVictimFailed;
      state.outcome_depth = depth;
      return false;
    }
  }
  // Remove the victims (partially when partial_ripup is enabled and a
  // multi-terminal subgraph survives), add the new route, then reconnect the
  // victims, again possibly with rip-up (Sec. 4.4).
  std::vector<RShape> aggressor_shapes;
  if (params_.partial_ripup > 0 && !victims.empty()) {
    shapesOf(net, aggressor_shapes);
  }
  for (const int victim : victims) {
    journal.push_back(saveRouting(nets_[victim]));
    const bool partial_done
        = params_.partial_ripup > 0
          && partialRipupVictim(nets_[victim], aggressor_shapes, local, state);
    if (!partial_done) {
      ripupNet(nets_[victim], local);
    }
    nets_[victim].ripups++;
    state.events++;
    state.victims_by_level[shape_grid_.netRipupLevel(victim)]++;
  }
  commitNet(net, local);
  setReservations(net, false, local);
  // A victim often tries to displace the connection we just completed.
  // Reserve that path until its dependents are reconnected. Remove the
  // temporary reservations before the journal can be replayed.
  const bool protect = worker.conflict_pass > 1 && !victims.empty();
  if (protect) {
    for (const auto& shape : net.shapes) {
      changeShape(shape, br::ShapeType::kReservation, id, true, local);
    }
  }
  bool completed = true;
  for (const int victim : victims) {
    if (!nets_[victim].routed) {
      const size_t mark = journal.size();
      const bool was_partial = nets_[victim].partial;
      bool ok = ripupSequence(
          victim, depth + 1, dilation, journal, true, worker, state, resident);
      const bool no_direct_path
          = state.outcome == kRipupNoPath && state.outcome_depth == depth + 1;
      const bool retry_nested
          = (params_.partial_fallback_all || worker.conflict_pass > 0)
            && (state.outcome == kRipupNoPath || state.outcome == kRipupDepth
                || state.outcome == kRipupVictimLimit
                || state.outcome == kRipupVictimFailed);
      if (!ok && was_partial && params_.partial_ripup >= 2
          && !worker.area_deferred && (no_direct_path || retry_nested)) {
        // Roll back the partial attempt before trying a full victim tear-down.
        while (journal.size() > mark) {
          restoreRouting(journal.back(), local);
          journal.pop_back();
        }
        ripupNet(nets_[victim], local);
        state.partial_fallbacks++;
        ok = ripupSequence(victim,
                           depth + 1,
                           dilation,
                           journal,
                           true,
                           worker,
                           state,
                           resident);
      }
      if (!ok) {
        completed = false;
        break;
      }
    }
  }
  if (protect) {
    br::FastGridBuilder::PendingRemovals removals;
    for (const auto& shape : net.shapes) {
      changeShape(
          shape, br::ShapeType::kReservation, id, false, local, &removals);
    }
    fast_builder_.flush(removals);
  }
  return completed;
}

bool BonnRouteDRImpl::regionRipup(NetData& net,
                              Worker& worker,
                              const br::TileBox& region,
                              const int64_t region_settled_start)
{
  RipupState& state = worker.ripup;
  // Budget from this region's own work only (deterministic).
  const int64_t own
      = worker.settled - region_settled_start - worker.region_ripup_settled;
  if (worker.region_ripup_settled * 100 >= own * params_.region_ripup_effort) {
    state.budget_skips++;
    return false;
  }
  const int64_t settled_before = worker.settled;
  const br::RipupLevel level = worker.max_ripup_level;
  worker.max_ripup_level
      = static_cast<br::RipupLevel>(params_.first_pass_ripup_level);
  // The sequence may change routing anywhere in the region.
  worker.footprint.widen(region);
  std::vector<SavedRouting> journal;
  state.outcome = kRipupNotStarted;
  state.outcome_depth = 0;
  state.sequences++;
  const bool ok
      = ripupSequence(net.id, 0, 0, journal, false, worker, state, &region);
  if (ok) {
    state.routed++;
  } else {
    // Sec. 4.4: a failed sequence restores the original situation.
    for (auto it = journal.rbegin(); it != journal.rend(); ++it) {
      restoreRouting(*it, &worker);
    }
    state.rollbacks++;
  }
  worker.max_ripup_level = level;
  worker.area_deferred = false;
  worker.region_ripup_settled += worker.settled - settled_before;
  state.settled += worker.settled - settled_before;
  return ok;
}


void BonnRouteDRImpl::routeRipupQueue(const std::vector<int>& failed,
                                  const int64_t settled_budget)
{
  std::vector<int> queue = failed;
  Worker& worker = workers_.front();
  // Vertices settled by the serial loop's own sequences.
  int64_t serial_settled = 0;
  std::optional<RipupBatch> batch;
  if (params_.speculative_ripup > 0 && params_.ripup_depth > 0
      && !incremental_active_ && !params_.ripup_boxes
      && params_.ripup_partitions == 0) {
    batch.emplace();
    batch->net_versions.resize(nets_.size(), 0);
  }
  for (int pass = 0; pass < params_.ripup_passes && !queue.empty(); pass++) {
    // Incremental calls prepare victims and move input routing serially.
    if (params_.ripup_boxes && !incremental_active_) {
      routeRipupBoxes(queue, pass, settled_budget, serial_settled);
      continue;
    }
    // Region-parallel rounds first; the serial loop takes the rest.
    // Incremental calls prepare victims and move input routing serially.
    for (int round = 0;
         !incremental_active_ && round < params_.ripup_partitions;
         round++) {
      std::vector<int> pending;
      for (const int id : queue) {
        if (!nets_[id].routed) {
          pending.push_back(id);
        }
      }
      if (pending.empty()) {
        break;
      }
      parallelRipupRound(pending, pass, round, settled_budget);
    }
    // Sec. 4.4: later passes with higher ripup effort.
    worker.max_ripup_level
        = pass == 0 ? static_cast<br::RipupLevel>(params_.first_pass_ripup_level)
                    : br::kMaxRemovableLevel;
    routeSerialRipupPass(
        queue, pass, settled_budget, serial_settled, batch ? &*batch : nullptr);
  }
  if (batch && params_.verbose) {
    logger_->info(
        utl::DRT,
        9370,
        "BonnRoute speculative rip-up: {} root searches, {} reused, {} "
        "invalidated, {} skipped; {} wasted settled vertices; {:.3f}s parallel "
        "root search; {} logical settled vertices.",
        batch->searched,
        batch->reused,
        batch->invalidated,
        batch->searched - batch->reused - batch->invalidated,
        batch->searched_settled - batch->reused_settled,
        batch->search_seconds,
        serial_settled);
  }
  worker.max_ripup_level = br::kMaxRemovableLevel;
  for (const int id : queue) {
    NetData& net = nets_[id];
    net.wires.clear();
    net.vias.clear();
    net.failed = true;
  }
}

// The partitioned passes can strand a connection whose blockers span
// several boxes. Finish just these groups on one worker with no box
// boundary. Keep the normal transaction (including the victims' access
// reservations). The preceding pass already tried a plain search.
void BonnRouteDRImpl::repairConflicts(const std::vector<int>& failed)
{
  std::vector<int> queue;
  for (int id : failed) {
    if (!nets_[id].routed && !nets_[id].skip) {
      queue.push_back(id);
    }
  }
  if (queue.empty()) {
    return;
  }
  std::ranges::stable_sort(
      queue, [&](int a, int b) { return nets_[a].hpwl < nets_[b].hpwl; });
  Worker& w = workers_.front();
  const size_t count = queue.size();
  const int64_t start = w.settled;
  const double begin = omp_get_wtime();
  // Limit the serial tail, even when a high failure rate disabled the
  // normal rip-up phase. Check before each path search in the group.
  const int64_t budget = 1000000LL * params_.conflict_passes;
  std::vector<SavedRouting> journal;
  std::vector<int> pending;
  for (int pass = 1; pass <= params_.conflict_passes && !queue.empty();
       ++pass) {
    w.conflict_pass = pass;
    pending.clear();
    for (const int id : queue) {
      const int64_t remaining = budget - (w.settled - start);
      if (remaining <= 0) {
        pending.push_back(id);
        continue;
      }
      w.effort_start = w.settled;
      w.effort_budget = std::min<int64_t>(remaining, 250000 * pass);
      w.effort_exceeded = false;
      // The multi-terminal search grows a tree from term zero. A
      // different first pin can avoid the same chain of blocked victims.
      // The journal is created and replayed in the same permutation.
      NetData& net = nets_[id];
      // Keep a high fanout trunk on the first attempt. Later retries
      // may need a different topology, so start those from a different pin.
      if (net.partial && !incremental_active_
          && (pass > 1 || net.terms.size() < 8)) {
        ripupNet(net);
      }
      const size_t seed
          = !incremental_active_ && !net.partial && net.terms.size() > 1
                ? pass % net.terms.size()
                : 0;
      if (seed != 0) {
        std::swap(net.terms.front(), net.terms[seed]);
      }
      journal.clear();
      serial_ripup_.outcome = kRipupNotStarted;
      serial_ripup_.outcome_depth = 0;
      const bool ok = ripupSequence(
          id, 0, pass + 1, journal, false, w, serial_ripup_, nullptr);
      completeSerialRipup(id, ok, journal, pending);
      if (seed != 0) {
        std::swap(net.terms.front(), net.terms[seed]);
        if (net.left_term == 0) {
          net.left_term = seed;
        } else if (net.left_term == static_cast<int>(seed)) {
          net.left_term = 0;
        }
      }
      net.failed = !ok;
    }
    queue.swap(pending);
    if (w.settled - start >= budget) {
      break;
    }
  }
  w.conflict_pass = 0;
  w.effort_budget = 0;
  w.effort_exceeded = false;
  if (params_.verbose) {
    logger_->report(
        "BonnRoute conflict repair: {} of {} recovered, {} "
        "settled, {:.3f}s.",
        count - queue.size(),
        count,
        w.settled - start,
        omp_get_wtime() - begin);
  }
}

void BonnRouteDRImpl::routeRipupBoxes(std::vector<int>& queue,
                                  const int pass,
                                  const int64_t settled_budget,
                                  int64_t& settled)
{
  const int threads = static_cast<int>(workers_.size());
  const int dilation = params_.retry_dilation + pass;
  // Sec. 4.4: later passes with higher ripup effort.
  const br::RipupLevel level
      = pass == 0 ? static_cast<br::RipupLevel>(params_.first_pass_ripup_level)
                  : br::kMaxRemovableLevel;
  const br::TileBox chip{0, 0, tiles_x_ - 1, tiles_y_ - 1};
  const int whole_step = kRipupBoxSteps - 1;
  struct Slot
  {
    int net = -1;
    int step = 0;
    br::TileBox box;
    bool whole = false;
    bool attempted = false;
    bool routed = false;
    // Failed at the limit of its box: a larger box can change the outcome.
    bool limited = false;
    // ripup_box_chunk_retry: the slot runs again the sequence of slot
    // `source` of the same chunk when that one failed at its box's limit.
    int source = -1;
    int64_t settled = 0;
    RipupState state;
    // dependency_trace: seconds, changed nets and accessed tiles.
    std::string trace;
  };
  // A sequence's box at a step: the routing area widened by the margin, 4 x
  // the margin, or the whole chip.
  auto stepBox = [&](const int id, const int box_step) {
    if (box_step >= whole_step) {
      return chip;
    }
    const int margin = params_.ripup_box_margin * (box_step == 0 ? 1 : 4);
    br::TileBox box = netAreaTileBox(nets_[id], dilation);
    box.xlo = std::max(box.xlo - margin, 0);
    box.ylo = std::max(box.ylo - margin, 0);
    box.xhi = std::min(box.xhi + margin, tiles_x_ - 1);
    box.yhi = std::min(box.yhi + margin, tiles_y_ - 1);
    return box;
  };
  // Box step of the queued nets of this pass.
  std::vector<uint8_t> step(nets_.size(), 0);
  std::deque<int> pending;
  for (const int id : queue) {
    if (!nets_[id].routed) {
      pending.push_back(id);
    }
  }
  std::vector<int> unrouted;
  std::vector<Slot> slots;
  std::vector<br::OrderedBoxSchedule::Box> boxes;
  std::vector<int> again;
  // Sequences of this pass counted against the budget and their effort.
  int64_t counted = 0;
  int64_t counted_settled = 0;
  const br::OrderedBoxSchedule::Parallel parallel
      = [](const int count, const std::function<void(int)>& body) {
#pragma omp parallel num_threads(count)
          body(omp_get_thread_num());
        };
  while (!pending.empty()) {
    if (settled_budget > 0 && settled >= settled_budget) {
      for (const int id : pending) {
        if (nets_[id].routed) {
          continue;
        }
        unrouted.push_back(id);
        ripup_budget_skipped_++;
        if (nets_[id].ripup_outcome == kRipupNotStarted) {
          nets_[id].ripup_outcome = kRipupBudget;
        }
      }
      break;
    }
    slots.clear();
    boxes.clear();
    // Under a budget a chunk ends near it (deterministic: sizes follow the
    // settled vertices of the pass's earlier chunks).
    int64_t chunk = params_.ripup_box_chunk;
    if (settled_budget > 0) {
      if (counted == 0) {
        chunk = std::min<int64_t>(chunk, 16);
      } else {
        const int64_t mean = std::max<int64_t>(1, counted_settled / counted);
        chunk = std::clamp<int64_t>((settled_budget - settled) / mean, 1, chunk);
      }
    }
    while (!pending.empty() && static_cast<int64_t>(slots.size()) < chunk) {
      const int id = pending.front();
      pending.pop_front();
      if (nets_[id].routed) {
        continue;
      }
      Slot slot;
      slot.net = id;
      slot.step = step[id];
      slot.box = stepBox(id, slot.step);
      // A box over the whole chip runs as the serial loop does.
      slot.whole = slot.box.contains(chip);
      slots.push_back(std::move(slot));
    }
    if (slots.empty()) {
      break;
    }
    // ripup_box_chunk_retry: a retry slot with the next box after the
    // chunk's first sequences; it runs only when its source failed at the
    // limit of its box. A retry over the whole chip waits for the next chunk.
    const int first_count = static_cast<int>(slots.size());
    std::vector<int> retry_of(first_count, -1);
    if (params_.ripup_box_chunk_retry) {
      for (int i = 0; i < first_count; i++) {
        if (slots[i].whole) {
          continue;
        }
        Slot retry;
        retry.net = slots[i].net;
        retry.step = slots[i].step + 1;
        retry.box = stepBox(retry.net, retry.step);
        retry.whole = retry.box.contains(chip);
        retry.source = i;
        if (retry.whole) {
          continue;
        }
        retry_of[i] = static_cast<int>(slots.size());
        slots.push_back(std::move(retry));
      }
    }
    // Schedule order: the first sequences, then the retries, each part in
    // slot order or (ripup_box_order) in layers of disjoint boxes.
    std::vector<int> order;
    auto addPart = [&](const int begin, const int end) {
      std::vector<br::OrderedBoxSchedule::Box> part;
      for (int i = begin; i < end; i++) {
        const br::TileBox& b = slots[i].box;
        part.push_back({b.xlo, b.ylo, b.xhi, b.yhi});
      }
      if (params_.ripup_box_order) {
        for (const int k : br::OrderedBoxSchedule::disjointLayerOrder(part)) {
          order.push_back(begin + k);
        }
      } else {
        for (int i = begin; i < end; i++) {
          order.push_back(i);
        }
      }
    };
    addPart(0, first_count);
    addPart(first_count, static_cast<int>(slots.size()));
    for (const int i : order) {
      const br::TileBox& b = slots[i].box;
      boxes.push_back({b.xlo, b.ylo, b.xhi, b.yhi});
    }
    const br::OrderedBoxSchedule::Stats stats = br::OrderedBoxSchedule::run(
        boxes, threads, parallel, [&](const int index, const int t) {
          Slot& slot = slots[order[index]];
          NetData& net = nets_[slot.net];
          // A retry runs when its source failed at its box's limit (the
          // source's box lies in the retry's box, so it returned).
          if (slot.source >= 0) {
            const Slot& first = slots[slot.source];
            if (first.routed || !first.limited) {
              return;
            }
          }
          // Routed again as a victim of an earlier sequence of the chunk
          // (that sequence's box held the net's area, so it returned).
          if (net.routed) {
            slot.routed = true;
            return;
          }
          Worker& w = workers_[t];
          const double task_start = omp_get_wtime();
          const br::TileBox* resident = slot.whole ? nullptr : &slot.box;
          const br::AccessFootprintScope footprint_scope(
              params_.partition_check && resident != nullptr ? &w.footprint
                                                             : nullptr);
          if (params_.partition_check && resident != nullptr) {
            w.footprint.setDetail(params_.dependency_trace ? 2 : 0);
            beginFootprint(w, net, kPhaseRegion, netAreaTileBox(net, dilation));
            w.footprint.widen(slot.box);
          }
          const int64_t start = w.settled;
          const br::RipupLevel saved_level = w.max_ripup_level;
          w.max_ripup_level = level;
          w.limit = resident;
          w.area_deferred = false;
          std::vector<SavedRouting> journal;
          RipupState& state = slot.state;
          state.outcome = kRipupNotStarted;
          state.outcome_depth = 0;
          slot.attempted = true;
          slot.routed = ripupSequence(
              slot.net, 0, pass, journal, false, w, state, resident);
          if (!slot.routed) {
            // The step the net's own rip-up mode search failed at, before
            // the rollback restores the routings.
            const uint8_t left_step = net.left_step;
            const int left_term = net.left_term;
            // Sec. 4.4: a failed sequence restores the original situation.
            for (auto it = journal.rbegin(); it != journal.rend(); ++it) {
              restoreRouting(*it, resident != nullptr ? &w : nullptr);
            }
            state.rollbacks++;
            slot.limited
                = resident != nullptr
                  && (w.area_deferred || state.victim_outside_failures > 0);
            // A failure below the net's own call is a victim's.
            net.ripup_outcome = state.outcome_depth > 0
                                    ? uint8_t{kRipupVictimFailed}
                                    : state.outcome;
            net.left_step = left_step;
            net.left_term = left_term;
          }
          w.limit = nullptr;
          w.area_deferred = false;
          w.max_ripup_level = saved_level;
          slot.settled = w.settled - start;
          if (params_.partition_check && resident != nullptr) {
            endFootprint(w, net, resident);
          }
          if (params_.dependency_trace) {
            std::vector<int> changed;
            for (const SavedRouting& saved : journal) {
              changed.push_back(saved.net);
            }
            std::ranges::sort(changed);
            changed.erase(std::unique(changed.begin(), changed.end()),
                          changed.end());
            std::string nets;
            for (const int id : changed) {
              nets += fmt::format("{}{}", nets.empty() ? "" : ",", id);
            }
            slot.trace = fmt::format(
                "{:.6f} nets:{}{}",
                omp_get_wtime() - task_start,
                nets.empty() ? "-" : nets,
                resident != nullptr ? traceAccesses(w.footprint, true)
                                    : std::string());
            w.footprint.setDetail(0);
          }
        });
    if (params_.dependency_trace) {
      std::vector<std::string> lines;
      for (size_t index = 0; index < order.size(); index++) {
        const Slot& slot = slots[order[index]];
        lines.push_back(fmt::format(
            "B {} {} {} {} {} {} {} {} {} {} {} {} {}",
            pass,
            ripup_box_stats_.chunks,
            index,
            order[index],
            slot.net,
            slot.step,
            slot.whole ? 1 : 0,
            slot.attempted ? 1 : 0,
            slot.box.xlo,
            slot.box.ylo,
            slot.box.xhi,
            slot.box.yhi,
            slot.trace.empty() ? "0.000000 nets:-" : slot.trace));
      }
      writeTrace(lines);
    }
    // Rip-up history of the chunk's box-limited sequences (Sec. 4.2).
    for (Worker& w : workers_) {
      for (const size_t v : w.history_bumps) {
        grid_.bumpHistory(v);
      }
      w.history_bumps.clear();
    }
    ripup_box_stats_.chunks++;
    ripup_box_stats_.longest_chain
        = std::max(ripup_box_stats_.longest_chain, stats.longest_chain);
    ripup_box_stats_.chain_sum += stats.longest_chain;
    ripup_box_stats_.critical_path += stats.critical_path;
    br::BusyThreads::add(ripup_box_stats_.busy_threads, stats.busy_threads);
    ripup_box_stats_.wall += stats.wall;
    ripup_box_stats_.busy += stats.busy;
    ripup_box_stats_.capacity += stats.wall * stats.threads;
    again.clear();
    // Statistics and budget of one run of a sequence.
    auto account = [&](const Slot& slot) {
      // The budget counts the last run of a sequence: a run that failed at
      // the limit of its box is repeated with a larger box.
      if (slot.routed || !slot.limited) {
        settled += slot.settled;
        if (slot.attempted) {
          counted++;
          counted_settled += slot.settled;
        }
      }
      const RipupState& s = slot.state;
      serial_ripup_.events += s.events;
      serial_ripup_.rollbacks += s.rollbacks;
      serial_ripup_.plain_connects += s.plain_connects;
      serial_ripup_.mode_connects += s.mode_connects;
      serial_ripup_.plain_seconds += s.plain_seconds;
      serial_ripup_.mode_seconds += s.mode_seconds;
      serial_ripup_.victim_level_failures += s.victim_level_failures;
      serial_ripup_.victim_outside_failures += s.victim_outside_failures;
      serial_ripup_.partial_victims += s.partial_victims;
      serial_ripup_.partial_no_reconnect += s.partial_no_reconnect;
      serial_ripup_.partial_fallbacks += s.partial_fallbacks;
      serial_ripup_.partial_shapes_kept += s.partial_shapes_kept;
      serial_ripup_.partial_shapes_removed += s.partial_shapes_removed;
      for (size_t l = 0; l < s.victims_by_level.size(); l++) {
        serial_ripup_.victims_by_level[l] += s.victims_by_level[l];
      }
      if (slot.attempted) {
        ripup_box_stats_.sequences[slot.whole ? whole_step : slot.step]++;
        if (slot.routed) {
          ripup_box_stats_.routed[slot.whole ? whole_step : slot.step]++;
        }
      }
    };
    // Outcomes in slot order of the first sequences; a retry of the same
    // chunk stands for its source's next run.
    for (int i = 0; i < first_count; i++) {
      const Slot* slot = &slots[i];
      account(*slot);
      if (slot->limited && !slot->routed && retry_of[i] >= 0) {
        ripup_box_stats_.widened++;
        ripup_box_stats_.retried_in_chunk++;
        slot = &slots[retry_of[i]];
        account(*slot);
      }
      if (slot->routed) {
        continue;
      }
      if (slot->limited) {
        step[slot->net] = static_cast<uint8_t>(slot->step + 1);
        again.push_back(slot->net);
        ripup_box_stats_.widened++;
      } else {
        unrouted.push_back(slot->net);
      }
    }
    pending.insert(pending.begin(), again.begin(), again.end());
  }
  queue.swap(unrouted);
}

int64_t BonnRouteDRImpl::parallelRipupRound(const std::vector<int>& queue,
                                        const int pass,
                                        const int round,
                                        const int64_t settled_budget)
{
  const double wall_start = omp_get_wtime();
  std::vector<std::array<int, 4>> boxes(nets_.size());
  const int dilation = params_.retry_dilation + pass;
  for (const int id : queue) {
    const br::TileBox b = netAreaTileBox(nets_[id], dilation);
    boxes[id] = {b.xlo, b.ylo, b.xhi, b.yhi};
  }
  const int threads = static_cast<int>(workers_.size());
  std::vector<std::array<int, 4>> regions;
  partitionRegions(queue, boxes, 2 * threads, round % 2 == 1, regions);
  std::vector<std::vector<int>> members(regions.size());
  for (const int id : queue) {
    const auto& b = boxes[id];
    for (size_t r = 0; r < regions.size(); r++) {
      const auto& g = regions[r];
      if (b[0] >= g[0] && b[1] >= g[1] && b[2] <= g[2] && b[3] <= g[3]) {
        members[r].push_back(id);
        break;
      }
    }
  }
  std::vector<int64_t> settled(regions.size(), 0);
  std::vector<int64_t> sequences(regions.size(), 0);
  std::vector<int64_t> routed(regions.size(), 0);
  std::vector<int64_t> rollbacks(regions.size(), 0);
  std::vector<int64_t> stops(regions.size(), 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int r = 0; r < static_cast<int>(regions.size()); r++) {
    if (members[r].empty()) {
      continue;
    }
    Worker& w = workers_[omp_get_thread_num()];
    const br::TileBox region{
        regions[r][0], regions[r][1], regions[r][2], regions[r][3]};
    const br::AccessFootprintScope footprint_scope(
        params_.partition_check ? &w.footprint : nullptr);
    // The region's share of the serial budget (deterministic).
    const int64_t budget
        = settled_budget > 0
              ? settled_budget * static_cast<int64_t>(members[r].size())
                    / static_cast<int64_t>(queue.size())
              : 0;
    const int64_t start = w.settled;
    const br::RipupLevel level = w.max_ripup_level;
    w.max_ripup_level
        = pass == 0 ? static_cast<br::RipupLevel>(params_.first_pass_ripup_level)
                    : br::kMaxRemovableLevel;
    std::vector<SavedRouting> journal;
    for (const int id : members[r]) {
      NetData& net = nets_[id];
      if (net.routed) {
        continue;
      }
      if (budget > 0 && w.settled - start >= budget) {
        stops[r]++;
        break;
      }
      if (params_.partition_check) {
        const auto& b = boxes[id];
        beginFootprint(w, net, kPhaseRegion, {b[0], b[1], b[2], b[3]});
        w.footprint.widen(region);
      }
      w.limit = &region;
      w.area_deferred = false;
      journal.clear();
      w.ripup.outcome = kRipupNotStarted;
      w.ripup.outcome_depth = 0;
      sequences[r]++;
      if (ripupSequence(id, 0, pass, journal, false, w, w.ripup, &region)) {
        routed[r]++;
      } else {
        const uint8_t step = net.left_step;
        const int term = net.left_term;
        for (auto it = journal.rbegin(); it != journal.rend(); ++it) {
          restoreRouting(*it, &w);
        }
        rollbacks[r]++;
        net.ripup_outcome = w.ripup.outcome_depth > 0
                                ? uint8_t{kRipupVictimFailed}
                                : w.ripup.outcome;
        net.left_step = step;
        net.left_term = term;
      }
      w.limit = nullptr;
      w.area_deferred = false;
      if (params_.partition_check) {
        endFootprint(w, net, &region);
      }
    }
    w.max_ripup_level = level;
    settled[r] = w.settled - start;
  }
  // Rip-up history of the regions' sequences (Sec. 4.2).
  for (Worker& w : workers_) {
    for (const size_t v : w.history_bumps) {
      grid_.bumpHistory(v);
    }
    w.history_bumps.clear();
  }
  int64_t total = 0;
  for (size_t r = 0; r < regions.size(); r++) {
    total += settled[r];
    parallel_ripup_sequences_ += sequences[r];
    parallel_ripup_routed_ += routed[r];
    parallel_ripup_rollbacks_ += rollbacks[r];
    parallel_ripup_budget_stops_ += stops[r];
  }
  parallel_ripup_rounds_++;
  parallel_ripup_seconds_ += omp_get_wtime() - wall_start;
  return total;
}

}  // namespace drt
