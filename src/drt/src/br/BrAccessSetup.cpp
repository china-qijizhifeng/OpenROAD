// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "br/BrBlockageGrid.h"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrGeometry.h"
#include "br/BrOffTrackSearch.h"
#include "br/BrPathCleanup.h"
#include "br/BrPinAccess.h"
#include "br/BrSameNetRules.h"
#include "db/obj/frAccess.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlock.h"
#include "db/obj/frGuide.h"
#include "db/obj/frInst.h"
#include "db/obj/frInstBlockage.h"
#include "db/obj/frInstTerm.h"
#include "db/obj/frMaster.h"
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
#include "gc/FlexGC.h"
#include "odb/dbTransform.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "utl/Logger.h"
#include "utl/timer.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

void BonnRouteDRImpl::buildAccess(NetData& net)
{
  struct Ap
  {
    const frAccessPoint* ap;
    odb::Point point;
    bool preferred;
  };
  auto add_term = [&](const std::vector<Ap>& aps) {
    Term term;
    for (const Ap& a : aps) {
      const frLayerNum la = a.ap->getLayerNum();
      const int num_fr = static_cast<int>(z_of_fr_.size());
      int z = -1;
      const frViaDef* via_def = nullptr;
      if (la >= 0 && la < num_fr && z_of_fr_[la] >= 0) {
        z = z_of_fr_[la];
      } else if (la + 2 < num_fr && z_of_fr_[la + 2] >= 0
                 && a.ap->hasAccess(frDirEnum::U) && a.ap->hasViaDef()) {
        z = z_of_fr_[la + 2];
        via_def = a.ap->getViaDefs(1).front();
      }
      if (z < 0) {
        continue;
      }
      const br::TrackLayer& l = graph_.layers[z];
      const LayerInfo& info = layers_[z];
      const frCoord c = l.horizontal ? a.point.y() : a.point.x();
      const frCoord along = l.horizontal ? a.point.x() : a.point.y();
      auto xy = [&](frCoord al, frCoord cr) {
        return l.horizontal ? odb::Point(al, cr) : odb::Point(cr, al);
      };
      const int it = static_cast<int>(std::ranges::lower_bound(l.tracks, c)
                                      - l.tracks.begin());
      const int jt = static_cast<int>(
          std::ranges::lower_bound(l.positions, along) - l.positions.begin());
      for (const int i : {it - 1, it}) {
        if (i < 0 || i >= l.numTracks()) {
          continue;
        }
        const frCoord jog = std::abs(l.tracks[i] - c);
        if (jog > params_.max_access_jog * info.pitch || (jog > 0 && !l.jogs)) {
          continue;
        }
        for (const int j : {jt - 1, jt}) {
          if (j < 0 || j >= l.numPositions()) {
            continue;
          }
          AccessOption opt;
          opt.z = z;
          opt.vertex = graph_.vertex(z, i, j);
          const frCoord run = std::abs(l.positions[j] - along);
          if (jog > 0) {
            opt.wires.push_back(
                {info.fr, xy(along, c), xy(along, l.tracks[i])});
          }
          if (run > 0) {
            opt.wires.push_back({info.fr,
                                 xy(along, l.tracks[i]),
                                 xy(l.positions[j], l.tracks[i])});
          }
          if (via_def != nullptr) {
            opt.vias.push_back({via_def, a.point});
          }
          if (via_def == nullptr) {
            opt.planar = true;
            opt.ap = a.point;
            opt.ap_layer = info.fr;
          }
          // The same stub as route nodes (pin -> vertex).
          if (via_def != nullptr) {
            opt.route.push_back({la, {a.point.x(), a.point.y()}});
          }
          opt.route.push_back({info.fr, {a.point.x(), a.point.y()}});
          for (const OutWire& w : opt.wires) {
            opt.route.push_back({info.fr, {w.end.x(), w.end.y()}});
          }
          const Cost via_c
              = via_def != nullptr
                    ? (z > 0 ? graph_.via_cost[z - 1]
                             : (params_.layer_blocked_track_costs
                                        && !graph_.via_cost.empty()
                                    ? graph_.via_cost[0]
                                    : static_cast<Cost>(params_.via_cost)
                                          * info.pitch * unit()))
                    : 0;
          const Cost jog_c
              = params_.layer_blocked_track_costs
                    ? l.jog_factor * jog
                    : static_cast<Cost>(params_.jog_factor) * jog * unit();
          opt.cost = via_c + jog_c
                     + (run
                        + (a.preferred ? 0
                                       : static_cast<Cost>(params_.pin_cost)
                                             * info.pitch))
                           * unit();
          // Off-track stub against fixed shapes and other nets' pins.
          std::vector<RShape> stub;
          for (const OutWire& w : opt.wires) {
            stub.push_back(wireShape(w));
          }
          for (const OutVia& v : opt.vias) {
            std::vector<RShape> vs;
            viaShapes(v, vs);
            // The pin layer and cut were checked by pin access.
            stub.push_back(vs.back());
          }
          bool ok = true;
          for (const RShape& s : stub) {
            if (shapeConflicts(s, net.id)) {
              ok = false;
              break;
            }
          }
          if (ok) {
            term.options.push_back(std::move(opt));
          }
        }
      }
    }
    std::ranges::stable_sort(term.options, [](const auto& a, const auto& b) {
      return a.cost < b.cost;
    });
    // One option per vertex: the cheapest.
    std::vector<AccessOption> unique;
    std::unordered_set<size_t> seen;
    for (AccessOption& o : term.options) {
      if (seen.insert(o.vertex).second) {
        unique.push_back(std::move(o));
      }
      if (static_cast<int>(unique.size()) >= params_.max_access_options) {
        break;
      }
    }
    term.options = std::move(unique);
    if (term.options.empty()) {
      net.skip = true;
    }
    net.terms.push_back(std::move(term));
  };

  for (frInstTerm* it : net.net->getInstTerms()) {
    frInst* inst = it->getInst();
    const int pa_idx = inst->getPinAccessIdx();
    const odb::dbTransform xform = inst->getNoRotationTransform();
    const auto& prefs = it->getAccessPoints();
    std::vector<Ap> aps;
    int pin_idx = 0;
    for (const auto& pin : it->getTerm()->getPins()) {
      const frAccessPoint* pref
          = pin_idx < static_cast<int>(prefs.size()) ? prefs[pin_idx] : nullptr;
      pin_idx++;
      if (!pin->hasPinAccess() || pa_idx < 0
          || pa_idx >= pin->getNumPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(pa_idx)->getAccessPoints()) {
        odb::Point p = ap->getPoint();
        xform.apply(p);
        aps.push_back({ap.get(), p, ap.get() == pref});
      }
    }
    std::ranges::stable_sort(aps, [](const Ap& a, const Ap& b) {
      return a.preferred > b.preferred;
    });
    add_term(aps);
  }
  for (frBTerm* bt : net.net->getBTerms()) {
    std::vector<Ap> aps;
    for (const auto& pin : bt->getPins()) {
      if (!pin->hasPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(0)->getAccessPoints()) {
        aps.push_back({ap.get(), ap->getPoint(), true});
      }
    }
    add_term(aps);
  }
}

void BonnRouteDRImpl::reserveAccess(NetData& net)
{
  // Select conflict-free primary paths from the access catalogues. Reserve
  // the complete geometry, not just the top pad of its access via.
  for (Term& term : net.terms) {
    for (const AccessOption& option : term.options) {
      std::vector<RShape> shapes;
      accessShapes(option, shapes);
      if (std::ranges::any_of(shapes, [&](const RShape& shape) {
            return shapeConflicts(shape, net.id);
          })) {
        continue;
      }
      term.reservation = std::move(shapes);
      setReservation(term, net.id, true);
      break;
    }
  }
}


bool BonnRouteDRImpl::Legality::allowed(const int layer,
                                        const br::Box& box,
                                        const int net) const
{
  if (dr_.gridLayer(layer) < 0) {
    return true;
  }
  // A box on a track layer is a wire (preferred if it is not longer
  // across the preferred direction), on a cut layer a cut.
  RShape shape{static_cast<frLayerNum>(layer), toRect(box)};
  const int z = dr_.z_of_fr_[layer];
  if (z >= 0) {
    const bool along_x = shape.rect.dx() >= shape.rect.dy();
    shape.role = (shape.rect.dx() == shape.rect.dy()
                  || along_x == dr_.layers_[z].horizontal)
                     ? br::ShapeRole::kPreferredWire
                     : br::ShapeRole::kNonPreferredWire;
    if (shape.role == br::ShapeRole::kPreferredWire
        && dr_.shape_classes_.layer(br::wiringGridLayer(z)).sideRules()) {
      // Side rules: an off-track piece or patch ends where no via pad
      // covers its end (Lef58Rules.md).
      shape.role = br::ShapeRole::kRealWire;
    }
  } else if (dr_.design_->getTech()->getLayer(layer)->getType()
             == odb::dbTechLayerType::CUT) {
    shape.role = br::ShapeRole::kCut;
  }
  return allowedShape(shape, net);
}

bool BonnRouteDRImpl::Legality::allowedShape(const RShape& shape,
                                             const int net) const
{
  return dr_.gridLayer(shape.layer) < 0
         || !dr_.shapeConflicts(shape, net, worker_);
}

void BonnRouteDRImpl::Legality::blockages(const int layer,
                                          const br::Box& window,
                                          const int net,
                                          const br::Box& model,
                                          std::vector<br::Box>& out) const
{
  const int g = dr_.gridLayer(layer);
  if (g < 0) {
    return;
  }
  // Reference points p with model + p closer than the requirement to a
  // stored piece: the piece bloated by the largest requirement (a box
  // around the l2 region) and its line-end extensions, minus the model.
  const br::ShapeClassTable& classes = dr_.shape_classes_;
  const br::Rect m{model.xlo, model.ylo, model.xhi, model.yhi};
  const br::ClassId mc
      = dr_.shapeClass(RShape{static_cast<frLayerNum>(layer),
                              odb::Rect(m.xlo, m.ylo, m.xhi, m.yhi)},
                       g);
  const br::Coord reach = classes.reach(g);
  thread_local br::GridWindow pieces;
  dr_.shape_grid_.collect(g,
                          br::Rect{window.xlo + m.xlo - reach,
                                   window.ylo + m.ylo - reach,
                                   window.xhi + m.xhi + reach,
                                   window.yhi + m.yhi + reach},
                          pieces,
                          /*need_known_rows=*/false);
  auto push = [&](const br::Rect& r, const br::Coord s) {
    out.push_back({r.xlo - s - m.xhi,
                   r.ylo - s - m.yhi,
                   r.xhi + s - m.xlo,
                   r.yhi + s - m.ylo});
  };
  for (const br::GridPiece& p : pieces.pieces) {
    if (p.owner == net && net >= 0 && br::isOwned(p.type)) {
      continue;
    }
    const br::Requirement req = classes.requirement(mc, p.cls);
    if (!req.overlap && !req.line_end && !req.sides
        && std::max({req.facing_x, req.facing_y, req.diagonal}) == 0) {
      continue;
    }
    push(p.rect, std::max({req.facing_x, req.facing_y, req.diagonal}));
    br::Rect ext[2];
    const int n = br::lineEndExtensions(
        classes, br::PlacedShape{p.rect, p.cls, p.line_end_ends}, ext);
    for (int k = 0; k < n; k++) {
      push(ext[k], 0);
    }
    if (req.sides) {
      // Side and corner rules: reference points where a rectangle of
      // the model meets one of the piece (closed, Lef58Rules.md).
      thread_local std::vector<br::SideTest> tests;
      tests.clear();
      br::appendSideTests(classes,
                          br::PlacedShape{m, mc, 3},
                          br::PlacedShape{p.rect, p.cls, p.line_end_ends},
                          tests);
      for (const br::SideTest& t : tests) {
        out.push_back({t.from_b.xlo - t.from_a.xhi,
                       t.from_b.ylo - t.from_a.yhi,
                       t.from_b.xhi - t.from_a.xlo,
                       t.from_b.yhi - t.from_a.ylo});
      }
    }
  }
}

bool BonnRouteDRImpl::Legality::conflict(const int layer,
                                         const br::Box& a,
                                         const br::Box& b) const
{
  const int g = dr_.gridLayer(layer);
  if (g < 0) {
    return false;
  }
  const RShape sa{static_cast<frLayerNum>(layer), toRect(a)};
  const RShape sb{static_cast<frLayerNum>(layer), toRect(b)};
  return br::shapesViolate(
      dr_.shape_classes_,
      br::PlacedShape{brRect(sa.rect), dr_.shapeClass(sa, g), 0},
      br::PlacedShape{brRect(sb.rect), dr_.shapeClass(sb, g), 0});
}

void BonnRouteDRImpl::AccessStats::add(const AccessStats& o)
{
  pins += o.pins;
  searches += o.searches;
  paths += o.paths;
  empty += o.empty;
  fallback += o.fallback;
  drc_rejected += o.drc_rejected;
  same_net_rejected += o.same_net_rejected;
  offgrid_rejected += o.offgrid_rejected;
  grid_vertices += o.grid_vertices;
  settled += o.settled;
  search_seconds += o.search_seconds;
  instances += o.instances;
  classes += o.classes;
  class_reused += o.class_reused;
  reselected += o.reselected;
  mapping_failed += o.mapping_failed;
  selections += o.selections;
  selection_nodes += o.selection_nodes;
  selection_optimal += o.selection_optimal;
  primaries += o.primaries;
  empty_no_pin += o.empty_no_pin;
  empty_no_targets += o.empty_no_targets;
  empty_no_path += o.empty_no_path;
  empty_rejected += o.empty_rejected;
  macro_pins += o.macro_pins;
  member_regenerated += o.member_regenerated;
  fallback_instances += o.fallback_instances;
  fallback_improved += o.fallback_improved;
  completion_complete += o.completion_complete;
  completion_incomplete += o.completion_incomplete;
  for (size_t k = 0; k < completion_kept.size(); k++) {
    completion_kept[k] += o.completion_kept[k];
  }
  pin_classes += o.pin_classes;
  mapped_options += o.mapped_options;
  mapped_dropped += o.mapped_dropped;
  sample_pins += o.sample_pins;
  sample_equal += o.sample_equal;
  sample_mapped_only += o.sample_mapped_only;
  sample_own_only += o.sample_own_only;
  sample_same_environment += o.sample_same_environment;
  sample_same_environment_translated += o.sample_same_environment_translated;
  sample_same_environment_translated_unequal
      += o.sample_same_environment_translated_unequal;
  grid_lines += o.grid_lines;
  grid_lines_other += o.grid_lines_other;
  grid_vertices_other += o.grid_vertices_other;
  search_states += o.search_states;
  target_seconds += o.target_seconds;
  blockage_seconds += o.blockage_seconds;
  grid_seconds += o.grid_seconds;
  check_seconds += o.check_seconds;
  selection_seconds += o.selection_seconds;
  for (const std::string& e : o.empty_examples) {
    if (empty_examples.size() < 10) {
      empty_examples.push_back(e);
    }
  }
}

bool BonnRouteDRImpl::onTracksOnly(const frLayerNum layer) const
{
  if (layer < 0 || layer >= static_cast<int>(z_of_fr_.size())) {
    return false;
  }
  frLayer* l = design_->getTech()->getLayer(layer);
  return l->getType() == odb::dbTechLayerType::ROUTING
         && (l->isUnidirectional()
             || l->getLef58RightWayOnGridOnlyConstraint() != nullptr);
}

bool BonnRouteDRImpl::wireOnTracks(const OutWire& wire) const
{
  if (!onTracksOnly(wire.layer) || wire.begin == wire.end) {
    return true;
  }
  const int z = z_of_fr_[wire.layer];
  if (z < 0) {
    return false;
  }
  const br::TrackLayer& l = graph_.layers[z];
  const bool horizontal = wire.begin.y() == wire.end.y();
  if (horizontal != l.horizontal) {
    return false;
  }
  const frCoord cross = horizontal ? wire.begin.y() : wire.begin.x();
  return std::ranges::binary_search(l.tracks, cross);
}

void BonnRouteDRImpl::accessSources(const Term& term,
                                std::vector<AccessSource>& out,
                                const bool preferred_only) const
{
  out.clear();
  auto add = [&](const frAccessPoint* ap,
                 const odb::Point& p,
                 const bool preferred = true) {
    const frViaDef* via = nullptr;
    if (ap->hasAccess(frDirEnum::U) && ap->hasViaDef()) {
      via = ap->getViaDefs(1).front();
    }
    out.push_back({ap->getLayerNum(), p, via, preferred});
  };
  if (term.inst_term != nullptr) {
    frInst* inst = term.inst_term->getInst();
    const int pa_idx = inst->getPinAccessIdx();
    const odb::dbTransform xform = inst->getNoRotationTransform();
    const auto& prefs = term.inst_term->getAccessPoints();
    int pin_idx = 0;
    for (const auto& pin : term.inst_term->getTerm()->getPins()) {
      const frAccessPoint* pref
          = pin_idx < static_cast<int>(prefs.size()) ? prefs[pin_idx] : nullptr;
      pin_idx++;
      if (!pin->hasPinAccess() || pa_idx < 0
          || pa_idx >= pin->getNumPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(pa_idx)->getAccessPoints()) {
        if (preferred_only && pref != nullptr && ap.get() != pref) {
          continue;
        }
        odb::Point p = ap->getPoint();
        xform.apply(p);
        add(ap.get(), p, pref == nullptr || ap.get() == pref);
      }
    }
  } else if (term.bterm != nullptr) {
    for (const auto& pin : term.bterm->getPins()) {
      if (!pin->hasPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(0)->getAccessPoints()) {
        add(ap.get(), ap->getPoint());
      }
    }
  }
}

void BonnRouteDRImpl::accessPointsOf(const frBlockObject* pin,
                                 std::vector<br::RouteNode>& out) const
{
  out.clear();
  Term term;
  if (pin->typeId() == frcInstTerm) {
    term.inst_term
        = const_cast<frInstTerm*>(static_cast<const frInstTerm*>(pin));
  } else if (pin->typeId() == frcBTerm) {
    term.bterm = const_cast<frBTerm*>(static_cast<const frBTerm*>(pin));
  } else {
    return;
  }
  std::vector<AccessSource> sources;
  accessSources(term, sources);
  for (const AccessSource& s : sources) {
    out.push_back({s.layer, toGrid(s.point)});
  }
}

int64_t BonnRouteDRImpl::pinContactViolations(const NetData& net,
                                          const std::vector<OutWire>& wires,
                                          const std::vector<OutVia>& vias,
                                          const bool count_vias) const
{
  // FlexDR makes a pin a term of a worker (initNets_searchRepair_pin2epMap,
  // and initNets_segmentTerms for border segments) only at truncated
  // path-segment ends and at via pads marked bottom/top connected, and then
  // needs one of the pin's access points inside the worker's box
  // (initNet_term_helper, DRT-1231). The connected flags are set only by
  // FlexDR's maze on vias it creates (FlexDR_maze.cpp, at access points or
  // through checkViaConnectivityToAP, which requires an access point);
  // vias of the initial routing keep the default false (frVia). So only
  // the truncated ends, the planar pin points, are a risk; via pads on pins
  // are counted separately with `count_vias` for the log.
  std::vector<br::RouteNode> contacts;
  if (!count_vias) {
    for (const OutWire& w : wires) {
      for (const auto& [layer, p] : net.pin_points) {
        if (layer == w.layer && (p == w.begin || p == w.end)) {
          contacts.push_back({layer, toGrid(p)});
        }
      }
    }
  } else {
    for (const OutVia& v : vias) {
      contacts.push_back({v.def->getLayer1Num(), toGrid(v.point)});
      contacts.push_back({v.def->getLayer2Num(), toGrid(v.point)});
    }
  }
  std::ranges::sort(contacts,
                    [](const br::RouteNode& a, const br::RouteNode& b) {
                      return std::tie(a.layer, a.p.x, a.p.y)
                             < std::tie(b.layer, b.p.x, b.p.y);
                    });
  contacts.erase(std::ranges::unique(contacts).begin(), contacts.end());
  frRegionQuery* rq = design_->getRegionQuery();
  int64_t violations = 0;
  for (const br::RouteNode& c : contacts) {
    std::vector<br::ContactPin> pins;
    std::vector<const frBlockObject*> objs;
    forEachNetPinAt(rq,
                    net.net,
                    c.layer,
                    toPoint(c.p),
                    [&](const frBlockObject* obj, const odb::Rect& rect) {
                      auto it = std::ranges::find(objs, obj);
                      if (it == objs.end()) {
                        objs.push_back(obj);
                        pins.emplace_back();
                        accessPointsOf(obj, pins.back().access_points);
                        it = objs.end() - 1;
                      }
                      pins[it - objs.begin()].shapes.emplace_back(c.layer,
                                                                  toBox(rect));
                    });
    violations += br::pinContactViolations({c}, pins);
  }
  return violations;
}

bool BonnRouteDRImpl::atAccessPoint(const NetData& net,
                                const frLayerNum layer,
                                const odb::Point& p) const
{
  bool found = false;
  forEachNetPinAt(design_->getRegionQuery(),
                  net.net,
                  layer,
                  p,
                  [&](const frBlockObject* obj, const odb::Rect&) {
                    std::vector<br::RouteNode> aps;
                    accessPointsOf(obj, aps);
                    found = found
                            || std::ranges::find(
                                   aps, br::RouteNode{layer, toGrid(p)})
                                   != aps.end();
                  });
  return found;
}

const frAccessPoint* BonnRouteDRImpl::accessPointAt(const frBlockObject* term,
                                                const frLayerNum layer,
                                                const odb::Point& p) const
{
  if (term->typeId() == frcInstTerm) {
    const auto* inst_term = static_cast<const frInstTerm*>(term);
    frInst* inst = inst_term->getInst();
    const int pa_idx = inst->getPinAccessIdx();
    const odb::dbTransform xform = inst->getNoRotationTransform();
    for (const auto& pin : inst_term->getTerm()->getPins()) {
      if (!pin->hasPinAccess() || pa_idx < 0
          || pa_idx >= pin->getNumPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(pa_idx)->getAccessPoints()) {
        odb::Point q = ap->getPoint();
        xform.apply(q);
        if (q == p && ap->getLayerNum() == layer) {
          return ap.get();
        }
      }
    }
  } else if (term->typeId() == frcBTerm) {
    for (const auto& pin : static_cast<const frBTerm*>(term)->getPins()) {
      if (!pin->hasPinAccess()) {
        continue;
      }
      for (const auto& ap : pin->getPinAccess(0)->getAccessPoints()) {
        if (ap->getPoint() == p && ap->getLayerNum() == layer) {
          return ap.get();
        }
      }
    }
  }
  return nullptr;
}

bool BonnRouteDRImpl::viaCheckClean(frBlockObject* term,
                                frNet* net,
                                const frViaDef* def,
                                const odb::Point& p,
                                const bool own_net_only) const
{
  FlexGCWorker gc(design_->getTech(), logger_, router_cfg_);
  gc.setIgnoreMinArea();
  gc.setIgnoreLongSideEOL();
  gc.setIgnoreCornerSpacing();
  const frCoord pitch
      = design_->getTech()->getLayer(def->getLayer1Num())->getPitch();
  odb::Rect ext_box;
  odb::Rect(p, p).bloat(5 * pitch, ext_box);
  gc.setExtBox(ext_box);
  gc.setDrcBox(ext_box);
  if (!net->hasNDR()
      || net->autoTaperEnabled(router_cfg_->AUTO_TAPER_NDR_NETS)) {
    if (term->typeId() == frcInstTerm) {
      gc.addTargetObj(static_cast<frInstTerm*>(term)->getInst());
    } else {
      gc.addTargetObj(term);
    }
  }
  gc.initPA0(design_);
  frVia via(def, p);
  gc.addPAObj(&via, net);
  gc.initPA1();
  gc.main();
  for (const auto& marker : gc.getMarkers()) {
    if (!own_net_only) {
      return false;
    }
    const auto& srcs = marker->getSrcs();
    if (!srcs.empty()
        && std::ranges::all_of(
            srcs, [net](const frBlockObject* s) { return s == net; })) {
      return false;
    }
  }
  return true;
}

void BonnRouteDRImpl::buildPinViaLegality(const std::vector<int>* only)
{
  // Every lower vertex of a search via whose bottom pad overlaps a pin shape
  // of the net. Approved as is: an access point whose FlexPA via definitions
  // include the via. Otherwise the via is checked once per instance class
  // (master, orientation, offset in master coordinates, definition) on the
  // first instance of the class in net order; same-net markers only, so the
  // verdict depends on the class alone (different-net spacing is the routing
  // space's).
  const double start = omp_get_wtime();
  struct ClassKey
  {
    const void* owner;
    int orient;
    frCoord x, y;
    const frViaDef* def;
    bool operator==(const ClassKey&) const = default;
  };
  struct ClassKeyHash
  {
    size_t operator()(const ClassKey& k) const
    {
      size_t h = std::hash<const void*>()(k.owner);
      for (const size_t v : {static_cast<size_t>(k.orient),
                             static_cast<size_t>(k.x),
                             static_cast<size_t>(k.y),
                             std::hash<const void*>()(k.def)}) {
        h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
      }
      return h;
    }
  };
  struct ClassCheck
  {
    frBlockObject* term;
    frNet* net;
    const frViaDef* def;
    odb::Point point;
    bool clean = true;
  };
  struct Position
  {
    int net;
    size_t vertex;
    int check;
  };
  std::unordered_map<ClassKey, int, ClassKeyHash> class_index;
  std::vector<ClassCheck> checks;
  std::vector<Position> positions;
  int64_t approved = 0;
  const int num_fr = static_cast<int>(z_of_fr_.size());
  std::vector<frRect> shapes;
  std::vector<int> ids;
  if (only != nullptr) {
    ids = *only;
    for (const int n : ids) {
      nets_[n].forbidden_pin_vias.clear();
    }
  } else {
    ids.resize(nets_.size());
    for (int n = 0; n < static_cast<int>(nets_.size()); n++) {
      ids[n] = n;
    }
  }
  for (const int n : ids) {
    NetData& data = nets_[n];
    if (data.skip) {
      continue;
    }
    const br::WireType& type = wire_types_[data.wire_type];
    auto visit = [&](frBlockObject* term) {
      shapes.clear();
      if (term->typeId() == frcInstTerm) {
        static_cast<frInstTerm*>(term)->getShapes(shapes);
      } else {
        static_cast<frBTerm*>(term)->getShapes(shapes);
      }
      for (const frRect& shape : shapes) {
        const frLayerNum fr = shape.getLayerNum();
        const int z = fr >= 0 && fr < num_fr ? z_of_fr_[fr] : -1;
        if (z < 0 || z + 1 >= graph_.numLayers()
            || z >= static_cast<int>(type.via.size()) || !type.via[z].valid
            || z >= static_cast<int>(type_vias_[data.wire_type].size())
            || type_vias_[data.wire_type][z] == nullptr) {
          continue;
        }
        const frViaDef* def = type_vias_[data.wire_type][z];
        const br::Rect pad = type.via[z].bottom.rect;
        const odb::Rect r = shape.getBBox();
        const br::TrackLayer& layer = graph_.layers[z];
        // Vertices v with (v + pad) overlapping r with positive area.
        const br::Coord c_lo = layer.horizontal ? r.yMin() - pad.yhi
                                                : r.xMin() - pad.xhi;
        const br::Coord c_hi = layer.horizontal ? r.yMax() - pad.ylo
                                                : r.xMax() - pad.xlo;
        const br::Coord a_lo = layer.horizontal ? r.xMin() - pad.xhi
                                                : r.yMin() - pad.yhi;
        const br::Coord a_hi = layer.horizontal ? r.xMax() - pad.xlo
                                                : r.yMax() - pad.ylo;
        const int i0 = static_cast<int>(
            std::ranges::upper_bound(layer.tracks, c_lo) - layer.tracks.begin());
        const int i1 = static_cast<int>(
            std::ranges::lower_bound(layer.tracks, c_hi) - layer.tracks.begin());
        const int j0 = static_cast<int>(
            std::ranges::upper_bound(layer.positions, a_lo)
            - layer.positions.begin());
        const int j1 = static_cast<int>(
            std::ranges::lower_bound(layer.positions, a_hi)
            - layer.positions.begin());
        for (int i = i0; i < i1; i++) {
          for (int j = j0; j < j1; j++) {
            const auto [x, y] = layer.point(i, j);
            const odb::Point p(x, y);
            const size_t v = graph_.vertex(z, i, j);
            if (const frAccessPoint* ap = accessPointAt(term, fr, p)) {
              bool listed = false;
              for (int cuts = 1; ap->hasViaDef(cuts) && !listed; cuts++) {
                listed = std::ranges::find(ap->getViaDefs(cuts), def)
                         != ap->getViaDefs(cuts).end();
              }
              if (listed) {
                approved++;
                continue;
              }
            }
            ClassKey key{term, 0, p.x(), p.y(), def};
            if (term->typeId() == frcInstTerm) {
              frInst* inst = static_cast<frInstTerm*>(term)->getInst();
              odb::dbTransform xform = inst->getTransform();
              xform.invert();
              odb::Point q = p;
              xform.apply(q);
              key = {inst->getMaster(),
                     static_cast<int>(inst->getOrient().getValue()),
                     q.x(),
                     q.y(),
                     def};
            }
            auto [it, inserted]
                = class_index.try_emplace(key, static_cast<int>(checks.size()));
            if (inserted) {
              checks.push_back({term, data.net, def, p});
            }
            positions.push_back({n, v, it->second});
          }
        }
      }
    };
    for (frInstTerm* term : data.net->getInstTerms()) {
      visit(term);
    }
    for (frBTerm* term : data.net->getBTerms()) {
      visit(term);
    }
  }
#pragma omp parallel for num_threads(router_cfg_->MAX_THREADS) \
    schedule(dynamic, 64)
  for (int k = 0; k < static_cast<int>(checks.size()); k++) {
    ClassCheck& c = checks[k];
    c.clean = viaCheckClean(c.term, c.net, c.def, c.point, true);
  }
  int64_t forbidden = 0;
  int64_t forbidden_nets = 0;
  int64_t unclean_classes = 0;
  for (const ClassCheck& c : checks) {
    unclean_classes += !c.clean;
  }
  for (const Position& pos : positions) {
    if (!checks[pos.check].clean) {
      nets_[pos.net].forbidden_pin_vias.push_back(pos.vertex);
    }
  }
  for (NetData& data : nets_) {
    std::vector<size_t>& f = data.forbidden_pin_vias;
    std::ranges::sort(f);
    f.erase(std::unique(f.begin(), f.end()), f.end());
    forbidden += static_cast<int64_t>(f.size());
    forbidden_nets += !f.empty();
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute DR planar-first rule: {} via positions on own pins ({} at "
        "approved access points), {} instance-class checks ({} unclean), {} "
        "forbidden positions on {} nets; {:.2f}s.",
        positions.size() + approved,
        approved,
        checks.size(),
        unclean_classes,
        forbidden,
        forbidden_nets,
        omp_get_wtime() - start);
  }
}

void BonnRouteDRImpl::checkPathStarts()
{
  // Every via whose bottom pad lies on a pin shape of its own net, checked
  // against the fixed design (pins, obstructions, special nets) as FlexPA
  // checks an access via (FlexPA::isViaViolationFree): FlexGC with min area,
  // long-side EOL and corner spacing ignored, ext and DRC box 5 pitches
  // around the via, the instance (or top-level term) as target.
  struct StartCheck
  {
    const NetData* net;
    const frViaDef* def;
    odb::Point point;
    frBlockObject* term;
    const frAccessPoint* ap;
    bool clean = true;
    int alternatives = 0;
    const frViaDef* clean_alternative = nullptr;
    // Other one-cut definitions of the cut layer (technology).
    int technology_alternatives = 0;
    const frViaDef* clean_technology_alternative = nullptr;
  };
  const double start = omp_get_wtime();
  std::vector<StartCheck> checks;
  frRegionQuery* rq = design_->getRegionQuery();
  for (const NetData& data : nets_) {
    if (!data.routed) {
      continue;
    }
    for (const OutVia& v : data.vias) {
      const frLayerNum layer = v.def->getLayer1Num();
      frBlockObject* term = nullptr;
      forEachNetPinAt(
          rq, data.net, layer, v.point, [&](const frBlockObject* obj, const odb::Rect&) {
            if (term == nullptr) {
              term = const_cast<frBlockObject*>(obj);
            }
          });
      if (term == nullptr) {
        continue;
      }
      checks.push_back(
          {&data, v.def, v.point, term, accessPointAt(term, layer, v.point)});
    }
  }
  auto via_clean = [this](const StartCheck& c, const frViaDef* def) {
    return viaCheckClean(c.term, c.net->net, def, c.point, false);
  };
#pragma omp parallel for num_threads(router_cfg_->MAX_THREADS) \
    schedule(dynamic, 64)
  for (int i = 0; i < static_cast<int>(checks.size()); i++) {
    StartCheck& c = checks[i];
    c.clean = via_clean(c, c.def);
    if (c.clean) {
      continue;
    }
    for (const frViaDef* def :
         design_->getTech()->getLayer(c.def->getCutLayerNum())->getViaDefs()) {
      if (def == c.def || def->getNumCut() != 1) {
        continue;
      }
      c.technology_alternatives++;
      if (c.clean_technology_alternative == nullptr && via_clean(c, def)) {
        c.clean_technology_alternative = def;
      }
    }
    if (c.ap == nullptr) {
      continue;
    }
    for (int cuts = 1; c.ap->hasViaDef(cuts); cuts++) {
      for (const frViaDef* def : c.ap->getViaDefs(cuts)) {
        if (def == c.def) {
          continue;
        }
        c.alternatives++;
        if (c.clean_alternative == nullptr && via_clean(c, def)) {
          c.clean_alternative = def;
        }
      }
    }
  }
  int64_t at_access_point = 0;
  int64_t unclean = 0;
  int64_t unclean_at_access_point = 0;
  int64_t unclean_first_definition = 0;
  int64_t with_clean_alternative = 0;
  int64_t without_alternative = 0;
  int64_t with_clean_technology_alternative = 0;
  for (const StartCheck& c : checks) {
    at_access_point += c.ap != nullptr;
    if (c.clean) {
      continue;
    }
    unclean++;
    if (c.ap != nullptr) {
      unclean_at_access_point++;
      unclean_first_definition
          += c.ap->hasViaDef() && c.ap->getViaDefs(1).front() == c.def;
    }
    with_clean_alternative += c.clean_alternative != nullptr;
    without_alternative += c.alternatives == 0;
    with_clean_technology_alternative
        += c.clean_technology_alternative != nullptr;
    logger_->report(
        "BonnRoute DR start check unclean: net {} via {} at ( {} {} ) access "
        "point {} alternatives {} clean alternative {} technology "
        "alternatives {} clean technology alternative {}",
        c.net->net->getName(),
        c.def->getName(),
        c.point.x(),
        c.point.y(),
        c.ap != nullptr ? 1 : 0,
        c.alternatives,
        c.clean_alternative != nullptr ? c.clean_alternative->getName()
                                       : std::string("-"),
        c.technology_alternatives,
        c.clean_technology_alternative != nullptr
            ? c.clean_technology_alternative->getName()
            : std::string("-"));
  }
  logger_->report(
      "BonnRoute DR start check: {} vias on own pins checked ({} at access "
      "points); {} unclean ({} at access points, {} with the access point's "
      "first one-cut definition); {} with a clean alternative definition, {} "
      "without an alternative definition; {} with a clean one-cut definition "
      "of the cut layer; {:.2f}s.",
      checks.size(),
      at_access_point,
      unclean,
      unclean_at_access_point,
      unclean_first_definition,
      with_clean_alternative,
      without_alternative,
      with_clean_technology_alternative,
      omp_get_wtime() - start);
}

int BonnRouteDRImpl::pinsWithoutContact(const NetData& net,
                                    const std::vector<OutWire>& wires) const
{
  // FlexDR's pin contacts (dr/FlexDR_conn.cpp buildPin2epMap, and the
  // worker's initNets_searchRepair_pin2epMap): every pin of the net with a
  // shape at a truncated path-segment end, or at a via marked bottom / top
  // connected, on that layer. writeNets truncates wire ends at the net's
  // pin points and marks vias at access points connected.
  std::vector<const frBlockObject*> contacted;
  frRegionQuery* rq = design_->getRegionQuery();
  auto add_pins = [&](const frLayerNum layer, const odb::Point& p) {
    forEachNetPinAt(
        rq, net.net, layer, p, [&](const frBlockObject* obj, const odb::Rect&) {
          contacted.push_back(obj);
        });
  };
  for (const OutWire& w : wires) {
    if (w.begin == w.end) {
      continue;
    }
    for (const auto& [layer, p] : net.pin_points) {
      if (layer == w.layer && (p == w.begin || p == w.end)) {
        add_pins(layer, p);
      }
    }
  }
  for (const OutVia& v : net.vias) {
    for (const frLayerNum layer :
         {v.def->getLayer1Num(), v.def->getLayer2Num()}) {
      if (atAccessPoint(net, layer, v.point)) {
        add_pins(layer, v.point);
      }
    }
  }
  if (net.keeps_input) {
    // Incremental calls (Fig. 9): the kept pin-to-pin paths stay in the
    // frNet and carry the contacts of the pins they join, by the same rule.
    for (const auto& shape : net.net->getShapes()) {
      if (shape->typeId() != frcPathSeg) {
        continue;
      }
      const auto* seg = static_cast<const frPathSeg*>(shape.get());
      const auto [b, e] = seg->getPoints();
      if (seg->getBeginStyle() == frcTruncateEndStyle) {
        add_pins(seg->getLayerNum(), b);
      }
      if (seg->getEndStyle() == frcTruncateEndStyle) {
        add_pins(seg->getLayerNum(), e);
      }
    }
    for (const auto& via : net.net->getVias()) {
      const frViaDef* def = via->getViaDef();
      const odb::Point o = via->getOrigin();
      if (via->isBottomConnected()
          || atAccessPoint(net, def->getLayer1Num(), o)) {
        add_pins(def->getLayer1Num(), o);
      }
      if (via->isTopConnected() || atAccessPoint(net, def->getLayer2Num(), o)) {
        add_pins(def->getLayer2Num(), o);
      }
    }
  }
  int missing = 0;
  auto check = [&](const frBlockObject* pin) {
    if (std::ranges::find(contacted, pin) == contacted.end()) {
      missing++;
    }
  };
  for (const frInstTerm* it : net.net->getInstTerms()) {
    check(it);
  }
  for (const frBTerm* bt : net.net->getBTerms()) {
    check(bt);
  }
  return missing;
}

bool BonnRouteDRImpl::nodeAllowed(const int net,
                              const frLayerNum layer,
                              const odb::Point& p) const
{
  bool ok = true;
  forEachNetPinAt(design_->getRegionQuery(),
                  nets_[net].net,
                  layer,
                  p,
                  [&](const frBlockObject* obj, const odb::Rect&) {
                    std::vector<br::RouteNode> aps;
                    accessPointsOf(obj, aps);
                    ok = ok
                         && std::ranges::find(aps,
                                              br::RouteNode{layer, toGrid(p)})
                                != aps.end();
                  });
  return ok;
}

void BonnRouteDRImpl::buildSameNetRules()
{
  const int num_z = static_cast<int>(layers_.size());
  same_net_rules_.assign(num_z, br::SameNetLayerRules());
  tau_.assign(num_z, 1);
  cleanup_layers_.assign(z_of_fr_.size(), br::CleanupLayer());
  for (int z = 0; z < num_z; z++) {
    const LayerInfo& info = layers_[z];
    frLayer* layer = info.layer;
    br::SameNetLayerRules rules;
    rules.width = info.width;
    frCoord step = 0;
    if (const frMinStepConstraint* c = layer->getMinStepConstraint()) {
      step = std::max(step, c->getMinStepLength());
    }
    for (const frLef58MinStepConstraint* c :
         layer->getLef58MinStepConstraints()) {
      step = std::max(step, c->getMinStepLength());
    }
    rules.min_step_length = step;
    rules.notch_spacing = spacing(z, info.width, info.width, 0);
    if (frAreaConstraint* area = layer->getAreaConstraint()) {
      rules.min_area = area->getMinArea();
    }
    // tau on the manufacturing grid; without a mapped rule the grid itself.
    const frCoord grid
        = std::max<frCoord>(1, design_->getTech()->getManufacturingGrid());
    br::MinimumSegmentLength m = br::minimumSegmentLength(
        rules, params_.offtrack_notch_tau, params_.offtrack_tau, grid);
    m.tau = (m.tau + grid - 1) / grid * grid;
    same_net_rules_[z] = rules;
    tau_[z] = m.tau;
    br::CleanupLayer& cl = cleanup_layers_[info.fr];
    cl.tau = m.tau;
    cl.half_width = info.width / 2;
    cl.rules = rules;
    cl.horizontal = info.horizontal;
    cl.grid = grid;
    cl.on_tracks = onTracksOnly(info.fr);
    if (params_.verbose && (params_.offtrack_access || params_.postprocess)) {
      logger_->report(
          "BonnRoute same-net rules {}: width {}, min step {}, notch {}, "
          "min area {}, tau {} (short edge {}, notch {}).",
          layer->getName(),
          rules.width,
          rules.min_step_length,
          rules.notch_spacing,
          rules.min_area,
          m.tau,
          m.from_short_edge,
          m.from_notch);
    }
  }
}

const frViaDef* BonnRouteDRImpl::viaDefAbove(const frLayerNum lower) const
{
  const int num_fr = static_cast<int>(z_of_fr_.size());
  if (lower < 0 || lower >= num_fr) {
    return nullptr;
  }
  const int z = z_of_fr_[lower];
  if (z >= 0) {
    return z + 1 < static_cast<int>(layers_.size()) ? layers_[z].up_via
                                                    : nullptr;
  }
  if (lower + 1 < num_fr) {
    frLayer* cut = design_->getTech()->getLayer(lower + 1);
    if (cut->getType() == odb::dbTechLayerType::CUT) {
      return cut->getDefaultViaDef();
    }
  }
  return nullptr;
}

bool BonnRouteDRImpl::pinShapes(const Term& term,
                            frLayerNum& layer,
                            std::vector<odb::Rect>& rects) const
{
  rects.clear();
  odb::Rect box;
  const frBlockObject* owner = nullptr;
  if (term.inst_term != nullptr) {
    box = term.inst_term->getBBox();
    owner = term.inst_term;
  } else if (term.bterm != nullptr) {
    box = term.bterm->getBBox();
    owner = term.bterm;
  } else {
    return false;
  }
  frRegionQuery* rq = design_->getRegionQuery();
  frTechObject* tech = design_->getTech();
  const int num_fr = static_cast<int>(z_of_fr_.size());
  const frLayerNum bottom = layers_.front().fr;
  for (frLayerNum fr = std::max(0, bottom - 2); fr < num_fr; fr++) {
    const bool usable = z_of_fr_[fr] >= 0
                        || (fr == bottom - 2
                            && tech->getLayer(fr)->getType()
                                   == odb::dbTechLayerType::ROUTING);
    if (!usable) {
      continue;
    }
    frRegionQuery::Objects<frBlockObject> result;
    rq->query(box, fr, result);
    for (const auto& [rect, obj] : result) {
      if (obj == owner) {
        rects.push_back(rect);
      }
    }
    if (!rects.empty()) {
      layer = fr;
      return true;
    }
  }
  return false;
}

// Pin access ignores corner spacing. Prefer another feasible access over
// a lower pad next to a foreign corner on the same cell.
bool BonnRouteDRImpl::pinViaCorner(const Term& term, const OutVia& v) const
{
  if (!term.inst_term) {
    return false;
  }
  const auto* inst = term.inst_term->getInst();
  const auto layer = v.def->getLayer1Num();
  frCoord spacing = 0;
  for (const auto* c : design_->getTech()
                           ->getLayer(layer)
                           ->getLef58CornerSpacingConstraints()) {
    if (c->getCornerType() == frCornerTypeEnum::CONVEX) {
      spacing = std::max(spacing, c->findMax());
    }
  }
  if (spacing <= 0) {
    return false;
  }
  const auto pad = frVia(v.def, v.point).getLayer1BBox();
  odb::Rect box;
  pad.bloat(spacing, box);
  frRegionQuery::Objects<frBlockObject> objects;
  design_->getRegionQuery()->query(box, layer, objects);
  for (const auto& [r, obj] : objects) {
    if (obj->typeId() == frcInstTerm) {
      const auto* other = static_cast<const frInstTerm*>(obj);
      if (other->getInst() != inst
          || other->getNet() == term.inst_term->getNet()) {
        continue;
      }
    } else if (obj->typeId() != frcInstBlockage
               || static_cast<const frInstBlockage*>(obj)->getInst() != inst) {
      continue;
    }
    const int dx = std::max(pad.xMin() - r.xMax(), r.xMin() - pad.xMax());
    const int dy = std::max(pad.yMin() - r.yMax(), r.yMin() - pad.yMax());
    if (dx > 0 && dy > 0 && std::max(dx, dy) < spacing) {
      return true;
    }
  }
  return false;
}

bool BonnRouteDRImpl::optionLegal(const AccessOption& option,
                              const int net,
                              const Worker* worker) const
{
  if (!usable(option.vertex, br::kWire, net)) {
    return false;
  }
  const Legality legality(*this, worker);
  std::vector<RShape> shapes;
  for (const OutWire& wire : option.wires) {
    shapes.push_back(wireShape(wire));
  }
  for (size_t k = 0; k < option.vias.size(); k++) {
    std::vector<RShape> via;
    viaShapes(option.vias[k], via);
    if (static_cast<int>(k) == option.pin_via) {
      // Pin access checked the pin-layer pad and the cut against the fixed
      // surroundings; they still meet other nets' routing and
      // reservations, and the top pad meets everything.
      if (routedConflicts(via[0], net) || routedConflicts(via[1], net)) {
        return false;
      }
      shapes.push_back(via.back());
    } else {
      shapes.insert(shapes.end(), via.begin(), via.end());
    }
  }
  return std::ranges::all_of(
      shapes, [&](const RShape& s) { return legality.allowedShape(s, net); });
}

bool BonnRouteDRImpl::routedConflicts(const RShape& shape, const int net) const
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return false;
  }
  const br::ShapeClassTable& classes = shape_classes_;
  const br::Coord reach = classes.reach(g);
  const br::Rect r = brRect(shape.rect);
  thread_local br::GridWindow pieces;
  shape_grid_.collect(
      g, r.bloated(reach, reach), pieces, /*need_known_rows=*/false);
  const br::PlacedShape placed{r, shapeClass(shape, g), 3};
  for (const br::GridPiece& p : pieces.pieces) {
    if (p.type == br::ShapeType::kBlockage || p.type == br::ShapeType::kPin
        || (p.owner == net && net >= 0)) {
      continue;
    }
    if (br::shapesViolate(
            classes, placed, br::PlacedShape{p.rect, p.cls, p.line_end_ends})) {
      return true;
    }
  }
  return false;
}

bool BonnRouteDRImpl::shapeExceedsLevel(const RShape& shape,
                                    const int net,
                                    const br::RipupLevel max_level) const
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return false;
  }
  const br::Rect r = brRect(shape.rect);
  if (checker_.shapeLevel(g, r, shapeClass(shape, g), 3, net) > max_level) {
    return true;
  }
  const int above = projectionLayer(g);
  if (above >= 0) {
    RShape projection = shape;
    projection.role = br::ShapeRole::kCutProjection;
    if (checker_.shapeLevel(above, r, shapeClass(projection, above), 3, net)
        > max_level) {
      return true;
    }
  }
  return false;
}

bool BonnRouteDRImpl::routedExceedsLevel(const RShape& shape,
                                     const int net,
                                     const br::RipupLevel max_level) const
{
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return false;
  }
  const br::ShapeClassTable& classes = shape_classes_;
  const br::Coord reach = classes.reach(g);
  const br::Rect r = brRect(shape.rect);
  thread_local br::GridWindow pieces;
  shape_grid_.collect(g, r.bloated(reach, reach), pieces);
  const br::PlacedShape placed{r, shapeClass(shape, g), 3};
  for (const br::GridPiece& p : pieces.pieces) {
    if (p.type == br::ShapeType::kBlockage || p.type == br::ShapeType::kPin
        || (p.owner == net && net >= 0)) {
      continue;
    }
    if (shape_grid_.level(p.type, p.owner) <= max_level) {
      continue;
    }
    if (br::shapesViolate(
            classes, placed, br::PlacedShape{p.rect, p.cls, p.line_end_ends})) {
      return true;
    }
  }
  return false;
}

bool BonnRouteDRImpl::optionRemovable(const AccessOption& option,
                                  const int net,
                                  const br::RipupLevel max_level) const
{
  for (const OutWire& wire : option.wires) {
    if (shapeExceedsLevel(wireShape(wire), net, max_level)) {
      return false;
    }
  }
  for (size_t k = 0; k < option.vias.size(); k++) {
    std::vector<RShape> via;
    viaShapes(option.vias[k], via);
    if (option.offtrack && static_cast<int>(k) == option.pin_via) {
      // Pin-layer pad and cut were checked against fixed shapes by pin access;
      // still reject conflicts with reservations or protected nets > max_level.
      if (routedExceedsLevel(via[0], net, max_level)
          || routedExceedsLevel(via[1], net, max_level)
          || shapeExceedsLevel(via.back(), net, max_level)) {
        return false;
      }
    } else if (!option.offtrack) {
      // Stub via: check top landing pad against max_level.
      if (shapeExceedsLevel(via.back(), net, max_level)) {
        return false;
      }
    } else {
      for (const RShape& s : via) {
        if (shapeExceedsLevel(s, net, max_level)) {
          return false;
        }
      }
    }
  }
  return true;
}

bool BonnRouteDRImpl::optionFitsAccessBox(const NetData& net,
                                      const AccessOption& opt,
                                      const br::TileBox& box,
                                      const int dilation) const
{
  const int cur_top = netTopLayer(net);
  const int new_top
      = std::min(opt.z + params_.layer_dilation, graph_.numLayers() - 1);
  if (new_top > cur_top) {
    return false;
  }
  const auto [x, y] = graph_.point(opt.vertex);
  const int tx = tileX(x);
  const int ty = tileY(y);
  const int margin = params_.guide_dilation + dilation + netHaloTiles(net);
  const br::TileBox opt_box{std::max(tx - margin, 0),
                            std::max(ty - margin, 0),
                            std::min(tx + margin, tiles_x_ - 1),
                            std::min(ty + margin, tiles_y_ - 1)};
  if (!box.contains(opt_box)) {
    return false;
  }
  // If the net uses narrow halos, do not admit an access option that introduces
  // a wide shape class (which would widen the required interaction halo).
  if (!net.wide_shapes) {
    std::vector<RShape> shapes;
    accessShapes(opt, shapes);
    for (const RShape& s : shapes) {
      const int g = gridLayer(s.layer);
      if (g < 0) {
        continue;
      }
      if (shape_classes_.wide(shapeClass(s, g))) {
        return false;
      }
      const int above = projectionLayer(g);
      if (above >= 0) {
        RShape projection = s;
        projection.role = br::ShapeRole::kCutProjection;
        if (shape_classes_.wide(shapeClass(projection, above))) {
          return false;
        }
      }
    }
  }
  return true;
}

void BonnRouteDRImpl::offTrackCatalogue(const int net,
                                    const Term& term,
                                    const Worker* worker,
                                    std::vector<AccessOption>& out,
                                    AccessStats& stats,
                                    const br::CatalogueVariant& variant) const
{
  const int extra_radius = variant.extra_radius;
  const bool algorithm3 = variant.algorithm3;
  // Paths kept per pin, and the preference for the access point pin access
  // chose (off in the variants with all access points alike).
  const int max_paths = params_.max_access_options * variant.paths_factor;
  const bool prefer_chosen_access_point
      = params_.offtrack_preferred_access_points && !variant.all_access_points;
  out.clear();
  stats.pins++;
  utl::Timer step_timer;
  auto empty = [&](int64_t& reason, const char* why) {
    reason++;
    stats.empty++;
    if (stats.empty_examples.size() < 10) {
      const std::string name = term.inst_term != nullptr
                                   ? term.inst_term->getName()
                               : term.bterm != nullptr ? term.bterm->getName()
                                                       : std::string("?");
      stats.empty_examples.push_back(name + " (" + why + ")");
    }
  };
  frLayerNum pin_layer = -1;
  std::vector<odb::Rect> pin;
  const bool from_aps = params_.offtrack_from_access_points;
  // Macro pins (e.g. fakeram45 metal3 pins) abut the macro's obstruction
  // on their layer and the next one: every path leaving the pin starts
  // inside the obstruction's spacing halo, so no tau-feasible path exists.
  // OpenROAD's pin access treats that abutment as intended; these pins keep
  // the access stubs unless offtrack_macro_pins is set.
  if (!params_.offtrack_macro_pins && term.inst_term != nullptr
      && term.inst_term->getInst()->getMaster()->getMasterType().isBlock()) {
    stats.pins--;
    stats.macro_pins++;
    return;
  }
  const int num_fr = static_cast<int>(z_of_fr_.size());
  const int num_z = static_cast<int>(layers_.size());
  // Sources (Sec. 4.3 paths "connecting it to on-track points"): the
  // pin's access points, or the whole pin with `from_aps` false.
  std::vector<AccessSource> aps;
  if (from_aps) {
    std::vector<AccessSource> all;
    accessSources(term, all);
    // Access points off the manufacturing grid would put the via and the
    // lines of the blockage grid off it.
    const frCoord mfg_grid
        = std::max<frCoord>(1, design_->getTech()->getManufacturingGrid());
    std::erase_if(all, [&](const AccessSource& a) {
      return a.point.x() % mfg_grid != 0 || a.point.y() % mfg_grid != 0;
    });
    const frLayerNum bottom = layers_.front().fr;
    for (const AccessSource& a : all) {
      const bool usable
          = (a.layer >= 0 && a.layer < num_fr && z_of_fr_[a.layer] >= 0)
            || (a.layer == bottom - 2 && a.via != nullptr
                && a.via->getLayer2Num() == bottom);
      if (usable && (pin_layer < 0 || a.layer < pin_layer)) {
        pin_layer = a.layer;
      }
    }
    for (const AccessSource& a : all) {
      if (a.layer == pin_layer
          && (z_of_fr_[a.layer] >= 0 || a.via != nullptr)) {
        aps.push_back(a);
        pin.emplace_back(a.point, a.point);
      }
    }
    // Apply the preference before shortest paths are deduplicated by
    // their on-track target. Otherwise only the bad access may survive.
    if (params_.repair_markers && aps.size() > 1) {
      bool clean = false;
      bool conflict = false;
      for (auto& a : aps) {
        a.corner = a.via && pinViaCorner(term, {a.via, a.point});
        clean |= !a.corner;
        conflict |= a.corner;
      }
      if (clean && conflict) {
        for (auto& a : aps) {
          a.preferred = !a.corner;
        }
      }
    }
    if (aps.empty()) {
      empty(stats.empty_no_pin, "no usable access point");
      return;
    }
  } else if (!pinShapes(term, pin_layer, pin)) {
    empty(stats.empty_no_pin, "no pin shape");
    return;
  }
  const int pin_z = z_of_fr_[pin_layer];
  frLayerNum upper = -1;
  if (pin_z >= 0) {
    if (pin_z + 1 < num_z) {
      upper = layers_[pin_z + 1].fr;
    }
  } else if (pin_layer + 2 < num_fr && z_of_fr_[pin_layer + 2] >= 0) {
    upper = pin_layer + 2;
  }
  const frViaDef* via = upper >= 0 ? viaDefAbove(pin_layer) : nullptr;
  if (via != nullptr && via->getLayer2Num() != upper) {
    via = nullptr;
  }
  // A pin layer without wires is used only at the access points, each with
  // its own via (points_only in the blockage grid).
  const bool points_only = from_aps && pin_z < 0;
  if (points_only) {
    via = nullptr;
  }
  const bool ap_vias
      = from_aps && upper >= 0 && std::ranges::any_of(aps, [&](const auto& a) {
          return a.via != nullptr && a.via->getLayer2Num() == upper;
        });
  // Search layers: the pin layer and the next routing layer (Sec. 4.3:
  // access paths "connecting it to on-track points within a small radius").
  std::vector<frLayerNum> frs{pin_layer};
  if (via != nullptr || ap_vias) {
    frs.push_back(upper);
  }
  odb::Rect pin_box;
  pin_box.mergeInit();
  for (const odb::Rect& r : pin) {
    pin_box.merge(r);
  }
  struct Target
  {
    int s;  // search layer
    int z;
    size_t vertex;
    odb::Point p;
  };
  std::vector<Target> targets;
  frCoord max_pitch = 0;
  br::GeoCoord max_tau = 1;
  for (size_t s = 0; s < frs.size(); s++) {
    const int z = z_of_fr_[frs[s]];
    if (z < 0) {
      continue;
    }
    max_pitch = std::max(max_pitch, layers_[z].pitch);
    max_tau = std::max(max_tau, tau_[z]);
    const br::TrackLayer& l = graph_.layers[z];
    const frCoord r
        = (params_.offtrack_radius + extra_radius) * layers_[z].pitch;
    const frCoord clo = (l.horizontal ? pin_box.yMin() : pin_box.xMin()) - r;
    const frCoord chi = (l.horizontal ? pin_box.yMax() : pin_box.xMax()) + r;
    const frCoord alo = (l.horizontal ? pin_box.xMin() : pin_box.yMin()) - r;
    const frCoord ahi = (l.horizontal ? pin_box.xMax() : pin_box.yMax()) + r;
    const int i0 = static_cast<int>(std::ranges::lower_bound(l.tracks, clo)
                                    - l.tracks.begin());
    const int j0 = static_cast<int>(std::ranges::lower_bound(l.positions, alo)
                                    - l.positions.begin());
    for (int i = i0; i < l.numTracks() && l.tracks[i] <= chi; i++) {
      for (int j = j0; j < l.numPositions() && l.positions[j] <= ahi; j++) {
        const size_t v = graph_.vertex(z, i, j);
        if (!usable(v, br::kWire, net)) {
          continue;
        }
        const auto [x, y] = l.point(i, j);
        targets.push_back({static_cast<int>(s), z, v, odb::Point(x, y)});
      }
    }
  }
  stats.target_seconds += step_timer.elapsed();
  if (targets.empty()) {
    empty(stats.empty_no_targets, "no usable on-track point");
    return;
  }
  step_timer.reset();
  odb::Rect area = pin_box;
  for (const Target& t : targets) {
    area.merge(odb::Rect(t.p, t.p));
  }
  const frCoord margin = 2 * max_tau + max_pitch;
  // Blockage-grid lines on the manufacturing grid: obstacles grow outward
  // to it (conservative), so every coordinate of Algorithm 3 (lines plus
  // multiples of tau, itself on the grid) is on it.
  const frCoord mfg
      = std::max<frCoord>(1, design_->getTech()->getManufacturingGrid());
  auto snap_out = [mfg](std::vector<br::Box>& boxes, const size_t from) {
    auto down = [mfg](const br::GeoCoord c) {
      return static_cast<br::GeoCoord>(c >= 0 ? c / mfg * mfg
                                              : -((-c + mfg - 1) / mfg) * mfg);
    };
    for (size_t k = from; k < boxes.size(); k++) {
      br::Box& b = boxes[k];
      b = {down(b.xlo), down(b.ylo), -down(-b.xhi), -down(-b.yhi)};
    }
  };
  std::vector<br::Box> window_box{toBox(area).bloated(margin)};
  snap_out(window_box, 0);
  const br::Box window = window_box.front();
  const Legality legality(*this, worker);
  br::BlockageGridInput grid_in;
  br::OffTrackRequest req;
  for (const frLayerNum fr : frs) {
    const int z = z_of_fr_[fr];
    br::OffTrackLayer layer;
    layer.wires = z >= 0;
    if (z >= 0) {
      const frCoord half = layers_[z].width / 2;
      legality.blockages(
          fr, window, net, {-half, -half, half, half}, layer.obstacles);
      snap_out(layer.obstacles, 0);
      // The on-track cost model: non-preferred wire costs the jog factor.
      // (Theorem 3.2 is checked with such axis weights as well.)
      const int64_t jog
          = params_.layer_blocked_track_costs
                ? std::max<int64_t>(1, graph_.layers[z].jog_factor / unit())
                : std::max(1, params_.jog_factor);
      layer.cost_x = layers_[z].horizontal ? 1 : jog;
      layer.cost_y = layers_[z].horizontal ? jog : 1;
    }
    // Layers without a track layer (the pin layer below the routing
    // layers) take the manufacturing grid: their lines at multiples of tau
    // are also lines of the adjacent layers (Algorithm 3), and tau = 1 put
    // wires of those layers off the grid.
    grid_in.layers.push_back({z >= 0 ? tau_[z] : mfg,
                              layer.obstacles,
                              points_only && fr == pin_layer});
    req.layers.push_back(std::move(layer));
  }
  std::vector<br::Box> via_blocks;
  std::array<RShape, 3> via_model{};
  if (via != nullptr) {
    const frVia v0(via, odb::Point(0, 0));
    via_model = {
        RShape{via->getLayer1Num(), v0.getLayer1BBox(), br::ShapeRole::kViaPad},
        RShape{via->getCutLayerNum(), v0.getCutBBox(), br::ShapeRole::kCut},
        RShape{
            via->getLayer2Num(), v0.getLayer2BBox(), br::ShapeRole::kViaPad}};
    for (const RShape& m : via_model) {
      legality.blockages(m.layer, window, net, toBox(m.rect), via_blocks);
    }
    snap_out(via_blocks, 0);
    grid_in.via_blockages.push_back(via_blocks);
  }
  for (const Target& t : targets) {
    grid_in.points.push_back(toGrid(t.p));
  }
  if (from_aps) {
    for (const AccessSource& a : aps) {
      grid_in.points.push_back(toGrid(a.point));
    }
  } else {
    for (const odb::Rect& r : pin) {
      grid_in.borders.push_back(toBox(r));
    }
  }
  grid_in.borders.push_back(window);
  // Every line is on the manufacturing grid (see snap_out); with tau at most
  // the grid unit the Hanan lines suffice (D9). A layer whose wires stay on
  // tracks needs its tracks inside the window as lines: a path may run
  // along a track that holds no target.
  // `algorithm3`: the grid, states and ties of offtrack_hanan_grid 0.
  const bool hanan = params_.offtrack_hanan_grid && !algorithm3;
  grid_in.grid_unit = hanan ? mfg : 0;
  if (hanan) {
    for (const frLayerNum fr : frs) {
      const int z = z_of_fr_[fr];
      if (z < 0 || !onTracksOnly(fr)) {
        continue;
      }
      const br::TrackLayer& l = graph_.layers[z];
      const br::GeoCoord lo = l.horizontal ? window.ylo : window.xlo;
      const br::GeoCoord hi = l.horizontal ? window.yhi : window.xhi;
      for (auto it = std::ranges::lower_bound(l.tracks, lo);
           it != l.tracks.end() && *it <= hi;
           ++it) {
        grid_in.borders.push_back(
            l.horizontal ? br::Box{window.xlo, *it, window.xhi, *it}
                         : br::Box{*it, window.ylo, *it, window.yhi});
      }
    }
  }
  stats.blockage_seconds += step_timer.elapsed();
  step_timer.reset();
  const std::vector<br::BlockageGridLayer> grid
      = br::buildBlockageGrid(grid_in);
  stats.grid_seconds += step_timer.elapsed();
  if (params_.offtrack_access_stats) {
    // M3 (c): lines and vertices inside the window, of this grid and of the
    // other one (Hanan lines / Algorithm 3).
    auto count = [&window](const std::vector<br::BlockageGridLayer>& layers,
                           int64_t& lines,
                           int64_t& vertices) {
      for (const br::BlockageGridLayer& l : layers) {
        const int64_t nx = std::ranges::count_if(l.xs, [&](br::GeoCoord x) {
          return x >= window.xlo && x <= window.xhi;
        });
        const int64_t ny = std::ranges::count_if(l.ys, [&](br::GeoCoord y) {
          return y >= window.ylo && y <= window.yhi;
        });
        lines += nx + ny;
        vertices += nx * ny;
      }
    };
    int64_t unused = 0;
    count(grid, stats.grid_lines, unused);
    br::BlockageGridInput other = grid_in;
    other.grid_unit = grid_in.grid_unit > 0 ? 0 : mfg;
    count(br::buildBlockageGrid(other),
          stats.grid_lines_other,
          stats.grid_vertices_other);
  }
  for (size_t s = 0; s < frs.size(); s++) {
    req.layers[s].grid = grid[s];
  }
  req.window = window;
  // Access points pin access did not choose start with the stubs' penalty
  // (pin_cost pitches), so their paths enter the catalogue only where they
  // reach targets the chosen one does not.
  const int64_t ap_penalty = static_cast<int64_t>(params_.pin_cost)
                             * std::max<frCoord>(max_pitch, 1);
  if (from_aps) {
    for (const AccessSource& a : aps) {
      const int64_t c
          = prefer_chosen_access_point && !a.preferred ? ap_penalty : 0;
      req.sources.push_back({0, toBox(odb::Rect(a.point, a.point)), c});
    }
  } else {
    for (const odb::Rect& r : pin) {
      req.sources.push_back({0, toBox(r)});
    }
  }
  for (size_t k = 0; k < targets.size(); k++) {
    req.targets.push_back(
        {targets[k].s, toGrid(targets[k].p), static_cast<int>(k)});
  }
  // The search ranks paths by length (Theorem 3.2); a via counts as one
  // wire width, a tie-breaker. The option's cost below uses the on-track
  // cost model.
  req.via_cost = layers_[z_of_fr_[frs.back()]].width;
  // The nearest on-track points; some may fail the exact checks below.
  req.max_targets = 2 * max_paths;
  req.merge_direction_states = hanan;
  req.on_track_ties = params_.offtrack_on_track_ties && !algorithm3;
  for (size_t s = 0; s < frs.size(); s++) {
    const int z = z_of_fr_[frs[s]];
    if (z >= 0) {
      req.layers[s].tie_tracks = &graph_.layers[z].tracks;
      req.layers[s].horizontal = graph_.layers[z].horizontal;
    }
  }
  // On layers whose wires must stay on tracks in the preferred direction
  // (Sec. 3.8: "removing edges that induce a violation"), only planar arcs
  // along a track remain.
  for (size_t s = 0; s < frs.size(); s++) {
    if (onTracksOnly(frs[s]) && z_of_fr_[frs[s]] >= 0) {
      const br::TrackLayer& l = graph_.layers[z_of_fr_[frs[s]]];
      req.layers[s].tracks = &l.tracks;
      req.layers[s].horizontal = l.horizontal;
    }
  }
  req.via_allowed = [&](int lower, const br::GridPoint& p) {
    if (lower == 0) {
      // An access point's own via: pin access checked its pin-layer pad
      // and cut; its top pad must meet the routing space.
      for (const AccessSource& a : aps) {
        if (a.via != nullptr && a.via->getLayer2Num() == upper
            && toGrid(a.point) == p) {
          std::vector<RShape> shapes;
          viaShapes({a.via, a.point}, shapes);
          return !routedConflicts(shapes[0], net)
                 && !routedConflicts(shapes[1], net)
                 && legality.allowedShape(shapes[2], net);
        }
      }
    }
    if (via == nullptr) {
      return false;
    }
    for (const br::Box& b : via_blocks) {
      if (b.containsOpen(p.x, p.y)) {
        return false;
      }
    }
    for (RShape m : via_model) {
      m.rect.moveDelta(p.x, p.y);
      if (!legality.allowedShape(m, net)) {
        return false;
      }
    }
    return true;
  };
  utl::Timer timer;
  // One search per thread; its buffers are reused across pins.
  thread_local br::OffTrackSearch search;
  const br::OffTrackResult res = search.run(req);
  stats.search_seconds += timer.elapsed();
  stats.searches++;
  stats.grid_vertices += res.grid_vertices;
  stats.search_states += res.states;
  stats.settled += res.settled;
  step_timer.reset();
  for (const br::OffTrackPath& path : res.paths) {
    const Target& target = targets[path.target_id];
    // Every node is on the manufacturing grid (all blockage-grid lines are);
    // a path that is not would be an Off Grid violation for drt.
    if (std::ranges::any_of(path.nodes, [mfg](const br::RouteNode& n) {
          return n.p.x % mfg != 0 || n.p.y % mfg != 0;
        })) {
      stats.offgrid_rejected++;
      continue;
    }
    AccessOption opt;
    opt.offtrack = true;
    opt.vertex = target.vertex;
    opt.z = target.z;
    for (const br::RouteNode& n : path.nodes) {
      opt.route.push_back({frs[n.layer], n.p});
    }
    Cost cost = 0;
    for (size_t k = 0; k + 1 < opt.route.size(); k++) {
      const br::RouteNode& a = opt.route[k];
      const br::RouteNode& b = opt.route[k + 1];
      if (a.layer != b.layer) {
        const frLayerNum lower = std::min(a.layer, b.layer);
        const frViaDef* def = viaDefAbove(lower);
        if (lower == pin_layer) {
          for (const AccessSource& ap : aps) {
            if (ap.via != nullptr && toGrid(ap.point) == a.p) {
              def = ap.via;
              opt.pin_via = static_cast<int>(opt.vias.size());
              break;
            }
          }
        }
        opt.vias.push_back({def, toPoint(a.p)});
        const int lz = z_of_fr_[lower];
        cost += lz >= 0 ? graph_.via_cost[lz]
                        : (params_.layer_blocked_track_costs
                                   && !graph_.via_cost.empty()
                               ? graph_.via_cost[0]
                               : static_cast<Cost>(params_.via_cost)
                                     * layers_[0].pitch * unit());
        continue;
      }
      if (a.p == b.p) {
        continue;
      }
      const int z = z_of_fr_[a.layer];
      opt.wires.push_back({a.layer, toPoint(a.p), toPoint(b.p)});
      const Cost len = std::abs(a.p.x - b.p.x) + std::abs(a.p.y - b.p.y);
      const bool preferred = (a.p.y == b.p.y) == layers_[z].horizontal;
      cost += preferred ? len * unit()
                        : (params_.layer_blocked_track_costs
                               ? len * graph_.layers[z].jog_factor
                               : len * params_.jog_factor * unit());
    }
    if (from_aps && prefer_chosen_access_point && !opt.route.empty()) {
      for (const AccessSource& a : aps) {
        if (toGrid(a.point) == opt.route.front().p && !a.preferred) {
          cost += static_cast<Cost>(params_.pin_cost) * layers_[0].pitch
                  * unit();
          break;
        }
      }
    }
    opt.cost = cost;
    if (opt.route.size() == 1 || opt.route[1].layer == opt.route[0].layer) {
      opt.planar = true;
      opt.ap = toPoint(opt.route[0].p);
      opt.ap_layer = opt.route[0].layer;
    }
    // Catalogue paths are DRC clean (Sec. 4.3): every shape against the
    // routing space, and no notch within a layer.
    if (!optionLegal(opt, net, worker)) {
      stats.drc_rejected++;
      continue;
    }
    bool notch = false;
    for (size_t k = 0; k < opt.route.size() && !notch;) {
      size_t e = k;
      std::vector<br::GridPoint> run{opt.route[k].p};
      while (e + 1 < opt.route.size()
             && opt.route[e + 1].layer == opt.route[k].layer) {
        e++;
        run.push_back(opt.route[e].p);
      }
      const int z = z_of_fr_[opt.route[k].layer];
      if (z >= 0 && run.size() >= 4) {
        notch
            = br::pathViolations(run, tau_[z], same_net_rules_[z]).notches > 0;
      }
      k = e + 1;
    }
    if (notch) {
      stats.same_net_rejected++;
      continue;
    }
    out.push_back(std::move(opt));
    if (static_cast<int>(out.size()) >= max_paths) {
      break;
    }
  }
  stats.check_seconds += step_timer.elapsed();
  stats.paths += static_cast<int64_t>(out.size());
  if (out.empty()) {
    if (res.paths.empty()) {
      empty(stats.empty_no_path, "no tau-feasible path");
    } else {
      empty(stats.empty_rejected, "all paths rejected");
    }
  }
}

void BonnRouteDRImpl::candidateOf(const AccessOption& option,
                              const int net,
                              br::AccessCandidate& candidate) const
{
  candidate = br::AccessCandidate();
  candidate.length = option.cost;
  candidate.end_layer = option.z;
  const auto [ex, ey] = graph_.point(option.vertex);
  candidate.end = {ex, ey};
  // Tracks the path blocks for wires of other nets.
  std::vector<RShape> shapes;
  accessShapes(option, shapes);
  for (const RShape& s : shapes) {
    const int z = s.layer >= 0 && s.layer < static_cast<int>(z_of_fr_.size())
                      ? z_of_fr_[s.layer]
                      : -1;
    if (z < 0) {
      continue;
    }
    const br::TrackLayer& l = graph_.layers[z];
    const frCoord w = layers_[z].width;
    const frCoord sp = spacing(z, s.rect.minDXDY(), w, s.rect.maxDXDY());
    const frCoord lo
        = (l.horizontal ? s.rect.yMin() : s.rect.xMin()) - sp - w / 2;
    const frCoord hi
        = (l.horizontal ? s.rect.yMax() : s.rect.xMax()) + sp + w / 2;
    auto it = std::ranges::upper_bound(l.tracks, lo);
    for (; it != l.tracks.end() && *it < hi; ++it) {
      candidate.blocked_tracks.push_back(
          (static_cast<int64_t>(z) << 32)
          | static_cast<int64_t>(it - l.tracks.begin()));
    }
  }
  std::ranges::sort(candidate.blocked_tracks);
  candidate.blocked_tracks.erase(
      std::ranges::unique(candidate.blocked_tracks).begin(),
      candidate.blocked_tracks.end());
  // On-track continuation directions at the endpoint: along the track both
  // ways and the via up.
  int z, i, j;
  graph_.decode(option.vertex, z, i, j);
  const br::TrackLayer& l = graph_.layers[z];
  int feasible = 0;
  const size_t v = option.vertex;
  if (j + 1 < l.numPositions() && usable(v, br::kWireEdge, net)
      && usable(graph_.vertex(z, i, j + 1), br::kWire, net)) {
    feasible++;
  }
  if (j > 0) {
    const size_t p = graph_.vertex(z, i, j - 1);
    if (usable(p, br::kWireEdge, net) && usable(p, br::kWire, net)) {
      feasible++;
    }
  }
  if (z + 1 < graph_.numLayers() && l.up_track[j] >= 0 && l.up_pos[i] >= 0) {
    const size_t u = graph_.vertex(z + 1, l.up_track[j], l.up_pos[i]);
    if (usable(v, br::kViaUpPad, net) && usable(v, br::kCutUp, net)
        && usable(u, br::kViaDownPad, net)) {
      feasible++;
    }
  }
  candidate.missing_directions = 3 - feasible;
}

std::vector<int> BonnRouteDRImpl::choosePrimaries(
    const std::vector<const std::vector<AccessOption>*>& catalogues,
    const std::vector<int>& nets,
    AccessStats& stats) const
{
  utl::Timer selection_timer;
  const int n = static_cast<int>(catalogues.size());
  br::SelectionInput in;
  in.pins.resize(n);
  std::vector<std::vector<std::vector<RShape>>> shapes(n);
  for (int p = 0; p < n; p++) {
    int group = p;
    for (int q = 0; q < p; q++) {
      if (nets[q] == nets[p]) {
        group = in.group[q];
        break;
      }
    }
    in.group.push_back(group);
    for (const AccessOption& opt : *catalogues[p]) {
      br::AccessCandidate c;
      candidateOf(opt, nets[p], c);
      in.pins[p].push_back(std::move(c));
      shapes[p].emplace_back();
      accessShapes(opt, shapes[p].back());
    }
  }
  // Candidate shapes classified once, as Legality::conflict classifies
  // them (role kFixed, no line-end ends), with their grid layer and the
  // layer's rule reach: shapes farther apart than the reach in x or y
  // never violate a rule of the layer (ShapeClassTable::ruleReach).
  struct ConflictShape
  {
    frLayerNum layer;
    int grid_layer;
    br::Coord reach;
    br::PlacedShape placed;
  };
  std::vector<std::vector<std::vector<ConflictShape>>> classified(n);
  for (int p = 0; p < n; p++) {
    classified[p].resize(shapes[p].size());
    for (size_t c = 0; c < shapes[p].size(); c++) {
      for (const RShape& s : shapes[p][c]) {
        const int g = gridLayer(s.layer);
        if (g < 0) {
          continue;
        }
        const RShape fixed{s.layer, s.rect};
        classified[p][c].push_back(
            {s.layer,
             g,
             shape_classes_.reach(g),
             br::PlacedShape{brRect(s.rect), shapeClass(fixed, g), 0}});
      }
    }
  }
  in.conflict = [&](int pa, int ca, int pb, int cb) {
    for (const ConflictShape& a : classified[pa][ca]) {
      for (const ConflictShape& b : classified[pb][cb]) {
        if (a.layer != b.layer) {
          continue;
        }
        const br::Rect& ra = a.placed.rect;
        const br::Rect& rb = b.placed.rect;
        const int64_t gx = std::max<int64_t>(
            {0, int64_t{rb.xlo} - ra.xhi, int64_t{ra.xlo} - rb.xhi});
        const int64_t gy = std::max<int64_t>(
            {0, int64_t{rb.ylo} - ra.yhi, int64_t{ra.ylo} - rb.yhi});
        if (gx > a.reach || gy > a.reach) {
          continue;
        }
        if (br::shapesViolate(shape_classes_, a.placed, b.placed)) {
          return true;
        }
      }
    }
    return false;
  };
  const Cost pitch_unit = static_cast<Cost>(layers_[0].pitch) * unit();
  in.weights.track = params_.access_track_weight * pitch_unit;
  in.weights.direction = params_.access_direction_weight * pitch_unit;
  in.weights.spread
      = static_cast<int64_t>(params_.access_spread_weight) * unit();
  in.weights.spread_distance = 2 * layers_[0].pitch;
  in.node_limit = params_.access_node_limit;
  const br::SelectionResult r = br::selectConflictFree(in);
  stats.selections++;
  stats.selection_nodes += r.nodes;
  stats.selection_optimal += r.optimal;
  stats.selection_seconds += selection_timer.elapsed();
  return r.choice;
}

void BonnRouteDRImpl::buildOffTrackAccess(const std::vector<char>& pre_skip)
{
  utl::Timer timer;
  frBlock* block = design_->getTopBlock();
  frRegionQuery* rq = design_->getRegionQuery();
  AccessStats& stats = access_stats_;
  AccessPhases& phases = access_phases_;
  utl::Timer phase_timer;
  // Pins of the terms (same order as buildAccess).
  std::unordered_map<const frInstTerm*, std::pair<int, int>> term_of;
  std::vector<std::pair<int, int>> bterm_terms;
  for (NetData& net : nets_) {
    if (pre_skip[net.id]) {
      continue;
    }
    size_t t = 0;
    for (frInstTerm* it : net.net->getInstTerms()) {
      net.terms[t].inst_term = it;
      term_of[it] = {net.id, static_cast<int>(t)};
      t++;
    }
    for (frBTerm* bt : net.net->getBTerms()) {
      net.terms[t].bterm = bt;
      bterm_terms.emplace_back(net.id, static_cast<int>(t));
      t++;
    }
  }
  // Instances with access pins and their circuit signatures (Sec. 4.3:
  // "Expanding the bounding area of an instance of a circuit and taking
  // all shapes influencing this area and the track coordinates into
  // account, we can identify geometrically equal situations").
  struct InstanceAccess
  {
    frInst* inst = nullptr;
    std::vector<std::pair<int, int>> terms;  // (net, term) per access pin
    std::vector<int> pin_index;
    br::Isometry place;
    std::vector<int64_t> signature;
    int cls = -1;
  };
  std::vector<InstanceAccess> instances;
  for (const auto& inst : block->getInsts()) {
    InstanceAccess ia;
    ia.inst = inst.get();
    int k = 0;
    for (const auto& it : inst->getInstTerms()) {
      auto f = term_of.find(it.get());
      if (f != term_of.end()) {
        ia.terms.push_back(f->second);
        ia.pin_index.push_back(k);
      }
      k++;
    }
    if (!ia.terms.empty()) {
      ia.place = isometryOf(inst->getTransform());
      instances.push_back(std::move(ia));
    }
  }
  phases.pin_map = phase_timer.elapsed();
  phase_timer.reset();
  const int num_z = static_cast<int>(layers_.size());
  frCoord max_pitch = 0;
  br::GeoCoord max_tau = 1;
  for (int z = 0; z < std::min(num_z, 3); z++) {
    max_pitch = std::max(max_pitch, layers_[z].pitch);
    max_tau = std::max(max_tau, tau_[z]);
  }
  // Reach of a pin's search: targets within the radius, the window margin
  // (2 tau + pitch) and the spacing plus model extent of the obstacles that
  // can enter the window (at most two pitches).
  // Sec. 4.3: "Expanding the bounding area of an instance ... and taking
  // all shapes influencing this area and the track coordinates into
  // account". The area is the instance box plus access_class_margin
  // pitches; access paths reaching beyond it are re-checked at each member
  // (mapped paths illegal there are dropped and the pin's catalogue is
  // generated again if none remains).
  const frCoord halo = params_.access_class_margin * max_pitch;
  const frLayerNum bottom = layers_.front().fr;
  // Layers that influence access paths: up to the cut above the lowest
  // track layer (the search uses the pin layer and the next routing layer).
  const frLayerNum sig_top = layers_.front().fr + 1;
  // Signature components left out by the M3 ablation (bits): pin net
  // groups, preferred access point marks, shapes not of the instance,
  // tracks.
  enum SignatureAblation
  {
    kAblateNetGroups = 1,
    kAblatePreferred = 2,
    kAblateForeignShapes = 4,
    kAblateTracks = 8
  };
  auto owned_by = [](const frBlockObject* obj, const frInst* inst) {
    if (obj->typeId() == frcInstTerm) {
      return static_cast<const frInstTerm*>(obj)->getInst() == inst;
    }
    if (obj->typeId() == frcInstBlockage) {
      return static_cast<const frInstBlockage*>(obj)->getInst() == inst;
    }
    return false;
  };
  auto instance_signature = [&](const InstanceAccess& ia,
                                const int k,
                                const int ablation) {
    br::CircuitSignature sig(ia.place.inverse());
    odb::Rect window = ia.inst->getBBox();
    window.bloat(halo, window);
    std::vector<int> groups;
    for (size_t p = 0; p < ia.terms.size(); p++) {
      int g = static_cast<int>(p) + 1;
      for (size_t q = 0; q < p; q++) {
        if (ia.terms[q].first == ia.terms[p].first) {
          g = groups[q];
          break;
        }
      }
      if (ablation & kAblateNetGroups) {
        g = 1;
      }
      groups.push_back(g);
      sig.addPin(ia.pin_index[p], g);
      if (params_.offtrack_from_access_points) {
        // The access points the catalogue paths start at (label -1 - p).
        std::vector<AccessSource> aps;
        accessSources(nets_[ia.terms[p].first].terms[ia.terms[p].second], aps);
        for (const AccessSource& a : aps) {
          const bool preferred = a.preferred || (ablation & kAblatePreferred);
          sig.addShape(a.layer,
                       {a.point.x(), a.point.y(), a.point.x(), a.point.y()},
                       (preferred ? -1 : -1001) - static_cast<int>(p));
        }
      }
    }
    for (frLayerNum fr = std::max(0, bottom - 2); fr <= sig_top; fr++) {
      frRegionQuery::Objects<frBlockObject> result;
      rq->query(window, fr, result);
      for (const auto& [rect, obj] : result) {
        if ((ablation & kAblateForeignShapes) && !owned_by(obj, ia.inst)) {
          continue;
        }
        frNet* owner_net = nullptr;
        if (obj->typeId() == frcInstTerm) {
          owner_net = static_cast<frInstTerm*>(obj)->getNet();
        } else if (obj->typeId() == frcBTerm) {
          owner_net = static_cast<frBTerm*>(obj)->getNet();
        }
        int label = 0;
        if (owner_net != nullptr) {
          auto it = net_index_.find(owner_net);
          for (size_t p = 0; it != net_index_.end() && p < ia.terms.size();
               p++) {
            if (ia.terms[p].first == it->second) {
              label = groups[p];
              break;
            }
          }
        }
        const odb::Rect clipped = rect.intersect(window);
        sig.addShape(fr, toBox(clipped), label);
      }
      const frViaDef* via = viaDefAbove(fr);
      if (via != nullptr) {
        const frVia v0(via, odb::Point(0, 0));
        sig.addVia(fr,
                   {{via->getLayer1Num(), toBox(v0.getLayer1BBox())},
                    {via->getCutLayerNum(), toBox(v0.getCutBBox())},
                    {via->getLayer2Num(), toBox(v0.getLayer2BBox())}});
      }
    }
    // Tracks of the search layers and the layer above (its tracks are the
    // positions of the lowest track layer); higher layers' track phases
    // relative to the cell do not influence access and only split classes.
    for (int z = 0; z < std::min(num_z, 2) && !(ablation & kAblateTracks);
         z++) {
      const br::TrackLayer& l = graph_.layers[z];
      const frCoord lo = l.horizontal ? window.yMin() : window.xMin();
      const frCoord hi = l.horizontal ? window.yMax() : window.xMax();
      for (auto it = std::ranges::lower_bound(l.tracks, lo);
           it != l.tracks.end() && *it <= hi;
           ++it) {
        sig.addTrack(z, l.horizontal, *it);
      }
    }
    sig.addValue(halo);
    sig.addValue(params_.offtrack_radius);
    if (!params_.access_classes) {
      sig.addValue(k);
    }
    return sig.finish();
  };
  const int threads = static_cast<int>(workers_.size());
  // D10: catalogues per pin class (key of the pin's own search inputs)
  // instead of per circuit class.
  const bool pin_classes
      = params_.offtrack_pin_classes && params_.access_classes;
  // M3 (offtrack_access_stats): circuit classes with one signature
  // component left out, and the pin-key classes, without changing results.
  const bool shadow_stats = params_.offtrack_access_stats;
  std::array<int64_t, 4> ablated_classes{};
  if (!pin_classes || shadow_stats) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      instances[k].signature = instance_signature(instances[k], k, 0);
    }
  }
  if (shadow_stats) {
    for (int a = 0; a < 4; a++) {
      std::vector<std::vector<int64_t>> ablated(instances.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
      for (int k = 0; k < static_cast<int>(instances.size()); k++) {
        ablated[k] = instance_signature(instances[k], k, 1 << a);
      }
      br::CircuitClassTable table;
      for (const std::vector<int64_t>& sig : ablated) {
        table.classify(sig);
      }
      ablated_classes[a] = table.numClasses();
    }
  }
  phases.signatures = phase_timer.elapsed();
  phase_timer.reset();
  br::CircuitClassTable table;
  std::vector<int> representative;
  for (int k = 0; k < static_cast<int>(instances.size()) && !pin_classes;
       k++) {
    const auto [cls, is_new] = table.classify(instances[k].signature);
    instances[k].cls = cls;
    if (is_new) {
      representative.push_back(k);
    }
    instances[k].signature.clear();
    instances[k].signature.shrink_to_fit();
  }
  stats.instances = static_cast<int64_t>(instances.size());
  stats.classes = table.numClasses();
  if (shadow_stats && pin_classes) {
    br::CircuitClassTable full;
    for (const InstanceAccess& ia : instances) {
      full.classify(ia.signature);
    }
    stats.classes = full.numClasses();
  }
  phases.classification = phase_timer.elapsed();
  phase_timer.reset();
  // Catalogues and conflict-free solution of each class representative,
  // against fixed shapes and pins only (preprocessing).
  struct ClassData
  {
    std::vector<std::vector<AccessOption>> catalogues;
    std::vector<int> choice;
  };
  std::vector<ClassData> classes(representative.size());
  std::vector<AccessStats> class_stats(representative.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (int c = 0; c < static_cast<int>(representative.size()); c++) {
    const InstanceAccess& ia = instances[representative[c]];
    ClassData& cd = classes[c];
    cd.catalogues.resize(ia.terms.size());
    std::vector<const std::vector<AccessOption>*> cats;
    std::vector<int> nets;
    for (size_t p = 0; p < ia.terms.size(); p++) {
      const auto [net, t] = ia.terms[p];
      offTrackCatalogue(
          net, nets_[net].terms[t], nullptr, cd.catalogues[p], class_stats[c]);
      cats.push_back(&cd.catalogues[p]);
      nets.push_back(net);
    }
    cd.choice = choosePrimaries(cats, nets, class_stats[c]);
  }
  AccessStats class_total;
  for (const AccessStats& s : class_stats) {
    stats.add(s);
    class_total.add(s);
  }
  phases.class_catalogues = phase_timer.elapsed();
  phase_timer.reset();
  utl::Timer step_timer;
  // Per instance: map the class solution, check it against the routing
  // space (reservations of earlier instances), re-solve if needed, and
  // reserve the primary paths.
  auto map_option = [&](const AccessOption& in,
                        const br::Isometry& m,
                        const std::vector<AccessSource>& member_aps,
                        AccessOption& out) {
    out = in;
    for (br::RouteNode& n : out.route) {
      n.p = m.apply(n.p);
    }
    for (OutWire& w : out.wires) {
      w.begin = toPoint(m.apply(toGrid(w.begin)));
      w.end = toPoint(m.apply(toGrid(w.end)));
    }
    for (OutVia& v : out.vias) {
      v.point = toPoint(m.apply(toGrid(v.point)));
    }
    out.ap = toPoint(m.apply(toGrid(in.ap)));
    const auto [x, y] = graph_.point(in.vertex);
    const br::GridPoint e = m.apply(br::GridPoint{x, y});
    const br::TrackLayer& l = graph_.layers[in.z];
    const frCoord cross = l.horizontal ? e.y : e.x;
    const frCoord along = l.horizontal ? e.x : e.y;
    auto ti = std::ranges::lower_bound(l.tracks, cross);
    auto pj = std::ranges::lower_bound(l.positions, along);
    if (ti == l.tracks.end() || *ti != cross || pj == l.positions.end()
        || *pj != along) {
      return false;
    }
    out.vertex = graph_.vertex(in.z,
                               static_cast<int>(ti - l.tracks.begin()),
                               static_cast<int>(pj - l.positions.begin()));
    if (!params_.offtrack_from_access_points || out.route.empty()) {
      return true;
    }
    // The mapped start must be one of the member's access points (they are
    // in the signature; this also checks the via), with its via.
    const br::RouteNode& start = out.route.front();
    for (const AccessSource& a : member_aps) {
      if (a.layer == start.layer && toGrid(a.point) == start.p) {
        if (out.pin_via >= 0) {
          if (a.via == nullptr) {
            return false;
          }
          out.vias[out.pin_via].def = a.via;
        }
        return true;
      }
    }
    return false;
  };
  auto reserve_to = [&](NetData& net,
                        Term& term,
                        const int primary,
                        AccessStats& st,
                        Worker* local) {
    term.primary = primary;
    accessShapes(term.options[primary], term.reservation);
    setReservation(term, net.id, true, local);
    st.primaries++;
  };
  auto reserve = [&](NetData& net, Term& term, const int primary) {
    reserve_to(net, term, primary, stats, nullptr);
  };
  auto reserve_fallback_to
      = [&](NetData& net, Term& term, AccessStats& st, Worker* local) {
          // The previous access stubs: the first conflict-free one.
          st.fallback++;
          for (size_t o = 0; o < term.options.size(); o++) {
            std::vector<RShape> shapes;
            accessShapes(term.options[o], shapes);
            if (std::ranges::any_of(shapes, [&](const RShape& shape) {
                  return shapeConflicts(shape, net.id);
                })) {
              continue;
            }
            reserve_to(net, term, static_cast<int>(o), st, local);
            break;
          }
        };
  auto reserve_fallback = [&](NetData& net, Term& term) {
    reserve_fallback_to(net, term, stats, nullptr);
  };
  // Solves the pins against the current routing space: options that are
  // illegal now are kept in the catalogue (they may become feasible) but
  // cannot be primary.
  auto solve_with = [&](std::vector<std::vector<AccessOption>>& cats,
                        const std::vector<int>& nets,
                        AccessStats& st) {
    const int n = static_cast<int>(cats.size());
    std::vector<std::vector<AccessOption>> legal(n);
    std::vector<std::vector<int>> index(n);
    std::vector<const std::vector<AccessOption>*> ptrs;
    for (int p = 0; p < n; p++) {
      for (size_t o = 0; o < cats[p].size(); o++) {
        if (optionLegal(cats[p][o], nets[p], nullptr)) {
          legal[p].push_back(cats[p][o]);
          index[p].push_back(static_cast<int>(o));
        }
      }
      ptrs.push_back(&legal[p]);
    }
    std::vector<int> choice = choosePrimaries(ptrs, nets, st);
    for (int p = 0; p < n; p++) {
      choice[p] = choice[p] >= 0 ? index[p][choice[p]] : -1;
    }
    return choice;
  };
  auto solve = [&](std::vector<std::vector<AccessOption>>& cats,
                   const std::vector<int>& nets) {
    return solve_with(cats, nets, stats);
  };
  // offtrack_algorithm3_fallback: an instance whose selection leaves a pin
  // with a catalogue unassigned tries Algorithm 3 catalogues (equal costs,
  // other equal-cost paths) and keeps them if they assign more pins.
  auto algorithm3_fallback_with
      = [&](const InstanceAccess& ia,
            std::vector<std::vector<AccessOption>>& cats,
            std::vector<int>& choice,
            const std::vector<int>& nets,
            AccessStats& st) {
          // The Algorithm 3 fallback belongs to the Hanan grid;
          // offtrack_complete_selection adds the variants of
          // br::selectionCompletionVariants. The first selection that assigns
          // every pin with a catalogue is kept, else the one assigning the most
          // pins when that is more than now (br::bestSelectionAttempt).
          const bool fallback = params_.offtrack_algorithm3_fallback
                                && params_.offtrack_hanan_grid;
          const std::vector<br::CatalogueVariant> variants
              = br::selectionCompletionVariants(
                  fallback, params_.offtrack_complete_selection, 2);
          if (variants.empty()) {
            return;
          }
          const int n = static_cast<int>(cats.size());
          int assigned = 0;
          int with_catalogue = 0;
          for (int p = 0; p < n; p++) {
            assigned += choice[p] >= 0;
            with_catalogue += !cats[p].empty();
          }
          if (assigned >= with_catalogue) {
            return;
          }
          st.fallback_instances++;
          struct Attempt
          {
            std::vector<std::vector<AccessOption>> catalogues;
            std::vector<int> choice;
          };
          std::vector<Attempt> attempts;
          std::vector<int> attempt_assigned;
          for (const br::CatalogueVariant& variant : variants) {
            Attempt& attempt = attempts.emplace_back();
            attempt.catalogues.resize(n);
            for (int p = 0; p < n; p++) {
              const auto [net, t] = ia.terms[p];
              offTrackCatalogue(net,
                                nets_[net].terms[t],
                                nullptr,
                                attempt.catalogues[p],
                                st,
                                variant);
            }
            attempt.choice = solve_with(attempt.catalogues, nets, st);
            attempt_assigned.push_back(static_cast<int>(std::ranges::count_if(
                attempt.choice, [](const int c) { return c >= 0; })));
            if (attempt_assigned.back() >= with_catalogue) {
              break;
            }
          }
          const int kept = br::bestSelectionAttempt(
              with_catalogue, assigned, attempt_assigned);
          if (kept >= 0) {
            cats = std::move(attempts[kept].catalogues);
            choice = std::move(attempts[kept].choice);
            assigned = attempt_assigned[kept];
            st.completion_kept[std::min<size_t>(
                kept, st.completion_kept.size() - 1)]++;
            if (variants[kept] == br::CatalogueVariant{.algorithm3 = true}) {
              st.fallback_improved++;
            }
          }
          if (assigned >= with_catalogue) {
            st.completion_complete++;
          } else {
            st.completion_incomplete++;
          }
        };
  auto algorithm3_fallback = [&](const InstanceAccess& ia,
                                 std::vector<std::vector<AccessOption>>& cats,
                                 std::vector<int>& choice,
                                 const std::vector<int>& nets) {
    algorithm3_fallback_with(ia, cats, choice, nets, stats);
  };
  // D10 pin keys (also for the M3 statistics): per access pin, the inputs
  // of its own catalogue search that are equal between instances of a
  // master, in the instance's local frame. `environment` adds every other
  // shape in the pin's reach (the sampled comparison's test whether a
  // member sees exactly the representative's surroundings).
  std::vector<std::vector<int>> pin_class(instances.size());
  std::vector<std::pair<int, int>> pin_representative;
  std::vector<int> master_of(instances.size());
  // Search reach of a pin: targets within the radius, the window margin
  // (2 tau + pitch) and two pitches for obstacles entering the window.
  const frCoord pin_reach
      = (params_.offtrack_radius + 3) * max_pitch + 2 * max_tau;
  auto pin_key = [&](const InstanceAccess& ia,
                     const size_t p,
                     const int master,
                     const bool environment) {
    const auto [net, t] = ia.terms[p];
    const Term& term = nets_[net].terms[t];
    br::CircuitSignature key(ia.place.inverse());
    key.addValue(master);
    key.addValue(ia.pin_index[p]);
    key.addValue(environment ? 1 : 0);
    key.addValue(params_.offtrack_radius);
    key.addValue(params_.max_access_options);
    key.addValue(params_.layer_blocked_track_costs && !graph_.layers.empty()
                     ? graph_.layers[0].jog_factor / unit()
                     : params_.jog_factor);
    key.addValue(params_.pin_cost);
    key.addPin(ia.pin_index[p], 1);
    odb::Rect box = ia.inst->getBBox();
    if (params_.offtrack_from_access_points) {
      std::vector<AccessSource> aps;
      accessSources(term, aps);
      bool first = true;
      for (const AccessSource& a : aps) {
        const bool marked
            = params_.offtrack_preferred_access_points && !a.preferred;
        key.addShape(a.layer,
                     {a.point.x(), a.point.y(), a.point.x(), a.point.y()},
                     marked ? -2 : -1);
        if (a.via != nullptr) {
          const frVia v(a.via, a.point);
          key.addShape(a.via->getLayer1Num(), toBox(v.getLayer1BBox()), -3);
          key.addShape(a.via->getCutLayerNum(), toBox(v.getCutBBox()), -3);
          key.addShape(a.via->getLayer2Num(), toBox(v.getLayer2BBox()), -3);
        }
        const odb::Rect point(a.point, a.point);
        if (first) {
          box = point;
          first = false;
        } else {
          box.merge(point);
        }
      }
    }
    odb::Rect window = box;
    window.bloat(pin_reach, window);
    for (frLayerNum fr = std::max(0, bottom - 2); fr <= sig_top; fr++) {
      frRegionQuery::Objects<frBlockObject> result;
      rq->query(window, fr, result);
      for (const auto& [rect, obj] : result) {
        const bool own = owned_by(obj, ia.inst);
        if (!own && !environment) {
          continue;
        }
        const frNet* owner_net = nullptr;
        if (obj->typeId() == frcInstTerm) {
          owner_net = static_cast<const frInstTerm*>(obj)->getNet();
        } else if (obj->typeId() == frcBTerm) {
          owner_net = static_cast<const frBTerm*>(obj)->getNet();
        }
        const bool same_net
            = owner_net != nullptr && owner_net == nets_[net].net;
        key.addShape(fr,
                     toBox(rect.intersect(window)),
                     (own ? 1 : 3) + (same_net ? 1 : 0));
      }
      const frViaDef* via = viaDefAbove(fr);
      if (via != nullptr) {
        const frVia v0(via, odb::Point(0, 0));
        key.addVia(fr,
                   {{via->getLayer1Num(), toBox(v0.getLayer1BBox())},
                    {via->getCutLayerNum(), toBox(v0.getCutBBox())},
                    {via->getLayer2Num(), toBox(v0.getLayer2BBox())}});
      }
    }
    for (int z = 0; z < std::min(num_z, 2); z++) {
      const br::TrackLayer& l = graph_.layers[z];
      const frCoord lo = l.horizontal ? window.yMin() : window.xMin();
      const frCoord hi = l.horizontal ? window.yMax() : window.xMax();
      for (auto it = std::ranges::lower_bound(l.tracks, lo);
           it != l.tracks.end() && *it <= hi;
           ++it) {
        key.addTrack(z, l.horizontal, *it);
      }
    }
    return key.finish();
  };
  if (pin_classes || shadow_stats) {
    phase_timer.reset();
    std::unordered_map<const frMaster*, int> master_ids;
    for (size_t k = 0; k < instances.size(); k++) {
      const auto [it, inserted] = master_ids.emplace(
          instances[k].inst->getMaster(), static_cast<int>(master_ids.size()));
      master_of[k] = it->second;
    }
    std::vector<std::vector<std::vector<int64_t>>> keys(instances.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      const InstanceAccess& ia = instances[k];
      for (size_t p = 0; p < ia.terms.size(); p++) {
        keys[k].push_back(pin_key(ia, p, master_of[k], false));
      }
    }
    phases.signatures += phase_timer.elapsed();
    phase_timer.reset();
    br::CircuitClassTable pin_table;
    for (size_t k = 0; k < instances.size(); k++) {
      for (size_t p = 0; p < keys[k].size(); p++) {
        const auto [cls, is_new] = pin_table.classify(keys[k][p]);
        pin_class[k].push_back(cls);
        if (is_new) {
          pin_representative.emplace_back(static_cast<int>(k),
                                          static_cast<int>(p));
        }
      }
      keys[k].clear();
      keys[k].shrink_to_fit();
    }
    stats.pin_classes = pin_table.numClasses();
    phases.classification += phase_timer.elapsed();
    phase_timer.reset();
  }
  struct MemberData
  {
    std::vector<std::vector<AccessOption>> catalogues;
    std::vector<int> choice;
    bool is_rep = false;
  };
  auto resolve_and_reserve_parallel = [&](std::vector<MemberData>& members) {
    // Compute inclusive tile footprint per instance covering its bbox, all
    // prepared access options/stubs, fallback search radius and read+write
    // rule reaches (plus one tile for jog-edge pairs at tile borders).
    std::vector<std::array<int, 4>> tile_boxes(instances.size());
    std::vector<int> spans(instances.size(), 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      const InstanceAccess& ia = instances[k];
      odb::Rect box = ia.inst->getBBox();
      int max_z = std::min(1, num_z - 1);
      auto merge_opt = [&](const AccessOption& opt) {
        max_z = std::max(max_z, opt.z);
        for (const OutWire& w : opt.wires) {
          box.merge(odb::Rect(w.begin, w.begin));
          box.merge(odb::Rect(w.end, w.end));
        }
        for (const OutVia& v : opt.vias) {
          box.merge(odb::Rect(v.point, v.point));
        }
      };
      for (const std::vector<AccessOption>& cat : members[k].catalogues) {
        for (const AccessOption& opt : cat) {
          merge_opt(opt);
        }
      }
      for (const auto& [net_id, t] : ia.terms) {
        for (const AccessOption& opt : nets_[net_id].terms[t].options) {
          merge_opt(opt);
        }
      }
      int64_t access_need = 0;
      for (int g = 0; g < shape_classes_.numLayers(); g++) {
        if (g >= track_grid_layers_ || g <= 2 * max_z + 1) {
          access_need = std::max(access_need, need_by_grid_layer_[g]);
        }
      }
      frCoord layer_pitch = max_pitch;
      for (int z = 0; z <= std::min(max_z + 1, num_z - 1); z++) {
        layer_pitch = std::max(layer_pitch, layers_[z].pitch);
      }
      const int64_t reach_dbu
          = static_cast<int64_t>(params_.offtrack_radius + 5) * layer_pitch
            + 2 * max_tau + 2 * access_need + layer_pitch;
      const frCoord bloat = static_cast<frCoord>(std::min<int64_t>(
          reach_dbu, std::numeric_limits<frCoord>::max() / 4));
      box.bloat(bloat, box);
      const int tx0 = std::max(0, tileX(box.xMin()) - 1);
      const int ty0 = std::max(0, tileY(box.yMin()) - 1);
      const int tx1 = std::min(tiles_x_ - 1, tileX(box.xMax()) + 1);
      const int ty1 = std::min(tiles_y_ - 1, tileY(box.yMax()) + 1);
      tile_boxes[k] = {tx0, ty0, tx1, ty1};
      spans[k] = std::max(tx1 - tx0 + 1, ty1 - ty0 + 1);
    }
    int block_size = 6;
    if (!spans.empty()) {
      std::ranges::sort(spans);
      const int p90 = spans[spans.size() * 9 / 10];
      block_size = std::max(4, (2 * p90 + 1) & ~1);
    }
    const br::CheckerboardPlan plan
        = br::buildCheckerboardPlan(tile_boxes, block_size);
    const bool defer_fast_grid = params_.offtrack_parallel_setup == 2;
    if (defer_fast_grid) {
      resetDeferredDirtyTiles();
      fast_grid_deferred_ = true;
      deferred_fast_layers_.store(0, std::memory_order_relaxed);
    }
    auto process_instance = [&](const int k, AccessStats& st, Worker* local) {
      const InstanceAccess& ia = instances[k];
      MemberData& md = members[k];
      const int n = static_cast<int>(ia.terms.size());
      std::vector<int> nets;
      nets.reserve(n);
      for (const auto& [net, t] : ia.terms) {
        nets.push_back(net);
      }
      std::vector<std::vector<AccessOption>>& cats = md.catalogues;
      std::vector<int> choice = md.choice;
      bool reuse = true;
      for (int p = 0; p < n && reuse; p++) {
        reuse = choice[p] < 0
                    ? cats[p].empty()
                    : optionLegal(cats[p][choice[p]], nets[p], nullptr);
      }
      if (reuse) {
        st.class_reused += pin_classes || !md.is_rep;
      } else {
        st.reselected++;
        choice = solve_with(cats, nets, st);
      }
      algorithm3_fallback_with(ia, cats, choice, nets, st);
      for (int p = 0; p < n; p++) {
        const auto [net_id, t] = ia.terms[p];
        NetData& net = nets_[net_id];
        Term& term = net.terms[t];
        if (cats[p].empty()) {
          reserve_fallback_to(net, term, st, local);
          continue;
        }
        keepStubs(term, cats[p]);
        if (choice[p] >= 0) {
          reserve_to(net, term, choice[p], st, local);
        }
      }
      md = MemberData();
    };
    utl::Timer res_timer;
    for (const auto& round : plan.rounds) {
      std::vector<AccessStats> bin_stats(round.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
      for (int b = 0; b < static_cast<int>(round.size()); b++) {
        Worker& worker = workers_[omp_get_thread_num()];
        for (const int k : round[b]) {
          process_instance(k, bin_stats[b], &worker);
        }
      }
      for (const AccessStats& bs : bin_stats) {
        stats.add(bs);
      }
    }
    for (const int k : plan.remainder) {
      process_instance(k, stats, nullptr);
    }
    if (defer_fast_grid) {
      fast_grid_deferred_ = false;
      const uint64_t mask
          = deferred_fast_layers_.load(std::memory_order_relaxed);
      std::vector<uint8_t> touched(graph_.numLayers(), 0);
      for (int z = 0; z < graph_.numLayers() && z < 64; z++) {
        if ((mask & (uint64_t{1} << z)) != 0) {
          touched[z] = 1;
        }
      }
      rebuildFastGrid(&touched);
    }
    phases.member_reservations += res_timer.elapsed();
    if (params_.verbose) {
      size_t total_bins = 0;
      for (const auto& r : plan.rounds) {
        total_bins += r.size();
      }
      logger_->report(
          "BonnRoute off-track parallel setup (mode {}): block={} tiles, {} "
          "rounds ({} bins), {} serial remainder; {:.2f}s.",
          params_.offtrack_parallel_setup,
          block_size,
          plan.rounds.size(),
          total_bins,
          plan.remainder.size(),
          res_timer.elapsed());
    }
  };
  if (pin_classes) {
    // Catalogue of each pin class at its first pin, in that pin's own
    // surroundings (fixed shapes and pins), in parallel.
    phase_timer.reset();
    std::vector<std::vector<AccessOption>> pin_catalogue(
        pin_representative.size());
    std::vector<AccessStats> pin_stats(pin_representative.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (int c = 0; c < static_cast<int>(pin_representative.size()); c++) {
      const auto [k, p] = pin_representative[c];
      const auto [net, t] = instances[k].terms[p];
      offTrackCatalogue(
          net, nets_[net].terms[t], nullptr, pin_catalogue[c], pin_stats[c]);
    }
    for (const AccessStats& s : pin_stats) {
      stats.add(s);
      class_total.add(s);
    }
    phases.class_catalogues = phase_timer.elapsed();
    phase_timer.reset();
    // Per instance, in parallel and before any reservation: each pin maps
    // its class catalogue and keeps the paths legal here (or generates its
    // own catalogue), then the instance's conflict-free selection.
    std::vector<MemberData> members(instances.size());
    std::vector<AccessStats> member_stats(instances.size());
    const int sample = params_.offtrack_catalogue_sample;
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      const InstanceAccess& ia = instances[k];
      MemberData& md = members[k];
      AccessStats& ms = member_stats[k];
      const int n = static_cast<int>(ia.terms.size());
      md.catalogues.resize(n);
      std::vector<int> nets;
      for (const auto& [net, t] : ia.terms) {
        nets.push_back(net);
      }
      for (int p = 0; p < n; p++) {
        const auto [net, t] = ia.terms[p];
        const Term& term = nets_[net].terms[t];
        const int c = pin_class[k][p];
        const auto [rk, rp] = pin_representative[c];
        const std::vector<AccessOption>& source = pin_catalogue[c];
        std::vector<AccessOption>& cat = md.catalogues[p];
        if (rk == k && rp == p) {
          cat = source;
          continue;
        }
        const br::Isometry m
            = ia.place.compose(instances[rk].place.inverse());
        std::vector<AccessSource> member_aps;
        accessSources(term, member_aps);
        bool mapped = true;
        for (const AccessOption& opt : source) {
          AccessOption mo;
          if (!map_option(opt, m, member_aps, mo)) {
            mapped = false;
            break;
          }
          ms.mapped_options++;
          if (optionLegal(mo, net, nullptr)) {
            cat.push_back(std::move(mo));
          } else {
            ms.mapped_dropped++;
          }
        }
        const size_t needed = std::min<size_t>(
            static_cast<size_t>(params_.offtrack_regenerate), source.size());
        if (!mapped) {
          ms.mapping_failed++;
          offTrackCatalogue(net, term, nullptr, cat, ms);
          continue;
        }
        if (cat.size() < needed) {
          ms.member_regenerated++;
          offTrackCatalogue(net, term, nullptr, cat, ms);
          continue;
        }
        if (sample > 0 && (static_cast<int64_t>(k) * 31 + p) % sample == 0) {
          // Sampled comparison with the catalogue generated here.
          AccessStats own_stats;
          std::vector<AccessOption> own;
          offTrackCatalogue(net, term, nullptr, own, own_stats);
          auto pairs = [](const std::vector<AccessOption>& options) {
            std::vector<std::pair<size_t, Cost>> out;
            for (const AccessOption& o : options) {
              out.emplace_back(o.vertex, o.cost);
            }
            std::ranges::sort(out);
            return out;
          };
          const auto a = pairs(cat);
          const auto b = pairs(own);
          std::vector<std::pair<size_t, Cost>> only;
          std::ranges::set_difference(a, b, std::back_inserter(only));
          const bool mapped_only = !only.empty();
          only.clear();
          std::ranges::set_difference(b, a, std::back_inserter(only));
          const bool own_only = !only.empty();
          ms.sample_pins++;
          ms.sample_equal += a == b;
          ms.sample_mapped_only += mapped_only;
          ms.sample_own_only += own_only;
          const InstanceAccess& rep = instances[rk];
          if (pin_key(ia, p, master_of[k], true)
              == pin_key(rep, rp, master_of[rk], true)) {
            ms.sample_same_environment++;
            const br::Isometry linear = m.linear();
            if (linear.m00 == 1 && linear.m11 == 1 && linear.m01 == 0
                && linear.m10 == 0) {
              ms.sample_same_environment_translated++;
              ms.sample_same_environment_translated_unequal += a != b;
            }
          }
        }
      }
      std::vector<const std::vector<AccessOption>*> ptrs;
      for (const std::vector<AccessOption>& cat : md.catalogues) {
        ptrs.push_back(&cat);
      }
      md.choice = choosePrimaries(ptrs, nets, ms);
    }
    for (const AccessStats& s : member_stats) {
      stats.add(s);
    }
    phases.member_mapping = phase_timer.elapsed();
    phase_timer.reset();
    if (params_.offtrack_parallel_setup > 0) {
      resolve_and_reserve_parallel(members);
    } else {
      // In instance order: keep the selection where its primary paths are
      // legal against the reservations of earlier instances, else re-solve;
      // reserve.
      for (int k = 0; k < static_cast<int>(instances.size()); k++) {
        const InstanceAccess& ia = instances[k];
        MemberData& md = members[k];
        const int n = static_cast<int>(ia.terms.size());
        std::vector<int> nets;
        for (const auto& [net, t] : ia.terms) {
          nets.push_back(net);
        }
        std::vector<std::vector<AccessOption>>& cats = md.catalogues;
        std::vector<int> choice = md.choice;
        step_timer.reset();
        bool reuse = true;
        for (int p = 0; p < n && reuse; p++) {
          reuse = choice[p] < 0
                      ? cats[p].empty()
                      : optionLegal(cats[p][choice[p]], nets[p], nullptr);
        }
        phases.member_legality += step_timer.elapsed();
        if (reuse) {
          stats.class_reused++;
        } else {
          step_timer.reset();
          stats.reselected++;
          choice = solve(cats, nets);
          phases.member_solve += step_timer.elapsed();
        }
        step_timer.reset();
        algorithm3_fallback(ia, cats, choice, nets);
        for (int p = 0; p < n; p++) {
          const auto [net_id, t] = ia.terms[p];
          NetData& net = nets_[net_id];
          Term& term = net.terms[t];
          if (cats[p].empty()) {
            reserve_fallback(net, term);
            continue;
          }
          keepStubs(term, cats[p]);
          if (choice[p] >= 0) {
            reserve(net, term, choice[p]);
          }
        }
        phases.member_reservations += step_timer.elapsed();
        md = MemberData();
      }
    }
  } else if (params_.offtrack_parallel_setup > 0) {
    // Parallelize circuit-class member mapping, fixed-shape legality check,
    // initial conflict-free selection and checkerboard reservations.
    std::vector<MemberData> members(instances.size());
    std::vector<AccessStats> member_stats(instances.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      const InstanceAccess& ia = instances[k];
      const int rep = representative[ia.cls];
      const ClassData& cd = classes[ia.cls];
      MemberData& md = members[k];
      AccessStats& ms = member_stats[k];
      md.is_rep = k == rep;
      const int n = static_cast<int>(ia.terms.size());
      const br::Isometry m = ia.place.compose(instances[rep].place.inverse());
      md.catalogues.resize(n);
      std::vector<int> nets;
      nets.reserve(n);
      for (const auto& [net, t] : ia.terms) {
        nets.push_back(net);
      }
      bool mapped = true;
      for (int p = 0; p < n; p++) {
        const auto [net, t] = ia.terms[p];
        if (k == rep) {
          md.catalogues[p] = cd.catalogues[p];
          continue;
        }
        std::vector<AccessSource> member_aps;
        accessSources(nets_[net].terms[t], member_aps);
        for (const AccessOption& opt : cd.catalogues[p]) {
          AccessOption mo;
          if (!map_option(opt, m, member_aps, mo)) {
            mapped = false;
            break;
          }
          md.catalogues[p].push_back(std::move(mo));
        }
        if (!mapped) {
          break;
        }
      }
      if (!mapped) {
        ms.mapping_failed++;
        for (int p = 0; p < n; p++) {
          const auto [net, t] = ia.terms[p];
          md.catalogues[p].clear();
          offTrackCatalogue(
              net, nets_[net].terms[t], nullptr, md.catalogues[p], ms);
        }
      }
      md.choice = mapped ? cd.choice : std::vector<int>(n, -1);
      bool reuse = mapped;
      if (mapped && k != rep) {
        for (int p = 0; p < n; p++) {
          const bool any_legal
              = md.catalogues[p].empty()
                || std::ranges::any_of(
                    md.catalogues[p], [&](const AccessOption& o) {
                      return optionLegal(o, nets[p], nullptr);
                    });
          if (any_legal) {
            continue;
          }
          const auto [net, t] = ia.terms[p];
          md.catalogues[p].clear();
          offTrackCatalogue(
              net, nets_[net].terms[t], nullptr, md.catalogues[p], ms);
          ms.member_regenerated++;
          reuse = false;
        }
      }
      for (int p = 0; p < n && reuse; p++) {
        reuse = md.choice[p] < 0
                    ? md.catalogues[p].empty()
                    : optionLegal(
                          md.catalogues[p][md.choice[p]], nets[p], nullptr);
      }
      if (!reuse) {
        md.choice = solve_with(md.catalogues, nets, ms);
      }
    }
    for (const AccessStats& s : member_stats) {
      stats.add(s);
    }
    phases.member_mapping = phase_timer.elapsed();
    phase_timer.reset();
    resolve_and_reserve_parallel(members);
  } else {
    for (int k = 0; k < static_cast<int>(instances.size()); k++) {
      const InstanceAccess& ia = instances[k];
      const int rep = representative[ia.cls];
      const ClassData& cd = classes[ia.cls];
      const int n = static_cast<int>(ia.terms.size());
      const br::Isometry m = ia.place.compose(instances[rep].place.inverse());
      std::vector<std::vector<AccessOption>> cats(n);
      // One net per pin, complete before mapping: solve() and the legality
      // checks below index nets by pin, also after a failed mapping.
      std::vector<int> nets;
      nets.reserve(n);
      for (const auto& [net, t] : ia.terms) {
        nets.push_back(net);
      }
      bool mapped = true;
      step_timer.reset();
      for (int p = 0; p < n; p++) {
        const auto [net, t] = ia.terms[p];
        if (k == rep) {
          cats[p] = cd.catalogues[p];
          continue;
        }
        std::vector<AccessSource> member_aps;
        accessSources(nets_[net].terms[t], member_aps);
        for (const AccessOption& opt : cd.catalogues[p]) {
          AccessOption mo;
          if (!map_option(opt, m, member_aps, mo)) {
            mapped = false;
            break;
          }
          cats[p].push_back(std::move(mo));
        }
        if (!mapped) {
          break;
        }
      }
      phases.member_mapping += step_timer.elapsed();
      if (!mapped) {
        // Equal signatures with unequal track positions outside the window or
        // a mapped start that is not an access point (other via); generate
        // this instance's catalogues directly.
        stats.mapping_failed++;
        step_timer.reset();
        for (int p = 0; p < n; p++) {
          const auto [net, t] = ia.terms[p];
          offTrackCatalogue(net, nets_[net].terms[t], nullptr, cats[p], stats);
        }
        phases.member_catalogues += step_timer.elapsed();
      }
      std::vector<int> choice = mapped ? cd.choice : std::vector<int>(n, -1);
      bool reuse = mapped;
      if (mapped && k != rep) {
        // Shapes outside the signature area can make mapped paths illegal at
        // this member; a pin left without a legal path gets its own
        // catalogue.
        for (int p = 0; p < n; p++) {
          step_timer.reset();
          const bool any_legal
              = cats[p].empty()
                || std::ranges::any_of(cats[p], [&](const AccessOption& o) {
                     return optionLegal(o, nets[p], nullptr);
                   });
          phases.member_legality += step_timer.elapsed();
          if (any_legal) {
            continue;
          }
          step_timer.reset();
          const auto [net, t] = ia.terms[p];
          offTrackCatalogue(net, nets_[net].terms[t], nullptr, cats[p], stats);
          stats.member_regenerated++;
          reuse = false;
          phases.member_catalogues += step_timer.elapsed();
        }
      }
      step_timer.reset();
      for (int p = 0; p < n && reuse; p++) {
        reuse = choice[p] < 0
                    ? cats[p].empty()
                    : optionLegal(cats[p][choice[p]], nets[p], nullptr);
      }
      phases.member_legality += step_timer.elapsed();
      if (reuse) {
        stats.class_reused += k != rep;
      } else {
        step_timer.reset();
        stats.reselected++;
        choice = solve(cats, nets);
        phases.member_solve += step_timer.elapsed();
      }
      step_timer.reset();
      algorithm3_fallback(ia, cats, choice, nets);
      for (int p = 0; p < n; p++) {
        const auto [net_id, t] = ia.terms[p];
        NetData& net = nets_[net_id];
        Term& term = net.terms[t];
        if (cats[p].empty()) {
          reserve_fallback(net, term);
          continue;
        }
        keepStubs(term, cats[p]);
        if (choice[p] >= 0) {
          reserve(net, term, choice[p]);
        }
      }
      phases.member_reservations += step_timer.elapsed();
    }
  }
  phases.members = phase_timer.elapsed();
  phase_timer.reset();
  // Top-level pins: catalogue and best feasible path each.
  for (const auto& [net_id, t] : bterm_terms) {
    NetData& net = nets_[net_id];
    Term& term = net.terms[t];
    std::vector<std::vector<AccessOption>> cats(1);
    offTrackCatalogue(net_id, term, nullptr, cats[0], stats);
    if (cats[0].empty()) {
      reserve_fallback(net, term);
      continue;
    }
    std::vector<int> choice = solve(cats, {net_id});
    if (choice[0] < 0 && params_.offtrack_algorithm3_fallback
        && params_.offtrack_hanan_grid) {
      // A top-level pin without a legal path: Algorithm 3 catalogue.
      stats.fallback_instances++;
      std::vector<std::vector<AccessOption>> alt(1);
      offTrackCatalogue(
          net_id, term, nullptr, alt[0], stats, {.algorithm3 = true});
      const std::vector<int> alt_choice = solve(alt, {net_id});
      if (alt_choice[0] >= 0) {
        cats = std::move(alt);
        choice = alt_choice;
        stats.fallback_improved++;
      }
    }
    keepStubs(term, cats[0]);
    if (choice[0] >= 0) {
      reserve(net, term, choice[0]);
    }
  }
  phases.top_level_pins = phase_timer.elapsed();
  if (params_.verbose && params_.offtrack_algorithm3_fallback) {
    logger_->info(utl::DRT,
                  9165,
                  "BonnRoute off-track Algorithm 3 fallback: {} instances with "
                  "a pin without a primary path on the Hanan grid, {} assign "
                  "more pins with Algorithm 3 catalogues.",
                  stats.fallback_instances,
                  stats.fallback_improved);
  }
  if (params_.verbose && params_.offtrack_complete_selection > 0) {
    // The kept variants in the order of br::selectionCompletionVariants.
    const std::vector<br::CatalogueVariant> variants
        = br::selectionCompletionVariants(
            params_.offtrack_algorithm3_fallback && params_.offtrack_hanan_grid,
            params_.offtrack_complete_selection,
            2);
    std::string kept;
    for (size_t k = 0; k < variants.size(); k++) {
      const br::CatalogueVariant& v = variants[k];
      kept += fmt::format(
          "{}{}{}{} {}",
          k == 0 ? "" : ", ",
          v.algorithm3 ? "Algorithm 3" : "configured grid",
          v.all_access_points ? " with all access points alike" : "",
          v.extra_radius > 0
              ? fmt::format(" and {} more pitches of radius, {} times the "
                            "paths",
                            v.extra_radius,
                            v.paths_factor)
              : "",
          stats.completion_kept[std::min<size_t>(
              k, stats.completion_kept.size() - 1)]);
    }
    logger_->info(utl::DRT,
                  9240,
                  "BonnRoute off-track selection completion: {} instances "
                  "with a pin without a primary path, {} completed, {} keep "
                  "such a pin; instances by kept catalogues: {}.",
                  stats.fallback_instances,
                  stats.completion_complete,
                  stats.completion_incomplete,
                  kept);
  }
  for (NetData& net : nets_) {
    if (pre_skip[net.id]) {
      continue;
    }
    net.skip = std::ranges::any_of(
        net.terms, [](const Term& term) { return term.options.empty(); });
  }
  stats.seconds = timer.elapsed();
  if (params_.verbose && params_.offtrack_access_report > 0) {
    reportOffTrackAccess();
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute off-track access: {} instances in {} circuit classes, {} "
        "reused class solutions, {} re-solved, {} mapping failures; {} pin "
        "catalogues, {} paths ({:.2f} per pin), {} empty, {} fallback stubs; "
        "{} DRC-rejected, {} same-net-rejected, {} off-grid-rejected; {} "
        "blockage-grid vertices, "
        "{} settled; search {:.2f}s; {} selections ({} optimal, {} nodes); "
        "{} primary paths; {:.2f}s. Empty catalogues: {} without usable "
        "access point or pin shape, {} without usable on-track point, {} "
        "without path, {} with all paths rejected, {} macro pins with "
        "access stubs; {} member pins regenerated{}{}.",
        stats.instances,
        stats.classes,
        stats.class_reused,
        stats.reselected,
        stats.mapping_failed,
        stats.searches,
        stats.paths,
        stats.searches > 0 ? double(stats.paths) / stats.searches : 0.0,
        stats.empty,
        stats.fallback,
        stats.drc_rejected,
        stats.same_net_rejected,
        stats.offgrid_rejected,
        stats.grid_vertices,
        stats.settled,
        stats.search_seconds,
        stats.selections,
        stats.selection_optimal,
        stats.selection_nodes,
        stats.primaries,
        stats.seconds,
        stats.empty_no_pin,
        stats.empty_no_targets,
        stats.empty_no_path,
        stats.empty_rejected,
        stats.macro_pins,
        stats.member_regenerated,
        stats.empty_examples.empty() ? "" : "; e.g. ",
        [&] {
          std::string list;
          for (const std::string& e : stats.empty_examples) {
            list += (list.empty() ? "" : ", ") + e;
          }
          return list;
        }());
    logger_->report(
        "BonnRoute off-track access phases: pin map {:.2f}s, signatures "
        "{:.2f}s, classification {:.2f}s, class catalogues {:.2f}s wall "
        "({:.2f}s thread: targets {:.2f}s, blockages {:.2f}s, blockage grid "
        "{:.2f}s, search {:.2f}s, path checks {:.2f}s, selection {:.2f}s), "
        "members {:.2f}s (mapping {:.2f}s, legality {:.2f}s, own catalogues "
        "{:.2f}s, re-solve {:.2f}s, reservations {:.2f}s), top-level pins "
        "{:.2f}s.",
        phases.pin_map,
        phases.signatures,
        phases.classification,
        phases.class_catalogues,
        class_total.target_seconds + class_total.blockage_seconds
            + class_total.grid_seconds + class_total.search_seconds
            + class_total.check_seconds + class_total.selection_seconds,
        class_total.target_seconds,
        class_total.blockage_seconds,
        class_total.grid_seconds,
        class_total.search_seconds,
        class_total.check_seconds,
        class_total.selection_seconds,
        phases.members,
        phases.member_mapping,
        phases.member_legality,
        phases.member_catalogues,
        phases.member_solve,
        phases.member_reservations,
        phases.top_level_pins);
    if (pin_classes) {
      logger_->report(
          "BonnRoute off-track pin classes: {} pin classes; {} mapped paths, "
          "{} illegal at the member, {} pins with a failed mapping, {} pins "
          "regenerated; {} instances kept their selection, {} re-solved; "
          "sample: {} pins, {} equal, {} with mapped-only (target, cost), {} "
          "with own-only, {} with the representative's environment ({} "
          "translated, {} of those unequal).",
          stats.pin_classes,
          stats.mapped_options,
          stats.mapped_dropped,
          stats.mapping_failed,
          stats.member_regenerated,
          stats.class_reused,
          stats.reselected,
          stats.sample_pins,
          stats.sample_equal,
          stats.sample_mapped_only,
          stats.sample_own_only,
          stats.sample_same_environment,
          stats.sample_same_environment_translated,
          stats.sample_same_environment_translated_unequal);
    }
    if (shadow_stats) {
      logger_->report(
          "BonnRoute off-track access stats: {} instances, {} circuit "
          "classes; without net groups {}, without preferred marks {}, "
          "without foreign shapes {}, without tracks {}; {} pin-key classes "
          "of {} access pins; blockage grid lines {} (other grid {}), "
          "vertices {} (other grid {}), search states {}, settled {}.",
          stats.instances,
          stats.classes,
          ablated_classes[0],
          ablated_classes[1],
          ablated_classes[2],
          ablated_classes[3],
          stats.pin_classes,
          [&] {
            int64_t pins = 0;
            for (const std::vector<int>& c : pin_class) {
              pins += static_cast<int64_t>(c.size());
            }
            return pins;
          }(),
          stats.grid_lines,
          stats.grid_lines_other,
          stats.grid_vertices,
          stats.grid_vertices_other,
          stats.search_states,
          stats.settled);
    }
  }
}

void BonnRouteDRImpl::keepStubs(Term& term, std::vector<AccessOption>& catalogue)
{
  // The catalogue first (primary indices refer to it), then the access
  // stubs built from the same access points: a pin whose catalogue paths
  // are all blocked later still has the stubs' alternatives on other
  // tracks and positions (on unidirectional layers the catalogue of an
  // access point is confined to one track).
  std::vector<AccessOption> stubs = std::move(term.options);
  term.options = std::move(catalogue);
  for (AccessOption& stub : stubs) {
    if (term.options.size() >= 1000) {
      break;
    }
    term.options.push_back(std::move(stub));
  }
}

bool BonnRouteDRImpl::regenerateAccess(NetData& net, const int t, Worker& worker)
{
  Term& term = net.terms[t];
  if (term.inst_term == nullptr && term.bterm == nullptr) {
    return false;
  }
  AccessStats stats;
  std::vector<AccessOption> fresh;
  // Against the current routing space, two pitches farther out (Sec. 4.4
  // "we dynamically generate new access paths").
  offTrackCatalogue(net.id, term, &worker, fresh, stats, {.extra_radius = 2});
  worker.regenerations++;
  int added = 0;
  for (AccessOption& opt : fresh) {
    if (term.options.size() >= 1000) {
      break;
    }
    if (worker.access_box != nullptr
        && !optionFitsAccessBox(
            net, opt, *worker.access_box, worker.access_box_dilation)) {
      continue;
    }
    const bool known
        = std::ranges::any_of(term.options, [&](const AccessOption& o) {
            return o.vertex == opt.vertex && o.route == opt.route;
          });
    if (!known) {
      term.options.push_back(std::move(opt));
      added++;
    }
  }
  worker.regenerated_paths += added;
  return added > 0;
}

void BonnRouteDRImpl::accessShapes(const AccessOption& option,
                               std::vector<RShape>& shapes) const
{
  shapes.clear();
  for (const OutWire& wire : option.wires) {
    shapes.push_back(wireShape(wire));
  }
  for (const OutVia& via : option.vias) {
    viaShapes(via, shapes);
  }
}

void BonnRouteDRImpl::setReservation(Term& term,
                                 const int net,
                                 const bool active,
                                 Worker* local)
{
  if (term.reservation_active == active) {
    return;
  }
  // Reservations are shape-grid shapes owned by the net, non-removable for
  // the others (Sec. 4.3).
  for (const RShape& shape : term.reservation) {
    changeShape(shape, br::ShapeType::kReservation, net, active, local);
  }
  term.reservation_active = active;
}

void BonnRouteDRImpl::setReservations(NetData& net,
                                  const bool active,
                                  Worker* local,
                                  br::FastGridBuilder::PendingRemovals* batch)
{
  if (active) {
    for (Term& term : net.terms) {
      setReservation(term, net.id, true, local);
    }
    return;
  }
  // Released together: one exact fast-grid recomputation.
  br::FastGridBuilder::PendingRemovals own;
  br::FastGridBuilder::PendingRemovals& pending
      = batch != nullptr ? *batch : own;
  for (Term& term : net.terms) {
    if (term.reservation_active) {
      for (const RShape& shape : term.reservation) {
        changeShape(
            shape, br::ShapeType::kReservation, net.id, false, local, &pending);
      }
      term.reservation_active = false;
    }
  }
  if (net.input_reserved) {
    for (const RShape& shape : net.input_reservation) {
      changeShape(
          shape, br::ShapeType::kReservation, net.id, false, local, &pending);
    }
    net.input_reserved = false;
  }
  if (batch == nullptr) {
    fast_builder_.flush(pending);
  }
}

void BonnRouteDRImpl::setInputReservation(NetData& net,
                                      const bool active,
                                      Worker* local)
{
  if (net.input_reserved == active) {
    return;
  }
  for (const RShape& shape : net.input_reservation) {
    changeShape(shape, br::ShapeType::kReservation, net.id, active, local);
  }
  net.input_reserved = active;
}

void BonnRouteDRImpl::reserveInputWires()
{
  // Input wiring: the track assignment's path segments in the guides.
  const int num_fr = static_cast<int>(z_of_fr_.size());
  struct InputWire
  {
    int net;
    frLayerNum layer;
    odb::Point begin;
    odb::Point end;
  };
  std::vector<InputWire> wires;
  std::vector<std::vector<std::pair<odb::Rect, int>>> per_layer(num_fr);
  for (NetData& net : nets_) {
    if (net.skip) {
      continue;
    }
    for (const auto& guide : net.net->getGuides()) {
      for (const auto& route : guide->getRoutes()) {
        if (route->typeId() != frcPathSeg) {
          continue;
        }
        const auto* seg = static_cast<const frPathSeg*>(route.get());
        const frLayerNum fr = seg->getLayerNum();
        const auto [begin, end] = seg->getPoints();
        if (fr < 0 || fr >= num_fr || z_of_fr_[fr] < 0 || begin == end) {
          continue;
        }
        wires.push_back({net.id, fr, begin, end});
        per_layer[fr].emplace_back(wireShape({fr, begin, end}).rect, net.id);
      }
    }
  }
  std::vector<RTree<int>> input_tree(num_fr);
  for (int fr = 0; fr < num_fr; fr++) {
    input_tree[fr] = RTree<int>(per_layer[fr].begin(), per_layer[fr].end());
  }
  input_wires_ = static_cast<int64_t>(wires.size());
  // Reserve the parts (here: pieces between global routing tile
  // boundaries) of preferred-direction input wires on tracks that conflict
  // neither with fixed shapes, pin access reservations nor input wires of
  // other nets (Sec. 5.2).
  for (const InputWire& w : wires) {
    NetData& net = nets_[w.net];
    const int z = z_of_fr_[w.layer];
    if (z < params_.reserve_min_layer) {
      continue;
    }
    const br::TrackLayer& l = graph_.layers[z];
    const bool horizontal = w.begin.y() == w.end.y();
    if (horizontal != l.horizontal) {
      continue;
    }
    const frCoord cross = horizontal ? w.begin.y() : w.begin.x();
    auto track = std::ranges::lower_bound(l.tracks, cross);
    if (track == l.tracks.end() || *track != cross) {
      continue;
    }
    const int i = static_cast<int>(track - l.tracks.begin());
    const frCoord lo = horizontal ? std::min(w.begin.x(), w.end.x())
                                  : std::min(w.begin.y(), w.end.y());
    const frCoord hi = horizontal ? std::max(w.begin.x(), w.end.x())
                                  : std::max(w.begin.y(), w.end.y());
    const frCoord origin = horizontal ? tile_x0_ : tile_y0_;
    const frCoord pitch = horizontal ? tile_dx_ : tile_dy_;
    auto point = [&](frCoord along) {
      return horizontal ? odb::Point(along, cross) : odb::Point(cross, along);
    };
    auto reserve = [&](frCoord a, frCoord b) {
      if (b <= a) {
        return;
      }
      net.input_reservation.push_back(wireShape({w.layer, point(a), point(b)}));
      const int jlo = static_cast<int>(std::ranges::lower_bound(l.positions, a)
                                       - l.positions.begin());
      const int jhi = static_cast<int>(std::ranges::upper_bound(l.positions, b)
                                       - l.positions.begin())
                      - 1;
      if (jhi > jlo) {
        net.discount_runs.push_back({z, i, jlo, jhi});
      }
      input_reserved_++;
    };
    frCoord run_lo = lo;
    bool run_open = false;
    for (frCoord a = lo; a < hi;) {
      const frCoord next_boundary = origin + ((a - origin) / pitch + 1) * pitch;
      const frCoord b = std::min(hi, next_boundary);
      const RShape piece = wireShape({w.layer, point(a), point(b)});
      const bool legal = !shapeConflicts(piece, net.id)
                         && !treeConflicts(input_tree[w.layer], piece, net.id);
      if (legal && !run_open) {
        run_lo = a;
        run_open = true;
      } else if (!legal && run_open) {
        reserve(run_lo, a);
        run_open = false;
      }
      a = b;
    }
    if (run_open) {
      reserve(run_lo, hi);
    }
  }
  for (NetData& net : nets_) {
    if (!net.skip) {
      setInputReservation(net, true);
    }
  }
}

}  // namespace drt
