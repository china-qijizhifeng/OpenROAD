// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ant/AntennaChecker.hh"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrGeometry.h"
#include "br/BrWireJunctions.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlock.h"
#include "db/obj/frInstTerm.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/obj/frVia.h"
#include "db/tech/frLayer.h"
#include "db/tech/frTechObject.h"
#include "db/tech/frViaDef.h"
#include "frDesign.h"
#include "frRegionQuery.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/dbWireCodec.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

int64_t BonnRouteDRImpl::collapseBridges()
{
  // A bridge: vias a, b between the same layers L (below) and U (above) at
  // points A != B on one line, joined by exactly one wire of the net on U
  // from A to B, with nothing else of the net on U touching that wire (no
  // other wire, via, patch or pin point). The vias and the U wire are
  // replaced by a wire on L from A to B in L's non-preferred direction,
  // when that wire is legal against all other nets (the distance rule
  // checker, own shapes excluded) and L allows wrong-way wires.
  auto on_segment
      = [](const odb::Point& p, const odb::Point& a, const odb::Point& b) {
          return p.x() >= std::min(a.x(), b.x())
                 && p.x() <= std::max(a.x(), b.x())
                 && p.y() >= std::min(a.y(), b.y())
                 && p.y() <= std::max(a.y(), b.y())
                 && (a.x() == b.x() ? p.x() == a.x() : p.y() == a.y());
        };
  auto segments_touch
      = [&](const OutWire& w, const odb::Point& a, const odb::Point& b) {
          // Axis-parallel segments: their bounding boxes intersect.
          const odb::Rect s(w.begin, w.end);
          const odb::Rect t(a, b);
          return s.intersects(t);
        };
  const bool update_fast_grid = record_fixed_ || incremental_active_;
  // Parallel read-only pre-screen: nets whose bridge candidates are all
  // structurally blocked, on pins, or blocked by fixed shapes (kNotRemovable)
  // can never collapse a bridge even after other nets collapse theirs.
  const size_t num_nets = nets_.size();
  std::vector<uint8_t> may_collapse(num_nets, 0);
  const int threads = std::max(1, static_cast<int>(workers_.size()));
  std::vector<BridgeStats> thread_bridge_stats(threads);
  std::vector<BridgeStats> thread_lower_stats(threads);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
  for (size_t ni = 0; ni < num_nets; ni++) {
    const NetData& net = nets_[ni];
    if (!net.routed || net.vias.size() < 2) {
      continue;
    }
    BridgeStats local_upper;
    BridgeStats local_lower;
    bool possible = false;
    for (size_t ia = 0; ia < net.vias.size() && !possible; ia++) {
      for (size_t ib = ia + 1; ib < net.vias.size() && !possible; ib++) {
        const OutVia va = net.vias[ia];
        const OutVia vb = net.vias[ib];
        const frLayerNum lower = va.def->getLayer1Num();
        const frLayerNum upper = va.def->getLayer2Num();
        if (vb.def->getLayer1Num() != lower || vb.def->getLayer2Num() != upper
            || va.point == vb.point
            || (va.point.x() != vb.point.x()
                && va.point.y() != vb.point.y())) {
          continue;
        }
        for (int mode = 0; mode < 2 && !possible; mode++) {
          if (mode == 0 && params_.preserve_antenna_jumpers
              && net.net->hasJumpers()) {
            continue;
          }
          if (mode == 1 && !params_.collapse_lower_bridges) {
            continue;
          }
          const frLayerNum span = mode == 0 ? upper : lower;
          const frLayerNum jogl = mode == 0 ? lower : upper;
          BridgeStats& stats = mode == 0 ? local_upper : local_lower;
          const int zl = jogl >= 0 && jogl < static_cast<int>(z_of_fr_.size())
                             ? z_of_fr_[jogl]
                             : -1;
          if (zl < 0 || onTracksOnly(jogl)) {
            continue;
          }
          if (mode == 0 && zl < static_cast<int>(net.layer_wire_penalty.size())
              && net.layer_wire_penalty[zl] > 0) {
            continue;
          }
          const odb::Point A = va.point;
          const odb::Point B = vb.point;
          int bridge = -1;
          int other_wires = 0;
          int patches = 0;
          for (size_t k = 0; k < net.wires.size(); k++) {
            const OutWire& w = net.wires[k];
            if (w.layer != span || !segments_touch(w, A, B)) {
              continue;
            }
            const bool same = !w.patch
                              && ((w.begin == A && w.end == B)
                                  || (w.begin == B && w.end == A));
            if (same && bridge < 0) {
              bridge = static_cast<int>(k);
            } else if (w.patch) {
              patches++;
            } else {
              other_wires++;
            }
          }
          if (bridge < 0) {
            continue;
          }
          stats.candidates++;
          if (other_wires > 0 || patches > 0) {
            (patches > 0 && other_wires == 0 ? stats.patch
                                             : stats.other_wire)++;
            continue;
          }
          bool clean = true;
          for (size_t k = 0; k < net.vias.size() && clean; k++) {
            if (k == ia || k == ib) {
              continue;
            }
            const OutVia& v = net.vias[k];
            if ((v.def->getLayer1Num() == span
                 || v.def->getLayer2Num() == span)
                && on_segment(v.point, A, B)) {
              clean = false;
            }
          }
          for (const auto& [layer, p] : net.pin_points) {
            if (layer == span && on_segment(p, A, B)) {
              clean = false;
            }
          }
          if (!clean) {
            stats.other_via_or_pin++;
            continue;
          }
          bool on_pin = false;
          for (const odb::Point& p : {A, B}) {
            for (const frLayerNum layer : {lower, upper}) {
              forEachNetPinAt(design_->getRegionQuery(),
                              net.net,
                              layer,
                              p,
                              [&](const frBlockObject*, const odb::Rect&) {
                                on_pin = true;
                              });
            }
          }
          if (on_pin) {
            stats.pin_contact++;
            continue;
          }
          const OutWire jog{jogl, A, B, false, net.wire_type};
          const RShape jog_shape = wireShape(jog);
          const int g = gridLayer(jogl);
          if (g >= 0) {
            const br::Rect jog_rect = brRect(jog_shape.rect);
            const br::RipupLevel level = checker_.shapeLevel(
                g, jog_rect, shapeClass(jog_shape, g), 3, net.id);
            if (level == br::kNotRemovable) {
              stats.illegal++;
              stats.illegal_fixed++;
              continue;
            }
            if (level == br::kLegal) {
              const int above = projectionLayer(g);
              if (above >= 0) {
                RShape projection = jog_shape;
                projection.role = br::ShapeRole::kCutProjection;
                const br::RipupLevel proj_level = checker_.shapeLevel(
                    above, jog_rect, shapeClass(projection, above), 3, net.id);
                if (proj_level == br::kNotRemovable) {
                  stats.illegal++;
                  stats.illegal_routed++;
                  continue;
                }
              }
            }
          }
          possible = true;
        }
      }
    }
    if (possible) {
      may_collapse[ni] = 1;
    } else {
      const int tid = omp_get_thread_num();
      auto add_stats = [](BridgeStats& dst, const BridgeStats& src) {
        dst.candidates += src.candidates;
        dst.other_wire += src.other_wire;
        dst.patch += src.patch;
        dst.other_via_or_pin += src.other_via_or_pin;
        dst.pin_contact += src.pin_contact;
        dst.illegal += src.illegal;
        dst.illegal_fixed += src.illegal_fixed;
        dst.illegal_routed += src.illegal_routed;
      };
      add_stats(thread_bridge_stats[tid], local_upper);
      add_stats(thread_lower_stats[tid], local_lower);
    }
  }
  for (int t = 0; t < threads; t++) {
    auto add_stats = [](BridgeStats& dst, const BridgeStats& src) {
      dst.candidates += src.candidates;
      dst.other_wire += src.other_wire;
      dst.patch += src.patch;
      dst.other_via_or_pin += src.other_via_or_pin;
      dst.pin_contact += src.pin_contact;
      dst.illegal += src.illegal;
      dst.illegal_fixed += src.illegal_fixed;
      dst.illegal_routed += src.illegal_routed;
    };
    add_stats(bridge_stats_, thread_bridge_stats[t]);
    add_stats(lower_bridge_stats_, thread_lower_stats[t]);
  }
  int64_t collapsed = 0;
  for (size_t ni = 0; ni < num_nets; ni++) {
    if (!may_collapse[ni]) {
      continue;
    }
    NetData& net = nets_[ni];
    bool changed = true;
    while (changed) {
      changed = false;
      for (size_t ia = 0; ia < net.vias.size() && !changed; ia++) {
        for (size_t ib = ia + 1; ib < net.vias.size() && !changed; ib++) {
          const OutVia va = net.vias[ia];
          const OutVia vb = net.vias[ib];
          const frLayerNum lower = va.def->getLayer1Num();
          const frLayerNum upper = va.def->getLayer2Num();
          if (vb.def->getLayer1Num() != lower || vb.def->getLayer2Num() != upper
              || va.point == vb.point
              || (va.point.x() != vb.point.x()
                  && va.point.y() != vb.point.y())) {
            continue;
          }
          for (int mode = 0; mode < 2 && !changed; mode++) {
            // mode 0: the bridge wire is on the upper layer and the jog on the
            // lower one; mode 1 (collapse_lower_bridges): a wire on the lower
            // layer between two vias up becomes a wrong-way wire on the upper
            // layer, when the lower piece only joins two pieces of the upper
            // layer (sky130: most up-bridges cross met1 power rails and
            // cannot become met1 jogs).
            if (mode == 0 && params_.preserve_antenna_jumpers
                && net.net->hasJumpers()) {
              continue;
            }
            if (mode == 1 && !params_.collapse_lower_bridges) {
              continue;
            }
            const frLayerNum span = mode == 0 ? upper : lower;
            const frLayerNum jogl = mode == 0 ? lower : upper;
            BridgeStats& stats
                = mode == 0 ? bridge_stats_ : lower_bridge_stats_;
            const int zl = jogl >= 0 && jogl < static_cast<int>(z_of_fr_.size())
                               ? z_of_fr_[jogl]
                               : -1;
            if (zl < 0 || onTracksOnly(jogl)) {
              continue;
            }
            // Do not collapse an upper-layer bridge down onto a layer penalized
            // by this net's layer-range penalty.
            if (mode == 0
                && zl < static_cast<int>(net.layer_wire_penalty.size())
                && net.layer_wire_penalty[zl] > 0) {
              continue;
            }
            const odb::Point A = va.point;
            const odb::Point B = vb.point;
            int bridge = -1;
            int other_wires = 0;
            int patches = 0;
            for (size_t k = 0; k < net.wires.size(); k++) {
              const OutWire& w = net.wires[k];
              if (w.layer != span || !segments_touch(w, A, B)) {
                continue;
              }
              const bool same = !w.patch
                                && ((w.begin == A && w.end == B)
                                    || (w.begin == B && w.end == A));
              if (same && bridge < 0) {
                bridge = static_cast<int>(k);
              } else if (w.patch) {
                patches++;
              } else {
                other_wires++;
              }
            }
            if (bridge < 0) {
              continue;
            }
            stats.candidates++;
            if (other_wires > 0 || patches > 0) {
              (patches > 0 && other_wires == 0 ? stats.patch
                                               : stats.other_wire)++;
              continue;
            }
            bool clean = true;
            for (size_t k = 0; k < net.vias.size() && clean; k++) {
              if (k == ia || k == ib) {
                continue;
              }
              const OutVia& v = net.vias[k];
              if ((v.def->getLayer1Num() == span
                   || v.def->getLayer2Num() == span)
                  && on_segment(v.point, A, B)) {
                clean = false;
              }
            }
            for (const auto& [layer, p] : net.pin_points) {
              if (layer == span && on_segment(p, A, B)) {
                clean = false;
              }
            }
            if (!clean) {
              stats.other_via_or_pin++;
              continue;
            }
            // Bridges collapse only away from the net's pins. A bridge via
            // whose point lies on a pin of the net is a pin contact (FlexDR
            // finds pins at via points and at truncated wire ends,
            // dr/FlexDR_conn.cpp); the jog would end inside that pin with
            // an extended end, which FlexDR does not see as connected
            // (ibex: a met3 port at the die edge, DRT-0206).
            bool on_pin = false;
            for (const odb::Point& p : {A, B}) {
              for (const frLayerNum layer : {lower, upper}) {
                forEachNetPinAt(design_->getRegionQuery(),
                                net.net,
                                layer,
                                p,
                                [&](const frBlockObject*, const odb::Rect&) {
                                  on_pin = true;
                                });
              }
            }
            if (on_pin) {
              stats.pin_contact++;
              continue;
            }
            const OutWire jog{jogl, A, B, false, net.wire_type};
            const RShape jog_shape = wireShape(jog);
            const int g = gridLayer(jogl);
            if (g >= 0) {
              const br::Rect jog_rect = brRect(jog_shape.rect);
              const br::RipupLevel level = checker_.shapeLevel(
                  g, jog_rect, shapeClass(jog_shape, g), 3, net.id);
              bool conflict = level != br::kLegal;
              if (!conflict) {
                const int above = projectionLayer(g);
                if (above >= 0) {
                  RShape projection = jog_shape;
                  projection.role = br::ShapeRole::kCutProjection;
                  conflict = checker_.shapeLevel(above,
                                                 jog_rect,
                                                 shapeClass(projection, above),
                                                 3,
                                                 net.id)
                             != br::kLegal;
                }
              }
              if (conflict) {
                stats.illegal++;
                // Blocked only by routed shapes (rip-up could free the jog) or
                // by fixed shapes (pins, blockages, power).
                (level == br::kNotRemovable ? stats.illegal_fixed
                                            : stats.illegal_routed)++;
                continue;
              }
            }
            // Remove the bridge from the routing space, insert the jog.
            std::vector<RShape> old;
            old.push_back(wireShape(net.wires[bridge]));
            viaShapes(va, old);
            viaShapes(vb, old);
            br::FastGridBuilder::PendingRemovals pending;
            for (const RShape& s : old) {
              changeShape(s,
                          routedType(s.role),
                          net.id,
                          false,
                          nullptr,
                          update_fast_grid ? &pending : nullptr,
                          update_fast_grid);
            }
            if (update_fast_grid) {
              fast_builder_.flush(pending);
            }
            changeShape(jog_shape,
                        routedType(jog_shape.role),
                        net.id,
                        true,
                        nullptr,
                        nullptr,
                        update_fast_grid);
            net.wires.erase(net.wires.begin() + bridge);
            net.wires.push_back(jog);
            net.vias.erase(net.vias.begin() + ib);
            net.vias.erase(net.vias.begin() + ia);
            shapesOf(net, net.shapes);
            collapsed++;
            stats.collapsed++;
            changed = true;
          }
        }
      }
    }
  }
  return collapsed;
}

int64_t BonnRouteDRImpl::collapseLBridges()
{
  auto on_segment
      = [](const odb::Point& p, const odb::Point& a, const odb::Point& b) {
          return p.x() >= std::min(a.x(), b.x())
                 && p.x() <= std::max(a.x(), b.x())
                 && p.y() >= std::min(a.y(), b.y())
                 && p.y() <= std::max(a.y(), b.y())
                 && (a.x() == b.x() ? p.x() == a.x() : p.y() == a.y());
        };
  auto segments_touch
      = [](const OutWire& w, const odb::Point& a, const odb::Point& b) {
          const odb::Rect s(w.begin, w.end);
          const odb::Rect t(a, b);
          return s.intersects(t);
        };
  const bool update_fast_grid = record_fixed_ || incremental_active_;
  int64_t collapsed = 0;
  for (size_t ni = 0; ni < nets_.size(); ni++) {
    NetData& net = nets_[ni];
    if (!net.routed || net.vias.size() < 2 || net.wires.size() < 2) {
      continue;
    }
    bool changed = true;
    while (changed) {
      changed = false;
      for (size_t ia = 0; ia < net.vias.size() && !changed; ia++) {
        for (size_t ib = ia + 1; ib < net.vias.size() && !changed; ib++) {
          const OutVia va = net.vias[ia];
          const OutVia vb = net.vias[ib];
          const frLayerNum lower = va.def->getLayer1Num();
          const frLayerNum upper = va.def->getLayer2Num();
          if (vb.def->getLayer1Num() != lower || vb.def->getLayer2Num() != upper
              || va.point.x() == vb.point.x()
              || va.point.y() == vb.point.y()) {
            continue;
          }
          const odb::Point A = va.point;
          const odb::Point B = vb.point;
          const odb::Point corners[2] = {odb::Point(A.x(), B.y()),
                                         odb::Point(B.x(), A.y())};
          for (int mode = 0; mode < 2 && !changed; mode++) {
            if (mode == 0 && params_.preserve_antenna_jumpers
                && net.net->hasJumpers()) {
              continue;
            }
            if (mode == 1 && !params_.collapse_lower_bridges) {
              continue;
            }
            const frLayerNum span = mode == 0 ? upper : lower;
            const frLayerNum jogl = mode == 0 ? lower : upper;
            const int zl = jogl >= 0 && jogl < static_cast<int>(z_of_fr_.size())
                               ? z_of_fr_[jogl]
                               : -1;
            if (zl < 0 || onTracksOnly(jogl)) {
              continue;
            }
            if (mode == 0
                && zl < static_cast<int>(net.layer_wire_penalty.size())
                && net.layer_wire_penalty[zl] > 0) {
              continue;
            }
            for (const odb::Point& C : corners) {
              int w1 = -1;
              int w2 = -1;
              bool blocked = false;
              for (size_t k = 0; k < net.wires.size(); k++) {
                const OutWire& w = net.wires[k];
                if (w.layer != span) {
                  continue;
                }
                if (!segments_touch(w, A, C) && !segments_touch(w, C, B)) {
                  continue;
                }
                const bool is_ac = !w.patch
                                   && ((w.begin == A && w.end == C)
                                       || (w.begin == C && w.end == A));
                const bool is_cb = !w.patch
                                   && ((w.begin == C && w.end == B)
                                       || (w.begin == B && w.end == C));
                if (is_ac && w1 < 0) {
                  w1 = static_cast<int>(k);
                } else if (is_cb && w2 < 0) {
                  w2 = static_cast<int>(k);
                } else {
                  blocked = true;
                  break;
                }
              }
              if (blocked || w1 < 0 || w2 < 0) {
                continue;
              }
              bool clean = true;
              for (size_t k = 0; k < net.vias.size() && clean; k++) {
                if (k == ia || k == ib) {
                  continue;
                }
                const OutVia& v = net.vias[k];
                if ((v.def->getLayer1Num() == span
                     || v.def->getLayer2Num() == span)
                    && (on_segment(v.point, A, C)
                        || on_segment(v.point, C, B))) {
                  clean = false;
                }
              }
              for (const auto& [layer, p] : net.pin_points) {
                if (layer == span
                    && (on_segment(p, A, C) || on_segment(p, C, B))) {
                  clean = false;
                }
              }
              if (!clean) {
                continue;
              }
              bool on_pin = false;
              for (const odb::Point& p : {A, B, C}) {
                for (const frLayerNum layer : {lower, upper}) {
                  forEachNetPinAt(design_->getRegionQuery(),
                                  net.net,
                                  layer,
                                  p,
                                  [&](const frBlockObject*, const odb::Rect&) {
                                    on_pin = true;
                                  });
                }
              }
              if (on_pin) {
                continue;
              }
              const OutWire seg1{jogl, A, C, false, net.wire_type};
              const OutWire seg2{jogl, C, B, false, net.wire_type};
              const RShape s1 = wireShape(seg1);
              const RShape s2 = wireShape(seg2);
              const int g = gridLayer(jogl);
              bool conflict = false;
              if (g >= 0) {
                for (const RShape& js : {s1, s2}) {
                  const br::Rect r = brRect(js.rect);
                  if (checker_.shapeLevel(
                          g, r, shapeClass(js, g), 3, net.id)
                      != br::kLegal) {
                    conflict = true;
                    break;
                  }
                  const int above = projectionLayer(g);
                  if (above >= 0) {
                    RShape proj = js;
                    proj.role = br::ShapeRole::kCutProjection;
                    if (checker_.shapeLevel(
                            above, r, shapeClass(proj, above), 3, net.id)
                        != br::kLegal) {
                      conflict = true;
                      break;
                    }
                  }
                }
              }
              if (conflict) {
                continue;
              }
              std::vector<RShape> old;
              old.push_back(wireShape(net.wires[w1]));
              old.push_back(wireShape(net.wires[w2]));
              viaShapes(va, old);
              viaShapes(vb, old);
              br::FastGridBuilder::PendingRemovals pending;
              for (const RShape& s : old) {
                changeShape(s,
                            routedType(s.role),
                            net.id,
                            false,
                            nullptr,
                            update_fast_grid ? &pending : nullptr,
                            update_fast_grid);
              }
              if (update_fast_grid) {
                fast_builder_.flush(pending);
              }
              for (const RShape& js : {s1, s2}) {
                changeShape(js,
                            routedType(js.role),
                            net.id,
                            true,
                            nullptr,
                            nullptr,
                            update_fast_grid);
              }
              const int hi_w = std::max(w1, w2);
              const int lo_w = std::min(w1, w2);
              net.wires.erase(net.wires.begin() + hi_w);
              net.wires.erase(net.wires.begin() + lo_w);
              net.wires.push_back(seg1);
              net.wires.push_back(seg2);
              net.vias.erase(net.vias.begin() + ib);
              net.vias.erase(net.vias.begin() + ia);
              shapesOf(net, net.shapes);
              collapsed++;
              changed = true;
              break;
            }
          }
        }
      }
    }
  }
  return collapsed;
}

std::pair<int64_t, int64_t> BonnRouteDRImpl::patchIsolatedViaMinArea()
{
  auto rect_union_area = [](const std::vector<odb::Rect>& rects) -> int64_t {
    if (rects.empty()) {
      return 0;
    }
    if (rects.size() == 1) {
      return static_cast<int64_t>(rects[0].dx()) * rects[0].dy();
    }
    std::vector<frCoord> xs;
    xs.reserve(rects.size() * 2);
    for (const odb::Rect& r : rects) {
      xs.push_back(r.xMin());
      xs.push_back(r.xMax());
    }
    std::ranges::sort(xs);
    xs.erase(std::ranges::unique(xs).begin(), xs.end());
    int64_t area = 0;
    std::vector<std::pair<frCoord, frCoord>> ys;
    for (size_t i = 0; i + 1 < xs.size(); i++) {
      const frCoord x0 = xs[i];
      const frCoord x1 = xs[i + 1];
      if (x1 <= x0) {
        continue;
      }
      ys.clear();
      for (const odb::Rect& r : rects) {
        if (r.xMin() <= x0 && r.xMax() >= x1 && r.yMax() > r.yMin()) {
          ys.emplace_back(r.yMin(), r.yMax());
        }
      }
      if (ys.empty()) {
        continue;
      }
      std::ranges::sort(ys);
      frCoord cur_lo = ys[0].first;
      frCoord cur_hi = ys[0].second;
      int64_t y_sum = 0;
      for (size_t k = 1; k < ys.size(); k++) {
        if (ys[k].first <= cur_hi) {
          cur_hi = std::max(cur_hi, ys[k].second);
        } else {
          y_sum += cur_hi - cur_lo;
          cur_lo = ys[k].first;
          cur_hi = ys[k].second;
        }
      }
      y_sum += cur_hi - cur_lo;
      area += static_cast<int64_t>(x1 - x0) * y_sum;
    }
    return area;
  };

  const bool any_min_area = std::ranges::any_of(
      cleanup_layers_,
      [](const br::CleanupLayer& cl) { return cl.rules.min_area > 0; });
  if (!any_min_area) {
    return {0, 0};
  }
  const bool update_fast_grid = record_fixed_ || incremental_active_;
  int64_t found = 0;
  int64_t fixed = 0;
  auto shape_legal = [&](const NetData& net, const OutWire& patch) -> bool {
    if (!wireOnTracks(patch)) {
      return false;
    }
    if (!nodeAllowed(net.id, patch.layer, patch.end)) {
      return false;
    }
    const RShape s = wireShape(patch);
    const int g = gridLayer(patch.layer);
    if (g < 0) {
      return true;
    }
    const br::Rect r = brRect(s.rect);
    if (checker_.shapeLevel(g, r, shapeClass(s, g), 3, net.id) != br::kLegal) {
      return false;
    }
    const int above = projectionLayer(g);
    if (above >= 0) {
      RShape proj = s;
      proj.role = br::ShapeRole::kCutProjection;
      if (checker_.shapeLevel(above, r, shapeClass(proj, above), 3, net.id)
          != br::kLegal) {
        return false;
      }
    }
    return true;
  };

  for (NetData& net : nets_) {
    if (!net.routed || net.vias.empty()) {
      continue;
    }
    // Collect unique (layer, point) pairs where vias land on a min-area layer.
    std::vector<std::pair<frLayerNum, odb::Point>> via_sites;
    for (const OutVia& v : net.vias) {
      for (const frLayerNum layer :
           {v.def->getLayer1Num(), v.def->getLayer2Num()}) {
        if (layer >= 0 && layer < static_cast<frLayerNum>(cleanup_layers_.size())
            && cleanup_layers_[layer].rules.min_area > 0) {
          via_sites.emplace_back(layer, v.point);
        }
      }
    }
    if (via_sites.empty()) {
      continue;
    }
    std::ranges::sort(via_sites, [](const auto& a, const auto& b) {
      return std::make_tuple(a.first, a.second.x(), a.second.y())
             < std::make_tuple(b.first, b.second.x(), b.second.y());
    });
    via_sites.erase(std::ranges::unique(via_sites).begin(), via_sites.end());

    bool net_changed = false;
    for (const auto& [layer, pt] : via_sites) {
      // Skip if any wire or patch of the net on this layer touches this site.
      bool has_wire = false;
      for (const OutWire& w : net.wires) {
        if (w.layer != layer) {
          continue;
        }
        const odb::Rect wb(w.begin, w.end);
        if (wb.intersects(pt)) {
          has_wire = true;
          break;
        }
      }
      if (has_wire) {
        continue;
      }
      // Skip if the net has a fixed pin shape on this layer at this point.
      bool on_pin = false;
      forEachNetPinAt(design_->getRegionQuery(),
                      net.net,
                      layer,
                      pt,
                      [&](const frBlockObject*, const odb::Rect&) {
                        on_pin = true;
                      });
      if (on_pin) {
        continue;
      }
      std::vector<odb::Rect> pad_boxes;
      for (const OutVia& v : net.vias) {
        if (v.point != pt) {
          continue;
        }
        if (v.def->getLayer1Num() == layer) {
          const frVia fv(v.def, v.point);
          pad_boxes.push_back(fv.getLayer1BBox());
        } else if (v.def->getLayer2Num() == layer) {
          const frVia fv(v.def, v.point);
          pad_boxes.push_back(fv.getLayer2BBox());
        }
      }
      const br::CleanupLayer& cl = cleanup_layers_[layer];
      const int64_t cur_area = rect_union_area(pad_boxes);
      if (cur_area >= cl.rules.min_area) {
        continue;
      }
      found++;
      const int64_t width = std::max<int64_t>(1, 2 * cl.half_width);
      const int64_t grid = std::max<int64_t>(1, cl.grid);
      auto on_grid = [grid](int64_t v) { return (v + grid - 1) / grid * grid; };
      const int dx = cl.horizontal ? 1 : 0;
      const int dy = cl.horizontal ? 0 : 1;

      bool patched = false;
      for (const int sign : {1, -1}) {
        int64_t need = on_grid((cl.rules.min_area - cur_area + width - 1) / width);
        for (int attempt = 0; attempt < 4 && need > 0; attempt++) {
          const odb::Point tip(pt.x() + static_cast<frCoord>(sign * dx * need),
                               pt.y() + static_cast<frCoord>(sign * dy * need));
          const OutWire patch{layer, pt, tip, true, net.wire_type};
          if (!shape_legal(net, patch)) {
            break;
          }
          std::vector<odb::Rect> with = pad_boxes;
          with.push_back(wireShape(patch).rect);
          const int64_t area = rect_union_area(with);
          if (area >= cl.rules.min_area) {
            const RShape ps = wireShape(patch);
            changeShape(ps,
                        routedType(ps.role),
                        net.id,
                        true,
                        nullptr,
                        nullptr,
                        update_fast_grid);
            net.wires.push_back(patch);
            net_changed = true;
            patched = true;
            fixed++;
            break;
          }
          need = on_grid(need + (cl.rules.min_area - area + width - 1) / width);
        }
        if (patched) {
          break;
        }
      }
      if (!patched) {
        int64_t total_need
            = on_grid((cl.rules.min_area - cur_area + width - 1) / width);
        for (int attempt = 0; attempt < 4 && total_need > 0; attempt++) {
          const int64_t a = on_grid(total_need / 2);
          const int64_t b = on_grid(total_need - a);
          const OutWire p1{layer,
                           pt,
                           odb::Point(pt.x() + static_cast<frCoord>(dx * a),
                                      pt.y() + static_cast<frCoord>(dy * a)),
                           true,
                           net.wire_type};
          const OutWire p2{layer,
                           pt,
                           odb::Point(pt.x() - static_cast<frCoord>(dx * b),
                                      pt.y() - static_cast<frCoord>(dy * b)),
                           true,
                           net.wire_type};
          if (a <= 0 || b <= 0 || !shape_legal(net, p1)
              || !shape_legal(net, p2)) {
            break;
          }
          std::vector<odb::Rect> with = pad_boxes;
          with.push_back(wireShape(p1).rect);
          with.push_back(wireShape(p2).rect);
          const int64_t area = rect_union_area(with);
          if (area >= cl.rules.min_area) {
            for (const OutWire& p : {p1, p2}) {
              const RShape ps = wireShape(p);
              changeShape(ps,
                          routedType(ps.role),
                          net.id,
                          true,
                          nullptr,
                          nullptr,
                          update_fast_grid);
              net.wires.push_back(p);
            }
            net_changed = true;
            fixed++;
            break;
          }
          total_need = on_grid(
              total_need + (cl.rules.min_area - area + width - 1) / width);
        }
      }
    }
    if (net_changed) {
      shapesOf(net, net.shapes);
    }
  }
  return {found, fixed};
}

std::pair<int64_t, int64_t> BonnRouteDRImpl::insertAntennaJumpers()
{
  if (block_ == nullptr || layers_.size() < 2) {
    return {0, 0};
  }
  odb::dbTech* db_tech = block_->getDb()->getTech();
  if (db_tech == nullptr) {
    return {0, 0};
  }
  frTechObject* tech = design_->getTech();
  const int num_z = static_cast<int>(layers_.size());
  const int num_fr = static_cast<int>(z_of_fr_.size());
  std::vector<odb::dbTechLayer*> odb_layers(num_fr, nullptr);
  for (int fr = 0; fr < num_fr; fr++) {
    if (const frLayer* fl = tech->getLayer(fr); fl != nullptr) {
      odb_layers[fr] = db_tech->findLayer(fl->getName().c_str());
    }
  }

  // Fast exit on PDKs without any antenna rules (e.g. asap7, nangate45).
  bool any_rule = false;
  std::vector<bool> layer_has_rule(num_z, false);
  std::vector<double> layer_min_par(num_z, 0.0);
  std::vector<double> layer_min_psr(num_z, 0.0);
  std::vector<double> layer_thickness_um(num_z, 0.0);
  std::vector<double> layer_width_um(num_z, 0.0);
  const double dbu_per_um = static_cast<double>(block_->getDbUnitsPerMicron());
  auto min_pos = [](const double a, const double b) {
    if (a <= 0.0) {
      return b;
    }
    if (b <= 0.0) {
      return a;
    }
    return std::min(a, b);
  };
  for (int z = 0; z < num_z; z++) {
    odb::dbTechLayer* tl = odb_layers[layers_[z].fr];
    if (tl == nullptr) {
      continue;
    }
    layer_width_um[z] = tl->getWidth() / dbu_per_um;
    uint32_t thick = 0;
    tl->getThickness(thick);
    layer_thickness_um[z] = thick / dbu_per_um;
    if (tl->hasDefaultAntennaRule()) {
      const odb::dbTechLayerAntennaRule* r = tl->getDefaultAntennaRule();
      double par = min_pos(r->getPAR(), r->getCAR());
      if (const auto dp = r->getDiffPAR(); !dp.ratios.empty()) {
        for (const double v : dp.ratios) {
          if (v > 0.0) {
            par = min_pos(par, v);
          }
        }
      }
      double psr = min_pos(r->getPSR(), r->getCSR());
      if (const auto ds = r->getDiffPSR(); !ds.ratios.empty()) {
        for (const double v : ds.ratios) {
          if (v > 0.0) {
            psr = min_pos(psr, v);
          }
        }
      }
      if (par > 0.0 || psr > 0.0) {
        any_rule = true;
        layer_has_rule[z] = true;
        layer_min_par[z] = par;
        layer_min_psr[z] = psr;
      }
    }
    if (odb::dbTechLayer* up = tl->getUpperLayer();
        up != nullptr && up->getType() == odb::dbTechLayerType::CUT
        && up->hasDefaultAntennaRule()) {
      any_rule = true;
      layer_has_rule[z] = true;
    }
  }
  if (!any_rule) {
    return {0, 0};
  }

  // Cache minimum gate area per master pin for fast conservative pre-filtering.
  std::unordered_map<const odb::dbMTerm*, double> mterm_gate_area;
  auto gate_area_of = [&](odb::dbMTerm* mterm) -> double {
    const auto it = mterm_gate_area.find(mterm);
    if (it != mterm_gate_area.end()) {
      return it->second;
    }
    double ga = 0.0;
    if (mterm->getIoType() == odb::dbIoType::INPUT
        && mterm->hasDefaultAntennaModel()) {
      std::vector<std::pair<double, odb::dbTechLayer*>> entries;
      mterm->getDefaultAntennaModel()->getGateArea(entries);
      for (const auto& [val, layer] : entries) {
        if (val > 0.0 && (ga == 0.0 || val < ga)) {
          ga = val;
        }
      }
    }
    mterm_gate_area.emplace(mterm, ga);
    return ga;
  };

  std::vector<std::pair<int, odb::dbNet*>> candidates;
  std::vector<double> len_um(num_z, 0.0);
  std::vector<int> seg_cnt(num_z, 0);
  for (const NetData& net : nets_) {
    if (!net.routed || net.skip || net.wires.empty() || net.terms.size() < 2) {
      continue;
    }
    odb::dbNet* db_net = block_->findNet(net.net->getName().c_str());
    if (db_net == nullptr || db_net->getWire() != nullptr) {
      continue;
    }
    double min_ga = 0.0;
    for (odb::dbITerm* iterm : db_net->getITerms()) {
      const double ga = gate_area_of(iterm->getMTerm());
      if (ga > 0.0 && (min_ga == 0.0 || ga < min_ga)) {
        min_ga = ga;
      }
    }
    if (min_ga <= 0.0) {
      continue;
    }
    std::ranges::fill(len_um, 0.0);
    std::ranges::fill(seg_cnt, 0);
    for (const OutWire& w : net.wires) {
      if (w.layer < 0 || w.layer >= num_fr) {
        continue;
      }
      const int z = z_of_fr_[w.layer];
      if (z < 0 || !layer_has_rule[z]) {
        continue;
      }
      len_um[z]
          += odb::Point::manhattanDistance(w.begin, w.end) / dbu_per_um;
      seg_cnt[z]++;
    }
    bool maybe = false;
    for (int z = 0; z + 1 < num_z; z++) {
      if (!layer_has_rule[z] || len_um[z] <= 0.0) {
        continue;
      }
      const double w_um = layer_width_um[z];
      const double eff_len = len_um[z] + seg_cnt[z] * w_um;
      if (layer_min_par[z] > 0.0
          && (eff_len * w_um / min_ga) >= 0.78 * layer_min_par[z]) {
        maybe = true;
        break;
      }
      if (layer_min_psr[z] > 0.0 && layer_thickness_um[z] > 0.0
          && (2.0 * eff_len * layer_thickness_um[z] / min_ga)
                 >= 0.78 * layer_min_psr[z]) {
        maybe = true;
        break;
      }
    }
    if (maybe) {
      candidates.emplace_back(net.id, db_net);
    }
  }
  if (candidates.empty()) {
    return {0, 0};
  }

  ant::AntennaChecker ant_checker(block_->getDb(), logger_);
  ant_checker.initAntennaRules();

  auto encode_temp_wire = [&](odb::dbNet* db_net, const NetData& net) {
    if (odb::dbWire* prev = db_net->getWire(); prev != nullptr) {
      odb::dbWire::destroy(prev);
    }
    odb::dbWire* wire = odb::dbWire::create(db_net);
    odb::dbWireEncoder enc;
    enc.begin(wire);
    odb::dbTechNonDefaultRule* ndr = db_net->getNonDefaultRule();
    for (const OutWire& w : net.wires) {
      if (w.begin == w.end || w.layer < 0 || w.layer >= num_fr) {
        continue;
      }
      odb::dbTechLayer* tl = odb_layers[w.layer];
      if (tl == nullptr) {
        continue;
      }
      odb::dbTechLayerRule* lrule
          = (ndr != nullptr && w.wire_type > 0) ? ndr->getLayerRule(tl)
                                                : nullptr;
      if (lrule != nullptr) {
        enc.newPath(tl, odb::dbWireType::ROUTED, lrule);
      } else {
        enc.newPath(tl, odb::dbWireType::ROUTED);
      }
      enc.addPoint(w.begin.x(), w.begin.y());
      enc.addPoint(w.end.x(), w.end.y());
    }
    for (const OutVia& v : net.vias) {
      if (v.def == nullptr) {
        continue;
      }
      const frLayerNum l1_fr = v.def->getLayer1Num();
      if (l1_fr < 0 || l1_fr >= num_fr) {
        continue;
      }
      odb::dbTechLayer* tl1 = odb_layers[l1_fr];
      if (tl1 == nullptr) {
        continue;
      }
      odb::dbTechVia* tv = db_tech->findVia(v.def->getName().c_str());
      odb::dbVia* bv
          = tv == nullptr ? block_->findVia(v.def->getName().c_str()) : nullptr;
      if (tv == nullptr && bv == nullptr) {
        continue;
      }
      odb::dbTechLayerRule* lrule
          = (ndr != nullptr && v.wire_type > 0) ? ndr->getLayerRule(tl1)
                                                : nullptr;
      if (lrule != nullptr) {
        enc.newPath(tl1, odb::dbWireType::ROUTED, lrule);
      } else {
        enc.newPath(tl1, odb::dbWireType::ROUTED);
      }
      enc.addPoint(v.point.x(), v.point.y());
      if (tv != nullptr) {
        enc.addTechVia(tv);
      } else {
        enc.addVia(bv);
      }
    }
    enc.end();
  };

  struct AntScore
  {
    int violated_pairs = 0;
    double sum_excess = 0.0;
    double max_excess = 0.0;
    std::vector<std::pair<odb::dbITerm*, int>> pin_layers;
  };
  auto eval_check = [&](const ant::NetCheck& nc) -> AntScore {
    AntScore s;
    for (const ant::PinCheck& pin : nc.pins) {
      for (const ant::LayerCheck& lc : pin.layers) {
        if (!lc.violated || lc.layer == nullptr) {
          continue;
        }
        const frLayer* fl = tech->getLayer(lc.layer->getName());
        int z = -1;
        if (fl != nullptr) {
          for (int fr = std::min<int>(fl->getLayerNum(), num_fr - 1); fr >= 0;
               fr--) {
            if (z_of_fr_[fr] >= 0) {
              z = z_of_fr_[fr];
              break;
            }
          }
        }
        s.violated_pairs++;
        auto add_ratio = [&](const ant::RatioCheck& rc) {
          if (rc.violated && rc.required > 0.0) {
            const double ex = rc.actual / rc.required;
            s.max_excess = std::max(s.max_excess, ex);
            s.sum_excess += ex - 1.0;
          }
        };
        add_ratio(lc.par);
        add_ratio(lc.car);
        if (lc.psr) {
          add_ratio(*lc.psr);
        }
        if (lc.csr) {
          add_ratio(*lc.csr);
        }
        if (z >= 0) {
          s.pin_layers.emplace_back(pin.gate, z);
        }
      }
    }
    return s;
  };
  auto strictly_better = [](const AntScore& next, const AntScore& cur) {
    if (next.violated_pairs < cur.violated_pairs) {
      return true;
    }
    if (next.violated_pairs > cur.violated_pairs) {
      return false;
    }
    return next.max_excess < cur.max_excess - 0.01
           || next.sum_excess < cur.sum_excess - 0.05;
  };
  auto rects_closer_than
      = [](const odb::Rect& a, const odb::Rect& b, const frCoord gap) {
          const frCoord dx
              = std::max(b.xMin() - a.xMax(), a.xMin() - b.xMax());
          const frCoord dy
              = std::max(b.yMin() - a.yMax(), a.yMin() - b.yMax());
          return dx < gap && dy < gap;
        };

  const bool update_fast_grid = record_fixed_ || incremental_active_;
  int64_t nets_improved = 0;
  int64_t jumpers_inserted = 0;

  constexpr float kRatioMarginPct = 2.0f;
  for (const auto& [net_id, db_net] : candidates) {
    NetData& net = nets_[net_id];
    encode_temp_wire(db_net, net);
    ant::NetCheck nc = ant_checker.checkNet(db_net, kRatioMarginPct);
    AntScore cur_score = eval_check(nc);
    if (cur_score.violated_pairs == 0) {
      odb::dbWire::destroy(db_net->getWire());
      continue;
    }

    int net_jumpers = 0;
    constexpr int kMaxJumpersPerNet = 8;
    for (int iter = 0; iter < kMaxJumpersPerNet && cur_score.violated_pairs > 0;
         iter++) {
      // Pick the lowest violating routing layer z < num_z - 1.
      int target_z = -1;
      for (const auto& [gate, z] : cur_score.pin_layers) {
        if (z >= 0 && z + 1 < num_z
            && (target_z < 0 || z < target_z)) {
          target_z = z;
        }
      }
      if (target_z < 0) {
        break;
      }
      std::vector<odb::Point> gate_pts;
      for (const auto& [gate, z] : cur_score.pin_layers) {
        if (z != target_z || gate == nullptr) {
          continue;
        }
        int gx = 0;
        int gy = 0;
        if (gate->getAvgXY(&gx, &gy)) {
          gate_pts.emplace_back(gx, gy);
        }
      }

      const frLayerNum fr_z = layers_[target_z].fr;
      const bool z_horiz = layers_[target_z].horizontal;
      const frLayerNum fr_up = layers_[target_z + 1].fr;
      const bool allow_1layer = !onTracksOnly(fr_up);
      const bool allow_2layer = (target_z + 2 < num_z);
      if (!allow_1layer && !allow_2layer) {
        break;
      }

      // Compute minimum stub/gap/bridge clearances from tech rules.
      const int gz = gridLayer(fr_z);
      const int gup = gridLayer(fr_up);
      const int gcut = (gz >= 0 && gz + 1 < track_grid_layers_) ? gz + 1 : -1;
      const frCoord width_z
          = static_cast<frCoord>(tech->getLayer(fr_z)->getWidth());
      const frCoord spc_z = std::max(
          spacing(target_z, width_z, width_z, 0),
          gz >= 0 ? static_cast<frCoord>(shape_classes_.ruleReach(gz)) : 0);
      const frCoord width_up
          = static_cast<frCoord>(tech->getLayer(fr_up)->getWidth());
      const frCoord spc_up = std::max(
          spacing(target_z + 1, width_up, width_up, 0),
          gup >= 0 ? static_cast<frCoord>(shape_classes_.ruleReach(gup)) : 0);
      const frCoord cut_reach
          = gcut >= 0 ? static_cast<frCoord>(shape_classes_.ruleReach(gcut))
                      : 0;
      const int64_t min_area_z = cleanup_layers_[target_z].rules.min_area;
      const int64_t min_area_up = cleanup_layers_[target_z + 1].rules.min_area;
      const frCoord min_area_len_z
          = (min_area_z > 0 && width_z > 0)
                ? static_cast<frCoord>((min_area_z + width_z - 1) / width_z)
                : 0;
      const frCoord min_area_len_up
          = (min_area_up > 0 && width_up > 0)
                ? static_cast<frCoord>((min_area_up + width_up - 1) / width_up)
                : 0;

      // Gather preferred-direction non-patch segments on fr_z.
      struct SegCand
      {
        size_t idx;
        int64_t dist;
        frCoord len;
      };
      std::vector<SegCand> segs;
      for (size_t wi = 0; wi < net.wires.size(); wi++) {
        const OutWire& w = net.wires[wi];
        if (w.patch || w.layer != fr_z) {
          continue;
        }
        const bool is_h = w.begin.y() == w.end.y();
        const bool is_v = w.begin.x() == w.end.x();
        if ((z_horiz && !is_h) || (!z_horiz && !is_v)) {
          continue;
        }
        const frCoord len = odb::Point::manhattanDistance(w.begin, w.end);
        if (len < 2 * layers_[target_z + 1].pitch) {
          continue;
        }
        int64_t best_d = std::numeric_limits<int64_t>::max();
        const odb::Rect wb(w.begin, w.end);
        for (const odb::Point& gp : gate_pts) {
          const int64_t dx
              = std::max<int64_t>({0, wb.xMin() - gp.x(), gp.x() - wb.xMax()});
          const int64_t dy
              = std::max<int64_t>({0, wb.yMin() - gp.y(), gp.y() - wb.yMax()});
          best_d = std::min(best_d, dx + dy);
        }
        segs.push_back({wi, best_d, len});
      }
      std::ranges::sort(segs, [](const SegCand& a, const SegCand& b) {
        if (a.dist != b.dist) {
          return a.dist < b.dist;
        }
        return a.len > b.len;
      });

      const std::vector<br::Coord>& cross_tracks
          = graph_.layers[target_z + 1].tracks;
      bool placed_one = false;

      for (size_t sc = 0; sc < segs.size() && sc < 24 && !placed_one; sc++) {
        const size_t wi = segs[sc].idx;
        const OutWire orig_w = net.wires[wi];
        const int wt = orig_w.wire_type;
        if (wt < 0 || wt >= static_cast<int>(type_vias_.size())
            || target_z >= static_cast<int>(type_vias_[wt].size())) {
          continue;
        }
        const frViaDef* via_def = type_vias_[wt][target_z];
        if (via_def == nullptr) {
          continue;
        }
        const frVia probe_via(via_def, odb::Point(0, 0));
        const odb::Rect bot_pad = probe_via.getLayer1BBox();
        const odb::Rect top_pad = probe_via.getLayer2BBox();
        const odb::Rect cut_box = probe_via.getCutBBox();
        const frCoord pad1_half
            = z_horiz ? std::max(-bot_pad.xMin(), bot_pad.xMax())
                      : std::max(-bot_pad.yMin(), bot_pad.yMax());
        const frCoord pad2_half
            = z_horiz ? std::max(-top_pad.xMin(), top_pad.xMax())
                      : std::max(-top_pad.yMin(), top_pad.yMax());
        const frCoord cut_half
            = z_horiz ? std::max(-cut_box.xMin(), cut_box.xMax())
                      : std::max(-cut_box.yMin(), cut_box.yMax());

        const frCoord w_track = z_horiz ? orig_w.begin.y() : orig_w.begin.x();
        const frCoord w_lo = z_horiz ? std::min(orig_w.begin.x(), orig_w.end.x())
                                     : std::min(orig_w.begin.y(), orig_w.end.y());
        const frCoord w_hi = z_horiz ? std::max(orig_w.begin.x(), orig_w.end.x())
                                     : std::max(orig_w.begin.y(), orig_w.end.y());
        const frCoord min_stub = std::max(spc_z + pad1_half, min_area_len_z);
        const frCoord min_span_z = 2 * pad1_half + spc_z;
        const frCoord min_span_cut = 2 * cut_half + cut_reach;
        const frCoord min_span_area
            = std::max<frCoord>(0, min_area_len_up - 2 * pad2_half);
        const frCoord min_span
            = std::max({min_span_z, min_span_cut, min_span_area});

        auto it_lo = std::ranges::lower_bound(cross_tracks, w_lo + min_stub);
        auto it_hi = std::ranges::upper_bound(cross_tracks, w_hi - min_stub);
        const int idx_lo = static_cast<int>(it_lo - cross_tracks.begin());
        const int idx_hi = static_cast<int>(it_hi - cross_tracks.begin()) - 1;
        if (idx_hi <= idx_lo) {
          continue;
        }

        // Order candidate cut start indices closest to nearest violated gate.
        frCoord target_pos = (w_lo + w_hi) / 2;
        if (!gate_pts.empty()) {
          int64_t best_d = std::numeric_limits<int64_t>::max();
          for (const odb::Point& gp : gate_pts) {
            const frCoord along = z_horiz ? gp.x() : gp.y();
            const frCoord perp = z_horiz ? gp.y() : gp.x();
            const int64_t d = std::abs(perp - w_track)
                              + std::max<int64_t>({0, w_lo - along, along - w_hi});
            if (d < best_d) {
              best_d = d;
              target_pos = std::clamp(along, w_lo, w_hi);
            }
          }
        }

        std::vector<std::pair<int, int>> pair_cands;
        for (int a = idx_lo; a < idx_hi; a++) {
          int b = a + 1;
          while (b <= idx_hi && cross_tracks[b] - cross_tracks[a] < min_span) {
            b++;
          }
          if (b <= idx_hi) {
            pair_cands.emplace_back(a, b);
          }
        }
        if (pair_cands.empty()) {
          continue;
        }
        std::ranges::sort(
            pair_cands, [&](const auto& p, const auto& q) {
              const frCoord mp = (cross_tracks[p.first] + cross_tracks[p.second]) / 2;
              const frCoord mq = (cross_tracks[q.first] + cross_tracks[q.second]) / 2;
              return std::abs(mp - target_pos) < std::abs(mq - target_pos);
            });
        // Pick up to 12 well-distributed candidates (nearest + mid/spread).
        std::vector<std::pair<int, int>> sampled;
        const size_t n_pc = pair_cands.size();
        for (size_t k = 0; k < std::min<size_t>(8, n_pc); k++) {
          sampled.push_back(pair_cands[k]);
        }
        if (n_pc > 8) {
          sampled.push_back(pair_cands[n_pc / 2]);
          sampled.push_back(pair_cands[(3 * n_pc) / 4]);
          sampled.push_back(pair_cands[n_pc - 1]);
        }

        for (const auto& [ia, ib] : sampled) {
          if (placed_one) {
            break;
          }
          const frCoord p1 = cross_tracks[ia];
          const frCoord p2 = cross_tracks[ib];
          const odb::Point A = z_horiz ? odb::Point(p1, w_track)
                                       : odb::Point(w_track, p1);
          const odb::Point B = z_horiz ? odb::Point(p2, w_track)
                                       : odb::Point(w_track, p2);
          const odb::Point W0 = z_horiz ? odb::Point(w_lo, w_track)
                                        : odb::Point(w_track, w_lo);
          const odb::Point W1 = z_horiz ? odb::Point(w_hi, w_track)
                                        : odb::Point(w_track, w_hi);

          // 1. Topology & same-net clearance on layer z in the cut region.
          const OutVia va{via_def, A, wt};
          const OutVia vb{via_def, B, wt};
          const frVia fva(via_def, A);
          const frVia fvb(via_def, B);
          odb::Rect cut_env = fva.getLayer1BBox();
          cut_env.merge(fvb.getLayer1BBox());
          bool safe_z = true;
          for (size_t k = 0; k < net.wires.size() && safe_z; k++) {
            if (k == wi || net.wires[k].layer != fr_z) {
              continue;
            }
            if (rects_closer_than(wireShape(net.wires[k]).rect, cut_env, spc_z)) {
              safe_z = false;
            }
          }
          for (size_t k = 0; k < net.vias.size() && safe_z; k++) {
            const OutVia& ev = net.vias[k];
            if (ev.def->getLayer1Num() == fr_z) {
              const frVia fv(ev.def, ev.point);
              if (rects_closer_than(fv.getLayer1BBox(), cut_env, spc_z)) {
                safe_z = false;
              }
            }
            if (ev.def->getLayer2Num() == fr_z) {
              const frVia fv(ev.def, ev.point);
              if (rects_closer_than(fv.getLayer2BBox(), cut_env, spc_z)) {
                safe_z = false;
              }
            }
            if (ev.def->getCutLayerNum() == via_def->getCutLayerNum()) {
              const frVia fv(ev.def, ev.point);
              if (rects_closer_than(fv.getCutBBox(), fva.getCutBBox(), cut_reach)
                  || rects_closer_than(
                      fv.getCutBBox(), fvb.getCutBBox(), cut_reach)) {
                safe_z = false;
              }
            }
          }
          for (const auto& [pl, pp] : net.pin_points) {
            if (pl == fr_z
                && rects_closer_than(odb::Rect(pp, pp), cut_env, spc_z)) {
              safe_z = false;
              break;
            }
          }
          if (!safe_z) {
            continue;
          }
          bool on_pin = false;
          for (const odb::Point& p : {A, B}) {
            for (const frLayerNum pl : {fr_z, fr_up}) {
              forEachNetPinAt(design_->getRegionQuery(),
                              net.net,
                              pl,
                              p,
                              [&](const frBlockObject*, const odb::Rect&) {
                                on_pin = true;
                              });
            }
          }
          if (on_pin) {
            continue;
          }

          // Try 1-layer jumper (z -> z+1 -> z).
          if (allow_1layer) {
            const OutWire w_bridge{fr_up, A, B, false, wt};
            const OutWire w_left{fr_z, W0, A, false, wt};
            const OutWire w_right{fr_z, B, W1, false, wt};
            const RShape s_bridge = wireShape(w_bridge);
            odb::Rect up_env = s_bridge.rect;
            up_env.merge(fva.getLayer2BBox());
            up_env.merge(fvb.getLayer2BBox());
            // Same-net clearance on fr_up.
            bool safe_up = true;
            for (const OutWire& ew : net.wires) {
              if (ew.layer == fr_up
                  && rects_closer_than(wireShape(ew).rect, up_env, spc_up)) {
                safe_up = false;
                break;
              }
            }
            for (const OutVia& ev : net.vias) {
              if (!safe_up) {
                break;
              }
              if (ev.def->getLayer1Num() == fr_up) {
                const frVia fv(ev.def, ev.point);
                if (rects_closer_than(fv.getLayer1BBox(), up_env, spc_up)) {
                  safe_up = false;
                }
              }
              if (ev.def->getLayer2Num() == fr_up) {
                const frVia fv(ev.def, ev.point);
                if (rects_closer_than(fv.getLayer2BBox(), up_env, spc_up)) {
                  safe_up = false;
                }
              }
            }
            for (const auto& [pl, pp] : net.pin_points) {
              if (pl == fr_up
                  && rects_closer_than(odb::Rect(pp, pp), up_env, spc_up)) {
                safe_up = false;
                break;
              }
            }
            if (safe_up) {
              // Inter-net and fixed-shape DRC check for all new shapes.
              std::vector<RShape> new_shapes;
              new_shapes.push_back(wireShape(w_left));
              new_shapes.push_back(wireShape(w_right));
              new_shapes.push_back(s_bridge);
              viaShapes(va, new_shapes);
              viaShapes(vb, new_shapes);
              bool drc_ok = true;
              for (const RShape& ns : new_shapes) {
                if (shapeConflicts(ns, net.id, nullptr)) {
                  drc_ok = false;
                  break;
                }
              }
              if (drc_ok) {
                // Verify exact antenna improvement before committing.
                net.wires[wi] = w_left;
                net.wires.push_back(w_right);
                net.wires.push_back(w_bridge);
                net.vias.push_back(va);
                net.vias.push_back(vb);
                encode_temp_wire(db_net, net);
                const ant::NetCheck next_nc
                    = ant_checker.checkNet(db_net, kRatioMarginPct);
                const AntScore next_score = eval_check(next_nc);
                if (strictly_better(next_score, cur_score)) {
                  const RShape old_s = wireShape(orig_w);
                  br::FastGridBuilder::PendingRemovals pending;
                  changeShape(old_s,
                              routedType(old_s.role),
                              net.id,
                              false,
                              nullptr,
                              update_fast_grid ? &pending : nullptr,
                              update_fast_grid);
                  if (update_fast_grid) {
                    fast_builder_.flush(pending);
                  }
                  for (const RShape& ns : new_shapes) {
                    changeShape(ns,
                                routedType(ns.role),
                                net.id,
                                true,
                                nullptr,
                                nullptr,
                                update_fast_grid);
                  }
                  shapesOf(net, net.shapes);
                  cur_score = std::move(next_score);
                  net_jumpers++;
                  placed_one = true;
                  continue;
                }
                // Revert trial.
                net.wires[wi] = orig_w;
                net.wires.pop_back();
                net.wires.pop_back();
                net.vias.pop_back();
                net.vias.pop_back();
              }
            }
          }
        }
      }
      if (!placed_one) {
        break;
      }
    }

    if (odb::dbWire* tmp = db_net->getWire(); tmp != nullptr) {
      odb::dbWire::destroy(tmp);
    }
    if (net_jumpers > 0) {
      nets_improved++;
      jumpers_inserted += net_jumpers;
    }
  }

  return {nets_improved, jumpers_inserted};
}

std::pair<int64_t, int64_t> BonnRouteDRImpl::upgradeMultiCutVias()
{
  if (layers_.size() < 2) {
    return {0, 0};
  }
  frTechObject* tech = design_->getTech();
  const int num_z = static_cast<int>(layers_.size());
  const int num_fr = static_cast<int>(z_of_fr_.size());
  const frCoord mfg = std::max<frCoord>(1, tech->getManufacturingGrid());
  auto snap_mfg = [mfg](const frCoord v) -> frCoord {
    return (v >= 0 ? (v / mfg) : -((-v + mfg - 1) / mfg)) * mfg;
  };

  std::vector<std::vector<const frViaDef*>> cands(num_z - 1);
  bool any_cand = false;
  for (int z = 0; z + 1 < num_z; z++) {
    if (type_vias_.empty() || z >= static_cast<int>(type_vias_[0].size())
        || type_vias_[0][z] == nullptr) {
      continue;
    }
    const frViaDef* def1 = type_vias_[0][z];
    const frLayerNum fr_lo = layers_[z].fr;
    const frLayerNum fr_hi = layers_[z + 1].fr;
    const frLayerNum fr_cut = def1->getCutLayerNum();
    const frLayer* cut_layer = tech->getLayer(fr_cut);
    if (cut_layer == nullptr) {
      continue;
    }
    // 1. Prefer explicit default 2-cut LEF VIA definitions on layers without
    //    LEF58 cut classes (avoid wide-wire/PDN multi-cut vias that require
    //    specialized LEF58 enclosure rules on standard-width signal wires).
    const bool has_cut_classes
        = !shape_classes_.layer(br::viaGridLayer(z)).cut_classes.empty();
    if (!has_cut_classes && !onTracksOnly(fr_lo) && !onTracksOnly(fr_hi)) {
      const frVia v1_ref(def1);
      const frCoord max_w1 = 2 * std::max(v1_ref.getLayer1BBox().dx(),
                                          v1_ref.getLayer1BBox().dy());
      const frCoord max_w2 = 2 * std::max(v1_ref.getLayer2BBox().dx(),
                                          v1_ref.getLayer2BBox().dy());
      for (const frViaDef* vd : cut_layer->getViaDefs()) {
        if (vd == nullptr || !vd->getDefault() || vd->getLayer1Num() != fr_lo
            || vd->getLayer2Num() != fr_hi || vd->getCutFigs().size() != 2) {
          continue;
        }
        const frVia vc(vd);
        if (std::min(vc.getLayer1BBox().dx(), vc.getLayer1BBox().dy()) > max_w1
            || std::min(vc.getLayer2BBox().dx(), vc.getLayer2BBox().dy())
                   > max_w2) {
          continue;
        }
        cands[z].push_back(vd);
      }
    }
    std::ranges::sort(cands[z], [](const frViaDef* a, const frViaDef* b) {
      const frVia va(a);
      const frVia vb(b);
      const int64_t aa
          = va.getLayer1BBox().area() + va.getLayer2BBox().area();
      const int64_t ab
          = vb.getLayer1BBox().area() + vb.getLayer2BBox().area();
      if (aa != ab) {
        return aa < ab;
      }
      return a->getName() < b->getName();
    });
    // 2. Optional synthesis from ODB VIARULE GENERATE when multi_cut_vias >= 2
    //    on bidirectional layers without LEF58 cut classes.
    if (cands[z].empty() && params_.multi_cut_vias >= 2 && block_ != nullptr
        && !onTracksOnly(fr_lo) && !onTracksOnly(fr_hi) && !has_cut_classes) {
      odb::dbTech* db_tech = block_->getDb()->getTech();
      odb::dbTechLayer* odb_lo = db_tech != nullptr
                                     ? db_tech->findLayer(
                                           tech->getLayer(fr_lo)->getName().c_str())
                                     : nullptr;
      odb::dbTechLayer* odb_cut = db_tech != nullptr
                                      ? db_tech->findLayer(
                                            cut_layer->getName().c_str())
                                      : nullptr;
      odb::dbTechLayer* odb_hi = db_tech != nullptr
                                     ? db_tech->findLayer(
                                           tech->getLayer(fr_hi)->getName().c_str())
                                     : nullptr;
      odb::dbTechViaGenerateRule* chosen_rule = nullptr;
      odb::dbTechViaLayerRule* lr_lo = nullptr;
      odb::dbTechViaLayerRule* lr_cut = nullptr;
      odb::dbTechViaLayerRule* lr_hi = nullptr;
      if (odb_lo != nullptr && odb_cut != nullptr && odb_hi != nullptr) {
        for (odb::dbTechViaGenerateRule* r : db_tech->getViaGenerateRules()) {
          if (r->getViaLayerRuleCount() != 3) {
            continue;
          }
          odb::dbTechViaLayerRule* a = nullptr;
          odb::dbTechViaLayerRule* b = nullptr;
          odb::dbTechViaLayerRule* c = nullptr;
          for (uint32_t k = 0; k < 3; k++) {
            odb::dbTechViaLayerRule* lr = r->getViaLayerRule(k);
            if (lr->getLayer() == odb_lo) {
              a = lr;
            } else if (lr->getLayer() == odb_cut) {
              b = lr;
            } else if (lr->getLayer() == odb_hi) {
              c = lr;
            }
          }
          if (a != nullptr && b != nullptr && c != nullptr) {
            if (chosen_rule == nullptr || r->isDefault()) {
              chosen_rule = r;
              lr_lo = a;
              lr_cut = b;
              lr_hi = c;
              if (r->isDefault()) {
                break;
              }
            }
          }
        }
      }
      if (chosen_rule != nullptr) {
        const frVia v1(def1);
        const odb::Rect c1 = v1.getCutBBox();
        const odb::Rect b1 = v1.getLayer1BBox();
        const odb::Rect t1 = v1.getLayer2BBox();
        odb::Rect rcut;
        const bool has_rcut = lr_cut->hasRect() && (lr_cut->getRect(rcut), true);
        const frCoord cw = (has_rcut && rcut.dx() > 0) ? rcut.dx() : c1.dx();
        const frCoord ch = (has_rcut && rcut.dy() > 0) ? rcut.dy() : c1.dy();
        int spx = 0;
        int spy = 0;
        if (lr_cut->hasSpacing()) {
          lr_cut->getSpacing(spx, spy);
        }
        const frCoord min_c_spc
            = cut_layer->hasCutSpacing() ? cut_layer->getCutSpacingValue() : 0;
        const frCoord pitch_x = std::max<frCoord>(spx, cw + min_c_spc);
        const frCoord pitch_y = std::max<frCoord>(spy, ch + min_c_spc);
        int e1x = 0;
        int e1y = 0;
        if (lr_lo->hasEnclosure()) {
          lr_lo->getEnclosure(e1x, e1y);
        }
        int e2x = 0;
        int e2y = 0;
        if (lr_hi->hasEnclosure()) {
          lr_hi->getEnclosure(e2x, e2y);
        }
        const frCoord enc1_x = std::max<frCoord>(
            e1x, std::max(c1.xMin() - b1.xMin(), b1.xMax() - c1.xMax()));
        const frCoord enc1_y = std::max<frCoord>(
            e1y, std::max(c1.yMin() - b1.yMin(), b1.yMax() - c1.yMax()));
        const frCoord enc2_x = std::max<frCoord>(
            e2x, std::max(c1.xMin() - t1.xMin(), t1.xMax() - c1.xMax()));
        const frCoord enc2_y = std::max<frCoord>(
            e2y, std::max(c1.yMin() - t1.yMin(), t1.yMax() - c1.yMax()));
        auto make_2cut = [&](const bool horiz, const char* suffix) {
          const frCoord step = horiz ? pitch_x : pitch_y;
          if (cw <= 0 || ch <= 0 || step <= 0) {
            return;
          }
          const frCoord lo_c = snap_mfg(-(step / 2));
          const frCoord hi_c = lo_c + ((step + mfg - 1) / mfg) * mfg;
          const odb::Rect cut_a
              = horiz ? odb::Rect(lo_c - cw / 2, -ch / 2, lo_c + cw / 2, ch / 2)
                      : odb::Rect(-cw / 2, lo_c - ch / 2, cw / 2, lo_c + ch / 2);
          const odb::Rect cut_b
              = horiz ? odb::Rect(hi_c - cw / 2, -ch / 2, hi_c + cw / 2, ch / 2)
                      : odb::Rect(-cw / 2, hi_c - ch / 2, cw / 2, hi_c + ch / 2);
          if (horiz && (cut_b.xMin() - cut_a.xMax()) < min_c_spc) {
            return;
          }
          if (!horiz && (cut_b.yMin() - cut_a.yMax()) < min_c_spc) {
            return;
          }
          odb::Rect ucut = cut_a;
          ucut.merge(cut_b);
          const odb::Rect bot_box(ucut.xMin() - enc1_x,
                                  ucut.yMin() - enc1_y,
                                  ucut.xMax() + enc1_x,
                                  ucut.yMax() + enc1_y);
          const odb::Rect top_box(ucut.xMin() - enc2_x,
                                  ucut.yMin() - enc2_y,
                                  ucut.xMax() + enc2_x,
                                  ucut.yMax() + enc2_y);
          const std::string name = chosen_rule->getName() + suffix;
          const frViaDef* existing = nullptr;
          for (const auto& uv : tech->getVias()) {
            if (uv->getName() == name) {
              existing = uv.get();
              break;
            }
          }
          if (existing != nullptr) {
            cands[z].push_back(existing);
            return;
          }
          auto vd = std::make_unique<frViaDef>(name);
          auto bot = std::make_unique<frRect>();
          bot->setBBox(bot_box);
          bot->setLayerNum(fr_lo);
          vd->addLayer1Fig(std::move(bot));
          auto top = std::make_unique<frRect>();
          top->setBBox(top_box);
          top->setLayerNum(fr_hi);
          vd->addLayer2Fig(std::move(top));
          for (const odb::Rect& cb : {cut_a, cut_b}) {
            auto cf = std::make_unique<frRect>();
            cf->setBBox(cb);
            cf->setLayerNum(fr_cut);
            vd->addCutFig(std::move(cf));
          }
          if (def1->getCutClassIdx() >= 0) {
            vd->setCutClassIdx(def1->getCutClassIdx());
          }
          vd->setAddedByRouter(true);
          if (const frViaDef* added = tech->addVia(std::move(vd));
              added != nullptr) {
            cands[z].push_back(added);
          }
        };
        make_2cut(true, "_BR2H");
        make_2cut(false, "_BR2V");
      }
    }
    if (!cands[z].empty()) {
      any_cand = true;
    }
  }
  if (!any_cand) {
    return {0, 0};
  }

  std::vector<frCoord> spc_layer(num_z, 0);
  std::vector<frCoord> cut_spc_z(num_z - 1, 0);
  for (int z = 0; z < num_z; z++) {
    const frCoord w = static_cast<frCoord>(tech->getLayer(layers_[z].fr)->getWidth());
    const int g = gridLayer(layers_[z].fr);
    spc_layer[z] = std::max(
        spacing(z, w, w, 0),
        g >= 0 ? static_cast<frCoord>(shape_classes_.ruleReach(g)) : 0);
    if (z + 1 < num_z) {
      const int gc = (g >= 0 && g + 1 < track_grid_layers_) ? g + 1 : -1;
      cut_spc_z[z]
          = gc >= 0 ? static_cast<frCoord>(shape_classes_.ruleReach(gc)) : 0;
    }
  }

  auto rects_closer_than
      = [](const odb::Rect& a, const odb::Rect& b, const frCoord gap) {
          const frCoord dx
              = std::max(b.xMin() - a.xMax(), a.xMin() - b.xMax());
          const frCoord dy
              = std::max(b.yMin() - a.yMax(), a.yMin() - b.yMax());
          return dx < gap && dy < gap;
        };

  auto candidate_ok = [&](const NetData& net,
                          const size_t vi,
                          const int z,
                          const frViaDef* mc_def,
                          std::vector<RShape>& out_shapes) -> bool {
    const odb::Point pt = net.vias[vi].point;
    const frLayerNum fr_lo = layers_[z].fr;
    const frLayerNum fr_hi = layers_[z + 1].fr;
    const frLayerNum fr_cut = mc_def->getCutLayerNum();
    out_shapes.clear();
    viaShapes({mc_def, pt, 0}, out_shapes);
    // 1. Inter-net and fixed-shape legality.
    for (const RShape& s : out_shapes) {
      if (shapeConflicts(s, net.id, nullptr)) {
        return false;
      }
    }
    // 2. Same-net clearance: do not introduce spacing or cut-spacing violations
    //    with non-touching shapes/vias of the same net.
    const frVia mv(mc_def, pt);
    const odb::Rect pad_lo = mv.getLayer1BBox();
    const odb::Rect pad_hi = mv.getLayer2BBox();
    const odb::dbTransform xform(pt);
    std::vector<odb::Rect> new_cuts;
    for (const auto& fig : mc_def->getCutFigs()) {
      odb::Rect cr = fig->getBBox();
      xform.apply(cr);
      new_cuts.push_back(cr);
    }
    const frCoord s_lo = spc_layer[z];
    const frCoord s_hi = spc_layer[z + 1];
    const frCoord s_cut = cut_spc_z[z];
    for (const OutWire& w : net.wires) {
      if (w.layer == fr_lo) {
        const odb::Rect r = wireShape(w).rect;
        if (!r.intersects(pad_lo) && rects_closer_than(r, pad_lo, s_lo)) {
          return false;
        }
      } else if (w.layer == fr_hi) {
        const odb::Rect r = wireShape(w).rect;
        if (!r.intersects(pad_hi) && rects_closer_than(r, pad_hi, s_hi)) {
          return false;
        }
      }
    }
    for (size_t k = 0; k < net.vias.size(); k++) {
      if (k == vi) {
        continue;
      }
      const OutVia& ev = net.vias[k];
      const frVia fv(ev.def, ev.point);
      if (ev.def->getLayer1Num() == fr_lo) {
        const odb::Rect r = fv.getLayer1BBox();
        if (!r.intersects(pad_lo) && rects_closer_than(r, pad_lo, s_lo)) {
          return false;
        }
      }
      if (ev.def->getLayer2Num() == fr_lo) {
        const odb::Rect r = fv.getLayer2BBox();
        if (!r.intersects(pad_lo) && rects_closer_than(r, pad_lo, s_lo)) {
          return false;
        }
      }
      if (ev.def->getLayer1Num() == fr_hi) {
        const odb::Rect r = fv.getLayer1BBox();
        if (!r.intersects(pad_hi) && rects_closer_than(r, pad_hi, s_hi)) {
          return false;
        }
      }
      if (ev.def->getLayer2Num() == fr_hi) {
        const odb::Rect r = fv.getLayer2BBox();
        if (!r.intersects(pad_hi) && rects_closer_than(r, pad_hi, s_hi)) {
          return false;
        }
      }
      if (ev.def->getCutLayerNum() == fr_cut && s_cut > 0) {
        const odb::dbTransform ex(ev.point);
        for (const auto& ef : ev.def->getCutFigs()) {
          odb::Rect er = ef->getBBox();
          ex.apply(er);
          for (const odb::Rect& nc : new_cuts) {
            if (rects_closer_than(er, nc, s_cut)) {
              return false;
            }
          }
        }
      }
    }
    return true;
  };

  auto via_eligible = [&](const NetData& net, const size_t vi, int& out_z) {
    const OutVia& va = net.vias[vi];
    if (va.def == nullptr || va.wire_type != 0
        || va.def->getCutFigs().size() != 1) {
      return false;
    }
    const frLayerNum fr_lo = va.def->getLayer1Num();
    const frLayerNum fr_hi = va.def->getLayer2Num();
    if (fr_lo < 0 || fr_lo >= num_fr || fr_hi < 0 || fr_hi >= num_fr) {
      return false;
    }
    const int z = z_of_fr_[fr_lo];
    if (z < 0 || z + 1 >= num_z || layers_[z + 1].fr != fr_hi
        || cands[z].empty()) {
      return false;
    }
    if (atAccessPoint(net, fr_lo, va.point)
        || atAccessPoint(net, fr_hi, va.point)) {
      return false;
    }
    bool on_pin = false;
    for (const frLayerNum pl : {fr_lo, fr_hi}) {
      forEachNetPinAt(design_->getRegionQuery(),
                      net.net,
                      pl,
                      va.point,
                      [&](const frBlockObject*, const odb::Rect&) {
                        on_pin = true;
                      });
    }
    if (on_pin) {
      return false;
    }
    out_z = z;
    return true;
  };

  // Parallel read-only pre-screen.
  const size_t num_nets = nets_.size();
  std::vector<uint8_t> may_upgrade(num_nets, 0);
  const int threads = std::max(1, static_cast<int>(workers_.size()));
  std::vector<int64_t> thread_eligible(threads, 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
  for (size_t ni = 0; ni < num_nets; ni++) {
    const NetData& net = nets_[ni];
    if (!net.routed || net.skip || net.wire_type != 0 || net.vias.empty()) {
      continue;
    }
    const int tid = omp_get_thread_num();
    std::vector<RShape> tmp;
    for (size_t vi = 0; vi < net.vias.size(); vi++) {
      int z = -1;
      if (!via_eligible(net, vi, z)) {
        continue;
      }
      thread_eligible[tid]++;
      if (!may_upgrade[ni]) {
        for (const frViaDef* mc_def : cands[z]) {
          if (candidate_ok(net, vi, z, mc_def, tmp)) {
            may_upgrade[ni] = 1;
            break;
          }
        }
      }
    }
  }
  int64_t eligible = 0;
  for (const int64_t c : thread_eligible) {
    eligible += c;
  }

  const bool update_fast_grid = record_fixed_ || incremental_active_;
  int64_t upgraded = 0;
  std::vector<RShape> old_shapes;
  std::vector<RShape> new_shapes;
  for (size_t ni = 0; ni < num_nets; ni++) {
    if (!may_upgrade[ni]) {
      continue;
    }
    NetData& net = nets_[ni];
    bool net_changed = false;
    for (size_t vi = 0; vi < net.vias.size(); vi++) {
      int z = -1;
      if (!via_eligible(net, vi, z)) {
        continue;
      }
      for (const frViaDef* mc_def : cands[z]) {
        if (!candidate_ok(net, vi, z, mc_def, new_shapes)) {
          continue;
        }
        old_shapes.clear();
        viaShapes(net.vias[vi], old_shapes);
        br::FastGridBuilder::PendingRemovals pending;
        for (const RShape& os : old_shapes) {
          changeShape(os,
                      routedType(os.role),
                      net.id,
                      false,
                      nullptr,
                      update_fast_grid ? &pending : nullptr,
                      update_fast_grid);
        }
        if (update_fast_grid) {
          fast_builder_.flush(pending);
        }
        for (const RShape& ns : new_shapes) {
          changeShape(ns,
                      routedType(ns.role),
                      net.id,
                      true,
                      nullptr,
                      nullptr,
                      update_fast_grid);
        }
        net.vias[vi].def = mc_def;
        upgraded++;
        net_changed = true;
        break;
      }
    }
    if (net_changed) {
      shapesOf(net, net.shapes);
    }
  }
  return {upgraded, eligible};
}

struct BonnRouteDRImpl::NotchFillIndex
{
  int tiles_x = 1;
  int tiles_y = 1;
  frCoord x0 = 0;
  frCoord y0 = 0;
  frCoord dx = 1;
  frCoord dy = 1;
  std::vector<std::vector<std::vector<odb::Rect>>> buckets;

  int tileX(const int64_t x) const
  {
    return static_cast<int>(
        std::clamp<int64_t>(br::floorDivide(x - x0, dx), 0, tiles_x - 1));
  }
  int tileY(const int64_t y) const
  {
    return static_cast<int>(
        std::clamp<int64_t>(br::floorDivide(y - y0, dy), 0, tiles_y - 1));
  }
  void init(const size_t num_layers,
            const frCoord x0_in,
            const frCoord dx_in,
            const int tx,
            const frCoord y0_in,
            const frCoord dy_in,
            const int ty)
  {
    tiles_x = std::max(1, tx);
    tiles_y = std::max(1, ty);
    x0 = x0_in;
    y0 = y0_in;
    dx = std::max<frCoord>(1, dx_in);
    dy = std::max<frCoord>(1, dy_in);
    buckets.assign(num_layers,
                   std::vector<std::vector<odb::Rect>>(
                       static_cast<size_t>(tiles_x) * tiles_y));
  }
  void insert(const int z, const odb::Rect& rect)
  {
    const int xlo = tileX(rect.xMin());
    const int xhi = tileX(rect.xMax());
    const int ylo = tileY(rect.yMin());
    const int yhi = tileY(rect.yMax());
    auto& layer_buckets = buckets[z];
    for (int ty = ylo; ty <= yhi; ty++) {
      for (int tx = xlo; tx <= xhi; tx++) {
        layer_buckets[static_cast<size_t>(ty) * tiles_x + tx].push_back(rect);
      }
    }
  }
  bool conflicts(const int z, const odb::Rect& fill, const frCoord need) const
  {
    const int xlo = tileX(static_cast<int64_t>(fill.xMin()) - need);
    const int xhi = tileX(static_cast<int64_t>(fill.xMax()) + need);
    const int ylo = tileY(static_cast<int64_t>(fill.yMin()) - need);
    const int yhi = tileY(static_cast<int64_t>(fill.yMax()) + need);
    const auto& layer_buckets = buckets[z];
    for (int ty = ylo; ty <= yhi; ty++) {
      for (int tx = xlo; tx <= xhi; tx++) {
        for (const odb::Rect& o :
             layer_buckets[static_cast<size_t>(ty) * tiles_x + tx]) {
          const int ddx
              = std::max(o.xMin() - fill.xMax(), fill.xMin() - o.xMax());
          const int ddy
              = std::max(o.yMin() - fill.yMax(), fill.yMin() - o.yMax());
          if (std::max(ddx, ddy) < need) {
            return true;
          }
        }
      }
    }
    return false;
  }
};

void BonnRouteDRImpl::writeNets()
{
  frTechObject* tech = design_->getTech();
  // Counters of one net's write, summed over the nets afterwards.
  struct WriteCounts
  {
    int64_t guard_via_contacts = 0;
    int64_t guard_nets = 0;
    int64_t guard_contacts = 0;
    int64_t wrong_way_nets = 0;
    int64_t uncontacted_nets = 0;
    int64_t uncontacted_pins = 0;
    int64_t connected_vias = 0;
  };
  // Writes one net's routing as FlexDR objects; false when a guard leaves
  // the net to FlexDR. Reads the design, the region query and the net's
  // own data, and writes only the net's NetData and frNet, so that nets are
  // written in parallel.
  auto write_net = [&](NetData& data, WriteCounts& counts) {
    frNet* net = data.net;
    // Preserve interior wire junctions through FlexDR's overlap merging.
    std::vector<br::WireSegment> segments;
    for (const OutWire& w : data.wires) {
      if (!w.patch) {
        segments.push_back({w.layer, toGrid(w.begin), toGrid(w.end)});
      }
    }
    const auto crossings = br::interiorWireCrossings(segments);
    size_t segment_index = 0;
    std::vector<std::array<bool, 2>> junction_ends;
    // Split wires at planar pin points and at crossing junctions.
    std::vector<OutWire> wires;
    std::vector<OutWire> patches;
    for (const OutWire& w : data.wires) {
      if (w.patch) {
        patches.push_back(w);
        continue;
      }
      const auto& joints = crossings[segment_index++];
      std::vector<odb::Point> cuts{w.begin, w.end};
      for (const br::GridPoint& point : joints) {
        cuts.push_back(toPoint(point));
      }
      for (const auto& [layer, p] : data.pin_points) {
        const bool on_x = w.begin.y() == w.end.y() && p.y() == w.begin.y()
                          && p.x() > std::min(w.begin.x(), w.end.x())
                          && p.x() < std::max(w.begin.x(), w.end.x());
        const bool on_y = w.begin.x() == w.end.x() && p.x() == w.begin.x()
                          && p.y() > std::min(w.begin.y(), w.end.y())
                          && p.y() < std::max(w.begin.y(), w.end.y());
        if (layer == w.layer && (on_x || on_y)) {
          cuts.push_back(p);
        }
      }
      std::ranges::sort(cuts, [](const odb::Point& a, const odb::Point& b) {
        return std::make_pair(a.x(), a.y()) < std::make_pair(b.x(), b.y());
      });
      cuts.erase(std::ranges::unique(cuts).begin(), cuts.end());
      for (size_t k = 0; k + 1 < cuts.size(); k++) {
        wires.push_back({w.layer, cuts[k], cuts[k + 1], w.patch, w.wire_type});
        junction_ends.push_back(
            {std::binary_search(joints.begin(), joints.end(), toGrid(cuts[k])),
             std::binary_search(
                 joints.begin(), joints.end(), toGrid(cuts[k + 1]))});
      }
    }
    // Contact guard: FlexDR's clean-up needs every pin contact at one of the
    // pin's access points; otherwise the net is left to FlexDR.
    counts.guard_via_contacts
        += pinContactViolations(data, wires, data.vias, true);
    if (const int64_t bad = pinContactViolations(data, wires, data.vias)) {
      counts.guard_nets++;
      counts.guard_contacts += bad;
      data.left_guard = kGuardPinContact;
      data.routed = false;
      data.wires.clear();
      data.vias.clear();
      return false;
    }
    // Wrong-way or off-track wires on layers that only allow on-track
    // preferred wires (asap7 M1-M3): FlexDR cannot reach a worker-boundary
    // point of such a wire (DRT-0255); leave the net to FlexDR.
    if (!std::ranges::all_of(wires,
                             [&](const OutWire& w) { return wireOnTracks(w); })
        || !std::ranges::all_of(
            patches, [&](const OutWire& w) { return wireOnTracks(w); })) {
      counts.wrong_way_nets++;
      data.left_guard = kGuardOnTrack;
      data.routed = false;
      data.wires.clear();
      data.vias.clear();
      return false;
    }
    // Every pin of the net needs a contact FlexDR recognises; a pin without
    // one stops FlexDR's connectivity check (DRT-0206). Leave the net to
    // FlexDR instead.
    if (const int missing = pinsWithoutContact(data, wires)) {
      counts.uncontacted_nets++;
      counts.uncontacted_pins += missing;
      data.left_guard = kGuardMissingContact;
      data.routed = false;
      data.wires.clear();
      data.vias.clear();
      return false;
    }
    for (size_t wire_index = 0; wire_index < wires.size(); wire_index++) {
      const OutWire& w = wires[wire_index];
      if (w.begin == w.end) {
        continue;
      }
      auto seg = std::make_unique<frPathSeg>();
      const odb::Point b(std::min(w.begin.x(), w.end.x()),
                         std::min(w.begin.y(), w.end.y()));
      const odb::Point e(std::max(w.begin.x(), w.end.x()),
                         std::max(w.begin.y(), w.end.y()));
      seg->setPoints(b, e);
      seg->setLayerNum(w.layer);
      frSegStyle style = tech->getLayer(w.layer)->getDefaultSegStyle();
      // NDR wires (Sec. 3.2): the wire type's width, extended by half of
      // it, as FlexDR writes them.
      const int wz = z_of_fr_[w.layer];
      if (w.wire_type > 0 && wz >= 0
          && type_widths_[w.wire_type][wz]
                 > static_cast<int>(style.getWidth())) {
        const frCoord width = type_widths_[w.wire_type][wz];
        style.setWidth(width);
        style.setBeginExt(width / 2);
        style.setEndExt(width / 2);
      }
      // A crossing is a topological junction. Truncation keeps this split
      // when a later overlapping segment spans the same junction. Each cut
      // is internal to its original wire, so its metal union is unchanged.
      if (junction_ends[wire_index][0]) {
        style.setBeginStyle(frcTruncateEndStyle, 0);
      }
      if (junction_ends[wire_index][1]) {
        style.setEndStyle(frcTruncateEndStyle, 0);
      }
      // A wire ending on a pin is truncated there, which is how FlexDR
      // recognises planar pin connections.
      for (const auto& [layer, p] : data.pin_points) {
        if (layer != w.layer) {
          continue;
        }
        if (p == b) {
          style.setBeginStyle(frcTruncateEndStyle, 0);
        }
        if (p == e) {
          style.setEndStyle(frcTruncateEndStyle, 0);
        }
      }
      seg->setStyle(style);
      // Access paths of an NDR net keep the default rule: tapered, as
      // FlexDR marks them, so that its checks apply no NDR spacing.
      seg->setTapered(data.wire_type != 0 && w.wire_type == 0);
      net->addShape(std::move(seg));
    }
    // Min-area extensions as patch wires anchored at their via (FlexDR's
    // own form; the connectivity check keeps patches at via origins).
    for (const OutWire& w : patches) {
      const RShape s = wireShape(w);
      auto pwire = std::make_unique<frPatchWire>();
      pwire->setLayerNum(w.layer);
      pwire->setOrigin(w.begin);
      odb::Rect offset = s.rect;
      offset.moveDelta(-w.begin.x(), -w.begin.y());
      pwire->setOffsetBox(offset);
      net->addPatchWire(std::move(pwire));
    }
    // A via pad at an access point of a pin of the net is that pin's
    // connection, as FlexDR marks its own vias (FlexDR_maze.cpp); unmarked,
    // FlexDR's connectivity check does not see the pin connected.
    for (const OutVia& v : data.vias) {
      auto via = std::make_unique<frVia>(v.def, v.point);
      if (atAccessPoint(data, v.def->getLayer1Num(), v.point)) {
        via->setBottomConnected(true);
        counts.connected_vias++;
      }
      if (atAccessPoint(data, v.def->getLayer2Num(), v.point)) {
        via->setTopConnected(true);
        counts.connected_vias++;
      }
      via->setTapered(data.wire_type != 0 && v.wire_type == 0);
      net->addVia(std::move(via));
    }
    net->setHasInitialRouting(true);
    net->setModified(true);
    return true;
  };
  std::vector<int> ids;
  for (const NetData& data : nets_) {
    if (data.routed && (write_mask_.empty() || write_mask_[data.id])) {
      ids.push_back(data.id);
    }
  }
  std::vector<WriteCounts> counts(ids.size());
  std::vector<char> written(ids.size(), 0);
  const int threads = std::max(1, static_cast<int>(workers_.size()));
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
  for (int k = 0; k < static_cast<int>(ids.size()); k++) {
    written[k] = write_net(nets_[ids[k]], counts[k]) ? 1 : 0;
  }
  for (const WriteCounts& c : counts) {
    guard_via_contacts_ += c.guard_via_contacts;
    guard_nets_ += c.guard_nets;
    guard_contacts_ += c.guard_contacts;
    wrong_way_nets_ += c.wrong_way_nets;
    uncontacted_nets_ += c.uncontacted_nets;
    uncontacted_pins_ += c.uncontacted_pins;
    connected_vias_ += c.connected_vias;
  }
  std::vector<std::pair<frLayerNum, odb::Rect>> notch_fill_rects;
  // (net, index in notch_fill_rects) of every fill written.
  std::vector<std::pair<int, size_t>> written_fills;
  // Notch fills in net order, after all nets are written: a fill keeps its
  // distance to the fills of earlier nets; fillNotches reads the net's own
  // FlexDR objects and the routing space, which the writes above leave
  // unchanged.
  if (params_.notch_fill) {
    NotchFillIndex fill_index;
    fill_index.init(layers_.size(),
                    tile_x0_,
                    tile_dx_,
                    tiles_x_,
                    tile_y0_,
                    tile_dy_,
                    tiles_y_);
    for (size_t k = 0; k < ids.size(); k++) {
      if (!written[k]) {
        continue;
      }
      const int id = ids[k];
      const size_t first_fill = notch_fill_rects.size();
      fillNotches(nets_[id].net, id, notch_fill_rects, fill_index);
      for (size_t f = first_fill; f < notch_fill_rects.size(); f++) {
        // The spatial index has no owner field. Publish a net's fills
        // together so an earlier partial fill cannot block a wider one
        // on the very same net. Other nets still see every fill.
        if (params_.repair_markers) {
          const auto& [layer, rect] = notch_fill_rects[f];
          fill_index.insert(z_of_fr_[layer], rect);
        }
        written_fills.emplace_back(id, f);
      }
    }
  }
  // A routing space kept for incremental calls holds the notch fills as
  // routed shapes of their net (patch wires, as routingShapes reads them);
  // inserted after all nets are written, so the written routing is the
  // same with and without a kept space.
  if (record_fixed_ || incremental_active_) {
    for (const auto& [id, k] : written_fills) {
      const RShape s
          = patchShape(notch_fill_rects[k].first, notch_fill_rects[k].second);
      nets_[id].shapes.push_back(s);
      changeShape(s, routedType(s.role), id, true, nullptr);
    }
  }
}

void BonnRouteDRImpl::writeSameNetTrace() const
{
  const char* dir = std::getenv("RESULTS_DIR");
  const std::string path = std::string(dir != nullptr ? dir : ".")
                           + "/bonnroute_same_net_trace.txt";
  std::ofstream out(path);
  frTechObject* tech = design_->getTech();
  auto layer_name = [&](const frLayerNum layer) {
    return tech->getLayer(layer)->getName();
  };
  // Lines: N net wire_type terms; T term option planar offtrack end-vertex
  // layer x y; R access route nodes (pin to end vertex) layer x y ...; AV
  // access via; AW access wire; W routed wire with its patch flag; V routed
  // via. Coordinates in DBU, layers by name.
  int64_t nets = 0;
  for (const NetData& net : nets_) {
    if (!net.routed) {
      continue;
    }
    nets++;
    out << "N " << net.net->getName() << ' ' << net.wire_type << ' '
        << net.terms.size() << '\n';
    for (size_t t = 0; t < net.terms.size(); t++) {
      const Term& term = net.terms[t];
      if (term.chosen < 0) {
        continue;
      }
      const AccessOption& option = term.options[term.chosen];
      const auto [x, y] = graph_.point(option.vertex);
      out << "T " << t << ' ' << term.chosen << ' ' << option.planar << ' '
          << option.offtrack << ' ' << layers_[option.z].layer->getName()
          << ' ' << x << ' ' << y << '\n';
      out << 'R';
      for (const br::RouteNode& node : option.route) {
        out << ' ' << layer_name(node.layer) << ' ' << node.p.x << ' '
            << node.p.y;
      }
      out << '\n';
      for (const OutVia& via : option.vias) {
        out << "AV " << via.def->getName() << ' ' << via.point.x() << ' '
            << via.point.y() << '\n';
      }
      for (const OutWire& wire : option.wires) {
        out << "AW " << layer_name(wire.layer) << ' ' << wire.begin.x() << ' '
            << wire.begin.y() << ' ' << wire.end.x() << ' ' << wire.end.y()
            << '\n';
      }
    }
    for (const OutWire& wire : net.wires) {
      out << "W " << layer_name(wire.layer) << ' ' << wire.begin.x() << ' '
          << wire.begin.y() << ' ' << wire.end.x() << ' ' << wire.end.y()
          << ' ' << wire.patch << '\n';
    }
    for (const OutVia& via : net.vias) {
      out << "V " << via.def->getName() << ' ' << via.point.x() << ' '
          << via.point.y() << '\n';
    }
  }
  logger_->report("BonnRoute DR same-net trace: {} nets, {}.", nets, path);
}

void BonnRouteDRImpl::fillNotches(
    frNet* net,
    const int id,
    std::vector<std::pair<frLayerNum, odb::Rect>>& fills,
    NotchFillIndex& fill_index)
{
  // drt checks the spacing between separated pieces of one net's metal on
  // a layer (same-net Metal Spacing): a via pad next to a jog of its own
  // wire, two via pads one pitch apart, a pad next to a pin shape. Filling
  // the gap joins the pieces into one polygon.
  struct Piece
  {
    odb::Rect rect;
    bool routed;
  };
  const int num_z = static_cast<int>(layers_.size());
  const int num_fr = static_cast<int>(z_of_fr_.size());
  auto track_z = [&](const frLayerNum layer) -> int {
    return (layer >= 0 && layer < num_fr) ? z_of_fr_[layer] : -1;
  };
  std::vector<std::vector<Piece>> layer_pieces(num_z);
  std::vector<std::vector<odb::Point>> layer_anchors(num_z);
  for (const auto& shape : net->getShapes()) {
    if (shape->typeId() != frcPathSeg) {
      continue;
    }
    const auto* seg = static_cast<const frPathSeg*>(shape.get());
    const int z = track_z(seg->getLayerNum());
    if (z < 0) {
      continue;
    }
    layer_pieces[z].push_back({seg->getBBox(), true});
    const auto [b, e] = seg->getPoints();
    layer_anchors[z].push_back(b);
    layer_anchors[z].push_back(e);
  }
  for (const auto& via : net->getVias()) {
    const frViaDef* def = via->getViaDef();
    if (const int z1 = track_z(def->getLayer1Num()); z1 >= 0) {
      layer_pieces[z1].push_back({via->getLayer1BBox(), true});
      layer_anchors[z1].push_back(via->getOrigin());
    }
    if (const int z2 = track_z(def->getLayer2Num()); z2 >= 0) {
      layer_pieces[z2].push_back({via->getLayer2BBox(), true});
      layer_anchors[z2].push_back(via->getOrigin());
    }
  }
  for (const auto& patch : net->getPatchWires()) {
    if (const int z = track_z(patch->getLayerNum()); z >= 0) {
      layer_pieces[z].push_back({patch->getBBox(), true});
    }
  }
  std::vector<frRect> pin_shapes;
  for (frInstTerm* it : net->getInstTerms()) {
    if (params_.repair_markers) {
      // getShapes transforms every entry in its output vector.
      std::vector<frRect> local;
      it->getShapes(local);
      pin_shapes.insert(pin_shapes.end(), local.begin(), local.end());
    } else {
      it->getShapes(pin_shapes);
    }
  }
  for (frBTerm* bt : net->getBTerms()) {
    bt->getShapes(pin_shapes);
  }
  for (const frRect& r : pin_shapes) {
    if (const int z = track_z(r.getLayerNum()); z >= 0) {
      layer_pieces[z].push_back({r.getBBox(), false});
    }
  }
  for (int z = 0; z < num_z; z++) {
    auto& pieces = layer_pieces[z];
    const auto& anchors = layer_anchors[z];
    if (pieces.size() < 2 || anchors.empty()) {
      continue;
    }
    const frLayerNum layer = layers_[z].fr;
    const int min_width
        = static_cast<int>(design_->getTech()->getLayer(layer)->getMinWidth());
    const size_t original = pieces.size();
    for (size_t a = 0; a < original; a++) {
      if (!pieces[a].routed) {
        continue;
      }
      const odb::Rect ra = pieces[a].rect;
      for (size_t b = 0; b < original; b++) {
        if (b == a || (pieces[b].routed && b < a)) {
          continue;
        }
        const odb::Rect& rb = pieces[b].rect;
        const int gx = std::max(rb.xMin() - ra.xMax(), ra.xMin() - rb.xMax());
        const int gy = std::max(rb.yMin() - ra.yMax(), ra.yMin() - rb.yMax());
        odb::Rect fill;
        int gap = 0;
        int prl = 0;
        if (gx > 0 && gy < 0) {
          gap = gx;
          prl = -gy;
          fill.init(std::min(ra.xMax(), rb.xMax()),
                    std::max(ra.yMin(), rb.yMin()),
                    std::max(ra.xMin(), rb.xMin()),
                    std::min(ra.yMax(), rb.yMax()));
        } else if (gy > 0 && gx < 0) {
          gap = gy;
          prl = -gx;
          fill.init(std::max(ra.xMin(), rb.xMin()),
                    std::min(ra.yMax(), rb.yMax()),
                    std::min(ra.xMax(), rb.xMax()),
                    std::max(ra.yMin(), rb.yMin()));
        } else {
          continue;
        }
        // The joined metal is as wide as the overlap: below the minimum width
        // the fill would be a Min Width violation (jpeg: 143 new markers).
        if (prl < min_width) {
          continue;
        }
        if (gap >= spacing(z, ra.minDXDY(), rb.minDXDY(), prl)) {
          continue;
        }
        // Already joined by another piece.
        if (std::ranges::any_of(pieces, [&](const Piece& c) {
              return c.rect.contains(fill);
            })) {
          continue;
        }
        // Legal against other nets: the routing space (their routing, pins
        // and blockages) and the fills written for earlier nets.
        const bool along_x = fill.dx() >= fill.dy();
        RShape shape{layer, fill};
        shape.role = (fill.dx() == fill.dy() || along_x == layers_[z].horizontal)
                         ? br::ShapeRole::kPreferredWire
                         : br::ShapeRole::kNonPreferredWire;
        if (shapeConflicts(shape, id, nullptr)) {
          continue;
        }
        const frCoord need = spacing(z, fill.minDXDY(), fill.minDXDY(), 0);
        if (fill_index.conflicts(z, fill, need)) {
          continue;
        }
        // Anchored at a via origin or a wire end of the net on this layer
        // (FlexDR's connectivity check keeps patches only there).
        const odb::Point center((fill.xMin() + fill.xMax()) / 2,
                                (fill.yMin() + fill.yMax()) / 2);
        const odb::Point* anchor = nullptr;
        int64_t best = std::numeric_limits<int64_t>::max();
        for (const odb::Point& candidate : anchors) {
          const int64_t d = odb::Point::manhattanDistance(candidate, center);
          if (d < best) {
            best = d;
            anchor = &candidate;
          }
        }
        if (anchor == nullptr) {
          continue;
        }
        auto pwire = std::make_unique<frPatchWire>();
        pwire->setLayerNum(layer);
        pwire->setOrigin(*anchor);
        odb::Rect offset = fill;
        offset.moveDelta(-anchor->x(), -anchor->y());
        pwire->setOffsetBox(offset);
        net->addPatchWire(std::move(pwire));
        pieces.push_back({fill, true});
        fills.emplace_back(layer, fill);
        if (!params_.repair_markers) {
          fill_index.insert(z, fill);
        }
        notch_fills_++;
      }
    }
  }
}

namespace {

// FNV-1a style 64-bit digest of integer sequences (log fingerprints of the
// setup and routing results; equal runs print equal digests).
struct Digest
{
  uint64_t value = 1469598103934665603ULL;
  void add(const int64_t v)
  {
    value ^= static_cast<uint64_t>(v);
    value *= 1099511628211ULL;
  }
  void add(const odb::Point& p)
  {
    add(p.x());
    add(p.y());
  }
  void add(const odb::Rect& r)
  {
    add(r.xMin());
    add(r.yMin());
    add(r.xMax());
    add(r.yMax());
  }
};

}  // namespace

uint64_t BonnRouteDRImpl::accessDigest() const
{
  Digest d;
  for (const NetData& net : nets_) {
    d.add(net.id);
    d.add(net.skip);
    for (const Term& term : net.terms) {
      d.add(static_cast<int64_t>(term.options.size()));
      d.add(term.primary);
      d.add(term.reservation_active);
      for (const AccessOption& o : term.options) {
        d.add(static_cast<int64_t>(o.vertex));
        d.add(o.cost);
        d.add(o.z);
        d.add(o.planar);
        d.add(o.ap);
        d.add(o.ap_layer);
        d.add(o.offtrack);
        d.add(o.pin_via);
        for (const OutWire& w : o.wires) {
          d.add(w.layer);
          d.add(w.begin);
          d.add(w.end);
          d.add(w.patch);
        }
        for (const OutVia& v : o.vias) {
          d.add(v.def->getCutLayerNum());
          d.add(
              static_cast<int64_t>(std::hash<std::string>()(v.def->getName())));
          d.add(v.point);
        }
        for (const br::RouteNode& n : o.route) {
          d.add(n.layer);
          d.add(n.p.x);
          d.add(n.p.y);
        }
      }
      for (const RShape& r : term.reservation) {
        d.add(r.layer);
        d.add(r.rect);
        d.add(static_cast<int64_t>(r.role));
      }
    }
  }
  return d.value;
}

uint64_t BonnRouteDRImpl::routingDigest() const
{
  Digest d;
  for (const NetData& net : nets_) {
    d.add(net.id);
    d.add(net.routed);
    for (const OutWire& w : net.wires) {
      d.add(w.layer);
      d.add(w.begin);
      d.add(w.end);
      d.add(w.patch);
    }
    for (const OutVia& v : net.vias) {
      d.add(v.def->getCutLayerNum());
      d.add(static_cast<int64_t>(std::hash<std::string>()(v.def->getName())));
      d.add(v.point);
    }
    for (const auto& [layer, p] : net.pin_points) {
      d.add(layer);
      d.add(p);
    }
  }
  return d.value;
}

}  // namespace drt
