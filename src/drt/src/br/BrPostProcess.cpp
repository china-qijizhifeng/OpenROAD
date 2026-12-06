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
#include "odb/dbTypes.h"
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
    it->getShapes(pin_shapes);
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
        fill_index.insert(z, fill);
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
