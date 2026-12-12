// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "br/BonnRouteLabelRules.h"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrGeometry.h"
#include "br/BrPathCleanup.h"
#include "br/BrPotentialOracle.h"
#include "br/BrSameNetRules.h"
#include "db/obj/frBlock.h"
#include "db/obj/frGuide.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/obj/frVia.h"
#include "db/tech/frLayer.h"
#include "db/tech/frTechObject.h"
#include "db/tech/frViaDef.h"
#include "frDesign.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

void BonnRouteDRImpl::routeToGeometry(const std::vector<br::RouteNode>& nodes,
                                  const std::vector<OutVia>& hints,
                                  NetData& net) const
{
  for (size_t k = 0; k + 1 < nodes.size(); k++) {
    const br::RouteNode& a = nodes[k];
    const br::RouteNode& b = nodes[k + 1];
    if (a.layer != b.layer) {
      const frLayerNum lower = std::min(a.layer, b.layer);
      const odb::Point p = toPoint(a.p);
      const frViaDef* def = nullptr;
      for (const OutVia& h : hints) {
        if (h.point == p && h.def != nullptr
            && h.def->getLayer1Num() == lower) {
          def = h.def;
          break;
        }
      }
      if (def == nullptr) {
        def = viaDefAbove(lower);
      }
      if (def != nullptr) {
        net.vias.push_back({def, p});
      }
      continue;
    }
    if (!(a.p == b.p)) {
      net.wires.push_back({a.layer, toPoint(a.p), toPoint(b.p)});
    }
  }
}

void BonnRouteDRImpl::postprocessConnection(std::vector<br::RouteNode>& nodes,
                                        const std::vector<OutVia>& hints,
                                        const int net,
                                        Worker& worker,
                                        std::vector<OutWire>& patches) const
{
  const Legality legality(*this, &worker);
  br::CleanupRequest req;
  req.nodes = nodes;
  req.layers = cleanup_layers_;
  req.allowed = [&](const int layer, const br::Box& box) {
    return legality.allowed(layer, box, net);
  };
  req.node_allowed = [&](const int layer, const br::GridPoint& p) {
    return nodeAllowed(net, static_cast<frLayerNum>(layer), toPoint(p));
  };
  req.via_pads = [&](const int layer,
                     const br::GridPoint& p,
                     const bool up,
                     std::vector<br::Box>& out) {
    const frLayerNum lower = up ? layer : layer - 2;
    const odb::Point point = toPoint(p);
    const frViaDef* def = nullptr;
    for (const OutVia& h : hints) {
      if (h.point == point && h.def != nullptr
          && h.def->getLayer1Num() == lower) {
        def = h.def;
        break;
      }
    }
    if (def == nullptr) {
      def = viaDefAbove(lower);
    }
    if (def != nullptr) {
      const frVia via(def, point);
      out.push_back(toBox(up ? via.getLayer1BBox() : via.getLayer2BBox()));
    }
  };
  const br::CleanupResult r = br::cleanupConnection(req);
  nodes = r.nodes;
  worker.cleanup.add(r.stats);
  for (const br::CleanupPatch& patch : r.patches) {
    patches.push_back({static_cast<frLayerNum>(patch.layer),
                       toPoint(patch.begin),
                       toPoint(patch.end),
                       true});
  }
}

void BonnRouteDRImpl::buildGuideTiles(NetData& net)
{
  net.guide_tiles.clear();
  const int num_z = graph_.numLayers();
  frBlock* block = design_->getTopBlock();
  for (const auto& guide : net.net->getGuides()) {
    const frLayerNum fr = guide->getLayerNum();
    int z = -1;
    if (fr >= 0 && fr < static_cast<int>(z_of_fr_.size())) {
      z = z_of_fr_[fr];
    }
    if (z < 0) {
      z = fr < layers_.front().fr ? 0 : num_z - 1;
    }
    const odb::Point a = block->getGCellIdx(guide->getBeginPoint());
    const odb::Point b = block->getGCellIdx(guide->getEndPoint());
    for (int x = std::min(a.x(), b.x()); x <= std::max(a.x(), b.x()); x++) {
      for (int y = std::min(a.y(), b.y()); y <= std::max(a.y(), b.y()); y++) {
        net.guide_tiles.push_back({z, x, y});
      }
    }
  }
  std::ranges::sort(net.guide_tiles);
  net.guide_tiles.erase(std::ranges::unique(net.guide_tiles).begin(),
                        net.guide_tiles.end());
}

void BonnRouteDRImpl::buildRegion(const NetData& net,
                              const int dilation,
                              br::Region& region)
{
  region.reset();
  const int around = dilation + params_.guide_dilation;
  // corridor_cost: the tiles around the guide and option tiles are the
  // widened part of the area.
  const bool priced = params_.corridor_cost > 0;
  auto allow = [&](int z, int tx, int ty) {
    const int z_lo = z - params_.layer_dilation;
    const int z_hi = net.preferred_min_z >= 0
                         ? std::max(z + params_.layer_dilation,
                                    std::min(net.preferred_min_z + 1,
                                             graph_.numLayers() - 1))
                         : z + params_.layer_dilation;
    for (int nz = z_lo; nz <= z_hi; nz++) {
      for (int dx = -around; dx <= around; dx++) {
        for (int dy = -around; dy <= around; dy++) {
          if (net.max_layer < 0 || nz <= net.max_layer) {
            if (priced && (dx != 0 || dy != 0)) {
              region.allowWidened(nz, tx + dx, ty + dy);
            } else {
              region.allow(nz, tx + dx, ty + dy);
            }
          }
        }
      }
    }
  };
  for (const auto& [z, x, y] : net.guide_tiles) {
    allow(z, x, y);
  }
  for (const Term& term : net.terms) {
    for (const AccessOption& o : term.options) {
      const auto [x, y] = graph_.point(o.vertex);
      allow(o.z, tileX(x), tileY(y));
    }
  }
}

bool BonnRouteDRImpl::buildPathRegion(
    const NetData& net,
    const std::vector<char>& connected,
    const std::vector<size_t>& tree,
    const std::vector<std::vector<char>>& valid,
    Worker& worker,
    const std::vector<std::vector<size_t>>* extra_targets,
    const std::vector<char>* extra_connected)
{
  int xlo, ylo, xhi, yhi;
  netTileBox(net, xlo, ylo, xhi, yhi);
  xlo = std::max(xlo, 0);
  ylo = std::max(ylo, 0);
  xhi = std::min(xhi, tiles_x_ - 1);
  yhi = std::min(yhi, tiles_y_ - 1);
  if (xlo > xhi || ylo > yhi) {
    return false;
  }
  const int nx = xhi - xlo + 1;
  const int ny = yhi - ylo + 1;
  const int nz = graph_.numLayers();
  const size_t size = static_cast<size_t>(nx) * ny * nz;
  if (worker.tile_guide.size() < size) {
    worker.tile_guide.resize(size, 0);
    worker.tile_seen.resize(size, 0);
    worker.tile_target.resize(size, 0);
    worker.tile_parent.resize(size, -1);
  }
  if (++worker.tile_epoch == 0) {
    std::ranges::fill(worker.tile_guide, 0);
    std::ranges::fill(worker.tile_seen, 0);
    std::ranges::fill(worker.tile_target, 0);
    worker.tile_epoch = 1;
  }
  const uint32_t epoch = worker.tile_epoch;
  auto index = [&](int z, int x, int y) -> int64_t {
    if (z < 0 || z >= nz || x < xlo || x > xhi || y < ylo || y > yhi) {
      return -1;
    }
    return (static_cast<int64_t>(z) * nx + (x - xlo)) * ny + (y - ylo);
  };
  auto tile_index = [&](size_t v) {
    int z, i, j;
    graph_.decode(v, z, i, j);
    const auto [x, y] = graph_.layers[z].point(i, j);
    return index(z, tileX(x), tileY(y));
  };
  for (const auto& [z, x, y] : net.guide_tiles) {
    const int64_t t = index(z, x, y);
    if (t >= 0) {
      worker.tile_guide[t] = epoch;
    }
  }
  bool any_target = false;
  for (size_t t = 0; t < net.terms.size(); t++) {
    if (connected[t]) {
      continue;
    }
    for (size_t o = 0; o < net.terms[t].options.size(); o++) {
      const int64_t at
          = valid[t][o] ? tile_index(net.terms[t].options[o].vertex) : -1;
      if (at >= 0) {
        worker.tile_target[at] = epoch;
        worker.tile_guide[at] = epoch;
        any_target = true;
      }
    }
  }
  if (extra_targets != nullptr && extra_connected != nullptr) {
    for (size_t c = 0; c < extra_targets->size(); c++) {
      if ((*extra_connected)[c]) {
        continue;
      }
      for (const size_t v : (*extra_targets)[c]) {
        const int64_t at = tile_index(v);
        if (at >= 0) {
          worker.tile_target[at] = epoch;
          worker.tile_guide[at] = epoch;
          any_target = true;
        }
      }
    }
  }
  if (!any_target) {
    return false;
  }
  std::vector<int64_t> queue;
  auto push_source = [&](size_t v) {
    const int64_t at = tile_index(v);
    if (at >= 0 && worker.tile_seen[at] != epoch) {
      worker.tile_seen[at] = epoch;
      worker.tile_guide[at] = epoch;
      worker.tile_parent[at] = -1;
      queue.push_back(at);
    }
  };
  if (tree.empty()) {
    for (size_t o = 0; o < net.terms[0].options.size(); o++) {
      if (valid[0][o]) {
        push_source(net.terms[0].options[o].vertex);
      }
    }
  } else {
    for (const size_t v : tree) {
      push_source(v);
    }
  }
  // Breadth-first search over guide tiles: a shortest tile path along the
  // global routing (planar steps and layer changes).
  int64_t found = -1;
  for (size_t head = 0; head < queue.size() && found < 0; head++) {
    const int64_t at = queue[head];
    if (worker.tile_target[at] == epoch) {
      found = at;
      break;
    }
    const int z = static_cast<int>(at / (static_cast<int64_t>(nx) * ny));
    const int x = xlo + static_cast<int>((at / ny) % nx);
    const int y = ylo + static_cast<int>(at % ny);
    for (const auto& [dz, dx, dy] : {std::array<int, 3>{1, 0, 0},
                                     std::array<int, 3>{-1, 0, 0},
                                     std::array<int, 3>{0, 1, 0},
                                     std::array<int, 3>{0, -1, 0},
                                     std::array<int, 3>{0, 0, 1},
                                     std::array<int, 3>{0, 0, -1}}) {
      const int64_t next = index(z + dz, x + dx, y + dy);
      if (next < 0 || worker.tile_guide[next] != epoch
          || worker.tile_seen[next] == epoch) {
        continue;
      }
      worker.tile_seen[next] = epoch;
      worker.tile_parent[next] = at;
      queue.push_back(next);
    }
  }
  if (found < 0) {
    return false;
  }
  // corridor_cost: a cell beside the path is plain when its planar tile is
  // a guide, source or target tile of the net on a layer within
  // layer_dilation of the cell's layer (the rule of buildRegion).
  auto plain = [&](const int zc, const int xc, const int yc) {
    for (int dz = -params_.layer_dilation; dz <= params_.layer_dilation; dz++) {
      const int64_t at = index(zc + dz, xc, yc);
      if (at >= 0 && worker.tile_guide[at] == epoch) {
        return true;
      }
    }
    return false;
  };
  br::Region& region = worker.region;
  region.reset();
  int steps = 0;
  int first_x = 0;
  int first_y = 0;
  int last_x = 0;
  int last_y = 0;
  bool first = true;
  for (int64_t at = found; at >= 0; at = worker.tile_parent[at]) {
    const int z = static_cast<int>(at / (static_cast<int64_t>(nx) * ny));
    const int x = xlo + static_cast<int>((at / ny) % nx);
    const int y = ylo + static_cast<int>(at % ny);
    if (first) {
      first_x = x;
      first_y = y;
      first = false;
    } else if (x != last_x || y != last_y) {
      steps++;
    }
    last_x = x;
    last_y = y;
    const int around = params_.guide_dilation;
    const int z_lo = z - params_.layer_dilation;
    const int z_hi = net.preferred_min_z >= 0
                         ? std::max(z + params_.layer_dilation,
                                    std::min(net.preferred_min_z + 1,
                                             graph_.numLayers() - 1))
                         : z + params_.layer_dilation;
    for (int nz = z_lo; nz <= z_hi; nz++) {
      for (int dx = -around; dx <= around; dx++) {
        for (int dy = -around; dy <= around; dy++) {
          if (net.max_layer < 0 || nz <= net.max_layer) {
            // corridor_cost: tiles beside the path are the widened part,
            // unless they are tiles of the net themselves.
            if (params_.corridor_cost > 0 && (dx != 0 || dy != 0)
                && !plain(nz, x + dx, y + dy)) {
              region.allowWidened(nz, x + dx, y + dy);
            } else {
              region.allow(nz, x + dx, y + dy);
            }
          }
        }
      }
    }
  }
  worker.path_detour
      = steps - std::abs(last_x - first_x) - std::abs(last_y - first_y);
  return true;
}

void BonnRouteDRImpl::pathToGeometry(const std::vector<size_t>& path,
                                 NetData& net) const
{
  // path runs target -> source; geometry is direction agnostic.
  size_t k = 0;
  while (k + 1 < path.size()) {
    int za, ia, ja, zb, ib, jb;
    graph_.decode(path[k], za, ia, ja);
    graph_.decode(path[k + 1], zb, ib, jb);
    if (za != zb) {
      const size_t lower = za < zb ? path[k] : path[k + 1];
      const auto [x, y] = graph_.point(lower);
      net.vias.push_back({type_vias_[net.wire_type][std::min(za, zb)],
                          odb::Point(x, y),
                          net.wire_type});
      k++;
      continue;
    }
    // Merge a straight run of along (same track) or jog (same position)
    // moves.
    const bool along = ia == ib;
    size_t e = k + 1;
    while (e + 1 < path.size()) {
      int zc, ic, jc;
      graph_.decode(path[e + 1], zc, ic, jc);
      int ze, ie, je;
      graph_.decode(path[e], ze, ie, je);
      if (zc != za || (along ? ic != ia : jc != ja)) {
        break;
      }
      e++;
    }
    const auto [x0, y0] = graph_.point(path[k]);
    const auto [x1, y1] = graph_.point(path[e]);
    net.wires.push_back({layers_[za].fr,
                         odb::Point(x0, y0),
                         odb::Point(x1, y1),
                         false,
                         net.wire_type});
    k = e;
  }
}

namespace {

// Same-net via rules of one connection (Lef58Rules.md): the vias of the
// net's wire type against the net's cuts outside the search and against the
// via that entered the current layer (a bridge: down, along one layer, up
// again on the same via layer, or the reverse).
class NetViaRules final : public br::SameNetVias
{
 public:
  NetViaRules(const br::ShapeClassTable& classes,
              const br::TrackGraph& graph,
              const br::WireType& type)
      : classes_(classes), graph_(graph), type_(type)
  {
    const int num_vias = std::max(graph.numLayers() - 1, 0);
    cuts_.resize(num_vias);
    sorted_.assign(num_vias, 1);
    max_dx_.assign(num_vias, 0);
    layers.assign(num_vias, 0);
    cut_rule_.assign(num_vias, 0);
    for (int zv = 0; zv < num_vias && zv < static_cast<int>(type.via.size());
         zv++) {
      const br::ViaModel& m = type.via[zv];
      if (!m.valid) {
        continue;
      }
      // Rules in scope (Lef58Rules.md): the LEF58 cut spacing table of the
      // cut layer, the side rules of the pad layers.
      cut_rule_[zv] = !classes.layer(br::viaGridLayer(zv)).cut_classes.empty();
      const bool pads
          = classes.layer(br::wiringGridLayer(zv)).sideRules()
            || classes.layer(br::wiringGridLayer(zv + 1)).sideRules();
      layers[zv] = cut_rule_[zv] || pads;
      br::Coord extent = 0;
      for (const br::WireModel* w : {&m.bottom, &m.cut, &m.top}) {
        extent = std::max({extent, w->rect.dx(), w->rect.dy()});
      }
      reach
          = std::max(reach,
                     std::max({classes.ruleReach(br::viaGridLayer(zv)),
                               classes.ruleReach(br::wiringGridLayer(zv)),
                               classes.ruleReach(br::wiringGridLayer(zv + 1))})
                         + 2 * extent);
    }
  }

  bool any() const { return std::ranges::find(layers, 1) != layers.end(); }

  void addCut(const int zv, const br::Rect& rect, const br::ClassId cls)
  {
    if (zv >= 0 && zv < static_cast<int>(cuts_.size()) && cut_rule_[zv]) {
      cuts_[zv].emplace_back(rect, cls);
      sorted_[zv] = 0;
      max_dx_[zv] = std::max(max_dx_[zv], rect.dx());
    }
  }

  // Before a search: the cuts of each layer sorted by xlo.
  void sort()
  {
    for (size_t zv = 0; zv < cuts_.size(); zv++) {
      if (!sorted_[zv]) {
        std::ranges::sort(cuts_[zv], {}, [](const auto& c) {
          return std::pair(c.first.xlo, c.first.ylo);
        });
        sorted_[zv] = 1;
      }
    }
  }

  // planar_first: vias on the net's own pins that the searches may not place
  // (sorted lower vertices); their via layers become active.
  void setForbiddenPinVias(const std::vector<size_t>& vertices)
  {
    forbidden_ = &vertices;
    for (const size_t v : vertices) {
      int z, i, j;
      graph_.decode(v, z, i, j);
      if (z >= 0 && z < static_cast<int>(layers.size())) {
        layers[z] = 1;
      }
    }
  }

  bool allowed(const int zv, const int i, const int j) const override
  {
    if (forbidden_ != nullptr
        && std::ranges::binary_search(*forbidden_, graph_.vertex(zv, i, j))) {
      return false;
    }
    const br::ViaModel* m = model(zv);
    if (m == nullptr || !cut_rule_[zv] || cuts_[zv].empty()) {
      return true;
    }
    const br::Rect cut = m->cut.rect.translated(at(zv, i, j));
    const br::Coord d = classes_.ruleReach(br::viaGridLayer(zv));
    const std::vector<std::pair<br::Rect, br::ClassId>>& cuts = cuts_[zv];
    // Cuts whose xlo is within reach (cut extents bound the rest).
    auto it = std::ranges::lower_bound(
        cuts, cut.xlo - d - max_dx_[zv], {}, [](const auto& c) {
          return c.first.xlo;
        });
    for (; it != cuts.end() && it->first.xlo <= cut.xhi + d; ++it) {
      const auto& [rect, cls] = *it;
      if (rect == cut) {
        continue;  // the same via
      }
      if (br::shapesViolate(classes_,
                            br::PlacedShape{cut, m->cut.cls, 3},
                            br::PlacedShape{rect, cls, 3})) {
        return false;
      }
    }
    return true;
  }

  bool pairAllowed(const int zv,
                   const int i,
                   const int j,
                   const int i0,
                   const int j0,
                   const int turn_layer) const override
  {
    const br::ViaModel* m = model(zv);
    if (m == nullptr) {
      return true;
    }
    const br::Point a = at(zv, i, j);
    const br::Point b = at(zv, i0, j0);
    if (a == b) {
      return true;
    }
    if (cut_rule_[zv]
        && br::shapesViolate(
            classes_,
            br::PlacedShape{m->cut.rect.translated(a), m->cut.cls, 3},
            br::PlacedShape{m->cut.rect.translated(b), m->cut.cls, 3})) {
      return false;
    }
    // The pads on the layer the path does not turn on belong to different
    // polygons unless they touch.
    const int far_layer = turn_layer == zv ? zv + 1 : zv;
    if (!classes_.layer(br::wiringGridLayer(far_layer)).sideRules()) {
      return true;
    }
    const br::WireModel& far = turn_layer == zv ? m->top : m->bottom;
    const br::Rect pa = far.rect.translated(a);
    const br::Rect pb = far.rect.translated(b);
    if (pa.xlo <= pb.xhi && pb.xlo <= pa.xhi && pa.ylo <= pb.yhi
        && pb.ylo <= pa.yhi) {
      return true;
    }
    return !br::shapesViolate(classes_,
                              br::PlacedShape{pa, far.cls, 3},
                              br::PlacedShape{pb, far.cls, 3});
  }

 private:
  const br::ViaModel* model(const int zv) const
  {
    if (zv < 0 || zv >= static_cast<int>(type_.via.size())
        || !type_.via[zv].valid) {
      return nullptr;
    }
    return &type_.via[zv];
  }
  br::Point at(const int zv, const int i, const int j) const
  {
    const auto [x, y] = graph_.layers[zv].point(i, j);
    return {x, y};
  }

  const br::ShapeClassTable& classes_;
  const br::TrackGraph& graph_;
  const br::WireType& type_;
  std::vector<std::vector<std::pair<br::Rect, br::ClassId>>> cuts_;
  std::vector<uint8_t> sorted_;
  std::vector<uint8_t> cut_rule_;
  // Largest x extent of the cuts per layer: the window of allowed() starts
  // this much before the reach.
  std::vector<br::Coord> max_dx_;
  const std::vector<size_t>* forbidden_ = nullptr;
};

}  // namespace

bool BonnRouteDRImpl::connect(NetData& net,
                          const bool ripup,
                          Worker& worker,
                          const int extra_dilation)
{
  // Sec. 4.4: "The shapes of the components that contributed to S and T,
  // including reserved pin access paths, are removed temporarily from
  // routing space in order not to block access to these vertices." All
  // components of the net are sources or targets of its searches. The
  // searches read the fast grid through an exact overlay with the net's
  // shapes removed, and every checker query of the connection ignores them
  // (see DataStructures.md); the routing space itself is not changed.
  net.left_step = kLeftNone;
  net.left_term = -1;
  // keep_partial: no progress of an earlier net survives into this call.
  worker.progress.valid = false;
  worker.progress.net = -1;
  worker.footprint.setStep(kStepAccess);
  ownShapes(net, worker.own_shapes);
  fast_builder_.buildOverlay(net.id, worker.own_shapes, worker.overlay);
  worker.reader.reset(&grid_, &worker.overlay);
  worker.connects++;
  worker.own_shape_count += static_cast<int64_t>(worker.own_shapes.size());
  const bool ok = connectWithoutOwnShapes(net, ripup, worker, extra_dilation);
  worker.overlay.clear();
  worker.reader.reset(&grid_, nullptr);
  return ok;
}

bool BonnRouteDRImpl::connectWithoutOwnShapes(NetData& net,
                                          const bool ripup,
                                          Worker& worker,
                                          const int extra_dilation)
{
  const int num_terms = static_cast<int>(net.terms.size());
  // Stub and attachment legality depend on the committed shapes, not on
  // the guide dilation. Check them once for both clean windows.
  std::vector<std::vector<char>> valid(num_terms);
  bool options_grown = false;
  const int retry = params_.retry_dilation + extra_dilation;
  // A legal track vertex does not imply that the whole access path
  // is removable. Even with a single rip-up level a foreign reservation
  // can block a stub or a via pad away from that vertex.
  const bool check_ripup_level
      = ripup
        && (params_.critical_ripup_level > 1 || params_.conflict_passes > 0);
  auto stub_plain_legal = [&](const AccessOption& opt) {
    for (const OutWire& w : opt.wires) {
      if (shapeConflicts(wireShape(w), net.id, &worker)) {
        return false;
      }
    }
    // Landing pad against routed shapes and other pins' reservations.
    for (const OutVia& v : opt.vias) {
      const frVia via(v.def, v.point);
      if (shapeConflicts({v.def->getLayer2Num(),
                          via.getLayer2BBox(),
                          br::ShapeRole::kViaPad},
                         net.id,
                         &worker)) {
        return false;
      }
    }
    return true;
  };
  auto option_plain_legal = [&](const AccessOption& opt) {
    if (worker.reader.level(opt.vertex, br::kWire, net.wire_type)
        != br::kLegal) {
      return false;
    }
    return opt.offtrack ? optionLegal(opt, net.id, &worker)
                        : stub_plain_legal(opt);
  };
  auto option_valid = [&](const AccessOption& opt) {
    const br::RipupLevel level
        = worker.reader.level(opt.vertex, br::kWire, net.wire_type);
    bool ok = level == br::kLegal || (ripup && level <= worker.max_ripup_level);
    if (ok && !ripup && opt.offtrack) {
      // Blockage-grid paths: every shape against earlier routed nets
      // (Sec. 4.4 "these paths are first checked for diff-net rule
      // violations to earlier routed nets").
      return optionLegal(opt, net.id, &worker);
    }
    if (ok && check_ripup_level) {
      return optionRemovable(opt, net.id, worker.max_ripup_level);
    }
    return ok;
  };
  for (int t = 0; t < num_terms; t++) {
    const Term& term = net.terms[t];
    valid[t].assign(term.options.size(), 0);
    // D1 S2 / partial_ripup: a term in a surviving component keeps its chosen
    // access path.
    if (net.partial && net.partial_state.chosen[t] >= 0) {
      valid[t][net.partial_state.chosen[t]] = 1;
      continue;
    }
    int feasible = 0;
    int plain_feasible = 0;
    for (size_t o = 0; o < term.options.size(); o++) {
      const AccessOption& opt = term.options[o];
      if (opt.offtrack) {
        valid[t][o] = option_valid(opt);
        feasible += valid[t][o];
        if (ripup && params_.ripup_regenerate_access && valid[t][o]
            && option_plain_legal(opt)) {
          plain_feasible++;
        }
        continue;
      }
      const br::RipupLevel level
          = worker.reader.level(opt.vertex, br::kWire, net.wire_type);
      bool ok
          = level == br::kLegal || (ripup && level <= worker.max_ripup_level);
      if (ok && !ripup) {
        ok = stub_plain_legal(opt);
      } else if (ok && check_ripup_level) {
        ok = optionRemovable(opt, net.id, worker.max_ripup_level);
      }
      valid[t][o] = ok;
      feasible += ok;
      if (ripup && params_.ripup_regenerate_access && ok && level == br::kLegal
          && stub_plain_legal(opt)) {
        plain_feasible++;
      }
    }
    // Sec. 4.4: "If no or only a small number of access paths remains
    // feasible, we dynamically generate new access paths."
    const bool regen_partition = !ripup && !worker.speculative
                                 && feasible < params_.offtrack_regenerate;
    const bool regen_tail
        = !ripup && worker.speculative && params_.tail_regenerate_access > 0
          && ((params_.tail_regenerate_access == 1
               && feasible < params_.offtrack_regenerate)
              || (params_.tail_regenerate_access == 2
                  && (worker.effort_budget == 0
                          ? feasible < params_.offtrack_regenerate
                          : feasible == 0)));
    const bool regen_ripup
        = ripup && params_.ripup_regenerate_access
          && (feasible < params_.offtrack_regenerate
              || plain_feasible < params_.offtrack_regenerate)
          && (worker.limit == nullptr
              || worker.limit->contains(netAreaTileBox(net, retry)));
    if (params_.offtrack_access
        && (regen_partition || regen_tail || regen_ripup)) {
      const size_t before = net.terms[t].options.size();
      const br::TileBox* const saved_access_box = worker.access_box;
      const int saved_access_dilation = worker.access_box_dilation;
      if (regen_ripup && worker.limit != nullptr) {
        worker.access_box = worker.limit;
        worker.access_box_dilation = retry;
      }
      worker.footprint.setStep(kStepRegenerate);
      const bool regenerated = regenerateAccess(net, t, worker);
      worker.footprint.setStep(kStepAccess);
      worker.access_box = saved_access_box;
      worker.access_box_dilation = saved_access_dilation;
      if (regen_ripup) {
        worker.ripup_regenerations++;
      } else if (regen_tail) {
        worker.tail_regenerations++;
      }
      if (regenerated) {
        options_grown = true;
        const Term& grown = net.terms[t];
        valid[t].resize(grown.options.size(), 0);
        for (size_t o = before; o < grown.options.size(); o++) {
          valid[t][o] = option_valid(grown.options[o]);
        }
      }
    }
    if (std::ranges::find(valid[t], 1) == valid[t].end()) {
      worker.access_failures++;
      net.left_step = kLeftAccess;
      net.left_term = t;
      if (params_.offtrack_access_report > 0) {
        worker.access_failure_terms.emplace_back(net.id, t);
      }
      return false;
    }
  }
  // Sec. 5.1: generated access paths extend the net's area. The thread
  // continues only where the area's tile box still lies inside its region.
  if (options_grown && worker.limit != nullptr) {
    const br::TileBox box = netAreaTileBox(net, extra_dilation);
    if (!worker.limit->contains(box)) {
      worker.area_deferred = true;
      worker.area_deferrals++;
      return false;
    }
    worker.footprint.widen(box);
  }
  worker.footprint.setStep(kStepSearch);
  if (ripup) {
    // A region's rip-up sequence searches only inside the region.
    if (worker.limit != nullptr) {
      const br::TileBox box = netAreaTileBox(net, retry);
      if (!worker.limit->contains(box)) {
        worker.area_deferred = true;
        return false;
      }
      worker.footprint.widen(box);
    }
    if (params_.connection_path_first >= 2 && params_.component_regions) {
      // The options that are legal without rip-up (the rule of the plain
      // connect above), for the guide-path search of each connection.
      std::vector<std::vector<char>> plain_valid(num_terms);
      for (int t = 0; t < num_terms; t++) {
        const Term& term = net.terms[t];
        plain_valid[t].assign(term.options.size(), 0);
        for (size_t o = 0; o < term.options.size(); o++) {
          if (!valid[t][o]) {
            continue;
          }
          const AccessOption& opt = term.options[o];
          if (net.partial && net.partial_state.chosen[t] >= 0) {
            plain_valid[t][o] = 1;
            continue;
          }
          if (worker.reader.level(opt.vertex, br::kWire, net.wire_type)
              != br::kLegal) {
            continue;
          }
          bool ok = true;
          if (opt.offtrack) {
            ok = optionLegal(opt, net.id, &worker);
          } else {
            for (const OutWire& w : opt.wires) {
              if (shapeConflicts(wireShape(w), net.id, &worker)) {
                ok = false;
                break;
              }
            }
            for (const OutVia& v : opt.vias) {
              if (!ok) {
                break;
              }
              const frVia via(v.def, v.point);
              ok = !shapeConflicts({v.def->getLayer2Num(),
                                    via.getLayer2BBox(),
                                    br::ShapeRole::kViaPad},
                                   net.id,
                                   &worker);
            }
          }
          plain_valid[t][o] = ok;
        }
      }
      return connectInRegion(net, retry, true, valid, worker, &plain_valid);
    }
    return connectInRegion(net, retry, true, valid, worker);
  }
  // connection_path_first: the dilated retry continues from the connections
  // the attempt in the guide area closed.
  bool continues = false;
  if (!net.dilated_area) {
    if (connectInRegion(net, extra_dilation, false, valid, worker)) {
      return true;
    }
    // A search skipped for the effort budget says nothing about the area.
    if (retry == extra_dilation || worker.effort_exceeded) {
      return false;
    }
    net.dilated_area = true;
    continues = params_.connection_path_first > 0
                && progressAdds(net, worker.progress);
  }
  // Sec. 5.1: the dilated area is searched where its tile box lies inside
  // the thread's region. Otherwise the net continues there in a later
  // partition, whose regions are larger, or in the tail.
  if (worker.limit != nullptr) {
    const br::TileBox box = netAreaTileBox(net, retry);
    if (!worker.limit->contains(box)) {
      worker.area_deferred = true;
      worker.area_deferrals++;
      return false;
    }
    worker.footprint.widen(box);
  }
  worker.footprint.setStep(kStepRetrySearch);
  if (continues) {
    const PartialState first = std::move(worker.progress);
    worker.progress = PartialState{};
    return connectInRegion(net, retry, false, valid, worker, nullptr, &first);
  }
  return connectInRegion(net, retry, false, valid, worker);
}

bool BonnRouteDRImpl::connectInRegion(
    NetData& net,
    const int dilation,
    const bool ripup,
    const std::vector<std::vector<char>>& valid,
    Worker& worker,
    const std::vector<std::vector<char>>* plain_valid,
    const PartialState* resume_from)
{
  // D1 S2: a partial net resumes from the connections it closed; a dilated
  // retry from those of its attempt in the guide area (resume_from).
  const PartialState* const state
      = resume_from != nullptr ? resume_from
                               : (net.partial ? &net.partial_state : nullptr);
  const bool resume = state != nullptr;
  worker.progress.valid = false;
  if (resume) {
    net.wires = state->wires;
    net.vias = state->vias;
    worker.partial_resumes++;
  } else {
    net.wires.clear();
    net.vias.clear();
  }
  net.pin_points.clear();
  for (size_t t = 0; t < net.terms.size(); t++) {
    net.terms[t].chosen = resume ? state->chosen[t] : -1;
  }
  // Effort budget of a speculative tail attempt (tail_defer_settled):
  // checked before each search, so an attempt settles at most the budget
  // plus one search; the net is then deferred (see routeSpeculative).
  auto over_budget = [&worker, &net]() {
    if (worker.effort_budget > 0
        && worker.settled - worker.effort_start >= worker.effort_budget) {
      worker.effort_exceeded = true;
    }
    if (worker.effort_exceeded) {
      net.left_step = kLeftSearchBudget;
    }
    return worker.effort_exceeded;
  };
  if (over_budget()) {
    return false;
  }
  const int num_terms = static_cast<int>(net.terms.size());
  br::SearchRequest req;
  req.net = net.id;
  req.region = &worker.region;
  req.ripup = ripup;
  req.max_ripup_level = worker.max_ripup_level;
  req.ripup_cost
      = static_cast<Cost>(params_.ripup_cost) * layers_[0].pitch * unit();
  req.discounts = net.discount_runs;
  req.wire_type = net.wire_type;
  req.label_limit = label_limit_;
  req.overlay = &worker.overlay;
  // Clears the net's spreading mask when the connection ends.
  struct MaskGuard
  {
    Worker& worker;
    const NetData& net;
    ~MaskGuard()
    {
      for (const auto& [z, tile] : net.extra_space_tiles) {
        worker.spread_mask[z][tile] = 0;
      }
    }
  };
  std::optional<MaskGuard> mask_guard;
  const Cost full_spread_cost
      = static_cast<Cost>(params_.spread_cost) * layers_[0].pitch * unit();
  if (params_.spreading && extra_space_nets_ > 0) {
    // Sec. 2.1 / 4.2: keep tracks free where GR gave this net extra space.
    if (!net.extra_space_tiles.empty()
        && (!params_.spread_critical_only || net.spread_critical)) {
      if (worker.spread_mask.size()
          != static_cast<size_t>(graph_.numLayers())) {
        worker.spread_mask.assign(
            graph_.numLayers(),
            std::vector<uint8_t>(static_cast<size_t>(tiles_x_) * tiles_y_, 0));
      }
      for (const auto& [z, tile] : net.extra_space_tiles) {
        worker.spread_mask[z][tile] = 1;
      }
      mask_guard.emplace(MaskGuard{worker, net});
      req.spread_tiles = &worker.spread_mask;
      req.spread_cost = full_spread_cost;
      req.spread_min_level = 1;
    } else if (params_.spread_protect_critical && !spread_tiles_.empty()
               && params_.critical_ripup_level > 1) {
      req.spread_tiles = &spread_tiles_;
      req.spread_cost = full_spread_cost;
      req.spread_min_level
          = static_cast<br::RipupLevel>(params_.critical_ripup_level);
    }
  } else if (params_.spreading && !spread_tiles_.empty()) {
    if (!params_.spread_critical_only || net.spread_critical) {
      req.spread_tiles = &spread_tiles_;
      req.spread_cost = full_spread_cost;
      req.spread_min_level = 1;
    } else if (params_.spread_protect_critical
               && params_.critical_ripup_level > 1) {
      req.spread_tiles = &spread_tiles_;
      req.spread_cost = full_spread_cost;
      req.spread_min_level
          = static_cast<br::RipupLevel>(params_.critical_ripup_level);
    }
  }
  req.layer_wire_penalty = net.layer_wire_penalty;
  req.discount_rate = static_cast<Cost>(params_.discount_numerator) * unit()
                      / params_.discount_denominator;
  req.jog_low_tiles = jog_low_tiles_.empty() ? nullptr : &jog_low_tiles_;
  req.corridor_cost_percent = params_.corridor_cost;
  req.use_intervals = params_.use_intervals;
  req.ray_fast_forward = params_.ray_fast_forward;
  req.pattern_fast_path = params_.pattern_fast_path;
  req.interval_via_property = params_.interval_via_property;
  req.interval_nearest_first = params_.interval_nearest_first;
  req.exact_future_cost = params_.exact_future_cost;
  // Same-net via rules (Lef58Rules.md): the net's cuts so far (earlier
  // connections and the access vias of connected terms) are synced before
  // every search.
  std::optional<NetViaRules> net_vias;
  size_t synced_vias = 0;
  std::vector<char> synced_terms(net.terms.size(), 0);
  if (params_.same_net_vias && !params_.use_intervals) {
    net_vias.emplace(shape_classes_, graph_, wire_types_[net.wire_type]);
    if (!net.forbidden_pin_vias.empty()) {
      net_vias->setForbiddenPinVias(net.forbidden_pin_vias);
    }
    if (net_vias->any()) {
      req.same_net_vias = &*net_vias;
    } else {
      net_vias.reset();
    }
  }
  // Same-net rules as a label system (SameNetLabels.md): the vertex search
  // checks its path and searches a violating one again with label types.
  std::optional<LabelRules> label_rules;
  if (params_.same_net_labels > 0 && !params_.use_intervals) {
    label_rules.emplace(*this, net, valid);
    req.same_net_labels = &*label_rules;
    req.same_net_label_mode = params_.same_net_labels;
    req.same_net_label_effort = params_.same_net_label_effort;
    req.same_net_label_detour = static_cast<Cost>(params_.same_net_label_detour)
                                * layers_[0].pitch * unit();
  }
  auto add_cut = [&](const OutVia& v) {
    const frVia via(v.def, v.point);
    const frLayerNum layer = v.def->getCutLayerNum();
    const int g = gridLayer(layer);
    if (g < 0 || g >= track_grid_layers_ || g % 2 == 0) {
      return;
    }
    net_vias->addCut(
        (g - 1) / 2,
        brRect(via.getCutBBox()),
        shapeClass(RShape{layer, via.getCutBBox(), br::ShapeRole::kCut}, g));
  };
  auto sync_cuts = [&]() {
    if (!net_vias) {
      return;
    }
    for (; synced_vias < net.vias.size(); synced_vias++) {
      add_cut(net.vias[synced_vias]);
    }
    for (size_t t = 0; t < net.terms.size(); t++) {
      const Term& term = net.terms[t];
      if (synced_terms[t] || term.chosen < 0) {
        continue;
      }
      synced_terms[t] = 1;
      for (const OutVia& v : term.options[term.chosen].vias) {
        add_cut(v);
      }
    }
    net_vias->sort();
  };
  std::unordered_set<size_t> in_tree;
  std::vector<size_t> tree;
  std::vector<std::pair<size_t, Cost>> sources;
  std::vector<char> connected(num_terms, 0);
  connected[0] = 1;
  // Terms whose access path is part of a post-processed connection.
  std::vector<char> consumed(num_terms, 0);
  // partial_ripup: additional surviving multi-terminal components beyond
  // component 0 (in `tree`), tracked separately so they connect directly via
  // their surviving track vertices.
  const bool has_extra = resume && !state->extra_components.empty();
  std::vector<char> extra_connected(
      has_extra ? state->extra_components.size() : 0, 0);
  std::vector<int> term_extra_comp(num_terms, -1);
  if (resume) {
    connected = state->connected;
    consumed = state->consumed;
    for (const size_t v : state->tree) {
      if (in_tree.insert(v).second) {
        tree.push_back(v);
        sources.emplace_back(v, 0);
      }
    }
    if (has_extra) {
      for (size_t c = 0; c < state->extra_component_terms.size(); c++) {
        for (const int t : state->extra_component_terms[c]) {
          term_extra_comp[t] = static_cast<int>(c);
        }
      }
    }
  } else {
    for (size_t o = 0; o < net.terms[0].options.size(); o++) {
      if (valid[0][o]) {
        sources.emplace_back(net.terms[0].options[o].vertex,
                             net.terms[0].options[o].cost);
      }
    }
  }
  auto in_region = [&](size_t v) {
    int z, i, j;
    graph_.decode(v, z, i, j);
    return worker.region.contains(graph_.layers[z], z, i, j);
  };
  // Targets inside the current routing area and the future cost pi_H
  // (Sec. 4.1): l1 distance plus via lower bound to the nearest target;
  // per-term boxes keep it cheap for large nets.
  auto set_targets = [&](const bool restrict,
                         const std::vector<std::vector<char>>& usable) {
    req.targets.clear();
    req.target_boxes.clear();
    std::vector<std::pair<int, size_t>> chosen;
    for (int t = 0; t < num_terms; t++) {
      if (connected[t] || term_extra_comp[t] >= 0) {
        continue;
      }
      for (size_t o = 0; o < net.terms[t].options.size(); o++) {
        if (usable[t][o]
            && (!restrict || in_region(net.terms[t].options[o].vertex))) {
          chosen.emplace_back(t, o);
        }
      }
    }
    if (params_.target_box_clustering) {
      if (chosen.size() <= 64) {
        // Exact same-pin, same-layer, same-tile dominance pruning followed by
        // tight same-cost clustering (<= 1 pitch span, identical cost tier)
        // into compact single-layer TargetBoxes. Avoids loosening the lower
        // bound across preferred vs non-preferred pin_cost tiers while keeping
        // the target box count small.
        const Cost wire_u = unit();
        size_t idx = 0;
        while (idx < chosen.size()) {
          const int term = chosen[idx].first;
          size_t end = idx;
          while (end < chosen.size() && chosen[end].first == term) {
            end++;
          }
          struct Cand
          {
            br::Coord x;
            br::Coord y;
            int z;
            int tile_x;
            int tile_y;
            Cost cost;
          };
          std::vector<Cand> cands;
          cands.reserve(end - idx);
          for (size_t k = idx; k < end; k++) {
            const size_t o = chosen[k].second;
            const AccessOption& opt = net.terms[term].options[o];
            req.targets.push_back(
                {opt.vertex, opt.cost, term * 1024 + static_cast<int>(o)});
            int z, i, j;
            graph_.decode(opt.vertex, z, i, j);
            const br::TrackLayer& l = graph_.layers[z];
            const auto [x, y] = l.point(i, j);
            const int t_tile = l.track_tile[i];
            const int p_tile = l.pos_tile[j];
            cands.push_back({x,
                             y,
                             z,
                             l.horizontal ? p_tile : t_tile,
                             l.horizontal ? t_tile : p_tile,
                             opt.cost});
          }
          // Sort cheapest options first for exact dominance pruning.
          std::ranges::sort(cands, [](const Cand& a, const Cand& b) {
            return a.cost < b.cost;
          });
          std::vector<Cand> pruned;
          pruned.reserve(cands.size());
          for (const Cand& b : cands) {
            const br::TrackLayer& l = graph_.layers[b.z];
            bool dominated = false;
            for (const Cand& a : pruned) {
              if (a.z != b.z || a.tile_x != b.tile_x || a.tile_y != b.tile_y) {
                continue;
              }
              const Cost dx = std::abs(b.x - a.x);
              const Cost dy = std::abs(b.y - a.y);
              const Cost d_pref = l.horizontal ? dx : dy;
              const Cost d_perp = l.horizontal ? dy : dx;
              if (d_perp > 0 && !l.jogs) {
                continue;
              }
              const Cost step_cost
                  = d_pref * wire_u + d_perp * (l.jogs ? l.jog_factor : 0);
              if (a.cost + step_cost <= b.cost) {
                dominated = true;
                break;
              }
            }
            if (!dominated) {
              pruned.push_back(b);
            }
          }
          // Tight same-cost merge of remaining nearby options on the same
          // (pin, layer): <= 1 pitch span and identical access cost tier.
          const size_t term_box_begin = req.target_boxes.size();
          for (const Cand& c : pruned) {
            const br::Coord span_limit = layers_[c.z].pitch;
            bool merged = false;
            for (size_t bi = term_box_begin; bi < req.target_boxes.size();
                 bi++) {
              br::TargetBox& box = req.target_boxes[bi];
              if (box.zlo != c.z || box.zhi != c.z || c.cost != box.cost) {
                continue;
              }
              const br::Coord nxlo = std::min(box.xlo, c.x);
              const br::Coord nxhi = std::max(box.xhi, c.x);
              const br::Coord nylo = std::min(box.ylo, c.y);
              const br::Coord nyhi = std::max(box.yhi, c.y);
              if (nxhi - nxlo <= span_limit && nyhi - nylo <= span_limit) {
                box.xlo = nxlo;
                box.xhi = nxhi;
                box.ylo = nylo;
                box.yhi = nyhi;
                merged = true;
                break;
              }
            }
            if (!merged) {
              req.target_boxes.push_back(
                  {c.x, c.y, c.x, c.y, c.z, c.z, c.cost});
            }
          }
          idx = end;
        }
        return !req.targets.empty();
      }
      // High-fanout net (chosen.size() > 64): keep one box per (pin, layer) so
      // SimplePotential avoids expanding multi-layer boxes, falling back to one
      // box per pin if many distinct pins remain.
      int distinct_terms = 0;
      int prev_term = -1;
      for (const auto& [t, o] : chosen) {
        if (t != prev_term) {
          distinct_terms++;
          prev_term = t;
        }
      }
      if (distinct_terms <= 32) {
        size_t idx = 0;
        while (idx < chosen.size()) {
          const int term = chosen[idx].first;
          size_t end = idx;
          while (end < chosen.size() && chosen[end].first == term) {
            end++;
          }
          const size_t term_box_begin = req.target_boxes.size();
          for (size_t k = idx; k < end; k++) {
            const size_t o = chosen[k].second;
            const AccessOption& opt = net.terms[term].options[o];
            req.targets.push_back(
                {opt.vertex, opt.cost, term * 1024 + static_cast<int>(o)});
            const auto [x, y] = graph_.point(opt.vertex);
            bool merged = false;
            for (size_t bi = term_box_begin; bi < req.target_boxes.size();
                 bi++) {
              br::TargetBox& box = req.target_boxes[bi];
              if (box.zlo == opt.z && box.zhi == opt.z) {
                box.cost = std::min(box.cost, opt.cost);
                box.xlo = std::min(box.xlo, x);
                box.ylo = std::min(box.ylo, y);
                box.xhi = std::max(box.xhi, x);
                box.yhi = std::max(box.yhi, y);
                merged = true;
                break;
              }
            }
            if (!merged) {
              req.target_boxes.push_back({x, y, x, y, opt.z, opt.z, opt.cost});
            }
          }
          idx = end;
        }
        return !req.targets.empty();
      }
    }
    const bool per_point = chosen.size() <= 64;
    int box_term = -1;
    for (const auto& [t, o] : chosen) {
      const AccessOption& opt = net.terms[t].options[o];
      req.targets.push_back(
          {opt.vertex, opt.cost, t * 1024 + static_cast<int>(o)});
      const auto [x, y] = graph_.point(opt.vertex);
      if (per_point) {
        req.target_boxes.push_back({x, y, x, y, opt.z, opt.z, opt.cost});
        continue;
      }
      if (t != box_term) {
        req.target_boxes.push_back({x, y, x, y, opt.z, opt.z, opt.cost});
        box_term = t;
        continue;
      }
      br::TargetBox& box = req.target_boxes.back();
      box.cost = std::min(box.cost, opt.cost);
      box.xlo = std::min(box.xlo, x);
      box.ylo = std::min(box.ylo, y);
      box.xhi = std::max(box.xhi, x);
      box.yhi = std::max(box.yhi, y);
      box.zlo = std::min(box.zlo, opt.z);
      box.zhi = std::max(box.zhi, opt.z);
    }
    if (has_extra) {
      for (size_t c = 0; c < state->extra_components.size(); c++) {
        if (extra_connected[c]) {
          continue;
        }
        bool added_box = false;
        const int target_id = -(static_cast<int>(c) + 1);
        for (const size_t v : state->extra_components[c]) {
          if (restrict && !in_region(v)) {
            continue;
          }
          int z, i, j;
          graph_.decode(v, z, i, j);
          const auto [x, y] = graph_.layers[z].point(i, j);
          req.targets.push_back({v, 0, target_id});
          if (!added_box) {
            req.target_boxes.push_back({x, y, x, y, z, z, 0});
            added_box = true;
          } else {
            br::TargetBox& box = req.target_boxes.back();
            box.xlo = std::min(box.xlo, x);
            box.ylo = std::min(box.ylo, y);
            box.xhi = std::max(box.xhi, x);
            box.yhi = std::max(box.yhi, y);
            box.zlo = std::min(box.zlo, z);
            box.zhi = std::max(box.zhi, z);
          }
        }
      }
    }
    return !req.targets.empty();
  };
  // Future cost of one search (Sec. 4.1 / arXiv:2111.06169 Table 3).
  const br::GCellGrid gcells{tile_x0_,
                             tile_y0_,
                             tile_dx_,
                             tile_dy_,
                             die_.xMin(),
                             die_.yMin(),
                             die_.xMax(),
                             die_.yMax()};
  auto choose_potential = [&](const bool path_region) {
    req.future_cost = nullptr;
    using Model = br::PotentialOracle::Model;
    Model model;
    switch (params_.potential) {
      case 1:
        model = Model::kL1;
        break;
      case 2:
        model = Model::kSimple;
        break;
      case 3:
        model = Model::kGeneral;
        break;
      case 4:
        if (!path_region
            || worker.path_detour < params_.potential_detour_tiles) {
          return;
        }
        model = Model::kGeneral;
        break;
      case 5: {
        const bool detour = path_region
                            && worker.path_detour >= std::max(
                                   params_.potential_detour_tiles, 4);
        const int planar_w
            = worker.region.bx_hi >= worker.region.bx_lo
                  ? (worker.region.bx_hi - worker.region.bx_lo + 1)
                  : 0;
        const int planar_h
            = worker.region.by_hi >= worker.region.by_lo
                  ? (worker.region.by_hi - worker.region.by_lo + 1)
                  : 0;
        const bool big_area
            = planar_w * planar_h >= params_.potential_general_min_tiles;
        model = (detour && big_area) ? Model::kGeneral : Model::kSimple;
        break;
      }
      default:
        return;
    }
    // The general model bounds distances in the routing area; a source
    // outside it could leave through edges the model does not contain.
    if (model == Model::kGeneral
        && !std::ranges::all_of(req.sources, [&](const auto& source) {
             return in_region(source.first);
           })) {
      worker.potential_fallbacks++;
      if (params_.potential == 5) {
        model = Model::kSimple;
      } else {
        return;
      }
    }
    const double prepare_start = omp_get_wtime();
    worker.potential.prepare(model,
                             graph_,
                             req,
                             gcells,
                             params_.discount_numerator,
                             params_.discount_denominator);
    worker.potential_seconds += omp_get_wtime() - prepare_start;
    req.future_cost = &worker.potential;
  };
  auto run = [&](const bool path_region) {
    sync_cuts();
    choose_potential(path_region);
    const double search_start = trace_connections_ ? omp_get_wtime() : 0.0;
    br::SearchResult res = params_.use_intervals
                               ? worker.interval_search->run(req)
                               : worker.search->run(req);
    if (trace_connections_) {
      // The area of the search: bounding box of its allowed tiles, their
      // number over all layers and the number of distinct planar tiles.
      std::vector<size_t> planar;
      planar.reserve(worker.region.touched.size());
      for (const auto& [z, index] : worker.region.touched) {
        planar.push_back(index);
      }
      std::ranges::sort(planar);
      const size_t planar_tiles
          = std::ranges::unique(planar).begin() - planar.begin();
      logger_->debug(
          utl::DRT,
          "bonnroute_connect",
          "connect net {} phase {} dilation {} path {} area {} {} {} {} tiles "
          "{} planar {} settled {} found {} ms {:.3f}",
          net.id,
          worker.speculative ? "tail"
                             : (worker.limit != nullptr ? "region" : "serial"),
          dilation,
          path_region ? 1 : 0,
          worker.region.bx_lo,
          worker.region.by_lo,
          worker.region.bx_hi,
          worker.region.by_hi,
          worker.region.touched.size(),
          planar_tiles,
          res.settled,
          res.found ? 1 : 0,
          1e3 * (omp_get_wtime() - search_start));
    }
    if (params_.potential_check && req.future_cost != nullptr) {
      // A feasible future cost leaves the shortest path cost unchanged.
      const br::FutureCostOracle* oracle = req.future_cost;
      req.future_cost = nullptr;
      const br::SearchResult plain = params_.use_intervals
                                         ? worker.interval_search->run(req)
                                         : worker.search->run(req);
      req.future_cost = oracle;
      worker.potential_checks++;
      worker.potential_check_pops += res.heap_pops;
      worker.potential_check_settled += res.settled;
      worker.potential_check_plain_pops += plain.heap_pops;
      worker.potential_check_plain_settled += plain.settled;
      if (plain.found != res.found || (res.found && plain.cost != res.cost)) {
        worker.potential_mismatches++;
      }
    }
    worker.searches++;
    worker.heap_pops += res.heap_pops;
    worker.held_pops += res.held_pops;
    worker.ray_inline_steps += res.ray_inline_steps;
    worker.pattern_fast_hits += res.pattern_fast_hits;
    worker.settled += res.settled;
    worker.fast_grid_queries += res.fast_grid_queries;
    worker.checker_queries += res.checker_queries;
    worker.aborted_searches += res.aborted;
    logSearchStatistics(net, worker, req, res, path_region, dilation, ripup);
    return res;
  };
  bool full_region = false;
  int remaining = 0;
  for (int t = 0; t < num_terms; t++) {
    if (!connected[t] && term_extra_comp[t] < 0) {
      remaining++;
    }
  }
  remaining += static_cast<int>(extra_connected.size());
  // D1 S2: on failure the progress of this call (connections closed so
  // far) is kept for the caller.
  bool succeeded = false;
  struct OnExit
  {
    std::function<void()> f;
    ~OnExit() { f(); }
  };
  const OnExit keep_progress{[&]() {
    if (succeeded || !params_.keep_partial || has_extra) {
      return;
    }
    PartialState& p = worker.progress;
    p.valid = true;
    p.net = net.id;
    p.joined = static_cast<int>(std::ranges::count(connected, char{1}));
    p.connected = connected;
    p.consumed = consumed;
    p.tree = tree;
    p.extra_components.clear();
    p.extra_component_terms.clear();
    p.chosen.clear();
    for (const Term& term : net.terms) {
      p.chosen.push_back(term.chosen);
    }
    p.wires = net.wires;
    p.vias = net.vias;
  }};
  while (remaining > 0) {
    if (over_budget()) {
      return false;
    }
    br::SearchResult res;
    // Sec. 4.4: route the connection inside the GR tiles of a guide path
    // to another component first; fall back to the net's whole area.
    // connection_path_first: also for a net in a dilated area, and in
    // rip-up mode as a search without rip-up between the options that are
    // legal without it.
    const bool path_first
        = params_.connection_path_first > 0 && (dilation != 0 || ripup);
    // The path of this connection comes from its guide-path search.
    bool by_path_first = false;
    const std::vector<std::vector<char>>* path_valid
        = !ripup ? &valid : plain_valid;
    if (params_.component_regions && (dilation == 0 || path_first)
        && path_valid != nullptr
        && buildPathRegion(net,
                           connected,
                           tree,
                           *path_valid,
                           worker,
                           has_extra ? &state->extra_components : nullptr,
                           has_extra ? &extra_connected : nullptr)) {
      full_region = false;
      req.sources.clear();
      if (ripup && tree.empty()) {
        // The source options that are legal without rip-up.
        for (size_t o = 0; o < net.terms[0].options.size(); o++) {
          const size_t v = net.terms[0].options[o].vertex;
          if ((*path_valid)[0][o] && in_region(v)) {
            req.sources.emplace_back(v, net.terms[0].options[o].cost);
          }
        }
      } else {
        for (const auto& source : sources) {
          if (in_region(source.first)) {
            req.sources.push_back(source);
          }
        }
      }
      if (!req.sources.empty() && set_targets(true, *path_valid)) {
        if (label_rules) {
          label_rules->setSourceValid(ripup && tree.empty() ? *path_valid
                                                            : valid);
        }
        req.ripup = false;
        res = run(true);
        req.ripup = ripup;
        if (label_rules) {
          label_rules->setSourceValid(valid);
        }
        worker.path_region_searches++;
        if (path_first) {
          worker.path_first_searches++;
          worker.path_first_found += res.found;
        }
        by_path_first = res.found;
      }
    }
    if (!res.found) {
      if (over_budget()) {
        return false;
      }
      if (!full_region) {
        buildRegion(net, dilation, worker.region);
        full_region = true;
      }
      req.sources = sources;
      if (!set_targets(false, valid)) {
        net.left_step = kLeftNoPath;
        return false;
      }
      res = run(false);
    }
    if (!res.found) {
      net.left_step = res.aborted ? kLeftSearchBudget : kLeftNoPath;
      return false;
    }
    const bool hit_extra = res.target_id < 0;
    const int hit_comp = hit_extra ? -(res.target_id + 1) : -1;
    const int t = hit_extra ? -1 : res.target_id / 1024;
    const int o = hit_extra ? -1 : res.target_id % 1024;
    if (hit_extra) {
      extra_connected[hit_comp] = 1;
      for (const int member : state->extra_component_terms[hit_comp]) {
        connected[member] = 1;
      }
    } else {
      net.terms[t].chosen = o;
      connected[t] = 1;
    }
    remaining--;
    const bool first_connection = !resume && net.terms[0].chosen < 0;
    if (first_connection) {
      const size_t s = res.path.back();
      br::Cost best = br::kInfCost;
      // The options the search of this connection started from.
      const std::vector<std::vector<char>>& source_valid
          = by_path_first && ripup ? *path_valid : valid;
      for (size_t k = 0; k < net.terms[0].options.size(); k++) {
        const AccessOption& opt = net.terms[0].options[k];
        if (source_valid[0][k] && opt.vertex == s && opt.cost < best) {
          best = opt.cost;
          net.terms[0].chosen = static_cast<int>(k);
        }
      }
      sources.clear();
    }
    auto merge_extra_vertices = [&]() {
      if (!hit_extra) {
        return;
      }
      for (const size_t v : state->extra_components[hit_comp]) {
        if (in_tree.insert(v).second) {
          tree.push_back(v);
          sources.emplace_back(v, 0);
        }
      }
    };
    // NDR nets: on-track paths with the wire type, access paths of the
    // default rule (tapered at the pins, as drt does); the same-net
    // post-processing models the default rule only.
    if (!params_.postprocess || net.wire_type != 0) {
      pathToGeometry(res.path, net);
      for (const size_t v : res.path) {
        if (in_tree.insert(v).second) {
          tree.push_back(v);
          sources.emplace_back(v, 0);
        }
      }
      merge_extra_vertices();
      continue;
    }
    // Sec. 4.4: combine the on-track path with the off-track paths at its
    // ends and post-process the result for same-net rules.
    std::vector<br::RouteNode> chain;
    std::vector<OutVia> hints;
    if (!hit_extra) {
      const AccessOption& target = net.terms[t].options[o];
      chain = target.route;
      hints = target.vias;
    }
    for (size_t k = 0; k < res.path.size(); k++) {
      int z, i, j;
      graph_.decode(res.path[k], z, i, j);
      const auto [x, y] = graph_.layers[z].point(i, j);
      const br::RouteNode node{layers_[z].fr, {x, y}};
      if (chain.empty() || !(chain.back() == node)) {
        chain.push_back(node);
      }
    }
    if (!hit_extra) {
      consumed[t] = 1;
    }
    if (first_connection && net.terms[0].chosen >= 0) {
      const AccessOption& source = net.terms[0].options[net.terms[0].chosen];
      for (auto it = source.route.rbegin(); it != source.route.rend(); ++it) {
        if (chain.empty() || !(chain.back() == *it)) {
          chain.push_back(*it);
        }
      }
      hints.insert(hints.end(), source.vias.begin(), source.vias.end());
      consumed[0] = 1;
    }
    std::vector<OutWire> patches;
    postprocessConnection(chain, hints, net.id, worker, patches);
    routeToGeometry(chain, hints, net);
    net.wires.insert(net.wires.end(), patches.begin(), patches.end());
    // Later connections attach to track vertices that still carry metal.
    auto on_chain = [&](const frLayerNum layer, const br::GridPoint& p) {
      for (size_t k = 0; k < chain.size(); k++) {
        const br::RouteNode& a = chain[k];
        if (a.layer == layer && a.p == p) {
          return true;
        }
        if (k + 1 < chain.size() && chain[k + 1].layer == layer
            && a.layer == layer) {
          const br::RouteNode& b = chain[k + 1];
          if (p.x >= std::min(a.p.x, b.p.x) && p.x <= std::max(a.p.x, b.p.x)
              && p.y >= std::min(a.p.y, b.p.y)
              && p.y <= std::max(a.p.y, b.p.y)) {
            return true;
          }
        }
      }
      return false;
    };
    for (const size_t v : res.path) {
      int z, i, j;
      graph_.decode(v, z, i, j);
      const auto [x, y] = graph_.layers[z].point(i, j);
      if (on_chain(layers_[z].fr, {x, y}) && in_tree.insert(v).second) {
        tree.push_back(v);
        sources.emplace_back(v, 0);
      }
    }
    merge_extra_vertices();
  }
  for (Term& term : net.terms) {
    if (term.chosen < 0) {
      net.left_step = kLeftNoPath;
      return false;
    }
    const AccessOption& opt = term.options[term.chosen];
    const size_t t = &term - net.terms.data();
    if (!consumed[t]) {
      net.wires.insert(net.wires.end(), opt.wires.begin(), opt.wires.end());
      net.vias.insert(net.vias.end(), opt.vias.begin(), opt.vias.end());
    }
    if (opt.planar) {
      net.pin_points.emplace_back(opt.ap_layer, opt.ap);
    }
  }
  // History for rip-up (Sec. 4.2): vertices whose use forces a rip-up.
  if (ripup) {
    for (const size_t v : in_tree) {
      if (worker.reader.level(v, br::kWire, net.wire_type) != br::kLegal) {
        if (worker.limit != nullptr || worker.defer_history) {
          worker.history_bumps.push_back(v);
        } else {
          grid_.bumpHistory(v);
        }
      }
    }
  }
  succeeded = true;
  return true;
}

void BonnRouteDRImpl::uncommitShapes(NetData& net, Worker* local)
{
  // One exact fast-grid recomputation for all shapes of the net.
  br::FastGridBuilder::PendingRemovals pending;
  for (const RShape& s : net.shapes) {
    changeShape(s, routedType(s.role), net.id, false, local, &pending);
  }
  fast_builder_.flush(pending);
  net.shapes.clear();
}

void BonnRouteDRImpl::commitPartial(NetData& net,
                                const PartialState& state,
                                Worker* local)
{
  if (state.net != net.id || state.connected.size() != net.terms.size()
      || state.chosen.size() != net.terms.size()) {
    throw std::logic_error("BonnRouteDR: partial routing of another net");
  }
  if (net.partial) {
    uncommitShapes(net, local);
  }
  net.partial_state = state;
  net.partial = true;
  net.routed = false;
  net.wires = state.wires;
  net.vias = state.vias;
  shapesOf(net, net.shapes);
  for (const RShape& s : net.shapes) {
    changeShape(s, routedType(s.role), net.id, true, local);
  }
  net.wires.clear();
  net.vias.clear();
}

void BonnRouteDRImpl::commitNet(NetData& net, Worker* local)
{
  // D1 S2: the whole net replaces the shapes of its partial routing.
  if (net.partial) {
    uncommitShapes(net, local);
    net.partial = false;
    net.partial_state = PartialState{};
  }
  shapesOf(net, net.shapes);
  for (const RShape& s : net.shapes) {
    changeShape(s, routedType(s.role), net.id, true, local);
  }
  net.routed = true;
}

}  // namespace drt
