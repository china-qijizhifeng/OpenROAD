// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrSameNetLabels.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <vector>

namespace drt::br {

namespace {

// The rectangles share a point: one piece of metal (or the same cut).
bool touches(const Rect& a, const Rect& b)
{
  return a.xlo <= b.xhi && b.xlo <= a.xhi && a.ylo <= b.yhi && b.ylo <= a.yhi;
}

Coord modelExtent(const WireModel& model)
{
  return std::max({std::abs(model.rect.xlo),
                   std::abs(model.rect.xhi),
                   std::abs(model.rect.ylo),
                   std::abs(model.rect.yhi)});
}

}  // namespace

SameNetLabelRules::SameNetLabelRules(const ShapeClassTable& classes,
                                     const TrackGraph& graph,
                                     const WireType& type)
    : classes_(classes), graph_(graph), type_(type)
{
  static_.resize(classes.numLayers());
  target_index_.resize(classes.numLayers());
  const int num_layers = graph.numLayers();
  pair_reach_.assign(num_layers, 0);
  entry_reach_.assign(num_layers, 0);
  // The shapes of the via model of via layer zv: (shape-grid layer, model).
  auto models = [&type, num_layers](const int zv,
                                    std::pair<int, const WireModel*> out[3]) {
    if (zv < 0 || zv + 1 >= num_layers
        || zv >= static_cast<int>(type.via.size()) || !type.via[zv].valid) {
      return 0;
    }
    const ViaModel& m = type.via[zv];
    out[0] = {wiringGridLayer(zv), &m.bottom};
    out[1] = {viaGridLayer(zv), &m.cut};
    out[2] = {wiringGridLayer(zv + 1), &m.top};
    return 3;
  };
  for (int z = 0; z < num_layers; z++) {
    // The vias with a pad on track layer z: via layers z - 1 and z.
    for (const int za : {z - 1, z}) {
      std::pair<int, const WireModel*> a[3];
      const int na = models(za, a);
      for (int x = 0; x < na; x++) {
        // Any shape of the net within the layer's rule distance.
        entry_reach_[z] = std::max(
            entry_reach_[z],
            classes.ruleReach(a[x].first) + modelExtent(*a[x].second));
      }
      for (const int zb : {z - 1, z}) {
        std::pair<int, const WireModel*> b[3];
        const int nb = models(zb, b);
        for (int x = 0; x < na; x++) {
          for (int y = 0; y < nb; y++) {
            if (a[x].first == b[y].first) {
              // Two via shapes farther apart than the distance of their
              // classes violate no rule.
              pair_reach_[z] = std::max(
                  pair_reach_[z],
                  classes.distance(a[x].second->cls, b[y].second->cls)
                      + modelExtent(*a[x].second) + modelExtent(*b[y].second));
            }
          }
        }
      }
    }
  }
}

void SameNetLabelRules::addStaticShape(const int grid_layer,
                                       const Rect& rect,
                                       const ClassId cls)
{
  if (grid_layer < 0 || grid_layer >= static_cast<int>(static_.size())) {
    return;
  }
  LayerShapes& layer = static_[grid_layer];
  layer.shapes.push_back({rect, cls, -1});
  layer.max_dx = std::max(layer.max_dx, rect.dx());
  layer.sorted = false;
}

void SameNetLabelRules::setEntries(const int sources,
                                   const std::vector<size_t>& target_vertices)
{
  sources_.assign(sources, Entry{});
  targets_.assign(target_vertices.size(), Entry{});
  target_vertices_ = target_vertices;
  for (LayerShapes& layer : target_index_) {
    layer.shapes.clear();
    layer.max_dx = 0;
    layer.sorted = true;
  }
  target_index_built_ = false;
  target_windows_.clear();
  static_filled_ = false;
}

void SameNetLabelRules::addEntryShape(Entry& entry,
                                      const int grid_layer,
                                      const Rect& rect,
                                      const ClassId cls)
{
  entry.box = entry.any ? entry.box.hull(rect) : rect;
  entry.any = true;
  entry.shapes.emplace_back(grid_layer, Shape{rect, cls, -1});
}

void SameNetLabelRules::addSourceShape(const int source,
                                       const int grid_layer,
                                       const Rect& rect,
                                       const ClassId cls)
{
  if (grid_layer >= 0 && grid_layer < static_cast<int>(static_.size())) {
    addEntryShape(sources_[source], grid_layer, rect, cls);
  }
}

void SameNetLabelRules::addTargetShape(const int target,
                                       const int grid_layer,
                                       const Rect& rect,
                                       const ClassId cls)
{
  if (grid_layer >= 0 && grid_layer < static_cast<int>(static_.size())) {
    addEntryShape(targets_[target], grid_layer, rect, cls);
  }
}

void SameNetLabelRules::prepare(const SearchRequest& /* request */)
{
}

size_t SameNetLabelRules::numStaticShapes() const
{
  size_t n = 0;
  for (const LayerShapes& layer : static_) {
    n += layer.shapes.size();
  }
  return n;
}

bool SameNetLabelRules::conflict(const PlacedShape& a,
                                 const PlacedShape& b) const
{
  // Cuts are separate unless they are the same cut.
  if (classes_.get(a.cls).kind != ShapeClassKind::kMetal) {
    return !(a.rect == b.rect) && shapesViolate(classes_, a, b);
  }
  // Metal that touches is one piece.
  if (touches(a.rect, b.rect)) {
    return false;
  }
  const Rect& r = a.rect;
  const Rect& o = b.rect;
  const int64_t gx = std::max<int64_t>({0,
                                        static_cast<int64_t>(o.xlo) - r.xhi,
                                        static_cast<int64_t>(r.xlo) - o.xhi});
  const int64_t gy = std::max<int64_t>({0,
                                        static_cast<int64_t>(o.ylo) - r.yhi,
                                        static_cast<int64_t>(r.ylo) - o.yhi});
  if (gx > 0 && gy > 0) {
    // Diagonal pieces: the diagonal spacing requirement only. The corner
    // and side rules of FlexGC need a convex polygon corner away from a short
    // line end, which two pieces of one net rarely form here (rounds m10 to
    // m14: none of 384 diagonal side or corner pairs of aes_asap7 reported,
    // 49 of 53 diagonal spacing pairs of the sky130 designs reported).
    const Coord diagonal = classes_.requirement(a.cls, b.cls).diagonal;
    return gx * gx + gy * gy < static_cast<int64_t>(diagonal) * diagonal;
  }
  return shapesViolate(classes_, a, b) && !notchFillable(a, b);
}

Rect SameNetLabelRules::runWire(const LabelRun& run) const
{
  if (!run.straight() || run.z >= static_cast<int>(type_.preferred.size())
      || !type_.preferred[run.z].valid) {
    return Rect{0, 0, -1, -1};
  }
  const Rect& m = type_.preferred[run.z].rect;
  return Rect{std::min(run.from.x, run.to.x) + m.xlo,
              std::min(run.from.y, run.to.y) + m.ylo,
              std::max(run.from.x, run.to.x) + m.xhi,
              std::max(run.from.y, run.to.y) + m.yhi};
}

bool SameNetLabelRules::conflict(const int grid_layer,
                                 const PlacedShape& a,
                                 const PlacedShape& b,
                                 const LabelRun& run) const
{
  if (run.straight() && grid_layer == wiringGridLayer(run.z)
      && classes_.get(a.cls).kind == ShapeClassKind::kMetal) {
    const Rect wire = runWire(run);
    // Across the track: y on a horizontal layer.
    const bool across_x = !graph_.layers[run.z].horizontal;
    auto in_bar = [&](const Rect& r) {
      return wire.xlo <= wire.xhi && touches(r, wire)
             && r.lo(across_x) >= wire.lo(across_x)
             && r.hi(across_x) <= wire.hi(across_x);
    };
    if (in_bar(a.rect) && in_bar(b.rect)) {
      return false;
    }
  }
  return conflict(a, b);
}

void SameNetLabelRules::setNotchFillable(std::vector<Coord> min_width)
{
  notch_min_width_ = std::move(min_width);
}

bool SameNetLabelRules::notchFillable(const PlacedShape& a,
                                      const PlacedShape& b) const
{
  const ShapeClass& ca = classes_.get(a.cls);
  if (ca.kind != ShapeClassKind::kMetal || ca.layer < 0
      || ca.layer >= static_cast<int>(notch_min_width_.size())) {
    return false;
  }
  const Coord min_width = notch_min_width_[ca.layer];
  if (min_width <= 0) {
    return false;
  }
  // As fillNotches: a gap on one axis and an overlap of at least the minimum
  // width on the other.
  const Coord gx = std::max(b.rect.xlo - a.rect.xhi, a.rect.xlo - b.rect.xhi);
  const Coord gy = std::max(b.rect.ylo - a.rect.yhi, a.rect.ylo - b.rect.yhi);
  Coord overlap = 0;
  if (gx > 0 && gy < 0) {
    overlap = -gy;
  } else if (gy > 0 && gx < 0) {
    overlap = -gx;
  } else {
    return false;
  }
  return overlap >= min_width
         && violationMask(classes_, a, b) == kViolSpacing;
}

Point SameNetLabelRules::viaPoint(const LabelVia& via) const
{
  const auto [x, y] = graph_.layers[via.zv].point(via.i, via.j);
  return {x, y};
}

int SameNetLabelRules::viaShapes(const LabelVia& via,
                                 std::pair<int, PlacedShape> out[3]) const
{
  if (via.zv < 0 || via.zv >= static_cast<int>(type_.via.size())
      || !type_.via[via.zv].valid) {
    return 0;
  }
  const ViaModel& m = type_.via[via.zv];
  const Point p = viaPoint(via);
  out[0] = {wiringGridLayer(via.zv),
            PlacedShape{m.bottom.rect.translated(p), m.bottom.cls, 3}};
  out[1] = {viaGridLayer(via.zv),
            PlacedShape{m.cut.rect.translated(p), m.cut.cls, 3}};
  out[2] = {wiringGridLayer(via.zv + 1),
            PlacedShape{m.top.rect.translated(p), m.top.cls, 3}};
  return 3;
}

template <typename F>
bool SameNetLabelRules::forNear(LayerShapes& layer,
                                const int grid_layer,
                                const Rect& rect,
                                F&& fn)
{
  if (layer.shapes.empty()) {
    return false;
  }
  if (!layer.sorted) {
    std::ranges::stable_sort(layer.shapes, {}, [](const Shape& s) {
      return std::pair(s.rect.xlo, s.rect.ylo);
    });
    layer.sorted = true;
  }
  const Coord d = classes_.ruleReach(grid_layer);
  auto it = std::ranges::lower_bound(
      layer.shapes, rect.xlo - d - layer.max_dx, {}, [](const Shape& s) {
        return s.rect.xlo;
      });
  for (; it != layer.shapes.end() && it->rect.xlo <= rect.xhi + d; ++it) {
    if (it->rect.ylo <= rect.yhi + d && rect.ylo <= it->rect.yhi + d
        && it->rect.xhi + d >= rect.xlo && fn(*it)) {
      return true;
    }
  }
  return false;
}

bool SameNetLabelRules::viaAllowed(const LabelVia& via)
{
  if (!static_filled_) {
    static_filled_ = true;
    fillStatic();
  }
  std::pair<int, PlacedShape> shapes[3];
  const int n = viaShapes(via, shapes);
  for (int k = 0; k < n; k++) {
    const int g = shapes[k].first;
    const PlacedShape& placed = shapes[k].second;
    if (forNear(static_[g], g, placed.rect, [&](const Shape& s) {
          const PlacedShape other{s.rect, s.cls, 3};
          return conflict(placed, other)
                 && !joined(g, placed, other, LabelRun{}, nullptr);
        })) {
      return false;
    }
  }
  return true;
}

bool SameNetLabelRules::viaPairAllowed(const LabelVia& a,
                                       const LabelVia& b,
                                       const LabelRun& run)
{
  if (a == b) {
    return false;
  }
  std::pair<int, PlacedShape> sa[3];
  std::pair<int, PlacedShape> sb[3];
  const int na = viaShapes(a, sa);
  const int nb = viaShapes(b, sb);
  for (int x = 0; x < na; x++) {
    for (int y = 0; y < nb; y++) {
      const int g = sa[x].first;
      if (g == sb[y].first && conflict(g, sa[x].second, sb[y].second, run)
          && !joined(g, sa[x].second, sb[y].second, run, nullptr)) {
        return false;
      }
    }
  }
  return true;
}

SameNetLabelRules::Entry& SameNetLabelRules::source(const int index)
{
  Entry& entry = sources_[index];
  if (!entry.filled) {
    entry.filled = true;
    fillSource(index);
  }
  return entry;
}

SameNetLabelRules::Entry& SameNetLabelRules::target(const int index)
{
  Entry& entry = targets_[index];
  if (!entry.filled) {
    entry.filled = true;
    fillTarget(index);
  }
  return entry;
}

bool SameNetLabelRules::viaEntryAllowed(const Entry& entry,
                                        const LabelVia& via,
                                        const LabelRun& run)
{
  if (!entry.any) {
    return true;
  }
  std::pair<int, PlacedShape> shapes[3];
  const int n = viaShapes(via, shapes);
  for (int k = 0; k < n; k++) {
    const int g = shapes[k].first;
    const PlacedShape& placed = shapes[k].second;
    for (const auto& [layer, s] : entry.shapes) {
      if (layer != g) {
        continue;
      }
      const PlacedShape other{s.rect, s.cls, 3};
      if (conflict(g, placed, other, run)
          && !joined(g, placed, other, run, &entry)) {
        return false;
      }
    }
  }
  return true;
}

bool SameNetLabelRules::sourceAnchored(const int source)
{
  return source >= 0 && source < static_cast<int>(sources_.size())
         && this->source(source).any;
}

bool SameNetLabelRules::viaSourceAllowed(const int source,
                                         const LabelVia& via,
                                         const LabelRun& run)
{
  if (source < 0 || source >= static_cast<int>(sources_.size())) {
    return true;
  }
  return viaEntryAllowed(this->source(source), via, run);
}

bool SameNetLabelRules::viaTargetAllowed(const int target,
                                         const LabelVia& via,
                                         const LabelRun& run)
{
  if (target < 0 || target >= static_cast<int>(targets_.size())) {
    return true;
  }
  return viaEntryAllowed(this->target(target), via, run);
}

void SameNetLabelRules::buildTargetIndex()
{
  target_index_built_ = true;
  for (int t = 0; t < static_cast<int>(targets_.size()); t++) {
    const Entry& entry = target(t);
    for (const auto& [g, s] : entry.shapes) {
      LayerShapes& layer = target_index_[g];
      layer.shapes.push_back({s.rect, s.cls, t});
      layer.max_dx = std::max(layer.max_dx, s.rect.dx());
      layer.sorted = false;
    }
  }
}

const Rect& SameNetLabelRules::targetWindow(const LabelVia& via)
{
  const size_t key = graph_.vertex(via.zv, via.i, via.j);
  const auto it = target_windows_.find(key);
  if (it != target_windows_.end()) {
    return it->second;
  }
  if (!target_index_built_) {
    buildTargetIndex();
  }
  // Inverted: no target entry.
  Rect window{0, 0, -1, -1};
  bool any = false;
  std::pair<int, PlacedShape> shapes[3];
  const int n = viaShapes(via, shapes);
  for (int k = 0; k < n; k++) {
    const int g = shapes[k].first;
    const PlacedShape& placed = shapes[k].second;
    forNear(target_index_[g], g, placed.rect, [&](const Shape& s) {
      if (conflict(placed, PlacedShape{s.rect, s.cls, 3})) {
        const auto [x, y] = graph_.point(target_vertices_[s.entry]);
        const Rect point{x, y, x, y};
        window = any ? window.hull(point) : point;
        any = true;
      }
      return false;
    });
  }
  return target_windows_.emplace(key, window).first->second;
}

bool SameNetLabelRules::viaReaches(const LabelVia& via,
                                   const int z,
                                   const int i,
                                   const int j)
{
  const auto [x, y] = graph_.layers[z].point(i, j);
  const Point origin = viaPoint(via);
  const Coord reach = pair_reach_[z];
  if (std::abs(x - origin.x) <= reach && std::abs(y - origin.y) <= reach) {
    return true;
  }
  // On the way to a target whose access path the via violates.
  const Rect& window = targetWindow(via);
  if (window.xlo > window.xhi) {
    return false;
  }
  const Rect box
      = window.hull(Rect{origin.x, origin.y, origin.x, origin.y})
            .bloated(reach, reach);
  return box.contains(Point{x, y});
}

bool SameNetLabelRules::sourceReaches(const int source,
                                      const int z,
                                      const int i,
                                      const int j)
{
  if (!sourceAnchored(source)) {
    return false;
  }
  const auto [x, y] = graph_.layers[z].point(i, j);
  const Coord reach = entry_reach_[z];
  return sources_[source].box.bloated(reach, reach).contains(Point{x, y});
}

namespace {

// The gap between two separate rectangles that face each other: a gap in x
// with an overlap in y, or the converse. False for touching or diagonal
// rectangles.
bool facingGap(const Rect& r, const Rect& o, Rect& gap)
{
  const Coord gx = std::max(o.xlo - r.xhi, r.xlo - o.xhi);
  const Coord gy = std::max(o.ylo - r.yhi, r.ylo - o.yhi);
  if (gx > 0 && gy < 0) {
    gap = Rect{std::min(r.xhi, o.xhi),
               std::max(r.ylo, o.ylo),
               std::max(r.xlo, o.xlo),
               std::min(r.yhi, o.yhi)};
    return true;
  }
  if (gy > 0 && gx < 0) {
    gap = Rect{std::max(r.xlo, o.xlo),
               std::min(r.yhi, o.yhi),
               std::min(r.xhi, o.xhi),
               std::max(r.ylo, o.ylo)};
    return true;
  }
  return false;
}

}  // namespace

void SameNetLabelRules::ensureStatic()
{
  if (!static_filled_) {
    static_filled_ = true;
    fillStatic();
  }
}

bool SameNetLabelRules::isMetal(const ClassId cls) const
{
  return classes_.get(cls).kind == ShapeClassKind::kMetal;
}

void SameNetLabelRules::pathMetal(const std::vector<LabelRun>& wires,
                                  const std::vector<LabelVia>& vias,
                                  std::vector<std::pair<int, Rect>>& out) const
{
  for (const LabelRun& w : wires) {
    if (w.z < 0 || w.z >= static_cast<int>(type_.preferred.size())) {
      continue;
    }
    const bool along = graph_.layers[w.z].horizontal ? w.from.y == w.to.y
                                                     : w.from.x == w.to.x;
    const WireModel& m
        = along ? type_.preferred[w.z] : type_.non_preferred[w.z];
    if (!m.valid) {
      continue;
    }
    out.emplace_back(wiringGridLayer(w.z),
                     Rect{std::min(w.from.x, w.to.x) + m.rect.xlo,
                          std::min(w.from.y, w.to.y) + m.rect.ylo,
                          std::max(w.from.x, w.to.x) + m.rect.xhi,
                          std::max(w.from.y, w.to.y) + m.rect.yhi});
  }
  for (const LabelVia& via : vias) {
    std::pair<int, PlacedShape> shapes[3];
    const int n = viaShapes(via, shapes);
    for (int k = 0; k < n; k++) {
      if (isMetal(shapes[k].second.cls)) {
        out.emplace_back(shapes[k].first, shapes[k].second.rect);
      }
    }
  }
}

void SameNetLabelRules::setPath(const std::vector<LabelRun>& wires,
                                const std::vector<LabelVia>& vias)
{
  path_metal_.clear();
  pathMetal(wires, vias, path_metal_);
}

void SameNetLabelRules::clearPath()
{
  path_metal_.clear();
}

void SameNetLabelRules::addCover(const int g,
                                 const Rect& gap,
                                 const LabelRun& run,
                                 const Entry* entry,
                                 std::vector<Rect>& cover)
{
  ensureStatic();
  forNear(static_[g], g, gap, [&](const Shape& s) {
    if (isMetal(s.cls)) {
      cover.push_back(s.rect);
    }
    return false;
  });
  if (entry != nullptr) {
    for (const auto& [layer, s] : entry->shapes) {
      if (layer == g && isMetal(s.cls)) {
        cover.push_back(s.rect);
      }
    }
  }
  if (run.straight() && g == wiringGridLayer(run.z)) {
    const Rect wire = runWire(run);
    if (wire.xlo <= wire.xhi) {
      cover.push_back(wire);
    }
  }
}

bool SameNetLabelRules::joined(const int g,
                               const PlacedShape& a,
                               const PlacedShape& b,
                               const LabelRun& run,
                               const Entry* entry)
{
  Rect gap;
  if (!isMetal(a.cls) || !facingGap(a.rect, b.rect, gap)) {
    return false;
  }
  std::vector<Rect> cover;
  addCover(g, gap, run, entry, cover);
  for (const auto& [layer, rect] : path_metal_) {
    if (layer == g) {
      cover.push_back(rect);
    }
  }
  return covered(gap, cover);
}

bool SameNetLabelRules::covered(const Rect& gap, const std::vector<Rect>& rects)
{
  std::vector<Coord> xs{gap.xlo, gap.xhi};
  std::vector<Coord> ys{gap.ylo, gap.yhi};
  std::vector<Rect> clipped;
  for (const Rect& r : rects) {
    const Rect c{std::max(r.xlo, gap.xlo),
                 std::max(r.ylo, gap.ylo),
                 std::min(r.xhi, gap.xhi),
                 std::min(r.yhi, gap.yhi)};
    if (c.xlo >= c.xhi || c.ylo >= c.yhi) {
      continue;
    }
    clipped.push_back(c);
    xs.push_back(c.xlo);
    xs.push_back(c.xhi);
    ys.push_back(c.ylo);
    ys.push_back(c.yhi);
  }
  std::ranges::sort(xs);
  xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
  std::ranges::sort(ys);
  ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  // Every cell of the grid of the clipped rectangles' bounds lies in one of
  // them.
  for (size_t a = 0; a + 1 < xs.size(); a++) {
    for (size_t b = 0; b + 1 < ys.size(); b++) {
      const bool in = std::ranges::any_of(clipped, [&](const Rect& c) {
        return c.xlo <= xs[a] && xs[a + 1] <= c.xhi && c.ylo <= ys[b]
               && ys[b + 1] <= c.yhi;
      });
      if (!in) {
        return false;
      }
    }
  }
  return true;
}

void SameNetLabelRules::countConflicts(const std::vector<LabelVia>& vias,
                                       const std::vector<LabelRun>& runs_before,
                                       const LabelRun& end_run,
                                       const std::vector<LabelRun>& wires,
                                       const int source,
                                       const int target,
                                       int64_t (&counts)[4][4][4])
{
  if (!diagnostics_) {
    return;
  }
  conflict_pairs_.clear();
  ensureStatic();
  Entry* entries[2] = {nullptr, nullptr};
  if (source >= 0 && source < static_cast<int>(sources_.size())
      && this->source(source).any) {
    entries[0] = &sources_[source];
  }
  if (target >= 0 && target < static_cast<int>(targets_.size())
      && this->target(target).any) {
    entries[1] = &targets_[target];
  }
  std::vector<std::pair<int, Rect>> path_metal;
  pathMetal(wires, vias, path_metal);
  auto record = [&](const int rule,
                    const int g,
                    const PlacedShape& a,
                    const PlacedShape& b,
                    const LabelRun& run) {
    if (!conflict(g, a, b, run)) {
      return;
    }
    int family = 0;
    int join = 0;
    if (isMetal(a.cls)) {
      const uint32_t mask = violationMask(classes_, a, b);
      family = mask == kViolSpacing ? 1 : (mask & kViolLineEnd) != 0 ? 2 : 3;
      Rect gap;
      if (!facingGap(a.rect, b.rect, gap)) {
        join = 3;
      } else {
        std::vector<Rect> cover;
        addCover(g, gap, run, entries[0], cover);
        if (entries[1] != nullptr) {
          for (const auto& [layer, s] : entries[1]->shapes) {
            if (layer == g && isMetal(s.cls)) {
              cover.push_back(s.rect);
            }
          }
        }
        if (covered(gap, cover)) {
          join = 1;
        } else {
          for (const auto& [layer, rect] : path_metal) {
            if (layer == g) {
              cover.push_back(rect);
            }
          }
          join = covered(gap, cover) ? 2 : 0;
        }
      }
    }
    counts[rule][family][join]++;
    if (pair_diagnostics_) {
      conflict_pairs_.push_back(
          ConflictPair{rule, family, join, g, a.rect, b.rect});
    }
  };
  const LabelRun none;
  for (size_t a = 0; a < vias.size(); a++) {
    std::pair<int, PlacedShape> sa[3];
    const int na = viaShapes(vias[a], sa);
    for (int x = 0; x < na; x++) {
      const int g = sa[x].first;
      const PlacedShape& placed = sa[x].second;
      std::vector<Shape> near;
      forNear(static_[g], g, placed.rect, [&](const Shape& s) {
        near.push_back(s);
        return false;
      });
      for (const Shape& s : near) {
        record(0, g, placed, PlacedShape{s.rect, s.cls, 3}, none);
      }
      for (int side = 0; side < 2; side++) {
        if (entries[side] == nullptr) {
          continue;
        }
        const LabelRun& run = side == 0 ? (a == 0 ? runs_before[a] : none)
                                        : (a + 1 == vias.size() ? end_run : none);
        for (const auto& [layer, s] : entries[side]->shapes) {
          if (layer == g) {
            record(2 + side, g, placed, PlacedShape{s.rect, s.cls, 3}, run);
          }
        }
      }
      for (size_t b = a + 1; b < vias.size(); b++) {
        std::pair<int, PlacedShape> sb[3];
        const int nb = viaShapes(vias[b], sb);
        for (int y = 0; y < nb; y++) {
          if (sb[y].first == g) {
            record(1,
                   g,
                   placed,
                   sb[y].second,
                   b == a + 1 ? runs_before[b] : none);
          }
        }
      }
    }
  }
}

}  // namespace drt::br
