// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrFastGrid.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <map>
#include <span>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "br/BrDistanceRules.h"
#include "br/BrGeometry.h"
#include "br/BrShapeGrid.h"
#include "br/BrTrackGraph.h"
#include "br/BrWireModel.h"

namespace drt::br {

// --- FastGridBuilder ---------------------------------------------------

namespace {

// Index range of sorted coordinates inside [lo, hi].
std::pair<int, int> indexRange(const std::vector<Coord>& v,
                               const int64_t lo,
                               const int64_t hi)
{
  const int a = static_cast<int>(
      std::lower_bound(
          v.begin(), v.end(), lo, [](Coord c, int64_t x) { return c < x; })
      - v.begin());
  const int b = static_cast<int>(
                    std::upper_bound(v.begin(),
                                     v.end(),
                                     hi,
                                     [](int64_t x, Coord c) { return x < c; })
                    - v.begin())
                - 1;
  return {a, b};
}

inline void raise(uint64_t& word, const int shift, const RipupLevel level)
{
  if (FastGrid::field(word, shift) < level) {
    word = (word & ~(uint64_t{7} << shift)) | (uint64_t{level} << shift);
  }
}

Rect windowOf(const Point a, const Point b, const Rect& box, const Coord reach)
{
  return {std::min(a.x, b.x) + box.xlo - reach,
          std::min(a.y, b.y) + box.ylo - reach,
          std::max(a.x, b.x) + box.xhi + reach,
          std::max(a.y, b.y) + box.yhi + reach};
}

// Largest distance at which shapes of the two classes interact (spacing
// and line-end extensions), cached per thread.
Coord interaction(const ShapeClassTable& classes,
                  const ClassId model,
                  const ClassId piece)
{
  struct Entry
  {
    uint64_t generation = 0;
    uint32_t key = 0xffffffff;
    Coord d = 0;
  };
  thread_local std::array<Entry, 4096> cache;
  const uint32_t key = (static_cast<uint32_t>(model) << 16) | piece;
  Entry& e = cache[(model * 131u + piece) & 4095u];
  if (e.generation != classes.generation() || e.key != key) {
    e = {classes.generation(), key, classes.distance(model, piece)};
  }
  return e.d;
}

// Exact prefilter: the model on the line (cross range [c_lo, c_hi] and along
// range [a_lo, a_hi] of all its placements) cannot violate the piece.
inline bool farApart(const ShapeClassTable& classes,
                     const LocatedModel& m,
                     const GridPiece& p,
                     const bool horizontal,
                     const Coord c_lo,
                     const Coord c_hi,
                     const Coord a_lo,
                     const Coord a_hi)
{
  const Coord d = interaction(classes, m.cls, p.cls);
  const Coord pc_lo = horizontal ? p.rect.ylo : p.rect.xlo;
  const Coord pc_hi = horizontal ? p.rect.yhi : p.rect.xhi;
  const Coord pa_lo = horizontal ? p.rect.xlo : p.rect.ylo;
  const Coord pa_hi = horizontal ? p.rect.xhi : p.rect.yhi;
  return pc_lo >= c_hi + d || pc_hi <= c_lo - d || pa_lo >= a_hi + d
         || pa_hi <= a_lo - d;
}

}  // namespace

void FastGridBuilder::init(const TrackGraph* graph,
                           const std::vector<WireType>* types,
                           const int fast,
                           const DistanceRuleChecker* checker,
                           FastGrid* grid)
{
  graph_ = graph;
  types_ = types;
  fast_ = std::min(
      {fast, static_cast<int>(types->size()), FastGrid::kMaxWireTypes});
  checker_ = checker;
  grid_ = grid;
  grid_->setOracle(this);
  const int num_z = graph->numLayers();
  wiring_model_box_.assign(num_z, Rect{});
  cut_model_box_.assign(num_z, Rect{});
  projection_model_box_.assign(num_z, Rect{});
  has_projection_.assign(num_z, false);
  const ShapeClassTable& classes = checker_->grid().classes();
  wide_models_.assign(classes.numLayers(), false);
  std::vector<LocatedModel> models;
  for (int z = 0; z < num_z; z++) {
    models.clear();
    pointModels(z, models);
    viaModels(z, models);
    for (const LocatedModel& m : models) {
      if (classes.wide(m.cls)) {
        wide_models_[m.layer] = true;
      }
    }
    models.clear();
    pointModels(z, models);
    for (size_t k = 0; k < models.size(); k++) {
      wiring_model_box_[z]
          = k == 0 ? models[k].rect : wiring_model_box_[z].hull(models[k].rect);
    }
    models.clear();
    viaModels(z, models);
    bool first_cut = true;
    bool first_projection = true;
    for (const LocatedModel& m : models) {
      if (m.layer == viaGridLayer(z)) {
        cut_model_box_[z] = first_cut ? m.rect : cut_model_box_[z].hull(m.rect);
        first_cut = false;
      } else {
        projection_model_box_[z]
            = first_projection ? m.rect : projection_model_box_[z].hull(m.rect);
        first_projection = false;
        has_projection_[z] = true;
      }
    }
  }
}

Point FastGridBuilder::location(const int z, const int i, const int j) const
{
  const auto [x, y] = graph_->layers[z].point(i, j);
  return {x, y};
}

Coord FastGridBuilder::modelReach(const int grid_layer) const
{
  const ShapeClassTable& classes = checker_->grid().classes();
  return wide_models_[grid_layer] ? classes.classReach(grid_layer)
                                  : classes.narrowReach(grid_layer);
}

Coord FastGridBuilder::shapeReach(const int grid_layer, const ClassId cls) const
{
  return std::max(modelReach(grid_layer),
                  checker_->grid().classes().reachOf(cls));
}

void FastGridBuilder::pointModels(const int z,
                                  std::vector<LocatedModel>& out) const
{
  const int num_z = graph_->numLayers();
  const int layer = wiringGridLayer(z);
  for (int t = 0; t < fast_; t++) {
    const WireType& w = (*types_)[t];
    auto add = [&](const WireModel& m, int kind) {
      if (m.valid) {
        out.push_back({layer, m.rect, m.cls, 3, 4 * t + kind});
      }
    };
    add(w.preferred[z], 0);
    add(w.non_preferred[z], 1);
    if (z + 1 < num_z && w.via[z].valid) {
      add(w.via[z].bottom, 2);
    }
    if (z > 0 && w.via[z - 1].valid) {
      add(w.via[z - 1].top, 3);
    }
  }
}

void FastGridBuilder::viaModels(const int z,
                                std::vector<LocatedModel>& out) const
{
  if (z + 1 >= graph_->numLayers()) {
    return;
  }
  for (int t = 0; t < fast_; t++) {
    const ViaModel& v = (*types_)[t].via[z];
    if (!v.valid) {
      continue;
    }
    out.push_back({viaGridLayer(z), v.cut.rect, v.cut.cls, 3, 2 * t});
    if (v.projection.valid) {
      out.push_back({viaGridLayer(z + 1),
                     v.projection.rect,
                     v.projection.cls,
                     3,
                     2 * t + 1});
    }
  }
}

LocatedModel FastGridBuilder::jogHull(const int z,
                                      const int p,
                                      const int t) const
{
  // The swept non-preferred wire from track p to p + 1 as one model.
  const TrackLayer& layer = graph_->layers[z];
  const WireModel& m = (*types_)[t].non_preferred[z];
  const Coord d = layer.tracks[p + 1] - layer.tracks[p];
  const Rect shifted
      = m.rect.translated(layer.horizontal ? Point{0, d} : Point{d, 0});
  return {wiringGridLayer(z), m.rect.hull(shifted), m.cls, 3, t};
}

Rect FastGridBuilder::prefHull(const int z,
                               const int i,
                               const int j,
                               const int t) const
{
  const TrackLayer& layer = graph_->layers[z];
  const Rect& m = (*types_)[t].preferred[z].rect;
  const Coord d = layer.positions[j + 1] - layer.positions[j];
  return m.hull(m.translated(layer.horizontal ? Point{d, 0} : Point{0, d}))
      .translated(location(z, i, j));
}

void FastGridBuilder::trackLevels(const int z,
                                  const int i,
                                  const int j0,
                                  const int j1,
                                  const int32_t ignored,
                                  TrackLevels& out) const
{
  const TrackLayer& layer = graph_->layers[z];
  const std::vector<Coord>& pos = layer.positions;
  const int n = j1 - j0 + 1;
  const int edges = std::max(0, n - 1);
  out.words.assign(n, 0);
  out.interior.assign(static_cast<size_t>(fast_) * edges, 0);
  out.pieces.clear();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  pointModels(z, models);
  if (models.empty() || n <= 0) {
    return;
  }
  const ShapeGrid& sg = checker_->grid();
  const ShapeClassTable& classes = sg.classes();
  const int g = wiringGridLayer(z);
  const Point a = location(z, i, j0);
  const Point b = location(z, i, j1);
  sg.collect(g,
             windowOf(a, b, wiring_model_box_[z], modelReach(g)),
             out.pieces,
             /*need_known_rows=*/false);
  thread_local std::vector<LineSpan> spans;
  for (const GridPiece& p : out.pieces.pieces) {
    if (p.owner == ignored && p.owner != kNoNet && isOwned(p.type)) {
      continue;
    }
    const RipupLevel lv = sg.level(p.type, p.owner);
    const PlacedShape ps{p.rect, p.cls, p.line_end_ends};
    for (const LocatedModel& m : models) {
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, ps, spans);
      const int shift = FastGrid::wiringShift(m.group / 4, m.group % 4);
      for (const LineSpan& sp : spans) {
        const auto [ja, jb] = indexRange(pos, sp.lo, sp.hi);
        for (int k = std::max(ja, j0); k <= std::min(jb, j1); k++) {
          raise(out.words[k - j0], shift, lv);
        }
        if (m.group % 4 == 0 && edges > 0) {
          // Edges (e, e + 1) whose segment meets the span.
          const int e_lo = std::max(j0, ja - 1);
          const int e_hi = std::min(j1 - 1, jb);
          RipupLevel* in
              = &out.interior[static_cast<size_t>(m.group / 4) * edges];
          for (int e = e_lo; e <= e_hi; e++) {
            in[e - j0] = std::max(in[e - j0], lv);
          }
        }
      }
    }
  }
}

void FastGridBuilder::jogLevels(const int z,
                                const int p,
                                const int j0,
                                const int j1,
                                const int32_t ignored,
                                std::vector<RipupLevel>& out) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int n = j1 - j0 + 1;
  out.assign(static_cast<size_t>(fast_) * std::max(0, n), 0);
  if (n <= 0) {
    return;
  }
  thread_local std::vector<LocatedModel> models;
  models.clear();
  Rect box;
  for (int t = 0; t < fast_; t++) {
    if ((*types_)[t].non_preferred[z].valid) {
      models.push_back(jogHull(z, p, t));
      box = models.size() == 1 ? models.back().rect
                               : box.hull(models.back().rect);
    }
  }
  if (models.empty()) {
    return;
  }
  const ShapeGrid& sg = checker_->grid();
  const ShapeClassTable& classes = sg.classes();
  const int g = wiringGridLayer(z);
  const Point a = location(z, p, j0);
  const Point b = location(z, p, j1);
  thread_local GridWindow window;
  sg.collect(
      g, windowOf(a, b, box, modelReach(g)), window, /*need_known_rows=*/false);
  thread_local std::vector<LineSpan> spans;
  for (const GridPiece& piece : window.pieces) {
    if (piece.owner == ignored && piece.owner != kNoNet
        && isOwned(piece.type)) {
      continue;
    }
    const RipupLevel lv = sg.level(piece.type, piece.owner);
    const PlacedShape ps{piece.rect, piece.cls, piece.line_end_ends};
    for (const LocatedModel& m : models) {
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, ps, spans);
      for (const LineSpan& sp : spans) {
        const auto [ja, jb] = indexRange(layer.positions, sp.lo, sp.hi);
        for (int k = std::max(ja, j0); k <= std::min(jb, j1); k++) {
          RipupLevel& s = out[static_cast<size_t>(m.group) * n + (k - j0)];
          s = std::max(s, lv);
        }
      }
    }
  }
}

void FastGridBuilder::computeWiring(const int z,
                                    const int i0,
                                    const int i1,
                                    const int j0,
                                    const int j1,
                                    const int32_t ignored,
                                    std::vector<uint64_t>& words) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  const int nt = layer.numTracks();
  const int n = j1 - j0 + 1;
  words.assign(static_cast<size_t>(std::max(0, i1 - i0 + 1)) * std::max(0, n),
               0);
  if (n <= 0 || i1 < i0) {
    return;
  }
  const int je = std::min(j1 + 1, np - 1);
  const int edges = je - j0;
  const bool jogs = layer.jogs;
  const int last = jogs && i1 + 1 < nt ? i1 + 1 : i1;
  thread_local std::vector<TrackLevels> levels;
  if (levels.size() < static_cast<size_t>(last - i0 + 1)) {
    levels.resize(last - i0 + 1);
  }
  for (int i = i0; i <= last; i++) {
    trackLevels(z, i, j0, je, ignored, levels[i - i0]);
  }
  const ShapeGrid& sg = checker_->grid();
  const ShapeClassTable& classes = sg.classes();
  thread_local std::vector<RipupLevel> jog;
  for (int i = i0; i <= i1; i++) {
    const TrackLevels& tl = levels[i - i0];
    uint64_t* out = &words[static_cast<size_t>(i - i0) * n];
    for (int j = j0; j <= j1; j++) {
      out[j - j0] = tl.words[j - j0];
    }
    // Preferred-direction edges: the swept wire is checked only where a
    // point level inside the edge exceeds both endpoints; every violation
    // of the swept wire is one of a point model on it.
    for (int j = j0; j <= j1 && j + 1 < np; j++) {
      for (int t = 0; t < fast_; t++) {
        const int shift = FastGrid::wiringShift(t, 0);
        const RipupLevel ends
            = std::max(FastGrid::field(tl.words[j - j0], shift),
                       FastGrid::field(tl.words[j + 1 - j0], shift));
        if (tl.interior[static_cast<size_t>(t) * edges + (j - j0)] <= ends) {
          continue;
        }
        const PlacedShape hull{
            prefHull(z, i, j, t), (*types_)[t].preferred[z].cls, 3};
        RipupLevel swept = 0;
        for (const GridPiece& p : tl.pieces.pieces) {
          if ((p.owner == ignored && p.owner != kNoNet && isOwned(p.type))
              || sg.level(p.type, p.owner) <= std::max(swept, ends)) {
            continue;
          }
          if (shapesViolate(
                  classes, hull, PlacedShape{p.rect, p.cls, p.line_end_ends})) {
            swept = sg.level(p.type, p.owner);
          }
        }
        if (swept > ends) {
          out[j - j0] |= uint64_t{1} << FastGrid::kWireEdgeBit;
          break;
        }
      }
    }
    // Jog edges (i, i + 1).
    if (jogs && i + 1 < nt) {
      const TrackLevels& above = levels[i + 1 - i0];
      jogLevels(z, i, j0, j1, ignored, jog);
      for (int j = j0; j <= j1; j++) {
        for (int t = 0; t < fast_; t++) {
          const int shift = FastGrid::wiringShift(t, 1);
          if (jog[static_cast<size_t>(t) * n + (j - j0)]
              > std::max(FastGrid::field(tl.words[j - j0], shift),
                         FastGrid::field(above.words[j - j0], shift))) {
            out[j - j0] |= uint64_t{1} << FastGrid::kJogEdgeBit;
            break;
          }
        }
      }
    }
  }
}

void FastGridBuilder::computeVia(const int z,
                                 const int i0,
                                 const int i1,
                                 const int c0,
                                 const int c1,
                                 const int32_t ignored,
                                 std::vector<uint64_t>& words) const
{
  const int n = c1 - c0 + 1;
  words.assign(static_cast<size_t>(std::max(0, i1 - i0 + 1)) * std::max(0, n),
               0);
  if (n <= 0 || i1 < i0 || z + 1 >= graph_->numLayers()) {
    return;
  }
  const TrackLayer& layer = graph_->layers[z];
  thread_local std::vector<LocatedModel> models;
  models.clear();
  viaModels(z, models);
  if (models.empty()) {
    return;
  }
  thread_local std::vector<Coord> coords;
  coords.resize(n);
  for (int c = c0; c <= c1; c++) {
    coords[c - c0] = layer.positions[grid_->viaPosition(z, c)];
  }
  const ShapeGrid& sg = checker_->grid();
  const ShapeClassTable& classes = sg.classes();
  thread_local GridWindow window;
  thread_local std::vector<LineSpan> spans;
  const int jv0 = grid_->viaPosition(z, c0);
  const int jv1 = grid_->viaPosition(z, c1);
  for (int i = i0; i <= i1; i++) {
    uint64_t* out = &words[static_cast<size_t>(i - i0) * n];
    const Point a = location(z, i, jv0);
    const Point b = location(z, i, jv1);
    for (const int layer_index : {viaGridLayer(z), viaGridLayer(z + 1)}) {
      if (layer_index == viaGridLayer(z + 1) && !has_projection_[z]) {
        continue;
      }
      const Rect& box = layer_index == viaGridLayer(z)
                            ? cut_model_box_[z]
                            : projection_model_box_[z];
      sg.collect(layer_index,
                 windowOf(a, b, box, modelReach(layer_index)),
                 window,
                 /*need_known_rows=*/false);
      for (const GridPiece& p : window.pieces) {
        if (p.owner == ignored && p.owner != kNoNet && isOwned(p.type)) {
          continue;
        }
        const RipupLevel lv = sg.level(p.type, p.owner);
        const PlacedShape ps{p.rect, p.cls, p.line_end_ends};
        for (const LocatedModel& m : models) {
          if (m.layer != layer_index) {
            continue;
          }
          spans.clear();
          appendViolationSpans(
              classes, m.rect, m.cls, 3, a, layer.horizontal, ps, spans);
          const int shift = FastGrid::viaShift(m.group / 2, m.group % 2);
          for (const LineSpan& sp : spans) {
            const auto [ca, cb] = indexRange(coords, sp.lo, sp.hi);
            for (int k = std::max(ca, 0); k <= std::min(cb, n - 1); k++) {
              raise(out[k], shift, lv);
            }
          }
        }
      }
    }
  }
}

void FastGridBuilder::writeWiring(const int z,
                                  const int i0,
                                  const int i1,
                                  const int j0,
                                  const int j1,
                                  const std::vector<uint64_t>& words,
                                  const uint64_t mask) const
{
  const int n = j1 - j0 + 1;
  for (int i = i0; i <= i1 && n > 0; i++) {
    grid_->writeWiring(
        z, i, j0, &words[static_cast<size_t>(i - i0) * n], n, mask);
  }
}

void FastGridBuilder::writeVia(const int z,
                               const int i0,
                               const int i1,
                               const int c0,
                               const int c1,
                               const std::vector<uint64_t>& words) const
{
  const int n = c1 - c0 + 1;
  for (int i = i0; i <= i1 && n > 0; i++) {
    grid_->writeVia(
        z, i, c0, &words[static_cast<size_t>(i - i0) * n], n, ~uint64_t{0});
  }
}

void FastGridBuilder::rebuildVertices(const int z, const int i0, const int i1)
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  // Blocks of positions bound the windows of the per-track computation.
  constexpr int kBlock = 256;
  thread_local std::vector<uint64_t> words;
  const uint64_t mask = ~(uint64_t{1} << FastGrid::kJogEdgeBit);
  for (int i = i0; i <= i1; i++) {
    for (int j = 0; j < np; j += kBlock) {
      const int j1 = std::min(np - 1, j + kBlock - 1);
      // Levels and preferred-edge bits; jog bits follow in the second phase.
      thread_local TrackLevels tl;
      const int je = std::min(j1 + 1, np - 1);
      trackLevels(z, i, j, je, kNoNet, tl);
      words.assign(j1 - j + 1, 0);
      const int edges = je - j;
      const ShapeGrid& sg = checker_->grid();
      for (int k = j; k <= j1; k++) {
        words[k - j] = tl.words[k - j];
        if (k + 1 >= np) {
          continue;
        }
        for (int t = 0; t < fast_; t++) {
          const int shift = FastGrid::wiringShift(t, 0);
          const RipupLevel ends
              = std::max(FastGrid::field(tl.words[k - j], shift),
                         FastGrid::field(tl.words[k + 1 - j], shift));
          if (tl.interior[static_cast<size_t>(t) * edges + (k - j)] <= ends) {
            continue;
          }
          const PlacedShape hull{
              prefHull(z, i, k, t), (*types_)[t].preferred[z].cls, 3};
          bool marked = false;
          for (const GridPiece& p : tl.pieces.pieces) {
            if (sg.level(p.type, p.owner) > ends
                && shapesViolate(sg.classes(),
                                 hull,
                                 PlacedShape{p.rect, p.cls, p.line_end_ends})) {
              marked = true;
              break;
            }
          }
          if (marked) {
            words[k - j] |= uint64_t{1} << FastGrid::kWireEdgeBit;
            break;
          }
        }
      }
      grid_->writeWiring(z, i, j, words.data(), j1 - j + 1, mask);
    }
  }
  if (z + 1 < graph_->numLayers() && grid_->numViaPositions(z) > 0) {
    const int nv = grid_->numViaPositions(z);
    for (int c = 0; c < nv; c += kBlock) {
      const int c1 = std::min(nv - 1, c + kBlock - 1);
      computeVia(z, i0, i1, c, c1, kNoNet, words);
      writeVia(z, i0, i1, c, c1, words);
    }
  }
}

void FastGridBuilder::computeJogBits(const int z,
                                     const int i0,
                                     const int i1,
                                     std::vector<JogBits>& out) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  if (!layer.jogs || np == 0) {
    return;
  }
  thread_local std::vector<RipupLevel> jog;
  for (int p = i0; p <= std::min(i1, layer.numTracks() - 2); p++) {
    JogBits bits{z, p, std::vector<uint8_t>(np, 0)};
    constexpr int kBlock = 256;
    for (int j0 = 0; j0 < np; j0 += kBlock) {
      const int j1 = std::min(np - 1, j0 + kBlock - 1);
      const int n = j1 - j0 + 1;
      jogLevels(z, p, j0, j1, kNoNet, jog);
      for (int j = j0; j <= j1; j++) {
        const uint64_t wa = grid_->wiringWord(z, p, j);
        const uint64_t wb = grid_->wiringWord(z, p + 1, j);
        for (int t = 0; t < fast_; t++) {
          const int shift = FastGrid::wiringShift(t, 1);
          if (jog[static_cast<size_t>(t) * n + (j - j0)] > std::max(
                  FastGrid::field(wa, shift), FastGrid::field(wb, shift))) {
            bits.flags[j] = 1;
            break;
          }
        }
      }
    }
    out.push_back(std::move(bits));
  }
}

void FastGridBuilder::writeJogBits(const std::vector<JogBits>& bits) const
{
  thread_local std::vector<uint64_t> words;
  for (const JogBits& b : bits) {
    words.resize(b.flags.size());
    for (size_t k = 0; k < b.flags.size(); k++) {
      words[k] = b.flags[k] ? uint64_t{1} << FastGrid::kJogEdgeBit : 0;
    }
    grid_->writeWiring(b.z,
                       b.p,
                       0,
                       words.data(),
                       static_cast<int>(words.size()),
                       uint64_t{1} << FastGrid::kJogEdgeBit);
  }
}

void FastGridBuilder::rebuildJogBits(const int z, const int i0, const int i1)
{
  std::vector<JogBits> bits;
  computeJogBits(z, i0, i1, bits);
  writeJogBits(bits);
}

std::vector<std::array<int, 3>> FastGridBuilder::rebuildJobs() const
{
  std::vector<std::array<int, 3>> jobs;
  for (int z = 0; z < graph_->numLayers(); z++) {
    const TrackLayer& l = graph_->layers[z];
    for (int i = 0; i < l.numTracks();) {
      int e = i;
      while (e + 1 < l.numTracks() && l.track_tile.size() == l.tracks.size()
             && l.track_tile[e + 1] == l.track_tile[i]) {
        e++;
      }
      jobs.push_back({z, i, e});
      i = e + 1;
    }
  }
  return jobs;
}

FastGridBuilder::Range FastGridBuilder::wiringRange(
    const int z,
    const Rect& rect,
    const Coord shape_reach) const
{
  const TrackLayer& layer = graph_->layers[z];
  const Rect& box = wiring_model_box_[z];
  const int64_t reach = int64_t{shape_reach} + 1;
  const int64_t x_lo = int64_t{rect.xlo} - box.xhi - reach;
  const int64_t x_hi = int64_t{rect.xhi} - box.xlo + reach;
  const int64_t y_lo = int64_t{rect.ylo} - box.yhi - reach;
  const int64_t y_hi = int64_t{rect.yhi} - box.ylo + reach;
  const auto [i0, i1] = layer.horizontal ? indexRange(layer.tracks, y_lo, y_hi)
                                         : indexRange(layer.tracks, x_lo, x_hi);
  const auto [j0, j1] = layer.horizontal
                            ? indexRange(layer.positions, x_lo, x_hi)
                            : indexRange(layer.positions, y_lo, y_hi);
  Range r;
  r.i0 = i0;
  r.i1 = i1;
  r.j0 = j0;
  r.j1 = j1;
  // Jog pairs and preferred edges straddling the box.
  r.p0 = std::max(0, i0 - 1);
  r.p1 = std::min(i1, layer.numTracks() - 2);
  r.e0 = std::max(0, j0 - 1);
  r.e1 = std::min(j1, layer.numPositions() - 2);
  return r;
}

void FastGridBuilder::viaRange(const int z,
                               const Coord shape_reach,
                               const Rect& rect,
                               const Rect& box,
                               int& i0,
                               int& i1,
                               int& c0,
                               int& c1) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int64_t reach = int64_t{shape_reach} + 1;
  const int64_t x_lo = int64_t{rect.xlo} - box.xhi - reach;
  const int64_t x_hi = int64_t{rect.xhi} - box.xlo + reach;
  const int64_t y_lo = int64_t{rect.ylo} - box.yhi - reach;
  const int64_t y_hi = int64_t{rect.yhi} - box.ylo + reach;
  std::tie(i0, i1) = layer.horizontal ? indexRange(layer.tracks, y_lo, y_hi)
                                      : indexRange(layer.tracks, x_lo, x_hi);
  const auto [j0, j1] = layer.horizontal
                            ? indexRange(layer.positions, x_lo, x_hi)
                            : indexRange(layer.positions, y_lo, y_hi);
  const int nv = grid_->numViaPositions(z);
  c0 = 0;
  c1 = -1;
  if (j0 > j1 || nv == 0) {
    return;
  }
  // Via positions are increasing positions.
  int lo = 0;
  int hi = nv;
  while (lo < hi) {
    const int mid = (lo + hi) / 2;
    if (grid_->viaPosition(z, mid) < j0) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  c0 = lo;
  c1 = c0 - 1;
  while (c1 + 1 < nv && grid_->viaPosition(z, c1 + 1) <= j1) {
    c1++;
  }
}

void FastGridBuilder::insertWiring(const int z,
                                   const int g,
                                   const PlacedShape& s,
                                   const RipupLevel lv)
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  const int nt = layer.numTracks();
  const Range r = wiringRange(z, s.rect, shapeReach(g, s.cls));
  const int tb0 = std::max(0, std::min(r.i0, r.p0));
  const int tb1 = std::min(nt - 1, std::max(r.i1, r.p1 + 1));
  const int jb0 = std::max(0, std::min(r.j0, r.e0));
  const int jb1 = std::min(np - 1, std::max(r.j1, r.e1 + 1));
  if (tb0 > tb1 || jb0 > jb1) {
    return;
  }
  const int n = jb1 - jb0 + 1;
  thread_local std::vector<uint64_t> before;
  thread_local std::vector<uint64_t> after;
  before.resize(static_cast<size_t>(tb1 - tb0 + 1) * n);
  for (int i = tb0; i <= tb1; i++) {
    for (int j = jb0; j <= jb1;) {
      int lo;
      int hi;
      const uint64_t w = grid_->wiringRun(z, i, j, lo, hi);
      for (; j <= std::min(hi, jb1); j++) {
        before[static_cast<size_t>(i - tb0) * n + (j - jb0)] = w;
      }
    }
  }
  after = before;
  auto at = [&](std::vector<uint64_t>& v, int i, int j) -> uint64_t& {
    return v[static_cast<size_t>(i - tb0) * n + (j - jb0)];
  };
  const ShapeClassTable& classes = checker_->grid().classes();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  pointModels(z, models);
  thread_local std::vector<LineSpan> spans;
  // Point levels: max(old, the new shape's level where it violates).
  for (int i = r.i0; i <= r.i1; i++) {
    const Point a = location(z, i, std::clamp(r.j0, 0, np - 1));
    for (const LocatedModel& m : models) {
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, s, spans);
      const int shift = FastGrid::wiringShift(m.group / 4, m.group % 4);
      for (const LineSpan& sp : spans) {
        const auto [ja, jb] = indexRange(layer.positions, sp.lo, sp.hi);
        for (int k = std::max(ja, r.j0); k <= std::min(jb, r.j1); k++) {
          raise(at(after, i, k), shift, lv);
        }
      }
    }
  }
  // Edge bits: with S' = max(S, lv if hit), M' >= M and S <= M where the bit
  // was clear, the bit becomes set exactly if hit and lv > M'; a set bit
  // stays set while M' == M, and is rechecked otherwise.
  auto decide = [&](bool old_bit,
                    const uint64_t wa0,
                    const uint64_t wb0,
                    const uint64_t wa1,
                    const uint64_t wb1,
                    const int kind,
                    auto&& hit,
                    auto&& exact) {
    bool changed = false;
    for (int t = 0; t < fast_; t++) {
      const int shift = FastGrid::wiringShift(t, kind);
      const RipupLevel m0
          = std::max(FastGrid::field(wa0, shift), FastGrid::field(wb0, shift));
      const RipupLevel m1
          = std::max(FastGrid::field(wa1, shift), FastGrid::field(wb1, shift));
      if (lv > m1 && hit(t)) {
        return true;
      }
      changed |= m0 != m1;
    }
    if (!old_bit) {
      return false;
    }
    return changed ? exact() : true;
  };
  for (int i = r.i0; i <= r.i1; i++) {
    for (int e = r.e0; e <= r.e1; e++) {
      const uint64_t bit = uint64_t{1} << FastGrid::kWireEdgeBit;
      const bool set = decide(
          (at(before, i, e) & bit) != 0,
          at(before, i, e),
          at(before, i, e + 1),
          at(after, i, e),
          at(after, i, e + 1),
          0,
          [&](int t) {
            return shapesViolate(
                classes,
                PlacedShape{
                    prefHull(z, i, e, t), (*types_)[t].preferred[z].cls, 3},
                s);
          },
          [&]() {
            const uint64_t wa = at(after, i, e);
            const uint64_t wb = at(after, i, e + 1);
            for (int t = 0; t < fast_; t++) {
              const int shift = FastGrid::wiringShift(t, 0);
              if (sweptLevel(z, i, e, t, kWireEdge, kNoNet) > std::max(
                      FastGrid::field(wa, shift), FastGrid::field(wb, shift))) {
                return true;
              }
            }
            return false;
          });
      at(after, i, e) = set ? at(after, i, e) | bit : at(after, i, e) & ~bit;
    }
  }
  if (layer.jogs) {
    for (int p = r.p0; p <= r.p1; p++) {
      const Point a = location(z, p, std::clamp(r.j0, 0, np - 1));
      thread_local std::vector<std::vector<LineSpan>> hits;
      hits.assign(fast_, {});
      for (int t = 0; t < fast_; t++) {
        if ((*types_)[t].non_preferred[z].valid) {
          const LocatedModel m = jogHull(z, p, t);
          appendViolationSpans(
              classes, m.rect, m.cls, 3, a, layer.horizontal, s, hits[t]);
        }
      }
      for (int j = r.j0; j <= r.j1; j++) {
        const uint64_t bit = uint64_t{1} << FastGrid::kJogEdgeBit;
        const Coord c = layer.positions[j];
        const bool set
            = decide((at(before, p, j) & bit) != 0,
                     at(before, p, j),
                     at(before, p + 1, j),
                     at(after, p, j),
                     at(after, p + 1, j),
                     1,
                     [&](int t) {
                       for (const LineSpan& sp : hits[t]) {
                         if (sp.lo <= c && c <= sp.hi) {
                           return true;
                         }
                       }
                       return false;
                     },
                     [&]() {
                       const uint64_t wa = at(after, p, j);
                       const uint64_t wb = at(after, p + 1, j);
                       for (int t = 0; t < fast_; t++) {
                         const int shift = FastGrid::wiringShift(t, 1);
                         if (sweptLevel(z, p, j, t, kJogEdge, kNoNet)
                             > std::max(FastGrid::field(wa, shift),
                                        FastGrid::field(wb, shift))) {
                           return true;
                         }
                       }
                       return false;
                     });
        at(after, p, j) = set ? at(after, p, j) | bit : at(after, p, j) & ~bit;
      }
    }
  }
  for (int i = tb0; i <= tb1; i++) {
    const size_t off = static_cast<size_t>(i - tb0) * n;
    if (!std::equal(before.begin() + off,
                    before.begin() + off + n,
                    after.begin() + off)) {
      grid_->writeWiring(z, i, jb0, &after[off], n, ~uint64_t{0});
    }
  }
}

void FastGridBuilder::insertVia(const int z,
                                const int g,
                                const PlacedShape& s,
                                const RipupLevel lv,
                                const bool projection)
{
  // Via layer z data: cut models live on layer g = 2z + 1, projection
  // models of via layer z on layer 2z + 3.
  int i0, i1, c0, c1;
  viaRange(z,
           shapeReach(g, s.cls),
           s.rect,
           projection ? projection_model_box_[z] : cut_model_box_[z],
           i0,
           i1,
           c0,
           c1);
  if (i0 > i1 || c0 > c1) {
    return;
  }
  const TrackLayer& layer = graph_->layers[z];
  const ShapeClassTable& classes = checker_->grid().classes();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  viaModels(z, models);
  const int n = c1 - c0 + 1;
  thread_local std::vector<uint64_t> words;
  thread_local std::vector<LineSpan> spans;
  thread_local std::vector<Coord> coords;
  coords.resize(n);
  for (int c = c0; c <= c1; c++) {
    coords[c - c0] = layer.positions[grid_->viaPosition(z, c)];
  }
  for (int i = i0; i <= i1; i++) {
    words.resize(n);
    for (int c = c0; c <= c1; c++) {
      words[c - c0] = grid_->viaWord(z, i, c);
    }
    bool changed = false;
    const Point a = location(z, i, grid_->viaPosition(z, c0));
    for (const LocatedModel& m : models) {
      if (m.layer != g) {
        continue;
      }
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, s, spans);
      const int shift = FastGrid::viaShift(m.group / 2, m.group % 2);
      for (const LineSpan& sp : spans) {
        const auto [ca, cb] = indexRange(coords, sp.lo, sp.hi);
        for (int k = std::max(ca, 0); k <= std::min(cb, n - 1); k++) {
          const uint64_t old = words[k];
          raise(words[k], shift, lv);
          changed |= old != words[k];
        }
      }
    }
    if (changed) {
      grid_->writeVia(z, i, c0, words.data(), n, ~uint64_t{0});
    }
  }
}

void FastGridBuilder::shapeInserted(const int grid_layer,
                                    const PlacedShape& shape,
                                    const RipupLevel level)
{
  if (grid_layer % 2 == 0) {
    const int z = grid_layer / 2;
    if (z < graph_->numLayers()) {
      insertWiring(z, grid_layer, shape, level);
    }
    return;
  }
  const int z = (grid_layer - 1) / 2;
  if (z + 1 < graph_->numLayers()) {
    insertVia(z, grid_layer, shape, level, false);
  }
  if (z >= 1 && has_projection_[z - 1]) {
    insertVia(z - 1, grid_layer, shape, level, true);
  }
}

void FastGridBuilder::wiringCandidates(const int z,
                                       const int g,
                                       const PlacedShape& s,
                                       const RipupLevel lv,
                                       Candidates& out) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  if (np == 0) {
    return;
  }
  // The range's first position can lie beyond the track's last one; the
  // spans are absolute, so any position of the track is a reference.
  const Range r = wiringRange(z, s.rect, shapeReach(g, s.cls));
  const ShapeClassTable& classes = checker_->grid().classes();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  pointModels(z, models);
  thread_local std::vector<LineSpan> spans;
  // Point levels equal to the shape's level where it violates.
  for (int i = r.i0; i <= r.i1; i++) {
    const Point a = location(z, i, std::clamp(r.j0, 0, np - 1));
    for (const LocatedModel& m : models) {
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, s, spans);
      const int shift = FastGrid::wiringShift(m.group / 4, m.group % 4);
      for (const LineSpan& sp : spans) {
        const auto [ja, jb] = indexRange(layer.positions, sp.lo, sp.hi);
        for (int k = std::max(ja, r.j0); k <= std::min(jb, r.j1); k++) {
          if (FastGrid::field(grid_->wiringWord(z, i, k), shift) == lv) {
            out.add(i, k);
          }
        }
      }
    }
    // Marked preferred edges whose swept wire the shape violates.
    for (int e = r.e0; e <= r.e1; e++) {
      if (!grid_->edgeQuery(z, i, e, kWireEdge)) {
        continue;
      }
      for (int t = 0; t < fast_; t++) {
        if (shapesViolate(
                classes,
                PlacedShape{
                    prefHull(z, i, e, t), (*types_)[t].preferred[z].cls, 3},
                s)) {
          out.add(i, e);
          break;
        }
      }
    }
  }
  if (!layer.jogs) {
    return;
  }
  for (int p = r.p0; p <= r.p1; p++) {
    const Point a = location(z, p, std::clamp(r.j0, 0, np - 1));
    for (int t = 0; t < fast_; t++) {
      if (!(*types_)[t].non_preferred[z].valid) {
        continue;
      }
      const LocatedModel m = jogHull(z, p, t);
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, s, spans);
      for (const LineSpan& sp : spans) {
        const auto [ja, jb] = indexRange(layer.positions, sp.lo, sp.hi);
        for (int k = std::max(ja, r.j0); k <= std::min(jb, r.j1); k++) {
          if (grid_->edgeQuery(z, p, k, kJogEdge)) {
            out.add(p, k);
          }
        }
      }
    }
  }
}

void FastGridBuilder::viaCandidates(const int z,
                                    const int g,
                                    const PlacedShape& s,
                                    const RipupLevel lv,
                                    const bool projection,
                                    Candidates& out) const
{
  int i0, i1, c0, c1;
  viaRange(z,
           shapeReach(g, s.cls),
           s.rect,
           projection ? projection_model_box_[z] : cut_model_box_[z],
           i0,
           i1,
           c0,
           c1);
  if (i0 > i1 || c0 > c1) {
    return;
  }
  const TrackLayer& layer = graph_->layers[z];
  const ShapeClassTable& classes = checker_->grid().classes();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  viaModels(z, models);
  thread_local std::vector<LineSpan> spans;
  thread_local std::vector<Coord> coords;
  const int n = c1 - c0 + 1;
  coords.resize(n);
  for (int c = c0; c <= c1; c++) {
    coords[c - c0] = layer.positions[grid_->viaPosition(z, c)];
  }
  for (int i = i0; i <= i1; i++) {
    const Point a = location(z, i, grid_->viaPosition(z, c0));
    for (const LocatedModel& m : models) {
      if (m.layer != g) {
        continue;
      }
      spans.clear();
      appendViolationSpans(
          classes, m.rect, m.cls, 3, a, layer.horizontal, s, spans);
      const int shift = FastGrid::viaShift(m.group / 2, m.group % 2);
      for (const LineSpan& sp : spans) {
        const auto [ca, cb] = indexRange(coords, sp.lo, sp.hi);
        for (int k = std::max(ca, 0); k <= std::min(cb, n - 1); k++) {
          if (FastGrid::field(grid_->viaWord(z, i, c0 + k), shift) == lv) {
            out.add(i, c0 + k);
          }
        }
      }
    }
  }
}

namespace {

// A run of candidates on one track (gaps of at most kSegmentGap positions)
// with one position of margin on each side: the edges and jog pairs at a
// changed position.
constexpr int kSegmentGap = 16;

struct Segment
{
  int i = 0;
  int lo = 0;
  int hi = 0;
  size_t first = 0;  // candidates [first, last] of FastGridBuilder::Candidates
  size_t last = 0;
  std::vector<uint64_t> words;  // level fields and wire edge bit, lo .. hi
};

// Swept jog hull levels of pair (p, p + 1) at position j, per wire type.
struct JogSwept
{
  int p = 0;
  int j = 0;
  std::array<RipupLevel, FastGrid::kMaxWireTypes> swept{};
};

}  // namespace

void FastGridBuilder::recomputeCandidates(
    const int z,
    Candidates& cand,
    const int32_t ignored,
    std::vector<std::tuple<int, int, uint64_t>>& out) const
{
  const TrackLayer& layer = graph_->layers[z];
  const int np = layer.numPositions();
  const int nt = layer.numTracks();
  std::ranges::sort(cand.at);
  cand.at.erase(std::ranges::unique(cand.at).begin(), cand.at.end());
  // Scratch of the calling thread; group bodies on other threads write only
  // their own segments and jog lists.
  thread_local std::vector<Segment> segments;
  size_t num_segments = 0;
  for (size_t k = 0; k < cand.at.size();) {
    size_t e = k;
    while (e + 1 < cand.at.size() && cand.at[e + 1].first == cand.at[k].first
           && cand.at[e + 1].second - cand.at[e].second <= kSegmentGap) {
      e++;
    }
    if (num_segments == segments.size()) {
      segments.emplace_back();
    }
    Segment& seg = segments[num_segments++];
    seg.i = cand.at[k].first;
    seg.lo = std::max(0, cand.at[k].second - 1);
    seg.hi = std::min(np - 1, cand.at[e].second + 1);
    seg.first = k;
    seg.last = e;
    k = e + 1;
  }
  const std::span<Segment> segs(segments.data(), num_segments);
  // Groups of segments per global routing tile (of the segment's first
  // position). Each group is recomputed from its own shape-grid window;
  // the groups only read, so they run in parallel, and the results are
  // combined in a fixed order.
  // Thread-local scratch is bound to references: lambda bodies on other
  // threads must see the calling thread's objects.
  thread_local std::vector<std::pair<int64_t, int>> keyed_scratch;
  std::vector<std::pair<int64_t, int>>& keyed = keyed_scratch;
  keyed.clear();
  for (size_t k = 0; k < segs.size(); k++) {
    const Segment& seg = segs[k];
    const int64_t key = int64_t{layer.track_tile[seg.i]} * (int64_t{1} << 32)
                        + layer.pos_tile[seg.lo];
    keyed.emplace_back(key, static_cast<int>(k));
  }
  std::ranges::sort(keyed);
  thread_local std::vector<std::pair<size_t, size_t>> groups_scratch;
  std::vector<std::pair<size_t, size_t>>& groups = groups_scratch;  // of keyed
  groups.clear();
  for (size_t k = 0; k < keyed.size();) {
    size_t e = k;
    while (e + 1 < keyed.size() && keyed[e + 1].first == keyed[k].first) {
      e++;
    }
    groups.emplace_back(k, e + 1);
    k = e + 1;
  }
  thread_local std::vector<std::vector<JogSwept>> group_jogs_scratch;
  std::vector<std::vector<JogSwept>>& group_jogs = group_jogs_scratch;
  if (group_jogs.size() < groups.size()) {
    group_jogs.resize(groups.size());
  }
  for (size_t k = 0; k < groups.size(); k++) {
    group_jogs[k].clear();
  }
  thread_local std::vector<LocatedModel> models_scratch;
  std::vector<LocatedModel>& models = models_scratch;
  models.clear();
  pointModels(z, models);
  const ShapeGrid& sg = checker_->grid();
  const ShapeClassTable& classes = sg.classes();
  const int g = wiringGridLayer(z);
  const Coord reach = modelReach(g);
  const bool h = layer.horizontal;
  const Rect& box = wiring_model_box_[z];
  constexpr uint64_t kWireBit = uint64_t{1} << FastGrid::kWireEdgeBit;
  auto recompute_group = [&](const int gi) {
    const auto [g0, g1] = groups[gi];
    // One window for the group's tracks, including the neighbouring tracks
    // of the jog pairs; collect() adds the wide pieces beyond it.
    Rect window;
    bool first = true;
    for (size_t k = g0; k < g1; k++) {
      const Segment& seg = segs[keyed[k].second];
      for (const int i : {seg.i - 1, seg.i, seg.i + 1}) {
        if (i < 0 || i >= nt) {
          continue;
        }
        const Rect r = windowOf(
            location(z, i, seg.lo), location(z, i, seg.hi), box, reach);
        window = first ? r : window.hull(r);
        first = false;
      }
    }
    thread_local GridWindow pieces;
    sg.collect(g, window, pieces, /*need_known_rows=*/false);
    // Interaction distance of the models with a piece.
    auto piece_reach = [&](const GridPiece& p) {
      return std::max(reach, classes.reachOf(p.cls));
    };
    auto cross_meets = [&](const GridPiece& p, Coord lo, Coord hi) {
      const Coord p_lo = h ? p.rect.ylo : p.rect.xlo;
      const Coord p_hi = h ? p.rect.yhi : p.rect.xhi;
      const Coord d = piece_reach(p);
      return p_hi > lo - d && p_lo < hi + d;
    };
    auto skip = [&](const GridPiece& p) {
      return p.owner == ignored && p.owner != kNoNet && isOwned(p.type);
    };
    thread_local std::vector<LineSpan> spans;
    thread_local std::vector<uint32_t> near;
    thread_local std::vector<RipupLevel> interior;
    for (size_t k = g0; k < g1; k++) {
      Segment& seg = segs[keyed[k].second];
      const int n = seg.hi - seg.lo + 1;
      seg.words.assign(n, 0);
      interior.assign(static_cast<size_t>(fast_) * std::max(0, n - 1), 0);
      const Coord c = layer.tracks[seg.i];
      const Coord c_lo = c + (h ? box.ylo : box.xlo);
      const Coord c_hi = c + (h ? box.yhi : box.xhi);
      const Point a = location(z, seg.i, seg.lo);
      const Coord along_lo = layer.positions[seg.lo];
      const Coord along_hi = layer.positions[seg.hi];
      near.clear();
      for (const GridPiece& p : pieces.pieces) {
        const Coord pa_lo = h ? p.rect.xlo : p.rect.ylo;
        const Coord pa_hi = h ? p.rect.xhi : p.rect.yhi;
        if (skip(p) || !cross_meets(p, c_lo, c_hi)
            || pa_lo >= along_hi + (h ? box.xhi : box.yhi) + piece_reach(p)
            || pa_hi <= along_lo + (h ? box.xlo : box.ylo) - piece_reach(p)) {
          continue;
        }
        near.push_back(static_cast<uint32_t>(&p - pieces.pieces.data()));
      }
      for (const uint32_t pi : near) {
        const GridPiece& p = pieces.pieces[pi];
        const RipupLevel lv = sg.level(p.type, p.owner);
        const PlacedShape ps{p.rect, p.cls, p.line_end_ends};
        for (const LocatedModel& m : models) {
          if (farApart(classes,
                       m,
                       p,
                       h,
                       c + (h ? m.rect.ylo : m.rect.xlo),
                       c + (h ? m.rect.yhi : m.rect.xhi),
                       along_lo + (h ? m.rect.xlo : m.rect.ylo),
                       along_hi + (h ? m.rect.xhi : m.rect.yhi))) {
            continue;
          }
          spans.clear();
          appendViolationSpans(classes, m.rect, m.cls, 3, a, h, ps, spans);
          const int shift = FastGrid::wiringShift(m.group / 4, m.group % 4);
          for (const LineSpan& sp : spans) {
            const auto [ja, jb] = indexRange(layer.positions, sp.lo, sp.hi);
            for (int q = std::max(ja, seg.lo); q <= std::min(jb, seg.hi); q++) {
              raise(seg.words[q - seg.lo], shift, lv);
            }
            if (m.group % 4 == 0 && n > 1) {
              RipupLevel* in
                  = &interior[static_cast<size_t>(m.group / 4) * (n - 1)];
              for (int e = std::max(seg.lo, ja - 1);
                   e <= std::min(seg.hi - 1, jb);
                   e++) {
                in[e - seg.lo] = std::max(in[e - seg.lo], lv);
              }
            }
          }
        }
      }
      // Preferred bits of the edges with a changed endpoint; the edge
      // beyond the segment keeps its stored bit.
      for (int j = seg.lo; j <= seg.hi; j++) {
        bool wire_bit;
        if (j < seg.hi) {
          wire_bit = false;
          for (int ty = 0; ty < fast_ && !wire_bit; ty++) {
            const int shift = FastGrid::wiringShift(ty, 0);
            const RipupLevel ends
                = std::max(FastGrid::field(seg.words[j - seg.lo], shift),
                           FastGrid::field(seg.words[j + 1 - seg.lo], shift));
            if (interior[static_cast<size_t>(ty) * (n - 1) + (j - seg.lo)]
                <= ends) {
              continue;
            }
            const PlacedShape hull{
                prefHull(z, seg.i, j, ty), (*types_)[ty].preferred[z].cls, 3};
            for (const uint32_t pi : near) {
              const GridPiece& p = pieces.pieces[pi];
              if (sg.level(p.type, p.owner) > ends
                  && shapesViolate(
                      classes,
                      hull,
                      PlacedShape{p.rect, p.cls, p.line_end_ends})) {
                wire_bit = true;
                break;
              }
            }
          }
        } else {
          wire_bit = (grid_->wiringWord(z, seg.i, j) & kWireBit) != 0;
        }
        if (wire_bit) {
          seg.words[j - seg.lo] |= kWireBit;
        }
      }
    }
    // Swept jog hulls of the pairs below and above the group's candidates.
    if (!layer.jogs) {
      return;
    }
    thread_local std::vector<std::pair<int, int>> jog;
    jog.clear();
    for (size_t k = g0; k < g1; k++) {
      const Segment& seg = segs[keyed[k].second];
      for (size_t q = seg.first; q <= seg.last; q++) {
        const auto [i, j] = cand.at[q];
        if (i + 1 < nt) {
          jog.emplace_back(i, j);
        }
        if (i >= 1) {
          jog.emplace_back(i - 1, j);
        }
      }
    }
    std::ranges::sort(jog);
    jog.erase(std::ranges::unique(jog).begin(), jog.end());
    std::vector<JogSwept>& result = group_jogs[gi];
    for (size_t k = 0; k < jog.size();) {
      const int p = jog[k].first;
      size_t e = k;
      while (e + 1 < jog.size() && jog[e + 1].first == p) {
        e++;
      }
      const size_t base = result.size();
      for (size_t q = k; q <= e; q++) {
        result.push_back({p, jog[q].second, {}});
      }
      const int m = static_cast<int>(e - k + 1);
      const Coord c = layer.tracks[p];
      const Coord c2 = layer.tracks[p + 1];
      const Point a = location(z, p, jog[k].second);
      thread_local std::vector<std::pair<int, LocatedModel>> hulls;
      hulls.clear();
      for (int t = 0; t < fast_; t++) {
        if ((*types_)[t].non_preferred[z].valid) {
          hulls.emplace_back(t, jogHull(z, p, t));
        }
      }
      for (const GridPiece& piece : pieces.pieces) {
        if (skip(piece)
            || !cross_meets(piece,
                            c + (h ? box.ylo : box.xlo),
                            c2 + (h ? box.yhi : box.xhi))) {
          continue;
        }
        const RipupLevel lv = sg.level(piece.type, piece.owner);
        const PlacedShape ps{piece.rect, piece.cls, piece.line_end_ends};
        for (const auto& [t, hull] : hulls) {
          if (farApart(classes,
                       hull,
                       piece,
                       h,
                       c + (h ? hull.rect.ylo : hull.rect.xlo),
                       c + (h ? hull.rect.yhi : hull.rect.xhi),
                       layer.positions[jog[k].second]
                           + (h ? hull.rect.xlo : hull.rect.ylo),
                       layer.positions[jog[e].second]
                           + (h ? hull.rect.xhi : hull.rect.yhi))) {
            continue;
          }
          spans.clear();
          appendViolationSpans(
              classes, hull.rect, hull.cls, 3, a, h, ps, spans);
          for (const LineSpan& sp : spans) {
            for (int q = 0; q < m; q++) {
              const Coord x = layer.positions[jog[k + q].second];
              if (sp.lo <= x && x <= sp.hi) {
                RipupLevel& s = result[base + q].swept[t];
                s = std::max(s, lv);
              }
            }
          }
        }
      }
      k = e + 1;
    }
  };
  const int num_groups = static_cast<int>(groups.size());
  if (parallel_for_ && num_groups >= 2
      && cand.at.size() >= parallel_min_candidates_) {
    parallel_for_(num_groups, recompute_group);
  } else {
    for (int gi = 0; gi < num_groups; gi++) {
      recompute_group(gi);
    }
  }
  // Combine in a fixed order: segments are sorted by (track, position).
  auto find_segment = [&](int i, int j) -> const Segment* {
    const auto it = std::ranges::upper_bound(
        segs, std::make_pair(i, j), {}, [](const Segment& s) {
          return std::make_pair(s.i, s.lo);
        });
    if (it == segs.begin()) {
      return nullptr;
    }
    const Segment& s = *std::prev(it);
    return s.i == i && j >= s.lo && j <= s.hi ? &s : nullptr;
  };
  auto levels_at = [&](int i, int j) -> uint64_t {
    const Segment* s = find_segment(i, j);
    if (s != nullptr) {
      return s->words[j - s->lo] & ~FastGrid::kEdgeBits;
    }
    return grid_->wiringWord(z, i, j) & ~FastGrid::kEdgeBits;
  };
  constexpr uint64_t kJogBit = uint64_t{1} << FastGrid::kJogEdgeBit;
  thread_local std::vector<JogSwept> jogs;
  jogs.clear();
  for (size_t k = 0; k < groups.size(); k++) {
    jogs.insert(jogs.end(), group_jogs[k].begin(), group_jogs[k].end());
  }
  std::ranges::sort(
      jogs, {}, [](const JogSwept& x) { return std::make_pair(x.p, x.j); });
  thread_local std::vector<std::pair<std::pair<int, int>, bool>> jog_bits;
  jog_bits.clear();
  for (size_t k = 0; k < jogs.size();) {
    // A pair near two groups was swept by both, from windows that each
    // hold every piece the hull can violate: equal levels.
    JogSwept merged = jogs[k];
    size_t e = k;
    while (e + 1 < jogs.size() && jogs[e + 1].p == merged.p
           && jogs[e + 1].j == merged.j) {
      e++;
      for (int t = 0; t < fast_; t++) {
        merged.swept[t] = std::max(merged.swept[t], jogs[e].swept[t]);
      }
    }
    const uint64_t wa = levels_at(merged.p, merged.j);
    const uint64_t wb = levels_at(merged.p + 1, merged.j);
    bool bit = false;
    for (int t = 0; t < fast_ && !bit; t++) {
      const int shift = FastGrid::wiringShift(t, 1);
      bit = merged.swept[t]
            > std::max(FastGrid::field(wa, shift), FastGrid::field(wb, shift));
    }
    jog_bits.push_back({{merged.p, merged.j}, bit});
    k = e + 1;
  }
  auto jog_bit = [&](int p, int j, bool stored) {
    const auto it = std::ranges::lower_bound(
        jog_bits, std::make_pair(p, j), {}, [](const auto& x) {
          return x.first;
        });
    return it != jog_bits.end() && it->first == std::make_pair(p, j)
               ? it->second
               : stored;
  };
  // Words of the segments: levels, preferred bits, jog bits.
  for (const Segment& seg : segs) {
    for (int j = seg.lo; j <= seg.hi; j++) {
      uint64_t w = seg.words[j - seg.lo];
      const uint64_t stored = grid_->wiringWord(z, seg.i, j);
      if (jog_bit(seg.i, j, (stored & kJogBit) != 0)) {
        w |= kJogBit;
      }
      out.emplace_back(seg.i, j, w);
    }
  }
  // Jog bits of positions outside the segments.
  for (const auto& [pj, bit] : jog_bits) {
    const auto [p, j] = pj;
    if (find_segment(p, j) != nullptr) {
      continue;
    }
    const uint64_t stored = grid_->wiringWord(z, p, j);
    out.emplace_back(p, j, bit ? stored | kJogBit : stored & ~kJogBit);
  }
}

void FastGridBuilder::shapeRemoved(const int grid_layer,
                                   const PlacedShape& shape,
                                   const RipupLevel level)
{
  thread_local std::vector<uint64_t> words;
  if (grid_layer % 2 == 0) {
    const int z = grid_layer / 2;
    if (z >= graph_->numLayers()) {
      return;
    }
    Candidates c;
    wiringCandidates(z, grid_layer, shape, level, c);
    if (c.empty()) {
      return;
    }
    thread_local std::vector<std::tuple<int, int, uint64_t>> changed;
    changed.clear();
    recomputeCandidates(z, c, kNoNet, changed);
    writeChanged(z, changed);
    return;
  }
  const int z = (grid_layer - 1) / 2;
  for (const bool projection : {false, true}) {
    const int vz = projection ? z - 1 : z;
    if (vz < 0 || vz + 1 >= graph_->numLayers()
        || (projection && !has_projection_[vz])) {
      continue;
    }
    Candidates c;
    viaCandidates(vz, grid_layer, shape, level, projection, c);
    if (!c.empty()) {
      computeVia(vz, c.i0, c.i1, c.j0, c.j1, kNoNet, words);
      writeVia(vz, c.i0, c.i1, c.j0, c.j1, words);
    }
  }
}

void FastGridBuilder::writeChanged(
    const int z,
    std::vector<std::tuple<int, int, uint64_t>>& changed) const
{
  // Runs of consecutive positions per track.
  thread_local std::vector<uint64_t> words;
  std::ranges::sort(changed);
  for (size_t k = 0; k < changed.size();) {
    size_t e = k;
    words.assign(1, std::get<2>(changed[k]));
    while (e + 1 < changed.size()
           && std::get<0>(changed[e + 1]) == std::get<0>(changed[k])
           && std::get<1>(changed[e + 1]) == std::get<1>(changed[e]) + 1) {
      e++;
      words.push_back(std::get<2>(changed[e]));
    }
    grid_->writeWiring(z,
                       std::get<0>(changed[k]),
                       std::get<1>(changed[k]),
                       words.data(),
                       static_cast<int>(words.size()),
                       ~uint64_t{0});
    k = e + 1;
  }
}

void FastGridBuilder::shapeRemoved(const int grid_layer,
                                   const PlacedShape& shape,
                                   const RipupLevel level,
                                   PendingRemovals& pending)
{
  if (grid_layer % 2 == 1) {
    shapeRemoved(grid_layer, shape, level);
    return;
  }
  const int z = grid_layer / 2;
  if (z >= graph_->numLayers()) {
    return;
  }
  if (pending.wiring.size() < static_cast<size_t>(graph_->numLayers())) {
    pending.wiring.resize(graph_->numLayers());
  }
  // Stored levels are unchanged until flush(), so the candidates of every
  // removed shape are found against the levels before the group.
  wiringCandidates(z, grid_layer, shape, level, pending.wiring[z]);
}

void FastGridBuilder::flush(PendingRemovals& pending)
{
  thread_local std::vector<std::tuple<int, int, uint64_t>> changed;
  for (size_t z = 0; z < pending.wiring.size(); z++) {
    if (pending.wiring[z].empty()) {
      continue;
    }
    changed.clear();
    recomputeCandidates(
        static_cast<int>(z), pending.wiring[z], kNoNet, changed);
    writeChanged(static_cast<int>(z), changed);
    pending.wiring[z] = Candidates{};
  }
}

void FastGridBuilder::shapeChanged(const int grid_layer, const Rect& rect)
{
  thread_local std::vector<uint64_t> words;
  if (grid_layer % 2 == 0) {
    const int z = grid_layer / 2;
    if (z >= graph_->numLayers()) {
      return;
    }
    const Range r = wiringRange(
        z, rect, checker_->grid().classes().classReach(grid_layer));
    const int nt = graph_->layers[z].numTracks();
    const int np = graph_->layers[z].numPositions();
    const int i0 = std::max(0, std::min(r.i0, r.p0));
    const int i1 = std::min(nt - 1, std::max(r.i1, r.p1));
    const int j0 = std::max(0, std::min(r.j0, r.e0));
    const int j1 = std::min(np - 1, std::max(r.j1, r.e1));
    if (i0 <= i1 && j0 <= j1) {
      computeWiring(z, i0, i1, j0, j1, kNoNet, words);
      writeWiring(z, i0, i1, j0, j1, words, ~uint64_t{0});
    }
    return;
  }
  const int z = (grid_layer - 1) / 2;
  for (const bool projection : {false, true}) {
    const int vz = projection ? z - 1 : z;
    if (vz < 0 || vz + 1 >= graph_->numLayers()
        || (projection && !has_projection_[vz])) {
      continue;
    }
    int i0, i1, c0, c1;
    viaRange(vz,
             checker_->grid().classes().classReach(grid_layer),
             rect,
             projection ? projection_model_box_[vz] : cut_model_box_[vz],
             i0,
             i1,
             c0,
             c1);
    if (i0 <= i1 && c0 <= c1) {
      computeVia(vz, i0, i1, c0, c1, kNoNet, words);
      writeVia(vz, i0, i1, c0, c1, words);
    }
  }
}

void FastGridBuilder::buildOverlay(const int32_t owner,
                                   const std::vector<OwnShape>& shapes,
                                   FastGridOverlay& overlay) const
{
  overlay.clear();
  overlay.owner = owner;
  // Positions that can change when the owner's shapes are removed, as for
  // a removal, recomputed exactly with the owner's shapes ignored.
  const int num_layers = graph_->numLayers();
  overlay.ensureLayers(num_layers);
  thread_local std::vector<uint64_t> words;
  thread_local std::vector<Candidates> per_layer;
  if (static_cast<int>(per_layer.size()) != num_layers) {
    per_layer.resize(num_layers);
  }
  for (Candidates& c : per_layer) {
    c.clear();
  }
  thread_local std::vector<std::vector<std::tuple<int, int, uint64_t>>>
      via_entries;
  if (static_cast<int>(via_entries.size()) != num_layers) {
    via_entries.resize(num_layers);
  }
  for (auto& entries : via_entries) {
    entries.clear();
  }
  thread_local Candidates via_cand;
  for (const OwnShape& own : shapes) {
    const int g = own.grid_layer;
    if (g % 2 == 0) {
      const int z = g / 2;
      if (z >= num_layers) {
        continue;
      }
      wiringCandidates(z, g, own.shape, own.level, per_layer[z]);
      continue;
    }
    const int z = (g - 1) / 2;
    for (const bool projection : {false, true}) {
      const int vz = projection ? z - 1 : z;
      if (vz < 0 || vz + 1 >= num_layers
          || (projection && !has_projection_[vz])) {
        continue;
      }
      via_cand.clear();
      viaCandidates(vz, g, own.shape, own.level, projection, via_cand);
      if (via_cand.empty()) {
        continue;
      }
      computeVia(
          vz, via_cand.i0, via_cand.i1, via_cand.j0, via_cand.j1, owner, words);
      const int n = via_cand.j1 - via_cand.j0 + 1;
      auto& entries = via_entries[vz];
      for (int i = via_cand.i0; i <= via_cand.i1; i++) {
        const size_t base = static_cast<size_t>(i - via_cand.i0) * n;
        for (int k = via_cand.j0; k <= via_cand.j1; k++) {
          entries.emplace_back(i, k, words[base + (k - via_cand.j0)]);
        }
      }
    }
  }
  auto emit_runs = [](std::vector<std::tuple<int, int, uint64_t>>& entries,
                      FastGridOverlay::LayerData& out) {
    if (entries.empty()) {
      return;
    }
    std::ranges::sort(entries, [](const auto& a, const auto& b) {
      return std::tie(std::get<0>(a), std::get<1>(a))
             < std::tie(std::get<0>(b), std::get<1>(b));
    });
    size_t k = 0;
    const size_t n = entries.size();
    while (k < n) {
      const int track = std::get<0>(entries[k]);
      const uint32_t begin = static_cast<uint32_t>(out.runs.size());
      while (k < n && std::get<0>(entries[k]) == track) {
        const int j = std::get<1>(entries[k]);
        uint64_t w = std::get<2>(entries[k]);
        while (k + 1 < n && std::get<0>(entries[k + 1]) == track
               && std::get<1>(entries[k + 1]) == j) {
          k++;
          w = std::get<2>(entries[k]);
        }
        if (out.runs.size() > begin && out.runs.back().hi + 1 == j
            && out.runs.back().word == w) {
          out.runs.back().hi = j;
        } else {
          out.runs.push_back({j, j, w});
        }
        k++;
      }
      const uint32_t end = static_cast<uint32_t>(out.runs.size());
      out.tracks.push_back({track, begin, end});
      if (track < out.min_track) {
        out.min_track = track;
      }
      if (track > out.max_track) {
        out.max_track = track;
      }
    }
  };
  // All candidates of a layer in one recomputation.
  thread_local std::vector<std::tuple<int, int, uint64_t>> changed;
  for (int z = 0; z < num_layers; z++) {
    if (!per_layer[z].empty()) {
      changed.clear();
      recomputeCandidates(z, per_layer[z], owner, changed);
      emit_runs(changed, overlay.wiring[z]);
    }
    if (!via_entries[z].empty()) {
      emit_runs(via_entries[z], overlay.via[z]);
    }
  }
}

RipupLevel FastGridBuilder::vertexLevel(const int z,
                                        const int i,
                                        const int j,
                                        const int wire_type,
                                        const Kind kind,
                                        const int32_t ignored_owner) const
{
  return exactLevel(z, i, j, wire_type, kind, ignored_owner);
}

RipupLevel FastGridBuilder::edgeLevel(const int z,
                                      const int i,
                                      const int j,
                                      const int wire_type,
                                      const Kind kind,
                                      const int32_t ignored_owner) const
{
  return exactLevel(z, i, j, wire_type, kind, ignored_owner);
}

RipupLevel FastGridBuilder::exactLevel(const int z,
                                       const int i,
                                       const int j,
                                       const int wire_type,
                                       const Kind kind,
                                       const int32_t ignored_owner) const
{
  const WireType& w = (*types_)[wire_type];
  const int num_z = graph_->numLayers();
  thread_local std::vector<LocatedModel> models;
  models.clear();
  auto add = [&](int layer, const WireModel& m) {
    if (m.valid) {
      models.push_back({layer, m.rect, m.cls, 3, 0});
    }
  };
  switch (kind) {
    case kWire:
      add(wiringGridLayer(z), w.preferred[z]);
      break;
    case kJog:
      add(wiringGridLayer(z), w.non_preferred[z]);
      break;
    case kViaUpPad:
      if (z + 1 < num_z && w.via[z].valid) {
        add(wiringGridLayer(z), w.via[z].bottom);
      }
      break;
    case kViaDownPad:
      if (z > 0 && w.via[z - 1].valid) {
        add(wiringGridLayer(z), w.via[z - 1].top);
      }
      break;
    case kCutUp:
      if (z + 1 < num_z && w.via[z].valid) {
        add(viaGridLayer(z), w.via[z].cut);
        add(viaGridLayer(z + 1), w.via[z].projection);
      }
      break;
    default: {
      // Edge kinds: both endpoints and the swept wire.
      const bool along = kind == kWireEdge;
      const Kind vertex_kind = along ? kWire : kJog;
      return std::max(
          {exactLevel(z, i, j, wire_type, vertex_kind, ignored_owner),
           along
               ? exactLevel(z, i, j + 1, wire_type, vertex_kind, ignored_owner)
               : exactLevel(z, i + 1, j, wire_type, vertex_kind, ignored_owner),
           sweptLevel(z, i, j, wire_type, kind, ignored_owner)});
    }
  }
  if (models.empty()) {
    return kNotRemovable;
  }
  CheckOptions opts;
  opts.intervals = false;
  opts.ignored_owner = ignored_owner;
  CheckResult res;
  checker_->check(location(z, i, j), models, opts, res);
  return res.levels[0];
}

RipupLevel FastGridBuilder::sweptLevel(const int z,
                                       const int i,
                                       const int j,
                                       const int wire_type,
                                       const Kind kind,
                                       const int32_t ignored_owner) const
{
  const TrackLayer& layer = graph_->layers[z];
  const bool along = kind == kWireEdge;
  const WireModel& m = along ? (*types_)[wire_type].preferred[z]
                             : (*types_)[wire_type].non_preferred[z];
  if (!m.valid) {
    return kNotRemovable;
  }
  const Coord d = along ? layer.positions[j + 1] - layer.positions[j]
                        : layer.tracks[i + 1] - layer.tracks[i];
  // Along the preferred direction for kWireEdge, across it for kJogEdge.
  const bool shift_x = along == layer.horizontal;
  const Rect swept
      = m.rect.hull(m.rect.translated(shift_x ? Point{d, 0} : Point{0, d}));
  const LocatedModel model{wiringGridLayer(z), swept, m.cls, 3, 0};
  CheckOptions opts;
  opts.intervals = false;
  opts.ignored_owner = ignored_owner;
  CheckResult res;
  checker_->check(location(z, i, j), std::span(&model, 1), opts, res);
  return res.levels[0];
}

}  // namespace drt::br
