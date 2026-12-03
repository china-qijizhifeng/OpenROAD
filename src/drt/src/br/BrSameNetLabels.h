// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Same-net rules of the on-track vertex search as a label system (Ahrens,
// PhD thesis, Bonn 2020, Sec. 4.5 to 4.7; Gester, PhD thesis, Bonn 2015,
// Sec. 5.4.2). SameNetLabels.md describes the label types, the transitions
// and the rule model. No drt dependencies; BonnRouteDR fills the shapes of
// a net (BonnRouteLabelRules.h).

#pragma once

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "br/BrGeometry.h"
#include "br/BrTrackGraph.h"
#include "br/BrWireModel.h"

namespace drt::br {

struct SearchRequest;

// A via of a path: via layer zv (between track layers zv and zv + 1) and
// its lower vertex (i, j) on track layer zv.
struct LabelVia
{
  int zv = 0;
  int i = 0;
  int j = 0;
  friend bool operator==(const LabelVia&, const LabelVia&) = default;
};

// A straight run of a path: a wire along one track of track layer z from
// `from` to `to` without a jog (from == to for a run of length 0). Metal of
// the net that touches the run's wire and stays inside its band across the
// track forms one bar with it: two such shapes face each other through no
// gap. z < 0: no straight run (a jog or another via lies between).
struct LabelRun
{
  int z = -1;
  Point from;
  Point to;
  bool straight() const { return z >= 0; }
};

// The same-net rules between the vias of one path and the shapes of its net
// (SameNetLabels.md). Sources and targets are the entries of
// SearchRequest::sources and SearchRequest::targets, by index. Every query
// answers for the request of the last prepare() call. A rule relates two
// objects whatever lies between them on the path, so a path satisfies the
// rules when every pair of its objects does.
class SameNetLabels
{
 public:
  virtual ~SameNetLabels() = default;
  // Called once per search, before any query.
  virtual void prepare(const SearchRequest& request) = 0;
  // A via of the path against the shapes of the net outside the search (its
  // pins and its routed connections).
  virtual bool viaAllowed(const LabelVia& via) = 0;
  // Two vias of the path (false for the same via twice). `run`: the
  // straight run between them when they are consecutive and the path
  // between them makes no jog.
  virtual bool viaPairAllowed(const LabelVia& a,
                              const LabelVia& b,
                              const LabelRun& run)
      = 0;
  // Source entry `source` has an access path whose shapes constrain vias.
  virtual bool sourceAnchored(int source) = 0;
  // A via of a path that starts at source entry `source`; `run`: the
  // straight run from the source's vertex when the via is the path's first
  // and no jog precedes it.
  virtual bool viaSourceAllowed(int source,
                                const LabelVia& via,
                                const LabelRun& run)
      = 0;
  // A via of a path that ends at target entry `target`; `run`: the
  // straight run to the target's vertex when the via is the path's last and
  // no jog follows it.
  virtual bool viaTargetAllowed(int target,
                                const LabelVia& via,
                                const LabelRun& run)
      = 0;
  // Windows of the label types. A label keeps `via` as its anchor at vertex
  // (z, i, j) while a via placed there, or the end of the path at a target
  // whose access path the anchor violates, can still meet the anchor; a
  // label that leaves the window forgets the anchor. sourceReaches is the
  // window of the access path of a source entry.
  virtual bool viaReaches(const LabelVia& via, int z, int i, int j) = 0;
  virtual bool sourceReaches(int source, int z, int i, int j) = 0;
  // The metal of a whole path for the check of a found path
  // (PathSearch::labelViolations): until clearPath(), every query also
  // counts the path's wires (`wires`: its steps along one layer) and the
  // pads of its vias among the net's metal that can fill the gap between two
  // shapes. The label search runs without a path. The base class ignores the
  // path.
  virtual void setPath(const std::vector<LabelRun>& wires,
                       const std::vector<LabelVia>& vias)
  {
  }
  virtual void clearPath() {}
  // Diagnostics of a checked path (LabelStatistics::conflicts): adds every
  // conflicting shape pair of the path to `counts`. `vias`, `runs_before`
  // and `end_run` as PathSearch::pathVias derives them, `wires` the path's
  // steps along one layer. The base class counts nothing.
  virtual void countConflicts(const std::vector<LabelVia>& vias,
                              const std::vector<LabelRun>& runs_before,
                              const LabelRun& end_run,
                              const std::vector<LabelRun>& wires,
                              int source,
                              int target,
                              int64_t (&counts)[4][4][4])
  {
  }
  // Diagnostics of a checked path that violates a rule, after the search
  // decided `outcome` (SearchResult::LabelOutcome): reports the shape pairs
  // the last countConflicts call found. The base class reports nothing.
  virtual void reportConflicts(uint8_t outcome) {}
};

// The rule model on the shapes of the routing space: two shapes of the net
// on one shape-grid layer conflict when they neither overlap nor touch (they
// are separate pieces of metal or separate cuts) and violate the distance
// rules of the layer (br::shapesViolate: spacing by width and run length,
// line ends, side rules, cut spacing). Two metal shapes that lie diagonally
// (separated in x and in y) conflict only through the diagonal spacing
// requirement, without the corner and side rules. Two metal shapes that face
// each other across a gap (in x with an overlap in y, or the converse) whose
// rectangle the net's known metal covers are one polygon without a notch and
// never conflict; the known metal is the net's shapes outside the search,
// for a via against an access path that path's shapes, the straight run's
// wire, and during a path check (setPath) the path's wires and via pads. A
// path via is the via model of the net's wire type; the shapes of the net
// outside the search and of the access paths of sources and targets are
// added by the caller, either up front or in the fill callbacks of a
// subclass.
class SameNetLabelRules : public SameNetLabels
{
 public:
  SameNetLabelRules(const ShapeClassTable& classes,
                    const TrackGraph& graph,
                    const WireType& type);

  // Shapes of the net outside the search (pins, routed connections).
  void addStaticShape(int grid_layer, const Rect& rect, ClassId cls);
  // The entries of a request: the number of source entries and the
  // track-graph vertex of each target entry. Clears the entries' shapes.
  void setEntries(int sources, const std::vector<size_t>& target_vertices);
  // Shapes of the access path of a source or target entry.
  void addSourceShape(int source, int grid_layer, const Rect& rect, ClassId cls);
  void addTargetShape(int target, int grid_layer, const Rect& rect, ClassId cls);

  // The base class keeps the shapes it was given.
  void prepare(const SearchRequest& request) override;
  bool viaAllowed(const LabelVia& via) override;
  bool viaPairAllowed(const LabelVia& a,
                      const LabelVia& b,
                      const LabelRun& run) override;
  bool sourceAnchored(int source) override;
  bool viaSourceAllowed(int source,
                        const LabelVia& via,
                        const LabelRun& run) override;
  bool viaTargetAllowed(int target,
                        const LabelVia& via,
                        const LabelRun& run) override;
  bool viaReaches(const LabelVia& via, int z, int i, int j) override;
  bool sourceReaches(int source, int z, int i, int j) override;
  void setPath(const std::vector<LabelRun>& wires,
               const std::vector<LabelVia>& vias) override;
  void clearPath() override;
  // With `on`, countConflicts counts (off by default): the pairs that
  // conflict before the gap rule, by what fills their gap.
  void setDiagnostics(bool on) { diagnostics_ = on; }
  // A conflicting shape pair of a checked path, as countConflicts counts it:
  // rule and family index the counts, `gap` is what fills the gap (0 open,
  // 1 the net's other shapes, the access paths or the straight run, 2 only
  // the path's own wires and vias, 3 diagonal: no facing gap).
  struct ConflictPair
  {
    int rule = 0;
    int family = 0;
    int gap = 0;
    int grid_layer = 0;
    Rect a;
    Rect b;
  };
  // With `on` (and diagnostics on), countConflicts also keeps the pairs of
  // the path it was called for (conflictPairs) until the next call.
  void setPairDiagnostics(bool on) { pair_diagnostics_ = on; }
  const std::vector<ConflictPair>& conflictPairs() const
  {
    return conflict_pairs_;
  }
  void countConflicts(const std::vector<LabelVia>& vias,
                      const std::vector<LabelRun>& runs_before,
                      const LabelRun& end_run,
                      const std::vector<LabelRun>& wires,
                      int source,
                      int target,
                      int64_t (&counts)[4][4][4]) override;
  // `gap` is covered by the union of `rects` (closed rectangles).
  static bool covered(const Rect& gap, const std::vector<Rect>& rects);

  // The rule between two placed shapes of the net on one shape-grid layer.
  bool conflict(const PlacedShape& a, const PlacedShape& b) const;
  // The same when the path has the straight run `run`: two metal shapes on
  // the run's layer that touch its wire and stay inside its band across the
  // track are one bar with it and never conflict.
  bool conflict(int grid_layer,
                const PlacedShape& a,
                const PlacedShape& b,
                const LabelRun& run) const;
  // The wire of a straight run (the wire type's preferred model swept from
  // `from` to `to`).
  Rect runWire(const LabelRun& run) const;
  // Notch-fillable pairs (BonnRouteDRParams::notch_fill joins them): two
  // metal shapes that face each other across a gap in x or in y, overlap by
  // at least `min_width[layer]` along the gap and violate only the spacing
  // requirement (br::violationMask == kViolSpacing). With a non-empty
  // `min_width` (per shape-grid layer) such a pair is no conflict; with an
  // empty one every pair counts (the default).
  void setNotchFillable(std::vector<Coord> min_width);
  // The pair is notch-fillable under setNotchFillable's `min_width`.
  bool notchFillable(const PlacedShape& a, const PlacedShape& b) const;
  size_t numStaticShapes() const;
  // Largest distance (in x or in y) between the origins of two vias with a
  // pad on track layer z whose shapes can conflict (from the distances of
  // the via models' shape classes).
  Coord pairReach(const int z) const { return pair_reach_[z]; }
  // The same between the origin of such a via and any shape of the net on a
  // layer of the via (from the layers' rule distances).
  Coord entryReach(const int z) const { return entry_reach_[z]; }

 protected:
  // Called before the first query of a request that reads the static
  // shapes, the shapes of a source entry or those of a target entry: a
  // subclass adds the shapes then.
  virtual void fillStatic() {}
  virtual void fillSource(int source) {}
  virtual void fillTarget(int target) {}

  const ShapeClassTable& classes_;
  const TrackGraph& graph_;
  const WireType& type_;

 private:
  struct Shape
  {
    Rect rect;
    ClassId cls = 0;
    int entry = -1;  // target entry of a shape of the target index
  };
  // Shapes of one shape-grid layer, sorted by xlo when `sorted`.
  struct LayerShapes
  {
    std::vector<Shape> shapes;
    Coord max_dx = 0;
    bool sorted = true;
  };
  struct Entry
  {
    bool filled = false;
    bool any = false;
    // (shape-grid layer, shape) of the access path and their bounding box.
    std::vector<std::pair<int, Shape>> shapes;
    Rect box;
  };

  // The shapes of a path via as (shape-grid layer, placed shape); returns
  // their number (0 for a via layer without a via model).
  int viaShapes(const LabelVia& via, std::pair<int, PlacedShape> out[3]) const;
  Point viaPoint(const LabelVia& via) const;
  // Calls fn(shape) for every shape of `layer` within the layer's rule
  // distance of `rect`; stops when fn returns true and returns true then.
  template <typename F>
  bool forNear(LayerShapes& layer, int grid_layer, const Rect& rect, F&& fn);
  Entry& source(int index);
  Entry& target(int index);
  static void addEntryShape(Entry& entry,
                            int grid_layer,
                            const Rect& rect,
                            ClassId cls);
  bool viaEntryAllowed(const Entry& entry,
                       const LabelVia& via,
                       const LabelRun& run);
  void ensureStatic();
  bool isMetal(ClassId cls) const;
  // The metal of a path per shape-grid layer: its wires and via pads.
  void pathMetal(const std::vector<LabelRun>& wires,
                 const std::vector<LabelVia>& vias,
                 std::vector<std::pair<int, Rect>>& out) const;
  // Adds the known metal of layer g near `gap` to `cover`: the net's shapes
  // outside the search, the metal of `entry` (when given) and the wire of a
  // straight `run`.
  void addCover(int g,
                const Rect& gap,
                const LabelRun& run,
                const Entry* entry,
                std::vector<Rect>& cover);
  // Two conflicting shapes of layer g are one polygon: metal facing across
  // a gap that the known metal (addCover and the path's metal) covers.
  bool joined(int g,
              const PlacedShape& a,
              const PlacedShape& b,
              const LabelRun& run,
              const Entry* entry);
  // Bounding box of the vertices of the target entries whose access paths
  // `via` violates (inverted when there is none), cached per request.
  const Rect& targetWindow(const LabelVia& via);
  void buildTargetIndex();

  std::vector<LayerShapes> static_;
  bool static_filled_ = false;
  std::vector<Entry> sources_;
  std::vector<Entry> targets_;
  std::vector<size_t> target_vertices_;
  // All target shapes per shape-grid layer (built for the label search).
  std::vector<LayerShapes> target_index_;
  bool target_index_built_ = false;
  std::unordered_map<size_t, Rect> target_windows_;
  std::vector<Coord> pair_reach_;
  std::vector<Coord> notch_min_width_;
  std::vector<Coord> entry_reach_;
  bool diagnostics_ = false;
  bool pair_diagnostics_ = false;
  std::vector<ConflictPair> conflict_pairs_;
  // The metal of the path of setPath (empty without a path).
  std::vector<std::pair<int, Rect>> path_metal_;
};

}  // namespace drt::br
