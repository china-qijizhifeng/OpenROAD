// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Same-net label search of the on-track vertex search (SameNetLabels.md;
// Ahrens, PhD thesis, Bonn 2020, Sec. 4.5 and 4.7): the check of the plain
// search's path against the rules, and Dijkstra's algorithm on (vertex,
// label type) with the costs and legality of the plain search.

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <tuple>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrSameNetLabels.h"

namespace drt::br {

void LabelStatistics::add(const LabelStatistics& o)
{
  checked_paths += o.checked_paths;
  violating_paths += o.violating_paths;
  static_violations += o.static_violations;
  pair_violations += o.pair_violations;
  source_violations += o.source_violations;
  target_violations += o.target_violations;
  label_searches += o.label_searches;
  resolved += o.resolved;
  improved += o.improved;
  no_progression += o.no_progression;
  repeated_vertex += o.repeated_vertex;
  not_better += o.not_better;
  effort_stops += o.effort_stops;
  label_settled += o.label_settled;
  plain_settled += o.plain_settled;
  label_nodes += o.label_nodes;
  anchored_nodes += o.anchored_nodes;
  violations_left += o.violations_left;
  added_cost += o.added_cost;
  seconds += o.seconds;
  for (int rule = 0; rule < 4; rule++) {
    for (int family = 0; family < 4; family++) {
      for (int join = 0; join < 4; join++) {
        conflicts[rule][family][join] += o.conflicts[rule][family][join];
      }
    }
  }
}

int PathSearch::sourceEntryAt(const size_t vertex) const
{
  int best = -1;
  for (size_t k = 0; k < req_->sources.size(); k++) {
    const auto& [v, c] = req_->sources[k];
    if (v == vertex && (best < 0 || c < req_->sources[best].second)) {
      best = static_cast<int>(k);
    }
  }
  return best;
}

int PathSearch::targetEntryAt(const size_t vertex) const
{
  int best = -1;
  for (size_t k = 0; k < req_->targets.size(); k++) {
    const SearchRequest::Target& t = req_->targets[k];
    if (t.vertex == vertex && (best < 0 || t.cost < req_->targets[best].cost)) {
      best = static_cast<int>(k);
    }
  }
  return best;
}

void PathSearch::pathVias(const std::vector<size_t>& path,
                          std::vector<LabelVia>& vias,
                          std::vector<LabelRun>& runs_before,
                          LabelRun& end_run,
                          std::vector<LabelRun>* wires) const
{
  // The vias of the path from its source, each with the straight run that
  // leads to it from the previous via (from the source for the first one);
  // a jog in between leaves no straight run.
  if (path.empty()) {
    return;
  }
  int z, i, j;
  graph_.decode(path.back(), z, i, j);
  const auto [x, y] = graph_.layers[z].point(i, j);
  Point last{x, y};
  bool straight = true;
  for (size_t k = path.size(); k-- > 1;) {
    int za, ia, ja, zb, ib, jb;
    graph_.decode(path[k], za, ia, ja);
    graph_.decode(path[k - 1], zb, ib, jb);
    const auto [xa, ya] = graph_.layers[za].point(ia, ja);
    const Point at{xa, ya};
    if (za != zb) {
      vias.push_back(za < zb ? LabelVia{za, ia, ja} : LabelVia{zb, ib, jb});
      runs_before.push_back(straight ? LabelRun{za, last, at} : LabelRun{});
      last = at;
      straight = true;
      continue;
    }
    if (ia != ib) {
      straight = false;
    }
    if (wires != nullptr) {
      const auto [xb, yb] = graph_.layers[zb].point(ib, jb);
      wires->push_back(LabelRun{za, at, Point{xb, yb}});
    }
  }
  graph_.decode(path.front(), z, i, j);
  const auto [xe, ye] = graph_.layers[z].point(i, j);
  if (straight && !vias.empty()) {
    end_run = LabelRun{z, last, Point{xe, ye}};
  }
}

PathSearch::LabelViolations PathSearch::labelViolations(
    const std::vector<size_t>& path,
    const int source,
    const int target) const
{
  SameNetLabels& rules = *req_->same_net_labels;
  std::vector<LabelVia> vias;
  std::vector<LabelRun> runs_before;
  std::vector<LabelRun> wires;
  LabelRun end_run;
  pathVias(path, vias, runs_before, end_run, &wires);
  // The whole path is known: its own wires and vias join shapes too.
  rules.setPath(wires, vias);
  LabelViolations v;
  const bool anchored = source >= 0 && rules.sourceAnchored(source);
  const LabelRun none;
  for (size_t a = 0; a < vias.size(); a++) {
    v.fixed += !rules.viaAllowed(vias[a]);
    v.source += anchored
                && !rules.viaSourceAllowed(
                    source, vias[a], a == 0 ? runs_before[a] : none);
    v.target += target >= 0
                && !rules.viaTargetAllowed(
                    target, vias[a], a + 1 == vias.size() ? end_run : none);
    for (size_t b = a + 1; b < vias.size(); b++) {
      v.pair += !rules.viaPairAllowed(
          vias[a], vias[b], b == a + 1 ? runs_before[b] : none);
    }
  }
  rules.clearPath();
  return v;
}

void PathSearch::applySameNetLabels(const SearchRequest& request,
                                    SearchResult& result)
{
  SameNetLabels& rules = *request.same_net_labels;
  rules.prepare(request);
  LabelStatistics& stats = label_stats_;
  // The target entry the plain search ended at: its id at its vertex.
  int plain_target = -1;
  for (size_t k = 0; k < request.targets.size(); k++) {
    if (request.targets[k].vertex == result.target_vertex
        && request.targets[k].id == result.target_id) {
      plain_target = static_cast<int>(k);
      break;
    }
  }
  if (plain_target < 0) {
    plain_target = targetEntryAt(result.target_vertex);
  }
  const LabelViolations plain = labelViolations(
      result.path, sourceEntryAt(result.path.back()), plain_target);
  stats.checked_paths++;
  result.plain_cost = result.cost;
  result.plain_violations = plain.total();
  if (plain.total() > 0) {
    stats.violating_paths++;
    stats.static_violations += plain.fixed;
    stats.pair_violations += plain.pair;
    stats.source_violations += plain.source;
    stats.target_violations += plain.target;
    std::vector<LabelVia> vias;
    std::vector<LabelRun> runs_before;
    std::vector<LabelRun> wires;
    LabelRun end_run;
    pathVias(result.path, vias, runs_before, end_run, &wires);
    rules.countConflicts(vias,
                         runs_before,
                         end_run,
                         wires,
                         sourceEntryAt(result.path.back()),
                         plain_target,
                         stats.conflicts);
  }
  if (request.same_net_label_mode >= 3) {
    // Observation: the plain path stays (SameNetLabels.md).
    if (plain.total() > 0) {
      result.label_outcome = SearchResult::kLabelsObserved;
      stats.violations_left += plain.total();
      rules.reportConflicts(result.label_outcome);
    } else {
      result.label_outcome = SearchResult::kLabelsClean;
    }
    return;
  }
  if (plain.total() == 0 && request.same_net_label_mode < 2) {
    result.label_outcome = SearchResult::kLabelsClean;
    return;
  }
  const auto start = std::chrono::steady_clock::now();
  std::vector<size_t> path;
  Cost cost = kInfCost;
  int target = -1;
  int64_t settled = 0;
  bool stopped = false;
  const bool found = runLabelled(
      result.cost, result.settled, path, cost, target, settled, stopped);
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - start)
                       .count();
  stats.label_searches++;
  stats.label_settled += settled;
  stats.plain_settled += result.settled;
  stats.label_nodes += static_cast<int64_t>(label_nodes_.size());
  for (const LabelNode& node : label_nodes_) {
    stats.anchored_nodes += node.anchor != 0;
  }
  result.label_settled = settled;
  int left = plain.total();
  if (!found) {
    result.label_outcome = stopped ? SearchResult::kLabelsEffort
                                   : SearchResult::kLabelsNoProgression;
    (stopped ? stats.effort_stops : stats.no_progression)++;
  } else {
    result.label_cost = cost;
    const LabelViolations labelled
        = labelViolations(path, sourceEntryAt(path.back()), target);
    result.label_violations = labelled.total();
    std::vector<size_t> sorted = path;
    std::ranges::sort(sorted);
    if (std::ranges::adjacent_find(sorted) != sorted.end()) {
      // A progression that visits a vertex twice (SameNetLabels.md).
      result.label_outcome = SearchResult::kLabelsRepeatedVertex;
      stats.repeated_vertex++;
    } else if (labelled.total() < plain.total()) {
      const bool clean = labelled.total() == 0;
      result.label_outcome
          = clean ? SearchResult::kLabelsResolved : SearchResult::kLabelsImproved;
      (clean ? stats.resolved : stats.improved)++;
      stats.added_cost += cost - result.cost;
      result.cost = cost;
      result.path = std::move(path);
      result.target_vertex = result.path.front();
      result.target_id = request.targets[target].id;
      left = labelled.total();
    } else {
      result.label_outcome = SearchResult::kLabelsNotBetter;
      stats.not_better++;
    }
  }
  stats.violations_left += left;
  if (plain.total() > 0) {
    rules.reportConflicts(result.label_outcome);
  }
}

uint32_t PathSearch::findLabel(const size_t local, const uint64_t anchor) const
{
  const size_t mask = label_table_.size() - 1;
  size_t slot = (local * 0x9e3779b97f4a7c15ULL ^ anchor * 0xc2b2ae3d27d4eb4fULL)
                >> 20;
  while (true) {
    const uint32_t entry = label_table_[slot & mask];
    if (entry == 0) {
      return kNoLabel;
    }
    const LabelNode& node = label_nodes_[entry - 1];
    if (node.local == local && node.anchor == anchor) {
      return entry - 1;
    }
    slot++;
  }
}

void PathSearch::growLabelTable()
{
  std::vector<uint32_t> table(label_table_.size() * 2, 0);
  const size_t mask = table.size() - 1;
  for (uint32_t n = 0; n < label_nodes_.size(); n++) {
    const LabelNode& node = label_nodes_[n];
    size_t slot = (node.local * 0x9e3779b97f4a7c15ULL
                   ^ node.anchor * 0xc2b2ae3d27d4eb4fULL)
                  >> 20;
    while (table[slot & mask] != 0) {
      slot++;
    }
    table[slot & mask] = n + 1;
  }
  label_table_.swap(table);
}

uint32_t PathSearch::makeLabel(const size_t local,
                               const uint64_t anchor,
                               const size_t vertex)
{
  if ((label_nodes_.size() + 1) * 2 > label_table_.size()) {
    growLabelTable();
  }
  const uint32_t n = static_cast<uint32_t>(label_nodes_.size());
  label_nodes_.push_back({local, anchor, vertex, kInfCost, kNoLabel});
  const size_t mask = label_table_.size() - 1;
  size_t slot = (local * 0x9e3779b97f4a7c15ULL ^ anchor * 0xc2b2ae3d27d4eb4fULL)
                >> 20;
  while (label_table_[slot & mask] != 0) {
    slot++;
  }
  label_table_[slot & mask] = n + 1;
  return n;
}

uint64_t PathSearch::keptAnchor(const uint64_t anchor,
                                const int z,
                                const int i,
                                const int j,
                                const bool jog) const
{
  if (anchor == 0) {
    return 0;
  }
  SameNetLabels& rules = *req_->same_net_labels;
  const uint64_t type = anchor & ~kJoinedRun;
  bool reaches = false;
  if ((type & kSourceAnchor) != 0) {
    reaches
        = rules.sourceReaches(static_cast<int>(type & ~kSourceAnchor), z, i, j);
  } else {
    LabelVia via;
    graph_.decode(type - 1, via.zv, via.i, via.j);
    reaches = rules.viaReaches(via, z, i, j);
  }
  if (!reaches) {
    return 0;
  }
  return jog ? type : anchor;
}

LabelRun PathSearch::labelRun(const uint64_t anchor,
                              const int z,
                              const int i,
                              const int j) const
{
  if ((anchor & kJoinedRun) == 0) {
    return LabelRun{};
  }
  const uint64_t type = anchor & ~kJoinedRun;
  const size_t from = (type & kSourceAnchor) != 0
                          ? req_->sources[type & ~kSourceAnchor].first
                          : type - 1;
  const auto [xf, yf] = graph_.point(from);
  const auto [x, y] = graph_.layers[z].point(i, j);
  return LabelRun{z, Point{xf, yf}, Point{x, y}};
}

bool PathSearch::dominated(const size_t local,
                           const uint64_t anchor,
                           const Cost g) const
{
  if (anchor == 0) {
    return false;
  }
  // The free label allows every continuation of a typed one, the joined
  // label of a type every continuation of the same type without the run.
  const uint32_t free = findLabel(local, 0);
  if (free != kNoLabel && label_nodes_[free].dist <= g) {
    return true;
  }
  if ((anchor & kJoinedRun) == 0) {
    const uint32_t joined = findLabel(local, anchor | kJoinedRun);
    if (joined != kNoLabel && label_nodes_[joined].dist <= g) {
      return true;
    }
  }
  return false;
}

void PathSearch::relaxLabel(const int z,
                            const int i,
                            const int j,
                            const Cost g,
                            const uint64_t anchor,
                            const uint32_t parent)
{
  size_t li = 0;
  if (!local(z, i, j, li)) {
    return;
  }
  if (dominated(li, anchor, g)) {
    return;
  }
  uint32_t n = findLabel(li, anchor);
  if (n == kNoLabel) {
    n = makeLabel(li, anchor, graph_.vertex(z, i, j));
  }
  LabelNode& node = label_nodes_[n];
  if (g >= node.dist) {
    return;
  }
  node.dist = g;
  node.parent = parent;
  const auto [x, y] = graph_.layers[z].point(i, j);
  label_queue_.push(
      LabelItem{g + futureCost(z, x, y), g, order_.pack(z, i, j, 0), n, -1});
}

void PathSearch::expandLabel(const uint32_t node_index,
                             const int z,
                             const int i,
                             const int j,
                             const Cost g)
{
  SameNetLabels& rules = *req_->same_net_labels;
  const size_t li = label_nodes_[node_index].local;
  const uint64_t anchor = label_nodes_[node_index].anchor;
  const uint64_t type = anchor & ~kJoinedRun;
  const uint8_t marks = labels_[li].marks;
  const bool is_source = (marks & kMarkSource) != 0;
  const bool via_anchor = type != 0 && (type & kSourceAnchor) == 0;
  const int source_anchor = (type & kSourceAnchor) != 0
                                ? static_cast<int>(type & ~kSourceAnchor)
                                : -1;
  LabelVia anchor_via;
  if (via_anchor) {
    graph_.decode(type - 1, anchor_via.zv, anchor_via.i, anchor_via.j);
  }
  // The straight run from the anchor to here (none after a jog).
  const LabelRun run = labelRun(anchor, z, i, j);
  // The path may end here at every target entry of the vertex that the
  // label's via allows.
  if ((marks & kMarkTarget) != 0) {
    auto it = std::ranges::lower_bound(
        label_targets_, std::pair<size_t, int>(li, 0));
    for (; it != label_targets_.end() && it->first == li; ++it) {
      const int t = it->second;
      if (via_anchor && !rules.viaTargetAllowed(t, anchor_via, run)) {
        continue;
      }
      label_queue_.push(LabelItem{g + req_->targets[t].cost,
                                  g,
                                  order_.pack(z, i, j, 2),
                                  node_index,
                                  t});
    }
  }
  const TrackLayer& layer = graph_.layers[z];
  const Region& region = *req_->region;
  const At av{z, i, j};
  // Jogs: costs and legality of PathSearch::settle.
  RipupLevel jog_level = kLegal;
  if (layer.jogs && (is_source || usable(jog_level = level(av, kJog)))) {
    const Cost own = is_source ? 0 : penalty(av, jog_level);
    for (const int di : {-1, 1}) {
      const int i2 = i + di;
      if (i2 < 0 || i2 >= layer.numTracks()
          || !region.contains(layer, z, i2, j)) {
        continue;
      }
      const At aw{z, i2, j};
      const At edge = di > 0 ? av : aw;
      const RipupLevel lw = level(aw, kJog);
      if (!usable(lw)) {
        continue;
      }
      const RipupLevel le = level(edge, kJogEdge);
      if (!usable(le)) {
        continue;
      }
      const Cost jog
          = jogFactor(z, i, j) * std::abs(layer.tracks[i2] - layer.tracks[i]);
      const Cost c = jog + corridorCost(z, i2, j, jog) + penalty(aw, lw)
                     + penalty(edge, le) + own;
      relaxLabel(
          z, i2, j, g + c, keptAnchor(anchor, z, i2, j, true), node_index);
    }
  }
  // Vias: the rules of the label's type decide in addition to the plain
  // search's legality; the via becomes the type of the label it reaches.
  const SameNetVias* same_net = req_->same_net_vias;
  auto via_allowed = [&](const LabelVia& via) {
    if (same_net != nullptr && same_net->active(via.zv)
        && !same_net->allowed(via.zv, via.i, via.j)) {
      return false;
    }
    if (!rules.viaAllowed(via)) {
      return false;
    }
    if (via_anchor) {
      return rules.viaPairAllowed(anchor_via, via, run);
    }
    if (source_anchor >= 0) {
      return rules.viaSourceAllowed(source_anchor, via, run);
    }
    return true;
  };
  if (z + 1 < graph_.numLayers()) {
    const int i2 = layer.up_track[j];
    const int j2 = layer.up_pos[i];
    if (i2 >= 0 && j2 >= 0
        && region.contains(graph_.layers[z + 1], z + 1, i2, j2)) {
      const At aw{z + 1, i2, j2};
      const RipupLevel pad = level(av, kViaUpPad);
      if (usable(pad)) {
        const RipupLevel cut = level(av, kCutUp);
        if (usable(cut)) {
          const RipupLevel top = level(aw, kViaDownPad);
          const LabelVia via{z, i, j};
          if (usable(top) && via_allowed(via)) {
            const Cost c = graph_.via_cost[z] + penalty(av, pad)
                           + penalty(av, cut) + penalty(aw, top);
            relaxLabel(z + 1,
                       i2,
                       j2,
                       g + c,
                       rules.viaReaches(via, z + 1, i2, j2)
                           ? (1 + graph_.vertex(z, i, j)) | kJoinedRun
                           : 0,
                       node_index);
          }
        }
      }
    }
  }
  if (z > 0) {
    const int i2 = layer.down_track[j];
    const int j2 = layer.down_pos[i];
    if (i2 >= 0 && j2 >= 0
        && region.contains(graph_.layers[z - 1], z - 1, i2, j2)) {
      const At aw{z - 1, i2, j2};
      const RipupLevel pad = level(aw, kViaUpPad);
      if (usable(pad)) {
        const RipupLevel cut = level(aw, kCutUp);
        if (usable(cut)) {
          const RipupLevel top = level(av, kViaDownPad);
          const LabelVia via{z - 1, i2, j2};
          if (usable(top) && via_allowed(via)) {
            const Cost c = graph_.via_cost[z - 1] + penalty(aw, pad)
                           + penalty(aw, cut) + penalty(av, top);
            relaxLabel(z - 1,
                       i2,
                       j2,
                       g + c,
                       rules.viaReaches(via, z - 1, i2, j2)
                           ? (1 + graph_.vertex(z - 1, i2, j2)) | kJoinedRun
                           : 0,
                       node_index);
          }
        }
      }
    }
  }
  // Wires along the track.
  if (is_source || enter(av, kWire)) {
    for (const int d : {-1, 1}) {
      const int j2 = j + d;
      if (j2 < 0 || j2 >= layer.numPositions()
          || !region.contains(layer, z, i, j2)) {
        continue;
      }
      const At aw{z, i, j2};
      const At edge{z, i, std::min(j, j2)};
      const RipupLevel lw = level(aw, kWire);
      if (!usable(lw)) {
        continue;
      }
      const RipupLevel le = level(edge, kWireEdge);
      if (!usable(le)) {
        continue;
      }
      const Cost c
          = wireCost(z, i, j, j2) + penalty(aw, lw) + penalty(edge, le);
      relaxLabel(
          z, i, j2, g + c, keptAnchor(anchor, z, i, j2, false), node_index);
    }
  }
}

bool PathSearch::runLabelled(const Cost plain_cost,
                             const int64_t plain_settled,
                             std::vector<size_t>& path,
                             Cost& cost,
                             int& target,
                             int64_t& settled,
                             bool& stopped)
{
  const SearchRequest& request = *req_;
  if (!window_ready_) {
    initSearchState(request);
  }
  SameNetLabels& rules = *request.same_net_labels;
  label_nodes_.clear();
  label_table_.assign(1024, 0);
  label_queue_.clear();
  label_targets_.clear();
  for (size_t t = 0; t < request.targets.size(); t++) {
    int z, i, j;
    graph_.decode(request.targets[t].vertex, z, i, j);
    size_t li = 0;
    if (local(z, i, j, li)) {
      label_targets_.emplace_back(li, static_cast<int>(t));
    }
  }
  std::ranges::sort(label_targets_);
  // One start label per source vertex, at the entry the plain search uses
  // (the first cheapest one); its type is the entry's access path.
  std::vector<std::tuple<size_t, Cost, int>> starts;
  for (size_t k = 0; k < request.sources.size(); k++) {
    int z, i, j;
    graph_.decode(request.sources[k].first, z, i, j);
    size_t li = 0;
    if (local(z, i, j, li)) {
      starts.emplace_back(li, request.sources[k].second, static_cast<int>(k));
    }
  }
  std::ranges::sort(starts);
  for (size_t k = 0; k < starts.size(); k++) {
    const auto& [li, c, entry] = starts[k];
    if (k > 0 && std::get<0>(starts[k - 1]) == li) {
      continue;
    }
    const size_t v = request.sources[entry].first;
    int z, i, j;
    graph_.decode(v, z, i, j);
    const uint64_t anchor
        = rules.sourceAnchored(entry) && rules.sourceReaches(entry, z, i, j)
              ? kSourceAnchor | kJoinedRun | static_cast<uint64_t>(entry)
              : 0;
    const uint32_t n = makeLabel(li, anchor, v);
    label_nodes_[n].dist = c;
    const auto [x, y] = graph_.layers[z].point(i, j);
    label_queue_.push(
        LabelItem{c + futureCost(z, x, y), c, order_.pack(z, i, j, 0), n, -1});
  }
  const int64_t effort
      = request.same_net_label_effort > 0
            ? request.same_net_label_effort * plain_settled
                  + request.same_net_label_effort_base
            : std::numeric_limits<int64_t>::max();
  const Cost limit = request.same_net_label_detour > 0
                         ? plain_cost + request.same_net_label_detour
                         : kInfCost;
  constexpr size_t kMaxLabels = size_t{1} << 26;
  uint32_t end = kNoLabel;
  while (!label_queue_.empty()) {
    if (labels_.overflow() || label_nodes_.size() >= kMaxLabels) {
      stopped = true;
      break;
    }
    const LabelItem item = label_queue_.pop();
    if (item.key > limit) {
      // Every remaining path is a longer detour than the bound allows.
      stopped = true;
      break;
    }
    if (item.target >= 0) {
      end = item.node;
      target = item.target;
      cost = item.key;
      break;
    }
    const LabelNode& node = label_nodes_[item.node];
    if (item.g > node.dist) {
      continue;
    }
    if (dominated(node.local, node.anchor, item.g)) {
      continue;
    }
    if (++settled > effort) {
      stopped = true;
      break;
    }
    expandLabel(item.node,
                order_.z(item.order),
                order_.i(item.order),
                order_.j(item.order),
                item.g);
  }
  if (labels_.overflow()) {
    stopped = true;
    return false;
  }
  if (end == kNoLabel) {
    return false;
  }
  path.clear();
  for (uint32_t n = end; n != kNoLabel; n = label_nodes_[n].parent) {
    path.push_back(label_nodes_[n].vertex);
  }
  return true;
}

}  // namespace drt::br
