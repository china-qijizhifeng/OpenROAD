// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrFastGrid.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

#include "br/BrAccessFootprint.h"
#include "br/BrGeometry.h"
#include "br/BrTrackGraph.h"

namespace drt::br {

namespace {

int wiringKindIndex(const Kind kind)
{
  switch (kind) {
    case kWire:
      return 0;
    case kJog:
      return 1;
    case kViaUpPad:
      return 2;
    case kViaDownPad:
      return 3;
    default:
      return -1;
  }
}

}  // namespace

void FastGrid::init(const TrackGraph* graph, const int num_wire_types)
{
  graph_ = graph;
  num_wire_types_ = std::clamp(num_wire_types, 0, kMaxWireTypes);
  history_.clear();
  layers_.clear();
  layers_.resize(graph->numLayers());
  // Consecutive equal tile indices form one chunk.
  auto chunks = [](const std::vector<int>& tile,
                   const int n,
                   std::vector<int>& chunk_of,
                   std::vector<int>& first) {
    chunk_of.assign(n, 0);
    first.assign(1, 0);
    int chunk = 0;
    for (int k = 1; k < n; k++) {
      if (tile.size() == static_cast<size_t>(n) && tile[k] != tile[k - 1]) {
        chunk++;
        first.push_back(k);
      }
      chunk_of[k] = chunk;
    }
    first.push_back(n);
    return chunk + 1;
  };
  for (int z = 0; z < graph->numLayers(); z++) {
    const TrackLayer& l = graph->layers[z];
    Layer& fl = layers_[z];
    const int np = l.numPositions();
    fl.pos_chunks = chunks(l.pos_tile, np, fl.pos_chunk, fl.chunk_first_pos);
    fl.track_chunks = chunks(
        l.track_tile, l.numTracks(), fl.track_chunk, fl.chunk_first_track);
    const size_t tiles = static_cast<size_t>(fl.pos_chunks) * fl.track_chunks;
    fl.wiring.clear();
    fl.wiring.resize(tiles);
    fl.via_index.assign(np, -1);
    fl.via_position.clear();
    fl.via_chunk.clear();
    fl.via.clear();
    if (z + 1 < graph->numLayers()) {
      for (int j = 0; j < np; j++) {
        if (l.up_track[j] >= 0) {
          fl.via_index[j] = static_cast<int>(fl.via_position.size());
          fl.via_position.push_back(j);
          fl.via_chunk.push_back(fl.pos_chunk[j]);
        }
      }
      fl.via.resize(tiles);
    }
    fl.via_chunk_first.assign(fl.pos_chunks + 1,
                              static_cast<int>(fl.via_position.size()));
    for (int c = static_cast<int>(fl.via_chunk.size()) - 1; c >= 0; c--) {
      for (int k = fl.via_chunk[c]; k >= 0 && fl.via_chunk_first[k] > c; k--) {
        fl.via_chunk_first[k] = c;
      }
    }
  }
}

void FastGrid::recordWiring(AccessFootprint& footprint,
                            const AccessKind kind,
                            const int z,
                            const int i,
                            const int j0,
                            const int j1) const
{
  const TrackLayer& l = graph_->layers[z];
  const int t = l.track_tile[i];
  const int p0 = l.pos_tile[j0];
  const int p1 = l.pos_tile[j1];
  footprint.record(
      kind, z, l.horizontal ? TileBox{p0, t, p1, t} : TileBox{t, p0, t, p1});
}

void FastGrid::recordVia(AccessFootprint& footprint,
                         const AccessKind kind,
                         const int z,
                         const int i,
                         const int c0,
                         const int c1) const
{
  const Layer& fl = layers_[z];
  recordWiring(
      footprint, kind, z, i, fl.via_position[c0], fl.via_position[c1]);
}

uint64_t FastGrid::lookup(const TileRuns* tile,
                          const int track,
                          const int index)
{
  if (tile == nullptr) {
    return 0;
  }
  const uint32_t a = tile->track_first[track];
  const uint32_t b = tile->track_first[track + 1];
  if (a == b) {
    return 0;
  }
  const auto begin = tile->starts.begin() + a;
  const auto it = std::upper_bound(begin, tile->starts.begin() + b, index);
  return tile->words[(it - tile->starts.begin()) - 1];
}

void FastGrid::assign(std::unique_ptr<TileRuns>& tile,
                      const int tracks,
                      const int track,
                      const int count,
                      const int lo,
                      const int hi,
                      const uint64_t word,
                      const uint64_t mask)
{
  if (!tile) {
    if ((word & mask) == 0) {
      return;
    }
    tile = std::make_unique<TileRuns>();
    tile->track_first.assign(tracks + 1, 0);
  }
  TileRuns& t = *tile;
  const uint32_t a = t.track_first[track];
  const uint32_t b = t.track_first[track + 1];
  thread_local std::vector<uint64_t> words;
  words.assign(count, 0);
  for (uint32_t r = a; r < b; r++) {
    const int end = r + 1 < b ? t.starts[r + 1] : count;
    std::fill(words.begin() + t.starts[r], words.begin() + end, t.words[r]);
  }
  for (int k = lo; k <= hi; k++) {
    words[k] = (words[k] & ~mask) | (word & mask);
  }
  thread_local std::vector<uint16_t> new_starts;
  thread_local std::vector<uint64_t> new_words;
  new_starts.clear();
  new_words.clear();
  for (int k = 0; k < count; k++) {
    if (k == 0 || words[k] != words[k - 1]) {
      new_starts.push_back(static_cast<uint16_t>(k));
      new_words.push_back(words[k]);
    }
  }
  if (new_words.size() == 1 && new_words.front() == 0) {
    new_starts.clear();
    new_words.clear();
  }
  const int64_t delta = static_cast<int64_t>(new_words.size()) - (b - a);
  t.starts.erase(t.starts.begin() + a, t.starts.begin() + b);
  t.starts.insert(t.starts.begin() + a, new_starts.begin(), new_starts.end());
  t.words.erase(t.words.begin() + a, t.words.begin() + b);
  t.words.insert(t.words.begin() + a, new_words.begin(), new_words.end());
  for (int k = track + 1; k <= tracks; k++) {
    t.track_first[k] = static_cast<uint32_t>(t.track_first[k] + delta);
  }
}

void FastGrid::assignWords(std::unique_ptr<TileRuns>& tile,
                           const int tracks,
                           const int track,
                           const int count,
                           const int lo,
                           const uint64_t* values,
                           const int n,
                           const uint64_t mask)
{
  if (!tile) {
    bool zero = true;
    for (int k = 0; k < n && zero; k++) {
      zero = (values[k] & mask) == 0;
    }
    if (zero) {
      return;
    }
    tile = std::make_unique<TileRuns>();
    tile->track_first.assign(tracks + 1, 0);
  }
  TileRuns& t = *tile;
  const uint32_t a = t.track_first[track];
  const uint32_t b = t.track_first[track + 1];
  thread_local std::vector<uint64_t> words;
  words.assign(count, 0);
  for (uint32_t r = a; r < b; r++) {
    const int end = r + 1 < b ? t.starts[r + 1] : count;
    std::fill(words.begin() + t.starts[r], words.begin() + end, t.words[r]);
  }
  bool changed = false;
  for (int k = 0; k < n; k++) {
    const uint64_t w = (words[lo + k] & ~mask) | (values[k] & mask);
    changed |= w != words[lo + k];
    words[lo + k] = w;
  }
  if (!changed) {
    return;
  }
  thread_local std::vector<uint16_t> new_starts;
  thread_local std::vector<uint64_t> new_words;
  new_starts.clear();
  new_words.clear();
  for (int k = 0; k < count; k++) {
    if (k == 0 || words[k] != words[k - 1]) {
      new_starts.push_back(static_cast<uint16_t>(k));
      new_words.push_back(words[k]);
    }
  }
  if (new_words.size() == 1 && new_words.front() == 0) {
    new_starts.clear();
    new_words.clear();
  }
  const int64_t delta = static_cast<int64_t>(new_words.size()) - (b - a);
  t.starts.erase(t.starts.begin() + a, t.starts.begin() + b);
  t.starts.insert(t.starts.begin() + a, new_starts.begin(), new_starts.end());
  t.words.erase(t.words.begin() + a, t.words.begin() + b);
  t.words.insert(t.words.begin() + a, new_words.begin(), new_words.end());
  for (int k = track + 1; k <= tracks; k++) {
    t.track_first[k] = static_cast<uint32_t>(t.track_first[k] + delta);
  }
}

void FastGrid::writeWiring(const int z,
                           const int i,
                           const int j0,
                           const uint64_t* values,
                           const int n,
                           const uint64_t mask)
{
  if (AccessFootprint* footprint = AccessFootprint::current())
      [[unlikely]] {
    if (n > 0) {
      recordWiring(*footprint, AccessKind::kFastGridWrite, z, i, j0, j0 + n - 1);
    }
  }
  Layer& fl = layers_[z];
  if (fl.dense) {
    uint64_t* row = fl.dense_wiring.data()
                    + static_cast<size_t>(i) * fl.pos_chunk.size() + j0;
    for (int k = 0; k < n; k++) {
      row[k] = (row[k] & ~mask) | (values[k] & mask);
    }
    return;
  }
  const int tc = fl.track_chunk[i];
  const int tracks = fl.chunk_first_track[tc + 1] - fl.chunk_first_track[tc];
  for (int j = j0; j < j0 + n;) {
    const int k = fl.pos_chunk[j];
    const int first = fl.chunk_first_pos[k];
    const int last = fl.chunk_first_pos[k + 1] - 1;
    const int end = std::min(j0 + n - 1, last);
    assignWords(fl.wiring[static_cast<size_t>(tc) * fl.pos_chunks + k],
                tracks,
                i - fl.chunk_first_track[tc],
                last - first + 1,
                j - first,
                values + (j - j0),
                end - j + 1,
                mask);
    j = end + 1;
  }
}

void FastGrid::writeVia(const int z,
                        const int i,
                        const int c0,
                        const uint64_t* values,
                        const int n,
                        const uint64_t mask)
{
  if (AccessFootprint* footprint = AccessFootprint::current())
      [[unlikely]] {
    if (n > 0) {
      recordVia(*footprint, AccessKind::kFastGridWrite, z, i, c0, c0 + n - 1);
    }
  }
  Layer& fl = layers_[z];
  if (fl.dense) {
    uint64_t* row = fl.dense_via.data()
                    + static_cast<size_t>(i) * fl.via_position.size() + c0;
    for (int k = 0; k < n; k++) {
      row[k] = (row[k] & ~mask) | (values[k] & mask);
    }
    return;
  }
  const int tc = fl.track_chunk[i];
  const int tracks = fl.chunk_first_track[tc + 1] - fl.chunk_first_track[tc];
  for (int c = c0; c < c0 + n;) {
    const int k = fl.via_chunk[c];
    const int first = fl.via_chunk_first[k];
    const int last = fl.via_chunk_first[k + 1] - 1;
    const int end = std::min(c0 + n - 1, last);
    assignWords(fl.via[static_cast<size_t>(tc) * fl.pos_chunks + k],
                tracks,
                i - fl.chunk_first_track[tc],
                last - first + 1,
                c - first,
                values + (c - c0),
                end - c + 1,
                mask);
    c = end + 1;
  }
}

uint64_t FastGrid::wiringWord(const int z, const int i, const int j) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordWiring(*footprint, AccessKind::kFastGridRead, z, i, j, j);
  }
  const Layer& fl = layers_[z];
  if (fl.dense) {
    return fl.dense_wiring[static_cast<size_t>(i) * fl.pos_chunk.size() + j];
  }
  const int k = fl.pos_chunk[j];
  const int tc = fl.track_chunk[i];
  return lookup(fl.wiring[static_cast<size_t>(tc) * fl.pos_chunks + k].get(),
                i - fl.chunk_first_track[tc],
                j - fl.chunk_first_pos[k]);
}

uint64_t FastGrid::viaWord(const int z, const int i, const int c) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordVia(*footprint, AccessKind::kFastGridRead, z, i, c, c);
  }
  const Layer& fl = layers_[z];
  if (fl.dense) {
    return fl.dense_via[static_cast<size_t>(i) * fl.via_position.size() + c];
  }
  const int k = fl.via_chunk[c];
  const int tc = fl.track_chunk[i];
  return lookup(fl.via[static_cast<size_t>(tc) * fl.pos_chunks + k].get(),
                i - fl.chunk_first_track[tc],
                c - fl.via_chunk_first[k]);
}

void FastGrid::assignWiring(const int z,
                            const int i,
                            const int j0,
                            const int j1,
                            const uint64_t word,
                            const uint64_t mask)
{
  if (AccessFootprint* footprint = AccessFootprint::current())
      [[unlikely]] {
    if (j0 <= j1) {
      recordWiring(*footprint, AccessKind::kFastGridWrite, z, i, j0, j1);
    }
  }
  Layer& fl = layers_[z];
  if (fl.dense) {
    uint64_t* row
        = fl.dense_wiring.data() + static_cast<size_t>(i) * fl.pos_chunk.size();
    for (int j = j0; j <= j1; j++) {
      row[j] = (row[j] & ~mask) | (word & mask);
    }
    return;
  }
  const int tc = fl.track_chunk[i];
  const int tracks = fl.chunk_first_track[tc + 1] - fl.chunk_first_track[tc];
  for (int j = j0; j <= j1;) {
    const int k = fl.pos_chunk[j];
    const int first = fl.chunk_first_pos[k];
    const int last = fl.chunk_first_pos[k + 1] - 1;
    const int end = std::min(j1, last);
    assign(fl.wiring[static_cast<size_t>(tc) * fl.pos_chunks + k],
           tracks,
           i - fl.chunk_first_track[tc],
           last - first + 1,
           j - first,
           end - first,
           word,
           mask);
    j = end + 1;
  }
}

void FastGrid::assignVia(const int z,
                         const int i,
                         const int c0,
                         const int c1,
                         const uint64_t word,
                         const uint64_t mask)
{
  if (AccessFootprint* footprint = AccessFootprint::current())
      [[unlikely]] {
    if (c0 <= c1) {
      recordVia(*footprint, AccessKind::kFastGridWrite, z, i, c0, c1);
    }
  }
  Layer& fl = layers_[z];
  if (fl.dense) {
    uint64_t* row = fl.dense_via.data()
                    + static_cast<size_t>(i) * fl.via_position.size();
    for (int c = c0; c <= c1; c++) {
      row[c] = (row[c] & ~mask) | (word & mask);
    }
    return;
  }
  const int tc = fl.track_chunk[i];
  const int tracks = fl.chunk_first_track[tc + 1] - fl.chunk_first_track[tc];
  for (int c = c0; c <= c1;) {
    const int k = fl.via_chunk[c];
    const int first = fl.via_chunk_first[k];
    const int last = fl.via_chunk_first[k + 1] - 1;
    const int end = std::min(c1, last);
    assign(fl.via[static_cast<size_t>(tc) * fl.pos_chunks + k],
           tracks,
           i - fl.chunk_first_track[tc],
           last - first + 1,
           c - first,
           end - first,
           word,
           mask);
    c = end + 1;
  }
}

bool FastGrid::edgeQuery(const int z,
                         const int i,
                         const int j,
                         const Kind edge_kind) const
{
  const int bit = edge_kind == kWireEdge ? kWireEdgeBit : kJogEdgeBit;
  return ((wiringWord(z, i, j) >> bit) & 1) != 0;
}

RipupLevel FastGrid::level(const int z,
                           const int i,
                           const int j,
                           const Kind kind,
                           const int wire_type,
                           LegalityCounters* counters) const
{
  return detail::levelOf(
      *this,
      z,
      i,
      j,
      kind,
      wire_type,
      kNoNet,
      counters,
      [this](int zz, int ii, int jj) { return wiringWord(zz, ii, jj); },
      [this](int zz, int ii, int cc) { return viaWord(zz, ii, cc); });
}

uint64_t FastGrid::lookupRun(const TileRuns* tile,
                             const int track,
                             const int index,
                             const int count,
                             int& lo,
                             int& hi)
{
  if (tile == nullptr) {
    lo = 0;
    hi = count - 1;
    return 0;
  }
  const uint32_t a = tile->track_first[track];
  const uint32_t b = tile->track_first[track + 1];
  if (a == b) {
    lo = 0;
    hi = count - 1;
    return 0;
  }
  const auto begin = tile->starts.begin() + a;
  const auto it = std::upper_bound(begin, tile->starts.begin() + b, index);
  const size_t r = (it - tile->starts.begin()) - 1;
  lo = tile->starts[r];
  hi = (r + 1 < b ? tile->starts[r + 1] : count) - 1;
  return tile->words[r];
}

uint64_t FastGrid::wiringRun(const int z,
                             const int i,
                             const int j,
                             int& lo,
                             int& hi) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordWiring(*footprint, AccessKind::kFastGridRead, z, i, j, j);
  }
  const Layer& fl = layers_[z];
  const int k = fl.pos_chunk[j];
  if (fl.dense) {
    return denseRun(denseWiringRow(z, i),
                    fl.chunk_first_pos[k],
                    fl.chunk_first_pos[k + 1] - 1,
                    j,
                    lo,
                    hi);
  }
  const int tc = fl.track_chunk[i];
  const int first = fl.chunk_first_pos[k];
  const uint64_t w
      = lookupRun(fl.wiring[static_cast<size_t>(tc) * fl.pos_chunks + k].get(),
                  i - fl.chunk_first_track[tc],
                  j - first,
                  fl.chunk_first_pos[k + 1] - first,
                  lo,
                  hi);
  lo += first;
  hi += first;
  return w;
}

uint64_t FastGrid::viaRun(const int z,
                          const int i,
                          const int c,
                          int& lo,
                          int& hi) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordVia(*footprint, AccessKind::kFastGridRead, z, i, c, c);
  }
  const Layer& fl = layers_[z];
  const int k = fl.via_chunk[c];
  if (fl.dense) {
    return denseRun(denseViaRow(z, i),
                    fl.via_chunk_first[k],
                    fl.via_chunk_first[k + 1] - 1,
                    c,
                    lo,
                    hi);
  }
  const int tc = fl.track_chunk[i];
  const int first = fl.via_chunk_first[k];
  const uint64_t w
      = lookupRun(fl.via[static_cast<size_t>(tc) * fl.pos_chunks + k].get(),
                  i - fl.chunk_first_track[tc],
                  c - first,
                  fl.via_chunk_first[k + 1] - first,
                  lo,
                  hi);
  lo += first;
  hi += first;
  return w;
}

// --- FastGridReader ----------------------------------------------------

void FastGridReader::reset(const FastGrid* grid, const FastGridOverlay* overlay)
{
  grid_ = grid;
  overlay_ = overlay != nullptr && overlay->owner != kNoNet ? overlay : nullptr;
  dense_layer_mask_ = 0;
  uint64_t ov_wiring_mask = 0;
  uint64_t ov_via_mask = 0;
  if (grid_ != nullptr) {
    const int nl = std::min(grid_->graph().numLayers(), 64);
    for (int z = 0; z < nl; ++z) {
      if (grid_->dense(z)) {
        dense_layer_mask_ |= (uint64_t{1} << z);
      }
      wiring_bounds_[z] = {std::numeric_limits<int32_t>::max(),
                           std::numeric_limits<int32_t>::min()};
      via_bounds_[z] = {std::numeric_limits<int32_t>::max(),
                        std::numeric_limits<int32_t>::min()};
    }
  }
  if (overlay_ != nullptr) {
    const int nw = std::min(static_cast<int>(overlay_->wiring.size()), 64);
    for (int z = 0; z < nw; ++z) {
      const FastGridOverlay::LayerData& ld = overlay_->wiring[z];
      if (!ld.empty()) {
        ov_wiring_mask |= (uint64_t{1} << z);
        wiring_bounds_[z] = {ld.min_track, ld.max_track};
      }
    }
    const int nv = std::min(static_cast<int>(overlay_->via.size()), 64);
    for (int z = 0; z < nv; ++z) {
      const FastGridOverlay::LayerData& ld = overlay_->via[z];
      if (!ld.empty()) {
        ov_via_mask |= (uint64_t{1} << z);
        via_bounds_[z] = {ld.min_track, ld.max_track};
      }
    }
  }
  fast_wiring_mask_ = dense_layer_mask_ & ~ov_wiring_mask;
  fast_via_mask_ = dense_layer_mask_ & ~ov_via_mask;
  for (Cursor& c : wiring_) {
    c.z = -1;
    c.row = nullptr;
    c.overlay_begin = nullptr;
    c.overlay_end = nullptr;
  }
  for (Cursor& c : via_) {
    c.z = -1;
    c.row = nullptr;
    c.overlay_begin = nullptr;
    c.overlay_end = nullptr;
  }
}

RipupLevel FastGridReader::level(const int z,
                                 const int i,
                                 const int j,
                                 const Kind kind,
                                 const int wire_type,
                                 LegalityCounters* counters)
{
  return detail::levelOf(
      *grid_,
      z,
      i,
      j,
      kind,
      wire_type,
      ignoredOwner(),
      counters,
      [this](int zz, int ii, int jj) { return wiringWord(zz, ii, jj); },
      [this](int zz, int ii, int cc) { return viaWord(zz, ii, cc); });
}

uint64_t FastGridReader::applyOverlay(const FastGridOverlay::Run* begin,
                                      const FastGridOverlay::Run* end,
                                      const int j,
                                      const uint64_t word,
                                      int& lo,
                                      int& hi)
{
  // First overlay run ending at or after j.
  const auto at = std::lower_bound(
      begin, end, j, [](const FastGridOverlay::Run& run, int x) {
        return run.hi < x;
      });
  if (at != end && at->lo <= j) {
    lo = std::max(lo, at->lo);
    hi = std::min(hi, at->hi);
    return at->word;
  }
  if (at != end) {
    hi = std::min(hi, at->lo - 1);
  }
  if (at != begin) {
    lo = std::max(lo, (at - 1)->hi + 1);
  }
  return word;
}

FastGrid::RunsView FastGrid::wiringRuns(const int z,
                                        const int i,
                                        const int j) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordWiring(*footprint, AccessKind::kFastGridRead, z, i, j, j);
  }
  const Layer& fl = layers_[z];
  const int k = fl.pos_chunk[j];
  const int tc = fl.track_chunk[i];
  RunsView v;
  v.first = fl.chunk_first_pos[k];
  v.count = fl.chunk_first_pos[k + 1] - v.first;
  if (fl.dense) {
    v.dense = denseWiringRow(z, i) + v.first;
    return v;
  }
  const TileRuns* t
      = fl.wiring[static_cast<size_t>(tc) * fl.pos_chunks + k].get();
  if (t != nullptr) {
    const int track = i - fl.chunk_first_track[tc];
    const uint32_t a = t->track_first[track];
    v.n = static_cast<int>(t->track_first[track + 1] - a);
    v.starts = t->starts.data() + a;
    v.words = t->words.data() + a;
  }
  return v;
}

FastGrid::RunsView FastGrid::viaRuns(const int z,
                                     const int i,
                                     const int c) const
{
  if (AccessFootprint* footprint = AccessFootprint::currentForRead())
      [[unlikely]] {
    recordVia(*footprint, AccessKind::kFastGridRead, z, i, c, c);
  }
  const Layer& fl = layers_[z];
  const int k = fl.via_chunk[c];
  const int tc = fl.track_chunk[i];
  RunsView v;
  v.first = fl.via_chunk_first[k];
  v.count = fl.via_chunk_first[k + 1] - v.first;
  if (fl.dense) {
    v.dense = denseViaRow(z, i) + v.first;
    return v;
  }
  const TileRuns* t = fl.via[static_cast<size_t>(tc) * fl.pos_chunks + k].get();
  if (t != nullptr) {
    const int track = i - fl.chunk_first_track[tc];
    const uint32_t a = t->track_first[track];
    v.n = static_cast<int>(t->track_first[track + 1] - a);
    v.starts = t->starts.data() + a;
    v.words = t->words.data() + a;
  }
  return v;
}

uint64_t FastGridReader::fillDense(Cursor& c,
                                   const FastGridOverlay::LayerData* layer_data,
                                   const uint64_t* row,
                                   const int z,
                                   const int i,
                                   const int j)
{
  // A new track: find its overlay runs once; the cursor keeps them.
  if (c.z != z || c.i != i) {
    c.z = z;
    c.i = i;
    c.run = -1;
    c.overlay_begin = nullptr;
    c.overlay_end = nullptr;
    if (layer_data != nullptr) {
      if (const FastGridOverlay::TrackSlice* slice = layer_data->findTrack(i)) {
        c.overlay_begin = layer_data->runs.data() + slice->begin;
        c.overlay_end = layer_data->runs.data() + slice->end;
      }
    }
  }
  if (c.overlay_begin == nullptr) {
    c.row = row;
    return row[j];
  }
  c.row = nullptr;
  const auto at = std::lower_bound(
      c.overlay_begin,
      c.overlay_end,
      j,
      [](const FastGridOverlay::Run& run, int x) { return run.hi < x; });
  if (at != c.overlay_end && at->lo <= j) {
    c.lo = at->lo;
    c.hi = at->hi;
    c.word = at->word;
    return c.word;
  }
  c.lo = j;
  c.hi = j;
  c.word = row[j];
  return c.word;
}

uint64_t FastGridReader::fillWiring(Cursor& c,
                                    const int z,
                                    const int i,
                                    const int j)
{
  const FastGridOverlay::LayerData* layer_data
      = overlay_ != nullptr ? overlay_->wiringLayer(z) : nullptr;
  if (grid_->dense(z)) {
    return fillDense(c, layer_data, grid_->denseWiringRow(z, i), z, i, j);
  }
  c.row = nullptr;
  c.overlay_begin = nullptr;
  c.overlay_end = nullptr;
  // Same track and tile: the next run, or a search in the cached runs.
  if (c.z == z && c.i == i && c.run >= 0 && j >= c.runs.first
      && j < c.runs.first + c.runs.count) {
    const FastGrid::RunsView& v = c.runs;
    const int x = j - v.first;
    int r = c.run;
    if (r + 1 < v.n && x >= v.starts[r + 1]
        && (r + 2 >= v.n || x < v.starts[r + 2])) {
      r++;
    } else if (r > 0 && x < v.starts[r] && x >= v.starts[r - 1]) {
      r--;
    } else {
      r = static_cast<int>(std::upper_bound(v.starts, v.starts + v.n, x)
                           - v.starts)
          - 1;
    }
    c.run = r;
    c.lo = v.first + v.starts[r];
    c.hi = v.first + (r + 1 < v.n ? v.starts[r + 1] : v.count) - 1;
    c.word = v.words[r];
    return c.word;
  }
  const FastGridOverlay::TrackSlice* slice
      = layer_data != nullptr ? layer_data->findTrack(i) : nullptr;
  if (slice == nullptr) {
    c.z = z;
    c.i = i;
    c.runs = grid_->wiringRuns(z, i, j);
    const FastGrid::RunsView& v = c.runs;
    if (v.n == 0) {
      c.run = -1;
      c.lo = v.first;
      c.hi = v.first + v.count - 1;
      c.word = 0;
      return 0;
    }
    const int x = j - v.first;
    const int r = static_cast<int>(std::upper_bound(v.starts, v.starts + v.n, x)
                                   - v.starts)
                  - 1;
    c.run = r;
    c.lo = v.first + v.starts[r];
    c.hi = v.first + (r + 1 < v.n ? v.starts[r + 1] : v.count) - 1;
    c.word = v.words[r];
    return c.word;
  }
  int lo;
  int hi;
  uint64_t w = grid_->wiringRun(z, i, j, lo, hi);
  w = applyOverlay(layer_data->runs.data() + slice->begin,
                   layer_data->runs.data() + slice->end,
                   j,
                   w,
                   lo,
                   hi);
  c.z = z;
  c.i = i;
  c.lo = lo;
  c.hi = hi;
  c.word = w;
  c.run = -1;
  return w;
}

uint64_t FastGridReader::fillVia(Cursor& c,
                                 const int z,
                                 const int i,
                                 const int v)
{
  const FastGridOverlay::LayerData* layer_data
      = overlay_ != nullptr ? overlay_->viaLayer(z) : nullptr;
  if (grid_->dense(z)) {
    return fillDense(c, layer_data, grid_->denseViaRow(z, i), z, i, v);
  }
  c.row = nullptr;
  c.overlay_begin = nullptr;
  c.overlay_end = nullptr;
  // Same track and tile: the next run, or a search in the cached runs.
  if (c.z == z && c.i == i && c.run >= 0 && v >= c.runs.first
      && v < c.runs.first + c.runs.count) {
    const FastGrid::RunsView& rv = c.runs;
    const int x = v - rv.first;
    int r = c.run;
    if (r + 1 < rv.n && x >= rv.starts[r + 1]
        && (r + 2 >= rv.n || x < rv.starts[r + 2])) {
      r++;
    } else if (r > 0 && x < rv.starts[r] && x >= rv.starts[r - 1]) {
      r--;
    } else {
      r = static_cast<int>(std::upper_bound(rv.starts, rv.starts + rv.n, x)
                           - rv.starts)
          - 1;
    }
    c.run = r;
    c.lo = rv.first + rv.starts[r];
    c.hi = rv.first + (r + 1 < rv.n ? rv.starts[r + 1] : rv.count) - 1;
    c.word = rv.words[r];
    return c.word;
  }
  const FastGridOverlay::TrackSlice* slice
      = layer_data != nullptr ? layer_data->findTrack(i) : nullptr;
  if (slice == nullptr) {
    c.z = z;
    c.i = i;
    c.runs = grid_->viaRuns(z, i, v);
    const FastGrid::RunsView& rv = c.runs;
    if (rv.n == 0) {
      c.run = -1;
      c.lo = rv.first;
      c.hi = rv.first + rv.count - 1;
      c.word = 0;
      return 0;
    }
    const int x = v - rv.first;
    const int r
        = static_cast<int>(std::upper_bound(rv.starts, rv.starts + rv.n, x)
                           - rv.starts)
          - 1;
    c.run = r;
    c.lo = rv.first + rv.starts[r];
    c.hi = rv.first + (r + 1 < rv.n ? rv.starts[r + 1] : rv.count) - 1;
    c.word = rv.words[r];
    return c.word;
  }
  int lo;
  int hi;
  uint64_t w = grid_->viaRun(z, i, v, lo, hi);
  w = applyOverlay(layer_data->runs.data() + slice->begin,
                   layer_data->runs.data() + slice->end,
                   v,
                   w,
                   lo,
                   hi);
  c.z = z;
  c.i = i;
  c.lo = lo;
  c.hi = hi;
  c.word = w;
  c.run = -1;
  return w;
}

void FastGrid::setLevel(const size_t v,
                        const Kind kind,
                        const int wire_type,
                        const RipupLevel level)
{
  int z, i, j;
  graph_->decode(v, z, i, j);
  if (kind == kCutUp) {
    const int c = layers_[z].via_index[j];
    if (c >= 0) {
      const int shift = viaShift(wire_type, 0);
      assignVia(z, i, c, c, uint64_t{level} << shift, uint64_t{7} << shift);
    }
    return;
  }
  const int k = wiringKindIndex(kind);
  if (k < 0) {
    return;
  }
  const int shift = wiringShift(wire_type, k);
  assignWiring(z, i, j, j, uint64_t{level} << shift, uint64_t{7} << shift);
}

void FastGrid::setEdgeQuery(const size_t v,
                            const Kind edge_kind,
                            const bool query)
{
  int z, i, j;
  graph_->decode(v, z, i, j);
  const uint64_t bit = uint64_t{1}
                       << (edge_kind == kWireEdge ? kWireEdgeBit : kJogEdgeBit);
  assignWiring(z, i, j, j, query ? bit : 0, bit);
}

void FastGrid::bumpHistory(const size_t v)
{
  if (AccessFootprint* footprint = AccessFootprint::current()) [[unlikely]] {
    int z, i, j;
    graph_->decode(v, z, i, j);
    recordWiring(*footprint, AccessKind::kFastGridWrite, z, i, j, j);
  }
  uint16_t& h = history_[v];
  if (h < 0xffff) {
    h++;
  }
}

size_t FastGrid::bytes(const std::vector<std::unique_ptr<TileRuns>>& tiles)
{
  size_t n = tiles.capacity() * sizeof(tiles[0]);
  for (const auto& t : tiles) {
    if (t) {
      n += sizeof(TileRuns) + t->track_first.capacity() * sizeof(uint32_t)
           + t->starts.capacity() * sizeof(uint16_t)
           + t->words.capacity() * sizeof(uint64_t);
    }
  }
  return n;
}

void FastGrid::compact()
{
  for (Layer& fl : layers_) {
    for (auto* tiles : {&fl.wiring, &fl.via}) {
      for (auto& t : *tiles) {
        if (t) {
          t->starts.shrink_to_fit();
          t->words.shrink_to_fit();
        }
      }
    }
  }
}

uint64_t FastGrid::denseRun(const uint64_t* row,
                            const int first,
                            const int last,
                            const int x,
                            int& lo,
                            int& hi)
{
  const uint64_t w = row[x];
  lo = x;
  while (lo > first && row[lo - 1] == w) {
    lo--;
  }
  hi = x;
  while (hi < last && row[hi + 1] == w) {
    hi++;
  }
  return w;
}

void FastGrid::denseStatistics(const Layer& fl,
                               const std::vector<uint64_t>& words,
                               const int positions,
                               const std::vector<int>& chunk_first,
                               const int chunks,
                               int64_t& intervals,
                               int64_t* marked) const
{
  // As the run encoding: per track and tile chunk the maximal runs, at
  // least one (an empty or all-zero chunk is one interval); marked edges
  // count the runs whose word has an edge bit.
  const int tracks = static_cast<int>(fl.track_chunk.size());
  for (int i = 0; i < tracks; i++) {
    const uint64_t* row = words.data() + static_cast<size_t>(i) * positions;
    for (int k = 0; k < chunks; k++) {
      const int a = chunk_first[k];
      const int b = chunk_first[k + 1];
      int64_t runs = 0;
      for (int x = a; x < b; x++) {
        if (x == a || row[x] != row[x - 1]) {
          runs++;
          if (marked != nullptr && (row[x] & kEdgeBits) != 0) {
            (*marked)++;
          }
        }
      }
      intervals += std::max<int64_t>(1, runs);
    }
  }
}

size_t FastGrid::denseBytes(const int z) const
{
  const Layer& fl = layers_[z];
  return (fl.track_chunk.size() * fl.pos_chunk.size()
          + fl.track_chunk.size() * fl.via_position.size())
         * sizeof(uint64_t);
}

void FastGrid::setDense(const int z, const bool dense)
{
  Layer& fl = layers_[z];
  if (fl.dense == dense) {
    return;
  }
  const int tracks = static_cast<int>(fl.track_chunk.size());
  const int np = static_cast<int>(fl.pos_chunk.size());
  const int nv = static_cast<int>(fl.via_position.size());
  if (dense) {
    std::vector<uint64_t> wiring(static_cast<size_t>(tracks) * np);
    std::vector<uint64_t> via(static_cast<size_t>(tracks) * nv);
    // Tiles are allocated on their first non-zero word: without tiles the
    // layer is all zero.
    const bool empty = std::ranges::none_of(fl.wiring, [](const auto& t) {
      return t != nullptr;
    }) && std::ranges::none_of(fl.via, [](const auto& t) {
      return t != nullptr;
    });
    for (int i = 0; i < tracks && !empty; i++) {
      for (int j = 0; j < np; j++) {
        wiring[static_cast<size_t>(i) * np + j] = wiringWord(z, i, j);
      }
      for (int c = 0; c < nv; c++) {
        via[static_cast<size_t>(i) * nv + c] = viaWord(z, i, c);
      }
    }
    for (auto& t : fl.wiring) {
      t.reset();
    }
    for (auto& t : fl.via) {
      t.reset();
    }
    fl.dense_wiring = std::move(wiring);
    fl.dense_via = std::move(via);
    fl.dense = true;
    return;
  }
  std::vector<uint64_t> wiring = std::move(fl.dense_wiring);
  std::vector<uint64_t> via = std::move(fl.dense_via);
  fl.dense_wiring = {};
  fl.dense_via = {};
  fl.dense = false;
  for (int i = 0; i < tracks; i++) {
    if (np > 0) {
      writeWiring(z, i, 0, wiring.data() + static_cast<size_t>(i) * np, np,
                  ~uint64_t{0});
    }
    if (nv > 0) {
      writeVia(z, i, 0, via.data() + static_cast<size_t>(i) * nv, nv,
               ~uint64_t{0});
    }
  }
}

FastGrid::Statistics FastGrid::statistics() const
{
  Statistics s;
  for (size_t z = 0; z < layers_.size(); z++) {
    const Layer& fl = layers_[z];
    const TrackLayer& l = graph_->layers[z];
    s.vertices += static_cast<int64_t>(l.numTracks()) * l.numPositions();
    s.via_vertices
        += static_cast<int64_t>(l.numTracks()) * fl.via_position.size();
    if (fl.dense) {
      const size_t dense = (fl.dense_wiring.capacity() + fl.dense_via.capacity())
                           * sizeof(uint64_t);
      s.dense_layers++;
      s.dense_bytes += dense;
      s.bytes += dense
                 + (fl.pos_chunk.capacity() + fl.track_chunk.capacity()
                    + fl.via_index.capacity() + fl.via_position.capacity()
                    + fl.via_chunk.capacity())
                       * sizeof(int);
      denseStatistics(fl,
                      fl.dense_wiring,
                      static_cast<int>(fl.pos_chunk.size()),
                      fl.chunk_first_pos,
                      fl.pos_chunks,
                      s.wiring_intervals,
                      &s.marked_edges);
      if (z + 1 < layers_.size()) {
        denseStatistics(fl,
                        fl.dense_via,
                        static_cast<int>(fl.via_position.size()),
                        fl.via_chunk_first,
                        fl.pos_chunks,
                        s.via_intervals,
                        nullptr);
      }
      continue;
    }
    s.bytes += bytes(fl.wiring) + bytes(fl.via)
               + (fl.pos_chunk.capacity() + fl.track_chunk.capacity()
                  + fl.via_index.capacity() + fl.via_position.capacity()
                  + fl.via_chunk.capacity())
                     * sizeof(int);
    // A track of a tile without runs is one all-zero interval.
    auto count = [&](const std::vector<std::unique_ptr<TileRuns>>& tiles,
                     int64_t& intervals,
                     bool marks) {
      for (int tc = 0; tc < fl.track_chunks; tc++) {
        const int tracks
            = fl.chunk_first_track[tc + 1] - fl.chunk_first_track[tc];
        for (int k = 0; k < fl.pos_chunks; k++) {
          const TileRuns* t
              = tiles.empty()
                    ? nullptr
                    : tiles[static_cast<size_t>(tc) * fl.pos_chunks + k].get();
          if (t == nullptr) {
            intervals += tracks;
            continue;
          }
          s.tiles++;
          for (int r = 0; r < tracks; r++) {
            intervals += std::max<uint32_t>(
                1, t->track_first[r + 1] - t->track_first[r]);
          }
          if (marks) {
            for (const uint64_t w : t->words) {
              s.marked_edges += (w & kEdgeBits) != 0;
            }
          }
        }
      }
    };
    count(fl.wiring, s.wiring_intervals, true);
    if (!fl.via.empty()) {
      count(fl.via, s.via_intervals, false);
    }
  }
  s.bytes += history_.size() * (sizeof(size_t) + sizeof(uint16_t) + 16);
  return s;
}

}  // namespace drt::br
