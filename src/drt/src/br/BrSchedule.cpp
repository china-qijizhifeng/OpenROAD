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
#include <string>
#include <utility>
#include <vector>

#include "br/BrAccessFootprint.h"
#include "br/BrBusyThreads.h"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrTailPipeline.h"
#include "db/obj/frBlock.h"
#include "db/obj/frGuide.h"
#include "db/obj/frNet.h"
#include "db/tech/frViaDef.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

br::TileBox BonnRouteDRImpl::netCoreTileBox(const NetData& net) const
{
  frBlock* block = design_->getTopBlock();
  br::TileBox box;
  box.xhi = box.yhi = -1;
  auto add = [&box](int x, int y) {
    box.xlo = std::min(box.xlo, x);
    box.ylo = std::min(box.ylo, y);
    box.xhi = std::max(box.xhi, x);
    box.yhi = std::max(box.yhi, y);
  };
  for (const auto& guide : net.net->getGuides()) {
    const odb::Point a = block->getGCellIdx(guide->getBeginPoint());
    const odb::Point b = block->getGCellIdx(guide->getEndPoint());
    add(a.x(), a.y());
    add(b.x(), b.y());
  }
  for (const Term& term : net.terms) {
    for (const AccessOption& o : term.options) {
      const auto [x, y] = graph_.point(o.vertex);
      add(tileX(x), tileY(y));
    }
  }
  // Pins are removed and reinserted while the net is connected (Sec. 4.4).
  for (const RShape& pin : net.pins) {
    add(tileX(pin.rect.xMin()), tileY(pin.rect.yMin()));
    add(tileX(pin.rect.xMax()), tileY(pin.rect.yMax()));
  }
  return box;
}

int BonnRouteDRImpl::netTopLayer(const NetData& net) const
{
  const int num_z = graph_.numLayers();
  // Routing area (buildRegion, buildPathRegion): guide and option layers
  // plus layer_dilation.
  int top = -1;
  for (const auto& tile : net.guide_tiles) {
    top = std::max(top, tile[0]);
  }
  for (const Term& term : net.terms) {
    for (const AccessOption& option : term.options) {
      top = std::max(top, option.z);
    }
  }
  if (top < 0) {
    return num_z - 1;
  }
  return std::min(top + params_.layer_dilation, num_z - 1);
}

int BonnRouteDRImpl::netAccessTopLayer(const NetData& net) const
{
  const int num_z = graph_.numLayers();
  int top = 0;
  for (const RShape& pin : net.pins) {
    if (pin.layer >= 0 && pin.layer < static_cast<int>(z_of_fr_.size())
        && z_of_fr_[pin.layer] >= 0) {
      top = std::max(top, z_of_fr_[pin.layer] + 1);
    }
  }
  return std::min(top, num_z - 1);
}

int BonnRouteDRImpl::netHaloTiles(const NetData& net) const
{
  const int top = netTopLayer(net);
  const int access_top = netAccessTopLayer(net);
  return net.wide_shapes ? std::max(area_halo_tiles_[top],
                                    access_halo_tiles_[access_top])
                         : std::max(narrow_area_halo_tiles_[top],
                                    narrow_access_halo_tiles_[access_top]);
}

void BonnRouteDRImpl::netTileBox(const NetData& net,
                             int& xlo,
                             int& ylo,
                             int& xhi,
                             int& yhi) const
{
  const br::TileBox core = netCoreTileBox(net);
  // Corridor width, retry dilation and the routing-space interaction halo
  // (Sec. 5.1).
  const int halo
      = params_.guide_dilation + params_.retry_dilation + netHaloTiles(net);
  xlo = core.xlo - halo;
  ylo = core.ylo - halo;
  xhi = core.xhi + halo;
  yhi = core.yhi + halo;
}

br::TileBox BonnRouteDRImpl::netAreaTileBox(const NetData& net,
                                        const int dilation) const
{
  br::TileBox box = netCoreTileBox(net);
  const int margin = params_.guide_dilation + dilation + netHaloTiles(net);
  box.xlo = std::max(box.xlo - margin, 0);
  box.ylo = std::max(box.ylo - margin, 0);
  box.xhi = std::min(box.xhi + margin, tiles_x_ - 1);
  box.yhi = std::min(box.yhi + margin, tiles_y_ - 1);
  return box;
}

br::TileBox BonnRouteDRImpl::netClippedTileBox(const NetData& net) const
{
  br::TileBox box;
  netTileBox(net, box.xlo, box.ylo, box.xhi, box.yhi);
  box.xlo = std::max(box.xlo, 0);
  box.ylo = std::max(box.ylo, 0);
  box.xhi = std::min(box.xhi, tiles_x_ - 1);
  box.yhi = std::min(box.yhi, tiles_y_ - 1);
  return box;
}

br::TileBox BonnRouteDRImpl::speculativeTileBox(const NetData& net) const
{
  br::TileBox box = netClippedTileBox(net);
  if (params_.tail_regenerate_access == 0 || !params_.offtrack_access) {
    return box;
  }
  const int64_t tile = std::max<int64_t>(1, std::min(tile_dx_, tile_dy_));
  const int access_top = netAccessTopLayer(net);
  const frCoord pitch
      = layers_[std::min(access_top, static_cast<int>(layers_.size()) - 1)]
            .pitch;
  // Dynamic regeneration searches 2 pitches farther than offtrack_radius.
  const int64_t extra_dist = static_cast<int64_t>(params_.offtrack_radius + 2)
                             * std::max<frCoord>(1, pitch);
  const int extra_tiles
      = static_cast<int>(std::max<int64_t>(1, (extra_dist + tile - 1) / tile));
  box.xlo = std::max(box.xlo - extra_tiles, 0);
  box.ylo = std::max(box.ylo - extra_tiles, 0);
  box.xhi = std::min(box.xhi + extra_tiles, tiles_x_ - 1);
  box.yhi = std::min(box.yhi + extra_tiles, tiles_y_ - 1);
  return box;
}

void BonnRouteDRImpl::routeParallel(const std::vector<int>& order,
                                std::vector<int>& failed)
{
  // Batches of nets whose tile boxes are pairwise disjoint are routed in
  // parallel against the committed state, then committed in net order.
  // Batch composition does not depend on the thread count.
  std::vector<uint32_t> stamp(static_cast<size_t>(tiles_x_) * tiles_y_, 0);
  uint32_t round = 0;
  std::vector<std::array<int, 4>> boxes(nets_.size());
  for (const int id : order) {
    auto& b = boxes[id];
    netTileBox(nets_[id], b[0], b[1], b[2], b[3]);
    b[0] = std::max(b[0], 0);
    b[1] = std::max(b[1], 0);
    b[2] = std::min(b[2], tiles_x_ - 1);
    b[3] = std::min(b[3], tiles_y_ - 1);
  }
  std::vector<int> pending = order;
  std::vector<int> batch;
  std::vector<int> next;
  std::vector<char> ok;
  const int threads = static_cast<int>(workers_.size());
  while (!pending.empty()) {
    round++;
    batch.clear();
    next.clear();
    for (const int id : pending) {
      const auto [xlo, ylo, xhi, yhi] = boxes[id];
      bool free = true;
      for (int x = xlo; x <= xhi && free; x++) {
        for (int y = ylo; y <= yhi; y++) {
          if (stamp[static_cast<size_t>(x) * tiles_y_ + y] == round) {
            free = false;
            break;
          }
        }
      }
      if (!free) {
        next.push_back(id);
        continue;
      }
      for (int x = xlo; x <= xhi; x++) {
        for (int y = ylo; y <= yhi; y++) {
          stamp[static_cast<size_t>(x) * tiles_y_ + y] = round;
        }
      }
      batch.push_back(id);
    }
    ok.assign(batch.size(), 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (int k = 0; k < static_cast<int>(batch.size()); k++) {
      Worker& w = workers_[omp_get_thread_num()];
      NetData& net = nets_[batch[k]];
      ok[k] = connect(net, false, w);
    }
    for (size_t k = 0; k < batch.size(); k++) {
      NetData& net = nets_[batch[k]];
      if (ok[k]) {
        commitNet(net);
        // Sec. 4.4: reservations of connected components are released.
        setReservations(net, false);
      } else {
        net.wires.clear();
        net.vias.clear();
        failed.push_back(net.id);
      }
    }
    pending.swap(next);
  }
}

void BonnRouteDRImpl::partitionRegions(
    const std::vector<int>& nets,
    const std::vector<std::array<int, 4>>& boxes,
    const int count,
    const bool shifted,
    std::vector<std::array<int, 4>>& regions) const
{
  // Columns, then rows within each column, at weighted quantiles of the
  // pending nets' box centres, so the estimated workload (box half
  // perimeter) per region is balanced. Shifted partitions cut halfway
  // between the previous cuts, so nets crossing an earlier border fit.
  regions.clear();
  const double aspect = static_cast<double>(tiles_x_) / tiles_y_;
  const int kx = std::clamp(
      static_cast<int>(std::lround(std::sqrt(count * aspect))), 1, count);
  const int ky = std::max(1, (count + kx - 1) / kx);
  auto weight = [&](int id) {
    const auto& b = boxes[id];
    return static_cast<double>(b[2] - b[0] + b[3] - b[1] + 2);
  };
  auto cuts = [&](std::vector<std::pair<int, double>>& items,
                  int parts,
                  int lo,
                  int hi) {
    std::ranges::sort(items);
    double total = 0;
    for (const auto& item : items) {
      total += item.second;
    }
    std::vector<int> result{lo};
    double sum = 0;
    size_t k = 0;
    for (int part = 1; part <= parts; part++) {
      const double q = (shifted ? part - 0.5 : part) / parts;
      if (part == parts && !shifted) {
        break;
      }
      while (k < items.size() && sum + items[k].second <= q * total) {
        sum += items[k].second;
        k++;
      }
      const int c = k < items.size() ? items[k].first : hi + 1;
      if (c > result.back() && c <= hi) {
        result.push_back(c);
      }
    }
    result.push_back(hi + 1);
    return result;
  };
  std::vector<std::pair<int, double>> xs;
  for (const int id : nets) {
    xs.emplace_back((boxes[id][0] + boxes[id][2]) / 2, weight(id));
  }
  const std::vector<int> xcuts = cuts(xs, kx, 0, tiles_x_ - 1);
  for (size_t c = 0; c + 1 < xcuts.size(); c++) {
    const int x0 = xcuts[c];
    const int x1 = xcuts[c + 1] - 1;
    std::vector<std::pair<int, double>> ys;
    for (const int id : nets) {
      const int cx = (boxes[id][0] + boxes[id][2]) / 2;
      if (cx >= x0 && cx <= x1) {
        ys.emplace_back((boxes[id][1] + boxes[id][3]) / 2, weight(id));
      }
    }
    const std::vector<int> ycuts = cuts(ys, ky, 0, tiles_y_ - 1);
    for (size_t r = 0; r + 1 < ycuts.size(); r++) {
      regions.push_back({x0, ycuts[r], x1, ycuts[r + 1] - 1});
    }
  }
}

void BonnRouteDRImpl::routeSpeculative(const std::vector<int>& order,
                                   std::vector<int>& failed,
                                   const char* stage)
{
  const int threads
      = params_.tail_threads > 0
            ? std::min(params_.tail_threads, static_cast<int>(workers_.size()))
            : static_cast<int>(workers_.size());
  // Nets over the effort budget are routed after all others, in net order,
  // in a second pass without a budget.
  std::vector<int> deferred;
  std::vector<int> none;
  const int64_t budget = params_.tail_defer_settled;
  const bool scheduled = params_.tail_lookahead || params_.tail_pipeline;
  auto pass = [&](const std::vector<int>& nets,
                  std::vector<int>& over,
                  const std::string& name,
                  const int64_t settled) {
    if (scheduled) {
      routeSpeculativePipeline(nets, failed, over, name, threads, settled);
    } else {
      routeSpeculativeBatches(nets, failed, over, name, threads, settled);
    }
  };
  const int64_t first = params_.tail_first_settled;
  if (first > 0 && (budget == 0 || first < budget)) {
    // Staged budgets: short searches first, the nets over the first budget
    // again with the stage's budget, in net order.
    std::vector<int> longer;
    pass(order, longer, stage, first);
    if (longer.empty()) {
      return;
    }
    pass(longer, deferred, std::string(stage) + " long searches", budget);
  } else {
    pass(order, deferred, stage, budget);
  }
  if (deferred.empty()) {
    return;
  }
  if (!params_.tail_deferred_pass) {
    // To the rip-up phase, in net order.
    failed.insert(failed.end(), deferred.begin(), deferred.end());
    return;
  }
  const std::string late = std::string(stage) + " deferred";
  const int64_t late_budget = params_.tail_deferred_settled;
  // tail_deferred_batch: the pass's own batch size.
  const int stage_batch = params_.tail_batch;
  if (params_.tail_deferred_batch > 0) {
    params_.tail_batch = params_.tail_deferred_batch;
  }
  if (scheduled) {
    routeSpeculativePipeline(
        deferred, failed, none, late, threads, late_budget);
  } else {
    routeSpeculativeBatches(
        deferred, failed, none, late, threads, late_budget);
  }
  params_.tail_batch = stage_batch;
  // Over the deferred pass's budget: to the rip-up phase.
  failed.insert(failed.end(), none.begin(), none.end());
}

br::TailBatchPolicy BonnRouteDRImpl::tailBatchPolicy() const
{
  // tail_batch_max: start at tail_batch, grow up to tail_batch_max.
  if (params_.tail_batch_max > params_.tail_batch && params_.tail_batch > 0) {
    const int low = params_.tail_batch_min > 0
                        ? std::min(params_.tail_batch_min, params_.tail_batch)
                        : params_.tail_batch;
    return {params_.tail_batch_max,
            low,
            params_.tail_batch_high,
            params_.tail_batch_low,
            params_.tail_batch};
  }
  return {params_.tail_batch,
          params_.tail_batch_min,
          params_.tail_batch_high,
          params_.tail_batch_low};
}

void BonnRouteDRImpl::routeSpeculativeBatches(const std::vector<int>& order,
                                          std::vector<int>& failed,
                                          std::vector<int>& deferred,
                                          const std::string& stage,
                                          const int threads,
                                          const int64_t budget)
{
  const size_t batch_size = static_cast<size_t>(params_.tail_batch);
  br::TailBatchSizes sizes(tailBatchPolicy());
  // Retries of the previous batch at the queue's front: all join the batch.
  size_t pending_retries = 0;
  int64_t previous_attempts = 0;
  int64_t previous_conflicts = 0;
  int64_t smallest_batch = 0;
  int64_t largest_batch = 0;
  std::deque<int> queue(order.begin(), order.end());
  std::vector<int> batch;
  std::vector<char> ok;
  std::vector<double> busy;
  std::vector<int64_t> settled;
  std::vector<char> over;
  // keep_partial: progress of the failed attempts of the batch.
  std::vector<PartialState> batch_progress;
  int64_t deferred_count = 0;
  // Outcome statistics of the pass (log only).
  br::TailOutcomes tail_outcome;
  std::vector<int> slots;
  std::vector<double> estimate;
  std::vector<RShape> shapes;
  int64_t batches = 0;
  int64_t conflicts = 0;
  int64_t nets = 0;
  int64_t checked = 0;
  double commit_seconds = 0;
  double check_seconds = 0;
  double flush_seconds = 0;
  double wall_total = 0;
  double busy_total = 0;
  // Balance of the batches: the longest search of each batch, the thread
  // time idle at the batch barriers, and every search time of the stage.
  double longest_total = 0;
  double idle_total = 0;
  std::vector<double> search_times;
  while (!queue.empty()) {
    batch.clear();
    if (batches > 0) {
      sizes.record(
          static_cast<int>(batches) - 1, previous_attempts, previous_conflicts);
    }
    const size_t size = std::max<size_t>(
        pending_retries, static_cast<size_t>(sizes.size(batches)));
    while (!queue.empty() && batch.size() < size) {
      batch.push_back(queue.front());
      queue.pop_front();
    }
    smallest_batch = smallest_batch == 0
                         ? static_cast<int64_t>(batch.size())
                         : std::min<int64_t>(smallest_batch, batch.size());
    largest_batch = std::max<int64_t>(largest_batch, batch.size());
    ok.assign(batch.size(), 0);
    busy.assign(batch.size(), 0);
    settled.assign(batch.size(), 0);
    over.assign(batch.size(), 0);
    batch_progress.assign(batch.size(), PartialState{});
    // Searches in dispatch order: by default the largest estimated effort
    // first, so a long search does not start last. Every search reads the
    // same routing space, so the order only changes the batch wall time.
    slots.resize(batch.size());
    std::iota(slots.begin(), slots.end(), 0);
    if (params_.tail_order) {
      estimate.resize(batch.size());
      for (size_t k = 0; k < batch.size(); k++) {
        estimate[k] = tailSearchEstimate(nets_[batch[k]]);
      }
      std::ranges::stable_sort(
          slots, [&](int a, int b) { return estimate[a] > estimate[b]; });
    }
    const double wall_start = omp_get_wtime();
    // Nothing writes the routing space while the batch is searched.
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (int i = 0; i < static_cast<int>(batch.size()); i++) {
      const int k = slots[i];
      Worker& w = workers_[omp_get_thread_num()];
      const double start = omp_get_wtime();
      const int64_t settled_before = w.settled;
      const br::TileBox tail_box = speculativeTileBox(nets_[batch[k]]);
      const br::AccessFootprintScope footprint_scope(
          params_.partition_check ? &w.footprint : nullptr);
      if (params_.partition_check) {
        beginFootprint(w, nets_[batch[k]], kPhaseTailSearch, tail_box);
      }
      w.speculative = true;
      if (params_.tail_regenerate_access > 0) {
        w.access_box = &tail_box;
        w.access_box_dilation = params_.retry_dilation;
      }
      w.effort_budget = budget;
      w.effort_start = w.settled;
      w.effort_exceeded = false;
      ok[k] = connect(nets_[batch[k]], false, w);
      over[k] = !ok[k] && w.effort_exceeded;
      if (!ok[k] && params_.keep_partial
          && progressAdds(nets_[batch[k]], w.progress)) {
        batch_progress[k] = std::move(w.progress);
      }
      w.effort_budget = 0;
      w.effort_exceeded = false;
      w.access_box = nullptr;
      w.access_box_dilation = 0;
      w.speculative = false;
      settled[k] = w.settled - settled_before;
      if (params_.partition_check) {
        endFootprint(w, nets_[batch[k]], nullptr);
      }
      busy[k] = omp_get_wtime() - start;
    }
    const double wall = omp_get_wtime() - wall_start;
    wall_total += wall;
    double batch_busy = 0;
    double longest = 0;
    for (const double b : busy) {
      batch_busy += b;
      longest = std::max(longest, b);
      search_times.push_back(b);
    }
    busy_total += batch_busy;
    longest_total += longest;
    idle_total += wall * threads - batch_busy;
    debugPrint(logger_,
               utl::DRT,
               "bonnroute_tail",
               1,
               "tail batch {} nets {} wall_ms {:.3f} longest_ms {:.3f} "
               "busy_ms {:.3f}",
               batches,
               batch.size(),
               1e3 * wall,
               1e3 * longest,
               1e3 * batch_busy);
    // Commit in net order. Each route was legal on the routing space at the
    // start of the batch, so only commits earlier in the batch can conflict
    // with it. The first committed net of a batch is never checked, which
    // guarantees progress.
    // Only shapes within the interaction distance of a shape committed
    // earlier in the batch can conflict: nets whose bounding boxes stay
    // farther apart skip the exact check.
    const double commit_start = omp_get_wtime();
    // The reservation releases of the whole batch are flushed together
    // after its commits. No search runs before the flush, inserts take the
    // maximum with stored levels, and the flush recomputes every removal
    // candidate exactly against the current shape grid, so the fast grid
    // is exact again before the next batch is searched.
    br::FastGridBuilder::PendingRemovals released;
    std::vector<int> retry;
    std::vector<odb::Rect> committed_boxes;
    for (size_t k = 0; k < batch.size(); k++) {
      NetData& net = nets_[batch[k]];
      // Per-net trace: 0 failed, 1 committed, 2 conflict, 3 deferred (over
      // the effort budget); exact check run.
      int outcome = 0;
      bool exact = false;
      // partition_check: the decision and commit of the net, recorded on
      // the first worker (no search runs during the commits).
      Worker& commit_worker = workers_.front();
      // keep_partial: a failed attempt that closed connections commits
      // them like a route (checked against the batch's commits).
      const bool partial = !ok[k] && batch_progress[k].valid;
      const bool writes = ok[k] || partial;
      const br::AccessFootprintScope footprint_scope(
          params_.partition_check && writes ? &commit_worker.footprint
                                            : nullptr);
      if (params_.partition_check && writes) {
        beginFootprint(
            commit_worker, net, kPhaseTailCommit, speculativeTileBox(net));
        commit_worker.footprint.setStep(kStepCommit);
      }
      auto unrouted = [&]() {
        tail_outcome.unrouted(over[k] != 0, outcome == 4);
        if (over[k]) {
          deferred.push_back(net.id);
          deferred_count++;
          outcome = 3;
        } else {
          failed.push_back(net.id);
        }
      };
      if (!writes) {
        net.wires.clear();
        net.vias.clear();
        tail_outcome.decided(br::TailPipeline::Decision::kFailed, false);
        tail_outcome.unrouted(over[k] != 0, false);
        if (over[k]) {
          deferred.push_back(net.id);
          deferred_count++;
          outcome = 3;
        } else {
          failed.push_back(net.id);
        }
      } else {
        bool clash = false;
        if (!committed_boxes.empty()) {
          shapesOf(net, shapes);
          odb::Rect box;
          box.mergeInit();
          for (const RShape& shape : shapes) {
            box.merge(shape.rect);
          }
          const bool near = !box.isInverted()
                            && std::ranges::any_of(
                                committed_boxes, [&](const odb::Rect& other) {
                                  return other.intersects(box);
                                });
          if (near) {
            const double check_start = omp_get_wtime();
            clash = std::ranges::any_of(shapes, [&](const RShape& shape) {
              return shapeConflicts(shape, net.id);
            });
            check_seconds += omp_get_wtime() - check_start;
            checked++;
            exact = true;
          }
        }
        if (clash && partial) {
          net.wires.clear();
          net.vias.clear();
          net.pin_points.clear();
          tail_outcome.decided(br::TailPipeline::Decision::kFailed, false);
          unrouted();
        } else if (clash) {
          net.wires.clear();
          net.vias.clear();
          net.pin_points.clear();
          retry.push_back(net.id);
          conflicts++;
          outcome = 2;
          commit_worker.conflict_settled += settled[k];
          tail_outcome.decided(br::TailPipeline::Decision::kConflict, false);
        } else if (partial) {
          tail_outcome.decided(br::TailPipeline::Decision::kCommitted, true);
          outcome = 4;
          commitPartial(net, batch_progress[k], nullptr);
          commit_worker.tail_partial_commits++;
          odb::Rect box;
          box.mergeInit();
          for (const RShape& shape : net.shapes) {
            box.merge(shape.rect);
          }
          if (!box.isInverted()) {
            box.bloat(static_cast<int>(interaction_reach_), box);
            committed_boxes.push_back(box);
          }
          unrouted();
          if (outcome == 0) {
            outcome = 4;
          }
        } else {
          commitNet(net, nullptr);
          commit_worker.footprint.setStep(kStepRelease);
          setReservations(net, false, nullptr, &released);
          odb::Rect box;
          box.mergeInit();
          for (const RShape& shape : net.shapes) {
            box.merge(shape.rect);
          }
          if (!box.isInverted()) {
            box.bloat(static_cast<int>(interaction_reach_), box);
            committed_boxes.push_back(box);
          }
          nets++;
          tail_outcome.decided(br::TailPipeline::Decision::kCommitted, false);
          outcome = 1;
        }
        if (params_.partition_check) {
          endFootprint(commit_worker, net, nullptr);
        }
      }
      if (logger_->debugCheck(utl::DRT, "bonnroute_tail", 1)) {
        int xlo, ylo, xhi, yhi;
        netTileBox(net, xlo, ylo, xhi, yhi);
        logger_->debug(utl::DRT,
                       "bonnroute_tail",
                       "tail net batch {} slot {} net {} search_ms {:.3f} "
                       "settled {} outcome {} exact {} box {} {} {} {} "
                       "guide_tiles {} terms {} hpwl {}",
                       batches,
                       k,
                       net.id,
                       1e3 * busy[k],
                       settled[k],
                       outcome,
                       exact ? 1 : 0,
                       std::max(xlo, 0),
                       std::max(ylo, 0),
                       std::min(xhi, tiles_x_ - 1),
                       std::min(yhi, tiles_y_ - 1),
                       net.guide_tiles.size(),
                       net.terms.size(),
                       net.hpwl);
      }
    }
    const double flush_start = omp_get_wtime();
    fast_builder_.flush(released);
    flush_seconds += omp_get_wtime() - flush_start;
    commit_seconds += omp_get_wtime() - commit_start;
    for (auto it = retry.rbegin(); it != retry.rend(); ++it) {
      queue.push_front(*it);
    }
    pending_retries = retry.size();
    previous_attempts = static_cast<int64_t>(batch.size());
    previous_conflicts = static_cast<int64_t>(retry.size());
    batches++;
  }
  if (params_.verbose && tailBatchPolicy().adaptive()) {
    logger_->info(utl::DRT,
                  9132,
                  "BonnRoute {} adaptive batches: {} batches of {} to {} nets "
                  "(tail_batch_min {}, tail_batch {}).",
                  stage,
                  batches,
                  smallest_batch,
                  largest_batch,
                  params_.tail_batch_min,
                  params_.tail_batch);
  }
  partition_wall_ += wall_total;
  partition_busy_ += busy_total;
  partition_capacity_ += wall_total * threads;
  if (params_.verbose) {
    reportTailOutcomes(stage, tail_outcome);
    logger_->info(
        utl::DRT,
        9105,
        "BonnRoute {} speculative batches: {} batches of up to {} "
        "nets, {} nets committed, {} searched again after a "
        "conflict; parallel search {:.2f}s, thread utilization {:.0f}%; "
        "serial commit {:.2f}s ({} nets checked exactly, {:.2f}s; "
        "reservation release flush {:.2f}s).",
        stage,
        batches,
        batch_size,
        nets,
        conflicts,
        wall_total,
        wall_total > 0 ? 100.0 * busy_total / (wall_total * threads) : 0.0,
        commit_seconds,
        checked,
        check_seconds,
        flush_seconds);
    std::ranges::sort(search_times);
    auto quantile_ms = [&](const double q) {
      if (search_times.empty()) {
        return 0.0;
      }
      const size_t i = std::min(
          search_times.size() - 1,
          static_cast<size_t>(q * static_cast<double>(search_times.size())));
      return 1e3 * search_times[i];
    };
    logger_->info(
        utl::DRT,
        9125,
        "BonnRoute {} speculative batch balance on {} threads: longest "
        "search per batch {:.2f}s in total ({:.0f}% of the parallel search "
        "wall), idle thread time at the batch barriers {:.2f}s; {} searches, "
        "search time p50 {:.1f} ms, p90 {:.1f} ms, p99 {:.1f} ms, max {:.1f} "
        "ms; {} nets deferred over an effort of {} settled vertices; routing "
        "digest {:016x}.",
        stage,
        threads,
        longest_total,
        wall_total > 0 ? 100.0 * longest_total / wall_total : 0.0,
        idle_total,
        search_times.size(),
        quantile_ms(0.5),
        quantile_ms(0.9),
        quantile_ms(0.99),
        search_times.empty() ? 0.0 : 1e3 * search_times.back(),
        deferred_count,
        budget,
        tailRoutingDigest());
  }
}

double BonnRouteDRImpl::tailSearchEstimate(const NetData& net) const
{
  // Search effort grows with the routing area and the number of
  // connections: guide tiles times terminals.
  return static_cast<double>(net.guide_tiles.size())
         * static_cast<double>(std::max<size_t>(1, net.terms.size()));
}

uint64_t BonnRouteDRImpl::tailRoutingDigest() const
{
  uint64_t digest = 1469598103934665603ULL;
  auto add = [&digest](const int64_t v) {
    digest ^= static_cast<uint64_t>(v);
    digest *= 1099511628211ULL;
  };
  for (const NetData& net : nets_) {
    add(net.id);
    add(net.routed);
    for (const OutWire& w : net.wires) {
      add(w.layer);
      add(w.begin.x());
      add(w.begin.y());
      add(w.end.x());
      add(w.end.y());
      add(w.patch);
    }
    for (const OutVia& v : net.vias) {
      add(v.def->getCutLayerNum());
      add(static_cast<int64_t>(std::hash<std::string>()(v.def->getName())));
      add(v.point.x());
      add(v.point.y());
    }
    for (const auto& [layer, p] : net.pin_points) {
      add(layer);
      add(p.x());
      add(p.y());
    }
  }
  return digest;
}

void BonnRouteDRImpl::routeSpeculativePipeline(const std::vector<int>& order,
                                           std::vector<int>& failed,
                                           std::vector<int>& deferred,
                                           const std::string& stage,
                                           const int threads,
                                           const int64_t budget)
{
  // Tile boxes hold every read and write of a net's search and commit
  // (netTileBox adds the interaction halo, Sec. 5.1), so nets with
  // disjoint boxes are searched and committed concurrently, as threads of
  // disjoint partition regions are.
  std::vector<br::TailPipeline::Box> boxes(nets_.size());
  for (const int id : order) {
    const br::TileBox box = speculativeTileBox(nets_[id]);
    boxes[id] = {box.xlo, box.ylo, box.xhi, box.yhi};
  }
  std::vector<double> search_seconds(nets_.size(), 0);
  std::vector<int64_t> settled(nets_.size(), 0);
  std::vector<char> over(nets_.size(), 0);
  // keep_partial (lookahead only): a failed attempt that closed connections
  // is reported as found and commits them at its decision.
  const bool tail_partial = params_.keep_partial && params_.tail_lookahead;
  std::vector<char> route_found(nets_.size(), 0);
  std::vector<char> partial_attempt(nets_.size(), 0);
  std::vector<PartialState> tail_progress(tail_partial ? nets_.size() : 0);
  // Shapes of committed nets, bloated by the interaction distance.
  std::vector<odb::Rect> committed_box(nets_.size());
  std::vector<std::vector<RShape>> shapes(threads);
  std::vector<int64_t> checked(threads, 0);
  std::vector<double> check_seconds(threads, 0);
  std::vector<std::vector<double>> times(threads);
  const bool trace = logger_->debugCheck(utl::DRT, "bonnroute_tail", 1);
  br::TailPipeline::Hooks hooks;
  hooks.parallel = [](const int count, const std::function<void(int)>& body) {
#pragma omp parallel num_threads(count)
    body(omp_get_thread_num());
  };
  hooks.search = [&](const int id, const int t) {
    Worker& w = workers_[t];
    const double start = omp_get_wtime();
    const int64_t before = w.settled;
    const auto& b = boxes[id];
    const br::TileBox tail_box{b[0], b[1], b[2], b[3]};
    const br::AccessFootprintScope footprint_scope(
        params_.partition_check ? &w.footprint : nullptr);
    if (params_.partition_check) {
      beginFootprint(w, nets_[id], kPhaseTailSearch, tail_box);
    }
    w.speculative = true;
    if (params_.tail_regenerate_access > 0) {
      w.access_box = &tail_box;
      w.access_box_dilation = params_.retry_dilation;
    }
    w.effort_budget = budget;
    w.effort_start = w.settled;
    w.effort_exceeded = false;
    const bool found = connect(nets_[id], false, w);
    over[id] = !found && w.effort_exceeded;
    route_found[id] = found;
    bool progress = false;
    if (!found && tail_partial && progressAdds(nets_[id], w.progress)) {
      tail_progress[id] = std::move(w.progress);
      progress = true;
    }
    w.effort_budget = 0;
    w.effort_exceeded = false;
    w.access_box = nullptr;
    w.access_box_dilation = 0;
    w.speculative = false;
    settled[id] = w.settled - before;
    if (params_.partition_check) {
      endFootprint(w, nets_[id], nullptr);
    }
    search_seconds[id] = omp_get_wtime() - start;
    times[t].push_back(search_seconds[id]);
    return found || progress;
  };
  hooks.decide = [&](const int id,
                     const bool found,
                     const std::vector<int>& earlier,
                     const int t) {
    using Decision = br::TailPipeline::Decision;
    Worker& w = workers_[t];
    NetData& net = nets_[id];
    Decision decision = Decision::kCommitted;
    bool exact = false;
    const br::AccessFootprintScope footprint_scope(
        params_.partition_check && found ? &w.footprint : nullptr);
    if (params_.partition_check && found) {
      const auto& b = boxes[id];
      beginFootprint(w, net, kPhaseTailCommit, {b[0], b[1], b[2], b[3]});
      w.footprint.setStep(kStepCommit);
    }
    // keep_partial: found without a route = connections to commit.
    const bool partial = found && !route_found[id];
    if (!found) {
      net.wires.clear();
      net.vias.clear();
      decision = Decision::kFailed;
    } else {
      // Only commits earlier in the batch can conflict (the route was
      // legal on the commits of the earlier batches), and only within the
      // interaction distance of their shapes.
      bool clash = false;
      if (!earlier.empty()) {
        shapesOf(net, shapes[t]);
        odb::Rect box;
        box.mergeInit();
        for (const RShape& shape : shapes[t]) {
          box.merge(shape.rect);
        }
        const bool near
            = !box.isInverted() && std::ranges::any_of(earlier, [&](int e) {
                return committed_box[e].intersects(box);
              });
        if (near) {
          const double check_start = omp_get_wtime();
          clash = std::ranges::any_of(shapes[t], [&](const RShape& shape) {
            return shapeConflicts(shape, net.id, &w);
          });
          check_seconds[t] += omp_get_wtime() - check_start;
          checked[t]++;
          exact = true;
        }
      }
      if (clash && partial) {
        net.wires.clear();
        net.vias.clear();
        net.pin_points.clear();
        decision = Decision::kFailed;
      } else if (clash) {
        net.wires.clear();
        net.vias.clear();
        net.pin_points.clear();
        decision = Decision::kConflict;
        // The attempt's search, done before this decision (R2).
        w.conflict_settled += settled[id];
      } else if (partial) {
        // Committed for the batch (later decisions see it); the net stays
        // unrouted (see the failed list below).
        commitPartial(net, tail_progress[id], &w);
        partial_attempt[id] = 1;
        w.tail_partial_commits++;
        odb::Rect box;
        box.mergeInit();
        for (const RShape& shape : net.shapes) {
          box.merge(shape.rect);
        }
        if (!box.isInverted()) {
          box.bloat(static_cast<int>(interaction_reach_), box);
          committed_box[id] = box;
        }
      } else {
        commitNet(net, &w);
        // Released and recomputed exactly inside the net's box.
        w.footprint.setStep(kStepRelease);
        setReservations(net, false, &w);
        odb::Rect box;
        box.mergeInit();
        for (const RShape& shape : net.shapes) {
          box.merge(shape.rect);
        }
        if (!box.isInverted()) {
          box.bloat(static_cast<int>(interaction_reach_), box);
          committed_box[id] = box;
        }
      }
      if (params_.partition_check) {
        endFootprint(w, net, nullptr);
      }
    }
    if (trace) {
      const auto& b = boxes[id];
      logger_->debug(utl::DRT,
                     "bonnroute_tail",
                     "tail pipeline net {} search_ms {:.3f} settled {} "
                     "outcome {} exact {} box {} {} {} {} guide_tiles {} "
                     "terms {} hpwl {}",
                     id,
                     1e3 * search_seconds[id],
                     settled[id],
                     decision == Decision::kFailed
                         ? (over[id] ? 3 : 0)
                         : (decision == Decision::kCommitted ? 1 : 2),
                     exact ? 1 : 0,
                     b[0],
                     b[1],
                     b[2],
                     b[3],
                     net.guide_tiles.size(),
                     net.terms.size(),
                     net.hpwl);
    }
    return decision;
  };
  if (params_.tail_order) {
    hooks.cost = [&](const int id) { return tailSearchEstimate(nets_[id]); };
  }
  std::vector<int> unrouted;
  br::TailPipeline::Stats stats;
  // Outcome statistics of the pass (log only).
  br::TailOutcomes outcome;
  if (params_.tail_lookahead) {
    br::TailLookahead lookahead(tailBatchPolicy());
    std::vector<br::TailLookahead::Attempt> attempts;
    stats = lookahead.run(
        order, boxes, threads, hooks, unrouted, &attempts);
    for (const br::TailLookahead::Attempt& a : attempts) {
      outcome.decided(a.decision, partial_attempt[a.net] != 0);
    }
    if (tail_partial) {
      // Unrouted: failed attempts and partial commits, in (batch, position)
      // order, as the barrier batches list them.
      unrouted.clear();
      for (const br::TailLookahead::Attempt& a : attempts) {
        if (a.decision == br::TailPipeline::Decision::kFailed
            || (a.decision == br::TailPipeline::Decision::kCommitted
                && partial_attempt[a.net])) {
          unrouted.push_back(a.net);
        }
      }
    }
    if (params_.verbose && tailBatchPolicy().adaptive()) {
      logger_->info(utl::DRT,
                    9133,
                    "BonnRoute {} adaptive batches: {} batches of {} to {} "
                    "nets (tail_batch_min {}, tail_batch {}).",
                    stage,
                    stats.batches,
                    stats.smallest_batch,
                    stats.largest_batch,
                    params_.tail_batch_min,
                    params_.tail_batch);
    }
  } else {
    br::TailPipeline pipeline(params_.tail_batch, params_.tail_retry_delay);
    stats = pipeline.run(order, boxes, threads, hooks, unrouted);
    // No partial commits without the lookahead.
    outcome.attempts = stats.attempts;
    outcome.complete = stats.committed;
    outcome.conflicts = stats.conflicts;
    outcome.failed = stats.failed;
  }
  int64_t deferred_count = 0;
  for (const int id : unrouted) {
    outcome.unrouted(over[id] != 0, partial_attempt[id] != 0);
    if (over[id]) {
      deferred.push_back(id);
      deferred_count++;
    } else {
      failed.push_back(id);
    }
  }
  if (params_.verbose) {
    reportTailOutcomes(stage, outcome);
  }
  partition_wall_ += stats.wall;
  partition_busy_ += stats.search_busy + stats.decide_busy;
  partition_capacity_ += stats.wall * threads;
  if (params_.verbose) {
    int64_t checked_total = 0;
    double check_total = 0;
    std::vector<double> all;
    for (int t = 0; t < threads; t++) {
      checked_total += checked[t];
      check_total += check_seconds[t];
      all.insert(all.end(), times[t].begin(), times[t].end());
    }
    std::ranges::sort(all);
    auto quantile_ms = [&](const double q) {
      if (all.empty()) {
        return 0.0;
      }
      const size_t i
          = std::min(all.size() - 1,
                     static_cast<size_t>(q * static_cast<double>(all.size())));
      return 1e3 * all[i];
    };
    const double capacity = stats.wall * threads;
    if (params_.tail_lookahead) {
      logger_->info(
          utl::DRT,
          9140,
          "BonnRoute {} speculative lookahead: {} batches of up to {} nets, "
          "{} nets committed, {} searched again after a conflict, {} "
          "without a route; {:.2f}s on {} threads, thread utilization "
          "{:.0f}% (searches {:.2f}s, decisions {:.2f}s incl. {} exact "
          "checks {:.2f}s, idle {:.2f}s); {} searches started before their "
          "batch; search time p50 {:.1f} ms, p90 {:.1f} ms, p99 {:.1f} ms, "
          "max {:.1f} ms; {} nets deferred over an effort of {} settled "
          "vertices; routing digest {:016x}.",
          stage,
          stats.batches,
          params_.tail_batch,
          outcome.complete,
          stats.conflicts,
          outcome.failedToRipup(),
          stats.wall,
          threads,
          capacity > 0
              ? 100.0 * (stats.search_busy + stats.decide_busy) / capacity
              : 0.0,
          stats.search_busy,
          stats.decide_busy,
          checked_total,
          check_total,
          stats.idle,
          stats.overlapped_searches,
          quantile_ms(0.5),
          quantile_ms(0.9),
          quantile_ms(0.99),
          all.empty() ? 0.0 : 1e3 * all.back(),
          deferred_count,
          budget,
          tailRoutingDigest());
      // Where the pass waits: wall seconds by busy threads (log only).
      logger_->report("BonnRoute {} busy threads: {}.",
                      stage,
                      br::BusyThreads::text(stats.busy_threads));
      return;
    }
    logger_->info(
        utl::DRT,
        9127,
        "BonnRoute {} speculative pipeline: {} batches of {} nets (retries "
        "{} batches later), {} nets committed, {} searched again after a "
        "conflict, {} without a route; {:.2f}s on {} threads, thread "
        "utilization {:.0f}% (searches {:.2f}s, decisions {:.2f}s incl. {} "
        "exact checks {:.2f}s, idle {:.2f}s); {} searches started before an "
        "earlier batch was decided; search time p50 {:.1f} ms, p90 {:.1f} "
        "ms, p99 {:.1f} ms, max {:.1f} ms; {} nets deferred over an effort "
        "of {} settled vertices; routing digest {:016x}.",
        stage,
        stats.batches,
        params_.tail_batch,
        params_.tail_retry_delay,
        outcome.complete,
        stats.conflicts,
        outcome.failedToRipup(),
        stats.wall,
        threads,
        capacity > 0
            ? 100.0 * (stats.search_busy + stats.decide_busy) / capacity
            : 0.0,
        stats.search_busy,
        stats.decide_busy,
        checked_total,
        check_total,
        stats.idle,
        stats.overlapped_searches,
        quantile_ms(0.5),
        quantile_ms(0.9),
        quantile_ms(0.99),
        all.empty() ? 0.0 : 1e3 * all.back(),
        deferred_count,
        budget,
        tailRoutingDigest());
  }
}

void BonnRouteDRImpl::routePartitions(const std::vector<int>& order,
                                  std::vector<int>& failed,
                                  const int initial_regions,
                                  const char* stage)
{
  // Sec. 5.1: a net enters a region that contains the tile box of its
  // guide area (netAreaTileBox). A net whose connections failed there
  // enters with the box of the dilated area; connect() tests that box
  // against the region before it searches the dilated area.
  std::vector<std::array<int, 4>> boxes(nets_.size());
  auto set_box = [&](const int id) {
    const NetData& net = nets_[id];
    const br::TileBox box
        = netAreaTileBox(net, net.dilated_area ? params_.retry_dilation : 0);
    boxes[id] = {box.xlo, box.ylo, box.xhi, box.yhi};
  };
  for (const int id : order) {
    set_box(id);
  }
  // Marks of the nets that stay pending after a partition.
  std::vector<char> stays(nets_.size(), 0);
  const int threads = static_cast<int>(workers_.size());
  int count = initial_regions > 0             ? initial_regions
              : params_.partition_regions > 0 ? params_.partition_regions
                                              : 2 * threads;
  // The tail takes over below this many regions (a partition with fewer
  // regions than threads leaves threads idle).
  const int tail_below
      = params_.tail_regions > 0 ? params_.tail_regions : threads;
  std::vector<int> pending = order;
  std::vector<std::array<int, 4>> regions;
  int partition = 0;
  std::string stage_trace_name = stage;
  std::ranges::replace(stage_trace_name, ' ', '_');
  while (!pending.empty()) {
    if (params_.tail_batch > 0 && count < tail_below) {
      routeSpeculative(pending, failed, stage);
      return;
    }
    if (count <= 1) {
      regions.assign(1, {0, 0, tiles_x_ - 1, tiles_y_ - 1});
    } else {
      partitionRegions(pending, boxes, count, partition % 2 == 1, regions);
    }
    if (trace_connections_) {
      for (const auto& g : regions) {
        logger_->debug(utl::DRT,
                       "bonnroute_connect",
                       "partition {} {} region {} {} {} {}",
                       stage,
                       partition,
                       g[0],
                       g[1],
                       g[2],
                       g[3]);
      }
    }
    std::vector<std::vector<int>> members(regions.size());
    std::vector<std::vector<int>> region_failed(regions.size());
    // Nets that need the dilated area, whose box leaves the region.
    std::vector<std::vector<int>> region_again(regions.size());
    std::vector<int> next;
    for (const int id : pending) {
      const auto& b = boxes[id];
      bool placed = false;
      for (size_t r = 0; r < regions.size() && !placed; r++) {
        const auto& g = regions[r];
        if (b[0] >= g[0] && b[1] >= g[1] && b[2] <= g[2] && b[3] <= g[3]) {
          members[r].push_back(id);
          placed = true;
        }
      }
      if (!placed) {
        next.push_back(id);
      }
    }
    if (count > 1 && next.size() == pending.size()) {
      // No pending net fits a region of this partition: continue with the
      // next partition of the sequence without routing this one.
      partition++;
      if (partition % 2 == 0) {
        count = std::max(1, count / 2);
      }
      continue;
    }
    // Each region is routed by one thread, which changes routing only
    // inside it; its nets are routed and committed in order.
    std::vector<double> busy(regions.size(), 0);
    // dependency_trace: one line per net of each region, in member order.
    std::vector<std::vector<std::string>> region_trace(
        params_.dependency_trace ? regions.size() : 0);
    // LPT ordering: dispatch regions with the most nets first so heavy
    // regions do not form long straggler tails at the partition barrier.
    std::vector<int> region_order(regions.size());
    std::iota(region_order.begin(), region_order.end(), 0);
    std::ranges::stable_sort(region_order, [&](int a, int b) {
      return members[a].size() > members[b].size();
    });
    const double wall_start = omp_get_wtime();
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (int idx = 0; idx < static_cast<int>(region_order.size()); idx++) {
      const int r = region_order[idx];
      Worker& w = workers_[omp_get_thread_num()];
      const double region_start = omp_get_wtime();
      const int64_t region_settled_start = w.settled;
      w.region_ripup_settled = 0;
      const br::AccessFootprintScope footprint_scope(
          params_.partition_check ? &w.footprint : nullptr);
      const br::TileBox region{
          regions[r][0], regions[r][1], regions[r][2], regions[r][3]};
      for (const int id : members[r]) {
        NetData& net = nets_[id];
        const double net_start = omp_get_wtime();
        if (params_.partition_check) {
          const auto& b = boxes[id];
          w.footprint.setDetail(params_.dependency_trace ? 1 : 0);
          beginFootprint(w, net, kPhaseRegion, {b[0], b[1], b[2], b[3]});
        }
        w.limit = &region;
        w.area_deferred = false;
        const bool connected = connect(net, false, w);
        // D1 S2: a failed net keeps the connections it closed, when it
        // joined more terms than before.
        if (!connected && params_.keep_partial
            && progressAdds(net, w.progress)) {
          w.footprint.setStep(kStepCommit);
          commitPartial(net, w.progress, &w);
          w.partial_commits++;
        }
        // D3: a failure inside the region gets a rip-up sequence there,
        // which commits the net when it succeeds.
        const bool by_ripup = !connected && !w.area_deferred
                              && params_.region_ripup_effort > 0
                              && regionRipup(net, w, region, region_settled_start);
        w.limit = nullptr;
        if (connected) {
          w.footprint.setStep(kStepCommit);
          commitNet(net, &w);
          w.footprint.setStep(kStepRelease);
          setReservations(net, false, &w);
        } else if (!by_ripup) {
          net.wires.clear();
          net.vias.clear();
          (w.area_deferred ? region_again : region_failed)[r].push_back(id);
        }
        if (params_.partition_check) {
          endFootprint(w, net, &region);
        }
        if (params_.dependency_trace) {
          const auto& b = boxes[id];
          region_trace[r].push_back(fmt::format(
              "R {} {} {} {} {} {:.6f} {} {} {} {}{}",
              stage_trace_name,
              partition,
              r,
              region_trace[r].size(),
              id,
              omp_get_wtime() - net_start,
              b[0],
              b[1],
              b[2],
              b[3],
              traceAccesses(w.footprint, false)));
        }
      }
      w.footprint.setDetail(0);
      busy[r] = omp_get_wtime() - region_start;
    }
    if (params_.dependency_trace) {
      for (const std::vector<std::string>& lines : region_trace) {
        writeTrace(lines);
      }
    }
    const double wall = omp_get_wtime() - wall_start;
    // Rip-up history of the regions' sequences (Sec. 4.2).
    for (Worker& w : workers_) {
      for (const size_t v : w.history_bumps) {
        grid_.bumpHistory(v);
      }
      w.history_bumps.clear();
    }
    double busy_sum = 0;
    double busy_max = 0;
    for (const double b : busy) {
      busy_sum += b;
      busy_max = std::max(busy_max, b);
    }
    partition_wall_ += wall;
    partition_busy_ += busy_sum;
    partition_capacity_
        += wall * std::min<int>(threads, static_cast<int>(regions.size()));
    for (const auto& f : region_failed) {
      failed.insert(failed.end(), f.begin(), f.end());
    }
    // The nets that continue in the dilated area stay pending with that
    // area's box, at their positions in the net order.
    size_t again = 0;
    for (const auto& a : region_again) {
      again += a.size();
      for (const int id : a) {
        set_box(id);
        stays[id] = 1;
      }
    }
    if (params_.verbose) {
      size_t routed = 0;
      for (const auto& m : members) {
        routed += m.size();
      }
      logger_->info(utl::DRT,
                    9107,
                    "BonnRoute {} {}: {} regions, {} nets inside, {} "
                    "deferred; {:.2f}s, longest region {:.2f}s, thread "
                    "utilization {:.0f}%; {} nets inside continue in the "
                    "dilated area later.",
                    stage,
                    partition,
                    regions.size(),
                    routed,
                    next.size(),
                    wall,
                    busy_max,
                    wall > 0 ? 100.0 * busy_sum / (wall * threads) : 0.0,
                    again);
    }
    if (again > 0) {
      for (const int id : next) {
        stays[id] = 1;
      }
      next.clear();
      for (const int id : pending) {
        if (stays[id] != 0) {
          next.push_back(id);
          stays[id] = 0;
        }
      }
    }
    pending.swap(next);
    partition++;
    // Fewer, larger regions in later partitions (Sec. 5.1).
    if (count > 1 && partition % 2 == 0) {
      count = std::max(1, count / 2);
    }
  }
}

}  // namespace drt
