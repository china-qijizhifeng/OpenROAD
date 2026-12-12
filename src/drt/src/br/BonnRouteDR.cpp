// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BonnRouteDR.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "db/obj/frBlock.h"
#include "db/obj/frNet.h"
#include "db/tech/frTechObject.h"
#include "drt-global.h"
#include "frDesign.h"
#include "odb/db.h"
#include "odb/geom.h"
#include "utl/Logger.h"
#include "utl/timer.h"

namespace drt {

BonnRouteDR::BonnRouteDR(frDesign* design,
                         utl::Logger* logger,
                         RouterConfiguration* router_cfg,
                         const BonnRouteDRParams& params,
                         odb::dbBlock* block)
    : impl_(std::make_unique<BonnRouteDRImpl>(design,
                                              logger,
                                              router_cfg,
                                              params,
                                              block))
{
}

BonnRouteDR::~BonnRouteDR() = default;

void BonnRouteDR::main()
{
  impl_->main();
}

bool BonnRouteDR::residentFor(const frDesign* design) const
{
  return impl_->residentFor(design);
}

void BonnRouteDR::buildFromDesign()
{
  impl_->buildFromDesign();
}

void BonnRouteDR::keepRoutingSpace()
{
  impl_->keepRoutingSpace();
}

void BonnRouteDR::routeIncremental(std::vector<odb::Rect>& regions)
{
  impl_->routeIncremental(regions);
}

void BonnRouteDR::setPatchEcoCallback(PatchEcoCallback cb)
{
  impl_->setPatchEcoCallback(std::move(cb));
}

br::PatchEcoRequest BonnRouteDR::buildPatchEcoRequest(
    odb::dbBlock* block,
    const std::vector<odb::dbNet*>& failing_nets,
    const br::PatchEcoTrigger trigger)
{
  br::PatchEcoRequest req;
  req.trigger = trigger;
  if (block == nullptr || failing_nets.empty()) {
    return req;
  }

  odb::Rect union_box;
  bool has_box = false;
  for (odb::dbNet* net : failing_nets) {
    if (net == nullptr) {
      continue;
    }
    req.failing_net_ids.push_back(net->getId());
    for (odb::dbITerm* iterm : net->getITerms()) {
      odb::dbInst* inst = iterm->getInst();
      if (inst == nullptr) {
        continue;
      }
      const odb::Rect ibox = inst->getBBox()->getBox();
      if (!has_box) {
        union_box = ibox;
        has_box = true;
      } else {
        union_box.merge(ibox);
      }
      if (!inst->isFixed()) {
        req.candidate_inst_ids.push_back(inst->getId());
      }
    }
  }
  if (has_box) {
    req.patch_bbox = {
        union_box.xMin(), union_box.yMin(), union_box.xMax(), union_box.yMax()};
  }
  std::sort(req.failing_net_ids.begin(), req.failing_net_ids.end());
  req.failing_net_ids.erase(
      std::unique(req.failing_net_ids.begin(), req.failing_net_ids.end()),
      req.failing_net_ids.end());
  std::sort(req.candidate_inst_ids.begin(), req.candidate_inst_ids.end());
  req.candidate_inst_ids.erase(
      std::unique(req.candidate_inst_ids.begin(), req.candidate_inst_ids.end()),
      req.candidate_inst_ids.end());
  return req;
}

BonnRouteDRImpl::BonnRouteDRImpl(frDesign* design,
                                 utl::Logger* logger,
                                 RouterConfiguration* router_cfg,
                                 const BonnRouteDRParams& params,
                                 odb::dbBlock* block)
    : design_(design),
      logger_(logger),
      router_cfg_(router_cfg),
      params_(params),
      block_(block)
{
  // A routing space kept for incremental calls records instance shapes.
  record_fixed_ = params_.incremental && params_.incremental_resident;
}

BonnRouteDRImpl::~BonnRouteDRImpl() = default;

void BonnRouteDRImpl::main()
{
  utl::Timer timer;
  if (params_.verbose) {
    logger_->report("BonnRoute DR profile {}.", params_.profileName());
  }
  // TODO(2021): discount rates in the interval search.
  if (modernSearch() && params_.use_intervals) {
    // The interval search assumes unit wire costs (no discounted runs).
    logger_->warn(utl::DRT,
                  9106,
                  "BonnRoute: reservations use the vertex search; "
                  "use_intervals is ignored.");
    params_.use_intervals = false;
  }
  if (params_.use_intervals && params_.corridor_cost > 0) {
    // The interval search has no corridor price (BrCore.h).
    logger_->warn(utl::DRT,
                  9131,
                  "BonnRoute: corridor_cost needs the vertex search "
                  "(use_intervals 0); corridor_cost is ignored.");
    params_.corridor_cost = 0;
  }
  trace_connections_ = logger_->debugCheck(utl::DRT, "bonnroute_connect", 1);
  SetupPhases& phases = setup_phases_;
  utl::Timer phase_timer;
  // Wall seconds since the previous lap.
  auto lap = [&phase_timer]() {
    const double t = phase_timer.elapsed();
    phase_timer.reset();
    return t;
  };
  buildTrackGraph();
  phases.track_graph = lap();
  if (layers_.empty()) {
    return;
  }
  buildRoutingSpace();
  phases.routing_space = lap();
  if (params_.spreading) {
    buildSpreadTiles();
  }
  if (params_.jog_factor_low > 0
      && std::ranges::any_of(graph_.layers, [](const br::TrackLayer& l) {
           return l.jog_factor_low < l.jog_factor;
         })) {
    buildJogTiles();
    if (params_.verbose) {
      logger_->report(
          "BonnRoute DR jogs: factor {} in {} layer GCells at most {}% used, "
          "{} elsewhere.",
          params_.jog_factor_low,
          jog_low_tile_count_,
          params_.jog_low_utilization,
          graph_.layers.empty() ? params_.jog_factor
                                : static_cast<int>(graph_.layers[0].jog_factor
                                                   / graph_.wire_unit));
    }
  }
  phases.spreading = lap();
  workers_.resize(std::max(1, router_cfg_->MAX_THREADS));
  for (Worker& w : workers_) {
    w.region.init(graph_.numLayers(), tiles_x_, tiles_y_);
    if (params_.use_intervals) {
      w.interval_search = std::make_unique<br::IntervalSearch>(graph_, grid_);
    } else {
      w.search = std::make_unique<br::PathSearch>(graph_, grid_);
    }
  }
  phases.workers = lap();
  buildNets();
  phases.nets = lap();
  buildFixed();
  lap();
  buildSameNetRules();
  if (params_.planar_first) {
    buildPinViaLegality();
  }
  buildPartitionHalos();
  phases.same_net_rules = lap();
  // Reads the extra space of the nets built above (grt/BonnRouteExtraSpace.h).
  if (params_.spreading && params_.spread_from_extra_space) {
    loadExtraSpace();
  }
  if (timingAware()) {
    loadTimingInfo();
  }
  phases.spreading += lap();
  std::vector<char> pre_skip(nets_.size());
  for (const NetData& net : nets_) {
    pre_skip[net.id] = net.skip;
  }
  // Guide tiles and access stubs of each net read only the design, the
  // track graph and the routing space; buildAccess may mark its own net
  // skipped.
  std::vector<int> unskipped;
  for (const NetData& net : nets_) {
    if (!net.skip) {
      unskipped.push_back(net.id);
    }
  }
  const int setup_threads = static_cast<int>(workers_.size());
#pragma omp parallel for num_threads(setup_threads) schedule(dynamic, 64)
  for (int k = 0; k < static_cast<int>(unskipped.size()); k++) {
    NetData& net = nets_[unskipped[k]];
    buildGuideTiles(net);
    buildAccess(net);
  }
  phases.guide_tiles_and_stubs = lap();
  if (params_.offtrack_access) {
    buildOffTrackAccess(pre_skip);
    phases.offtrack_access = lap();
  } else {
    for (NetData& net : nets_) {
      if (!net.skip) {
        reserveAccess(net);
      }
    }
    phases.stub_reservations = lap();
  }
  if (params_.reservations) {
    reserveInputWires();
  }
  markWideNets();
  phases.input_wires = lap();
  const double setup_time = timer.elapsed();
  if (params_.verbose) {
    logger_->report(
        "BonnRoute DR setup phases: track graph {:.2f}s, routing space "
        "{:.2f}s, spreading tiles {:.2f}s, workers {:.2f}s, nets {:.2f}s, "
        "fixed shapes {:.2f}s (region query {:.2f}s, classes {:.2f}s), fast "
        "grid rebuild {:.2f}s, compaction "
        "{:.2f}s, same-net rules {:.2f}s, guide tiles and access stubs "
        "{:.2f}s, off-track access {:.2f}s, stub reservations {:.2f}s, input "
        "wire reservations {:.2f}s; setup {:.2f}s.",
        phases.track_graph,
        phases.routing_space,
        phases.spreading,
        phases.workers,
        phases.nets,
        phases.fixed_insert,
        phases.fixed_query,
        phases.fixed_classes,
        phases.fast_grid_rebuild,
        phases.compaction,
        phases.same_net_rules,
        phases.guide_tiles_and_stubs,
        phases.offtrack_access,
        phases.stub_reservations,
        phases.input_wires,
        setup_time);
    logger_->report("BonnRoute DR access digest {:016x}.", accessDigest());
  }
  std::vector<int> order;
  for (const NetData& net : nets_) {
    if (!net.skip) {
      order.push_back(net.id);
    }
  }
  std::ranges::stable_sort(
      order, [&](int a, int b) { return nets_[a].hpwl < nets_[b].hpwl; });
  std::vector<int> failed_first;
  // Sec. 5.1: critical nets (clock nets, NDR nets, and optionally top-N
  // worst-slack timing-critical signal nets) first, on the whole chip.
  std::vector<int> regular;
  std::vector<int> critical;
  std::vector<int> priority_signals;
  for (const int id : order) {
    // Sec. 5.1: also nets "that use wide wires that would be hard to route
    // when the majority of nets has already been routed" (NDR nets).
    const bool is_clock_or_ndr
        = params_.critical_nets
          && (nets_[id].net->isClock() || nets_[id].wire_type != 0);
    if (is_clock_or_ndr) {
      critical.push_back(id);
    } else if (params_.critical_nets && nets_[id].timing_priority) {
      priority_signals.push_back(id);
    } else {
      regular.push_back(id);
    }
  }
  if (!priority_signals.empty()) {
    std::ranges::stable_sort(priority_signals, [&](int a, int b) {
      return nets_[a].timing_slack < nets_[b].timing_slack;
    });
    critical.insert(
        critical.end(), priority_signals.begin(), priority_signals.end());
  }
  // Sec. 3.3: rip-up level of the critical nets, set before any of their
  // shapes is committed; the parallel phases only read the level table.
  applyCriticalRipupLevels();
  if (!critical.empty()) {
    routePartitions(critical, failed_first, 1, "critical-net partition");
  }
  if (params_.partitions) {
    routePartitions(regular, failed_first);
  } else {
    routeParallel(regular, failed_first);
  }
  const double parallel_time = timer.elapsed();
  if (params_.region_ripup_effort > 0 && params_.verbose) {
    RipupState total;
    for (const Worker& w : workers_) {
      const RipupState& s = w.ripup;
      total.sequences += s.sequences;
      total.routed += s.routed;
      total.budget_skips += s.budget_skips;
      total.events += s.events;
      total.rollbacks += s.rollbacks;
      total.victim_level_failures += s.victim_level_failures;
      total.victim_outside_failures += s.victim_outside_failures;
      total.mode_connects += s.mode_connects;
      total.plain_connects += s.plain_connects;
      total.mode_seconds += s.mode_seconds;
      total.plain_seconds += s.plain_seconds;
      total.settled += s.settled;
    }
    logger_->report(
        "BonnRoute DR region rip-up: {} sequences, {} nets routed, {} rolled "
        "back, {} over the region budget; {} rip-ups; failed at a victim "
        "above the level {}, outside the region {}; {} connects with rip-up "
        "{:.2f} thread-s, {} without {:.2f} thread-s; {} settled vertices.",
        total.sequences,
        total.routed,
        total.rollbacks,
        total.budget_skips,
        total.events,
        total.victim_level_failures,
        total.victim_outside_failures,
        total.mode_connects,
        total.mode_seconds,
        total.plain_connects,
        total.plain_seconds,
        total.settled);
  }
  if (params_.partition_check) {
    reportFootprints();
  }
  // Unresolved nets get the serial rip-up sequences of Sec. 4.4 (ripup,
  // or final_ripup for the nets the parallel phases left). A net left to
  // FlexDR is routed by its iteration 0 over the fixed BonnRoute routing,
  // which is where its shorts come from.
  // Many failed nets point at rules the routing space does not model
  // (aes_asap7: 1,698 of ~17k nets; cut spacing tables, EOL keep-out):
  // rip-up then routes nets FlexDR must clean up anyway (DR stage +3.8%
  // to +162% for budgets 5% to unlimited), so the final phase is skipped
  // above final_ripup_max_share percent of the routed nets.
  const bool final_phase = params_.final_ripup
                           && static_cast<int64_t>(failed_first.size()) * 100
                                  <= static_cast<int64_t>(order.size())
                                         * params_.final_ripup_max_share;
  if (params_.final_ripup && !final_phase && params_.verbose) {
    logger_->report(
        "BonnRoute DR rip-up phase skipped: {} of {} nets failed (more than "
        "{}%).",
        failed_first.size(),
        order.size(),
        params_.final_ripup_max_share);
  }
  if (params_.ripup || final_phase) {
    const double ripup_start = timer.elapsed();
    const size_t before = failed_first.size();
    // final_ripup_effort: the serial phase may settle this percentage of
    // the vertices the parallel phases settled (deterministic). Smaller
    // nets first, so the budget goes to the most nets.
    int64_t budget = 0;
    if (!params_.ripup
        && (params_.final_ripup_effort > 0 || params_.final_ripup_budget > 0)) {
      int64_t parallel_settled = 0;
      int64_t conflict_settled = 0;
      for (const Worker& w : workers_) {
        parallel_settled += w.settled;
        conflict_settled += w.conflict_settled;
      }
      const int64_t base = params_.ripup_effort_conflicts_excluded
                               ? parallel_settled - conflict_settled
                               : parallel_settled;
      budget = params_.final_ripup_budget > 0
                   ? params_.final_ripup_budget
                   : base * params_.final_ripup_effort / 100;
      if (params_.verbose) {
        logger_->info(
            utl::DRT,
            9136,
            "BonnRoute DR rip-up budget: {} settled vertices ({}); the "
            "parallel phases settled {}, {} of them in tail attempts "
            "decided as conflicts; final_ripup_effort {}% of the base "
            "gives {}.",
            budget,
            params_.final_ripup_budget > 0
                ? "fixed by final_ripup_budget"
                : (params_.ripup_effort_conflicts_excluded
                       ? "conflicting attempts excluded from the base"
                       : "all settled vertices as the base"),
            parallel_settled,
            conflict_settled,
            params_.final_ripup_effort,
            base * params_.final_ripup_effort / 100);
      }
      std::ranges::stable_sort(failed_first, [&](int a, int b) {
        return nets_[a].hpwl < nets_[b].hpwl;
      });
    }
    routeRipupQueue(failed_first, budget);
    if (patch_eco_cb_ && block_ != nullptr) {
      std::vector<int> still_ids;
      std::vector<odb::dbNet*> failing_db_nets;
      for (const int id : failed_first) {
        if (!nets_[id].routed && nets_[id].net != nullptr) {
          still_ids.push_back(id);
          if (odb::dbNet* db_net
              = block_->findNet(nets_[id].net->getName().c_str())) {
            failing_db_nets.push_back(db_net);
          }
        }
      }
      if (!failing_db_nets.empty()) {
        const br::PatchEcoRequest req = BonnRouteDR::buildPatchEcoRequest(
            block_, failing_db_nets, br::PatchEcoTrigger::kDrcStuck);
        if (!req.candidate_inst_ids.empty()) {
          ++patch_eco_invocations_;
          if (patch_eco_cb_(req)) {
            routeRipupQueue(still_ids, budget);
          }
        }
      }
    }
    const auto still = std::ranges::count_if(
        failed_first, [&](const int id) { return !nets_[id].routed; });
    if (params_.verbose) {
      logger_->report(
          "BonnRoute DR rip-up phase: {} nets, {} routed, {} left ({} over "
          "the effort budget); {} rip-ups, {} rollbacks; {:.2f}s ({} connects "
          "without rip-up {:.2f}s, {} with rip-up {:.2f}s).",
          before,
          static_cast<int64_t>(before) - still,
          still,
          ripup_budget_skipped_,
          serial_ripup_.events,
          serial_ripup_.rollbacks,
          timer.elapsed() - ripup_start,
          serial_ripup_.plain_connects,
          serial_ripup_.plain_seconds,
          serial_ripup_.mode_connects,
          serial_ripup_.mode_seconds);
      if (params_.ripup_boxes) {
        const RipupBoxStats& b = ripup_box_stats_;
        logger_->report(
            "BonnRoute DR rip-up boxes: {} chunks of up to {} nets; {} "
            "sequences in the area widened by {} tiles ({} routed), {} by {} "
            "tiles ({} routed), {} over the whole chip ({} routed); {} "
            "continued with a larger box ({} in the same chunk); longest "
            "chain {}; {:.2f}s wall, {:.2f} thread-s, thread utilization "
            "{:.0f}%; chunks' longest chains {} tasks, critical paths "
            "{:.2f}s.",
            b.chunks,
            params_.ripup_box_chunk,
            b.sequences[0],
            params_.ripup_box_margin,
            b.routed[0],
            b.sequences[1],
            4 * params_.ripup_box_margin,
            b.routed[1],
            b.sequences[2],
            b.routed[2],
            b.widened,
            b.retried_in_chunk,
            b.longest_chain,
            b.wall,
            b.busy,
            b.capacity > 0 ? 100.0 * b.busy / b.capacity : 0.0,
            b.chain_sum,
            b.critical_path);
        logger_->report("BonnRoute DR rip-up boxes busy threads: {}.",
                        br::BusyThreads::text(b.busy_threads));
      }
      if (params_.ripup_partitions > 0) {
        logger_->report(
            "BonnRoute DR parallel rip-up: {} rounds, {} sequences, {} nets "
            "routed, {} rolled back, {} regions stopped at their budget; "
            "{:.2f}s.",
            parallel_ripup_rounds_,
            parallel_ripup_sequences_,
            parallel_ripup_routed_,
            parallel_ripup_rollbacks_,
            parallel_ripup_budget_stops_,
            parallel_ripup_seconds_);
      }
      logger_->report(
          "BonnRoute DR rip-up victims by level: 1: {}, 2: {}, 3: {}, 4: {}, "
          "5: {}, 6: {}; critical_ripup_level {}, first_pass_ripup_level {}; "
          "{} sequences failed at a victim above the pass's level.",
          serial_ripup_.victims_by_level[1],
          serial_ripup_.victims_by_level[2],
          serial_ripup_.victims_by_level[3],
          serial_ripup_.victims_by_level[4],
          serial_ripup_.victims_by_level[5],
          serial_ripup_.victims_by_level[6],
          params_.critical_ripup_level,
          params_.first_pass_ripup_level,
          serial_ripup_.victim_level_failures);
      if (params_.partial_ripup > 0) {
        logger_->report(
            "BonnRoute DR partial rip-up: {} partial victims ({} still "
            "connected without search, {} fell back to full rip-up); {} "
            "shapes kept, {} shapes removed.",
            serial_ripup_.partial_victims,
            serial_ripup_.partial_no_reconnect,
            serial_ripup_.partial_fallbacks,
            serial_ripup_.partial_shapes_kept,
            serial_ripup_.partial_shapes_removed);
      }
    }
  }
  if ((params_.ripup_regenerate_access || params_.tail_regenerate_access > 0)
      && params_.verbose) {
    int64_t ripup_regens = 0;
    int64_t tail_regens = 0;
    for (const Worker& w : workers_) {
      ripup_regens += w.ripup_regenerations;
      tail_regens += w.tail_regenerations;
    }
    logger_->report(
        "BonnRoute DR dynamic pin access (tail/rip-up): {} tail "
        "regenerations, {} rip-up regenerations.",
        tail_regens,
        ripup_regens);
  }
  if (params_.conflict_passes > 0) {
    repairConflicts(failed_first);
  }
  if (params_.joint_repair > 0) {
    repairJointly();
  }
  if (params_.keep_partial) {
    int64_t commits = 0;
    int64_t resumes = 0;
    int64_t tail_commits = 0;
    for (const Worker& w : workers_) {
      commits += w.partial_commits;
      resumes += w.partial_resumes;
      tail_commits += w.tail_partial_commits;
    }
    int64_t removed = 0;
    int64_t completed = 0;
    for (NetData& net : nets_) {
      if (net.partial && !net.routed) {
        ripupNet(net);
        removed++;
      }
    }
    for (const NetData& net : nets_) {
      completed += net.routed && !net.skip;
    }
    if (params_.verbose) {
      logger_->report(
          "BonnRoute DR partial routing: {} partial commits in the regions, "
          "{} in the tail, {} connects resumed a partial net; {} nets still "
          "partial at the end, removed and left to FlexDR whole; {} nets "
          "routed.",
          commits,
          tail_commits,
          resumes,
          removed,
          completed);
    }
  }
  if (params_.collapse_bridges) {
    const double start = timer.elapsed();
    const int64_t collapsed = collapseBridges();
    if (params_.verbose) {
      logger_->report(
          "BonnRoute DR bridges: {} collapsed into wrong-way wires ({} vias "
          "fewer); kept: {} with other wires on the bridge, {} with "
          "patches, {} with other vias or pin points, {} with a via on a "
          "pin of the net, {} illegal against other nets ({} only routed "
          "shapes, {} fixed shapes) (of {} candidate checks).",
          bridge_stats_.collapsed,
          2 * bridge_stats_.collapsed,
          bridge_stats_.other_wire,
          bridge_stats_.patch,
          bridge_stats_.other_via_or_pin,
          bridge_stats_.pin_contact,
          bridge_stats_.illegal,
          bridge_stats_.illegal_routed,
          bridge_stats_.illegal_fixed,
          bridge_stats_.candidates);
      if (params_.collapse_lower_bridges) {
        logger_->report(
            "BonnRoute DR lower bridges: {} collapsed into wrong-way wires ({} "
            "vias "
            "fewer); kept: {} with other wires on the bridge, {} with "
            "patches, {} with other vias or pin points, {} with a via on a "
            "pin of the net, {} illegal against other nets ({} only routed "
            "shapes, {} fixed shapes) (of {} candidate checks).",
            lower_bridge_stats_.collapsed,
            2 * lower_bridge_stats_.collapsed,
            lower_bridge_stats_.other_wire,
            lower_bridge_stats_.patch,
            lower_bridge_stats_.other_via_or_pin,
            lower_bridge_stats_.pin_contact,
            lower_bridge_stats_.illegal,
            lower_bridge_stats_.illegal_routed,
            lower_bridge_stats_.illegal_fixed,
            lower_bridge_stats_.candidates);
      }
      logger_->report("BonnRoute DR bridge collapse: {} bridges, {:.2f}s.",
                      collapsed,
                      timer.elapsed() - start);
    }
    const double l_start = timer.elapsed();
    const int64_t l_collapsed = collapseLBridges();
    if (params_.verbose && l_collapsed > 0) {
      logger_->report(
          "BonnRoute DR L-bridge collapse: {} L-bridges ({} vias fewer), "
          "{:.2f}s.",
          l_collapsed,
          2 * l_collapsed,
          timer.elapsed() - l_start);
    }
  }
  if (params_.postprocess) {
    const auto [iso_found, iso_fixed] = patchIsolatedViaMinArea();
    if (params_.verbose && iso_found > 0) {
      logger_->report(
          "BonnRoute DR isolated-via min-area: {} pieces, {} extended.",
          iso_found,
          iso_fixed);
    }
  }
  if (params_.post_route_antenna_jumpers && !incremental_active_) {
    const double ant_start = timer.elapsed();
    const auto [ant_nets, ant_jumpers] = insertAntennaJumpers();
    if (params_.verbose && (ant_nets > 0 || ant_jumpers > 0)) {
      logger_->report(
          "BonnRoute DR antenna jumpers: {} jumpers on {} nets, {:.2f}s.",
          ant_jumpers,
          ant_nets,
          timer.elapsed() - ant_start);
    }
  }
  if (params_.multi_cut_vias > 0) {
    const double mc_start = timer.elapsed();
    const auto [mc_upgraded, mc_eligible] = upgradeMultiCutVias();
    if (params_.verbose && (mc_upgraded > 0 || mc_eligible > 0)) {
      logger_->report(
          "BonnRoute DR multi-cut vias: {} of {} eligible vias upgraded "
          "({:.1f}%), {:.2f}s.",
          mc_upgraded,
          mc_eligible,
          mc_eligible > 0 ? 100.0 * mc_upgraded / mc_eligible : 0.0,
          timer.elapsed() - mc_start);
    }
  }
  if (params_.verbose) {
    logger_->report("BonnRoute DR routing digest {:016x}.", routingDigest());
  }
  writeNets();
  if (logger_->debugCheck(utl::DRT, "bonnroute_same_net_trace", 1)) {
    writeSameNetTrace();
  }
  if (params_.start_check > 0) {
    checkPathStarts();
  }
  if (params_.verbose) {
    // Fingerprint of the routes handed to FlexDR (FNV-1a over nets, wires
    // and vias in net order): equal routes give equal digests across builds.
    uint64_t digest = 14695981039346656037ULL;
    auto mix = [&digest](const int64_t value) {
      digest = (digest ^ static_cast<uint64_t>(value)) * 1099511628211ULL;
    };
    int64_t digest_wires = 0;
    int64_t digest_vias = 0;
    for (const NetData& net : nets_) {
      mix(net.id);
      mix(net.routed);
      for (const OutWire& w : net.wires) {
        mix(w.layer);
        mix(w.begin.x());
        mix(w.begin.y());
        mix(w.end.x());
        mix(w.end.y());
        mix(w.patch);
        digest_wires++;
      }
      for (const OutVia& v : net.vias) {
        for (const char c : v.def->getName()) {
          mix(c);
        }
        mix(v.point.x());
        mix(v.point.y());
        digest_vias++;
      }
    }
    logger_->report("BonnRoute DR output digest {:016x}: {} wires, {} vias.",
                    digest,
                    digest_wires,
                    digest_vias);
  }
  int routed = 0;
  int failed = 0;
  int skipped = 0;
  for (const NetData& net : nets_) {
    routed += net.routed;
    failed += !net.routed && !net.skip;
    skipped += net.skip;
  }
  int64_t searches = 0;
  int64_t heap_pops = 0;
  int64_t held_pops = 0;
  int64_t ray_inline_steps = 0;
  int64_t pattern_fast_hits = 0;
  int64_t settled = 0;
  int64_t intervals = 0;
  int64_t labels = 0;
  int64_t path_region_searches = 0;
  int64_t fast_grid_queries = 0;
  int64_t checker_queries = 0;
  int64_t aborted_searches = 0;
  int64_t connects = 0;
  int64_t own_shape_count = 0;
  size_t peak_scratch = 0;
  for (const Worker& w : workers_) {
    fast_grid_queries += w.fast_grid_queries;
    checker_queries += w.checker_queries;
    aborted_searches += w.aborted_searches;
    connects += w.connects;
    own_shape_count += w.own_shape_count;
    peak_scratch = std::max(
        peak_scratch,
        w.search ? w.search->peakScratchBytes()
                 : (w.interval_search ? w.interval_search->peakScratchBytes()
                                      : size_t{0}));
    searches += w.searches;
    path_region_searches += w.path_region_searches;
    heap_pops += w.heap_pops;
    held_pops += w.held_pops;
    ray_inline_steps += w.ray_inline_steps;
    pattern_fast_hits += w.pattern_fast_hits;
    settled += w.settled;
    if (w.interval_search) {
      intervals += w.interval_search->intervals();
      labels += w.interval_search->labels();
    }
  }
  if (params_.verbose) {
    // Sec. 5.1: halos of the nets' boxes.
    std::vector<int64_t> nets_by_top(graph_.numLayers(), 0);
    std::vector<int64_t> nets_by_access(graph_.numLayers(), 0);
    std::vector<int64_t> nets_by_halo;
    for (const NetData& net : nets_) {
      if (net.skip) {
        continue;
      }
      nets_by_top[netTopLayer(net)]++;
      nets_by_access[netAccessTopLayer(net)]++;
      const size_t halo = static_cast<size_t>(netHaloTiles(net));
      if (nets_by_halo.size() <= halo) {
        nets_by_halo.resize(halo + 1, 0);
      }
      nets_by_halo[halo]++;
    }
    std::string by_layer;
    int64_t wide_nets = 0;
    for (const NetData& net : nets_) {
      wide_nets += !net.skip && net.wide_shapes;
    }
    for (int z = 0; z < graph_.numLayers(); z++) {
      by_layer += fmt::format(
          "{}{} area {} (narrow {}) tiles ({} nets) access {} (narrow {}) "
          "tiles ({} nets)",
          z == 0 ? "" : ", ",
          layers_[z].layer->getName(),
          area_halo_tiles_[z],
          narrow_area_halo_tiles_[z],
          nets_by_top[z],
          access_halo_tiles_[z],
          narrow_access_halo_tiles_[z],
          nets_by_access[z]);
    }
    std::string by_halo;
    for (size_t h = 0; h < nets_by_halo.size(); h++) {
      if (nets_by_halo[h] > 0) {
        by_halo += fmt::format(" {}:{}", h, nets_by_halo[h]);
      }
    }
    // narrowReach() grows with the classes interned during routing; the
    // halos assume it stays within narrowRuleReach().
    int reach_layers = 0;
    for (int g = 0; g < shape_classes_.numLayers(); g++) {
      reach_layers
          += shape_classes_.narrowReach(g) > shape_classes_.narrowRuleReach(g);
    }
    logger_->report(
        "BonnRoute DR partition halo by top layer: {}; nets by halo tiles{}; "
        "{} nets with wide shapes use the rule distance; {} wide shape "
        "updates for other nets by partition threads, {} layers whose "
        "narrow class distance exceeds its rule bound.",
        by_layer,
        by_halo,
        wide_nets,
        unexpected_wide_updates_.load(),
        reach_layers);
    // Sec. 4.4 / 5.1: nets that left their guide area.
    int64_t dilated = 0;
    int64_t dilated_routed = 0;
    for (const NetData& net : nets_) {
      if (net.dilated_area) {
        dilated++;
        dilated_routed += net.routed;
      }
    }
    int64_t area_deferrals = 0;
    for (const Worker& w : workers_) {
      area_deferrals += w.area_deferrals;
    }
    logger_->report(
        "BonnRoute DR routing areas: {} nets continued in the area dilated "
        "by {} tiles ({} of them routed); {} times a net's next area did "
        "not fit its partition region and the net continued in a later "
        "partition or the tail.",
        dilated,
        params_.retry_dilation,
        dilated_routed,
        area_deferrals);
    if (params_.connection_path_first > 0) {
      int64_t path_first_searches = 0;
      int64_t path_first_found = 0;
      for (const Worker& w : workers_) {
        path_first_searches += w.path_first_searches;
        path_first_found += w.path_first_found;
      }
      logger_->report(
          "BonnRoute DR connection areas: {} connections of nets in a "
          "dilated area or in rip-up mode searched in their guide-path area "
          "first, {} found a path there.",
          path_first_searches,
          path_first_found);
    }
    const br::ShapeGrid::Statistics sg = shape_grid_.statistics();
    const br::FastGrid::Statistics fg = grid_.statistics();
    logger_->report(
        "BonnRoute DR routing space: {} shape-grid intervals ({} cells, {} "
        "shared cells), {} cell configurations, {} shape classes, {} wire "
        "types, {:.1f} MB; fast grid {} intervals for {} vertices, {} via "
        "intervals, {} marked edges, {:.1f} MB; partition halo {} tiles; {} "
        "legality queries, {:.2f}% answered by the fast grid; {} "
        "inconsistent updates.",
        sg.intervals,
        sg.interval_cells,
        sg.shared_cells,
        sg.configurations,
        shape_classes_.size(),
        wire_types_.size(),
        sg.bytes / 1e6,
        fg.wiring_intervals,
        fg.vertices,
        fg.via_intervals,
        fg.marked_edges,
        fg.bytes / 1e6,
        halo_tiles_,
        fast_grid_queries + checker_queries,
        fast_grid_queries + checker_queries > 0
            ? 100.0 * fast_grid_queries / (fast_grid_queries + checker_queries)
            : 100.0,
        inconsistent_updates_.load());
    logger_->report(
        "BonnRoute DR search scratch: peak {:.1f} MB per worker, budget {} "
        "MB, {} searches stopped at the budget.",
        peak_scratch / 1e6,
        params_.search_label_mb,
        aborted_searches);
    logger_->report(
        "BonnRoute DR own shapes: {} connects, {:.1f} own shapes (pins, "
        "reservations, cut projections) per connect, read through the "
        "fast-grid overlay.",
        connects,
        connects > 0 ? static_cast<double>(own_shape_count) / connects : 0.0);
    if (wire_types_.size() > 1) {
      // Sec. 3.2 / 3.6: wire types, nets routed with each, fast ones.
      std::vector<int> routed_by_type(wire_types_.size(), 0);
      std::vector<int> nets_by_type(wire_types_.size(), 0);
      int ndr_skipped = 0;
      for (const NetData& net : nets_) {
        nets_by_type[net.wire_type] += !net.skip;
        routed_by_type[net.wire_type] += net.routed;
        ndr_skipped += net.skip && net.net->hasNDR();
      }
      std::string types;
      for (size_t t = 0; t < wire_types_.size(); t++) {
        types += (t == 0 ? "" : ", ") + wire_types_[t].name + " "
                 + std::to_string(routed_by_type[t]) + "/"
                 + std::to_string(nets_by_type[t]) + " routed"
                 + (static_cast<int>(t) < fast_types_ ? " (fast)" : "");
      }
      logger_->report(
          "BonnRoute DR wire types: {}; {} fast; {} NDR nets skipped.",
          types,
          fast_types_,
          ndr_skipped);
    }
    logger_->report(
        "BonnRoute DR: {} threads, parallel phase until {:.2f}s, {} nets "
        "to {}.",
        workers_.size(),
        parallel_time,
        failed_first.size(),
        params_.ripup ? "the rip-up phase" : "FlexDR");
    logger_->report(
        "BonnRoute DR: {} layers, {} track-graph vertices, setup {:.2f}s.",
        graph_.numLayers(),
        graph_.numVertices(),
        setup_time);
    if (params_.use_intervals) {
      std::array<int64_t, br::IntervalSearch::kNumIntervalEnds> ends{};
      int64_t vertices = 0;
      int64_t count = 0;
      for (const Worker& w : workers_) {
        if (!w.interval_search) {
          continue;
        }
        for (int e = 0; e < br::IntervalSearch::kNumIntervalEnds; e++) {
          ends[e] += w.interval_search->intervalEnds(
              static_cast<br::IntervalSearch::IntervalEnd>(e));
        }
        vertices += w.interval_search->intervalVertices();
        count += w.interval_search->intervals();
      }
      logger_->report(
          "BonnRoute DR intervals: {:.2f} vertices per interval; interval "
          "ends: track {}, start vertex {}, neighbour {}, wire edge {}, jog "
          "property {}, via property {}, future cost slope {}.",
          count > 0 ? static_cast<double>(vertices) / count : 0.0,
          ends[0],
          ends[1],
          ends[2],
          ends[3],
          ends[4],
          ends[5],
          ends[6]);
    }
    logger_->report(
        "BonnRoute DR partitions: {:.2f}s wall, {:.1f}% of {} threads busy "
        "({:.1f}% of the usable regions).",
        partition_wall_,
        partition_wall_ > 0
            ? 100.0 * partition_busy_ / (partition_wall_ * workers_.size())
            : 0.0,
        workers_.size(),
        partition_capacity_ > 0 ? 100.0 * partition_busy_ / partition_capacity_
                                : 0.0);
    if (params_.potential != 0) {
      double potential_seconds = 0;
      for (const Worker& w : workers_) {
        potential_seconds += w.potential_seconds;
      }
      logger_->report("BonnRoute DR: {:.2f}s thread time preparing potentials.",
                      potential_seconds);
      int64_t prepares[3] = {0, 0, 0};
      int64_t fallbacks = 0;
      int64_t checks = 0;
      int64_t mismatches = 0;
      int64_t check_pops = 0;
      int64_t check_settled = 0;
      int64_t check_plain_pops = 0;
      int64_t check_plain_settled = 0;
      for (const Worker& w : workers_) {
        fallbacks += w.potential_fallbacks;
        checks += w.potential_checks;
        mismatches += w.potential_mismatches;
        check_pops += w.potential_check_pops;
        check_settled += w.potential_check_settled;
        check_plain_pops += w.potential_check_plain_pops;
        check_plain_settled += w.potential_check_plain_settled;
        for (int m = 0; m < 3; m++) {
          prepares[m] += w.potential.prepares(
              static_cast<br::PotentialOracle::Model>(m));
        }
      }
      if (prepares[2] > 0) {
        double build_seconds = 0;
        double propagation_seconds = 0;
        int64_t columns = 0;
        int64_t rows = 0;
        int64_t elements = 0;
        int64_t pops = 0;
        for (const Worker& w : workers_) {
          build_seconds += w.potential.buildSeconds();
          propagation_seconds += w.potential.propagationSeconds();
          columns += w.potential.tileColumns();
          rows += w.potential.tileRows();
          elements += w.potential.generalCounters().boundary_elements;
          pops += w.potential.generalCounters().heap_pops;
        }
        const double n = static_cast<double>(prepares[2]);
        logger_->report(
            "BonnRoute DR: general potential: tile models {:.2f}s, "
            "propagation {:.2f}s thread time; per preparation {:.1f} x {:.1f} "
            "tiles, {:.0f} boundary elements, {:.0f} heap pops.",
            build_seconds,
            propagation_seconds,
            columns / n,
            rows / n,
            elements / n,
            pops / n);
      }
      logger_->report(
          "BonnRoute DR: potential {}: {} l1, {} simple, {} general "
          "preparations, {} general fallbacks to pi_H, {} of {} checked "
          "searches differ from pi_H.",
          params_.potential,
          prepares[0],
          prepares[1],
          prepares[2],
          fallbacks,
          mismatches,
          checks);
      if (checks > 0) {
        logger_->report(
            "BonnRoute DR: potential check: {} searches repeated with pi_H in "
            "the same state; heap pops {} with the potential, {} with pi_H; "
            "settled vertices {} with the potential, {} with pi_H.",
            checks,
            check_pops,
            check_plain_pops,
            check_settled,
            check_plain_settled);
      }
    }
    if (params_.spreading && extra_space_nets_ > 0) {
      logger_->report(
          "BonnRoute DR: wire spreading from global routing extra space: "
          "{} nets, {} net layer tiles.",
          extra_space_nets_,
          extra_space_tiles_);
    }
    if (params_.spreading) {
      logger_->report(
          "BonnRoute DR: wire spreading in {} of {} layer tiles (GR "
          "utilization <= {}%).",
          spread_tile_count_,
          static_cast<int64_t>(graph_.numLayers()) * tiles_x_ * tiles_y_,
          params_.spread_utilization);
    }
    if (timingAware()) {
      logger_->report(
          "BonnRoute DR timing: {} annotated nets, {} spread-critical, {} "
          "layer-penalized, {} priority signal nets.",
          timing_annotated_nets_,
          spread_critical_nets_,
          layer_penalty_nets_,
          timing_priority_nets_);
      std::vector<int64_t> clk_wl(graph_.numLayers(), 0);
      int64_t clk_total = 0;
      for (const NetData& net : nets_) {
        if (net.skip || !net.routed || !net.net->isClock()) {
          continue;
        }
        for (const OutWire& w : net.wires) {
          if (w.patch || w.layer < 0
              || w.layer >= static_cast<int>(z_of_fr_.size())) {
            continue;
          }
          const int z = z_of_fr_[w.layer];
          if (z >= 0 && z < graph_.numLayers()) {
            const int64_t len = std::abs(w.end.x() - w.begin.x())
                                + std::abs(w.end.y() - w.begin.y());
            clk_wl[z] += len;
            clk_total += len;
          }
        }
      }
      if (clk_total > 0) {
        const double dbu
            = static_cast<double>(design_->getTech()->getDBUPerUU());
        std::string dist;
        for (int z = 0; z < graph_.numLayers(); z++) {
          if (clk_wl[z] == 0) {
            continue;
          }
          if (!dist.empty()) {
            dist += ", ";
          }
          dist += fmt::format(
              "{}: {:.1f}um", layers_[z].layer->getName(), clk_wl[z] / dbu);
        }
        logger_->report(
            "BonnRoute DR clock WL ({:.1f}um): {}.", clk_total / dbu, dist);
      }
    }
    if (params_.reservations) {
      logger_->report(
          "BonnRoute DR: {} input wires, {} reserved runs, discount {}/{}.",
          input_wires_,
          input_reserved_,
          params_.discount_numerator,
          params_.discount_denominator);
    }
    reportLeftNets();
    logger_->report(
        "BonnRoute DR: routed {} nets, {} left to FlexDR, {} skipped; {} "
        "searches ({}), {} heap pops, {} settled vertices, {} intervals, "
        "{} interval labels, {} rip-ups, {} restored rip-up sequences, "
        "{} guide-path region searches, {:.2f}s.",
        routed,
        failed,
        skipped,
        searches,
        params_.use_intervals ? "interval labels" : "vertex labels",
        heap_pops,
        settled,
        intervals,
        labels,
        serial_ripup_.events,
        serial_ripup_.rollbacks,
        path_region_searches,
        timer.elapsed());
    if (!params_.use_intervals) {
      logger_->report(
          "BonnRoute DR vertex search queue: {} of {} heap pops answered by "
          "the last pushed item ({:.1f}%), {} inline ray steps, {} of {} "
          "pattern fast-path ({:.1f}%) ({:.2f} pops/settled, {:.2f} "
          "fast-grid/settled).",
          held_pops,
          heap_pops,
          heap_pops > 0 ? 100.0 * held_pops / heap_pops : 0.0,
          ray_inline_steps,
          pattern_fast_hits,
          searches,
          searches > 0 ? 100.0 * pattern_fast_hits / searches : 0.0,
          settled > 0 ? static_cast<double>(heap_pops) / settled : 0.0,
          settled > 0 ? static_cast<double>(fast_grid_queries) / settled : 0.0);
    }
    if (params_.same_net_labels > 0 && !params_.use_intervals) {
      br::LabelStatistics labels;
      for (const Worker& w : workers_) {
        if (w.search) {
          labels.add(w.search->labelStatistics());
        }
      }
      logger_->info(
          utl::DRT,
          9300,
          "BonnRoute DR same-net labels: {} paths checked, {} with rule "
          "violations ({} of a via against the net's pins and routed "
          "connections, {} between two vias of the path, {} against the "
          "access path of the source, {} of the target); {} label searches: "
          "{} resolved, {} improved, {} without a progression, {} with a "
          "repeated vertex, {} no better, {} stopped at the effort or detour "
          "bound; {} "
          "violations left; {} labels settled for {} vertices settled by the "
          "plain searches of these connections, {} labels created ({} with a "
          "via or source type); path cost added {:.1f} pitches of the bottom "
          "layer; {:.2f} thread-s.",
          labels.checked_paths,
          labels.violating_paths,
          labels.static_violations,
          labels.pair_violations,
          labels.source_violations,
          labels.target_violations,
          labels.label_searches,
          labels.resolved,
          labels.improved,
          labels.no_progression,
          labels.repeated_vertex,
          labels.not_better,
          labels.effort_stops,
          labels.violations_left,
          labels.label_settled,
          labels.plain_settled,
          labels.label_nodes,
          labels.anchored_nodes,
          static_cast<double>(labels.added_cost)
              / (static_cast<double>(layers_[0].pitch) * unit()),
          labels.seconds);
      // Conservation: every violating path (every path in mode 2, none in
      // mode 3) gets one label search with one outcome.
      const int64_t outcomes = labels.resolved + labels.improved
                               + labels.no_progression + labels.repeated_vertex
                               + labels.not_better + labels.effort_stops;
      const int64_t expected = params_.same_net_labels >= 3 ? 0
                               : params_.same_net_labels == 2
                                   ? labels.checked_paths
                                   : labels.violating_paths;
      if (outcomes != labels.label_searches
          || labels.label_searches != expected) {
        logger_->warn(utl::DRT,
                      9301,
                      "BonnRoute DR same-net labels: {} label searches, {} "
                      "outcomes, {} expected searches.",
                      labels.label_searches,
                      outcomes,
                      expected);
      }
      if (logger_->debugCheck(utl::DRT, "bonnroute_same_net_labels", 1)) {
        // SameNetLabelRules::countConflicts, LabelStatistics::conflicts.
        const char* rules[4] = {"via / net's pins and routed connections",
                                "via / via",
                                "via / source access path",
                                "via / target access path"};
        const char* families[4] = {"cut",
                                   "metal spacing only",
                                   "metal with a line-end rule",
                                   "metal side or corner rules"};
        for (int rule = 0; rule < 4; rule++) {
          for (int family = 0; family < 4; family++) {
            const int64_t* c = labels.conflicts[rule][family];
            if (c[0] + c[1] + c[2] + c[3] == 0) {
              continue;
            }
            logger_->report(
                "BonnRoute DR same-net label conflicts of the plain paths: {} "
                "| {}: {} gaps left open, {} filled by the net's other shapes, "
                "the access paths or the straight run, {} filled only with the "
                "path's own wires and vias, {} diagonal.",
                rules[rule],
                families[family],
                c[0],
                c[1],
                c[2],
                c[3]);
          }
        }
      }
    }
    br::CleanupStats cleanup;
    int64_t regenerations = 0;
    int64_t regenerated_paths = 0;
    int64_t access_failures = 0;
    for (const Worker& w : workers_) {
      access_failures += w.access_failures;
      cleanup.add(w.cleanup);
      regenerations += w.regenerations;
      regenerated_paths += w.regenerated_paths;
    }
    if (params_.offtrack_access) {
      logger_->report(
          "BonnRoute DR: {} dynamic access path generations added {} paths; "
          "{} connections failed for a pin without feasible access option.",
          regenerations,
          regenerated_paths,
          access_failures);
      if (params_.offtrack_access_report > 0) {
        reportAccessFailures();
      }
    }
    logger_->report(
        "BonnRoute DR contact guard: {} nets with {} truncated pin contacts "
        "away from access points left to FlexDR; {} via pads on pins away "
        "from access points (not FlexDR terms, kept); {} via pads at access "
        "points marked connected; {} nets with wrong-way or off-track wires "
        "on on-track-only layers left to FlexDR; {} same-net notch fills.",
        guard_nets_,
        guard_contacts_,
        guard_via_contacts_,
        connected_vias_,
        wrong_way_nets_,
        notch_fills_);
    logger_->report(
        "BonnRoute DR pin contacts: {} nets with {} pins without a FlexDR "
        "pin contact (truncated wire end or connected via) left to FlexDR.",
        uncontacted_nets_,
        uncontacted_pins_);
    if (params_.postprocess) {
      logger_->report(
          "BonnRoute DR post-processing: {} layer runs, same-net violations "
          "{} -> {} ({} jog shifts, {} notch collapses), {} min-area pieces, "
          "{} extended.",
          cleanup.runs,
          cleanup.violations_before,
          cleanup.violations_after,
          cleanup.moved_segments,
          cleanup.collapsed_notches,
          cleanup.area_violations,
          cleanup.area_fixed);
    }
  }
}

}  // namespace drt
