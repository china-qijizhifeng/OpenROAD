// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "br/BrAccessFootprint.h"
#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrTailPipeline.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frInst.h"
#include "db/obj/frInstTerm.h"
#include "db/obj/frMaster.h"
#include "db/obj/frNet.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

using br::Cost;
using br::Kind;
using namespace br_detail;

std::string BonnRouteDRImpl::termName(const Term& term) const
{
  if (term.inst_term != nullptr) {
    return term.inst_term->getName() + " ("
           + term.inst_term->getInst()->getMaster()->getName() + ")";
  }
  if (term.bterm != nullptr) {
    return term.bterm->getName() + " (top)";
  }
  return "?";
}

void BonnRouteDRImpl::reportOffTrackAccess() const
{
  int64_t pins = 0;
  int64_t options = 0;
  int64_t pairs = 0;
  int64_t sharing_pairs = 0;
  int64_t common = 0;
  int64_t wire = 0;
  int64_t distinct_wire = 0;
  int64_t catalogue_preferred = 0;
  int64_t catalogue_off_track = 0;
  int64_t primaries = 0;
  int64_t primary_preferred = 0;
  int64_t primary_off_track = 0;
  int64_t primary_tracks = 0;
  int64_t primary_missing = 0;
  int64_t primary_common = 0;
  std::vector<std::string> without;
  for (const NetData& net : nets_) {
    for (const Term& term : net.terms) {
      std::vector<std::vector<br::CatalogueWire>> paths;
      std::vector<int64_t> off_track_of;
      for (const AccessOption& opt : term.options) {
        if (!opt.offtrack) {
          continue;
        }
        std::vector<br::CatalogueWire>& path = paths.emplace_back();
        int64_t off = 0;
        for (const OutWire& w : opt.wires) {
          const bool horizontal = w.begin.y() == w.end.y();
          const br::GeoCoord line = horizontal ? w.begin.y() : w.begin.x();
          const br::GeoCoord a = horizontal ? w.begin.x() : w.begin.y();
          const br::GeoCoord b = horizontal ? w.end.x() : w.end.y();
          path.push_back(
              {w.layer, horizontal, line, std::min(a, b), std::max(a, b)});
          const int z = w.layer >= 0
                                && w.layer < static_cast<int>(z_of_fr_.size())
                            ? z_of_fr_[w.layer]
                            : -1;
          if (z < 0 || horizontal != layers_[z].horizontal) {
            continue;
          }
          const int64_t len = std::abs(int64_t{b} - a);
          catalogue_preferred += len;
          if (!std::ranges::binary_search(graph_.layers[z].tracks, line)) {
            catalogue_off_track += len;
            off += len;
          }
        }
        off_track_of.push_back(off);
      }
      if (paths.empty()) {
        continue;
      }
      pins++;
      options += static_cast<int64_t>(paths.size());
      const br::CatalogueSharing s = br::catalogueSharing(paths);
      pairs += s.pairs;
      sharing_pairs += s.sharing_pairs;
      common += s.common;
      wire += s.wire;
      distinct_wire += s.distinct_wire;
      if (term.primary >= 0 && term.options[term.primary].offtrack) {
        const AccessOption& opt = term.options[term.primary];
        primaries++;
        primary_common += s.common;
        for (const OutWire& w : opt.wires) {
          const int z = w.layer >= 0
                                && w.layer < static_cast<int>(z_of_fr_.size())
                            ? z_of_fr_[w.layer]
                            : -1;
          const bool horizontal = w.begin.y() == w.end.y();
          if (z >= 0 && horizontal == layers_[z].horizontal) {
            primary_preferred += std::abs(int64_t{w.end.x()} - w.begin.x())
                                 + std::abs(int64_t{w.end.y()} - w.begin.y());
          }
        }
        primary_off_track += off_track_of[term.primary];
        br::AccessCandidate c;
        candidateOf(opt, net.id, c);
        primary_tracks += static_cast<int64_t>(c.blocked_tracks.size());
        primary_missing += c.missing_directions;
      } else if (term.primary < 0) {
        int64_t legal = 0;
        for (const AccessOption& opt : term.options) {
          legal += opt.offtrack && optionLegal(opt, net.id, nullptr);
        }
        without.push_back(fmt::format("{}: net {}, {} catalogue paths, {} "
                                      "legal after setup, common wire {}",
                                      termName(term),
                                      net.net->getName(),
                                      paths.size(),
                                      legal,
                                      s.common ? 1 : 0));
      }
    }
  }
  std::ranges::sort(without);
  logger_->info(
      utl::DRT,
      9160,
      "BonnRoute off-track access report: {} pins with catalogues, {} paths; "
      "path pairs sharing wire {} of {} ({:.1f}%); pins whose paths all "
      "share a wire piece {} ({:.1f}%); distinct / total catalogue wire "
      "{:.3f}; preferred-direction catalogue wire off track {:.1f}%; {} "
      "primary paths: preferred-direction wire off track {:.1f}%, {:.2f} "
      "blocked tracks and {:.2f} missing directions per path, {} of them on "
      "pins whose paths all share a wire piece; {} pins with catalogues and "
      "no primary path.",
      pins,
      options,
      sharing_pairs,
      pairs,
      pairs > 0 ? 100.0 * sharing_pairs / pairs : 0.0,
      common,
      pins > 0 ? 100.0 * common / pins : 0.0,
      wire > 0 ? double(distinct_wire) / wire : 0.0,
      catalogue_preferred > 0 ? 100.0 * catalogue_off_track / catalogue_preferred
                              : 0.0,
      primaries,
      primary_preferred > 0 ? 100.0 * primary_off_track / primary_preferred
                            : 0.0,
      primaries > 0 ? double(primary_tracks) / primaries : 0.0,
      primaries > 0 ? double(primary_missing) / primaries : 0.0,
      primary_common,
      without.size());
  for (size_t k = 0;
       k < without.size()
       && k < static_cast<size_t>(params_.offtrack_access_report);
       k++) {
    logger_->info(utl::DRT,
                  9161,
                  "BonnRoute pin without a primary path: {}.",
                  without[k]);
  }
}

void BonnRouteDRImpl::reportAccessFailures() const
{
  std::vector<std::pair<int, int>> failed;
  for (const Worker& w : workers_) {
    failed.insert(failed.end(),
                  w.access_failure_terms.begin(),
                  w.access_failure_terms.end());
  }
  std::ranges::sort(failed);
  std::vector<std::pair<std::pair<int, int>, int>> counted;
  for (const auto& f : failed) {
    if (!counted.empty() && counted.back().first == f) {
      counted.back().second++;
    } else {
      counted.push_back({f, 1});
    }
  }
  std::vector<std::string> pins;
  for (const auto& [f, count] : counted) {
    const NetData& net = nets_[f.first];
    const Term& term = net.terms[f.second];
    pins.push_back(fmt::format("{}: net {}, {} failed connects, primary {}, "
                               "routed {}",
                               termName(term),
                               net.net->getName(),
                               count,
                               term.primary >= 0 ? 1 : 0,
                               net.routed ? 1 : 0));
  }
  std::ranges::sort(pins);
  std::vector<std::string> left;
  int64_t left_without_primary = 0;
  int64_t left_with_failure = 0;
  for (const NetData& net : nets_) {
    if (net.routed || net.skip) {
      continue;
    }
    int without_primary = 0;
    int with_failure = 0;
    for (size_t t = 0; t < net.terms.size(); t++) {
      const Term& term = net.terms[t];
      without_primary += term.primary < 0
                         && std::ranges::any_of(term.options,
                                                [](const AccessOption& o) {
                                                  return o.offtrack;
                                                });
      with_failure += std::ranges::binary_search(
          failed, std::pair<int, int>(net.id, static_cast<int>(t)));
    }
    left_without_primary += without_primary > 0;
    left_with_failure += with_failure > 0;
    left.push_back(fmt::format("{}: {} pins, {} with catalogues and no "
                               "primary path, {} with failed connects",
                               net.net->getName(),
                               net.terms.size(),
                               without_primary,
                               with_failure));
  }
  std::ranges::sort(left);
  logger_->info(utl::DRT,
                9162,
                "BonnRoute access failures: {} pins in {} failed connects; "
                "{} nets left to FlexDR, {} with a pin without a primary "
                "path, {} with a pin of a failed connect.",
                pins.size(),
                failed.size(),
                left.size(),
                left_without_primary,
                left_with_failure);
  const size_t limit = static_cast<size_t>(params_.offtrack_access_report);
  for (size_t k = 0; k < pins.size() && k < limit; k++) {
    logger_->info(
        utl::DRT, 9163, "BonnRoute pin of failed connects: {}.", pins[k]);
  }
  for (size_t k = 0; k < left.size() && k < limit; k++) {
    logger_->info(utl::DRT, 9164, "BonnRoute net left to FlexDR: {}.", left[k]);
  }
}

void BonnRouteDRImpl::logSearchStatistics(const NetData& net,
                                      const Worker& worker,
                                      const br::SearchRequest& request,
                                      const br::SearchResult& result,
                                      const bool path_region,
                                      const int dilation,
                                      const bool ripup) const
{
  if (!logger_->debugCheck(utl::DRT, "bonnroute_search", 1)) {
    return;
  }
  // Mode: tail (speculative with an effort budget), tail-unbudgeted
  // (speculative without one: the deferred pass), serial-ripup (a search
  // that may rip up), region (any other: partitions and the rip-up phase's
  // plain connects); the stage follows from the next stage summary line.
  const char* mode = worker.speculative
                         ? (worker.effort_budget > 0 ? "tail"
                                                     : "tail-unbudgeted")
                         : (ripup ? "serial-ripup" : "region");
  const br::Region& region = *request.region;
  logger_->debug(
      utl::DRT,
      "bonnroute_search",
      "search net {} worker {} mode {} level {} dilation {} found {} "
      "aborted {} settled {} pops {} pushes {} fast_grid {} checker {} "
      "run_pops {} run_continuations {} sources {} targets {} target_boxes "
      "{} potential {} region_layer_tiles {} region_box {} {} {} {} terms "
      "{}",
      net.id,
      &worker - workers_.data(),
      mode,
      path_region ? "path" : "full",
      dilation,
      result.found ? 1 : 0,
      result.aborted ? 1 : 0,
      result.settled,
      result.heap_pops,
      result.heap_pushes,
      result.fast_grid_queries,
      result.checker_queries,
      result.run_label_pops,
      result.run_continuations,
      request.sources.size(),
      request.targets.size(),
      request.target_boxes.size(),
      request.future_cost != nullptr ? 1 : 0,
      region.touched.size(),
      region.bx_lo,
      region.by_lo,
      region.bx_hi,
      region.by_hi,
      net.terms.size());
}

std::string BonnRouteDRImpl::traceAccesses(const br::AccessFootprint& footprint,
                                       const bool tiles)
{
  static constexpr std::array<const char*, 6> kResources
      = {"sR", "sW", "wR", "wW", "fR", "fW"};
  std::string out;
  if (!tiles) {
    for (const auto& [key, box] : footprint.detailBoxes()) {
      if (box.empty()) {
        continue;
      }
      out += fmt::format(" {}/{}:{},{},{},{}",
                         kResources[key.first],
                         key.second,
                         box.xlo,
                         box.ylo,
                         box.xhi,
                         box.yhi);
    }
    return out;
  }
  std::vector<uint64_t> keys(footprint.detailTiles().begin(),
                             footprint.detailTiles().end());
  std::ranges::sort(keys);
  uint64_t group = ~uint64_t{0};
  for (const uint64_t key : keys) {
    const uint64_t g = key >> 48;
    if (g != group) {
      group = g;
      out += fmt::format(" {}/{}:", kResources[(g >> 8) & 0xff], g & 0xff);
    } else {
      out += ';';
    }
    out += fmt::format(
        "{}.{}", (key >> 24) & 0xffffff, key & 0xffffff);
  }
  return out;
}

void BonnRouteDRImpl::writeTrace(const std::vector<std::string>& lines)
{
  if (!dependency_trace_out_) {
    const char* dir = std::getenv("RESULTS_DIR");
    const std::string path = std::string(dir != nullptr ? dir : ".")
                             + "/bonnroute_dependency_trace.txt";
    dependency_trace_out_ = std::make_unique<std::ofstream>(path);
    if (params_.verbose) {
      logger_->report("BonnRoute DR dependency trace: {}.", path);
    }
  }
  for (const std::string& line : lines) {
    *dependency_trace_out_ << line << '\n';
  }
  dependency_trace_out_->flush();
}

void BonnRouteDRImpl::beginFootprint(Worker& worker,
                                 const NetData& net,
                                 const FootprintPhase phase,
                                 const br::TileBox& box)
{
  worker.footprint_phase = phase;
  worker.footprint.begin(net.id, box);
}

void BonnRouteDRImpl::endFootprint(Worker& worker,
                               const NetData& net,
                               const br::TileBox* region)
{
  const br::AccessFootprint& footprint = worker.footprint;
  FootprintStats& stats = worker.footprint_stats;
  const int phase = worker.footprint_phase;
  stats.units[phase]++;
  if (footprint.unitViolations() > 0) {
    stats.outside_box_units[phase]++;
  }
  const br::TileBox accessed = footprint.accessed();
  if (region != nullptr && !region->contains(accessed)) {
    stats.outside_region_units[phase]++;
    if (stats.region_examples.size() < 8) {
      stats.region_examples.push_back(fmt::format(
          "net {} ({}): tiles [{}, {}] - [{}, {}], region [{}, {}] - [{}, {}]",
          net.id,
          net.net->getName(),
          accessed.xlo,
          accessed.ylo,
          accessed.xhi,
          accessed.yhi,
          region->xlo,
          region->ylo,
          region->xhi,
          region->yhi));
    }
  }
  // Reach beyond the core box, per step: reads and writes.
  const br::TileBox core = netCoreTileBox(net);
  for (int step = 0; step < kNumFootprintSteps; step++) {
    for (int write = 0; write < 2; write++) {
      const br::TileBox& box
          = write != 0 ? footprint.writes(step) : footprint.reads(step);
      if (!box.empty()) {
        const int reach
            = std::min(core.reachOf(box), FootprintStats::kReachBins - 1);
        stats.reach[phase][step][write][reach]++;
      }
    }
  }
}

void BonnRouteDRImpl::reportFootprints()
{
  static constexpr std::array<const char*, kNumFootprintPhases> kPhaseNames{
      "region", "tail search", "tail commit"};
  static constexpr std::array<const char*, kNumFootprintSteps> kStepNames{
      "access", "regenerate", "search", "retry search", "commit", "release"};
  FootprintStats total;
  int64_t records = 0;
  int64_t violations = 0;
  std::vector<br::AccessFootprint::Violation> examples;
  for (const Worker& w : workers_) {
    const FootprintStats& s = w.footprint_stats;
    for (int phase = 0; phase < kNumFootprintPhases; phase++) {
      total.units[phase] += s.units[phase];
      total.outside_box_units[phase] += s.outside_box_units[phase];
      total.outside_region_units[phase] += s.outside_region_units[phase];
      for (int step = 0; step < kNumFootprintSteps; step++) {
        for (int write = 0; write < 2; write++) {
          for (int bin = 0; bin < FootprintStats::kReachBins; bin++) {
            total.reach[phase][step][write][bin]
                += s.reach[phase][step][write][bin];
          }
        }
      }
    }
    total.region_examples.insert(total.region_examples.end(),
                                 s.region_examples.begin(),
                                 s.region_examples.end());
    records += w.footprint.records();
    violations += w.footprint.violationCount();
    examples.insert(examples.end(),
                    w.footprint.violations().begin(),
                    w.footprint.violations().end());
  }
  int64_t outside_box = 0;
  int64_t outside_region = 0;
  for (int phase = 0; phase < kNumFootprintPhases; phase++) {
    outside_box += total.outside_box_units[phase];
    outside_region += total.outside_region_units[phase];
  }
  logger_->report(
      "BonnRoute DR access footprint check: {} region units, {} tail search "
      "units, {} tail commit units, {} recorded accesses; box margin {} "
      "tiles (retry dilation {} + halo {}) at most; {} accesses outside the "
      "net box in {} units, {} units outside their region.",
      total.units[kPhaseRegion],
      total.units[kPhaseTailSearch],
      total.units[kPhaseTailCommit],
      records,
      params_.guide_dilation + params_.retry_dilation + halo_tiles_,
      params_.guide_dilation + params_.retry_dilation,
      halo_tiles_,
      violations,
      outside_box,
      outside_region);
  for (int phase = 0; phase < kNumFootprintPhases; phase++) {
    for (int step = 0; step < kNumFootprintSteps; step++) {
      for (int write = 0; write < 2; write++) {
        const FootprintStats::Histogram& h = total.reach[phase][step][write];
        int64_t units = 0;
        std::string bins;
        for (int bin = 0; bin < FootprintStats::kReachBins; bin++) {
          units += h[bin];
          bins += fmt::format(" {}:{}", bin, h[bin]);
        }
        if (units == 0) {
          continue;
        }
        logger_->report(
            "BonnRoute DR access footprint reach: phase {} step {} {} units "
            "{} tiles beyond the core box{}.",
            kPhaseNames[phase],
            kStepNames[step],
            write != 0 ? "writes" : "reads",
            units,
            bins);
      }
    }
  }
  if (violations == 0 && outside_region == 0) {
    return;
  }
  std::string detail;
  for (size_t k = 0; k < examples.size() && k < 8; k++) {
    const br::AccessFootprint::Violation& v = examples[k];
    detail += fmt::format(
        "\n  net {} ({}) step {} {} layer {}: tiles [{}, {}] - [{}, {}], "
        "box [{}, {}] - [{}, {}]",
        v.unit,
        v.unit >= 0 && v.unit < static_cast<int>(nets_.size())
            ? nets_[v.unit].net->getName()
            : std::string("-"),
        kStepNames[std::clamp(v.step, 0, kNumFootprintSteps - 1)],
        br::accessKindName(v.kind),
        v.layer,
        v.tiles.xlo,
        v.tiles.ylo,
        v.tiles.xhi,
        v.tiles.yhi,
        v.allowed.xlo,
        v.allowed.ylo,
        v.allowed.xhi,
        v.allowed.yhi);
  }
  for (size_t k = 0; k < total.region_examples.size() && k < 8; k++) {
    detail += "\n  " + total.region_examples[k];
  }
  logger_->warn(utl::DRT,
                9130,
                "BonnRoute access footprint check failed: {} accesses outside "
                "the net box in {} units, {} units outside their region.{}",
                violations,
                outside_box,
                outside_region,
                detail);
}

void BonnRouteDRImpl::reportTailOutcomes(const std::string& stage,
                                     const br::TailOutcomes& o) const
{
  logger_->info(utl::DRT,
                9134,
                "BonnRoute {} tail outcomes: {} attempts = {} complete + {} "
                "partial + {} conflicts + {} without a route; to the deferred "
                "pass {} ({} partial), to the rip-up phase {} ({} partial).",
                stage,
                o.attempts,
                o.complete,
                o.partial,
                o.conflicts,
                o.failed,
                o.deferred,
                o.deferred_partial,
                o.to_ripup,
                o.to_ripup_partial);
  if (!o.conserved()) {
    logger_->warn(utl::DRT,
                  9135,
                  "BonnRoute {} tail outcomes are not conserved (statistics "
                  "bug).",
                  stage);
  }
}

int BonnRouteDRImpl::blockerKinds(const RShape& shape, const int net) const
{
  int kinds = 0;
  auto scan = [&](const int g, const RShape& s) {
    const br::Coord reach = shape_classes_.reach(g);
    const br::Rect r = brRect(s.rect);
    br::GridWindow pieces;
    shape_grid_.collect(
        g, r.bloated(reach, reach), pieces, /*need_known_rows=*/false);
    const br::PlacedShape placed{r, shapeClass(s, g), 3};
    for (const br::GridPiece& p : pieces.pieces) {
      if (p.owner == net && net >= 0 && br::isOwned(p.type)) {
        continue;
      }
      if (!br::shapesViolate(shape_classes_,
                             placed,
                             br::PlacedShape{p.rect, p.cls, p.line_end_ends})) {
        continue;
      }
      switch (p.type) {
        case br::ShapeType::kBlockage:
          kinds |= 1;
          break;
        case br::ShapeType::kPin:
          kinds |= 2;
          break;
        case br::ShapeType::kReservation:
          kinds |= 4;
          break;
        default:
          kinds |= 8;
          break;
      }
    }
  };
  const int g = gridLayer(shape.layer);
  if (g < 0) {
    return 0;
  }
  scan(g, shape);
  const int above = projectionLayer(g);
  if (above >= 0) {
    RShape projection = shape;
    projection.role = br::ShapeRole::kCutProjection;
    scan(above, projection);
  }
  return kinds;
}

BonnRouteDRImpl::AccessBlock BonnRouteDRImpl::accessBlock(const NetData& net,
                                                  const Term& term) const
{
  AccessBlock best = kAccessNoOption;
  bool any = false;
  std::vector<RShape> via;
  for (const AccessOption& option : term.options) {
    int kinds = 0;
    // The wire at the option's track vertex.
    const auto [x, y] = graph_.point(option.vertex);
    const frCoord half = layers_[option.z].width / 2;
    kinds |= blockerKinds(RShape{layers_[option.z].fr,
                                 odb::Rect(x - half, y - half, x + half, y + half),
                                 br::ShapeRole::kPreferredWire},
                          net.id);
    for (const OutWire& wire : option.wires) {
      kinds |= blockerKinds(wireShape(wire), net.id);
    }
    for (size_t k = 0; k < option.vias.size(); k++) {
      via.clear();
      viaShapes(option.vias[k], via);
      for (size_t s = 0; s < via.size(); s++) {
        int v = blockerKinds(via[s], net.id);
        // Pin access checked the pin-layer pad and the cut of the access
        // point's own via against the fixed surroundings (optionLegal).
        if (static_cast<int>(k) == option.pin_via && s + 1 < via.size()) {
          v &= 4 | 8;
        }
        kinds |= v;
      }
    }
    const AccessBlock block = kinds == 0             ? kAccessFeasible
                              : (kinds & (1 | 2)) != 0 ? kAccessFixed
                              : (kinds & 4) != 0       ? kAccessReservation
                                                       : kAccessRouted;
    best = any ? std::min(best, block) : block;
    any = true;
  }
  return best;
}

void BonnRouteDRImpl::reportLeftNets() const
{
  static constexpr std::array<const char*, kNumLeftSteps> kSteps{
      "none", "access", "no path", "search budget"};
  static constexpr std::array<const char*, kNumRipupOutcomes> kOutcomes{
      "not started",
      "effort budget",
      "depth",
      "no path with rip-up",
      "victim at its rip-up limit",
      "victim not routed again",
      "victim above the rip-up level",
      "victim outside the region"};
  static constexpr std::array<const char*, kNumAccessBlocks> kBlocks{
      "no option",
      "feasible at the end",
      "routed shapes",
      "reservations",
      "fixed shapes or pins"};
  int64_t left = 0;
  int64_t guard_contact = 0;
  int64_t guard_on_track = 0;
  int64_t guard_missing_contact = 0;
  std::array<int64_t, kNumLeftSteps> by_step{};
  std::array<int64_t, kNumRipupOutcomes> by_outcome{};
  std::array<int64_t, kNumAccessBlocks> by_block{};
  const bool trace = logger_->debugCheck(utl::DRT, "bonnroute_left", 1);
  for (const NetData& net : nets_) {
    if (net.routed || net.skip) {
      continue;
    }
    left++;
    AccessBlock block = kAccessNoOption;
    const bool access = net.left_guard == kGuardNone
                        && net.left_step == kLeftAccess && net.left_term >= 0
                        && net.left_term < static_cast<int>(net.terms.size());
    if (net.left_guard == kGuardPinContact) {
      guard_contact++;
    } else if (net.left_guard == kGuardOnTrack) {
      guard_on_track++;
    } else if (net.left_guard == kGuardMissingContact) {
      guard_missing_contact++;
    } else {
      by_step[net.left_step]++;
      by_outcome[net.ripup_outcome]++;
      if (access) {
        block = accessBlock(net, net.terms[net.left_term]);
        by_block[block]++;
      }
    }
    if (trace) {
      logger_->debug(
          utl::DRT,
          "bonnroute_left",
          "left net {} ({}) terms {} hpwl {} guide_tiles {} guard {} step {} "
          "term {} access {} ripup {} ripups {} dilated {}",
          net.id,
          net.net->getName(),
          net.terms.size(),
          net.hpwl,
          net.guide_tiles.size(),
          static_cast<int>(net.left_guard),
          kSteps[net.left_step],
          net.left_term,
          access ? kBlocks[block] : "-",
          kOutcomes[net.ripup_outcome],
          net.ripups,
          net.dilated_area ? 1 : 0);
    }
  }
  logger_->report(
      "BonnRoute DR left nets: {}; output guards: {} pin contact, {} "
      "on-track-only layer, {} without a FlexDR pin contact; last failed "
      "step of the others: {} access ({} pin without an option, {} blocked "
      "by fixed shapes or pins, {} by "
      "reservations, {} by routed shapes, {} feasible at the end), {} no "
      "path, {} search budget, {} none; their rip-up sequence: {} not "
      "started, {} over the effort budget, {} no path with rip-up, {} victim "
      "at its rip-up limit, {} victim not routed again, {} depth, {} victim "
      "above the rip-up level, {} victim outside the region.",
      left,
      guard_contact,
      guard_on_track,
      guard_missing_contact,
      by_step[kLeftAccess],
      by_block[kAccessNoOption],
      by_block[kAccessFixed],
      by_block[kAccessReservation],
      by_block[kAccessRouted],
      by_block[kAccessFeasible],
      by_step[kLeftNoPath],
      by_step[kLeftSearchBudget],
      by_step[kLeftNone],
      by_outcome[kRipupNotStarted],
      by_outcome[kRipupBudget],
      by_outcome[kRipupNoPath],
      by_outcome[kRipupVictimLimit],
      by_outcome[kRipupVictimFailed],
      by_outcome[kRipupDepth],
      by_outcome[kRipupVictimLevel],
      by_outcome[kRipupVictimOutside]);
}

}  // namespace drt
