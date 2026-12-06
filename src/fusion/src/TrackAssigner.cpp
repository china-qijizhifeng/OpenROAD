// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/TrackAssigner.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

namespace ord::fusion {

TrackAssigner::TrackAssigner(const TrackPanelConfig& config)
{
  setConfig(config);
}

void TrackAssigner::setConfig(const TrackPanelConfig& config)
{
  config_ = config;
  config_.num_tracks = std::max(1, config_.num_tracks);
  config_.unit_ground_cap_per_dbu
      = std::max(0.0, config_.unit_ground_cap_per_dbu);
  config_.unit_coupling_cap_per_dbu
      = std::max(0.0, config_.unit_coupling_cap_per_dbu);
  config_.displacement_weight = std::max(0.0, config_.displacement_weight);
  config_.si_coupling_weight = std::max(0.0, config_.si_coupling_weight);
  config_.timing_window_margin = std::max(0.0, config_.timing_window_margin);
}

int64_t TrackAssigner::parallelRunLength(const TrackSegment& a,
                                         const TrackSegment& b)
{
  const int64_t a0 = std::min(a.start, a.end);
  const int64_t a1 = std::max(a.start, a.end);
  const int64_t b0 = std::min(b.start, b.end);
  const int64_t b1 = std::max(b.start, b.end);
  const int64_t lo = std::max(a0, b0);
  const int64_t hi = std::min(a1, b1);
  return hi > lo ? (hi - lo) : 0;
}

double TrackAssigner::timingWindowSwitchingFactor(const TrackSegment& a,
                                                  const TrackSegment& b,
                                                  const double margin)
{
  const double a0 = std::min(a.timing_window_earliest, a.timing_window_latest);
  const double a1 = std::max(a.timing_window_earliest, a.timing_window_latest);
  const double b0 = std::min(b.timing_window_earliest, b.timing_window_latest);
  const double b1 = std::max(b.timing_window_earliest, b.timing_window_latest);

  const double m = std::max(0.0, margin);
  const double lo = std::max(a0 - m, b0 - m);
  const double hi = std::min(a1 + m, b1 + m);
  if (hi < lo) {
    return 0.0;
  }
  const double span_a = std::max(1e-9, (a1 - a0) + 2.0 * m);
  const double span_b = std::max(1e-9, (b1 - b0) + 2.0 * m);
  const double overlap_ratio
      = std::clamp((hi - lo) / std::min(span_a, span_b), 0.0, 1.0);
  // Simultaneous switching ranges from 1.0 (touching window) to 2.0 (full
  // worst-case opposite-direction switching Miller factor).
  return 1.0 + overlap_ratio;
}

TrackAssignResult TrackAssigner::assignPanel(
    const std::vector<TrackSegment>& segments) const
{
  TrackAssignResult result;
  if (segments.empty()) {
    return result;
  }

  // Normalize segment spans and build canonical deterministic processing order.
  std::vector<TrackSegment> norm = segments;
  int32_t max_ndr = 0;
  for (TrackSegment& seg : norm) {
    if (seg.start > seg.end) {
      std::swap(seg.start, seg.end);
    }
    seg.criticality = std::clamp(seg.criticality, 0.0, 1.0);
    seg.ndr_extra_tracks = std::max(0, seg.ndr_extra_tracks);
    max_ndr = std::max(max_ndr, seg.ndr_extra_tracks);
    seg.preferred_track
        = std::clamp(seg.preferred_track, 0, config_.num_tracks - 1);
  }

  std::vector<size_t> order(norm.size());
  for (size_t i = 0; i < norm.size(); ++i) {
    order[i] = i;
  }
  std::sort(order.begin(), order.end(), [&](const size_t ia, const size_t ib) {
    const TrackSegment& a = norm[ia];
    const TrackSegment& b = norm[ib];
    const int64_t len_a = static_cast<int64_t>(a.end) - a.start;
    const int64_t len_b = static_cast<int64_t>(b.end) - b.start;
    return std::make_tuple(-a.criticality,
                           -len_a,
                           -a.ndr_extra_tracks,
                           a.net_db_id,
                           a.segment_id)
           < std::make_tuple(-b.criticality,
                             -len_b,
                             -b.ndr_extra_tracks,
                             b.net_db_id,
                             b.segment_id);
  });

  // Compact L1-friendly per-track placed segment spans.
  struct PlacedSpan
  {
    int32_t start = 0;
    int32_t end = 0;
    uint32_t net_db_id = 0;
    int32_t ndr_extra_tracks = 0;
    size_t seg_idx = 0;
  };
  std::vector<std::vector<PlacedSpan>> track_spans(
      static_cast<size_t>(config_.num_tracks));
  std::vector<int32_t> assigned_track(norm.size(), -1);
  std::vector<bool> overflow_flags(norm.size(), false);

  auto conflicts_on_track
      = [&](const TrackSegment& seg, const int32_t track) -> bool {
    // Only tracks within max_ndr of `track` can possibly violate spacing.
    const int32_t t_lo = std::max(0, track - max_ndr);
    const int32_t t_hi = std::min(config_.num_tracks - 1, track + max_ndr);
    for (int32_t t = t_lo; t <= t_hi; ++t) {
      const int32_t track_dist = std::abs(t - track);
      for (const PlacedSpan& other : track_spans[static_cast<size_t>(t)]) {
        if (other.net_db_id == seg.net_db_id && track_dist > 0) {
          continue;
        }
        if (seg.end <= other.start || other.end <= seg.start) {
          continue;
        }
        if (track_dist == 0) {
          return true;
        }
        const int32_t required_spacing
            = std::max(seg.ndr_extra_tracks, other.ndr_extra_tracks);
        if (track_dist <= required_spacing) {
          return true;
        }
      }
    }
    return false;
  };

  auto track_cost = [&](const TrackSegment& seg,
                        const int32_t track,
                        const double base_cost) -> double {
    double cost = base_cost;
    for (const int32_t adj : {track - 1, track + 1}) {
      if (adj < 0 || adj >= config_.num_tracks) {
        continue;
      }
      for (const PlacedSpan& other_span :
           track_spans[static_cast<size_t>(adj)]) {
        if (other_span.net_db_id == seg.net_db_id) {
          continue;
        }
        const int32_t lo = std::max(seg.start, other_span.start);
        const int32_t hi = std::min(seg.end, other_span.end);
        if (hi <= lo) {
          continue;
        }
        const TrackSegment& other = norm[other_span.seg_idx];
        const double sw = timingWindowSwitchingFactor(
            seg, other, config_.timing_window_margin);
        const double raw_c
            = static_cast<double>(hi - lo) * config_.unit_coupling_cap_per_dbu;
        // Static adjacency term (0.15) plus dominant co-active SI coupling.
        const double crit = 0.25 + seg.criticality + other.criticality;
        cost += config_.si_coupling_weight * raw_c * crit * (0.15 + sw);
      }
    }
    return cost;
  };

  for (const size_t idx : order) {
    const TrackSegment& seg = norm[idx];
    int32_t best_track = -1;
    double best_cost = std::numeric_limits<double>::infinity();
    int32_t best_disp = std::numeric_limits<int32_t>::max();

    // Expand outward from preferred_track so branch-and-bound prunes distant
    // tracks as soon as displacement lower-bound exceeds best_cost.
    const int32_t pref = seg.preferred_track;
    const int32_t max_radius = std::max(pref, config_.num_tracks - 1 - pref);
    for (int32_t r = 0; r <= max_radius; ++r) {
      const double disp_lb
          = config_.displacement_weight * static_cast<double>(r);
      if (disp_lb > best_cost + 1e-12) {
        break;
      }
      const int32_t cands[2] = {pref - r, pref + r};
      const int num_cands = (r == 0) ? 1 : 2;
      for (int ci = 0; ci < num_cands; ++ci) {
        const int32_t t = cands[ci];
        if (t < 0 || t >= config_.num_tracks) {
          continue;
        }
        if (conflicts_on_track(seg, t)) {
          continue;
        }
        const double c = track_cost(seg, t, disp_lb);
        if (c < best_cost - 1e-12
            || (std::abs(c - best_cost) <= 1e-12
                && (r < best_disp || (r == best_disp && t < best_track)))) {
          best_cost = c;
          best_disp = r;
          best_track = t;
        }
      }
    }

    if (best_track < 0) {
      // Fallback: place on preferred track and mark overflow.
      best_track = seg.preferred_track;
      overflow_flags[idx] = true;
      ++result.overflow_count;
    }
    assigned_track[idx] = best_track;
    track_spans[static_cast<size_t>(best_track)].push_back(
        {seg.start, seg.end, seg.net_db_id, seg.ndr_extra_tracks, idx});
  }

  // Post-assignment exact PRL and Tier-2 parasitic accounting.
  result.assignments.resize(norm.size());
  std::map<uint32_t, NetTrackParasitics> net_map;

  for (size_t i = 0; i < norm.size(); ++i) {
    const TrackSegment& seg = norm[i];
    const int32_t t = assigned_track[i];
    TrackAssignment out;
    out.segment_id = seg.segment_id;
    out.net_db_id = seg.net_db_id;
    out.assigned_track = t;
    out.overflow = overflow_flags[i];

    const double len
        = static_cast<double>(std::max<int64_t>(0, seg.end - seg.start));
    const double seg_gnd_cap = len * config_.unit_ground_cap_per_dbu;

    for (const int32_t adj : {t - 1, t + 1}) {
      if (adj < 0 || adj >= config_.num_tracks) {
        continue;
      }
      for (const PlacedSpan& other_span :
           track_spans[static_cast<size_t>(adj)]) {
        if (other_span.net_db_id == seg.net_db_id) {
          continue;
        }
        const int32_t lo = std::max(seg.start, other_span.start);
        const int32_t hi = std::min(seg.end, other_span.end);
        if (hi <= lo) {
          continue;
        }
        const TrackSegment& other = norm[other_span.seg_idx];
        const int64_t prl = static_cast<int64_t>(hi - lo);
        const double raw_c
            = static_cast<double>(prl) * config_.unit_coupling_cap_per_dbu;
        const double sw = timingWindowSwitchingFactor(
            seg, other, config_.timing_window_margin);
        out.parallel_run_length += static_cast<double>(prl);
        out.raw_coupling_cap += raw_c;
        out.effective_coupling_cap += raw_c * sw;
      }
    }

    result.total_displacement
        += static_cast<double>(std::abs(t - seg.preferred_track));
    result.total_raw_coupling_cap += out.raw_coupling_cap;
    result.total_effective_coupling_cap += out.effective_coupling_cap;

    NetTrackParasitics& np = net_map[seg.net_db_id];
    np.net_db_id = seg.net_db_id;
    np.ground_cap += seg_gnd_cap;
    np.coupling_cap += out.raw_coupling_cap;
    np.effective_coupling_cap += out.effective_coupling_cap;
    np.total_cap = np.ground_cap + np.effective_coupling_cap;

    result.assignments[i] = out;
  }

  result.net_parasitics.reserve(net_map.size());
  for (const auto& [net_id, np] : net_map) {
    result.net_parasitics.push_back(np);
  }
  return result;
}

uint32_t TrackAssigner::annotateFusionStore(FusionStore& store,
                                            const TrackAssignResult& result)
{
  auto& analysis = store.mutableAnalysis();
  const uint32_t num_net_rows = store.geom().net_alive.size();
  if (analysis.net_total_cap.size() < num_net_rows) {
    analysis.net_total_cap.resize(num_net_rows, 0.0f);
  }
  if (analysis.net_coupling_cap.size() < num_net_rows) {
    analysis.net_coupling_cap.resize(num_net_rows, 0.0f);
  }
  if (analysis.net_rc_tier.size() < num_net_rows) {
    analysis.net_rc_tier.resize(num_net_rows,
                                static_cast<uint8_t>(ParasiticTier::kNone));
  }

  uint32_t updated = 0u;
  for (const NetTrackParasitics& np : result.net_parasitics) {
    const NetHandle h = store.findNet(np.net_db_id);
    if (!store.isAlive(h)) {
      continue;
    }
    analysis.net_coupling_cap[h.index]
        = static_cast<float>(np.effective_coupling_cap);
    analysis.net_total_cap[h.index] = static_cast<float>(np.total_cap);
    analysis.net_rc_tier[h.index] = static_cast<uint8_t>(ParasiticTier::kTrack);
    ++updated;
  }
  return updated;
}

}  // namespace ord::fusion
