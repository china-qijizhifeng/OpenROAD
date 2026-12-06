// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "br/BrIncrementalCore.h"

namespace drt::br {

// Trigger reasons emitted by BonnRouteDR when a local routing patch cannot
// converge cleanly with pure rip-up & reroute.
enum class PatchEcoTrigger : uint8_t
{
  kDrcStuck = 0,
  kPinAccessFail = 1,
  kTimingCriticalDetour = 2,
};

struct PatchEcoBBox
{
  int32_t x_min = 0;
  int32_t y_min = 0;
  int32_t x_max = 0;
  int32_t y_max = 0;
};

// Lightweight routing-patch co-ECO request handed from BonnRouteDR to the
// Fusion PatchEcoCoordinator.
struct PatchEcoRequest
{
  PatchEcoBBox patch_bbox;
  std::vector<uint32_t> failing_net_ids;
  std::vector<uint32_t> candidate_inst_ids;
  PatchEcoTrigger trigger = PatchEcoTrigger::kDrcStuck;
};

struct IncrementalPieceSummary
{
  uint32_t kept_count = 0;
  uint32_t reserved_count = 0;
  uint32_t ripup_count = 0;
};

// Classifies a net's existing detailed-routing pieces via BonnRoute Sec. 5.2
// incremental core (kept pin-to-pin legal paths vs reserved vs ripped-up).
inline IncrementalPieceSummary classifyIncrementalPieces(const PieceGraph& g)
{
  IncrementalPieceSummary summary;
  const std::vector<char> kept = keptPieces(g);
  const std::vector<char> reserved = reservedPieces(g, kept);
  for (int v = 0; v < g.num_nodes; ++v) {
    if (v < static_cast<int>(g.is_pin.size()) && g.is_pin[v]) {
      continue;
    }
    if (v < static_cast<int>(kept.size()) && kept[v]) {
      ++summary.kept_count;
    } else if (v < static_cast<int>(reserved.size()) && reserved[v]) {
      ++summary.reserved_count;
    } else {
      ++summary.ripup_count;
    }
  }
  return summary;
}

}  // namespace drt::br
