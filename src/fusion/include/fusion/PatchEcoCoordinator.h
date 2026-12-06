// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "fusion/FusionTx.h"
#include "odb/geom.h"

namespace odb {
class dbInst;
}  // namespace odb

namespace ord::fusion {

struct PatchEcoConfig
{
  int32_t site_width_dbu = 1000;
  int32_t max_shift_sites = 2;
  bool enable_mirror = true;
  uint32_t max_total_attempts = 16;
  int64_t max_displacement_dbu = 4000;
  double max_cost_regression = 0.0;
};

struct PatchDrOutcome
{
  uint32_t drc_count = 0;
  double timing_cost = 0.0;
  bool routable = true;
};

struct PatchEcoSpec
{
  odb::Rect patch_bbox;
  std::vector<uint32_t> failing_net_ids;
  std::vector<uint32_t> candidate_inst_ids;
};

struct PatchEcoResult
{
  bool improved = false;
  uint32_t initial_drc = 0;
  uint32_t final_drc = 0;
  uint32_t attempts = 0;
  uint32_t accepted_inst_db_id = 0;
  int64_t displacement_dbu = 0;
  std::string action_taken = "none";
};

// Bounded transactional Patch Co-ECO coordinator bridging Detailed Routing
// (BonnRouteDR) and placement/legalization under FusionTx.
//
// For a stubborn routing patch, deterministically explores cell mirroring and
// bounded ±k site micro-displacements inside nested FusionTx transactions,
// legalizing locally on the fly and committing only when the incremental DR
// oracle strictly reduces DRC without unacceptable timing/cost regression.
class PatchEcoCoordinator
{
 public:
  using LocalLegalizerFn
      = std::function<int64_t(const std::vector<odb::dbInst*>&)>;
  using PatchDrOracleFn = std::function<PatchDrOutcome()>;

  PatchEcoCoordinator(FusionContext& ctx,
                      LocalLegalizerFn local_legalizer,
                      PatchDrOracleFn dr_oracle);

  PatchEcoResult resolvePatch(const PatchEcoSpec& spec,
                              const PatchEcoConfig& config = {}) const;

 private:
  FusionContext& ctx_;
  LocalLegalizerFn local_legalizer_;
  PatchDrOracleFn dr_oracle_;
};

}  // namespace ord::fusion
