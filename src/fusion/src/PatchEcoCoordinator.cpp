// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/PatchEcoCoordinator.h"

#include <algorithm>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "odb/db.h"
#include "odb/dbDeltaBus.h"
#include "odb/dbTypes.h"

namespace ord::fusion {

namespace {

odb::dbOrientType mirroredOrient(const odb::dbOrientType orient)
{
  switch (orient.getValue()) {
    case odb::dbOrientType::R0:
      return odb::dbOrientType::MY;
    case odb::dbOrientType::MY:
      return odb::dbOrientType::R0;
    case odb::dbOrientType::MX:
      return odb::dbOrientType::R180;
    case odb::dbOrientType::R180:
      return odb::dbOrientType::MX;
    default:
      return orient;
  }
}

struct CandidateMove
{
  std::string label;
  bool mirror = false;
  int32_t shift_sites = 0;
};

std::vector<CandidateMove> buildMoves(const PatchEcoConfig& config)
{
  std::vector<CandidateMove> moves;
  if (config.enable_mirror) {
    moves.push_back({"mirror", true, 0});
  }
  for (int32_t s = 1; s <= config.max_shift_sites; ++s) {
    moves.push_back({"shift_+" + std::to_string(s) + "_site", false, s});
    moves.push_back({"shift_-" + std::to_string(s) + "_site", false, -s});
  }
  return moves;
}

}  // namespace

PatchEcoCoordinator::PatchEcoCoordinator(FusionContext& ctx,
                                         LocalLegalizerFn local_legalizer,
                                         PatchDrOracleFn dr_oracle)
    : ctx_(ctx),
      local_legalizer_(std::move(local_legalizer)),
      dr_oracle_(std::move(dr_oracle))
{
}

PatchEcoResult PatchEcoCoordinator::resolvePatch(
    const PatchEcoSpec& spec,
    const PatchEcoConfig& config) const
{
  PatchEcoResult result;
  if (!dr_oracle_ || ctx_.block() == nullptr) {
    return result;
  }
  if (ctx_.deltaBus().hasPending()) {
    (void) ctx_.deltaBus().flush();
  }

  const PatchDrOutcome baseline = dr_oracle_();
  result.initial_drc = baseline.drc_count;
  result.final_drc = baseline.drc_count;
  if (baseline.drc_count == 0u) {
    return result;
  }

  // Canonical deterministic candidate ordering by ODB dbId.
  std::vector<uint32_t> inst_ids = spec.candidate_inst_ids;
  std::sort(inst_ids.begin(), inst_ids.end());
  inst_ids.erase(std::unique(inst_ids.begin(), inst_ids.end()), inst_ids.end());

  const std::vector<CandidateMove> moves = buildMoves(config);
  const int32_t site_w = std::max(1, config.site_width_dbu);

  for (const uint32_t inst_id : inst_ids) {
    if (result.attempts >= config.max_total_attempts) {
      break;
    }
    odb::dbInst* inst = odb::dbInst::getValidInst(ctx_.block(), inst_id);
    if (inst == nullptr || inst->isFixed()) {
      continue;
    }

    for (const CandidateMove& mv : moves) {
      if (result.attempts >= config.max_total_attempts) {
        break;
      }
      ++result.attempts;

      FusionTx tx(ctx_);
      const odb::Point orig_loc = inst->getLocation();
      if (mv.mirror) {
        const odb::dbOrientType next = mirroredOrient(inst->getOrient());
        if (next == inst->getOrient()) {
          tx.rollback();
          continue;
        }
        // Preserve the cell's lower-left bbox location while flipping orient.
        inst->setLocationOrient(next);
      } else {
        inst->setLocation(orig_loc.x() + mv.shift_sites * site_w, orig_loc.y());
      }

      const odb::ChangeSet delta = ctx_.deltaBus().flush();
      int64_t disp = 0;
      // In-place horizontal mirrors (R0<->MY, MX<->R180) preserve cell bbox
      // and row rail polarity; only site shifts require local legalization.
      if (!mv.mirror && local_legalizer_ && !delta.dirty_inst_ids.empty()) {
        std::vector<odb::dbInst*> touched;
        touched.reserve(delta.dirty_inst_ids.size());
        for (const uint32_t dirty_id : delta.dirty_inst_ids) {
          if (odb::dbInst* d_inst
              = odb::dbInst::getValidInst(ctx_.block(), dirty_id)) {
            touched.push_back(d_inst);
          }
        }
        if (!touched.empty()) {
          disp = local_legalizer_(touched);
          if (ctx_.deltaBus().hasPending()) {
            (void) ctx_.deltaBus().flush();
          }
        }
      }

      if (disp > config.max_displacement_dbu) {
        tx.rollback();
        continue;
      }

      const PatchDrOutcome after = dr_oracle_();
      const bool drc_improved
          = after.routable && (after.drc_count < baseline.drc_count);
      const bool cost_ok
          = (after.timing_cost
             <= baseline.timing_cost + config.max_cost_regression);
      if (drc_improved && cost_ok) {
        tx.commit();
        result.improved = true;
        result.final_drc = after.drc_count;
        result.accepted_inst_db_id = inst_id;
        result.displacement_dbu = disp;
        result.action_taken = mv.label;
        return result;
      }

      tx.rollback();
    }
  }

  return result;
}

}  // namespace ord::fusion
