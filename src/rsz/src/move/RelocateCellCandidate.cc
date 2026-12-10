// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "RelocateCellCandidate.hh"

#include "db_sta/dbNetwork.hh"
#include "dpl/Opendp.h"
#include "odb/db.h"
#include "rsz/Resizer.hh"

namespace rsz {

RelocateCellCandidate::RelocateCellCandidate(Resizer& resizer,
                                             const Target& target,
                                             sta::Instance* inst,
                                             const odb::Point& target_loc,
                                             int64_t estimated_hpwl_gain)
    : MoveCandidate(resizer, target),
      inst_(inst),
      target_loc_(target_loc),
      estimated_hpwl_gain_(estimated_hpwl_gain)
{
}

Estimate RelocateCellCandidate::estimate()
{
  Estimate est;
  est.legal = (inst_ != nullptr && !resizer_.dontTouch(inst_)
               && !resizer_.isFixed(inst_));
  est.score = static_cast<float>(estimated_hpwl_gain_);
  return est;
}

MoveResult RelocateCellCandidate::apply()
{
  if (inst_ == nullptr || resizer_.dontTouch(inst_)
      || resizer_.isFixed(inst_)) {
    return rejectedMove();
  }
  odb::dbInst* db_inst = nullptr;
  odb::dbModInst* mod_inst = nullptr;
  resizer_.dbNetwork()->staToDb(inst_, db_inst, mod_inst);
  if (db_inst == nullptr || db_inst->isFixed()) {
    return rejectedMove();
  }
  const odb::Point clamped
      = resizer_.clampLocToCore(target_loc_, db_inst->getMaster());
  resizer_.setLocation(db_inst, clamped);
  if (dpl::Opendp* opendp = resizer_.opendp()) {
    std::vector<odb::dbInst*> touched{db_inst};
    (void) opendp->legalizeLocalWindow(touched);
  }
  return {
      .accepted = true,
      .type = MoveType::kRelocateCell,
      .move_count = 1,
      .touched_instances = {inst_},
  };
}

MoveImpact RelocateCellCandidate::impact() const
{
  return cellSwapImpact(inst_);
}

}  // namespace rsz
