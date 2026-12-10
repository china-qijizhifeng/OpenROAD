// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include "MoveCandidate.hh"
#include "odb/geom.h"

namespace sta {
class Instance;
}

namespace rsz {

class Resizer;

class RelocateCellCandidate : public MoveCandidate
{
 public:
  RelocateCellCandidate(Resizer& resizer,
                        const Target& target,
                        sta::Instance* inst,
                        const odb::Point& target_loc,
                        int64_t estimated_hpwl_gain);

  Estimate estimate() override;
  MoveResult apply() override;
  MoveType type() const override { return MoveType::kRelocateCell; }
  MoveImpact impact() const override;

 private:
  sta::Instance* inst_;
  odb::Point target_loc_;
  int64_t estimated_hpwl_gain_;
};

}  // namespace rsz
