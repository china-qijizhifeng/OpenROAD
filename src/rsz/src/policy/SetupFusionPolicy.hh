// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <memory>
#include <unordered_map>
#include <vector>

#include "MoveCommitter.hh"
#include "OptimizerTypes.hh"
#include "RepairSetupContext.hh"
#include "est/FusionParasiticsAdapter.h"
#include "fusion/CongestionGrid.h"
#include "fusion/FusionTx.h"
#include "fusion/PinAccessRiskModel.h"
#include "fusion/UnifiedMoveEvaluator.h"
#include "policy/OptimizationPolicy.hh"

namespace odb {
class dbMaster;
}  // namespace odb

namespace sta {
class LibertyCell;
}  // namespace sta

namespace rsz {

// Setup-repair policy powered by the unified Fusion incremental spine:
// FusionContext (FusionStore + dbDeltaBus + FusionTx) + incremental
// CongestionGrid + incremental PinAccessRiskModel + FusionParasiticsAdapter +
// on-the-fly dpl::Opendp::legalizeLocalWindow + UnifiedMoveEvaluator with
// epoch-keyed baseline caching.
//
// Activated opt-in via `-phases FUSION` (preserving 100% bit-exact legacy
// behavior when using default phases).
class SetupFusionPolicy : public OptimizationPolicy
{
 public:
  SetupFusionPolicy(Resizer& resizer,
                    MoveCommitter& committer,
                    RepairSetupContext& setup_context,
                    const OptimizerRunConfig& config);
  ~SetupFusionPolicy() override;

  const char* name() const override { return "SetupFusionPolicy"; }
  bool start() override;
  void iterate() override;
  void finish() override;

 private:
  void detachFusionSpine();
  const std::vector<odb::dbMaster*>& candidateMasters(sta::LibertyCell* cell,
                                                      odb::dbMaster* master);
  // Key by physical master: placement limits depend on its size and footprint.
  std::unordered_map<odb::dbMaster*, std::vector<odb::dbMaster*>> master_cache_;

  std::unique_ptr<ord::fusion::FusionContext> fusion_ctx_;
  std::unique_ptr<est::FusionParasiticsAdapter> para_adapter_;
  std::unique_ptr<ord::fusion::CongestionGrid> congestion_grid_;
  std::unique_ptr<ord::fusion::PinAccessRiskModel> pa_model_;
  std::unique_ptr<ord::fusion::UnifiedMoveEvaluator> move_eval_;
  bool attached_{false};
};

}  // namespace rsz
