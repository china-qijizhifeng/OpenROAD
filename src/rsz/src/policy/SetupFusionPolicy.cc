// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "SetupFusionPolicy.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <unordered_set>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "rsz/Resizer.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Network.hh"
#include "sta/Path.hh"
#include "sta/PathExpanded.hh"
#include "sta/Search.hh"
#include "sta/TimingArc.hh"
#include "utl/Logger.h"

namespace rsz {

SetupFusionPolicy::SetupFusionPolicy(Resizer& resizer,
                                     MoveCommitter& committer,
                                     RepairSetupContext& setup_context,
                                     const OptimizerRunConfig& config)
    : OptimizationPolicy(resizer, committer, setup_context, config)
{
}

SetupFusionPolicy::~SetupFusionPolicy()
{
  detachFusionSpine();
}

void SetupFusionPolicy::detachFusionSpine()
{
  if (!attached_ || !fusion_ctx_) {
    return;
  }
  if (pa_model_) {
    fusion_ctx_->deltaBus().removeSubscriber(pa_model_.get());
  }
  if (congestion_grid_) {
    fusion_ctx_->deltaBus().removeSubscriber(congestion_grid_.get());
  }
  if (para_adapter_) {
    fusion_ctx_->unregisterParticipant(para_adapter_.get());
    fusion_ctx_->deltaBus().removeSubscriber(para_adapter_.get());
  }
  attached_ = false;
}

bool SetupFusionPolicy::start()
{
  if (!OptimizationPolicy::start()) {
    return false;
  }
  odb::dbBlock* block = resizer_.block();
  if (block == nullptr) {
    markRunComplete(false);
    return false;
  }

  target_collector_->init(config_.setup_slack_margin, false);
  const sta::Slack init_wns = target_collector_->getWns();
  if (init_wns >= config_.setup_slack_margin) {
    markRunComplete(false);
    return false;
  }

  fusion_ctx_ = std::make_unique<ord::fusion::FusionContext>(block);
  para_adapter_
      = std::make_unique<est::FusionParasiticsAdapter>(estimate_parasitics_);
  fusion_ctx_->deltaBus().addSubscriber(para_adapter_.get());
  fusion_ctx_->registerParticipant(para_adapter_.get());

  ord::fusion::CongestionGrid::Config gcfg;
  gcfg.nx = 16;
  gcfg.ny = 16;
  gcfg.tile_wire_capacity = 8.0;
  gcfg.max_pins_per_tile = 48.0;
  congestion_grid_ = std::make_unique<ord::fusion::CongestionGrid>(
      &fusion_ctx_->store(), gcfg);
  fusion_ctx_->deltaBus().addSubscriber(congestion_grid_.get());

  ord::fusion::PinAccessRiskModel::Config pa_cfg;
  pa_cfg.nx = 16;
  pa_cfg.ny = 16;
  pa_cfg.min_pin_pitch_dbu = 600;
  pa_model_ = std::make_unique<ord::fusion::PinAccessRiskModel>(pa_cfg);
  pa_model_->attach(&fusion_ctx_->store());
  fusion_ctx_->deltaBus().addSubscriber(pa_model_.get());

  ord::fusion::UnifiedMoveEvaluator::LocalLegalizerFn legalizer;
  if (dpl::Opendp* opendp = resizer_.opendp()) {
    legalizer = [opendp](const std::vector<odb::dbInst*>& insts) -> int64_t {
      return opendp->legalizeLocalWindow(insts).total_displacement;
    };
  }

  auto sta_probe = [this](ord::fusion::MoveMetrics& m) {
    if (estimate_parasitics_ != nullptr) {
      estimate_parasitics_->updateParasitics();
    }
    const double wns_s
        = static_cast<double>(sta::delayAsFloat(sta_->worstSlack(max_)));
    const double tns_s = static_cast<double>(
        sta::delayAsFloat(sta_->totalNegativeSlack(max_)));
    // Scale slack into picoseconds for well-conditioned Lagrangian weights.
    m.wns = wns_s * 1e12;
    m.tns = tns_s * 1e12;
  };

  move_eval_ = std::make_unique<ord::fusion::UnifiedMoveEvaluator>(
      *fusion_ctx_,
      congestion_grid_.get(),
      std::move(legalizer),
      std::move(sta_probe),
      pa_model_.get());
  attached_ = true;
  return true;
}

void SetupFusionPolicy::iterate()
{
  if (!attached_ || !move_eval_) {
    markRunComplete(false);
    return;
  }

  sta::dbNetwork* db_network = resizer_.dbNetwork();
  const int max_passes = std::max(1, config_.max_passes);
  const int max_iters
      = config_.max_iterations > 0 ? config_.max_iterations : 500;
  const double slack_target_s = config_.setup_slack_margin;

  ord::fusion::UnifiedCostWeights weights;
  weights.alpha_tns = 1.0;
  weights.beta_wns = 4.0;
  weights.lambda_cong = 0.05;
  weights.lambda_pa = 0.5;
  weights.delta_area = 0.0;
  weights.min_improvement = 0.05;  // >= 0.05 ps equivalent gain

  int total_accepted = 0;
  int total_evaluated = 0;

  for (int pass = 0; pass < max_passes && total_evaluated < max_iters; ++pass) {
    if (estimate_parasitics_ != nullptr) {
      estimate_parasitics_->updateParasitics();
    }
    sta::Vertex* worst_vertex = nullptr;
    sta::Slack worst_slack = 0.0f;
    sta_->worstSlack(max_, worst_slack, worst_vertex);
    if (worst_vertex == nullptr
        || sta::delayAsFloat(worst_slack) >= slack_target_s) {
      break;
    }

    // Walk violating endpoints sorted worst-first (capped per pass for bounded
    // runtime on large designs).
    target_collector_->init(config_.setup_slack_margin, false);
    const auto& viol_endpoints = target_collector_->getViolatingEndpoints();
    if (viol_endpoints.empty()) {
      break;
    }

    int pass_accepted = 0;
    std::unordered_set<uint32_t> visited_inst_ids;
    const size_t endpoint_cap = std::min<size_t>(viol_endpoints.size(), 64u);

    for (size_t ei = 0; ei < endpoint_cap && total_evaluated < max_iters;
         ++ei) {
      const sta::Pin* end_pin = viol_endpoints[ei].first;
      sta::Vertex* end_vertex = graph_->pinLoadVertex(end_pin);
      if (end_vertex == nullptr) {
        continue;
      }
      sta::Path* path = sta_->vertexWorstSlackPath(end_vertex, max_);
      if (path == nullptr || path->isNull()) {
        continue;
      }
      sta::PathExpanded expanded(path, sta_);
      for (size_t pi = 1; pi < expanded.size() && total_evaluated < max_iters;
           ++pi) {
        const sta::Path* pnode = expanded.path(pi);
        const sta::Pin* pin = pnode->pin(sta_);
        if (pin == nullptr || !network_->isDriver(pin)) {
          continue;
        }
        sta::Instance* sta_inst = network_->instance(pin);
        if (sta_inst == nullptr || resizer_.dontTouch(sta_inst)
            || resizer_.isFixed(sta_inst)) {
          continue;
        }
        sta::LibertyCell* cur_cell = network_->libertyCell(sta_inst);
        if (cur_cell == nullptr || cur_cell->hasSequentials()) {
          continue;
        }
        odb::dbInst* db_inst = nullptr;
        odb::dbModInst* mod_inst = nullptr;
        db_network->staToDb(sta_inst, db_inst, mod_inst);
        if (db_inst == nullptr || db_inst->isFixed()) {
          continue;
        }
        if (!visited_inst_ids.insert(db_inst->getId()).second) {
          continue;
        }

        // Collect stronger equivalent swappable masters sorted ascending by
        // physical area so we take minimal adequate upsize steps.
        sta::LibertyCellSeq swappable = resizer_.getSwappableCells(cur_cell);
        odb::dbMaster* cur_master = db_inst->getMaster();
        const int64_t cur_area
            = cur_master != nullptr ? cur_master->getArea() : 0;
        std::vector<odb::dbMaster*> candidates;
        for (sta::LibertyCell* sw : swappable) {
          if (sw == nullptr || sw == cur_cell || resizer_.dontUse(sw)) {
            continue;
          }
          odb::dbMaster* cand_master = db_network->staToDb(sw);
          if (cand_master == nullptr || cand_master == cur_master) {
            continue;
          }
          if (cand_master->getArea() > cur_area) {
            candidates.push_back(cand_master);
          }
        }
        std::sort(candidates.begin(),
                  candidates.end(),
                  [](const odb::dbMaster* a, const odb::dbMaster* b) {
                    if (a->getArea() != b->getArea()) {
                      return a->getArea() < b->getArea();
                    }
                    return a->getId() < b->getId();
                  });
        candidates.erase(std::unique(candidates.begin(), candidates.end()),
                         candidates.end());

        // Evaluate up to 2 next-size-up masters per instance through
        // UnifiedMoveEvaluator (atomic rollback on non-improving moves).
        const size_t try_limit = std::min<size_t>(candidates.size(), 2u);
        for (size_t ci = 0; ci < try_limit && total_evaluated < max_iters;
             ++ci) {
          odb::dbMaster* next_master = candidates[ci];
          const ord::fusion::MoveEvalResult res = move_eval_->evaluateAndApply(
              [db_inst, next_master]() {
                db_inst->swapMaster(next_master);
                return true;
              },
              weights);
          ++total_evaluated;
          if (res.accepted) {
            committer_.recordExternalCommittedMove(MoveType::kSizeUp, sta_inst);
            ++pass_accepted;
            ++total_accepted;
            break;
          }
        }
      }
    }

    if (pass_accepted == 0) {
      break;
    }
  }

  if (config_.verbose) {
    logger_->info(utl::RSZ,
                  9201,
                  "SetupFusionPolicy: evaluated={} accepted={} rejected={} "
                  "baseline_cache_hits={}",
                  move_eval_->evaluatedCount(),
                  move_eval_->acceptedCount(),
                  move_eval_->rejectedCount(),
                  move_eval_->baselineCacheHits());
  }
  markRunComplete(total_accepted > 0);
}

void SetupFusionPolicy::finish()
{
  detachFusionSpine();
  OptimizationPolicy::finish();
}

}  // namespace rsz
