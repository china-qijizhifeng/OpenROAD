// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "SetupFusionPolicy.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include "sta/FuncExpr.hh"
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
  if (!config_.match_cell_footprint) {
    if (dpl::Opendp* opendp = resizer_.opendp()) {
      opendp->initMacrosAndGrid();
      legalizer = [opendp](const std::vector<odb::dbInst*>& insts) -> int64_t {
        return opendp->legalizeLocalWindow(insts).total_displacement;
      };
    }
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

const std::vector<odb::dbMaster*>& SetupFusionPolicy::candidateMasters(
    sta::LibertyCell* cur_cell,
    odb::dbMaster* cur_master)
{
  const auto [entry, inserted] = master_cache_.try_emplace(cur_master);
  if (!inserted) {
    return entry->second;
  }
  sta::LibertyCellSeq swappable = resizer_.getSwappableCells(cur_cell);
  const int64_t cur_area = cur_master != nullptr ? cur_master->getArea() : 0;
  auto& candidates = entry->second;
  candidates.reserve(swappable.size());
  for (sta::LibertyCell* sw : swappable) {
    if (sw == nullptr || sw == cur_cell || resizer_.dontUse(sw)) {
      continue;
    }
    odb::dbMaster* cand_master = resizer_.dbNetwork()->staToDb(sw);
    if (cand_master == nullptr || cand_master == cur_master) {
      continue;
    }
    if (config_.match_cell_footprint) {
      if (cur_master != nullptr
          && cand_master->getWidth() == cur_master->getWidth()
          && cand_master->getHeight() == cur_master->getHeight()) {
        candidates.push_back(cand_master);
      }
    } else if (cand_master->getArea() > cur_area) {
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
  return candidates;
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
  weights.delta_area = 1e-7;
  weights.max_wns_degradation = 0.5;  // guard against >0.5 ps WNS loss
  weights.min_improvement = 0.05;     // >= 0.05 ps equivalent gain

  master_cache_.clear();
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
      // Earlier repairs can close a different endpoint through shared fanin.
      // This local slack only steers the search. Candidate acceptance still
      // uses whole-design WNS/TNS, including paths outside this endpoint.
      auto endpoint_slack = [&] {
        if (estimate_parasitics_ != nullptr) {
          estimate_parasitics_->updateParasitics();
        }
        return sta::delayAsFloat(sta_->slack(end_vertex, max_));
      };
      double end_slack = endpoint_slack();
      if (end_slack >= slack_target_s) {
        continue;
      }
      sta::Path* path = sta_->vertexWorstSlackPath(end_vertex, max_);
      if (path == nullptr || path->isNull()) {
        continue;
      }
      sta::PathExpanded expanded(path, sta_);
      struct PathNode
      {
        odb::dbInst* db_inst = nullptr;
        sta::Instance* sta_inst = nullptr;
        sta::LibertyCell* cur_cell = nullptr;
        sta::LibertyPort* crit_in_port = nullptr;
        sta::LibertyPort* out_port = nullptr;
        double stage_delay;
      };
      std::vector<PathNode> path_nodes;
      path_nodes.reserve(expanded.size());
      for (size_t pi = 1; pi < expanded.size(); ++pi) {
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
        bool is_clock_inst = false;
        for (odb::dbITerm* it : db_inst->getITerms()) {
          if (it->getNet() != nullptr
              && it->getNet()->getSigType() == odb::dbSigType::CLOCK) {
            is_clock_inst = true;
            break;
          }
        }
        if (is_clock_inst) {
          continue;
        }
        sta::LibertyPort* crit_in_port = nullptr;
        if (pi >= 2) {
          const sta::Pin* prev_pin = expanded.path(pi - 1)->pin(sta_);
          if (prev_pin != nullptr && network_->instance(prev_pin) == sta_inst
              && network_->isLoad(prev_pin)) {
            crit_in_port = network_->libertyPort(prev_pin);
          }
        }
        path_nodes.push_back(PathNode{
            db_inst,
            sta_inst,
            cur_cell,
            crit_in_port,
            network_->libertyPort(pin),
            sta::delayAsFloat(pnode->arrival())
                - sta::delayAsFloat(expanded.path(pi - 1)->arrival()),
        });
      }

      std::stable_sort(path_nodes.begin(),
                       path_nodes.end(),
                       [](const PathNode& a, const PathNode& b) {
                         return a.stage_delay > b.stage_delay;
                       });
      for (const PathNode& node : path_nodes) {
        if (total_evaluated >= max_iters || end_slack >= slack_target_s) {
          break;
        }
        odb::dbInst* db_inst = node.db_inst;
        if (!visited_inst_ids.insert(db_inst->getId()).second) {
          continue;
        }
        sta::Instance* sta_inst = node.sta_inst;
        sta::LibertyCell* cur_cell = node.cur_cell;

        odb::dbMaster* cur_master = db_inst->getMaster();

        // W1-B (1): Evaluate physical barycenter RelocateCell through
        // UnifiedMoveEvaluator (atomic FusionTx + local legalization).
        if (!config_.match_cell_footprint && total_evaluated < max_iters) {
          int cur_x = 0;
          int cur_y = 0;
          db_inst->getLocation(cur_x, cur_y);
          double sum_x = 0.0;
          double sum_y = 0.0;
          double sum_w = 0.0;
          for (odb::dbITerm* iterm : db_inst->getITerms()) {
            odb::dbNet* net = iterm->getNet();
            if (net == nullptr || net->isSpecial() || net->getSigType().isSupply()
                || net->getSigType() == odb::dbSigType::CLOCK) {
              continue;
            }
            const double net_w = (iterm->getIoType() == odb::dbIoType::OUTPUT) ? 3.0 : 1.0;
            int xmin = std::numeric_limits<int>::max();
            int xmax = std::numeric_limits<int>::min();
            int ymin = std::numeric_limits<int>::max();
            int ymax = std::numeric_limits<int>::min();
            int cnt = 0;
            for (odb::dbITerm* other : net->getITerms()) {
              if (other->getInst() == db_inst) { continue; }
              int ox = 0, oy = 0;
              if (other->getAvgXY(&ox, &oy)) {
                xmin = std::min(xmin, ox); xmax = std::max(xmax, ox);
                ymin = std::min(ymin, oy); ymax = std::max(ymax, oy);
                ++cnt;
              }
            }
            for (odb::dbBTerm* bterm : net->getBTerms()) {
              int bx = 0, by = 0;
              if (bterm->getFirstPinLocation(bx, by)) {
                xmin = std::min(xmin, bx); xmax = std::max(xmax, bx);
                ymin = std::min(ymin, by); ymax = std::max(ymax, by);
                ++cnt;
              }
            }
            if (cnt > 0) {
              sum_x += net_w * ((xmin + xmax) * 0.5);
              sum_y += net_w * ((ymin + ymax) * 0.5);
              sum_w += net_w;
            }
          }
          if (sum_w > 0.0) {
            const odb::Point raw_tgt(static_cast<int>(std::llround(sum_x / sum_w)),
                                     static_cast<int>(std::llround(sum_y / sum_w)));
            const odb::Point tgt = resizer_.clampLocToCore(raw_tgt, cur_master);
            const int64_t dist = std::abs(tgt.x() - cur_x) + std::abs(tgt.y() - cur_y);
            const int min_move = std::max<int>(1000, cur_master ? cur_master->getWidth() : 1000);
            const int max_move = min_move * 40;
            if (dist >= min_move && dist <= max_move) {
              const ord::fusion::MoveEvalResult rres = move_eval_->evaluateAndApply(
                  [db_inst, tgt]() {
                    db_inst->setLocation(tgt.x(), tgt.y());
                    return true;
                  },
                  weights);
              ++total_evaluated;
              if (rres.accepted) {
                committer_.recordExternalCommittedMove(MoveType::kRelocateCell, sta_inst);
                ++pass_accepted;
                ++total_accepted;
                end_slack = endpoint_slack();
                if (end_slack >= slack_target_s) {
                  break;
                }
              }
            }
          }
        }

        // W1-B (2): Evaluate equivalent input pin swap (SwapPins) via
        // Resizer::swapPins (keeps OpenSTA graph & dbNetwork synchronized).
        if (!config_.match_cell_footprint && !config_.skip_pin_swap
            && total_evaluated < max_iters && node.crit_in_port != nullptr
            && node.out_port != nullptr && node.out_port->function() != nullptr) {
          const sta::FuncExpr* fn = node.out_port->function();
          if (fn->op() == sta::FuncExpr::Op::not_) { fn = fn->left(); }
          auto isCommutativePort = [](const sta::FuncExpr* e,
                                      sta::FuncExpr::Op root_op,
                                      const sta::LibertyPort* target,
                                      auto& self) -> bool {
            if (e == nullptr) { return false; }
            if (e->op() == sta::FuncExpr::Op::port) { return e->port() == target; }
            if (e->op() == root_op) {
              return self(e->left(), root_op, target, self)
                     || self(e->right(), root_op, target, self);
            }
            return false;
          };
          const bool comm_op = (fn != nullptr)
                               && (fn->op() == sta::FuncExpr::Op::and_
                                   || fn->op() == sta::FuncExpr::Op::or_
                                   || fn->op() == sta::FuncExpr::Op::xor_);
          if (comm_op
              && isCommutativePort(fn, fn->op(), node.crit_in_port, isCommutativePort)) {
            sta::LibertyPort* swap_port = nullptr;
            for (odb::dbITerm* cand_iterm : db_inst->getITerms()) {
              if (cand_iterm->getIoType() != odb::dbIoType::INPUT
                  || cand_iterm->getNet() == nullptr) {
                continue;
              }
              sta::Pin* cand_pin = db_network->dbToSta(cand_iterm);
              sta::LibertyPort* cand_port
                  = cand_pin ? network_->libertyPort(cand_pin) : nullptr;
              if (cand_port == nullptr || cand_port == node.crit_in_port) {
                continue;
              }
              if (isCommutativePort(fn, fn->op(), cand_port, isCommutativePort)) {
                swap_port = cand_port;
                break;
              }
            }
            if (swap_port != nullptr) {
              if (estimate_parasitics_ != nullptr) {
                estimate_parasitics_->updateParasitics();
              }
              const double before_wns = sta::delayAsFloat(sta_->worstSlack(max_)) * 1e12;
              const double before_tns = sta::delayAsFloat(sta_->totalNegativeSlack(max_)) * 1e12;
              if (resizer_.swapPins(sta_inst, node.crit_in_port, swap_port, false)) {
                if (estimate_parasitics_ != nullptr) {
                  estimate_parasitics_->updateParasitics();
                }
                const double after_wns = sta::delayAsFloat(sta_->worstSlack(max_)) * 1e12;
                const double after_tns = sta::delayAsFloat(sta_->totalNegativeSlack(max_)) * 1e12;
                ++total_evaluated;
                const double gain = weights.beta_wns * (after_wns - before_wns)
                                    + weights.alpha_tns * (after_tns - before_tns);
                if (gain >= weights.min_improvement
                    && (before_wns - after_wns) <= weights.max_wns_degradation) {
                  committer_.recordExternalCommittedMove(MoveType::kSwapPins, sta_inst);
                  ++pass_accepted;
                  ++total_accepted;
                  end_slack = endpoint_slack();
                  if (end_slack >= slack_target_s) {
                    break;
                  }
                } else {
                  resizer_.swapPins(sta_inst, node.crit_in_port, swap_port, false);
                }
              }
            }
          }
        }

        // W1-B (3): Evaluate up to 2 next-size-up masters per instance through
        // UnifiedMoveEvaluator (atomic rollback on non-improving moves).
        const auto& candidates = candidateMasters(cur_cell, cur_master);
        const size_t try_limit = std::min<size_t>(candidates.size(), 2u);
        // With at least a 15 ps deficit, try two sizes up before one. In
        // footprint-matching mode equal-area masters have no drive ordering.
        constexpr double large_deficit_s = 15e-12;
        const bool jump_two = !config_.match_cell_footprint && try_limit == 2
                              && slack_target_s - end_slack >= large_deficit_s;
        for (size_t ci = 0; ci < try_limit && total_evaluated < max_iters;
             ++ci) {
          odb::dbMaster* next_master = candidates[jump_two ? 1 - ci : ci];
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
            end_slack = endpoint_slack();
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
