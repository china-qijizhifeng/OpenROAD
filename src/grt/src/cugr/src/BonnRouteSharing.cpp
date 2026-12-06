// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "BonnRoute.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "BonnRouteResources.h"
#include "Design.h"
#include "GRNet.h"
#include "GRTree.h"
#include "GridGraph.h"
#include "Layers.h"
#include "geo.h"
#include "grt/BonnRouteExtraSpace.h"
#include "odb/db.h"
#include "utl/Logger.h"

namespace grt {

using utl::GRT;

namespace {
// Keep exp(ln y - shift) inside the double range.
constexpr double kRenormalizeAbove = 600.0;
constexpr double kRenormalizeTo = 300.0;

// Relaxed atomic access to a double shared between oracle threads with
// concurrent_prices (GCC/Clang builtins; plain loads and stores on x86).
double loadRelaxed(const double& v)
{
  double out;
  __atomic_load(&v, &out, __ATOMIC_RELAXED);
  return out;
}
// v = max(v, value); returns nothing.
void storeMax(double& v, const double value)
{
  double cur = loadRelaxed(v);
  double desired = value;
  while (cur < desired
         && !__atomic_compare_exchange(
             &v, &cur, &desired, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
  }
}
// v += inc; returns the new value.
double addRelaxed(double& v, const double inc)
{
  double cur = loadRelaxed(v);
  double next = cur + inc;
  while (!__atomic_compare_exchange(
      &v, &cur, &next, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
    next = cur + inc;
  }
  return next;
}
}  // namespace

double BonnRouteGlobal::edgeLength(const int layer,
                                   const int x,
                                   const int y) const
{
  const int direction = layer_direction_[layer];
  return edge_length_[direction][direction == MetalLayer::H ? x : y];
}

template <typename F>
void BonnRouteGlobal::forEachWireEdge(const Candidate& candidate, F&& fn) const
{
  for (const NodeRec& rec : candidate.nodes) {
    if (rec.parent < 0 || rec.pin >= 0) {
      continue;
    }
    const NodeRec& up = candidate.nodes[rec.parent];
    if (up.layer != rec.layer) {
      continue;
    }
    if (layer_direction_[rec.layer] == MetalLayer::H) {
      for (int c = std::min(rec.x, up.x); c < std::max(rec.x, up.x); c++) {
        fn(rec.layer, c, rec.y);
      }
    } else {
      for (int c = std::min(rec.y, up.y); c < std::max(rec.y, up.y); c++) {
        fn(rec.layer, rec.x, c);
      }
    }
  }
}

void BonnRouteGlobal::zeroSpaceResources(const Candidate& candidate,
                                         double& power,
                                         double& yield) const
{
  power = 0.0;
  yield = 0.0;
  forEachWireEdge(candidate, [&](int l, int x, int y) {
    const double length = edgeLength(l, x, y);
    power += length * space_model_[l].powerPerLength(0.0);
    yield += length * space_model_[l].yieldPerLength(0.0);
  });
}

// Fig. 1 resource models per wiring layer. Interpretation choices (see
// BonnRouteResources.h and src/grt/README.md):
//  - gap g = pitch - width (the gap to a wire on the neighbor track),
//    growth a = pitch / 2 (s tracks of space split over both sides);
//  - capacitance per unit length = odb's area capacitance * width + 2 *
//    edge capacitance (LEF CPERSQDIST / EDGECAPACITANCE, or the values
//    set_layer_rc stores, which put the whole wire capacitance in the area
//    term); coupling_fraction of it couples to the neighbor wires at gap g.
//    Activity 1: power is proportional to the switched capacitance;
//  - minimum defect size x0 = the smallest width or gap of the routing
//    layers, so x0 <= d on every layer.
// NDR nets use w(n, e) = their NDR factor for the space resource and the
// default-wire power / yield models.
bool BonnRouteGlobal::netUsesSpace(const NetState& state) const
{
  if (!use_space_) {
    return false;
  }
  return use_power_ || use_yield_ || (use_timing_ && state.timing_weight > 0.0);
}

void BonnRouteGlobal::initSpaceModels()
{
  num_edges_ = static_cast<uint32_t>(num_layers_) * x_size_ * y_size_;
  power_resource_ = num_edges_;
  yield_resource_ = num_edges_ + 1;
  timing_resource_ = num_edges_ + 2;
  use_space_ = params_.extra_space || params_.timing_extra_space;
  use_power_ = params_.extra_space && params_.power_target > 0.0;
  use_yield_ = params_.extra_space && params_.yield_target > 0.0;
  use_timing_ = params_.timing_extra_space && params_.timing_target > 0.0;
  space_grid_.step = params_.extra_space_step;
  space_grid_.max = use_space_ ? params_.extra_space_max : 0.0;

  if (use_timing_) {
    if (timing_weights_.size() == states_.size()) {
      for (size_t i = 0; i < states_.size(); i++) {
        states_[i].timing_weight = std::max(0.0, timing_weights_[i]);
      }
    } else {
      std::vector<bonnroute::TimingNetInput> inputs;
      inputs.reserve(states_.size());
      for (size_t i = 0; i < states_.size(); i++) {
        GRNet* net = states_[i].net;
        odb::dbNet* db_net = net != nullptr ? net->getDbNet() : nullptr;
        const bool is_clock = db_net != nullptr
                              && db_net->getSigType() == odb::dbSigType::CLOCK;
        const double slack = net != nullptr
                                 ? static_cast<double>(net->getSlack())
                                 : bonnroute::kUnconstrainedSlack;
        inputs.push_back({static_cast<int>(i), slack, is_clock});
      }
      bonnroute::TimingWeightConfig config;
      config.critical_share = params_.timing_critical_share;
      config.slack_margin_ps = params_.timing_slack_margin_ps;
      config.weight_exponent = params_.timing_weight_exponent;
      config.clock_weight = params_.timing_clock_weight;
      const std::vector<bonnroute::NetTimingInfo> infos
          = bonnroute::computeNetTimingWeights(inputs, config);
      for (size_t i = 0; i < states_.size(); i++) {
        states_[i].timing_weight = infos[i].weight;
      }
    }
  }
  const Design* design = grid_graph_->getDesign();
  double defect = std::numeric_limits<double>::max();
  for (int l = std::max(0, min_layer_); l < num_layers_; l++) {
    const MetalLayer& layer = design->getLayer(l);
    const double width = std::max(1, layer.getWidth());
    const double pitch = std::max(1, layer.getPitch());
    const double gap
        = pitch - width > 0.0 ? pitch - width : std::max(1, layer.getSpacing());
    defect = std::min({defect, width, gap});
  }
  if (defect == std::numeric_limits<double>::max()) {
    defect = 1.0;
  }
  space_model_.clear();
  for (int l = 0; l < num_layers_; l++) {
    const MetalLayer& layer = design->getLayer(l);
    odb::dbTechLayer* tech = layer.getTechLayer();
    space_model_.push_back(bonnroute::makeSpaceLayerModel(
        layer.getWidth(),
        layer.getPitch(),
        layer.getSpacing(),
        tech != nullptr ? tech->getCapacitance() : 0.0,
        tech != nullptr ? tech->getEdgeCapacitance() : 0.0,
        grid_graph_->getLibDBU(),
        params_.coupling_fraction,
        defect));
    if (use_space_ && params_.verbose && l >= min_layer_) {
      const bonnroute::SpaceLayerModel& m = space_model_.back();
      logger_->report(
          "BonnRoute extra space model {}: gap {:.0f}, growth {:.0f} DBU per "
          "track, ground {:.4g} / coupling {:.4g} fF per DBU, x0 {:.0f}.",
          grid_graph_->getLayerName(l),
          m.gap,
          m.growth,
          m.ground_capacitance,
          m.coupling_capacitance,
          m.defect_size);
    }
  }
}

double BonnRouteGlobal::spaceCost(const int layer,
                                  const int x,
                                  const int y,
                                  const double timing_weight,
                                  double* space) const
{
  const double p = use_power_ ? price(power_resource_) : 0.0;
  const double q = use_yield_ ? price(yield_resource_) : 0.0;
  const double t = (use_timing_ && timing_weight > 0.0)
                       ? price(timing_resource_) * timing_weight
                       : 0.0;
  if (p == 0.0 && q == 0.0 && t == 0.0) {
    if (space != nullptr) {
      *space = 0.0;
    }
    return 0.0;
  }
  const bonnroute::SpaceLayerModel& m = space_model_[layer];
  const double length = edgeLength(layer, x, y);
  const double cap_price = p + t;
  const double shape
      = length * (cap_price * m.powerShape() + q * m.yieldShape());
  const double constant
      = length
        * (cap_price * m.ground_capacitance
           + q * m.defect_size * m.defect_size / (2.0 * m.wire_width));
  bonnroute::SpaceGrid grid = space_grid_;
  if (layer < min_layer_) {
    grid.max = 0.0;
  }
  const bonnroute::SpaceChoice choice = bonnroute::minimizeSpace(
      price(edgeIndex(layer, x, y)), shape, m.gap, m.growth, grid);
  if (space != nullptr) {
    *space = choice.space;
  }
  return choice.cost + constant;
}

// Sec. 2.1: "For the objective function, we do not have an upper bound a
// priori, but we can guess a value that we expect to be achievable and
// adapt it if needed." The power, yield and timing bounds start at their
// targets times the congestion-free value without extra space. A bound grows
// when its resource's average load lambda_r exceeds the larger of 1 and the
// largest edge load by more than 5%: then the bound is not achievable
// alongside the edge capacities. The log price is rescaled to the new bound
// (ln y_r = eps * sum of g_n^r); prices of this resource may then fall, so
// the reuse certificates based on earlier oracle values are dropped.
std::string BonnRouteGlobal::resourceLoads(const int done) const
{
  if (!use_space_) {
    return "";
  }
  const double scale = params_.epsilon * done;
  std::string out
      = fmt::format(", power load {:.3f}, yield load {:.3f}",
                    use_power_ ? log_price_[power_resource_] / scale : 0.0,
                    use_yield_ ? log_price_[yield_resource_] / scale : 0.0);
  if (use_timing_) {
    out += fmt::format(", timing load {:.3f}",
                       log_price_[timing_resource_] / scale);
  }
  return out;
}

void BonnRouteGlobal::adaptResourceBounds(const int done)
{
  const double scale = params_.epsilon * done;
  if (scale <= 0.0) {
    return;
  }
  double edge = 0.0;
  for (uint32_t r = 0; r < num_edges_; r++) {
    edge = std::max(edge, log_price_[r]);
  }
  const double reference = std::max(1.0, edge / scale);
  bool changed = false;
  for (const uint32_t r :
       {power_resource_, yield_resource_, timing_resource_}) {
    if ((r == power_resource_ && !use_power_)
        || (r == yield_resource_ && !use_yield_)
        || (r == timing_resource_ && !use_timing_)) {
      continue;
    }
    const double lambda = log_price_[r] / scale;
    if (lambda <= 1.05 * reference) {
      continue;
    }
    const double factor = lambda / reference;
    norm_capacity_[r] *= factor;
    log_price_[r] /= factor;
    weight_[r] = std::exp(log_price_[r] - shift_) / norm_capacity_[r];
    bound_adaptations_++;
    changed = true;
    if (params_.verbose) {
      const char* label = r == power_resource_
                              ? "power"
                              : (r == yield_resource_ ? "yield" : "timing");
      logger_->report(
          "BonnRoute phase {:3d}: {} bound raised by {:.3f} (load {:.3f}, "
          "edge load {:.3f}).",
          done,
          label,
          factor,
          lambda,
          edge / scale);
    }
  }
  if (changed) {
    for (NetState& state : states_) {
      state.last_log_cost = -1e300;
    }
  }
}

void BonnRouteGlobal::adaptObjectiveBound(const int done,
                                          const double initial_log_objective)
{
  const double scale = params_.epsilon * done;
  if (scale <= 0.0) {
    return;
  }
  const double edge_load = maxEdgeLoad(done);
  const double reference = std::max(1.0, edge_load);
  const double delta = log_objective_price_ - initial_log_objective;
  const double lambda_obj = delta / scale;
  if (lambda_obj <= 1.05 * reference) {
    return;
  }
  const double factor = lambda_obj / reference;
  objective_bound_ *= factor;
  log_objective_price_ = initial_log_objective + delta / factor;
  objective_weight_
      = std::exp(log_objective_price_ - shift_) / objective_bound_;
  bound_adaptations_++;
  for (NetState& state : states_) {
    state.last_log_cost = -1e300;
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute phase {:3d}: objective bound raised by {:.3f} (load "
        "{:.3f}, edge load {:.3f}).",
        done,
        factor,
        lambda_obj,
        edge_load);
  }
}

bool BonnRouteGlobal::checkEarlyStop(const int done,
                                     const int64_t phase_calls,
                                     const int num_nets,
                                     const double lambda_max,
                                     double& best_lambda_max,
                                     int& plateau_phases,
                                     const char*& reason) const
{
  if (!params_.early_stop || done < params_.min_phases) {
    best_lambda_max = std::min(best_lambda_max, lambda_max);
    return false;
  }
  const double call_ratio
      = num_nets > 0 ? static_cast<double>(phase_calls) / num_nets : 0.0;
  if (lambda_max <= params_.stop_max_load
      && call_ratio <= params_.stop_call_ratio) {
    reason = "feasible convergence";
    return true;
  }
  if (call_ratio <= params_.stop_call_ratio) {
    if (lambda_max < best_lambda_max - params_.stop_load_tol) {
      best_lambda_max = lambda_max;
      plateau_phases = 0;
    } else {
      plateau_phases++;
    }
    if (plateau_phases >= params_.stop_patience) {
      reason = "load plateau";
      return true;
    }
  } else {
    best_lambda_max = std::min(best_lambda_max, lambda_max);
    plateau_phases = 0;
  }
  return false;
}

// After rounding and re-choosing, s is trimmed so that every edge holds it
// next to all nets' wires: the edge's extra space is scaled down to the
// capacity left after the committed wires (and rounded down to the grid).
// CUGR's demand keeps the wires only, so its maze clean-up may still use
// that room; trees it reroutes lose their extra space (CUGR exports only
// the space of trees left as committed here).
void BonnRouteGlobal::trimAndExportSpace()
{
  extra_space_.clear();
  std::vector<double> total(num_edges_, 0.0);
  for (const int index : order_) {
    const NetState& state = states_[index];
    if (state.chosen < 0) {
      continue;
    }
    for (const auto& [r, sp] : state.candidates[state.chosen].space) {
      total[r] += sp;
    }
  }
  std::vector<float> keep(num_edges_, 1.0f);
  double before = 0.0;
  for (uint32_t r = 0; r < num_edges_; r++) {
    if (total[r] <= 0.0) {
      continue;
    }
    before += total[r];
    const int y = static_cast<int>(r % y_size_);
    const int x = static_cast<int>((r / y_size_) % x_size_);
    const int l = static_cast<int>(r / y_size_ / x_size_);
    const GraphEdge edge = grid_graph_->getEdge(l, x, y);
    const double slack = std::max(0.0, edge.capacity - edge.demand);
    if (total[r] > slack) {
      keep[r] = static_cast<float>(slack / total[r]);
    }
  }
  const double step = space_grid_.step > 0.0 ? space_grid_.step : 1.0;
  double after = 0.0;
  double power = 0.0;
  double power0 = 0.0;
  double yield = 0.0;
  double yield0 = 0.0;
  double timing_cap = 0.0;
  double timing_cap0 = 0.0;
  int64_t edges = 0;
  for (const int index : order_) {
    const NetState& state = states_[index];
    if (state.chosen < 0) {
      continue;
    }
    const Candidate& chosen = state.candidates[state.chosen];
    NetSpace ns;
    ns.net = state.net;
    ns.tree = state.net->getRoutingTree();
    std::vector<std::pair<uint32_t, float>> trimmed;
    for (const auto& [r, sp] : chosen.space) {
      const double v = std::floor(sp * keep[r] / step + 1e-6) * step;
      if (v <= 0.0) {
        continue;
      }
      trimmed.emplace_back(r, static_cast<float>(v));
      const int y = static_cast<int>(r % y_size_);
      const int x = static_cast<int>((r / y_size_) % x_size_);
      const int l = static_cast<int>(r / y_size_ / x_size_);
      ns.edges.push_back({l + 1, x, y, static_cast<float>(v)});
      after += v;
      edges++;
    }
    double p0 = 0.0;
    double y0 = 0.0;
    zeroSpaceResources(chosen, p0, y0);
    power0 += p0;
    yield0 += y0;
    double net_p = 0.0;
    forEachWireEdge(chosen, [&](int l, int x, int y) {
      const uint32_t r = edgeIndex(l, x, y);
      const auto it = std::ranges::lower_bound(
          trimmed, r, {}, &std::pair<uint32_t, float>::first);
      const double sp
          = (it != trimmed.end() && it->first == r) ? it->second : 0.0;
      const double length = edgeLength(l, x, y);
      net_p += length * space_model_[l].powerPerLength(sp);
      yield += length * space_model_[l].yieldPerLength(sp);
    });
    power += net_p;
    if (state.timing_weight > 0.0) {
      timing_cap0 += state.timing_weight * p0;
      timing_cap += state.timing_weight * net_p;
    }
    if (!ns.edges.empty()) {
      extra_space_.push_back(std::move(ns));
    }
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute extra space: {} edges of {} nets, {:.1f} tracks ({:.1f} "
        "before trimming to capacity); wire power {:.4g} fF ({:+.2f}% vs. "
        "no extra space), yield critical area {:.4g} ({:+.2f}%); bounds "
        "adapted {} times.",
        edges,
        extra_space_.size(),
        after,
        before,
        power,
        power0 > 0.0 ? 100.0 * (power - power0) / power0 : 0.0,
        yield,
        yield0 > 0.0 ? 100.0 * (yield - yield0) / yield0 : 0.0,
        bound_adaptations_);
    if (use_timing_ && timing_cap0 > 0.0) {
      logger_->report(
          "BonnRoute timing extra space: weighted critical wire cap {:.4g} fF "
          "({:+.2f}% vs. no extra space).",
          timing_cap,
          100.0 * (timing_cap - timing_cap0) / timing_cap0);
    }
  }
}

double BonnRouteGlobal::linearCost(
    const double objective,
    const std::vector<std::pair<uint32_t, double>>& usage) const
{
  double cost = objectiveWeight() * objective;
  for (const auto& [r, d] : usage) {
    cost += price(r) * d;
  }
  return cost;
}

double BonnRouteGlobal::linearCost(const Candidate& candidate) const
{
  return linearCost(candidate.objective, candidate.usage);
}

double BonnRouteGlobal::logCost(const Candidate& candidate) const
{
  return std::log(std::max(linearCost(candidate), 1e-300)) + shift_;
}

const std::vector<std::pair<uint32_t, double>>& BonnRouteGlobal::resultUsage(
    const NetState& state,
    const OracleResult& result) const
{
  return result.known >= 0 ? state.candidates[result.known].usage
                           : result.candidate.usage;
}

int BonnRouteGlobal::storeResult(NetState& state, OracleResult&& result)
{
  if (result.known >= 0) {
    return result.known;
  }
  const double objective = result.candidate.objective;
  const int index = insertCandidate(state, std::move(result.candidate));
  if (result.keyed) {
    result.key.candidate = index;
    result.key.objective = objective;
    state.tree_keys.push_back(std::move(result.key));
  }
  return index;
}

void BonnRouteGlobal::applyPrices(const Candidate& candidate)
{
  const double eps = params_.epsilon;
  for (const auto& [r, d] : candidate.usage) {
    const double lp = (log_price_[r] += eps * d / norm_capacity_[r]);
    max_log_price_ = std::max(max_log_price_, lp);
    if (touched_stamp_[r] != touched_epoch_) {
      touched_stamp_[r] = touched_epoch_;
      touched_.push_back(r);
    }
  }
  log_objective_price_ += eps * candidate.objective / objective_bound_;
  if (std::max(max_log_price_, log_objective_price_) - shift_
      > kRenormalizeAbove) {
    renormalize();
  }
}

// Within a batch nothing reads the weights, so each touched resource gets
// exp(ln y_r - shift_) / u_r once, from its final log price: the same value
// the last per-net update (or a renormalize after it) would have stored.
void BonnRouteGlobal::refreshWeights()
{
  const double sh = shift_;
  for (const uint32_t r : touched_) {
    weight_[r] = std::exp(log_price_[r] - sh) / norm_capacity_[r];
  }
  touched_.clear();
  if (++touched_epoch_ == 0) {
    std::ranges::fill(touched_stamp_, 0);
    touched_epoch_ = 1;
  }
  objective_weight_
      = std::exp(log_objective_price_ - sh) / objective_bound_;
}

void BonnRouteGlobal::renormalize()
{
  shift_ = std::max(max_log_price_, log_objective_price_) - kRenormalizeTo;
  const double sh = shift_;
  for (size_t r = 0; r < log_price_.size(); r++) {
    weight_[r] = std::exp(log_price_[r] - sh) / norm_capacity_[r];
  }
  objective_weight_
      = std::exp(log_objective_price_ - sh) / objective_bound_;
  const double tol_minus_sh = renorm_log_tolerance_ - sh;
  for (NetState& st : states_) {
    if (st.last >= 0) {
      st.last_linear_limit = std::exp(st.last_log_cost + tol_minus_sh);
    }
  }
}

int BonnRouteGlobal::insertCandidate(NetState& state, Candidate&& candidate)
{
  for (size_t i = 0; i < state.candidates.size(); i++) {
    const Candidate& c = state.candidates[i];
    if (c.hash == candidate.hash && c.usage == candidate.usage) {
      return static_cast<int>(i);
    }
  }
  state.candidates.push_back(std::move(candidate));
  return static_cast<int>(state.candidates.size() - 1);
}

void BonnRouteGlobal::pilot(std::vector<double>* stack_counts)
{
  const int threads = std::max(1, params_.threads);
  std::vector<Scratch> scratch(threads);
  const bool check = params_.goal_check && params_.goal_orientation != 0;
  std::vector<Scratch> reference(check ? threads : 0);
  const int num_nets = static_cast<int>(order_.size());
  // Congestion-free objective: guess for the objective resource bound.
  std::vector<double> objective(num_nets, 0.0);
  const bool space = use_space_;
  base_power_.assign(space ? num_nets : 0, 0.0);
  base_yield_.assign(space ? num_nets : 0, 0.0);
  base_timing_.assign(space ? num_nets : 0, 0.0);
  // Via columns (x, y, low, high) of each net's congestion-free tree.
  std::vector<std::vector<std::array<int, 4>>> columns(
      stack_counts != nullptr ? num_nets : 0);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
  for (int i = 0; i < num_nets; i++) {
    Scratch& s = scratch[omp_get_thread_num()];
    std::vector<Segment> segments;
    std::vector<Segment>* record = check ? &segments : nullptr;
    OracleResult r = oracle(states_[order_[i]], s, true, false, record);
    bool whole = false;
    if (!r.ok) {
      segments.clear();
      r = oracle(states_[order_[i]], s, true, true, record);
      whole = true;
    }
    if (check) {
      checkGoal(states_[order_[i]],
                reference[omp_get_thread_num()],
                true,
                whole,
                r.ok,
                segments);
    }
    objective[i] = r.ok ? r.candidate.objective : 0.0;
    if (space && r.ok) {
      zeroSpaceResources(r.candidate, base_power_[i], base_yield_[i]);
      base_timing_[i] = states_[order_[i]].timing_weight * base_power_[i];
    }
    states_[order_[i]].base_objective
        = r.ok && r.candidate.objective > 0.0 ? r.candidate.objective : 0.0;
    states_[order_[i]].log_base_objective
        = r.ok && r.candidate.objective > 0.0 ? std::log(r.candidate.objective)
                                              : -1e300;
    if (stack_counts != nullptr && r.ok) {
      const auto& nodes = r.candidate.nodes;
      for (const NodeRec& rec : nodes) {
        if (rec.parent < 0 || rec.pin >= 0) {
          continue;
        }
        const NodeRec& up = nodes[rec.parent];
        if (up.layer != rec.layer) {
          columns[i].push_back({rec.x,
                                rec.y,
                                std::min<int>(rec.layer, up.layer),
                                std::max<int>(rec.layer, up.layer)});
        }
      }
    }
  }
  base_objective_ = 0.0;
  for (const double o : objective) {
    base_objective_ += o;
  }
  for (const Scratch& s : scratch) {
    search_pops_ += s.pops;
    search_settled_ += s.settled;
    pilot_build_time_ += s.build_seconds;
  }
  if (stack_counts == nullptr) {
    return;
  }
  // Sec. 2.5: "A stacked via from layer l to layer l + 2 of course also
  // consumes space on layer l + 1." Merge each net's columns per cell like
  // GridGraph's via-column model and count the layers strictly inside.
  stack_counts->assign(static_cast<size_t>(num_layers_) * x_size_ * y_size_,
                       0.0);
  for (auto& spans : columns) {
    std::ranges::sort(spans);
    for (size_t i = 0; i < spans.size();) {
      const auto [x, y, low, first_high] = spans[i];
      int high = first_high;
      for (i++; i < spans.size() && spans[i][0] == x && spans[i][1] == y
                && spans[i][2] <= high;
           i++) {
        high = std::max(high, spans[i][3]);
      }
      for (int l = low + 1; l < high; l++) {
        (*stack_counts)[grid_graph_->edgeFlatIndex(l, x, y)] += 1.0;
      }
    }
  }
}

void BonnRouteGlobal::resourceSharing()
{
  const int threads = std::max(1, params_.threads);
  std::vector<Scratch> scratch(threads);
  const bool goal = params_.goal_orientation != 0;
  const bool check = params_.goal_check && goal;
  std::vector<Scratch> reference(check ? threads : 0);
  const int num_nets = static_cast<int>(order_.size());

  const double base_objective = base_objective_;
  objective_bound_
      = std::max(1.0, (1.0 + params_.objective_slack) * base_objective);

  // Start the objective price where one gcell of wire costs about as much as
  // one track of a typical edge, so early phases already weigh length.
  std::vector<double> caps;
  for (const double c : capacity_) {
    if (c > 0.0 && c < std::numeric_limits<double>::max()) {
      caps.push_back(c);
    }
  }
  double typical_capacity = 1.0;
  if (!caps.empty()) {
    std::nth_element(caps.begin(), caps.begin() + caps.size() / 2, caps.end());
    typical_capacity = std::max(1.0, caps[caps.size() / 2]);
  }
  double gcell_objective = 0.0;
  {
    const int mid = std::max(0, x_size_ / 2 - 1);
    gcell_objective
        = params_.wire_weight
          * std::max(1, grid_graph_->getEdgeLength(MetalLayer::H, mid))
          / m2_pitch_;
  }
  log_objective_price_ = std::log(
      objective_bound_ / (typical_capacity * std::max(gcell_objective, 1e-9)));
  const double initial_log_objective = log_objective_price_;
  const double reuse_mult = 1.0 + std::max(0.0, params_.reuse_tolerance);
  const double log_tolerance
      = std::log1p(std::max(0.0, params_.reuse_tolerance));
  renorm_log_tolerance_ = log_tolerance;
  if (!incremental_mode_) {
    shift_ = 0.0;
    max_log_price_ = 0.0;
    for (size_t r = 0; r < log_price_.size(); r++) {
      weight_[r] = 1.0 / norm_capacity_[r];
    }
  } else {
    max_log_price_ = 0.0;
    for (const double lp : log_price_) {
      max_log_price_ = std::max(max_log_price_, lp);
    }
    shift_ = 0.0;
    if (std::max(max_log_price_, log_objective_price_) > kRenormalizeAbove) {
      shift_ = std::max(max_log_price_, log_objective_price_) - kRenormalizeTo;
    }
    for (size_t r = 0; r < log_price_.size(); r++) {
      weight_[r] = std::exp(log_price_[r] - shift_) / norm_capacity_[r];
    }
  }
  touched_.clear();
  touched_stamp_.assign(log_price_.size(), 0);
  touched_epoch_ = 1;
  objective_weight_
      = std::exp(log_objective_price_ - shift_) / objective_bound_;
  if (std::max(max_log_price_, log_objective_price_) - shift_
      > kRenormalizeAbove) {
    renormalize();
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute: {} nets, base objective {:.4g}, bound {:.4g}, typical "
        "capacity {:.2f}.",
        num_nets,
        base_objective,
        objective_bound_,
        typical_capacity);
  }

  enum class Kind : uint8_t
  {
    kReuse,
    kNew,
    kFail
  };
  const int batch = params_.batch_size;
  std::vector<Kind> kinds(batch);
  std::vector<OracleResult> results(batch);
  if (params_.concurrent_prices) {
    resourceSharingConcurrent(log_tolerance, initial_log_objective);
    return;
  }
  // Precompute per-batch LPT order (largest search region first) once so
  // large nets start at the beginning of each batch, reducing tail lag without
  // changing the deterministic net-order price application.
  std::vector<int> batch_lpt(num_nets);
  {
    std::vector<int64_t> net_work(num_nets, 0);
    for (int i = 0; i < num_nets; i++) {
      const BoxT& r = states_[order_[i]].region;
      net_work[i]
          = static_cast<int64_t>(r.hx() - r.lx() + 1) * (r.hy() - r.ly() + 1);
      batch_lpt[i] = i;
    }
    for (int b = 0; b < num_nets; b += batch) {
      const int e = std::min(num_nets, b + batch);
      std::stable_sort(
          batch_lpt.begin() + b,
          batch_lpt.begin() + e,
          [&](const int a, const int c) { return net_work[a] > net_work[c]; });
    }
  }
  // Wall seconds per thread: its span in the current batch (from entering the
  // parallel region to finishing its last net), and the phase's oracle time
  // split into search, buildCandidate and cost evaluation. Reuse tests are
  // not timed one by one: span minus oracle time is the reuse tests plus
  // loop scheduling.
  struct alignas(kCacheLine) ThreadTime
  {
    double batch = 0.0;
    double search = 0.0;
    double build = 0.0;
    double cost = 0.0;
  };
  // Wall seconds of one phase (or the sum over all phases).
  struct PhaseTime
  {
    double wall = 0.0;
    double goal = 0.0;
    double batches = 0.0;
    double longest = 0.0;  // sum over batches of the busiest thread
    double busy = 0.0;     // sum over batches and threads of the spans
    double search = 0.0;
    double build = 0.0;
    double cost = 0.0;
    double apply = 0.0;
    double weights = 0.0;
    // Thread spans minus oracle time: reuse tests and loop scheduling.
    double reuseAndScheduling() const { return busy - search - build - cost; }
    void add(const PhaseTime& o)
    {
      wall += o.wall;
      goal += o.goal;
      batches += o.batches;
      longest += o.longest;
      busy += o.busy;
      search += o.search;
      build += o.build;
      cost += o.cost;
      apply += o.apply;
      weights += o.weights;
    }
  };
  std::vector<ThreadTime> thread_time(threads);
  PhaseTime total_time;
  int64_t num_batches = 0;
  double report_time = 0.0;
  double best_lambda_max = std::numeric_limits<double>::infinity();
  int plateau_phases = 0;
  phases_done_ = 0;
  for (int phase = 0; phase < params_.phases; phase++) {
    const SteadyClock::time_point phase_start = SteadyClock::now();
    PhaseTime phase_time;
    int64_t phase_calls = 0;
    int64_t phase_reuses = 0;
    if (goal) {
      updateGoalBounds(phase % params_.landmark_refresh == 0);
    }
    phase_time.goal = secondsBetween(phase_start, SteadyClock::now());

    const double log_obj_bound_val = std::log(objective_bound_);
    SteadyClock::time_point batch_start;
    SteadyClock::time_point weights_start;
    double batch_log_obj_term = log_objective_price_ - log_obj_bound_val;
    double batch_obj_weight = objective_weight_;
    double batch_obj_limit = batch_obj_weight * reuse_mult;

    // Single OpenMP parallel region per phase: reuse checks and oracle calls
    // run in parallel in per-batch LPT order, then one single block applies
    // the batch in deterministic net order and refreshes touched weights
    // (only 2 barriers per batch, zero per-batch team spawns).
#pragma omp parallel num_threads(threads) if (threads > 1 && num_nets > 1)
    {
      const int tid = omp_get_thread_num();
      for (int b_begin = 0; b_begin < num_nets; b_begin += batch) {
        const int b_end = std::min(num_nets, b_begin + batch);
        SteadyClock::time_point thread_start;
        if (detailed_timing_) {
          thread_start = SteadyClock::now();
        }
        const double* weights = weight_.data();
        const double obj_w = batch_obj_weight;
        const double obj_lim = batch_obj_limit;
#pragma omp for schedule(dynamic, 1) nowait
        for (int k = b_begin; k < b_end; k++) {
          const int i = batch_lpt[k];
          const NetState& state = states_[order_[i]];
          const int slot = i - b_begin;
          results[slot].ok = false;
          if (state.last >= 0) {
            const Candidate& prev = state.candidates[state.last];
            double cost = obj_w * prev.objective;
            for (const auto& [r, d] : prev.usage) {
              cost += weights[r] * d;
            }
            const double limit = std::max(
                state.last_linear_limit, obj_lim * state.base_objective);
            bool reuse = false;
            if (cost <= limit * (1.0 - 1e-12)) {
              reuse = true;
            } else if (cost > limit * (1.0 + 1e-12)) {
              reuse = false;
            } else {
              const double now = std::log(std::max(cost, 1e-300)) + shift_;
              const double log_objective_bound
                  = batch_log_obj_term + state.log_base_objective;
              const double bound
                  = std::max(state.last_log_cost, log_objective_bound);
              reuse = (now - bound <= log_tolerance);
            }
            if (reuse) {
              kinds[slot] = Kind::kReuse;
              continue;
            }
          }
          Scratch& s = scratch[tid];
          SteadyClock::time_point oracle_start;
          double build_before = 0.0;
          if (detailed_timing_) {
            oracle_start = SteadyClock::now();
            build_before = s.build_seconds;
          }
          std::vector<Segment> segments;
          std::vector<Segment>* record = check ? &segments : nullptr;
          OracleResult r = oracle(state, s, false, false, record);
          bool whole = false;
          if (!r.ok) {
            segments.clear();
            r = oracle(state, s, false, true, record);
            whole = true;
          }
          SteadyClock::time_point oracle_end;
          if (detailed_timing_) {
            oracle_end = SteadyClock::now();
          }
          if (check) {
            checkGoal(state, reference[tid], false, whole, r.ok, segments);
          }
          if (r.ok) {
            const auto& usage = resultUsage(state, r);
            double cost = obj_w * r.candidate.objective;
            for (const auto& [res, dem] : usage) {
              cost += weights[res] * dem;
            }
            r.log_cost = std::log(std::max(cost, 1e-300)) + shift_;
            if (state.terminals.size() == 2
                && state.terminals[0].cells.size() == 1
                && state.terminals[1].cells.size() == 1) {
              r.checked = true;
              r.mismatch = std::abs(cost - r.search_cost)
                           > 1e-9 * std::max(1.0, std::abs(cost));
              r.exact_cost = cost;
            }
            kinds[slot] = Kind::kNew;
          } else {
            kinds[slot] = state.last >= 0 ? Kind::kReuse : Kind::kFail;
          }
          results[slot] = std::move(r);
          if (detailed_timing_) {
            const SteadyClock::time_point net_end = SteadyClock::now();
            const double build = s.build_seconds - build_before;
            ThreadTime& own_time = thread_time[tid];
            own_time.search += secondsBetween(oracle_start, oracle_end) - build;
            own_time.build += build;
            own_time.cost += secondsBetween(oracle_end, net_end);
          }
        }
        if (detailed_timing_) {
          thread_time[tid].batch
              += secondsBetween(thread_start, SteadyClock::now());
        }
#pragma omp barrier
#pragma omp single
        {
          SteadyClock::time_point apply_start;
          if (detailed_timing_) {
            apply_start = SteadyClock::now();
            if (b_begin > 0) {
              phase_time.batches += secondsBetween(batch_start, apply_start);
            }
            double longest = 0.0;
            for (ThreadTime& t : thread_time) {
              longest = std::max(longest, t.batch);
              phase_time.busy += t.batch;
              t.batch = 0.0;
            }
            phase_time.longest += longest;
          }
          num_batches++;
          // Apply the batch in net order: deterministic for any thread count.
          for (int i = b_begin; i < b_end; i++) {
            NetState& state = states_[order_[i]];
            const int slot = i - b_begin;
            if (kinds[slot] == Kind::kFail) {
              state.oracle_failures++;
              continue;
            }
            if (kinds[slot] == Kind::kNew) {
              phase_calls++;
              cost_checks_ += results[slot].checked;
              cost_mismatches_ += results[slot].mismatch;
              if (results[slot].mismatch && cost_mismatches_ <= 5) {
                const Candidate& c = results[slot].known >= 0
                                         ? state.candidates[results[slot].known]
                                         : results[slot].candidate;
                std::string nodes;
                for (const NodeRec& n : c.nodes) {
                  nodes += fmt::format(
                      " ({},{},{})<{}", n.layer, n.x, n.y, n.parent);
                }
                logger_->report(
                    "BonnRoute cost check: net {} search {:.6g} exact {:.6g} "
                    "objective {:.6g} objective weight {:.6g}; tree{}",
                    state.net->getName(),
                    results[slot].search_cost,
                    results[slot].exact_cost,
                    c.objective,
                    objective_weight_,
                    nodes);
              }
              const double log_cost = results[slot].log_cost;
              state.last = storeResult(state, std::move(results[slot]));
              state.last_log_cost = log_cost;
              state.last_linear_limit
                  = std::exp(log_cost + log_tolerance - shift_);
            } else {
              reuses_++;
              phase_reuses++;
            }
            Candidate& chosen = state.candidates[state.last];
            chosen.count++;
            applyPrices(chosen);
          }
          if (detailed_timing_) {
            weights_start = SteadyClock::now();
            phase_time.apply += secondsBetween(apply_start, weights_start);
          }
          refreshWeights();
          batch_log_obj_term = log_objective_price_ - log_obj_bound_val;
          batch_obj_weight = objective_weight_;
          batch_obj_limit = batch_obj_weight * reuse_mult;
          if (detailed_timing_) {
            const SteadyClock::time_point now = SteadyClock::now();
            phase_time.weights += secondsBetween(weights_start, now);
            batch_start = now;
          }
        }
      }
    }
    for (ThreadTime& t : thread_time) {
      phase_time.search += t.search;
      phase_time.build += t.build;
      phase_time.cost += t.cost;
      t = ThreadTime{};
    }
    phase_time.wall = secondsBetween(phase_start, SteadyClock::now());
    total_time.add(phase_time);
    oracle_calls_ += phase_calls;
    const int done = phase + 1;
    phases_done_ = done;
    const double lambda_max = maxEdgeLoad(done);
    const char* stop_reason = nullptr;
    const bool stop_now = checkEarlyStop(done,
                                         phase_calls,
                                         num_nets,
                                         lambda_max,
                                         best_lambda_max,
                                         plateau_phases,
                                         stop_reason);
    const SteadyClock::time_point report_start = SteadyClock::now();
    if (params_.verbose && detailed_timing_) {
      logger_->report(
          "BonnRoute phase timing {:3d}: {:.4f}s, oracle calls {}, reuses {}, "
          "max edge load {:.3f}; goal bounds {:.4f}s, batches {:.4f}s "
          "(longest thread {:.4f}s, busy {:.4f}s: reuse {:.4f}s, search "
          "{:.4f}s, build {:.4f}s, cost {:.4f}s), apply {:.4f}s, weights "
          "{:.4f}s.",
          done,
          phase_time.wall,
          phase_calls,
          phase_reuses,
          lambda_max,
          phase_time.goal,
          phase_time.batches,
          phase_time.longest,
          phase_time.busy,
          phase_time.reuseAndScheduling(),
          phase_time.search,
          phase_time.build,
          phase_time.cost,
          phase_time.apply,
          phase_time.weights);
    }
    if (params_.verbose
        && (done == 1 || done % 25 == 0 || done == params_.phases
            || stop_now)) {
      const double lambda_obj = (log_objective_price_ - initial_log_objective)
                                / (params_.epsilon * done);
      logger_->report(
          "BonnRoute phase {:3d}: oracle calls {:7d}, max edge load {:.3f}, "
          "objective load {:.3f}{}.",
          done,
          phase_calls,
          lambda_max,
          lambda_obj,
          resourceLoads(done));
    }
    report_time += secondsBetween(report_start, SteadyClock::now());
    if (stop_now) {
      if (params_.verbose) {
        logger_->report(
            "BonnRoute early stop after phase {:3d}/{}: {} (oracle calls {}, "
            "max edge load {:.3f}).",
            done,
            params_.phases,
            stop_reason,
            phase_calls,
            lambda_max);
      }
      break;
    }
    if (use_space_ && params_.resource_adapt && (done == 1 || done % 25 == 0)
        && done < params_.phases) {
      adaptResourceBounds(done);
    }
    if (params_.adapt_objective && (done == 1 || done % 25 == 0)
        && done < params_.phases) {
      adaptObjectiveBound(done, initial_log_objective);
    }
  }
  for (const Scratch& sc : scratch) {
    search_pops_ += sc.pops;
    search_settled_ += sc.settled;
  }
  if (params_.verbose) {
    logger_->report(
        "BonnRoute sharing timing: {} phases {:.3f}s; goal bounds {:.3f}s, "
        "batches {:.3f}s in {} batches (longest thread {:.3f}s, busy {:.3f}s "
        "on {} threads: reuse {:.3f}s, search {:.3f}s, build {:.3f}s, cost "
        "{:.3f}s), apply {:.3f}s, weights {:.3f}s, phase reports {:.3f}s.",
        phases_done_,
        total_time.wall,
        total_time.goal,
        total_time.batches,
        num_batches,
        total_time.longest,
        total_time.busy,
        threads,
        total_time.reuseAndScheduling(),
        total_time.search,
        total_time.build,
        total_time.cost,
        total_time.apply,
        total_time.weights,
        report_time);
  }
}

double BonnRouteGlobal::maxEdgeLoad(const int done) const
{
  // ln y_r = eps * (sum of normalized loads); divide by phases for the
  // average fractional load lambda_r.
  double lambda_max = 0.0;
  if (initial_log_price_.empty()) {
    for (uint32_t r = 0; r < num_edges_; r++) {
      lambda_max = std::max(lambda_max, log_price_[r]);
    }
  } else {
    for (uint32_t r = 0; r < num_edges_; r++) {
      lambda_max = std::max(lambda_max, log_price_[r] - initial_log_price_[r]);
    }
  }
  return lambda_max / (params_.epsilon * done);
}

void BonnRouteGlobal::applyPricesConcurrent(const Candidate& candidate)
{
  const double eps = params_.epsilon;
  for (const auto& [r, d] : candidate.usage) {
    const double lp = addRelaxed(log_price_[r], eps * d / norm_capacity_[r]);
    // Stores from threads that added earlier may land later: keep the
    // largest, which belongs to the latest log price (weights stay monotone).
    storeMax(weight_[r], std::exp(lp - shift_) / norm_capacity_[r]);
    storeMax(max_log_price_, lp);
  }
  const double lo = addRelaxed(log_objective_price_,
                               eps * candidate.objective / objective_bound_);
  storeMax(objective_weight_, std::exp(lo - shift_) / objective_bound_);
}

// Sec. 2.3: "the algorithm can be parallelized, and a highly scalable
// parallelized version has been implemented"; Sec. 5.1: "volatility-
// tolerant block solvers [Mueller et al. 2011] can be used to guarantee the
// desired approximation ratio even with concurrent access to the same
// resources by multiple threads". Each thread takes the next net, reads the
// current prices, calls the oracle and applies the price update at once.
// Prices only grow while a net is routed, which the reuse certificate and
// the goal-orientation bounds already assume. Nets of a phase are taken
// largest search region first so the phase ends without a long tail.
void BonnRouteGlobal::resourceSharingConcurrent(
    const double log_tolerance,
    const double initial_log_objective)
{
  const int threads = std::max(1, params_.threads);
  std::vector<Scratch> scratch(threads);
  const bool goal = params_.goal_orientation != 0;
  const int num_nets = static_cast<int>(order_.size());
  std::vector<int> order = order_;
  auto work = [&](int index) {
    const BoxT& r = states_[index].region;
    return static_cast<int64_t>(r.hx() - r.lx() + 1) * (r.hy() - r.ly() + 1);
  };
  std::ranges::stable_sort(order,
                           [&](int a, int b) { return work(a) > work(b); });
  int64_t total_reuses = 0;
  double best_lambda_max = std::numeric_limits<double>::infinity();
  int plateau_phases = 0;
  phases_done_ = 0;
  for (int phase = 0; phase < params_.phases; phase++) {
    const SteadyClock::time_point phase_start = SteadyClock::now();
    if (goal) {
      updateGoalBounds(phase % params_.landmark_refresh == 0);
    }
    const double log_obj_bound = std::log(objective_bound_);
    int64_t phase_calls = 0;
    int64_t phase_reuses = 0;
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1) \
    reduction(+ : phase_calls, phase_reuses)
    for (int i = 0; i < num_nets; i++) {
      NetState& state = states_[order[i]];
      bool reuse = false;
      if (state.last >= 0) {
        const double now = logCost(state.candidates[state.last]);
        const double log_objective_bound = loadRelaxed(log_objective_price_)
                                           - log_obj_bound
                                           + state.log_base_objective;
        const double bound = std::max(state.last_log_cost, log_objective_bound);
        reuse = now - bound <= log_tolerance;
      }
      if (!reuse) {
        Scratch& s = scratch[omp_get_thread_num()];
        OracleResult r = oracle(state, s, false, false);
        if (!r.ok) {
          r = oracle(state, s, false, true);
        }
        if (r.ok) {
          // No exact cost check: other threads change the prices between
          // the search and any recomputation.
          const double log_cost
              = std::log(std::max(
                    linearCost(r.candidate.objective, resultUsage(state, r)),
                    1e-300))
                + shift_;
          state.last = storeResult(state, std::move(r));
          state.last_log_cost = log_cost;
          phase_calls++;
        } else if (state.last < 0) {
          state.oracle_failures++;
          continue;
        } else {
          reuse = true;
        }
      }
      if (reuse) {
        phase_reuses++;
      }
      Candidate& chosen = state.candidates[state.last];
      chosen.count++;
      applyPricesConcurrent(chosen);
    }
    total_reuses += phase_reuses;
    oracle_calls_ += phase_calls;
    // Between phases no thread runs: renormalize here only. Within one
    // phase a log price grows by its normalized load, far below the
    // remaining headroom of exp().
    if (std::max(max_log_price_, log_objective_price_) - shift_
        > kRenormalizeAbove) {
      renormalize();
    }
    const int done = phase + 1;
    phases_done_ = done;
    const double lambda_max = maxEdgeLoad(done);
    const char* stop_reason = nullptr;
    const bool stop_now = checkEarlyStop(done,
                                         phase_calls,
                                         num_nets,
                                         lambda_max,
                                         best_lambda_max,
                                         plateau_phases,
                                         stop_reason);
    if (params_.verbose && detailed_timing_) {
      logger_->report(
          "BonnRoute phase timing {:3d}: {:.4f}s, oracle calls {}, reuses {}, "
          "max edge load {:.3f} (concurrent prices).",
          done,
          secondsBetween(phase_start, SteadyClock::now()),
          phase_calls,
          phase_reuses,
          lambda_max);
    }
    if (params_.verbose
        && (done == 1 || done % 25 == 0 || done == params_.phases
            || stop_now)) {
      const double lambda_obj = (log_objective_price_ - initial_log_objective)
                                / (params_.epsilon * done);
      logger_->report(
          "BonnRoute phase {:3d}: oracle calls {:7d}, max edge load {:.3f}, "
          "objective load {:.3f}{} (concurrent prices).",
          done,
          phase_calls,
          lambda_max,
          lambda_obj,
          resourceLoads(done));
    }
    if (stop_now) {
      if (params_.verbose) {
        logger_->report(
            "BonnRoute early stop after phase {:3d}/{}: {} (oracle calls {}, "
            "max edge load {:.3f}, concurrent prices).",
            done,
            params_.phases,
            stop_reason,
            phase_calls,
            lambda_max);
      }
      break;
    }
    if (use_space_ && params_.resource_adapt && (done == 1 || done % 25 == 0)
        && done < params_.phases) {
      adaptResourceBounds(done);
    }
    if (params_.adapt_objective && (done == 1 || done % 25 == 0)
        && done < params_.phases) {
      adaptObjectiveBound(done, initial_log_objective);
    }
  }
  reuses_ += total_reuses;
  for (const Scratch& sc : scratch) {
    search_pops_ += sc.pops;
    search_settled_ += sc.settled;
  }
}

}  // namespace grt
