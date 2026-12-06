// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include <chrono>
#include "est/EstimateParasitics.h"
#include "est/ParasiticCalibrator.h"
#include "fusion/FusionStore.h"

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <set>
#include <utility>
#include <vector>

#include "AbstractSteinerRenderer.h"
#include "MakeWireParasitics.h"
#include "OdbCallBack.h"
#include "db_sta/SpefWriter.hh"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/ParasiticsService.h"
#include "est/SteinerTree.h"
#include "grt/GRoute.h"
#include "grt/GlobalRouter.h"
#include "odb/db.h"
#include "odb/dbExtControl.h"
#include "odb/dbSet.h"
#include "odb/dbShape.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "sta/ArcDelayCalc.hh"
#include "sta/Clock.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Network.hh"
#include "sta/NetworkClass.hh"
#include "sta/Parasitics.hh"
#include "sta/ParasiticsClass.hh"
#include "sta/Report.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Transition.hh"
#include "sta/Units.hh"
#include "stt/SteinerTreeBuilder.h"
#include "utl/Logger.h"
#include "utl/ServiceRegistry.h"

namespace est {

using utl::EST;

using sta::NetConnectedPinIterator;
using sta::NetIterator;
using sta::Parasitic;
using sta::Parasitics;
using sta::Pin;
using sta::PinSet;
using sta::Scene;

using odb::dbInst;
using odb::dbMasterType;
using odb::dbModInst;

EstimateParasitics::EstimateParasitics(utl::Logger* logger,
                                       utl::ServiceRegistry* service_registry,
                                       odb::dbDatabase* db,
                                       sta::dbSta* sta,
                                       stt::SteinerTreeBuilder* stt_builder,
                                       grt::GlobalRouter* global_router)
    : logger_(logger),
      service_registry_(service_registry),
      stt_builder_(stt_builder),
      global_router_(global_router),
      db_network_(sta->getDbNetwork()),
      db_(db)
{
  dbStaState::init(sta);
  db_cbk_ = std::make_unique<OdbCallBack>(this, network_, db_network_);
  service_registry_->provide<ParasiticsService>(this);
}

EstimateParasitics::~EstimateParasitics()
{
  service_registry_->withdraw<ParasiticsService>(this);
}

void EstimateParasitics::estimateAllGlobalRouteParasitics(const int threads)
{
  clearParasitics();
  auto routes = global_router_->getPartialRoutes();
  // The est_rc debug report prints per net: keep it in net order.
  if (threads <= 1 || logger_->debugCheck(EST, "est_rc", 1)) {
    for (auto& [db_net, route] : routes) {
      estimateGlobalRouteParasitics(db_net, route);
    }
    return;
  }

  initBlock();
  std::vector<std::pair<odb::dbNet*, grt::GRoute*>> work;
  work.reserve(routes.size());
  for (auto& [db_net, route] : routes) {
    if (!route.empty()) {
      work.emplace_back(db_net, &route);
    }
  }
  estimateRoutesInParallel(work, threads, true);
}

bool EstimateParasitics::updatePartialRouteParasitics(
    std::vector<std::pair<odb::dbNet*, grt::GRoute>>& routes,
    const int threads)
{
  if (!global_router_->partialRoutesAreFastRouteRoutes()) {
    return false;
  }
  initBlock();
  // Each given net starts from no parasitics, as in the store that
  // clearParasitics() makes, also when its new route is empty.
  std::set<sta::Parasitics*> stores;
  for (Scene* scene : sta_->scenes()) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      sta::Parasitics* parasitics = scene->parasitics(min_max);
      if (parasitics) {
        stores.insert(parasitics);
      }
    }
  }
  for (const auto& [db_net, route] : routes) {
    const sta::Net* net = db_network_->dbToSta(db_net);
    for (sta::Parasitics* parasitics : stores) {
      parasitics->deleteParasitics(net);
    }
  }
  // clearParasitics() invalidates every delay (sta::Sta::deleteParasitics);
  // so does this update, and the next timing update recomputes all of them.
  sta_->delaysInvalid();

  // The est_rc debug report prints per net: keep it in net order.
  if (threads <= 1 || logger_->debugCheck(EST, "est_rc", 1)) {
    for (auto& [db_net, route] : routes) {
      estimateGlobalRouteParasitics(db_net, route);
    }
    return true;
  }
  std::vector<std::pair<odb::dbNet*, grt::GRoute*>> work;
  std::vector<odb::dbNet*> nets;
  work.reserve(routes.size());
  nets.reserve(routes.size());
  for (auto& [db_net, route] : routes) {
    nets.push_back(db_net);
    if (!route.empty()) {
      work.emplace_back(db_net, &route);
    }
  }
  // The previous estimate, with the same thread count, made the placeholders
  // of every driver and net; the deletion above removed those of the given
  // nets: make them again, also for the nets without a route.
  if (!ensureParasiticsForThreads(nets)) {
    ensureParasiticsForThreads();
  }
  estimateRoutesInParallel(work, threads, true, /*ensure_all=*/false);
  return true;
}

void EstimateParasitics::estimateRoutesInParallel(
    const std::vector<std::pair<odb::dbNet*, grt::GRoute*>>& work,
    int threads,
    const bool partial,
    const bool ensure_all)
{
  if (work.empty()) {
    return;
  }
  // No more threads, and arc delay calculator copies, than nets.
  threads = std::min(threads, static_cast<int>(work.size()));
  // Each net is estimated and reduced on its own and stored by net and
  // driver pin, so the result does not depend on the thread count or the
  // order the threads run in. The parasitics store is not locked, so its
  // entries are made before the threads; the reduction goes through one arc
  // delay calculator per thread, as sta::GraphDelayCalc does for its threads.
  std::vector<std::unique_ptr<sta::ArcDelayCalc>> calcs;
  calcs.reserve(threads);
  for (int i = 0; i < threads; ++i) {
    calcs.emplace_back(sta_->arcDelayCalc()->copy());
  }
  if (ensure_all) {
    ensureParasiticsForThreads();
  }
  odb::dbTech* tech = block_->getTech();
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
  for (int i = 0; i < static_cast<int>(work.size()); ++i) {
    auto [db_net, route] = work[i];
    MakeWireParasitics builder(logger_,
                               this,
                               sta_,
                               tech,
                               block_,
                               global_router_,
                               calcs[omp_get_thread_num()].get());
    // A partial route before layer assignment is 2D; a full route is
    // always estimated as a 3D one, as the serial loops do.
    if (!partial || route->at(0).is3DRoute()) {
      builder.estimateParasitics(db_net, *route, nullptr);
    } else {
      builder.estimateParasitics(db_net, *route);
    }
  }
}

bool EstimateParasitics::ensureParasiticsForThreads(
    const std::vector<odb::dbNet*>& nets)
{
  std::vector<const sta::Pin*> drivers;
  for (odb::dbNet* db_net : nets) {
    sta::PinSet* net_drivers = network_->drivers(db_network_->dbToSta(db_net));
    if (net_drivers == nullptr || net_drivers->empty()) {
      return false;
    }
    drivers.insert(drivers.end(), net_drivers->begin(), net_drivers->end());
  }
  std::set<sta::Parasitics*> done;
  for (Scene* scene : sta_->scenes()) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      sta::Parasitics* parasitics = scene->parasitics(min_max);
      if (parasitics && done.insert(parasitics).second) {
        for (const sta::Pin* drvr_pin : drivers) {
          parasitics->ensureParasitics(drvr_pin);
        }
      }
    }
  }
  return true;
}

void EstimateParasitics::ensureParasiticsForThreads()
{
  std::set<sta::Parasitics*> done;
  for (Scene* scene : sta_->scenes()) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      sta::Parasitics* parasitics = scene->parasitics(min_max);
      if (parasitics && done.insert(parasitics).second) {
        parasitics->ensureParasitics();
      }
    }
  }
}

void EstimateParasitics::updateGlobalRouteParasitics(odb::dbNet* db_net,
                                                     grt::GRoute& route)
{
  if (db_net == nullptr || route.empty()) {
    return;
  }
  estimateGlobalRouteParasitics(db_net, route);
  // Annotating parasitics alone leaves stale cached delays in the timer.
  sta_->delaysInvalidFromFanin(db_network_->dbToSta(db_net));
}

void EstimateParasitics::initSteinerRenderer(
    std::unique_ptr<est::AbstractSteinerRenderer> steiner_renderer)
{
  if (steiner_renderer_) {
    logger_->warn(EST, 4, "Steiner renderer already initialized.");
    return;
  }
  steiner_renderer_ = std::move(steiner_renderer);
}

////////////////////////////////////////////////////////////////

void EstimateParasitics::setLayerRC(odb::dbTechLayer* layer,
                                    const sta::Scene* corner,
                                    double res,
                                    double cap)
{
  assert(layer != nullptr);

  const int layer_num = layer->getNumber();
  assert(layer_num >= 0);

  const size_t corner_count = sta_->scenes().size();
  const size_t req_size
      = std::max(static_cast<size_t>(layer_num + 1),
                 static_cast<size_t>(layer->getTech()->getLayerCount() + 1));
  if (layer_res_.size() < req_size) {
    layer_res_.resize(req_size);
    layer_cap_.resize(req_size);
  }
  layer_res_[layer_num].resize(corner_count, 0.0);
  layer_cap_[layer_num].resize(corner_count, 0.0);
  layer_res_[layer_num][corner->index()] = res;
  layer_cap_[layer_num][corner->index()] = cap;
}

void EstimateParasitics::layerRC(odb::dbTechLayer* layer,
                                 const sta::Scene* corner,
                                 // Return values.
                                 double& res,
                                 double& cap) const
{
  assert(layer != nullptr);

  const int layer_num = layer->getNumber();
  assert(layer_num >= 0);

  const size_t corner_idx = corner->index();
  if (static_cast<size_t>(layer_num) < layer_res_.size()) {
    const auto& res_v = layer_res_[layer_num];
    const auto& cap_v = layer_cap_[layer_num];
    res = (corner_idx < res_v.size() ? res_v[corner_idx] : 0.0) * calibrated_r_scale_;
    cap = (corner_idx < cap_v.size() ? cap_v[corner_idx] : 0.0) * calibrated_c_scale_;
  } else {
    res = 0.0;
    cap = 0.0;
  }
}

////////////////////////////////////////////////////////////////

odb::dbTech* EstimateParasitics::currentTech() const
{
  if (block_ != nullptr) {
    return block_->getTech();
  }
  odb::dbChip* chip = db_->getChip();
  return chip != nullptr ? chip->getTech() : nullptr;
}

void EstimateParasitics::addClkLayer(odb::dbTech* tech, odb::dbTechLayer* layer)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.clk_layers.push_back(layer);
}

void EstimateParasitics::addSignalLayer(odb::dbTech* tech,
                                        odb::dbTechLayer* layer)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.signal_layers.push_back(layer);
}

void EstimateParasitics::sortClkAndSignalLayers()
{
  auto sort_layers = [](const odb::dbTechLayer* a, const odb::dbTechLayer* b) {
    return a->getNumber() < b->getNumber();
  };

  for (auto& [tech, wire_rc] : wire_rc_) {
    std::ranges::sort(wire_rc.clk_layers, sort_layers);
    std::ranges::sort(wire_rc.signal_layers, sort_layers);
  }
}

void EstimateParasitics::setHWireSignalRC(odb::dbTech* tech,
                                          const sta::Scene* scene,
                                          double res,
                                          double cap)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.signal_res.resize(sta_->scenes().size());
  wire_rc.signal_cap.resize(sta_->scenes().size());
  wire_rc.signal_res[scene->index()].h_res = res;
  wire_rc.signal_cap[scene->index()].h_cap = cap;
}

void EstimateParasitics::setVWireSignalRC(odb::dbTech* tech,
                                          const sta::Scene* scene,
                                          double res,
                                          double cap)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.signal_res.resize(sta_->scenes().size());
  wire_rc.signal_cap.resize(sta_->scenes().size());
  wire_rc.signal_res[scene->index()].v_res = res;
  wire_rc.signal_cap[scene->index()].v_cap = cap;
}

// Defined outside the header; all instantiations live in this file.
template <typename T>
const std::vector<T>& EstimateParasitics::resolveWireRC(
    std::vector<T> WireRC::* category) const
{
  static const std::vector<T> empty;
  odb::dbTech* tech = currentTech();
  auto it = wire_rc_.find(tech);
  if (it != wire_rc_.end() && !(it->second.*category).empty()) {
    return it->second.*category;
  }
  if (tech != nullptr) {
    it = wire_rc_.find(nullptr);
    if (it != wire_rc_.end() && !(it->second.*category).empty()) {
      return it->second.*category;
    }
  }
  return empty;
}

double EstimateParasitics::wireSignalResistance(const sta::Scene* scene) const
{
  const auto& signal_res = resolveWireRC(&WireRC::signal_res);
  if (signal_res.empty()) {
    return 0.0;
  }
  return ((signal_res[scene->index()].h_res + signal_res[scene->index()].v_res)
          / 2) * calibrated_r_scale_;
}

double EstimateParasitics::wireSignalHResistance(const sta::Scene* scene) const
{
  const auto& signal_res = resolveWireRC(&WireRC::signal_res);
  if (signal_res.empty()) {
    return 0.0;
  }
  return signal_res[scene->index()].h_res * calibrated_r_scale_;
}

double EstimateParasitics::wireSignalVResistance(const sta::Scene* scene) const
{
  const auto& signal_res = resolveWireRC(&WireRC::signal_res);
  if (signal_res.empty()) {
    return 0.0;
  }
  return signal_res[scene->index()].v_res * calibrated_r_scale_;
}

double EstimateParasitics::wireSignalCapacitance(const sta::Scene* scene) const
{
  const auto& signal_cap = resolveWireRC(&WireRC::signal_cap);
  if (signal_cap.empty()) {
    return 0.0;
  }
  return ((signal_cap[scene->index()].h_cap + signal_cap[scene->index()].v_cap)
          / 2) * calibrated_c_scale_;
}

double EstimateParasitics::wireSignalHCapacitance(const sta::Scene* scene) const
{
  const auto& signal_cap = resolveWireRC(&WireRC::signal_cap);
  if (signal_cap.empty()) {
    return 0.0;
  }
  return signal_cap[scene->index()].h_cap * calibrated_c_scale_;
}

double EstimateParasitics::wireSignalVCapacitance(const sta::Scene* scene) const
{
  const auto& signal_cap = resolveWireRC(&WireRC::signal_cap);
  if (signal_cap.empty()) {
    return 0.0;
  }
  return signal_cap[scene->index()].v_cap * calibrated_c_scale_;
}

void EstimateParasitics::wireSignalRC(const sta::Scene* scene,
                                      // Return values.
                                      double& res,
                                      double& cap) const
{
  const auto& resistance = resolveWireRC(&WireRC::signal_res);
  const auto& capacitance = resolveWireRC(&WireRC::signal_cap);
  res = resistance.empty() ? 0.0
                           : (resistance[scene->index()].h_res
                              + resistance[scene->index()].v_res)
                                 / 2;
  cap = capacitance.empty() ? 0.0
                            : (capacitance[scene->index()].h_cap
                               + capacitance[scene->index()].v_cap)
                                  / 2;
}

void EstimateParasitics::setHWireClkRC(odb::dbTech* tech,
                                       const sta::Scene* scene,
                                       double res,
                                       double cap)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.clk_res.resize(sta_->scenes().size());
  wire_rc.clk_cap.resize(sta_->scenes().size());
  wire_rc.clk_res[scene->index()].h_res = res;
  wire_rc.clk_cap[scene->index()].h_cap = cap;
}

void EstimateParasitics::setVWireClkRC(odb::dbTech* tech,
                                       const sta::Scene* scene,
                                       double res,
                                       double cap)
{
  WireRC& wire_rc = wireRC(tech);
  wire_rc.clk_res.resize(sta_->scenes().size());
  wire_rc.clk_cap.resize(sta_->scenes().size());
  wire_rc.clk_res[scene->index()].v_res = res;
  wire_rc.clk_cap[scene->index()].v_cap = cap;
}

double EstimateParasitics::wireClkResistance(const sta::Scene* scene) const
{
  const auto& clk_res = resolveWireRC(&WireRC::clk_res);
  if (clk_res.empty()) {
    return 0.0;
  }
  return (clk_res[scene->index()].h_res + clk_res[scene->index()].v_res) / 2;
}

double EstimateParasitics::wireClkHResistance(const sta::Scene* scene) const
{
  const auto& clk_res = resolveWireRC(&WireRC::clk_res);
  if (clk_res.empty()) {
    return 0.0;
  }
  return clk_res[scene->index()].h_res;
}

double EstimateParasitics::wireClkVResistance(const sta::Scene* scene) const
{
  const auto& clk_res = resolveWireRC(&WireRC::clk_res);
  if (clk_res.empty()) {
    return 0.0;
  }
  return clk_res[scene->index()].v_res;
}

double EstimateParasitics::wireClkCapacitance(const sta::Scene* scene) const
{
  const auto& clk_cap = resolveWireRC(&WireRC::clk_cap);
  if (clk_cap.empty()) {
    return 0.0;
  }
  return (clk_cap[scene->index()].h_cap + clk_cap[scene->index()].v_cap) / 2;
}

double EstimateParasitics::wireClkHCapacitance(const sta::Scene* scene) const
{
  const auto& clk_cap = resolveWireRC(&WireRC::clk_cap);
  if (clk_cap.empty()) {
    return 0.0;
  }
  return clk_cap[scene->index()].h_cap;
}

double EstimateParasitics::wireClkVCapacitance(const sta::Scene* scene) const
{
  const auto& clk_cap = resolveWireRC(&WireRC::clk_cap);
  if (clk_cap.empty()) {
    return 0.0;
  }
  return clk_cap[scene->index()].v_cap;
}

////////////////////////////////////////////////////////////////

void EstimateParasitics::setDbCbkOwner(odb::dbBlock* block)
{
  db_cbk_->addOwner(block);
}
void EstimateParasitics::removeDbCbkOwner()
{
  db_cbk_->removeOwner();
}

// block_ indicates core_, design_area_, db_network_ etc valid.
void EstimateParasitics::initBlock()
{
  if (db_->getChip() == nullptr) {
    logger_->error(EST, 162, "Database does not have a loaded design");
  }

  if (block_ == nullptr) {
    block_ = db_->getChip()->getBlock();
  }

  if (block_ == nullptr) {
    logger_->error(EST, 163, "Database has no block");
  }

  dbu_ = block_->getTech()->getDbUnitsPerMicron();
  if (!db_cbk_->hasOwner()) {
    db_cbk_->addOwner(block_);
  }
}

void EstimateParasitics::initChip(odb::dbChip* chip)
{
  odb::dbBlock* block = chip ? chip->getBlock() : nullptr;
  if (block == nullptr) {
    logger_->error(EST, 167, "Chip has no block to estimate");
  }

  if (block_ != block) {
    if (db_cbk_->hasOwner()) {
      db_cbk_->removeOwner();
    }
    block_ = block;
  }
  initBlock();
}

ParasiticsSrc EstimateParasitics::designParasiticsSrc()
{
  if (spef_read_) {
    debugPrint(logger_,
               EST,
               "estimate_parasitics",
               1,
               "parasitics were read from SPEF, not estimated");
    return ParasiticsSrc::kNone;
  }
  odb::dbBlock* block = block_;
  if (block == nullptr && db_->getChip() != nullptr) {
    block = db_->getChip()->getBlock();
  }
  if (block != nullptr) {
    int cnt_net = 0;
    int cnt_rseg = 0;
    int cnt_capn = 0;
    int cnt_cc = 0;
    block->getExtCount(cnt_net, cnt_rseg, cnt_capn, cnt_cc);
    if (cnt_rseg > 0 && cnt_capn > 0) {
      return ParasiticsSrc::kDetailedRouting;
    }
  }
  if (!global_router_->designIsPlaced()) {
    logger_->error(
        EST, 9, "The design is not placed: no parasitics to estimate.");
  }
  if (global_router_->haveRoutes()) {
    return ParasiticsSrc::kGlobalRouting;
  }
  if (global_router_->haveCongestedRoutes()) {
    logger_->error(EST,
                   20,
                   "The global routes are congested. Use global_route "
                   "-allow_congestion to estimate parasitics from them.");
  }
  for (const sta::Scene* scene : sta_->scenes()) {
    if (wireSignalCapacitance(scene) == 0.0) {
      logger_->error(EST,
                     14,
                     "wire capacitance for corner {} is zero. Use the "
                     "set_wire_rc command to set wire resistance and "
                     "capacitance.",
                     scene->name());
    }
  }
  return ParasiticsSrc::kPlacement;
}

const char* EstimateParasitics::parasiticsSource() const
{
  if (spef_read_) {
    return "spef";
  }
  switch (parasitics_src_) {
    case ParasiticsSrc::kPlacement:
      return "placement";
    case ParasiticsSrc::kGlobalRouting:
      return "global_routing";
    case ParasiticsSrc::kDetailedRouting:
      return "detailed_routing";
    case ParasiticsSrc::kNone:
      break;
  }
  return "none";
}

void EstimateParasitics::estimateParasitics(ParasiticsSrc src)
{
  std::map<sta::Scene*, std::ostream*> spef_streams;
  estimateParasitics(src, spef_streams);
}

void EstimateParasitics::estimateParasitics(
    ParasiticsSrc src,
    std::map<sta::Scene*, std::ostream*>& spef_streams)
{
  initBlock();
  spef_read_ = false;
  std::unique_ptr<sta::SpefWriter> spef_writer;
  if (!spef_streams.empty()) {
    spef_writer
        = std::make_unique<sta::SpefWriter>(logger_, sta_, spef_streams);
  }

  switch (src) {
    case ParasiticsSrc::kPlacement:
      estimateWireParasitics(spef_writer.get());
      parasitics_src_ = ParasiticsSrc::kPlacement;
      break;
    case ParasiticsSrc::kGlobalRouting:
      estimateGlobalRouteRC(spef_writer.get());
      parasitics_src_ = ParasiticsSrc::kGlobalRouting;
      break;
    case ParasiticsSrc::kDetailedRouting:
      estimateDetailedRouteRC(spef_writer.get());
      parasitics_src_ = ParasiticsSrc::kDetailedRouting;
      break;
    case ParasiticsSrc::kNone:
      break;
  }
}

bool EstimateParasitics::haveEstimatedParasitics() const
{
  return parasitics_src_ != ParasiticsSrc::kNone;
}

void EstimateParasitics::updateParasitics()
{
  if (!incremental_parasitics_enabled_) {
    logger_->error(
        EST,
        109,
        "updateParasitics() called with incremental parasitics disabled");
  }

  auto invalidateDriverCache = [this](const sta::Net* net) {
    db_network_->removeDriverFromCache(net);
    if (db_network_->hasHierarchy()) {
      if (odb::dbNet* db_net = db_network_->staToDb(net)) {
        odb::PtrSet<odb::dbModNet> related_mod_nets;
        db_net->findRelatedModNets(related_mod_nets);
        for (odb::dbModNet* mod_net : related_mod_nets) {
          db_network_->removeDriverFromCache(db_network_->dbToSta(mod_net));
        }
      }
    }
  };

  std::vector<const sta::Net*> invalid_nets;
  switch (parasitics_src_) {
    case ParasiticsSrc::kPlacement: {
      if (parasitics_invalid_.empty()) {
        break;
      }
      invalid_nets = sortedInvalidNets();
      for (const sta::Net* net : invalid_nets) {
        invalidateDriverCache(net);
      }
      const int threads = logger_->debugCheck(EST, "estimate_parasitics", 1)
                                  || logger_->debugCheck(EST, "steiner", 1)
                              ? 1
                              : sta_->threadCount();
      if (threads > 1 && invalid_nets.size() >= 64) {
        std::vector<std::pair<const sta::Pin*, const sta::Net*>> work;
        work.reserve(invalid_nets.size());
        for (const sta::Net* net : invalid_nets) {
          if (isSkipNet(net) || !db_network_->isFlat(net)) {
            continue;
          }
          PinSet* drivers = network_->drivers(net);
          if (drivers && !drivers->empty()) {
            work.emplace_back(*drivers->begin(), net);
          }
        }
        if (work.size() >= 64) {
          const int batch_threads
              = std::min(threads, static_cast<int>(work.size()));
          (void) isSkipPin(work.front().first);
          stt_builder_->prepareForThreads();
          std::vector<std::unique_ptr<sta::ArcDelayCalc>> calcs;
          calcs.reserve(batch_threads);
          for (int i = 0; i < batch_threads; ++i) {
            calcs.emplace_back(arc_delay_calc_->copy());
          }
          std::set<sta::Parasitics*> done;
          for (Scene* scene : sta_->scenes()) {
            for (const sta::MinMax* min_max : sta::MinMax::range()) {
              sta::Parasitics* parasitics = scene->parasitics(min_max);
              if (parasitics && done.insert(parasitics).second) {
                for (const auto& [drvr_pin, net] : work) {
                  parasitics->ensureParasitics(drvr_pin);
                }
              }
            }
          }
#pragma omp parallel for num_threads(batch_threads) schedule(dynamic, 32)
          for (int i = 0; i < static_cast<int>(work.size()); ++i) {
            auto [drvr_pin, net] = work[i];
            estimateWireParasitic(
                drvr_pin, net, nullptr, calcs[omp_get_thread_num()].get());
          }
        } else {
          for (const auto& [drvr_pin, net] : work) {
            estimateWireParasitic(drvr_pin, net);
          }
        }
      } else {
        for (const sta::Net* net : invalid_nets) {
          if (isSkipNet(net)) {
            continue;
          }
          //
          // TODO: remove this check (we expect all to be flat net)
          //
          if (!(db_network_->isFlat(net))) {
            debugPrint(logger_,
                       EST,
                       "estimate_parasitics",
                       1,
                       "non-flat net {} is skipped",
                       sdc_network_->pathName(net));
            continue;
          }
          debugPrint(logger_,
                     EST,
                     "estimate_parasitics",
                     1,
                     "net {} para is estimated for placement",
                     sdc_network_->pathName(net));
          estimateWireParasitic(net);
        }
      }
      break;
    }
    case ParasiticsSrc::kGlobalRouting:
    case ParasiticsSrc::kDetailedRouting: {
      // TODO: update detailed route for modified nets
      // Also re-estimate the nets the router moved beyond the edited ones.
      for (odb::dbNet* db_net : incr_groute_->updateRoutes()) {
        parasiticsInvalid(db_net);
      }
      invalid_nets = sortedInvalidNets();
      for (const sta::Net* net : invalid_nets) {
        invalidateDriverCache(net);
      }
      const int threads
          = logger_->debugCheck(EST, "est_rc", 1) ? 1 : sta_->threadCount();
      if (threads > 1 && invalid_nets.size() >= 32) {
        auto& routes = global_router_->getRoutes();
        std::vector<std::pair<odb::dbNet*, grt::GRoute*>> work;
        std::vector<odb::dbNet*> db_nets;
        work.reserve(invalid_nets.size());
        db_nets.reserve(invalid_nets.size());
        for (const sta::Net* net : invalid_nets) {
          if (isSkipNet(net)) {
            continue;
          }
          odb::dbNet* db_net = db_network_->staToDb(net);
          auto iter = routes.find(db_net);
          if (iter != routes.end() && !iter->second.empty()) {
            work.emplace_back(db_net, &iter->second);
            db_nets.push_back(db_net);
          }
        }
        if (work.size() >= 32) {
          if (!ensureParasiticsForThreads(db_nets)) {
            ensureParasiticsForThreads();
          }
          estimateRoutesInParallel(
              work, threads, /*partial=*/false, /*ensure_all=*/false);
        } else {
          for (auto& [db_net, route] : work) {
            estimateGlobalRouteRC(db_net);
          }
        }
      } else {
        for (const sta::Net* net : invalid_nets) {
          if (isSkipNet(net)) {
            continue;
          }
          debugPrint(logger_,
                     EST,
                     "estimate_parasitics",
                     1,
                     "net {} para is estimated for GR or DR",
                     sdc_network_->pathName(net));
          estimateGlobalRouteRC(db_network_->staToDb(net));
        }
      }
      break;
    }
    case ParasiticsSrc::kNone:
      invalid_nets = sortedInvalidNets();
      for (const sta::Net* net : invalid_nets) {
        invalidateDriverCache(net);
      }
      break;
  }

  // Router calls into the timer. This means the timer could be caching
  // delays calculated in the interim period before we had put new parasitic
  // annotations on the nets affected by a network edit. We need to explicitly
  // invalidate those delays. Do it in bulk instead of interleaving with each
  // groute call.
  if (parasitics_src_ != ParasiticsSrc::kNone) {
    for (const sta::Net* net : invalid_nets) {
      if (isSkipNet(net)) {
        continue;
      }
      debugPrint(logger_,
                 EST,
                 "estimate_parasitics",
                 1,
                 "net {} delays from fanin invalidated",
                 sdc_network_->pathName(net));
      sta_->delaysInvalidFromFanin(net);
    }
  }
  parasitics_invalid_.clear();
  observer_estimated_nets_.clear();
}

std::vector<const sta::Net*> EstimateParasitics::sortedInvalidNets() const
{
  std::vector<const sta::Net*> nets(parasitics_invalid_.begin(),
                                    parasitics_invalid_.end());
  std::sort(
      nets.begin(), nets.end(), [this](const sta::Net* a, const sta::Net* b) {
        return db_network_->id(a) < db_network_->id(b);
      });
  return nets;
}

std::vector<const sta::Net*> EstimateParasitics::snapshotObserverEstimatedNets()
    const
{
  std::vector<const sta::Net*> nets(observer_estimated_nets_.begin(),
                                    observer_estimated_nets_.end());
  std::sort(
      nets.begin(), nets.end(), [this](const sta::Net* a, const sta::Net* b) {
        return db_network_->id(a) < db_network_->id(b);
      });
  return nets;
}

void EstimateParasitics::restoreInvalidNets(
    const std::vector<const sta::Net*>& invalid_nets,
    const std::vector<const sta::Net*>& observer_nets)
{
  parasitics_invalid_.clear();
  parasitics_invalid_.insert(invalid_nets.begin(), invalid_nets.end());
  observer_estimated_nets_.clear();
  observer_estimated_nets_.insert(observer_nets.begin(), observer_nets.end());
}

void EstimateParasitics::updateParasiticsForObserver()
{
  std::unordered_set<const sta::Net*, NetHash> estimated
      = std::move(observer_estimated_nets_);
  estimated.insert(parasitics_invalid_.begin(), parasitics_invalid_.end());
  updateParasitics();
  observer_estimated_nets_ = std::move(estimated);
}

bool EstimateParasitics::parasiticsValid() const
{
  return parasitics_invalid_.empty();
}

size_t EstimateParasitics::pendingNetCount() const
{
  size_t count = parasitics_invalid_.size();
  for (const sta::Net* net : observer_estimated_nets_) {
    if (!parasitics_invalid_.contains(net)) {
      ++count;
    }
  }
  return count;
}

void EstimateParasitics::ensureWireParasitic(const sta::Pin* drvr_pin)
{
  const sta::Net* net = db_network_->dbToSta(db_network_->flatNet(drvr_pin));

  if (net) {
    ensureWireParasitic(drvr_pin, net);
  }
}

void EstimateParasitics::ensureWireParasitic(const sta::Pin* drvr_pin,
                                             const sta::Net* net)
{
  // An incremental update would have estimated a net that an observer
  // estimated early here, as the switch below does for an invalid net.
  if (parasitics_src_ == ParasiticsSrc::kPlacement
      || parasitics_src_ == ParasiticsSrc::kGlobalRouting) {
    observer_estimated_nets_.erase(net);
  }

  // Sufficient to check for parasitic for one corner because
  // they are all made at the same time.
  const Scene* corner = sta_->scenes().front();
  Parasitics* parasitics = corner->parasitics(max_);
  if (parasitics_invalid_.contains(net)
      || parasitics->findPiElmore(drvr_pin, sta::RiseFall::rise(), max_)
             == nullptr) {
    switch (parasitics_src_) {
      case ParasiticsSrc::kPlacement:
        estimateWireParasitic(drvr_pin, net);
        parasitics_invalid_.erase(net);
        break;
      case ParasiticsSrc::kGlobalRouting: {
        // Other rerouted nets stay invalid until the next updateParasitics.
        for (odb::dbNet* db_net : incr_groute_->updateRoutes()) {
          parasiticsInvalid(db_net);
        }
        estimateGlobalRouteRC(db_network_->staToDb(net));
        parasitics_invalid_.erase(net);
        break;
      }
      case ParasiticsSrc::kDetailedRouting:
        // TODO: call incremental drt for the modified net
        break;
      case ParasiticsSrc::kNone:
        break;
    }
  }
}

void EstimateParasitics::estimateGlobalRouteRC(sta::SpefWriter* spef_writer)
{
  sta_->deleteParasitics();
  for (Scene* scene : scenes_) {
    Parasitics* parasitics = sta_->makeConcreteParasitics(scene->name(), "");
    scene->setParasitics(parasitics, sta::MinMaxAll::minMax());
  }

  auto& routes = global_router_->getRoutes();
  const int threads = sta_->threadCount();
  // A SPEF file and the est_rc debug report are written per net: keep
  // them in net order.
  if (spef_writer || threads <= 1 || logger_->debugCheck(EST, "est_rc", 1)) {
    MakeWireParasitics builder(
        logger_, this, sta_, block_->getTech(), block_, global_router_);
    for (auto& [db_net, route] : routes) {
      if (!route.empty()) {
        builder.estimateParasitics(db_net, route, spef_writer);
      }
    }
    return;
  }

  std::vector<std::pair<odb::dbNet*, grt::GRoute*>> work;
  work.reserve(routes.size());
  for (auto& [db_net, route] : routes) {
    if (!route.empty()) {
      work.emplace_back(db_net, &route);
    }
  }
  estimateRoutesInParallel(work, threads, false);
}

void EstimateParasitics::estimateGlobalRouteRC(odb::dbNet* db_net)
{
  MakeWireParasitics builder(
      logger_, this, sta_, block_->getTech(), block_, global_router_);
  auto& routes = global_router_->getRoutes();
  auto iter = routes.find(db_net);
  if (iter == routes.end()) {
    return;
  }
  grt::GRoute& route = iter->second;
  if (!route.empty()) {
    builder.estimateParasitics(db_net, route, nullptr);
  }
}

void EstimateParasitics::estimateGlobalRouteParasitics(odb::dbNet* net,
                                                       grt::GRoute& route)
{
  if (route.empty()) {
    return;
  }
  initBlock();
  MakeWireParasitics builder(
      logger_, this, sta_, block_->getTech(), block_, global_router_);

  // Check if we are estimating parasitics after layer assignment
  if (route.at(0).is3DRoute()) {
    builder.estimateParasitics(net, route, nullptr);
  } else {
    builder.estimateParasitics(net, route);
  }
}

void EstimateParasitics::clearParasitics()
{
  initBlock();
  MakeWireParasitics builder(
      logger_, this, sta_, block_->getTech(), block_, global_router_);
  builder.clearParasitics();
}

void EstimateParasitics::loadOdbNetParasitics(odb::dbNet* db_net,
                                              const sta::Net* sta_net,
                                              sta::Scene* scene,
                                              const int ext_corner,
                                              sta::Parasitics* parasitics,
                                              sta::Parasitic* parasitic,
                                              sta::ArcDelayCalc* arc_delay_calc,
                                              sta::SpefWriter* spef_writer,
                                              const bool preserve_cap_values,
                                              const bool keep_coupling_caps,
                                              const float coupling_cap_factor,
                                              const bool reduce) const
{
  constexpr double kFfToFarad = 1.0e-15;

  struct CapNodeEntry
  {
    odb::dbCapNode* cap_node = nullptr;
    sta::ParasiticNode* sta_node = nullptr;
    double ground_cap_ff = 0.0;
  };

  auto cap_nodes = db_net->getCapNodes();
  std::vector<CapNodeEntry> entries;
  entries.reserve(cap_nodes.size());

  uint32_t min_id = std::numeric_limits<uint32_t>::max();
  uint32_t max_id = 0;

  for (odb::dbCapNode* cn : cap_nodes) {
    sta::ParasiticNode* pnode = nullptr;
    if (cn->isBTerm()) {
      odb::dbBTerm* bterm = cn->getBTerm(block_);
      if (bterm != nullptr) {
        const sta::Pin* pin = db_network_->dbToSta(bterm);
        if (pin != nullptr) {
          pnode = parasitics->ensureParasiticNode(parasitic, pin, network_);
        }
      }
    } else if (cn->isITerm()) {
      odb::dbITerm* iterm = cn->getITerm(block_);
      if (iterm == nullptr || iterm->getInst()->getMaster()->isMarked()) {
        continue;
      }
      const sta::Pin* pin = db_network_->dbToSta(iterm);
      if (pin != nullptr) {
        pnode = parasitics->ensureParasiticNode(parasitic, pin, network_);
      }
    } else if (cn->isInternal()) {
      pnode = parasitics->ensureParasiticNode(
          parasitic, sta_net, cn->getNode(), network_);
    } else {
      continue;
    }

    if (pnode == nullptr) {
      continue;
    }

    const uint32_t cn_id = cn->getId();
    min_id = std::min(min_id, cn_id);
    max_id = std::max(max_id, cn_id);
    const double init_cap_ff
        = preserve_cap_values ? cn->getCapacitance(ext_corner) : 0.0;
    entries.push_back({cn, pnode, init_cap_ff});
  }

  if (entries.empty()) {
    return;
  }

  // Fast direct-indexed lookup when capNode IDs are tightly clustered; fall
  // back to hash map for sparse ID spans.
  constexpr uint32_t kDirectMapLimit = 2048;
  const bool use_direct_map = (max_id - min_id) < kDirectMapLimit;
  std::vector<int> direct_map;
  std::unordered_map<uint32_t, int> sparse_map;
  if (use_direct_map) {
    direct_map.assign(max_id - min_id + 1, -1);
    for (int idx = 0; idx < static_cast<int>(entries.size()); ++idx) {
      direct_map[entries[idx].cap_node->getId() - min_id] = idx;
    }
  } else {
    sparse_map.reserve(entries.size() * 2);
    for (int idx = 0; idx < static_cast<int>(entries.size()); ++idx) {
      sparse_map[entries[idx].cap_node->getId()] = idx;
    }
  }

  auto lookup_entry = [&](const uint32_t cn_id) -> int {
    if (use_direct_map) {
      if (cn_id < min_id || cn_id > max_id) {
        return -1;
      }
      return direct_map[cn_id - min_id];
    }
    auto it = sparse_map.find(cn_id);
    return it == sparse_map.end() ? -1 : it->second;
  };

  uint32_t res_id = 1;
  for (odb::dbRSeg* rc : db_net->getRSegs()) {
    const int src_idx = lookup_entry(rc->getSourceNode());
    const int tgt_idx = lookup_entry(rc->getTargetNode());

    if (!preserve_cap_values) {
      const double seg_cap_ff = rc->getGroundCapacitance(ext_corner);
      if (src_idx >= 0) {
        entries[src_idx].ground_cap_ff += seg_cap_ff * 0.5;
      }
      if (tgt_idx >= 0) {
        entries[tgt_idx].ground_cap_ff += seg_cap_ff * 0.5;
      }
    }

    if (src_idx >= 0 && tgt_idx >= 0) {
      const float res = static_cast<float>(rc->getResistance(ext_corner));
      parasitics->makeResistor(parasitic,
                               res_id++,
                               res,
                               entries[src_idx].sta_node,
                               entries[tgt_idx].sta_node);
    }
  }

  for (const CapNodeEntry& entry : entries) {
    if (entry.ground_cap_ff != 0.0) {
      parasitics->incrCap(entry.sta_node,
                          static_cast<float>(entry.ground_cap_ff * kFfToFarad));
    }
  }

  uint32_t cc_id = 1;
  for (const CapNodeEntry& entry : entries) {
    for (odb::dbCCSeg* cc : entry.cap_node->getCCSegs()) {
      odb::dbCapNode* src_cn = cc->getSourceCapNode();
      odb::dbCapNode* tgt_cn = cc->getTargetCapNode();
      if (src_cn == nullptr || tgt_cn == nullptr
          || src_cn->getNet() == tgt_cn->getNet()) {
        continue;
      }
      const double cc_ff = cc->getCapacitance(ext_corner);
      if (cc_ff <= 0.0) {
        continue;
      }
      const float cc_farad = static_cast<float>(cc_ff * kFfToFarad);
      if (!keep_coupling_caps) {
        parasitics->incrCap(entry.sta_node, cc_farad * coupling_cap_factor);
      } else {
        odb::dbCapNode* other_cn = (src_cn == entry.cap_node) ? tgt_cn : src_cn;
        sta::ParasiticNode* other_node = nullptr;
        if (other_cn->isBTerm()) {
          odb::dbBTerm* bterm = other_cn->getBTerm(block_);
          if (bterm != nullptr) {
            const sta::Pin* pin = db_network_->dbToSta(bterm);
            if (pin != nullptr) {
              other_node
                  = parasitics->ensureParasiticNode(parasitic, pin, network_);
            }
          }
        } else if (other_cn->isITerm()) {
          odb::dbITerm* iterm = other_cn->getITerm(block_);
          if (iterm != nullptr && !iterm->getInst()->getMaster()->isMarked()) {
            const sta::Pin* pin = db_network_->dbToSta(iterm);
            if (pin != nullptr) {
              other_node
                  = parasitics->ensureParasiticNode(parasitic, pin, network_);
            }
          }
        } else if (other_cn->isInternal()) {
          const sta::Net* other_sta_net
              = db_network_->dbToSta(other_cn->getNet());
          if (other_sta_net != nullptr) {
            other_node = parasitics->ensureParasiticNode(
                parasitic, other_sta_net, other_cn->getNode(), network_);
          }
        }
        if (other_node != nullptr) {
          parasitics->makeCapacitor(
              parasitic, cc_id++, cc_farad, entry.sta_node, other_node);
        }
      }
    }
  }

  if (spef_writer != nullptr) {
    spef_writer->writeNet(scene, sta_net, parasitic, parasitics);
  }

  if (reduce && arc_delay_calc->reduceSupported()) {
    arc_delay_calc->reduceParasitic(
        parasitic, sta_net, scene, sta::MinMaxAll::all());
    parasitics->deleteParasiticNetwork(sta_net);
  }
}

void EstimateParasitics::estimateDetailedRouteRC(
    sta::SpefWriter* spef_writer,
    const bool keep_coupling_caps,
    const float coupling_cap_factor,
    const bool reduce)
{
  initBlock();
  int cnt_net = 0;
  int cnt_rseg = 0;
  int cnt_capn = 0;
  int cnt_cc = 0;
  block_->getExtCount(cnt_net, cnt_rseg, cnt_capn, cnt_cc);
  if (cnt_rseg == 0 || cnt_capn == 0) {
    logger_->error(EST,
                   168,
                   "No extracted parasitics found in database. Run "
                   "extract_parasitics first.");
  }

  const bool preserve_cap_values = block_->getExtControl()->_foreign;
  const int odb_corner_cnt = std::max(1, block_->getCornerCount());

  sta_->deleteParasitics();
  std::vector<int> scene_ext_corners;
  scene_ext_corners.reserve(scenes_.size());
  for (Scene* scene : scenes_) {
    Parasitics* parasitics = sta_->makeConcreteParasitics(scene->name(), "");
    parasitics->setCouplingCapFactor(coupling_cap_factor);
    scene->setParasitics(parasitics, sta::MinMaxAll::minMax());

    int ext_corner = 0;
    if (odb_corner_cnt > 1) {
      const int named_corner = block_->getExtCornerIndex(scene->name().c_str());
      if (named_corner >= 0 && named_corner < odb_corner_cnt) {
        ext_corner = named_corner;
      } else {
        ext_corner
            = std::min(static_cast<int>(scene->index()), odb_corner_cnt - 1);
      }
    }
    scene_ext_corners.push_back(ext_corner);
  }

  std::vector<std::pair<odb::dbNet*, const sta::Net*>> work;
  auto db_nets = block_->getNets();
  work.reserve(db_nets.size());
  for (odb::dbNet* db_net : db_nets) {
    if (db_net->getSigType().isSupply()) {
      continue;
    }
    if (db_net->getCapNodes().empty()) {
      continue;
    }
    const sta::Net* sta_net = db_network_->dbToSta(db_net);
    if (sta_net == nullptr) {
      continue;
    }
    // Populate driver pin cache serially before OpenMP threads run.
    (void) network_->drivers(sta_net);
    work.emplace_back(db_net, sta_net);
  }

  const int num_scenes = static_cast<int>(scenes_.size());
  const int num_nets = static_cast<int>(work.size());
  if (num_nets == 0) {
    sta_->delaysInvalid();
    parasitics_src_ = ParasiticsSrc::kDetailedRouting;
    parasitics_invalid_.clear();
    observer_estimated_nets_.clear();
    return;
  }

  // Pre-create all parasitic network and driver slots serially so worker
  // threads only mutate disjoint per-net / per-driver ConcreteParasitics
  // entries without lock contention.
  ensureParasiticsForThreads();
  std::vector<std::vector<sta::Parasitic*>> scene_parasitics(
      num_scenes, std::vector<sta::Parasitic*>(num_nets, nullptr));
  for (int s = 0; s < num_scenes; ++s) {
    Parasitics* parasitics = scenes_[s]->parasitics(max_);
    for (int i = 0; i < num_nets; ++i) {
      scene_parasitics[s][i] = parasitics->makeParasiticNetwork(
          work[i].second, /*includes_pin_caps=*/false);
    }
  }

  const int threads
      = (spef_writer != nullptr)
            ? 1
            : std::min(static_cast<int>(sta_->threadCount()), num_nets);
  if (threads <= 1) {
    for (int s = 0; s < num_scenes; ++s) {
      Scene* scene = scenes_[s];
      Parasitics* parasitics = scene->parasitics(max_);
      const int ext_corner = scene_ext_corners[s];
      for (int i = 0; i < num_nets; ++i) {
        loadOdbNetParasitics(work[i].first,
                             work[i].second,
                             scene,
                             ext_corner,
                             parasitics,
                             scene_parasitics[s][i],
                             arc_delay_calc_,
                             spef_writer,
                             preserve_cap_values,
                             keep_coupling_caps,
                             coupling_cap_factor,
                             reduce);
      }
    }
  } else {
    std::vector<std::unique_ptr<sta::ArcDelayCalc>> calcs;
    calcs.reserve(threads);
    for (int t = 0; t < threads; ++t) {
      calcs.emplace_back(sta_->arcDelayCalc()->copy());
    }
    for (int s = 0; s < num_scenes; ++s) {
      Scene* scene = scenes_[s];
      Parasitics* parasitics = scene->parasitics(max_);
      const int ext_corner = scene_ext_corners[s];
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
      for (int i = 0; i < num_nets; ++i) {
        loadOdbNetParasitics(work[i].first,
                             work[i].second,
                             scene,
                             ext_corner,
                             parasitics,
                             scene_parasitics[s][i],
                             calcs[omp_get_thread_num()].get(),
                             nullptr,
                             preserve_cap_values,
                             keep_coupling_caps,
                             coupling_cap_factor,
                             reduce);
      }
    }
  }

  sta_->delaysInvalid();
  parasitics_src_ = ParasiticsSrc::kDetailedRouting;
  parasitics_invalid_.clear();
  observer_estimated_nets_.clear();
}

////////////////////////////////////////////////////////////////

void EstimateParasitics::estimateWireParasitics(sta::SpefWriter* spef_writer)
{
  initBlock();
  if (!resolveWireRC(&WireRC::signal_cap).empty()) {
    for (auto mode : sta_->modes()) {
      sta_->ensureClkNetwork(mode);
    }
    // Make separate parasitics for each corner
    sta_->deleteParasitics();
    for (Scene* scene : scenes_) {
      Parasitics* parasitics = sta_->makeConcreteParasitics(scene->name(), "");
      scene->setParasitics(parasitics, sta::MinMaxAll::minMax());
    }

    sta::LibertyLibrary* default_lib = network_->defaultLibertyLibrary();
    // Call clearNetDrvrPinMap only without full blown ConcreteNetwork::clear()
    // This is because netlist changes may invalidate cached net driver pin data
    network_->sta::Network::clear();
    network_->setDefaultLibertyLibrary(default_lib);

    // Hierarchy flow change
    // go through all nets, not just the ones in the instance
    // Get the net set from the block
    // old code:
    // NetIterator* net_iter = network_->netIterator(network_->topInstance());
    // Note that in hierarchy mode, this will not present all the nets,
    // which is intent here. So get all flat nets from block
    //

    sortClkAndSignalLayers();

    // Network::drivers fills a cache and the first isConstant per mode
    // propagates constants: do both before the threads.
    std::vector<std::pair<const sta::Pin*, const sta::Net*>> work;
    for (odb::dbNet* db_net : block_->getNets()) {
      const sta::Net* net = db_network_->dbToSta(db_net);
      PinSet* drivers = network_->drivers(net);
      if (drivers && !drivers->empty()) {
        work.emplace_back(*drivers->begin(), net);
      }
    }
    if (!work.empty()) {
      (void) isSkipPin(work.front().first);
    }
    // SPEF and the debug reports are written per net, in net order.
    const int threads
        = spef_writer || logger_->debugCheck(EST, "estimate_parasitics", 1)
                  || logger_->debugCheck(EST, "steiner", 1)
              ? 1
              : sta_->threadCount();
    stt_builder_->prepareForThreads();
    std::vector<std::unique_ptr<sta::ArcDelayCalc>> calcs;
    calcs.reserve(threads);
    for (int i = 0; i < threads; ++i) {
      calcs.emplace_back(arc_delay_calc_->copy());
    }
    ensureParasiticsForThreads();
#pragma omp parallel for num_threads(threads) \
    schedule(dynamic, 64) if (threads > 1)
    for (int i = 0; i < static_cast<int>(work.size()); ++i) {
      auto [drvr_pin, net] = work[i];
      estimateWireParasitic(
          drvr_pin, net, spef_writer, calcs[omp_get_thread_num()].get());
    }
    parasitics_src_ = ParasiticsSrc::kPlacement;
    parasitics_invalid_.clear();
    observer_estimated_nets_.clear();
  }
}

void EstimateParasitics::estimateWireParasitic(const sta::Net* net,
                                               sta::SpefWriter* spef_writer)
{
  PinSet* drivers = network_->drivers(net);
  if (drivers && !drivers->empty()) {
    const Pin* drvr_pin = *drivers->begin();
    estimateWireParasitic(drvr_pin, net, spef_writer);
  }
}

void EstimateParasitics::estimateWireParasitic(
    const sta::Pin* drvr_pin,
    const sta::Net* net,
    sta::SpefWriter* spef_writer,
    sta::ArcDelayCalc* arc_delay_calc)
{
  if (arc_delay_calc == nullptr) {
    arc_delay_calc = arc_delay_calc_;
  }
  if (!network_->isPower(net) && !network_->isGround(net)
      && !db_network_->staToDb(net)->isSpecial()) {
    if (isPadNet(net)) {
      // When an input port drives a pad instance with huge input
      // cap the elmore delay is gigantic. Annotate with zero
      // wire capacitance to prevent wireload model parasitics from being used.
      makePadParasitic(net, spef_writer, arc_delay_calc);
    } else {
      estimateWireParasiticSteiner(drvr_pin, net, spef_writer, arc_delay_calc);
    }
  }
}

void EstimateParasitics::makeWireParasitic(sta::Net* net,
                                           sta::Pin* drvr_pin,
                                           sta::Pin* load_pin,
                                           double wire_length,  // meters
                                           const Scene* corner)
{
  sta::Parasitics* parasitics = corner->parasitics(max_);
  sta::Parasitic* parasitic = parasitics->makeParasiticNetwork(net, false);
  sta::ParasiticNode* n1
      = parasitics->ensureParasiticNode(parasitic, drvr_pin, network_);
  sta::ParasiticNode* n2
      = parasitics->ensureParasiticNode(parasitic, load_pin, network_);
  double wire_cap = wire_length * wireSignalCapacitance(corner);
  double wire_res = wire_length * wireSignalResistance(corner);

  // Reduce resistance if the net has NDR with increased width
  odb::dbTechNonDefaultRule* ndr
      = db_network_->staToDb(net)->getNonDefaultRule();
  if (ndr) {
    std::vector<odb::dbTechLayerRule*> layer_rules;
    ndr->getLayerRules(layer_rules);
    float ndr_ratio = (float) layer_rules.at(0)->getWidth()
                      / layer_rules.at(0)->getLayer()->getWidth();
    wire_res /= ndr_ratio;
  }

  parasitics->incrCap(n1, wire_cap / 2.0);
  parasitics->makeResistor(parasitic, 1, wire_res, n1, n2);
  parasitics->incrCap(n2, wire_cap / 2.0);
}

bool EstimateParasitics::isPadNet(const sta::Net* net) const
{
  const sta::Pin *pin1, *pin2;
  net2Pins(net, pin1, pin2);
  return pin1 && pin2
         && ((network_->isTopLevelPort(pin1) && isPadPin(pin2))
             || (network_->isTopLevelPort(pin2) && isPadPin(pin1)));
}

void EstimateParasitics::makePadParasitic(const sta::Net* net,
                                          sta::SpefWriter* spef_writer,
                                          sta::ArcDelayCalc* arc_delay_calc)
{
  const sta::Pin *pin1, *pin2;
  net2Pins(net, pin1, pin2);
  for (sta::Scene* corner : sta_->scenes()) {
    sta::Parasitics* parasitics = corner->parasitics(max_);
    sta::Parasitic* parasitic = parasitics->makeParasiticNetwork(net, false);
    sta::ParasiticNode* n1
        = parasitics->ensureParasiticNode(parasitic, pin1, network_);
    sta::ParasiticNode* n2
        = parasitics->ensureParasiticNode(parasitic, pin2, network_);

    // Use a small resistor to keep the connectivity intact.
    parasitics->makeResistor(parasitic, 1, .001, n1, n2);
    if (spef_writer) {
      spef_writer->writeNet(corner, net, parasitic, parasitics);
    }

    if (arc_delay_calc->reduceSupported()) {
      arc_delay_calc->reduceParasitic(
          parasitic, net, corner, sta::MinMaxAll::all());
      parasitics->deleteParasiticNetwork(net);
    }
  }
}

void EstimateParasitics::estimateWireParasiticSteiner(
    const sta::Pin* drvr_pin,
    const sta::Net* net,
    sta::SpefWriter* spef_writer,
    sta::ArcDelayCalc* arc_delay_calc)
{
  if (isSkipPin(drvr_pin)) {
    return;
  }
  SteinerTree* tree = makeSteinerTree(drvr_pin);
  if (tree) {
    debugPrint(logger_,
               EST,
               "estimate_parasitics",
               1,
               "estimate wire {}",
               sdc_network_->pathName(net));
    for (sta::Scene* corner : sta_->scenes()) {
      if (hasIdealClocks(corner->mode())
          && sta_->isIdealClock(drvr_pin, corner->mode())) {
        continue;
      }
      std::set<const Pin*> connected_pins;
      Parasitics* parasitics = corner->parasitics(max_);
      Parasitic* parasitic = parasitics->makeParasiticNetwork(net, false);
      bool is_clk = global_router_->isNonLeafClock(db_network_->staToDb(net));
      double wire_cap = 0.0;
      double wire_res = 0.0;
      const int branch_count = tree->branchCount();
      int max_node_index = tree->getMaxIndex();
      size_t resistor_id = 1;
      const double h_cap = is_clk ? wireClkHCapacitance(corner)
                                  : wireSignalHCapacitance(corner);
      const double v_cap = is_clk ? wireClkVCapacitance(corner)
                                  : wireSignalVCapacitance(corner);
      const double h_res = is_clk ? wireClkHResistance(corner)
                                  : wireSignalHResistance(corner);
      const double v_res = is_clk ? wireClkVResistance(corner)
                                  : wireSignalVResistance(corner);
      const double zero_cap = is_clk ? wireClkCapacitance(corner)
                                     : wireSignalCapacitance(corner);
      const double zero_res = is_clk ? wireClkResistance(corner)
                                     : wireSignalResistance(corner);
      float ndr_ratio = 1.0f;
      if (odb::dbTechNonDefaultRule* ndr
          = db_network_->staToDb(net)->getNonDefaultRule()) {
        std::vector<odb::dbTechLayerRule*> layer_rules;
        ndr->getLayerRules(layer_rules);
        ndr_ratio = (float) layer_rules.at(0)->getWidth()
                    / layer_rules.at(0)->getLayer()->getWidth();
      }
      const auto& layers = resolveWireRC(is_clk ? &WireRC::clk_layers
                                                : &WireRC::signal_layers);
      odb::dbTechLayer* tree_layer = layers.empty() ? nullptr : layers[0];
      const double avg_cut_res
          = (tree_layer != nullptr && !layer_res_.empty())
                ? 0.0
                : std::max(computeAverageCutResistance(corner), 1.0e-3);

      auto connect_pins = [&](sta::ParasiticNode* node, SteinerPt pt) {
        const sta::PinSeq* pins = tree->pins(pt);
        if (!pins) {
          return;
        }
        for (const sta::Pin* pin : *pins) {
          sta::ParasiticNode* pin_node
              = parasitics->ensureParasiticNode(parasitic, pin, network_);
          if (connected_pins.insert(pin).second) {
            if (tree_layer != nullptr && !layer_res_.empty()) {
              odb::dbTechLayer* pin_layer = getPinLayer(pin);
              insertViaResistances(pin_layer,
                                   tree_layer,
                                   parasitics,
                                   parasitic,
                                   pin_node,
                                   node,
                                   resistor_id,
                                   corner,
                                   net,
                                   max_node_index);
            } else {
              parasitics->makeResistor(
                  parasitic, resistor_id++, avg_cut_res, node, pin_node);
            }
          }
        }
      };

      for (int i = 0; i < branch_count; i++) {
        odb::Point pt1, pt2;
        SteinerPt steiner_pt1, steiner_pt2;
        int wire_length_dbu;
        tree->branch(i, pt1, steiner_pt1, pt2, steiner_pt2, wire_length_dbu);
        if (wire_length_dbu) {
          const double inv_len = 1.0 / static_cast<double>(wire_length_dbu);
          const double dx = std::abs(pt1.x() - pt2.x()) * inv_len;
          const double dy = std::abs(pt1.y() - pt2.y()) * inv_len;
          wire_cap = dx * h_cap + dy * v_cap;
          wire_res = dx * h_res + dy * v_res;
        } else {
          wire_cap = zero_cap;
          wire_res = zero_res;
        }
        sta::ParasiticNode* n1 = parasitics->ensureParasiticNode(
            parasitic, net, steiner_pt1, network_);
        sta::ParasiticNode* n2 = parasitics->ensureParasiticNode(
            parasitic, net, steiner_pt2, network_);
        if (wire_length_dbu == 0) {
          // Use a small resistor to keep the connectivity intact.
          parasitics->makeResistor(parasitic, resistor_id++, 1.0e-3, n1, n2);
        } else {
          double length = dbuToMeters(wire_length_dbu);
          double cap = length * wire_cap;
          double res = length * wire_res / ndr_ratio;

          // Make pi model for the wire.
          debugPrint(logger_,
                     EST,
                     "estimate_parasitics",
                     2,
                     " pi {} l={} c2={} rpi={} c1={} {}",
                     parasitics->name(n1),
                     units_->distanceUnit()->asString(length),
                     units_->capacitanceUnit()->asString(cap / 2.0),
                     units_->resistanceUnit()->asString(res),
                     units_->capacitanceUnit()->asString(cap / 2.0),
                     parasitics->name(n2));
          parasitics->incrCap(n1, cap / 2.0);
          parasitics->makeResistor(parasitic, resistor_id++, res, n1, n2);
          parasitics->incrCap(n2, cap / 2.0);
        }
        connect_pins(n1, steiner_pt1);
        connect_pins(n2, steiner_pt2);
      }
      if (spef_writer) {
        spef_writer->writeNet(corner, net, parasitic, parasitics);
      }

      if (arc_delay_calc->reduceSupported()) {
        arc_delay_calc->reduceParasitic(
            parasitic, net, corner, sta::MinMaxAll::all());
        parasitics->deleteParasiticNetwork(net);
      }
    }
    delete tree;
  }
}

odb::dbTechLayer* EstimateParasitics::getPinLayer(const sta::Pin* pin)
{
  odb::dbITerm* iterm;
  odb::dbBTerm* bterm;
  odb::dbModITerm* moditerm;
  db_network_->staToDb(pin, iterm, bterm, moditerm);

  odb::dbTechLayer* pin_layer = nullptr;
  odb::dbShape pin_shape;
  if (iterm) {
    int min_layer_idx = std::numeric_limits<int>::max();
    for (odb::dbMPin* mpin : iterm->getMTerm()->getMPins()) {
      for (odb::dbBox* box : mpin->getGeometry()) {
        odb::dbTechLayer* layer = box->getTechLayer();
        if (layer->getType() == odb::dbTechLayerType::ROUTING
            && layer->getRoutingLevel() < min_layer_idx) {
          min_layer_idx = layer->getRoutingLevel();
          pin_layer = layer;
        }
      }
    }
  } else if (bterm && bterm->getFirstPin(pin_shape)) {
    pin_layer = pin_shape.getTechLayer();
  } else {
    logger_->error(EST,
                   164,
                   "sta::Pin {} has no placed iterm or bterm.",
                   network_->pathName(pin));
  }

  return pin_layer;
}

double EstimateParasitics::computeAverageCutResistance(sta::Scene* scene)
{
  if (layer_res_.empty()) {
    return 0.0;
  }

  double total_resistance = 0.0;
  int count = 0;

  odb::dbTech* tech = block_->getTech();
  int min_layer = block_->getMinRoutingLayer();
  int max_layer = block_->getMaxRoutingLayer();

  if (max_layer < 0) {
    // Fall back to roughly the middle of the frontside routing stack.
    // Halving the total routing-layer count picks the wrong stack when
    // backside layers (BPR, BM*, BRDL) push the midpoint below the
    // frontside boundary; counting only frontside levels keeps the
    // heuristic on the side that hosts the signal routes whose cut
    // resistance this function averages.
    const int total_levels = tech->getRoutingLayerCount();
    odb::dbTechLayer* first_front = tech->firstFrontsideRoutingLayer();
    if (first_front != nullptr) {
      const int first_level = first_front->getRoutingLevel();
      const int frontside_count = total_levels - first_level + 1;
      max_layer = first_level - 1 + frontside_count / 2;
    } else {
      max_layer = total_levels / 2;
    }
  }

  const int min_number = tech->findRoutingLayer(min_layer)->getNumber();
  const int max_number = tech->findRoutingLayer(max_layer)->getNumber();

  for (odb::dbTechLayer* layer : tech->getLayers()) {
    const int number = layer->getNumber();
    if (number >= min_number && number <= max_number
        && layer->getType() == odb::dbTechLayerType::CUT) {
      double res, cap;
      layerRC(layer, scene, res, cap);
      total_resistance += res;
      count++;
    }
  }

  return count > 0 ? total_resistance / count : 0.0;
}

void EstimateParasitics::parasiticNodeConnectPins(
    sta::Parasitics* parasitics,
    sta::Parasitic* parasitic,
    sta::ParasiticNode* node,
    SteinerTree* tree,
    SteinerPt pt,
    size_t& resistor_id,
    sta::Scene* corner,
    std::set<const Pin*>& connected_pins,
    const sta::Net* net,
    int& max_node_index,
    const bool is_clk)
{
  const sta::PinSeq* pins = tree->pins(pt);
  if (pins) {
    const auto& layers
        = resolveWireRC(is_clk ? &WireRC::clk_layers : &WireRC::signal_layers);
    odb::dbTechLayer* tree_layer = layers.empty() ? nullptr : layers[0];

    for (const sta::Pin* pin : *pins) {
      sta::ParasiticNode* pin_node
          = parasitics->ensureParasiticNode(parasitic, pin, network_);
      if (connected_pins.find(pin) == connected_pins.end()) {
        if (tree_layer != nullptr && !layer_res_.empty()) {
          odb::dbTechLayer* pin_layer = getPinLayer(pin);
          insertViaResistances(pin_layer,
                               tree_layer,
                               parasitics,
                               parasitic,
                               pin_node,
                               node,
                               resistor_id,
                               corner,
                               net,
                               max_node_index);
        } else {
          double cut_res
              = std::max(computeAverageCutResistance(corner), 1.0e-3);
          parasitics->makeResistor(
              parasitic, resistor_id++, cut_res, node, pin_node);
        }
        connected_pins.insert(pin);
      }
    }
  }
}

void EstimateParasitics::insertViaResistances(odb::dbTechLayer* pin_layer,
                                              odb::dbTechLayer* tree_layer,
                                              sta::Parasitics* parasitics,
                                              sta::Parasitic* parasitic,
                                              sta::ParasiticNode* pin_node,
                                              sta::ParasiticNode* node,
                                              size_t& resistor_id,
                                              sta::Scene* corner,
                                              const sta::Net* net,
                                              int& max_node_index)
{
  sta::ParasiticNode* prev_node = nullptr;

  odb::dbTech* tech = pin_layer->getTech();
  const int pin_layer_idx = pin_layer->getNumber();
  const int tree_layer_idx = tree_layer->getNumber();
  if (std::abs(pin_layer_idx - tree_layer->getNumber()) == 2) {
    // Directly connect pin node and tree node if they are one cut layer apart
    const int cut_layer_idx = pin_layer_idx < tree_layer_idx
                                  ? pin_layer_idx + 1
                                  : pin_layer_idx - 1;
    double res = 0.0;
    double cap = 0.0;
    if (odb::dbTechLayer* cut_layer = tech->findLayer(cut_layer_idx)) {
      layerRC(cut_layer, corner, res, cap);
    }
    const double cut_res = std::max(res, 1.0e-3);
    parasitics->makeResistor(parasitic, resistor_id++, cut_res, pin_node, node);
  } else if (pin_layer_idx == tree_layer_idx) {
    // Add a small resistor between the pin node and tree node to keep
    // connectivity
    parasitics->makeResistor(parasitic, resistor_id++, 1.0e-3, pin_node, node);
  } else {
    const auto [start_idx, end_idx]
        = std::minmax(pin_layer_idx, tree_layer_idx);
    const bool pin_is_below = (pin_layer_idx < tree_layer_idx);

    for (int layer_idx = start_idx; layer_idx < end_idx; layer_idx++) {
      odb::dbTechLayer* cut_layer = tech->findLayer(layer_idx);
      if (cut_layer->getType() != odb::dbTechLayerType::CUT) {
        continue;
      }
      double res, cap;
      layerRC(cut_layer, corner, res, cap);
      const double cut_res = std::max(res, 1.0e-3);

      // Resolve from/to endpoints first, so we only allocate a new mid_node
      // when this iteration actually needs one. On the terminal iteration the
      // resistor connects directly to the pin or tree anchor; pre-allocating
      // a mid_node here would create a floating ParasiticNode (singular row
      // in the conductance matrix for Prima/CCS).
      sta::ParasiticNode* from_node = prev_node;
      sta::ParasiticNode* to_node = nullptr;
      bool need_new_mid = true;
      if (pin_is_below) {
        if (layer_idx - 1 == pin_layer_idx) {
          from_node = pin_node;
        }
        if (layer_idx + 1 == tree_layer_idx) {
          to_node = node;
          need_new_mid = false;
        }
      } else {
        if (layer_idx - 1 == tree_layer_idx) {
          from_node = node;
        }
        if (layer_idx + 1 == pin_layer_idx) {
          to_node = pin_node;
          need_new_mid = false;
        }
      }

      sta::ParasiticNode* mid_node = nullptr;
      if (need_new_mid) {
        mid_node = parasitics->ensureParasiticNode(
            parasitic, net, ++max_node_index, network_);
        to_node = mid_node;
      }

      parasitics->makeResistor(
          parasitic, resistor_id++, cut_res, from_node, to_node);

      // On the terminal iteration mid_node is nullptr and prev_node is unused
      // by the next iteration (there is none); on every other iteration we
      // chain through the freshly allocated mid_node.
      prev_node = mid_node;
    }
  }
}

void EstimateParasitics::net2Pins(const sta::Net* net,
                                  const sta::Pin*& pin1,
                                  const sta::Pin*& pin2) const
{
  pin1 = nullptr;
  pin2 = nullptr;

  NetConnectedPinIterator* pin_iter = network_->connectedPinIterator(net);
  if (pin_iter->hasNext()) {
    pin1 = pin_iter->next();
  }
  if (pin_iter->hasNext()) {
    pin2 = pin_iter->next();
  }
  delete pin_iter;
}

bool EstimateParasitics::isPadPin(const sta::Pin* pin) const
{
  sta::Instance* inst = network_->instance(pin);
  return inst && !network_->isTopInstance(inst) && isPad(inst);
}

bool EstimateParasitics::isPad(const sta::Instance* inst) const
{
  dbInst* db_inst;
  dbModInst* mod_inst;
  db_network_->staToDb(inst, db_inst, mod_inst);
  if (mod_inst) {
    return false;
  }
  const auto type = db_inst->getMaster()->getType().getValue();
  // Use switch so if new types are added we get a compiler warning.
  switch (type) {
    case dbMasterType::CORE:
    case dbMasterType::CORE_ANTENNACELL:
    case dbMasterType::CORE_FEEDTHRU:
    case dbMasterType::CORE_TIEHIGH:
    case dbMasterType::CORE_TIELOW:
    case dbMasterType::CORE_WELLTAP:
    case dbMasterType::ENDCAP:
    case dbMasterType::ENDCAP_PRE:
    case dbMasterType::ENDCAP_POST:
    case dbMasterType::CORE_SPACER:
    case dbMasterType::BLOCK:
    case dbMasterType::BLOCK_BLACKBOX:
    case dbMasterType::BLOCK_SOFT:
    case dbMasterType::ENDCAP_TOPLEFT:
    case dbMasterType::ENDCAP_TOPRIGHT:
    case dbMasterType::ENDCAP_BOTTOMLEFT:
    case dbMasterType::ENDCAP_BOTTOMRIGHT:
    case dbMasterType::ENDCAP_LEF58_BOTTOMEDGE:
    case dbMasterType::ENDCAP_LEF58_TOPEDGE:
    case dbMasterType::ENDCAP_LEF58_RIGHTEDGE:
    case dbMasterType::ENDCAP_LEF58_LEFTEDGE:
    case dbMasterType::ENDCAP_LEF58_RIGHTBOTTOMEDGE:
    case dbMasterType::ENDCAP_LEF58_LEFTBOTTOMEDGE:
    case dbMasterType::ENDCAP_LEF58_RIGHTTOPEDGE:
    case dbMasterType::ENDCAP_LEF58_LEFTTOPEDGE:
    case dbMasterType::ENDCAP_LEF58_RIGHTBOTTOMCORNER:
    case dbMasterType::ENDCAP_LEF58_LEFTBOTTOMCORNER:
    case dbMasterType::ENDCAP_LEF58_RIGHTTOPCORNER:
    case dbMasterType::ENDCAP_LEF58_LEFTTOPCORNER:
    case dbMasterType::COVER:
    case dbMasterType::RING:
      return false;
    case dbMasterType::COVER_BUMP:
    case dbMasterType::PAD:
    case dbMasterType::PAD_AREAIO:
    case dbMasterType::PAD_INPUT:
    case dbMasterType::PAD_OUTPUT:
    case dbMasterType::PAD_INOUT:
    case dbMasterType::PAD_POWER:
    case dbMasterType::PAD_SPACER:
      return true;
  }
  // gcc warniing
  return false;
}

bool EstimateParasitics::isSkipPin(const sta::Pin* pin) const
{
  // A pin can be skipped when its parasitics never affect timing in any mode.
  // The clock reason spans modes: a pin is an ideal clock if it is a clock in
  // at least one mode and ideal in every mode where it is a clock (non-clock
  // modes are ignored, e.g. a scan clock absent from function mode). The
  // remaining reasons are combined per mode: a pin is skippable when it is
  // timing-irrelevant in every mode, even if the reason differs across modes
  // (e.g. constant in one mode and disabled in another).
  bool is_clock = false;
  bool ideal_clock = true;
  bool irrelevant_in_all_modes = true;
  // With no ideal clock in any mode, no pin is an ideal clock. Asking
  // whether the pin is a clock would then only rebuild the clock network,
  // which repair_clock_nets invalidates with every repeater it inserts.
  const bool ideal_clocks = hasIdealClocks();
  for (sta::Mode* mode : sta_->modes()) {
    // In multi-mode designs, a pin may be an ideal clock only in a subset of
    // modes. Ignore modes where the pin is not a clock at all.
    // e.g., scan clock pin may not be defined as clock in function mode.
    if (ideal_clocks && sta_->isClock(pin, mode)) {
      is_clock = true;
      if (!sta_->isIdealClock(pin, mode)) {
        ideal_clock = false;
      }
    }
    // A constant or disabled pin carries no parasitic-dependent timing in this
    // mode.
    if (!sta_->isConstant(pin, mode)
        && !mode->sdc()->isDisabledConstraint(pin)) {
      irrelevant_in_all_modes = false;
    }
  }

  // An ideal clock pin carries fixed arrivals that do not depend on parasitics.
  if (is_clock && ideal_clock) {
    return true;
  }

  // The pin is constant or disabled in every mode.
  if (irrelevant_in_all_modes) {
    return true;
  }

  return false;
}

bool EstimateParasitics::hasIdealClocks(const sta::Mode* mode) const
{
  // Mirrors ClkNetwork::findClkPins: ideal clock pins start only from leaf
  // pins of non-propagated clocks that are not propagated themselves. A
  // virtual clock has no leaf pins.
  const sta::Sdc* sdc = mode->sdc();
  for (const sta::Clock* clk : sdc->clocks()) {
    if (clk->isPropagated()) {
      continue;
    }
    for (const sta::Pin* pin : clk->leafPins()) {
      if (!sdc->isPropagatedClock(pin)) {
        return true;
      }
    }
  }
  return false;
}

bool EstimateParasitics::hasIdealClocks() const
{
  for (const sta::Mode* mode : sta_->modes()) {
    if (hasIdealClocks(mode)) {
      return true;
    }
  }
  return false;
}

bool EstimateParasitics::isSkipNet(const sta::Net* net) const
{
  odb::dbNet* db_net = db_network_->staToDb(net);
  if (db_net == nullptr) {
    return false;
  }

  PinSet* drivers = network_->drivers(net);
  if (drivers == nullptr || drivers->empty()) {
    return false;
  }

  const Pin* drvr_pin = *drivers->begin();
  return isSkipPin(drvr_pin);
}

void EstimateParasitics::parasiticsInvalid(const sta::Net* net)
{
  odb::dbNet* db_net = db_network_->findFlatDbNet(net);
  if (haveEstimatedParasitics() && db_net) {
    debugPrint(logger_,
               EST,
               "estimate_parasitics",
               2,
               "parasitics invalid {}",
               network_->pathName(net));
    parasitics_invalid_.insert(db_network_->dbToSta(db_net));
  }
}

void EstimateParasitics::parasiticsInvalid(const odb::dbNet* net)
{
  parasiticsInvalid(db_network_->dbToSta(net));
}

void EstimateParasitics::setParasiticsSrc(ParasiticsSrc src)
{
  if (incremental_parasitics_enabled_) {
    logger_->error(EST,
                   108,
                   "cannot change parasitics source while incremental "
                   "parasitics enabled");
  }

  parasitics_src_ = src;
}

void EstimateParasitics::eraseParasitics(const sta::Net* net)
{
  // Deleting a dbNet only disconnects its parasitic network's pin nodes, and
  // sta::Net* is the dbNet pointer, so once odb recycles the slot the next net
  // inherits a driver-less network. Delete it, not just the invalid marker.
  //
  // deleteParasiticNetwork() and not deleteParasitics(): the latter resolves
  // drivers(net), which by now has no driver and would cache an empty entry
  // keyed on a dbNet about to be freed.
  for (Scene* scene : scenes_) {
    for (const sta::MinMax* mm : sta::MinMax::range()) {
      Parasitics* parasitics = scene->parasitics(mm);
      if (parasitics) {
        parasitics->deleteParasiticNetwork(net);
      }
    }
  }
  parasitics_invalid_.erase(net);
  observer_estimated_nets_.erase(net);
}

static void connectedPins(const sta::Net* net,
                          sta::Network* network,
                          sta::dbNetwork* db_network,
                          // Return value.
                          std::vector<PinLoc>& pins);

static void connectedPins(const sta::Net* net,
                          sta::Network* network,
                          sta::dbNetwork* db_network,
                          // Return value.
                          std::vector<PinLoc>& pins)
{
  NetConnectedPinIterator* pin_iter = network->connectedPinIterator(net);
  while (pin_iter->hasNext()) {
    const sta::Pin* pin = pin_iter->next();
    odb::dbITerm* iterm;
    odb::dbBTerm* bterm;
    odb::dbModITerm* moditerm;
    db_network->staToDb(pin, iterm, bterm, moditerm);
    //
    // only accumuate the flat pins (in hierarchical mode we may
    // hit moditerms/modbterms).
    //
    if (iterm || bterm) {
      odb::Point loc = db_network->location(pin);
      pins.push_back({pin, loc});
    }
  }
  delete pin_iter;
}

SteinerTree* EstimateParasitics::makeSteinerTree(
    odb::Point drvr_location,
    const std::vector<odb::Point>& sink_locations)
{
  SteinerTree* tree = new SteinerTree(drvr_location, logger_);
  std::vector<PinLoc>& pinlocs = tree->pinlocs();
  for (auto loc : sink_locations) {
    pinlocs.push_back(PinLoc{nullptr, loc});
  }
  // Sort pins by location
  sort(pinlocs.begin(),
       pinlocs.end(),
       [=](const PinLoc& pin1, const PinLoc& pin2) {
         return pin1.loc.getX() < pin2.loc.getX()
                || (pin1.loc.getX() == pin2.loc.getX()
                    && pin1.loc.getY() < pin2.loc.getY());
       });
  int pin_count = pinlocs.size();
  if (pin_count >= 1) {
    // Two separate vectors of coordinates needed by flute.
    std::vector<int> x, y;
    int drvr_idx = pinlocs.size();
    pinlocs.push_back(PinLoc{nullptr, drvr_location});
    for (int i = 0; i < pin_count + 1; i++) {
      const PinLoc& pinloc = pinlocs[i];
      x.push_back(pinloc.loc.x());
      y.push_back(pinloc.loc.y());
    }
    stt::Tree ftree = stt_builder_->makeSteinerTree(x, y, drvr_idx);
    tree->setTree(ftree);
    return tree;
  }
  delete tree;
  return nullptr;
}

// Returns nullptr if net has less than 2 pins or any pin is not placed.
SteinerTree* EstimateParasitics::makeSteinerTree(const sta::Pin* drvr_pin)
{
  sta::Network* sdc_network = network_->sdcNetwork();

  /*
    Handle hierarchy. Make sure all traversal on dbNets.
   */
  odb::dbNet* db_net = db_network_->findFlatDbNet(drvr_pin);
  sta::Net* net = db_network_->dbToSta(db_net);

  debugPrint(
      logger_, EST, "steiner", 1, "sta::Net {}", sdc_network->pathName(net));
  SteinerTree* tree = new SteinerTree(drvr_pin, db_network_, logger_);
  std::vector<PinLoc>& pinlocs = tree->pinlocs();
  // Find all the connected pins
  connectedPins(net, network_, db_network_, pinlocs);
  // Sort pins by location because connectedPins order is not deterministic.
  sort(pinlocs.begin(),
       pinlocs.end(),
       [=](const PinLoc& pin1, const PinLoc& pin2) {
         return pin1.loc.getX() < pin2.loc.getX()
                || (pin1.loc.getX() == pin2.loc.getX()
                    && pin1.loc.getY() < pin2.loc.getY());
       });
  int pin_count = pinlocs.size();
  bool is_placed = true;
  if (pin_count >= 2) {
    std::vector<int> x;  // Two separate vectors of coordinates needed by flute.
    std::vector<int> y;
    int drvr_idx = 0;  // The "driver_pin" or the root of the Steiner tree.
    for (int i = 0; i < pin_count; i++) {
      const PinLoc& pinloc = pinlocs[i];
      if (pinloc.pin == drvr_pin) {
        drvr_idx = i;  // drvr_index is needed by flute.
      }
      x.push_back(pinloc.loc.x());
      y.push_back(pinloc.loc.y());
      debugPrint(logger_,
                 EST,
                 "steiner",
                 3,
                 " {} ({} {})",
                 sdc_network->pathName(pinloc.pin),
                 pinloc.loc.x(),
                 pinloc.loc.y());
      // Track that all our pins are placed.
      is_placed &= db_network_->isPlaced(pinloc.pin);

      // Flute may reorder the input points, so it takes some unravelling
      // to find the mapping back to the original pins. The complication is
      // that multiple pins can occupy the same location.
      tree->locAddPin(pinloc.loc, pinloc.pin);
    }
    if (is_placed) {
      stt::Tree ftree = stt_builder_->makeSteinerTree(db_net, x, y, drvr_idx);

      tree->setTree(ftree);
      tree->createSteinerPtToPinMap();
      return tree;
    }
  }
  delete tree;
  return nullptr;
}

double EstimateParasitics::dbuToMeters(int dist) const
{
  return dist / (dbu_ * 1e+6);
}

void EstimateParasitics::highlightSteiner(const sta::Pin* drvr)
{
  if (steiner_renderer_) {
    est::SteinerTree* tree = nullptr;
    if (drvr) {
      tree = makeSteinerTree(drvr);
    }
    steiner_renderer_->highlight(tree);
  }
}

////////////////////////////////////////////////////////////////

IncrementalParasiticsGuard::IncrementalParasiticsGuard(
    est::EstimateParasitics* estimate_parasitics)
    : estimate_parasitics_(estimate_parasitics), need_unregister_(false)
{
  // check to allow reentrancy
  if (!estimate_parasitics_->isIncrementalParasiticsEnabled()) {
    if (!estimate_parasitics_->getBlock()) {
      estimate_parasitics_->initBlock();
    }

    if (estimate_parasitics_->hasParasiticsInvalid()) {
      estimate_parasitics_->getLogger()->error(
          EST, 104, "inconsistent parasitics state");
    }

    switch (estimate_parasitics_->getParasiticsSrc()) {
      case ParasiticsSrc::kPlacement:
        break;
      case ParasiticsSrc::kGlobalRouting:
      case ParasiticsSrc::kDetailedRouting:
        // TODO: add IncrementalDRoute
        estimate_parasitics_->setIncrementalGRT(
            new grt::IncrementalGRoute(estimate_parasitics_->getGlobalRouter(),
                                       estimate_parasitics_->getBlock()));
        // Don't print verbose messages for incremental routing
        estimate_parasitics_->getGlobalRouter()->setVerbose(false);
        break;
      case ParasiticsSrc::kNone:
        break;
    }

    estimate_parasitics_->setIncrementalParasiticsEnabled(true);
    estimate_parasitics_->setDbCbkOwner(estimate_parasitics_->getBlock());
    need_unregister_ = true;
  }
}

void EstimateParasitics::finishIncrementalRoutes()
{
  if (incr_groute_ == nullptr) {
    return;
  }
  for (odb::dbNet* db_net : incr_groute_->updateRoutes(
           /*save_guides=*/true, /*update_pin_access=*/true)) {
    parasiticsInvalid(db_net);
  }
}

void IncrementalParasiticsGuard::update()
{
  estimate_parasitics_->updateParasitics();
}

IncrementalParasiticsGuard::~IncrementalParasiticsGuard()
{
  if (need_unregister_) {
    try {
      estimate_parasitics_->removeDbCbkOwner();
      estimate_parasitics_->finishIncrementalRoutes();
      estimate_parasitics_->updateParasitics();
    } catch (const std::exception& e) {
      // Exceptions must not escape destructors (implicitly noexcept).
      // Log and continue with cleanup.
      estimate_parasitics_->getLogger()->warn(
          EST, 165, "Exception during parasitic update: {}.", e.what());
    } catch (...) {
      estimate_parasitics_->getLogger()->warn(
          EST, 166, "Unknown exception during parasitic update.");
    }

    switch (estimate_parasitics_->getParasiticsSrc()) {
      case ParasiticsSrc::kPlacement:
        break;
      case ParasiticsSrc::kGlobalRouting:
      case ParasiticsSrc::kDetailedRouting:
        // TODO: add IncrementalDRoute
        delete estimate_parasitics_->getIncrementalGRT();
        estimate_parasitics_->setIncrementalGRT(nullptr);
        break;
      case ParasiticsSrc::kNone:
        break;
    }

    estimate_parasitics_->setIncrementalParasiticsEnabled(false);
  }
}


void EstimateParasitics::setCalibratedRcScale(double c_scale, double r_scale)
{
  calibrated_c_scale_ = std::clamp(c_scale, 0.5, 2.5);
  calibrated_r_scale_ = std::clamp(r_scale, 0.5, 2.5);
}

double EstimateParasitics::calibrateParasitics(int corner_idx)
{
  if (block_ == nullptr) {
    return 1.0;
  }
  const auto t0 = std::chrono::steady_clock::now();
  ord::fusion::FusionStore store(block_);
  auto& analysis = store.mutableAnalysis();
  const double dbu_to_m
      = 1.0 / (static_cast<double>(block_->getDbUnitsPerMicron()) * 1e6);

  double unit_cap = wireSignalCapacitance(sta_->cmdScene()) / std::max(1e-6, calibrated_c_scale_);
  if (unit_cap <= 0.0) {
    unit_cap = 1.5e-10;
  }

  for (odb::dbNet* net : block_->getNets()) {
    if (net->isSpecial() || net->getSigType().isSupply()) {
      continue;
    }
    const auto handle = store.findNet(net->getId());
    if (handle.index == 0) {
      continue;
    }
    const uint32_t r = handle.index;
    int xmin = std::numeric_limits<int>::max();
    int xmax = std::numeric_limits<int>::min();
    int ymin = std::numeric_limits<int>::max();
    int ymax = std::numeric_limits<int>::min();
    int pcnt = 0;
    for (odb::dbITerm* it : net->getITerms()) {
      int x = 0, y = 0;
      if (it->getAvgXY(&x, &y)) {
        xmin = std::min(xmin, x); xmax = std::max(xmax, x);
        ymin = std::min(ymin, y); ymax = std::max(ymax, y);
        ++pcnt;
      }
    }
    for (odb::dbBTerm* bt : net->getBTerms()) {
      int x = 0, y = 0;
      if (bt->getFirstPinLocation(x, y)) {
        xmin = std::min(xmin, x); xmax = std::max(xmax, x);
        ymin = std::min(ymin, y); ymax = std::max(ymax, y);
        ++pcnt;
      }
    }
    const double hpwl_dbu
        = (pcnt >= 2) ? (static_cast<double>(xmax - xmin) + static_cast<double>(ymax - ymin)) : 0.0;
    const double hpwl_m = std::max(0.0, hpwl_dbu) * dbu_to_m;
    if (hpwl_m > 0.0) {
      // OpenDB dbNet::getTotalCapacitance returns femtofarads (fF); convert F -> fF.
      analysis.net_total_cap[r] = hpwl_m * unit_cap * 1e15;
      analysis.net_rc_tier[r]
          = static_cast<uint8_t>(ord::fusion::ParasiticTier::kSteiner);
    }
  }

  ParasiticCalibrator cal;
  const uint32_t recorded
      = cal.recordFromBlockExtraction(block_, store, corner_idx, 0);
  double weighted_c_scale = 0.0;
  uint64_t total_samples = 0;
  double max_rel_err = 0.0;
  odb::dbTech* tech = block_->getTech();
  for (uint8_t fb = 0; fb < 5; ++fb) {
    CalibrationKey key{
        tech, corner_idx, 0, fb, ord::fusion::ParasiticTier::kSteiner};
    const CalibrationFactors f = cal.factors(key);
    if (f.sample_count > 0) {
      weighted_c_scale += f.c_scale * static_cast<double>(f.sample_count);
      total_samples += f.sample_count;
      max_rel_err = std::max(max_rel_err, f.last_rel_c_error);
    }
  }
  const double mean_c_scale
      = (total_samples > 0)
            ? (weighted_c_scale / static_cast<double>(total_samples))
            : 1.0;
  const double elapsed_s
      = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count();
  logger_->info(
      utl::EST,
      9206,
      "ParasiticCalibrator: samples={} mean_c_scale={:.4f} max_rel_err={:.3f} "
      "runtime={:.2f}s",
      recorded,
      mean_c_scale,
      max_rel_err,
      elapsed_s);
  return mean_c_scale;
}

}  // namespace est
