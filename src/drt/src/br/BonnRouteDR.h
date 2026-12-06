// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// BonnRoute detailed routing on the drt database (Gester et al., TODAES
// 18(2), 2013, Sec. 3-4). Runs after pin access, guide processing and track
// assignment; writes complete net routings as initial routing, which
// FlexDR then cleans up (the paper's BR + external DRC clean-up flow).

#pragma once

#include <functional>
#include <memory>
#include <vector>

#include "br/BrPatchEco.h"
#include "odb/geom.h"

namespace odb {
class dbBlock;
class dbNet;
}  // namespace odb

namespace utl {
class Logger;
}

namespace drt {

class BonnRouteDRImpl;
struct BonnRouteDRParams;
class frDesign;
struct RouterConfiguration;

class BonnRouteDR
{
 public:
  // block: source of the global routing congestion (dbGCellGrid) used by
  // wire spreading; may be nullptr.
  BonnRouteDR(frDesign* design,
              utl::Logger* logger,
              RouterConfiguration* router_cfg,
              const BonnRouteDRParams& params,
              odb::dbBlock* block = nullptr);
  ~BonnRouteDR();
  BonnRouteDR(const BonnRouteDR&) = delete;
  BonnRouteDR& operator=(const BonnRouteDR&) = delete;

  void main();

  // Incremental mode (BrIncremental.cpp, arXiv:2111.06169 Sec. 5.2).
  // True if this routing space belongs to `design` and can be updated.
  bool residentFor(const frDesign* design) const;
  // Builds the routing space from the design and its existing routing
  // (first call without BonnRoute, or incremental_resident 0).
  void buildFromDesign();
  // After main(): turns the routes written by main() into input routing and
  // releases all reservations, so that later incremental calls start from
  // the routing space of the design as written.
  void keepRoutingSpace();
  // Updates the routing space with the design changes, routes the nets
  // that need routing against the existing routing and writes them;
  // `regions` receives the areas FlexDR checks afterwards.
  void routeIncremental(std::vector<odb::Rect>& regions);

  // Opt-in Patch Co-ECO callback invoked when unrouted failing nets remain
  // after serial rip-up in main(). Returning true indicates a legal local
  // placement/orientation fix was committed (e.g. via PatchEcoCoordinator) and
  // triggers a bounded retry on the affected nets.
  using PatchEcoCallback = std::function<bool(const br::PatchEcoRequest&)>;
  void setPatchEcoCallback(PatchEcoCallback cb);

  // Builds a canonical deterministic PatchEcoRequest from a set of failing ODB
  // nets (union bounding box, sorted net IDs, and sorted non-fixed candidate
  // instance IDs).
  static br::PatchEcoRequest buildPatchEcoRequest(
      odb::dbBlock* block,
      const std::vector<odb::dbNet*>& failing_nets,
      br::PatchEcoTrigger trigger = br::PatchEcoTrigger::kDrcStuck);

 private:
  std::unique_ptr<BonnRouteDRImpl> impl_;
};

}  // namespace drt
