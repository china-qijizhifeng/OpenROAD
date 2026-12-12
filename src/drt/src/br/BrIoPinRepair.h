// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <list>
#include <memory>

namespace utl {
class Logger;
}

namespace drt {
class frDesign;
class frMarker;
struct RouterConfiguration;

namespace br {

int repairMarkers(frDesign* design,
                  utl::Logger* logger,
                  RouterConfiguration* cfg,
                  const std::list<std::unique_ptr<frMarker>>& markers);

// Add legal IO metal area patches after FlexDR has fixed the routing.
// The drawn metal must meet area rules without the pin-purpose geometry.
void repairIoPinArea(frDesign* design,
                     utl::Logger* logger,
                     RouterConfiguration* router_cfg);

}  // namespace br
}  // namespace drt
