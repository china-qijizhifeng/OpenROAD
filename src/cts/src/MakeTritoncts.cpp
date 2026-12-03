// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "cts/MakeTritoncts.h"

#include "CtsOptions.h"
#include "cts/TritonCTS.h"
#include "ord/OpenRoad.hh"
#include "tcl.h"
#include "utl/decode.h"

extern "C" {
extern int Cts_Init(Tcl_Interp* interp);
}

namespace cts {

extern const char* cts_tcl_inits[];

void initTritonCts(Tcl_Interp* tcl_interp)
{
  // Define swig TCL commands.
  Cts_Init(tcl_interp);
  utl::evalTclInit(tcl_interp, cts::cts_tcl_inits);
  if (auto* openroad = ord::OpenRoad::openRoad()) {
    if (auto* cts = openroad->getTritonCts()) {
      cts->getParms()->setThreadCountProvider(
          []() { return ord::OpenRoad::openRoad()->getThreadCount(); });
    }
  }
}

}  // namespace cts
