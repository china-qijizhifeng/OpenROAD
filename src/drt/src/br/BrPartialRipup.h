// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Component-level partial rip-up graph analysis for BonnRoute (Gester et al.,
// TODAES 18(2), 2013, Sec. 3.4 / 4.4). Given a routed victim net's wires,
// vias, terminals and conflict marks against an aggressor's new shapes,
// removes conflicting elements, eliminates floating or single-terminal islands,
// prunes dead-end stubs and non-essential vias, and returns the surviving
// multi-terminal components and detached singleton terminals.
// No drt dependencies.

#pragma once

#include <cstdint>
#include <span>
#include <vector>

#include "br/BrGeometry.h"

namespace drt::br {

struct PartialWire
{
  int layer = 0;
  Coord x0 = 0;
  Coord y0 = 0;
  Coord x1 = 0;
  Coord y1 = 0;
  bool patch = false;
  bool conflicting = false;
};

struct PartialVia
{
  int layer1 = 0;
  int layer2 = 0;
  Coord x = 0;
  Coord y = 0;
  bool conflicting = false;
};

struct PartialTerm
{
  int layer = 0;
  Coord x = 0;
  Coord y = 0;
  bool valid = false;
};

struct PartialComponent
{
  // Sorted indices into the input terms, wires and vias arrays.
  std::vector<int> terms;
  std::vector<int> wires;
  std::vector<int> vias;
};

struct PartialRipupResult
{
  // Kept flags for the input wires and vias (1 = kept, 0 = removed).
  std::vector<uint8_t> keep_wire;
  std::vector<uint8_t> keep_via;
  // Surviving multi-terminal components (>= 2 terminals), sorted by descending
  // terminal count, tie-breaking by lowest first terminal index.
  std::vector<PartialComponent> components;
  // Terminals not contained in any surviving multi-terminal component.
  std::vector<int> singleton_terms;
  // True when all terminals remain in a single connected component after
  // removing conflicting shapes (no reconnection search is needed).
  bool still_connected = false;
  // True when at least one shape was removed and at least one multi-terminal
  // component survives (partial rip-up is applicable).
  bool usable = false;
};

// Computes the surviving multi-terminal components of a victim net after
// removing elements marked `conflicting` (plus coupled patches/vias, floating
// islands, and dead-end stubs).
PartialRipupResult computePartialRipup(std::span<const PartialWire> wires,
                                       std::span<const PartialVia> vias,
                                       std::span<const PartialTerm> terms);

}  // namespace drt::br
