// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <utility>
#include <vector>

#include "flow/combinational_mapper_npn.h"

namespace sta {
class FuncExpr;
class LibertyCell;
class LibertyPort;
class Network;
}  // namespace sta

namespace utl {
class Logger;
}  // namespace utl

namespace syn {

class Synthesis;

namespace cm {

static constexpr int kCutMaximum = 6;

// One candidate mapping target for an NPN-equivalence class
struct MapTarget
{
  sta::LibertyCell* cell;
  // The via NPN tells the mapper how to rewire the canonical inputs back to
  // this cell's actual ports.
  NPN via;
};

// Index of the available gates for fast lookup during combinational
// mapping or resynthesis
struct TargetIndex
{
  struct FastEntry
  {
    Truth6 repr = 0;
    uint32_t offset = 0;
    uint32_t count = 0;  // 0 marks an empty slot
  };

  struct FastRange
  {
    uint32_t offset = 0;
    uint32_t count = 0;
    explicit operator bool() const { return count != 0; }
  };

  // The key is (num_inputs, canonical truth table)
  std::map<std::pair<int, Truth6>, std::vector<MapTarget>> classes;
  sta::LibertyCell* inverter = nullptr;
  // The int is the output port index (0 or 1)
  std::pair<sta::LibertyCell*, int> tie_low;
  std::pair<sta::LibertyCell*, int> tie_high;

  // Read-only flat hash lookup tables populated by buildFastLookup().
  std::vector<MapTarget> flat_targets;
  std::array<std::vector<FastEntry>, kCutMaximum + 1> fast_tables;

  void buildFastLookup();

  FastRange findClassRange(int ninputs, Truth6 repr) const
  {
    if (ninputs < 0 || ninputs > kCutMaximum) {
      return {};
    }
    const auto& tbl = fast_tables[ninputs];
    if (tbl.empty()) {
      return {};
    }
    const size_t mask = tbl.size() - 1;
    size_t idx = hashTruth6(repr) & mask;
    while (tbl[idx].count != 0) {
      if (tbl[idx].repr == repr) {
        return {tbl[idx].offset, tbl[idx].count};
      }
      idx = (idx + 1) & mask;
    }
    return {};
  }

  std::span<const MapTarget> targetsAt(const FastRange range) const
  {
    return std::span<const MapTarget>(flat_targets.data() + range.offset,
                                      range.count);
  }

  static size_t hashTruth6(Truth6 x)
  {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return static_cast<size_t>(x);
  }
};

// Build TargetIndex
void buildIndex(sta::Network* network,
                TargetIndex& index,
                utl::Logger* logger,
                const Synthesis& syn);

}  // namespace cm
}  // namespace syn
