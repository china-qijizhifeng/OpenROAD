// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

namespace drt::br {

// Each choice represents a complete repair: the root AND all rerouted
// neighbors. At most one choice per root. Keep a feasible incumbent even
// when the search reaches its node limit.
struct JointSelection
{
  std::vector<int> greedy;
  std::vector<int> best;
  int nodes = 0;
  bool truncated = false;
};

inline JointSelection selectRepairs(
    const std::vector<std::vector<int>>& groups,
    const std::vector<std::vector<char>>& conflict,
    const int node_limit)
{
  JointSelection result;
  std::vector<int> active;
  auto allowed = [&](int a) {
    return std::ranges::none_of(active, [&](int b) { return conflict[a][b]; });
  };
  for (const auto& group : groups) {
    const auto it = std::ranges::find_if(group, allowed);
    if (it != group.end()) {
      active.push_back(*it);
    }
  }
  result.greedy = result.best = active;
  active.clear();
  std::vector<size_t> possible(groups.size() + 1, 0);
  for (size_t i = groups.size(); i > 0; --i) {
    possible[i - 1] = possible[i] + !groups[i - 1].empty();
  }
  auto search = [&](auto&& self, size_t pos) -> void {
    if (active.size() > result.best.size()) {
      result.best = active;
    }
    if (active.size() + possible[pos] <= result.best.size()) {
      return;
    }
    if (result.nodes >= node_limit) {
      result.truncated = true;
      return;
    }
    ++result.nodes;
    for (int option : groups[pos]) {
      if (allowed(option)) {
        active.push_back(option);
        self(self, pos + 1);
        active.pop_back();
      }
    }
    self(self, pos + 1);
  };
  search(search, 0);
  return result;
}

}  // namespace drt::br
