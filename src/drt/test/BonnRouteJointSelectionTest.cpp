// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <bit>
#include <cstdio>
#include <random>
#include <vector>

#include "br/BrJointSelection.h"

int main()
{
  using drt::br::selectRepairs;
  std::mt19937 rng(391);
  // Compare with exhaustive subset enumeration, including disconnected
  // groups, roots with no solution, and choices sharing a blocker.
  for (int test = 0; test < 300; ++test) {
    const int n = 1 + rng() % 11;
    std::vector<std::vector<int>> groups(6);
    std::vector<int> owner(n);
    std::vector<std::vector<char>> edges(n, std::vector<char>(n));
    for (int i = 0; i < n; ++i) {
      owner[i] = rng() % groups.size();
      groups[owner[i]].push_back(i);
      for (int j = 0; j < i; ++j) {
        edges[i][j] = edges[j][i] = rng() % 4 == 0;
      }
    }
    auto valid = [&](unsigned mask) {
      for (int i = 0; i < n; ++i) {
        if ((mask >> i) & 1u) {
          for (int j = 0; j < i; ++j) {
            if (((mask >> j) & 1u) && (owner[i] == owner[j] || edges[i][j])) {
              return false;
            }
          }
        }
      }
      return true;
    };
    int optimum = 0;
    for (unsigned mask = 1; mask < (1u << n); ++mask) {
      if (valid(mask)) {
        optimum = std::max(optimum, std::popcount(mask));
      }
    }
    for (int budget : {0, 2, 10000}) {
      auto result = selectRepairs(groups, edges, budget);
      unsigned selected = 0;
      for (auto index : result.best) {
        selected |= 1u << index;
      }
      if (!valid(selected) || result.nodes > budget
          || std::popcount(selected) != static_cast<int>(result.best.size())
          || result.best.size() < result.greedy.size()
          || ((budget == 10000 || !result.truncated)
              && std::popcount(selected) != optimum)) {
        std::printf("FAIL graph %d budget %d\n", test, budget);
        return 1;
      }
    }
  }
  return 0;
}
