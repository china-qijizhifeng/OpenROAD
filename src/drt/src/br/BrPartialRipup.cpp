// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrPartialRipup.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace drt::br {

namespace {

bool pointOnWire(const Coord x, const Coord y, const PartialWire& w)
{
  const Coord xlo = std::min(w.x0, w.x1);
  const Coord xhi = std::max(w.x0, w.x1);
  const Coord ylo = std::min(w.y0, w.y1);
  const Coord yhi = std::max(w.y0, w.y1);
  return x >= xlo && x <= xhi && y >= ylo && y <= yhi;
}

bool wiresTouch(const PartialWire& a, const PartialWire& b)
{
  if (a.layer != b.layer) {
    return false;
  }
  const Coord ax0 = std::min(a.x0, a.x1);
  const Coord ax1 = std::max(a.x0, a.x1);
  const Coord ay0 = std::min(a.y0, a.y1);
  const Coord ay1 = std::max(a.y0, a.y1);
  const Coord bx0 = std::min(b.x0, b.x1);
  const Coord bx1 = std::max(b.x0, b.x1);
  const Coord by0 = std::min(b.y0, b.y1);
  const Coord by1 = std::max(b.y0, b.y1);
  return std::max(ax0, bx0) <= std::min(ax1, bx1)
         && std::max(ay0, by0) <= std::min(ay1, by1);
}

bool viaTouchesWire(const PartialVia& v, const PartialWire& w)
{
  return (w.layer == v.layer1 || w.layer == v.layer2)
         && pointOnWire(v.x, v.y, w);
}

bool viasTouch(const PartialVia& a, const PartialVia& b)
{
  return a.x == b.x && a.y == b.y
         && (a.layer1 == b.layer1 || a.layer1 == b.layer2
             || a.layer2 == b.layer1 || a.layer2 == b.layer2);
}

bool termTouchesWire(const PartialTerm& t, const PartialWire& w)
{
  return t.valid && w.layer == t.layer && pointOnWire(t.x, t.y, w);
}

bool termTouchesVia(const PartialTerm& t, const PartialVia& v)
{
  return t.valid && (v.layer1 == t.layer || v.layer2 == t.layer) && v.x == t.x
         && v.y == t.y;
}

// Records a contact point (x, y) on a wire, returning true once two distinct
// contact points have been seen.
struct WireContacts
{
  int count = 0;
  Coord x0 = 0;
  Coord y0 = 0;

  bool addPoint(const Coord x, const Coord y)
  {
    if (count == 0) {
      x0 = x;
      y0 = y;
      count = 1;
      return false;
    }
    if (x != x0 || y != y0) {
      count = 2;
      return true;
    }
    return false;
  }

  // Adds the overlap region between two touching wires `a` and `b`.
  bool addOverlap(const PartialWire& a, const PartialWire& b)
  {
    const Coord xlo = std::max(std::min(a.x0, a.x1), std::min(b.x0, b.x1));
    const Coord xhi = std::min(std::max(a.x0, a.x1), std::max(b.x0, b.x1));
    const Coord ylo = std::max(std::min(a.y0, a.y1), std::min(b.y0, b.y1));
    const Coord yhi = std::min(std::max(a.y0, a.y1), std::max(b.y0, b.y1));
    if (addPoint(xlo, ylo)) {
      return true;
    }
    return addPoint(xhi, yhi);
  }
};

struct UnionFind
{
  std::vector<int> parent;

  explicit UnionFind(const int n) : parent(n)
  {
    std::iota(parent.begin(), parent.end(), 0);
  }

  int find(int x)
  {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  }

  void unite(const int a, const int b)
  {
    const int ra = find(a);
    const int rb = find(b);
    if (ra != rb) {
      parent[rb] = ra;
    }
  }
};

}  // namespace

PartialRipupResult computePartialRipup(const std::span<const PartialWire> wires,
                                       const std::span<const PartialVia> vias,
                                       const std::span<const PartialTerm> terms)
{
  PartialRipupResult result;
  const int num_wires = static_cast<int>(wires.size());
  const int num_vias = static_cast<int>(vias.size());
  const int num_terms = static_cast<int>(terms.size());
  result.keep_wire.assign(num_wires, 0);
  result.keep_via.assign(num_vias, 0);

  if (num_terms < 2) {
    return result;
  }
  for (int t = 0; t < num_terms; t++) {
    if (!terms[t].valid) {
      return result;
    }
  }

  std::vector<uint8_t> wire_alive(num_wires, 1);
  std::vector<uint8_t> via_alive(num_vias, 1);
  int removed = 0;

  for (int i = 0; i < num_wires; i++) {
    if (wires[i].conflicting) {
      wire_alive[i] = 0;
      removed++;
    }
  }
  for (int j = 0; j < num_vias; j++) {
    if (vias[j].conflicting) {
      via_alive[j] = 0;
      removed++;
    }
  }

  // Couple min-area patches with their vias: if a patch conflicts, remove its
  // via too so no unpatched min-area via remains; if a via is removed, remove
  // any patch attached to it.
  for (int i = 0; i < num_wires; i++) {
    if (!wires[i].patch || wire_alive[i]) {
      continue;
    }
    for (int j = 0; j < num_vias; j++) {
      if (via_alive[j] && vias[j].x == wires[i].x0 && vias[j].y == wires[i].y0
          && (vias[j].layer1 == wires[i].layer
              || vias[j].layer2 == wires[i].layer)) {
        via_alive[j] = 0;
        removed++;
      }
    }
  }
  for (int i = 0; i < num_wires; i++) {
    if (!wires[i].patch || !wire_alive[i]) {
      continue;
    }
    bool attached = false;
    for (int j = 0; j < num_vias; j++) {
      if (via_alive[j] && vias[j].x == wires[i].x0 && vias[j].y == wires[i].y0
          && (vias[j].layer1 == wires[i].layer
              || vias[j].layer2 == wires[i].layer)) {
        attached = true;
        break;
      }
    }
    if (!attached) {
      wire_alive[i] = 0;
      removed++;
    }
  }

  if (removed == 0) {
    return result;
  }

  // Non-patch wires + vias + terminals form the electrical connectivity graph.
  const int via_offset = num_wires;
  const int term_offset = num_wires + num_vias;
  const int total_nodes = term_offset + num_terms;

  // Build adjacency lists once for surviving non-patch wires and vias so
  // component finding and iterative leaf pruning are both fast.
  std::vector<std::vector<int>> wire_wire(num_wires);
  std::vector<std::vector<int>> wire_via(num_wires);
  std::vector<std::vector<int>> wire_terms(num_wires);
  std::vector<std::vector<int>> via_wire(num_vias);
  std::vector<std::vector<int>> via_via(num_vias);
  std::vector<uint8_t> via_term_l1(num_vias, 0);
  std::vector<uint8_t> via_term_l2(num_vias, 0);

  UnionFind uf(total_nodes);

  for (int i = 0; i < num_wires; i++) {
    if (!wire_alive[i] || wires[i].patch) {
      continue;
    }
    for (int k = i + 1; k < num_wires; k++) {
      if (!wire_alive[k] || wires[k].patch) {
        continue;
      }
      if (wiresTouch(wires[i], wires[k])) {
        wire_wire[i].push_back(k);
        wire_wire[k].push_back(i);
        uf.unite(i, k);
      }
    }
    for (int j = 0; j < num_vias; j++) {
      if (!via_alive[j]) {
        continue;
      }
      if (viaTouchesWire(vias[j], wires[i])) {
        wire_via[i].push_back(j);
        via_wire[j].push_back(i);
        uf.unite(i, via_offset + j);
      }
    }
    for (int t = 0; t < num_terms; t++) {
      if (termTouchesWire(terms[t], wires[i])) {
        wire_terms[i].push_back(t);
        uf.unite(i, term_offset + t);
      }
    }
  }

  for (int j = 0; j < num_vias; j++) {
    if (!via_alive[j]) {
      continue;
    }
    for (int k = j + 1; k < num_vias; k++) {
      if (!via_alive[k]) {
        continue;
      }
      if (viasTouch(vias[j], vias[k])) {
        via_via[j].push_back(k);
        via_via[k].push_back(j);
        uf.unite(via_offset + j, via_offset + k);
      }
    }
    for (int t = 0; t < num_terms; t++) {
      if (termTouchesVia(terms[t], vias[j])) {
        if (terms[t].layer == vias[j].layer1) {
          via_term_l1[j] = 1;
        }
        if (terms[t].layer == vias[j].layer2) {
          via_term_l2[j] = 1;
        }
        uf.unite(via_offset + j, term_offset + t);
      }
    }
  }

  // Count terminals per connected component; eliminate all 0-terminal and
  // 1-terminal components so detached singletons are free to choose any fresh
  // access option and no floating islands remain.
  std::vector<int> root_terms(total_nodes, 0);
  for (int t = 0; t < num_terms; t++) {
    root_terms[uf.find(term_offset + t)]++;
  }

  bool any_multi_term = false;
  for (int t = 0; t < num_terms; t++) {
    if (root_terms[uf.find(term_offset + t)] >= 2) {
      any_multi_term = true;
      break;
    }
  }
  if (!any_multi_term) {
    return result;
  }

  for (int i = 0; i < num_wires; i++) {
    if (wire_alive[i] && !wires[i].patch) {
      if (root_terms[uf.find(i)] < 2) {
        wire_alive[i] = 0;
      }
    }
  }
  for (int j = 0; j < num_vias; j++) {
    if (via_alive[j] && root_terms[uf.find(via_offset + j)] < 2) {
      via_alive[j] = 0;
    }
  }

  // Iteratively prune dead-end wires and half-disconnected vias. Neither rule
  // can ever disconnect two terminals:
  // - A wire whose contacts (terminals + surviving wires/vias) all coincide at
  //   <= 1 single point (x, y) — with at least one other surviving element at
  //   that point if a terminal is there — can be omitted because all elements
  //   and terminals at (x, y) already touch each other directly at (x, y).
  // - A via with no surviving element or terminal on one of its two layers
  //   cannot lie on a simple path between two terminals.
  bool changed = true;
  while (changed) {
    changed = false;
    for (int i = 0; i < num_wires; i++) {
      if (!wire_alive[i] || wires[i].patch) {
        continue;
      }
      WireContacts contacts;
      bool essential = false;
      bool has_other_element = false;
      for (const int t : wire_terms[i]) {
        if (contacts.addPoint(terms[t].x, terms[t].y)) {
          essential = true;
          break;
        }
      }
      if (!essential) {
        for (const int k : wire_wire[i]) {
          if (wire_alive[k]) {
            has_other_element = true;
            if (contacts.addOverlap(wires[i], wires[k])) {
              essential = true;
              break;
            }
          }
        }
      }
      if (!essential) {
        for (const int j : wire_via[i]) {
          if (via_alive[j]) {
            has_other_element = true;
            if (contacts.addPoint(vias[j].x, vias[j].y)) {
              essential = true;
              break;
            }
          }
        }
      }
      if (!essential && (wire_terms[i].empty() || has_other_element)) {
        wire_alive[i] = 0;
        changed = true;
      }
    }
    for (int j = 0; j < num_vias; j++) {
      if (!via_alive[j]) {
        continue;
      }
      bool has_l1 = via_term_l1[j] != 0;
      bool has_l2 = via_term_l2[j] != 0;
      if (!has_l1 || !has_l2) {
        for (const int i : via_wire[j]) {
          if (!wire_alive[i]) {
            continue;
          }
          if (wires[i].layer == vias[j].layer1) {
            has_l1 = true;
          }
          if (wires[i].layer == vias[j].layer2) {
            has_l2 = true;
          }
        }
      }
      if (!has_l1 || !has_l2) {
        for (const int k : via_via[j]) {
          if (!via_alive[k]) {
            continue;
          }
          if (vias[k].layer1 == vias[j].layer1
              || vias[k].layer2 == vias[j].layer1) {
            has_l1 = true;
          }
          if (vias[k].layer1 == vias[j].layer2
              || vias[k].layer2 == vias[j].layer2) {
            has_l2 = true;
          }
        }
      }
      if (!has_l1 || !has_l2) {
        via_alive[j] = 0;
        changed = true;
      }
    }
  }

  // Keep each surviving patch wire iff its attached via survived pruning.
  for (int i = 0; i < num_wires; i++) {
    if (!wires[i].patch || !wire_alive[i]) {
      continue;
    }
    bool attached = false;
    for (int j = 0; j < num_vias; j++) {
      if (via_alive[j] && vias[j].x == wires[i].x0 && vias[j].y == wires[i].y0
          && (vias[j].layer1 == wires[i].layer
              || vias[j].layer2 == wires[i].layer)) {
        attached = true;
        break;
      }
    }
    if (!attached) {
      wire_alive[i] = 0;
    }
  }

  // Recompute final connected components after pruning so component membership
  // is guaranteed exact.
  UnionFind final_uf(total_nodes);
  for (int i = 0; i < num_wires; i++) {
    if (!wire_alive[i] || wires[i].patch) {
      continue;
    }
    for (const int k : wire_wire[i]) {
      if (k > i && wire_alive[k]) {
        final_uf.unite(i, k);
      }
    }
    for (const int j : wire_via[i]) {
      if (via_alive[j]) {
        final_uf.unite(i, via_offset + j);
      }
    }
    for (int t = 0; t < num_terms; t++) {
      if (termTouchesWire(terms[t], wires[i])) {
        final_uf.unite(i, term_offset + t);
      }
    }
  }
  for (int j = 0; j < num_vias; j++) {
    if (!via_alive[j]) {
      continue;
    }
    for (const int k : via_via[j]) {
      if (k > j && via_alive[k]) {
        final_uf.unite(via_offset + j, via_offset + k);
      }
    }
    for (int t = 0; t < num_terms; t++) {
      if (termTouchesVia(terms[t], vias[j])) {
        final_uf.unite(via_offset + j, term_offset + t);
      }
    }
  }
  // Attach surviving patches to their surviving via's component.
  for (int i = 0; i < num_wires; i++) {
    if (!wires[i].patch || !wire_alive[i]) {
      continue;
    }
    for (int j = 0; j < num_vias; j++) {
      if (via_alive[j] && vias[j].x == wires[i].x0 && vias[j].y == wires[i].y0
          && (vias[j].layer1 == wires[i].layer
              || vias[j].layer2 == wires[i].layer)) {
        final_uf.unite(i, via_offset + j);
        break;
      }
    }
  }

  std::unordered_map<int, PartialComponent> by_root;
  for (int t = 0; t < num_terms; t++) {
    by_root[final_uf.find(term_offset + t)].terms.push_back(t);
  }
  for (int i = 0; i < num_wires; i++) {
    if (wire_alive[i]) {
      auto it = by_root.find(final_uf.find(i));
      if (it != by_root.end() && it->second.terms.size() >= 2) {
        it->second.wires.push_back(i);
      } else {
        wire_alive[i] = 0;
      }
    }
  }
  for (int j = 0; j < num_vias; j++) {
    if (via_alive[j]) {
      auto it = by_root.find(final_uf.find(via_offset + j));
      if (it != by_root.end() && it->second.terms.size() >= 2) {
        it->second.vias.push_back(j);
      } else {
        via_alive[j] = 0;
      }
    }
  }

  for (auto& [root, comp] : by_root) {
    std::ranges::sort(comp.terms);
    if (comp.terms.size() >= 2) {
      std::ranges::sort(comp.wires);
      std::ranges::sort(comp.vias);
      result.components.push_back(std::move(comp));
    } else {
      for (const int t : comp.terms) {
        result.singleton_terms.push_back(t);
      }
    }
  }
  std::ranges::sort(result.singleton_terms);
  std::ranges::sort(result.components,
                    [](const PartialComponent& a, const PartialComponent& b) {
                      if (a.terms.size() != b.terms.size()) {
                        return a.terms.size() > b.terms.size();
                      }
                      return a.terms.front() < b.terms.front();
                    });

  if (result.components.empty()) {
    result.keep_wire.assign(num_wires, 0);
    result.keep_via.assign(num_vias, 0);
    return result;
  }

  result.keep_wire = std::move(wire_alive);
  result.keep_via = std::move(via_alive);
  result.usable = true;
  result.still_connected
      = result.components.size() == 1
        && static_cast<int>(result.components[0].terms.size()) == num_terms;
  return result;
}

}  // namespace drt::br
