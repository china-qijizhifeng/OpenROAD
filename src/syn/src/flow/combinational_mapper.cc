// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Combinational mapper: maps And/Andnot/Or gates to
// standard cells from a liberty library using cut-based technology
// mapping with NPN canonicalization.

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <set>
#include <span>
#include <utility>
#include <vector>

#include "flow/combinational_mapper_npn.h"
#include "flow/target_index.h"
#include "sta/FuncExpr.hh"
#include "sta/Liberty.hh"
#include "sta/Network.hh"
#include "sta/NetworkClass.hh"
#include "sta/PortDirection.hh"
#include "syn/ir/Bundle.h"
#include "syn/ir/ControlNet.h"
#include "syn/ir/Graph.h"
#include "syn/ir/Instance.h"
#include "syn/synthesis.h"
#include "utl/Logger.h"

namespace syn {

namespace cm {

// Returns true if the union fits within max_cut slots.
static bool cutUnion(Net* target,
                     int& len,
                     const int max_cut,
                     const Net* cut1,
                     const Net* cut2)
{
  len = 0;
  int j = 0;
  for (int i = 0; i < kCutMaximum && cut1[i] != Net::sentinel(); i++) {
    // Add smaller cut2 entries first
    while (j < kCutMaximum && cut2[j] != Net::sentinel()
           && Graph::netId(cut2[j]) < Graph::netId(cut1[i])) {
      if (len == max_cut) {
        return false;
      }
      target[len++] = cut2[j++];
    }
    // Skip if a duplicate is found
    if (j < kCutMaximum && cut2[j] != Net::sentinel() && cut2[j] == cut1[i]) {
      j++;
    }
    // Add cut1[i] into target.
    if (len == max_cut) {
      return false;
    }
    target[len++] = cut1[i];
  }
  // Done with cut1; add whatever remains in cut2.
  while (j < kCutMaximum && cut2[j] != Net::sentinel()) {
    if (len == max_cut) {
      return false;
    }
    target[len++] = cut2[j++];
  }
  return true;
}

// Relabels a truth table `t1` (over variables `vars1`) onto the variable
// set `vars2`, returning the equivalent truth table indexed by vars2's
// minterms. Both arrays must be sorted by netId. Variables in vars2 not
// present in vars1 become don't-cares in the result. Variables in vars1
// not present in vars2 must not be in t1's support (typically guaranteed
// by checkSupport6); otherwise the result is meaningless.
static Truth6 recode6(const Truth6 t1,
                      const Net* vars1,
                      const int nvars1,
                      const Net* vars2,
                      const int nvars2)
{
  uint32_t ids1[kCutMaximum];
  uint32_t ids2[kCutMaximum];
  for (int i = 0; i < nvars1; i++) {
    ids1[i] = Graph::netId(vars1[i]);
  }
  for (int i = 0; i < nvars2; i++) {
    ids2[i] = Graph::netId(vars2[i]);
  }
  return syn::recode6(t1, ids1, nvars1, ids2, nvars2);
}

// Reusable open-addressed 64-bit hash set with O(1) generation-stamped clear.
// Eliminates per-node heap allocations during cut deduplication.
class FlatHashSet64
{
 public:
  explicit FlatHashSet64(const size_t min_capacity = 256)
  {
    size_t cap = 64;
    while (cap < min_capacity) {
      cap <<= 1;
    }
    keys_.assign(cap, 0);
    stamps_.assign(cap, 0);
    mask_ = cap - 1;
  }

  void clear()
  {
    if (++epoch_ == 0) {
      std::fill(stamps_.begin(), stamps_.end(), 0);
      epoch_ = 1;
    }
    size_ = 0;
  }

  // Returns true if `key` was newly inserted, false if already present.
  bool insert(const uint64_t key)
  {
    if ((size_ + 1) * 2 > keys_.size()) {
      grow();
    }
    size_t idx = mix(key) & mask_;
    while (stamps_[idx] == epoch_) {
      if (keys_[idx] == key) {
        return false;
      }
      idx = (idx + 1) & mask_;
    }
    keys_[idx] = key;
    stamps_[idx] = epoch_;
    size_++;
    return true;
  }

 private:
  static size_t mix(uint64_t k)
  {
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    return static_cast<size_t>(k);
  }

  void grow()
  {
    const size_t new_cap = keys_.size() * 2;
    const size_t new_mask = new_cap - 1;
    std::vector<uint64_t> new_keys(new_cap, 0);
    std::vector<uint32_t> new_stamps(new_cap, 0);
    for (size_t i = 0; i < keys_.size(); i++) {
      if (stamps_[i] == epoch_) {
        size_t idx = mix(keys_[i]) & new_mask;
        while (new_stamps[idx] == 1) {
          idx = (idx + 1) & new_mask;
        }
        new_keys[idx] = keys_[i];
        new_stamps[idx] = 1;
      }
    }
    keys_ = std::move(new_keys);
    stamps_ = std::move(new_stamps);
    mask_ = new_mask;
    epoch_ = 1;
  }

  std::vector<uint64_t> keys_;
  std::vector<uint32_t> stamps_;
  size_t mask_ = 0;
  size_t size_ = 0;
  uint32_t epoch_ = 1;
};

static bool checkSupport6(const Truth6 t, const int var_idx)
{
  const Truth6 t_shift = t << (1 << var_idx);
  return ((t_shift ^ t) & cofactor_masks[var_idx]) != 0;
}

struct ClassMatch
{
  Truth6 semiclass = 0;
  NPN npn;
  TargetIndex::FastRange target_range;
  Net cut[kCutMaximum] = {Net::sentinel(),
                          Net::sentinel(),
                          Net::sentinel(),
                          Net::sentinel(),
                          Net::sentinel(),
                          Net::sentinel()};
};

struct NodePolarity
{
  int map_fouts = 0;
  float flow_fouts = 1.0f;
  float farea = 0.0f;
  std::pair<ClassMatch*, const MapTarget*> selected;
};

struct Node
{
  uint32_t fanouts = 0;
  NodePolarity pol[2];
  ClassMatch* matches = nullptr;
  int nmatches = 0;
  uint32_t fid = 0;
};

struct Subject
{
  std::shared_ptr<TargetIndex> target_index;
  Graph& graph;

  ControlNet stripInverter(Net net) const
  {
    auto [inst, offset] = graph.resolve(net);
    if (auto* not1 = inst->try_as<Not>()) {
      return !stripInverter(not1->a()[offset]);
    }
    if (auto* buf = inst->try_as<Buffer>()) {
      return stripInverter(buf->a()[offset]);
    }
    return ControlNet::pos(net);
  }
};

class Mapping
{
 public:
  using Literal = ControlNet;

  Mapping(utl::Logger* logger, const Subject& subject);

  Node* node(Net net) { return &nodes_[Graph::netId(net)]; }

  bool isMappable(const Instance* inst);

  bool isMappable(Net net);

  void collectPrimaryOutputs();

  void computeFanouts();

  void prepareMatches(int npriority_cuts,
                      int nmatches_max,
                      int max_cut_len,
                      int num_threads);

  float refCut(const Literal& lit);

  void derefCut(const Literal& lit);

  float refNode(const Literal& lit);

  void derefNode(const Literal& lit);

  float walkSelection(bool initial);

  void areaFlowRound(float refs_blend, bool initial = false);

  void exactRound();

  void integrate();

 private:
  utl::Logger* logger_;
  Subject subject_;
  std::vector<Node> nodes_;
  std::vector<ControlNet> primary_outputs_;
  std::vector<std::pair<ControlNet, Net>> primary_output_fixups_;

  // Match arena
  std::vector<std::unique_ptr<ClassMatch[]>> match_arena_;
  static constexpr int kArenaChunk = 2048;
};

Mapping::Mapping(utl::Logger* logger, const Subject& subject)
    : logger_(logger), subject_(subject)
{
  nodes_.resize(subject_.graph.tableSize());
}

bool Mapping::isMappable(const Instance* inst)
{
  return inst->is<And>() || inst->is<Andnot>() || inst->is<Or>();
}

bool Mapping::isMappable(Net net)
{
  auto [inst, offset] = subject_.graph.resolve(net);
  return isMappable(inst);
}

void Mapping::collectPrimaryOutputs()
{
  std::set<ControlNet> primary_output_nets;
  std::set<std::pair<ControlNet, Net>> fixup_set;

  auto registerPrimaryOutput = [&](Net net) {
    auto cnet = subject_.stripInverter(net);
    auto driver = subject_.graph.resolve(cnet.net()).first;
    if (isMappable(cnet.net()) || driver->isMapped()) {
      primary_output_nets.insert(cnet);
      if (cnet.net() != net) {
        fixup_set.insert({cnet, net});
      }
    }
  };

  subject_.graph.forEachInstance([&](const Instance* inst) {
    // Ignore tentative names
    if (inst->is<Name>() && inst->as<Name>()->tentative()) {
      return;
    }
    // Ignore Nots, they are transparent when collecting POs
    if (inst->is<Not>()) {
      return;
    }
    if (!isMappable(inst)) {
      inst->visit([&](Net fanin) { registerPrimaryOutput(fanin); });
    } else {
      inst->visit([&](Net fanin) {
        if (!isMappable(fanin) && !fanin.isConst()) {
          // Call registerPrimaryOutput on a mappable node's fanin just in
          // case the fanin itself isn't mappable but
          // subject_.stripInverter(fanin) *is* mappable. Ideally bitblasting
          // makes sure this does not happen as the inverter will be a
          // mapping boundary and quality of mapping can be degraded. Even so
          // we need to produce a correct mapping.
          registerPrimaryOutput(fanin);
        }
      });
    }
  });

  primary_outputs_.assign(primary_output_nets.begin(),
                          primary_output_nets.end());
  primary_output_fixups_.assign(fixup_set.begin(), fixup_set.end());
}

void Mapping::computeFanouts()
{
  subject_.graph.forEachInstance([&](const Instance* inst) {
    if (isMappable(inst)) {
      inst->visit([&](Net fanin) { node(fanin)->fanouts++; });
    }
  });

  for (auto& primary_output : primary_outputs_) {
    node(primary_output.net())->fanouts += 100;
  }
}

void Mapping::prepareMatches(const int npriority_cuts,
                             const int nmatches_max,
                             const int max_cut_len,
                             const int num_threads)
{
  assert(max_cut_len >= 3 && max_cut_len <= kCutMaximum);
  debugPrint(logger_, utl::SYN, "cm", 1, "collecting matches");

  struct PriorityCut
  {
    Net cut[kCutMaximum] = {Net::sentinel(),
                            Net::sentinel(),
                            Net::sentinel(),
                            Net::sentinel(),
                            Net::sentinel(),
                            Net::sentinel()};
    int ncut = 0;
    Truth6 function = 0;
  };
  struct NodeCache
  {
    std::span<PriorityCut> ps;
  };
  struct MappableNodeInfo
  {
    Net net = Net::sentinel();
    Net fanin1 = Net::sentinel();
    Net fanin2 = Net::sentinel();
    bool in1_compl = false;
    bool in2_compl = false;
    bool out_compl = false;
  };
  struct ThreadArena
  {
    std::vector<std::unique_ptr<ClassMatch[]>> chunks;
    int slot = 0;

    ClassMatch* reserve(const int n)
    {
      assert(n <= kArenaChunk);
      if (chunks.empty() || slot + n > kArenaChunk) {
        chunks.push_back(std::make_unique<ClassMatch[]>(kArenaChunk));
        slot = 0;
      }
      return &chunks.back()[slot];
    }

    void commit(const int n)
    {
      assert(slot + n <= kArenaChunk);
      slot += n;
    }
  };

  // Single forward pass in topological order: collect mappable gates,
  // compute topological level and last-use level for level-safe slot reuse.
  std::vector<int> level(nodes_.size(), 0);
  std::vector<int> last_use_level(nodes_.size(), 0);
  std::vector<MappableNodeInfo> mappable_nodes;
  int max_level = 0;

  subject_.graph.forEachNet(
      [&](Net net, const Instance* inst, const uint32_t offset) {
        if (!isMappable(inst)) {
          return;
        }
        MappableNodeInfo info;
        info.net = net;
        if (auto* op = inst->try_as<And>()) {
          info.fanin1 = op->a()[offset];
          info.fanin2 = op->b()[offset];
        } else if (auto* op = inst->try_as<Andnot>()) {
          info.fanin1 = op->a()[offset];
          info.fanin2 = op->b()[offset];
          info.in2_compl = true;
        } else if (auto* op = inst->try_as<Or>()) {
          info.fanin1 = op->a()[offset];
          info.fanin2 = op->b()[offset];
          info.in1_compl = true;
          info.in2_compl = true;
          info.out_compl = true;
        } else {
          std::abort();
        }

        const uint32_t id = Graph::netId(net);
        const uint32_t id1 = Graph::netId(info.fanin1);
        const uint32_t id2 = Graph::netId(info.fanin2);
        const int lvl = 1 + std::max(level[id1], level[id2]);
        level[id] = lvl;
        if (level[id1] > 0) {
          last_use_level[id1] = std::max(last_use_level[id1], lvl);
        }
        if (level[id2] > 0) {
          last_use_level[id2] = std::max(last_use_level[id2], lvl);
        }
        max_level = std::max(max_level, lvl);
        mappable_nodes.push_back(info);
      });

  if (mappable_nodes.empty()) {
    debugPrint(logger_, utl::SYN, "cm", 1, "matches total = 0");
    return;
  }

  // Group mappable nodes by topological level and track when frontier slots
  // can be safely recycled across level barriers.
  std::vector<std::vector<uint32_t>> levels(max_level + 1);
  std::vector<std::vector<uint32_t>> free_at_level(max_level + 1);
  for (uint32_t idx = 0; idx < static_cast<uint32_t>(mappable_nodes.size());
       idx++) {
    const uint32_t id = Graph::netId(mappable_nodes[idx].net);
    levels[level[id]].push_back(idx);
    if (last_use_level[id] > 0) {
      free_at_level[last_use_level[id]].push_back(id);
    }
  }

  // Slot 0 is reserved as an empty cut list for non-mappable nets and for
  // mappable nodes with no mappable consumers.
  uint32_t frontier_size = 1;
  std::vector<uint32_t> free_slots;
  for (int lvl = 1; lvl <= max_level; lvl++) {
    for (const uint32_t idx : levels[lvl]) {
      const uint32_t id = Graph::netId(mappable_nodes[idx].net);
      if (last_use_level[id] == 0) {
        nodes_[id].fid = 0;
        continue;
      }
      if (!free_slots.empty()) {
        nodes_[id].fid = free_slots.back();
        free_slots.pop_back();
      } else {
        nodes_[id].fid = frontier_size++;
      }
    }
    for (const uint32_t dead_id : free_at_level[lvl]) {
      assert(nodes_[dead_id].fid != 0);
      free_slots.push_back(nodes_[dead_id].fid);
    }
  }

  std::vector<PriorityCut> pcuts(
      static_cast<size_t>(frontier_size) * npriority_cuts, PriorityCut{});
  std::vector<NodeCache> cache(frontier_size, NodeCache{});
  const TargetIndex& target_index = *subject_.target_index;

  auto processNode = [&](const MappableNodeInfo& info,
                         ThreadArena& arena,
                         FlatHashSet64& seen_cuts,
                         size_t& local_matches) {
    Node* cur = node(info.net);
    const Node* n1 = node(info.fanin1);
    const Node* n2 = node(info.fanin2);
    assert(n1 && n2);

    const std::span<PriorityCut> n1_ps = cache[n1->fid].ps;
    const std::span<PriorityCut> n2_ps = cache[n2->fid].ps;

    const Net t1[kCutMaximum] = {info.fanin1,
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel()};
    const Net t2[kCutMaximum] = {info.fanin2,
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel(),
                                 Net::sentinel()};

    seen_cuts.clear();

    const bool need_pcuts = (cur->fid != 0);
    int match_slot = 0;
    int ps_slot = 0;
    ClassMatch* match_buf = arena.reserve(nmatches_max);
    PriorityCut* cur_pcuts
        = need_pcuts ? &pcuts[static_cast<size_t>(cur->fid) * npriority_cuts]
                     : nullptr;

    const int n1_size = static_cast<int>(n1_ps.size());
    const int n2_size = static_cast<int>(n2_ps.size());
    bool done = false;

    for (int i = -1; i < n1_size && !done; i++) {
      const Net* n1_cut = (i == -1) ? t1 : n1_ps[i].cut;
      const int n1_cut_len = (i == -1) ? 1 : n1_ps[i].ncut;
      Truth6 n1_func = (i == -1) ? Truth6{2} : n1_ps[i].function;
      if (info.in1_compl) {
        n1_func ^= mask6(n1_cut_len);
      }

      for (int j = -1; j < n2_size; j++) {
        if (match_slot >= nmatches_max
            && (!need_pcuts || ps_slot >= npriority_cuts)) {
          done = true;
          break;
        }

        const Net* n2_cut = (j == -1) ? t2 : n2_ps[j].cut;
        const int n2_cut_len = (j == -1) ? 1 : n2_ps[j].ncut;
        Truth6 n2_func = (j == -1) ? Truth6{2} : n2_ps[j].function;
        if (info.in2_compl) {
          n2_func ^= mask6(n2_cut_len);
        }

        Net working_cut[kCutMaximum] = {
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
        };
        int working_len = 0;
        if (!cutUnion(working_cut, working_len, max_cut_len, n1_cut, n2_cut)) {
          continue;
        }

        Truth6 cut_function
            = recode6(n1_func, n1_cut, n1_cut_len, working_cut, working_len)
              & recode6(n2_func, n2_cut, n2_cut_len, working_cut, working_len);
        if (info.out_compl) {
          cut_function ^= mask6(working_len);
        }

        // Remove unsupported variables
        Net reduced_cut[kCutMaximum] = {
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
            Net::sentinel(),
        };
        int reduced_len = 0;
        for (int idx = 0; idx < working_len; idx++) {
          if (checkSupport6(cut_function, idx)) {
            reduced_cut[reduced_len++] = working_cut[idx];
          }
        }

        if (reduced_len < working_len) {
          cut_function = recode6(
              cut_function, working_cut, working_len, reduced_cut, reduced_len);
        }

        // Dedup cuts
        uint64_t cut_hash = reduced_len;
        for (int k = 0; k < reduced_len; k++) {
          cut_hash = cut_hash * 6364136223846793005ULL
                     + Graph::netId(reduced_cut[k]);
        }
        if (!seen_cuts.insert(cut_hash)) {
          continue;
        }

        // Try to match against library
        if (match_slot < nmatches_max) {
          NPN npn;
          const Truth6 sc = npnSemiclass(cut_function, reduced_len, npn);
          const TargetIndex::FastRange range
              = target_index.findClassRange(reduced_len, sc);
          if (range) {
            ClassMatch& m = match_buf[match_slot];
            m.semiclass = sc;
            m.npn = npn;
            m.target_range = range;
            for (int k = 0; k < reduced_len; k++) {
              m.cut[k] = reduced_cut[k];
            }
            for (int k = reduced_len; k < kCutMaximum; k++) {
              m.cut[k] = Net::undef();
            }
            match_slot++;
            local_matches++;
          }
        }

        // Store in priority cut cache
        if (need_pcuts && ps_slot < npriority_cuts) {
          PriorityCut& pc = cur_pcuts[ps_slot];
          pc.ncut = reduced_len;
          for (int k = 0; k < reduced_len; k++) {
            pc.cut[k] = reduced_cut[k];
          }
          for (int k = reduced_len; k < kCutMaximum; k++) {
            pc.cut[k] = Net::sentinel();
          }
          pc.function = cut_function;
          ps_slot++;
        }
      }
    }

    if (need_pcuts) {
      cache[cur->fid].ps = std::span<PriorityCut>(cur_pcuts, ps_slot);
    }
    arena.commit(match_slot);
    cur->matches = match_buf;
    cur->nmatches = match_slot;
  };

  size_t matches_total = 0;
  const int threads = std::max(1, num_threads);
  const bool use_parallel = (threads > 1 && mappable_nodes.size() >= 256);

  if (!use_parallel) {
    ThreadArena arena;
    FlatHashSet64 seen_cuts;
    for (int lvl = 1; lvl <= max_level; lvl++) {
      for (const uint32_t idx : levels[lvl]) {
        processNode(mappable_nodes[idx], arena, seen_cuts, matches_total);
      }
    }
    for (auto& chunk : arena.chunks) {
      match_arena_.push_back(std::move(chunk));
    }
  } else {
#pragma omp parallel num_threads(threads)
    {
      ThreadArena arena;
      FlatHashSet64 seen_cuts;
      size_t local_matches = 0;

      for (int lvl = 1; lvl <= max_level; lvl++) {
        const auto& level_nodes = levels[lvl];
        const size_t n = level_nodes.size();
        if (n < 32) {
#pragma omp single
          {
            for (size_t k = 0; k < n; k++) {
              processNode(mappable_nodes[level_nodes[k]],
                          arena,
                          seen_cuts,
                          local_matches);
            }
          }
        } else {
#pragma omp for schedule(dynamic, 16)
          for (size_t k = 0; k < n; k++) {
            processNode(mappable_nodes[level_nodes[k]],
                        arena,
                        seen_cuts,
                        local_matches);
          }
        }
      }

#pragma omp critical
      {
        matches_total += local_matches;
        for (auto& chunk : arena.chunks) {
          match_arena_.push_back(std::move(chunk));
        }
      }
    }
  }

  debugPrint(logger_, utl::SYN, "cm", 1, "matches total = {}", matches_total);
}

float Mapping::refCut(const Literal& lit)
{
  if (!isMappable(lit.net())) {
    return 0.0f;
  }

  auto& pol = node(lit.net())->pol[!lit.isPositive()];
  auto [match, target] = pol.selected;
  assert(match != nullptr && target != nullptr);
  NPN localMap = target->via * match->npn;

  float sum = 0.0f;
  for (int i = 0; i < kCutMaximum && match->cut[i] != Net::sentinel(); i++) {
    Literal cutLit
        = Literal::withPolarity(match->cut[i], !localMap.input_complement[i]);
    Node* cutNode = node(cutLit.net());
    auto& cutPol = cutNode->pol[!cutLit.isPositive()];
    cutPol.map_fouts++;

    if (cutPol.map_fouts == 1) {
      if (isMappable(cutLit.net())) {
        auto [cutMatch, cutTarget] = cutPol.selected;
        assert(cutTarget != nullptr);
        sum += cutTarget->cell->area();
        sum += refCut(cutLit);
      } else if (cutLit.isNegative()) {
        sum += subject_.target_index->inverter->area();
      }
    }
  }
  return sum;
}

void Mapping::derefCut(const Literal& lit)
{
  if (!isMappable(lit.net())) {
    return;
  }

  auto& pol = node(lit.net())->pol[!lit.isPositive()];
  auto [match, target] = pol.selected;
  assert(match != nullptr && target != nullptr);
  NPN localMap = target->via * match->npn;

  for (int i = 0; i < kCutMaximum && match->cut[i] != Net::sentinel(); i++) {
    Literal cutLit
        = Literal::withPolarity(match->cut[i], !localMap.input_complement[i]);
    auto& cutPol = node(cutLit.net())->pol[!cutLit.isPositive()];
    cutPol.map_fouts--;
    assert(cutPol.map_fouts >= 0);

    if (cutPol.map_fouts == 0 && isMappable(cutLit.net())) {
      derefCut(cutLit);
    }
  }
}

float Mapping::refNode(const Literal& lit)
{
  if (lit.net().isConst()) {
    return 0.0f;
  }

  auto& pol = node(lit.net())->pol[!lit.isPositive()];
  pol.map_fouts++;
  if (pol.map_fouts == 1) {
    if (isMappable(lit.net())) {
      auto [match, target] = pol.selected;
      assert(target != nullptr);
      return target->cell->area() + refCut(lit);
    }
    if (lit.isNegative()) {
      return subject_.target_index->inverter->area();
    }
  }
  return 0.0f;
}

void Mapping::derefNode(const Literal& lit)
{
  if (lit.net().isConst()) {
    return;
  }

  auto& pol = node(lit.net())->pol[!lit.isPositive()];
  assert(pol.map_fouts >= 1);
  pol.map_fouts--;
  if (pol.map_fouts == 0 && isMappable(lit.net())) {
    derefCut(lit);
  }
}

float Mapping::walkSelection(const bool initial)
{
  if (!initial) {
    for (auto& primary_output : primary_outputs_) {
      derefNode(primary_output);
    }
  }

#ifndef NDEBUG
  for (auto& nd : nodes_) {
    assert(nd.pol[0].map_fouts == 0);
    assert(nd.pol[1].map_fouts == 0);
  }
#endif

  float area = 0.0f;
  for (auto& primary_output : primary_outputs_) {
    area += refNode(primary_output);
  }
  return area;
}

void Mapping::areaFlowRound(const float refs_blend, const bool initial)
{
  const float invArea = subject_.target_index->inverter->area();

  // Update flow_fouts
  for (auto& nd : nodes_) {
    for (auto& c : nd.pol) {
      const float blended
          = refs_blend * nd.fanouts + (1.0f - refs_blend) * c.map_fouts;
      c.flow_fouts = std::max(blended, 1.0f);
    }
  }

  subject_.graph.forEachNet([&](Net net, const Instance*, uint32_t) {
    Node* nd = node(net);

    if (!isMappable(net)) {
      // PI: normal polarity is free, inverted costs an inverter
      nd->pol[0].farea = 0.0f;
      nd->pol[1].farea = invArea / nd->pol[1].flow_fouts;
      return;
    }

    for (int C = 0; C < 2; C++) {
      float bestArea = 1.0e30f;
      ClassMatch* bestMatch = nullptr;
      const MapTarget* bestTarget = nullptr;

      for (int mi = 0; mi < nd->nmatches; mi++) {
        ClassMatch& m = nd->matches[mi];
        if (!m.target_range) {
          continue;
        }

        for (const auto& target :
             subject_.target_index->targetsAt(m.target_range)) {
          NPN localMap = target.via * m.npn;
          if (localMap.output_complement != (C != 0)) {
            continue;
          }

          float area = target.cell->area();
          bool feasible = true;
          for (int j = 0; j < kCutMaximum && m.cut[j] != Net::sentinel(); j++) {
            Literal cutLit = Literal::withPolarity(
                m.cut[j], !localMap.input_complement[j]);
            auto& cutPol = node(cutLit.net())->pol[!cutLit.isPositive()];
            if (isMappable(cutLit.net()) && cutPol.selected.first == nullptr) {
              feasible = false;
              break;
            }
            area += cutPol.farea;
          }

          if (!feasible) {
            continue;
          }
          area = std::min(area, 1.0e20f);

          if (area < bestArea) {
            bestArea = area;
            bestMatch = &m;
            bestTarget = &target;
          }
        }
      }

      Literal lit = Literal::withPolarity(net, C == 0);
      auto& pol = nd->pol[C];
      if (pol.map_fouts != 0 && bestMatch != nullptr
          && (pol.selected.first != bestMatch
              || pol.selected.second != bestTarget)) {
        derefCut(lit);
        pol.selected = {bestMatch, bestTarget};
        refCut(lit);
      } else {
        pol.selected = {bestMatch, bestTarget};
      }

      pol.farea = bestArea / pol.flow_fouts;
    }
  });

  const float area = walkSelection(/*initial=*/initial);
  debugPrint(logger_,
             utl::SYN,
             "cm",
             1,
             "area flow ({:.1f}): {:.1f}",
             refs_blend,
             area);
}

void Mapping::exactRound()
{
  subject_.graph.forEachNet([&](Net net, const Instance*, uint32_t) {
    Node* nd = node(net);

    if (!isMappable(net)) {
      return;
    }

    for (int C = 0; C < 2; C++) {
      const Literal lit = Literal::withPolarity(net, C == 0);
      auto& pol = nd->pol[C];

      if (pol.map_fouts != 0) {
        derefCut(lit);
      }

      float bestArea = 1.0e30f;
      ClassMatch* bestMatch = nullptr;
      const MapTarget* bestTarget = nullptr;

      for (int mi = 0; mi < nd->nmatches; mi++) {
        ClassMatch& m = nd->matches[mi];
        if (!m.target_range) {
          continue;
        }

        for (const auto& target :
             subject_.target_index->targetsAt(m.target_range)) {
          const NPN localMap = target.via * m.npn;
          if (localMap.output_complement != (C != 0)) {
            continue;
          }

          // Check feasibility
          bool feasible = true;
          for (int j = 0; j < kCutMaximum && m.cut[j] != Net::sentinel(); j++) {
            const Literal cutLit = Literal::withPolarity(
                m.cut[j], !localMap.input_complement[j]);
            const auto& cutPol = node(cutLit.net())->pol[!cutLit.isPositive()];
            if (isMappable(cutLit.net()) && cutPol.selected.first == nullptr) {
              feasible = false;
              break;
            }
          }
          if (!feasible) {
            continue;
          }

          // Temporarily select and measure exact area
          pol.selected = {&m, &target};
          float area = target.cell->area() + refCut(lit);
          area = std::min(area, 1.0e20f);
          derefCut(lit);

          if (area < bestArea) {
            bestArea = area;
            bestMatch = &m;
            bestTarget = &target;
          }
        }
      }

      pol.selected = {bestMatch, bestTarget};
      if (pol.map_fouts != 0) {
        refCut(lit);
      }
    }
  });

  const float area = walkSelection(/*initial=*/false);
  debugPrint(logger_, utl::SYN, "cm", 1, "exact: {:.1f}", area);
}

void Mapping::integrate()
{
  std::vector<Net> complements(nodes_.size(), Net::sentinel());
  auto& index = subject_.target_index;
  auto& g = subject_.graph;

  complements[Graph::netId(Net::zero())] = Net::one();
  complements[Graph::netId(Net::undef())] = Net::one();
  complements[Graph::netId(Net::one())] = Net::zero();

  subject_.graph.forEachNet([&](Net net, const Instance*, uint32_t) {
    if (net.isConst()) {
      return;
    }

    if (!isMappable(net)) {
      // PI: create inverter if the inverted polarity is needed
      auto& inv = node(net)->pol[1];
      if (inv.map_fouts) {
        Bundle inv_out = g.add<Target>(index->inverter, Bundle(net));
        complements[Graph::netId(net)] = inv_out[0];
      }
      return;
    }

    for (int C = 0; C < 2; C++) {
      auto& pol = node(net)->pol[C];
      if (pol.map_fouts == 0) {
        continue;
      }

      auto [match, target] = pol.selected;
      assert(match != nullptr && target != nullptr);
      NPN localMap = (target->via * match->npn).inv();

      // Build input bundle
      int ninputs = match->npn.ninputs();
      std::vector<Net> inputNets;
      inputNets.reserve(ninputs);
      for (int i = 0; i < ninputs; i++) {
        Net inet = match->cut[localMap.permutation[i]];
        if (localMap.input_complement[i]) {
          Net cnet = complements[Graph::netId(inet)];
          assert(cnet != Net::sentinel());
          inet = cnet;
        }
        inputNets.push_back(inet);
      }

      Bundle inputs = Bundle::fromVec(std::move(inputNets));
      const Bundle out = g.add<Target>(target->cell, std::move(inputs));
      if (C == 0) {
        g.forceReplace(BundleView(net), BundleView(out[0]));
      } else {
        complements[Graph::netId(net)] = out[0];
      }
    }

    // If the signal only exists inverted in the mapping, add an inverter back
    // for the sake of naming
    if (node(net)->pol[1].map_fouts && !node(net)->pol[0].map_fouts) {
      Net cnet = complements[Graph::netId(net)];
      assert(cnet != Net::sentinel());
      g.forceReplace(net, g.add<Not>(cnet));
    }
  });

  // Primary output fixups: replace original Not outputs with the mapped
  // complement
  for (auto [underlying, original] : primary_output_fixups_) {
    assert(std::find(primary_outputs_.begin(),
                     primary_outputs_.end(),
                     underlying)
           != primary_outputs_.end());  // `underlying` is a primary output
    assert(node(underlying.net())->pol[!underlying.isPositive()].map_fouts
           != 0);  // `underlying` exists in the mapping
    if (underlying.isNegative()) {
      Net cnet = complements[Graph::netId(underlying.net())];
      assert(cnet != Net::sentinel());
      subject_.graph.forceReplace(BundleView(original), BundleView(cnet));
    } else {
      subject_.graph.forceReplace(BundleView(original),
                                  BundleView(underlying.net()));
    }
  }

  Net high = Net::zero();
  Net low = Net::one();

  if (index->tie_low.first == index->tie_high.first) {
    Bundle tie_out = g.add<Target>(index->tie_low.first, Bundle());
    high = tie_out[index->tie_high.second];
    low = tie_out[index->tie_low.second];
  } else {
    high = g.add<Target>(index->tie_high.first,
                         Bundle())[index->tie_high.second];
    low = g.add<Target>(index->tie_low.first, Bundle())[index->tie_low.second];
  }

  subject_.graph.forEachInstance([&](const Instance* inst) {
    if (inst->is<Target>() || inst->is<Output>()) {
      const_cast<Instance*>(inst)->visitMut([&](Net& fanin) {
        if (fanin.isConst()) {
          if (fanin == Net::one()) {
            fanin = high;
          } else {
            fanin = low;
          }
        }
      });
    }
  });
}

}  // namespace cm

void mapCombinationals(Graph& g,
                       sta::Network* network,
                       utl::Logger* logger,
                       const Synthesis& syn)
{
  g.normalize();

  auto index = std::make_shared<cm::TargetIndex>();
  cm::buildIndex(network, *index, logger, syn);

  if (!index->inverter) {
    logger->error(utl::SYN, 16, "mapCombinationals: no inverter cell found");
    return;
  }

  if (!index->tie_low.first || !index->tie_high.first) {
    logger->error(utl::SYN, 1017, "mapCombinationals: no tie cells found");
    return;
  }

  g.normalize();

  cm::Mapping state{logger, {.target_index = index, .graph = g}};
  state.collectPrimaryOutputs();
  state.computeFanouts();
  state.prepareMatches(/*npriority_cuts=*/64,
                       /*nmatches_max=*/16,
                       /*max_cut_len=*/6,
                       syn.threadCount());

  state.areaFlowRound(1.0f, /*initial=*/true);
  state.areaFlowRound(0.5f);
  state.areaFlowRound(0.2f);
  state.areaFlowRound(0.0f);
  state.exactRound();
  state.exactRound();
  state.exactRound();
  state.integrate();

  logger->info(utl::SYN, 17, "mapCombinationals: done");
  g.normalize();
}

}  // namespace syn
