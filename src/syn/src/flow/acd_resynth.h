// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "flow/acd.h"
#include "flow/target_index.h"

namespace odb {
class dbInst;
class dbITerm;
}  // namespace odb

namespace utl {
class Logger;
}  // namespace utl

namespace rsz {
class Resizer;
}

namespace syn {

class Synthesis;

namespace acd {

struct PinIdLess
{
  sta::dbNetwork* network = nullptr;

  bool operator()(const sta::Pin* a, const sta::Pin* b) const
  {
    return network->id(a) < network->id(b);
  }
};

// The drivers a cut is built out of (used for commit() over the whole design)
using ConePins = std::set<const sta::Pin*, PinIdLess>;

// Inline-storage small containers for per-cut enumeration state. Cuts hold at
// most max_cells (~20) drivers and max_intermediate_leaves (~8) leaves, so
// inline stack buffers eliminate tens of millions of heap allocations per run
// while preserving exact PinIdLess deterministic ordering.
class SmallPinVec
{
 public:
  static constexpr size_t kInline = 16;

  SmallPinVec() = default;
  SmallPinVec(std::initializer_list<const sta::Pin*> init)
  {
    for (const sta::Pin* p : init) {
      push_back(p);
    }
  }
  SmallPinVec(const SmallPinVec& other) : size_(other.size_)
  {
    if (other.overflow_.empty()) {
      std::copy_n(other.inline_.data(), size_, inline_.data());
    } else {
      overflow_ = other.overflow_;
    }
  }
  SmallPinVec& operator=(const SmallPinVec& other)
  {
    if (this != &other) {
      size_ = other.size_;
      if (other.overflow_.empty()) {
        overflow_.clear();
        std::copy_n(other.inline_.data(), size_, inline_.data());
      } else {
        overflow_ = other.overflow_;
      }
    }
    return *this;
  }

  size_t size() const { return size_; }
  const sta::Pin* operator[](const size_t i) const { return data()[i]; }
  const sta::Pin* const* data() const
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }
  const sta::Pin** data()
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }
  const sta::Pin* const* begin() const { return data(); }
  const sta::Pin* const* end() const { return data() + size_; }

  void push_back(const sta::Pin* p)
  {
    if (overflow_.empty()) {
      if (size_ < kInline) {
        inline_[size_++] = p;
        return;
      }
      overflow_.assign(inline_.begin(), inline_.end());
    }
    overflow_.push_back(p);
    size_++;
  }

  void eraseAt(const size_t idx)
  {
    assert(idx < size_);
    const sta::Pin** ptr = data();
    for (size_t i = idx + 1; i < size_; i++) {
      ptr[i - 1] = ptr[i];
    }
    size_--;
    if (!overflow_.empty()) {
      overflow_.pop_back();
    }
  }

  void eraseValue(const sta::Pin* p)
  {
    const sta::Pin* const* ptr = data();
    for (size_t i = 0; i < size_; i++) {
      if (ptr[i] == p) {
        eraseAt(i);
        return;
      }
    }
  }

  std::vector<const sta::Pin*> toVector() const
  {
    return std::vector<const sta::Pin*>(begin(), end());
  }

 private:
  std::array<const sta::Pin*, kInline> inline_{};
  std::vector<const sta::Pin*> overflow_;
  size_t size_ = 0;
};

class SmallPinSet
{
 public:
  static constexpr size_t kInline = 32;
  struct Entry
  {
    uint32_t id = 0;
    const sta::Pin* pin = nullptr;
  };

  SmallPinSet() = default;
  SmallPinSet(const SmallPinSet& other) : size_(other.size_)
  {
    if (other.overflow_.empty()) {
      std::copy_n(other.inline_.data(), size_, inline_.data());
    } else {
      overflow_ = other.overflow_;
    }
  }
  SmallPinSet& operator=(const SmallPinSet& other)
  {
    if (this != &other) {
      size_ = other.size_;
      if (other.overflow_.empty()) {
        overflow_.clear();
        std::copy_n(other.inline_.data(), size_, inline_.data());
      } else {
        overflow_ = other.overflow_;
      }
    }
    return *this;
  }

  bool count(const sta::Pin* pin) const
  {
    const Entry* ptr = data();
    for (size_t i = 0; i < size_; i++) {
      if (ptr[i].pin == pin) {
        return true;
      }
    }
    return false;
  }

  void insert(const sta::Pin* pin, const uint32_t id)
  {
    Entry* ptr = data();
    size_t pos = 0;
    while (pos < size_ && ptr[pos].id < id) {
      pos++;
    }
    if (pos < size_ && ptr[pos].id == id) {
      return;
    }
    if (overflow_.empty()) {
      if (size_ < kInline) {
        for (size_t i = size_; i > pos; i--) {
          inline_[i] = inline_[i - 1];
        }
        inline_[pos] = Entry{.id = id, .pin = pin};
        size_++;
        return;
      }
      overflow_.assign(inline_.begin(), inline_.end());
    }
    overflow_.insert(overflow_.begin() + pos, Entry{.id = id, .pin = pin});
    size_++;
  }

  const Entry* data() const
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }
  Entry* data()
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }
  const Entry* begin() const { return data(); }
  const Entry* end() const { return data() + size_; }

 private:
  std::array<Entry, kInline> inline_{};
  std::vector<Entry> overflow_;
  size_t size_ = 0;
};

class SmallPinIntMap
{
 public:
  static constexpr size_t kInline = 32;
  struct Entry
  {
    const sta::Pin* pin = nullptr;
    int val = 0;
  };

  SmallPinIntMap() = default;
  SmallPinIntMap(const SmallPinIntMap& other) : size_(other.size_)
  {
    if (other.overflow_.empty()) {
      std::copy_n(other.inline_.data(), size_, inline_.data());
    } else {
      overflow_ = other.overflow_;
    }
  }
  SmallPinIntMap& operator=(const SmallPinIntMap& other)
  {
    if (this != &other) {
      size_ = other.size_;
      if (other.overflow_.empty()) {
        overflow_.clear();
        std::copy_n(other.inline_.data(), size_, inline_.data());
      } else {
        overflow_ = other.overflow_;
      }
    }
    return *this;
  }

  const int* find(const sta::Pin* pin) const
  {
    const Entry* ptr = data();
    for (size_t i = 0; i < size_; i++) {
      if (ptr[i].pin == pin) {
        return &ptr[i].val;
      }
    }
    return nullptr;
  }

  int at(const sta::Pin* pin) const
  {
    const int* p = find(pin);
    assert(p != nullptr);
    return *p;
  }

  int getOrZero(const sta::Pin* pin) const
  {
    const int* p = find(pin);
    return p ? *p : 0;
  }

  int& operator[](const sta::Pin* pin)
  {
    Entry* ptr = data();
    for (size_t i = 0; i < size_; i++) {
      if (ptr[i].pin == pin) {
        return ptr[i].val;
      }
    }
    if (overflow_.empty()) {
      if (size_ < kInline) {
        inline_[size_] = Entry{.pin = pin, .val = 0};
        return inline_[size_++].val;
      }
      overflow_.assign(inline_.begin(), inline_.end());
    }
    overflow_.push_back(Entry{.pin = pin, .val = 0});
    size_++;
    return overflow_.back().val;
  }

 private:
  const Entry* data() const
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }
  Entry* data()
  {
    return overflow_.empty() ? inline_.data() : overflow_.data();
  }

  std::array<Entry, kInline> inline_{};
  std::vector<Entry> overflow_;
  size_t size_ = 0;
};

class Resynthesis : public sta::dbStaState
{
 public:
  Resynthesis(utl::Logger* logger,
              sta::dbSta* sta,
              rsz::Resizer* resizer,
              Synthesis* synthesis);
  ~Resynthesis();
  void init();

  void resynthesize(int max_leaves,
                    int max_intermediate_leaves,
                    int max_cells,
                    int max_outerfans,
                    bool exclude_buffers,
                    bool allow_lateral,
                    float timing_opt_effort,
                    bool apply,
                    int max_heads = 0);
  void resynthesizePin(const sta::Pin* head);

  // Put the substitutions found in place of the logic they stand for.
  void commit();

  // Print where the work went
  void reportStats();

 private:
  // Number of pins loading the net driven by `pin`.
  int nusers(const sta::Pin* pin);

  // View `pin` as an instance output, or null if it is a top-level port.
  odb::dbITerm* asDriverITerm(const sta::Pin* pin);

  // The sole driver of the net attached to `input`, or null if the net is
  // absent or has no single driver.
  const sta::Pin* driverOf(odb::dbITerm* input);

  // The second output of `driver`'s instance, or null if it has just the one.
  const sta::Pin* siblingOutput(odb::dbITerm* driver);
  bool isMultiOutput(const sta::Pin* pin);

  // Is `pin` expanded into the cone with its whole fanout inside the mffc?
  bool containedInMffc(const SmallPinSet& drivers_in_cone,
                       const SmallPinIntMap& mffc_users,
                       const sta::Pin* pin);

  // Would `pin`'s gate be left dead behind by the cut?
  bool entersMffc(const SmallPinSet& drivers_in_cone,
                  const SmallPinIntMap& mffc_users,
                  const sta::Pin* pin);

  // Pull `pin`'s gate into the mffc, and recursively any of its fanins which
  // are only kept alive by it.
  void refMffc(const SmallPinSet& drivers_in_cone,
               int& mffc_size,
               SmallPinIntMap& mffc_users,
               const sta::Pin* pin);

  bool expandableDriver(odb::dbITerm* driver);

  // Take in gates below the cut for as long as that brings its output count
  // down.  Grows the cone; leaves and outputs move with it.
  void expandForward(SmallPinVec& leaves,
                     SmallPinSet& drivers_in_cone,
                     SmallPinIntMap& cut_users,
                     int& ngates,
                     int& nouterfans);
  bool takeInOneGate(SmallPinVec& leaves,
                     SmallPinSet& drivers_in_cone,
                     SmallPinIntMap& cut_users,
                     int& ngates,
                     int& nouterfans);

  // Take `g` in if it accounts for two or more of the cut's outputs.
  bool takeInGate(odb::dbInst* g,
                  SmallPinVec& leaves,
                  SmallPinSet& drivers_in_cone,
                  SmallPinIntMap& cut_users,
                  int& ngates,
                  int& nouterfans);

  // Recover the cone instances in a deterministic order, pick out the drivers
  // which are outputs of the cut, and describe the cut as a `GateNetwork` over
  // `leaves`.
  void collectCone(const SmallPinVec& leaves,
                   const SmallPinSet& drivers_in_cone,
                   const SmallPinIntMap& cut_users,
                   std::vector<odb::dbInst*>& cone,
                   std::vector<const sta::Pin*>& roots,
                   GateNetwork& net);

  void expandCut(int wedge,
                 SmallPinVec leaves,
                 int ngates,
                 int mffc_size,
                 int nouterfans,
                 SmallPinSet drivers_in_cone,
                 SmallPinIntMap cut_users,
                 SmallPinIntMap mffc_users);

  // Total cell area `net` is built from.
  float networkArea(const GateNetwork& net);

  // Render `net` onto a single line for debug output.
  std::string formatGateNetwork(const GateNetwork& net,
                                const std::vector<const sta::Pin*>& leaves);

  void evaluateCut(const std::vector<const sta::Pin*>& roots,
                   const std::vector<const sta::Pin*>& leaves,
                   const std::vector<odb::dbInst*>& cone,
                   const GateNetwork& net,
                   int mffc_size);

  struct Substitution
  {
    std::vector<const sta::Pin*> leaves;
    GateNetwork original;
    GateNetwork replacement;
    float gain;
  };

  struct CutTask
  {
    size_t head_idx = 0;
    std::vector<const sta::Pin*> leaves;
    GateNetwork orig_net;
    SynthesisProblem problem;
    float orig_slack = 0.0f;
    int mffc_size = 0;
    size_t cone_size = 0;
  };

  void flushPendingCuts();

  // Build `s.replacement` into the netlist and note the drivers it obsoletes.
  bool applySubstitution(const Substitution& s, ConePins& obsoleted);
  // Per-head best substitutions indexed by `active_heads_` position
  std::vector<const sta::Pin*> active_heads_;
  std::vector<std::optional<Substitution>> head_best_;
  size_t current_head_idx_ = 0;
  std::vector<CutTask> pending_cuts_;
  static constexpr size_t kCutBatchSize = 512;
  // One per pin that had anything worth doing, over the whole run
  std::vector<Substitution> substitutions_;

  utl::Logger* logger_ = nullptr;
  sta::dbNetwork* db_network_ = nullptr;
  rsz::Resizer* resizer_ = nullptr;
  Synthesis* synthesis_ = nullptr;

  // Pin the current enumeration is rooted at
  const sta::Pin* head_ = nullptr;

  const sta::Scene* corner_ = nullptr;
  // Input slew delay estimation assumes, indexed by sta::RiseFall
  float fixed_slew_[2] = {0.0f, 0.0f};
  // Cells `synthesize` gets to build out of
  cm::TargetIndex index_;
  // Kept across `synthesize` calls: the matches carry over between cuts
  std::optional<MatchCache> match_cache_;
  std::vector<MatchCache> thread_caches_;
  int num_threads_ = 1;
  DelayEstimationParameters dparams_;
  // Slack has to improve by at least this much to be worth anything
  float epsilon_ = 0.0f;
  // Worst slack in the design, which criticality is measured against
  float wns_ = 0.0f;

  // Counts up to keep the names of what we build apart
  int made_ = 0;

  // Where the work goes.  Reported at the end of a `resynthesize` call.
  struct Stats
  {
    long long heads = 0;
    long long expansions = 0;     // expandCut calls
    long long cuts = 0;           // cuts that reached evaluateCut
    long long syntheses = 0;      // synthesize calls
    long long forward_scans = 0;  // takeInOneGate calls
    long long taken_in = 0;       // gates taken in from below
    long long explores = 0;       // branch-and-bound nodes across all syntheses
    long long worst_explore = 0;  // most any one synthesize took
    double t_sta = 0;
    double t_enumerate = 0;
    double t_forward = 0;
    double t_cut_timing = 0;
    double t_synthesize = 0;
    double t_slack = 0;
    double t_commit = 0;
  };
  Stats stats_;

  // Control for area/slack trade-off; determines how much area is a unit of
  // slack improvement worth
  int max_heads_ = 0;
  float timing_opt_effort_ = 0;
  // Set for the duration of a `resynthesize` call
  int max_leaves_ = 0;
  int max_intermediate_leaves_ = 0;
  int max_cells_ = 0;
  // Outputs a cut may have on the way, before taking gates in from below
  // brings the count down.  The final cut still has to be within two.
  int max_outerfans_ = 0;
  bool exclude_buffers_ = false;
  // Let the search factor out intermediates which don't reduce the variable
  // count.  Finds decompositions nothing else will, at a steep price: it is
  // the bulk of the search's work.
  bool allow_lateral_ = false;
};

}  // namespace acd
}  // namespace syn
