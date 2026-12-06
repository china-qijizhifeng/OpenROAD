// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "odb/dbBlockCallBackObj.h"
#include "odb/geom.h"

namespace odb {

class dbBlock;
class dbBTerm;
class dbInst;
class dbITerm;
class dbMaster;
class dbNet;
class dbPlacementStatus;
class dbWire;

// Bitmask categorizing atomic mutations captured by dbDeltaBus.
enum class DeltaMask : uint32_t
{
  kNone = 0u,
  kPlacement = 1u << 0,     // Instance origin, orientation, or placement status
  kMasterSwap = 1u << 1,    // Instance master replacement (resize / Vt swap)
  kConnectivity = 1u << 2,  // Inst/net lifecycle, pin connect/disconnect, merge
  kPinAccess = 1u << 3,     // ITerm preferred access points updated
  kGlobalRoute = 1u << 4,   // Global route guides or routing topology changed
  kDetailRoute = 1u << 5,   // Detailed route wires/vias created or modified
  kParasitics = 1u << 6,    // Extracted or estimated RC parasitics invalidated
  kClockSpec = 1u << 7,     // Clock tree topology or useful-skew target updated
  kAll = 0xFFFFFFFFu,
};

constexpr uint32_t toMask(const DeltaMask flag)
{
  return static_cast<uint32_t>(flag);
}

constexpr uint32_t operator|(const DeltaMask lhs, const DeltaMask rhs)
{
  return toMask(lhs) | toMask(rhs);
}

constexpr uint32_t operator|(const uint32_t lhs, const DeltaMask rhs)
{
  return lhs | toMask(rhs);
}

constexpr bool hasDelta(const uint32_t mask, const DeltaMask flag)
{
  return (mask & toMask(flag)) != 0u;
}

// Canonical, deterministically ordered batch of ODB mutations between two
// epochs. All ID vectors are strictly sorted ascending and deduplicated by
// canonical ODB dbId so downstream subscribers observe bit-exact order
// regardless of heap pointer layout.
struct ChangeSet
{
  uint64_t from_epoch = 0;
  uint64_t to_epoch = 0;
  uint32_t mask = 0;

  std::vector<uint32_t> dirty_inst_ids;
  std::vector<uint32_t> dirty_net_ids;
  std::vector<uint32_t> created_inst_ids;
  std::vector<uint32_t> destroyed_inst_ids;
  std::vector<uint32_t> created_net_ids;
  std::vector<uint32_t> destroyed_net_ids;
  std::vector<Rect> dirty_bboxes;

  bool empty() const
  {
    return mask == 0u && dirty_inst_ids.empty() && dirty_net_ids.empty()
           && created_inst_ids.empty() && destroyed_inst_ids.empty()
           && created_net_ids.empty() && destroyed_net_ids.empty()
           && dirty_bboxes.empty();
  }
};

// Subscriber interface for incremental engines consuming flushed ChangeSets.
class IDeltaSubscriber
{
 public:
  virtual ~IDeltaSubscriber() = default;
  virtual uint32_t interestMask() const = 0;
  virtual void onDeltaFlush(const ChangeSet& delta) = 0;
};

// Structured atomic event bus layered on odb::dbBlockCallBackObj.
//
// Captures ODB mutations, aggregates canonical sorted IDs and spatial bounding
// boxes, tracks monotonic epochs, and dispatches filtered ChangeSets to
// registered subscribers in deterministic registration order on flush().
class dbDeltaBus : public dbBlockCallBackObj
{
 public:
  dbDeltaBus() = default;
  explicit dbDeltaBus(dbBlock* block);
  ~dbDeltaBus() override;

  dbDeltaBus(const dbDeltaBus&) = delete;
  dbDeltaBus& operator=(const dbDeltaBus&) = delete;

  void attach(dbBlock* block);
  void detach();
  dbBlock* block() const { return block_; }

  void addSubscriber(IDeltaSubscriber* subscriber);
  void removeSubscriber(IDeltaSubscriber* subscriber);

  uint64_t epoch() const { return epoch_; }
  bool hasPending() const;

  // Canonicalizes pending changes, advances epoch if non-empty, dispatches to
  // interested subscribers, clears pending buffers, and returns the ChangeSet.
  ChangeSet flush();

  // Explicit engine-emitted invalidation hooks for non-callback state.
  void markInstDirty(uint32_t inst_id, uint32_t mask);
  void markNetDirty(uint32_t net_id, uint32_t mask);
  void markGlobalRouteDirty(dbNet* net);
  void markDetailRouteDirty(dbNet* net);
  void markParasiticsDirty(dbNet* net);
  void markClockSpecDirty(dbNet* net);
  void addDirtyBBox(const Rect& bbox);

  // Nested transaction capture frames: tracks every inst/net ID and mask bit
  // mutated inside an active transaction scope even across intermediate
  // flush() calls, enabling exact state re-sync on rollback (including fields
  // restored directly by dbJournal::undo without firing ODB callbacks).
  struct TxCapture
  {
    uint32_t mask = 0;
    std::vector<uint32_t> inst_ids;
    std::vector<uint32_t> net_ids;
  };
  void pushTxCapture();
  // Merges the top capture frame into its enclosing frame (if any) on commit.
  void commitTxCapture();
  // Pops and returns the canonicalized capture frame on rollback.
  TxCapture popTxCapture();

  // --- dbBlockCallBackObj overrides ---
  void inDbInstCreate(dbInst* inst) override;
  void inDbInstDestroy(dbInst* inst) override;
  void inDbInstPlacementStatusBefore(dbInst* inst,
                                     const dbPlacementStatus& status) override;
  void inDbInstSwapMasterBefore(dbInst* inst, dbMaster* master) override;
  void inDbInstSwapMasterAfter(dbInst* inst) override;
  void inDbPreMoveInst(dbInst* inst) override;
  void inDbPostMoveInst(dbInst* inst) override;

  void inDbNetCreate(dbNet* net) override;
  void inDbNetDestroy(dbNet* net) override;
  void inDbNetPostMerge(dbNet* dst, dbNet* src) override;
  void inDbNetPostGuideRestore(dbNet* net) override;

  void inDbITermPostConnect(dbITerm* iterm) override;
  void inDbITermPostDisconnect(dbITerm* iterm, dbNet* net) override;
  void inDbITermPostSetAccessPoints(dbITerm* iterm) override;

  void inDbBTermPostConnect(dbBTerm* bterm) override;
  void inDbBTermPostDisConnect(dbBTerm* bterm, dbNet* net) override;

  void inDbWireCreate(dbWire* wire) override;
  void inDbWireDestroy(dbWire* wire) override;
  void inDbWirePostModify(dbWire* wire) override;
  void inDbWirePostAttach(dbWire* wire) override;
  void inDbWirePostDetach(dbWire* wire, dbNet* net) override;
  void inDbWirePostAppend(dbWire* src, dbWire* dst) override;
  void inDbWirePostCopy(dbWire* src, dbWire* dst) override;

 private:
  void recordInst(uint32_t inst_id, uint32_t mask);
  void recordNet(uint32_t net_id, uint32_t mask);
  void recordInstConnectedNets(dbInst* inst, uint32_t mask);
  void recordInstBBox(dbInst* inst);
  void recordWire(dbWire* wire);

  static void canonicalizeIds(std::vector<uint32_t>& ids);
  static void canonicalizeRects(std::vector<Rect>& rects);

  dbBlock* block_ = nullptr;
  uint64_t epoch_ = 0;

  uint32_t pending_mask_ = 0;
  std::vector<uint32_t> pending_dirty_insts_;
  std::vector<uint32_t> pending_dirty_nets_;
  std::vector<uint32_t> pending_created_insts_;
  std::vector<uint32_t> pending_destroyed_insts_;
  std::vector<uint32_t> pending_created_nets_;
  std::vector<uint32_t> pending_destroyed_nets_;
  std::vector<Rect> pending_bboxes_;

  std::vector<TxCapture> tx_captures_;
  std::vector<IDeltaSubscriber*> subscribers_;
};

}  // namespace odb
