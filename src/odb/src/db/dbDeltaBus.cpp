// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "odb/dbDeltaBus.h"

#include <algorithm>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

#include "odb/db.h"
#include "odb/geom.h"

namespace odb {

dbDeltaBus::dbDeltaBus(dbBlock* block)
{
  attach(block);
}

dbDeltaBus::~dbDeltaBus()
{
  detach();
}

void dbDeltaBus::attach(dbBlock* block)
{
  if (block_ == block) {
    return;
  }
  detach();
  if (block != nullptr) {
    addOwner(block);
    block_ = block;
  }
}

void dbDeltaBus::detach()
{
  if (block_ != nullptr) {
    removeOwner();
    block_ = nullptr;
  }
}

void dbDeltaBus::addSubscriber(IDeltaSubscriber* subscriber)
{
  if (subscriber == nullptr) {
    return;
  }
  if (std::find(subscribers_.begin(), subscribers_.end(), subscriber)
      == subscribers_.end()) {
    subscribers_.push_back(subscriber);
  }
}

void dbDeltaBus::removeSubscriber(IDeltaSubscriber* subscriber)
{
  subscribers_.erase(
      std::remove(subscribers_.begin(), subscribers_.end(), subscriber),
      subscribers_.end());
}

bool dbDeltaBus::hasPending() const
{
  return pending_mask_ != 0u || !pending_dirty_insts_.empty()
         || !pending_dirty_nets_.empty() || !pending_created_insts_.empty()
         || !pending_destroyed_insts_.empty() || !pending_created_nets_.empty()
         || !pending_destroyed_nets_.empty() || !pending_bboxes_.empty();
}

void dbDeltaBus::canonicalizeIds(std::vector<uint32_t>& ids)
{
  std::sort(ids.begin(), ids.end());
  ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
}

void dbDeltaBus::canonicalizeRects(std::vector<Rect>& rects)
{
  auto rect_less = [](const Rect& a, const Rect& b) {
    return std::make_tuple(a.xMin(), a.yMin(), a.xMax(), a.yMax())
           < std::make_tuple(b.xMin(), b.yMin(), b.xMax(), b.yMax());
  };
  std::sort(rects.begin(), rects.end(), rect_less);
  rects.erase(std::unique(rects.begin(), rects.end()), rects.end());
}

ChangeSet dbDeltaBus::flush()
{
  ChangeSet delta;
  delta.from_epoch = epoch_;
  if (!hasPending()) {
    delta.to_epoch = epoch_;
    return delta;
  }

  ++epoch_;
  delta.to_epoch = epoch_;
  delta.mask = pending_mask_;
  delta.dirty_inst_ids = std::move(pending_dirty_insts_);
  delta.dirty_net_ids = std::move(pending_dirty_nets_);
  delta.created_inst_ids = std::move(pending_created_insts_);
  delta.destroyed_inst_ids = std::move(pending_destroyed_insts_);
  delta.created_net_ids = std::move(pending_created_nets_);
  delta.destroyed_net_ids = std::move(pending_destroyed_nets_);
  delta.dirty_bboxes = std::move(pending_bboxes_);

  pending_mask_ = 0u;
  pending_dirty_insts_.clear();
  pending_dirty_nets_.clear();
  pending_created_insts_.clear();
  pending_destroyed_insts_.clear();
  pending_created_nets_.clear();
  pending_destroyed_nets_.clear();
  pending_bboxes_.clear();

  canonicalizeIds(delta.dirty_inst_ids);
  canonicalizeIds(delta.dirty_net_ids);
  canonicalizeIds(delta.created_inst_ids);
  canonicalizeIds(delta.destroyed_inst_ids);
  canonicalizeIds(delta.created_net_ids);
  canonicalizeIds(delta.destroyed_net_ids);
  canonicalizeRects(delta.dirty_bboxes);

  // Snapshot subscriber list so re-entrant unregistration cannot invalidate
  // iteration.
  const std::vector<IDeltaSubscriber*> subscribers = subscribers_;
  for (IDeltaSubscriber* sub : subscribers) {
    if (sub != nullptr && (sub->interestMask() & delta.mask) != 0u) {
      sub->onDeltaFlush(delta);
    }
  }
  return delta;
}

void dbDeltaBus::markInstDirty(const uint32_t inst_id, const uint32_t mask)
{
  recordInst(inst_id, mask);
}

void dbDeltaBus::markNetDirty(const uint32_t net_id, const uint32_t mask)
{
  recordNet(net_id, mask);
}

void dbDeltaBus::markGlobalRouteDirty(dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kGlobalRoute));
  }
}

void dbDeltaBus::markDetailRouteDirty(dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kDetailRoute));
  }
}

void dbDeltaBus::markParasiticsDirty(dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kParasitics));
  }
}

void dbDeltaBus::markClockSpecDirty(dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kClockSpec));
  }
}

void dbDeltaBus::addDirtyBBox(const Rect& bbox)
{
  if (!bbox.isInverted() && (bbox.dx() > 0 || bbox.dy() > 0)) {
    pending_bboxes_.push_back(bbox);
  }
}

void dbDeltaBus::pushTxCapture()
{
  tx_captures_.emplace_back();
}

void dbDeltaBus::commitTxCapture()
{
  if (tx_captures_.empty()) {
    return;
  }
  TxCapture child = std::move(tx_captures_.back());
  tx_captures_.pop_back();
  if (!tx_captures_.empty()) {
    TxCapture& parent = tx_captures_.back();
    parent.mask |= child.mask;
    parent.inst_ids.insert(
        parent.inst_ids.end(), child.inst_ids.begin(), child.inst_ids.end());
    parent.net_ids.insert(
        parent.net_ids.end(), child.net_ids.begin(), child.net_ids.end());
  }
}

dbDeltaBus::TxCapture dbDeltaBus::popTxCapture()
{
  TxCapture frame;
  if (tx_captures_.empty()) {
    return frame;
  }
  frame = std::move(tx_captures_.back());
  tx_captures_.pop_back();
  canonicalizeIds(frame.inst_ids);
  canonicalizeIds(frame.net_ids);
  return frame;
}

void dbDeltaBus::recordInst(const uint32_t inst_id, const uint32_t mask)
{
  pending_mask_ |= mask;
  pending_dirty_insts_.push_back(inst_id);
  if (!tx_captures_.empty()) {
    tx_captures_.back().mask |= mask;
    tx_captures_.back().inst_ids.push_back(inst_id);
  }
}

void dbDeltaBus::recordNet(const uint32_t net_id, const uint32_t mask)
{
  pending_mask_ |= mask;
  pending_dirty_nets_.push_back(net_id);
  if (!tx_captures_.empty()) {
    tx_captures_.back().mask |= mask;
    tx_captures_.back().net_ids.push_back(net_id);
  }
}

void dbDeltaBus::recordInstConnectedNets(dbInst* inst, const uint32_t mask)
{
  if (inst == nullptr) {
    return;
  }
  for (dbITerm* iterm : inst->getITerms()) {
    if (dbNet* net = iterm->getNet()) {
      recordNet(net->getId(), mask);
    }
  }
}

void dbDeltaBus::recordInstBBox(dbInst* inst)
{
  if (inst == nullptr || !inst->isPlaced()) {
    return;
  }
  if (dbBox* box = inst->getBBox()) {
    addDirtyBBox(box->getBox());
  }
}

void dbDeltaBus::recordWire(dbWire* wire)
{
  if (wire != nullptr) {
    if (dbNet* net = wire->getNet()) {
      recordNet(net->getId(), toMask(DeltaMask::kDetailRoute));
    } else {
      pending_mask_ |= toMask(DeltaMask::kDetailRoute);
    }
  }
}

void dbDeltaBus::inDbInstCreate(dbInst* inst)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = DeltaMask::kConnectivity | DeltaMask::kPlacement;
  pending_created_insts_.push_back(inst->getId());
  recordInst(inst->getId(), mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbInstDestroy(dbInst* inst)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = DeltaMask::kConnectivity | DeltaMask::kPlacement;
  pending_destroyed_insts_.push_back(inst->getId());
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbInstPlacementStatusBefore(dbInst* inst,
                                               const dbPlacementStatus&)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kPlacement);
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbInstSwapMasterBefore(dbInst* inst, dbMaster*)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kMasterSwap);
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbInstSwapMasterAfter(dbInst* inst)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kMasterSwap);
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbPreMoveInst(dbInst* inst)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kPlacement);
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbPostMoveInst(dbInst* inst)
{
  if (inst == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kPlacement);
  recordInst(inst->getId(), mask);
  recordInstConnectedNets(inst, mask);
  recordInstBBox(inst);
}

void dbDeltaBus::inDbNetCreate(dbNet* net)
{
  if (net == nullptr) {
    return;
  }
  pending_created_nets_.push_back(net->getId());
  recordNet(net->getId(), toMask(DeltaMask::kConnectivity));
}

void dbDeltaBus::inDbNetDestroy(dbNet* net)
{
  if (net == nullptr) {
    return;
  }
  pending_destroyed_nets_.push_back(net->getId());
  recordNet(net->getId(), toMask(DeltaMask::kConnectivity));
}

void dbDeltaBus::inDbNetPostMerge(dbNet* dst, dbNet* src)
{
  if (dst != nullptr) {
    recordNet(dst->getId(), toMask(DeltaMask::kConnectivity));
  }
  if (src != nullptr) {
    recordNet(src->getId(), toMask(DeltaMask::kConnectivity));
  }
}

void dbDeltaBus::inDbNetPostGuideRestore(dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kGlobalRoute));
  }
}

void dbDeltaBus::inDbITermPostConnect(dbITerm* iterm)
{
  if (iterm == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kConnectivity);
  if (dbInst* inst = iterm->getInst()) {
    recordInst(inst->getId(), mask);
  }
  if (dbNet* net = iterm->getNet()) {
    recordNet(net->getId(), mask);
  }
}

void dbDeltaBus::inDbITermPostDisconnect(dbITerm* iterm, dbNet* net)
{
  const uint32_t mask = toMask(DeltaMask::kConnectivity);
  if (iterm != nullptr) {
    if (dbInst* inst = iterm->getInst()) {
      recordInst(inst->getId(), mask);
    }
  }
  if (net != nullptr) {
    recordNet(net->getId(), mask);
  }
}

void dbDeltaBus::inDbITermPostSetAccessPoints(dbITerm* iterm)
{
  if (iterm == nullptr) {
    return;
  }
  const uint32_t mask = toMask(DeltaMask::kPinAccess);
  if (dbInst* inst = iterm->getInst()) {
    recordInst(inst->getId(), mask);
  }
  if (dbNet* net = iterm->getNet()) {
    recordNet(net->getId(), mask);
  }
}

void dbDeltaBus::inDbBTermPostConnect(dbBTerm* bterm)
{
  if (bterm != nullptr) {
    if (dbNet* net = bterm->getNet()) {
      recordNet(net->getId(), toMask(DeltaMask::kConnectivity));
    }
  }
}

void dbDeltaBus::inDbBTermPostDisConnect(dbBTerm*, dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kConnectivity));
  }
}

void dbDeltaBus::inDbWireCreate(dbWire* wire)
{
  recordWire(wire);
}

void dbDeltaBus::inDbWireDestroy(dbWire* wire)
{
  recordWire(wire);
}

void dbDeltaBus::inDbWirePostModify(dbWire* wire)
{
  recordWire(wire);
}

void dbDeltaBus::inDbWirePostAttach(dbWire* wire)
{
  recordWire(wire);
}

void dbDeltaBus::inDbWirePostDetach(dbWire*, dbNet* net)
{
  if (net != nullptr) {
    recordNet(net->getId(), toMask(DeltaMask::kDetailRoute));
  }
}

void dbDeltaBus::inDbWirePostAppend(dbWire* src, dbWire* dst)
{
  recordWire(src);
  recordWire(dst);
}

void dbDeltaBus::inDbWirePostCopy(dbWire* src, dbWire* dst)
{
  recordWire(src);
  recordWire(dst);
}

}  // namespace odb
