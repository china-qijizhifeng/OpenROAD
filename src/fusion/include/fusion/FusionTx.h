// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "fusion/FusionStore.h"
#include "odb/dbDeltaBus.h"

namespace odb {
class dbBlock;
}  // namespace odb

namespace ord::fusion {

// Bitmask selecting which engine state domains participate in a FusionTx.
enum class TxScope : uint32_t
{
  kNetlistOnly = 1u << 0,   // odb::dbDatabase nested ECO journal
  kLegalization = 1u << 1,  // dpl local-window / pixel grid participant
  kParasitics = 1u << 2,    // est dirty-net / RC participant
  kGlobalRoute = 1u << 3,   // grt incremental route participant
  kDetailRoute = 1u << 4,   // drt incremental patch participant
  kAll = 0xFFFFFFFFu,
};

constexpr uint32_t toScope(const TxScope scope)
{
  return static_cast<uint32_t>(scope);
}

constexpr uint32_t operator|(const TxScope lhs, const TxScope rhs)
{
  return toScope(lhs) | toScope(rhs);
}

constexpr uint32_t operator|(const uint32_t lhs, const TxScope rhs)
{
  return lhs | toScope(rhs);
}

constexpr bool hasScope(const uint32_t mask, const TxScope scope)
{
  return (mask & toScope(scope)) != 0u;
}

// Extension point allowing downstream engines (dpl, est, grt, drt) to
// participate in nested FusionTx transactions without circular dependencies.
class IFusionTxParticipant
{
 public:
  virtual ~IFusionTxParticipant() = default;
  virtual uint32_t scopeMask() const = 0;
  virtual void onTxBegin(uint32_t depth) = 0;
  virtual void onTxCommit(uint32_t depth) = 0;
  virtual void onTxRollback(uint32_t depth) = 0;
};

// Shared spine context coordinating an odb::dbBlock, odb::dbDeltaBus,
// resident FusionStore, and registered engine transaction participants.
class FusionContext
{
 public:
  FusionContext() = default;
  explicit FusionContext(odb::dbBlock* block);
  ~FusionContext();

  FusionContext(const FusionContext&) = delete;
  FusionContext& operator=(const FusionContext&) = delete;

  void bind(odb::dbBlock* block);
  void unbind();

  odb::dbBlock* block() const { return block_; }
  odb::dbDeltaBus& deltaBus() { return delta_bus_; }
  const odb::dbDeltaBus& deltaBus() const { return delta_bus_; }
  FusionStore& store() { return store_; }
  const FusionStore& store() const { return store_; }

  void registerParticipant(IFusionTxParticipant* participant);
  void unregisterParticipant(IFusionTxParticipant* participant);

  uint32_t txDepth() const { return tx_depth_; }

 private:
  friend class FusionTx;

  odb::dbBlock* block_ = nullptr;
  odb::dbDeltaBus delta_bus_;
  FusionStore store_;
  std::vector<IFusionTxParticipant*> participants_;
  uint32_t tx_depth_ = 0;
};

// RAII nested cross-engine transaction.
//
// If commit() is not explicitly called before destruction, rollback() is
// automatically invoked, reverting participants in reverse registration order,
// undoing ODB's nested ECO journal, and flushing re-sync deltas so FusionStore
// and all DeltaBus subscribers remain 100% consistent with ODB.
class FusionTx
{
 public:
  explicit FusionTx(FusionContext& ctx,
                    uint32_t scope_mask = toScope(TxScope::kAll));
  ~FusionTx();

  FusionTx(const FusionTx&) = delete;
  FusionTx& operator=(const FusionTx&) = delete;

  void commit();
  void rollback();

  bool isActive() const { return !finalized_; }
  uint32_t depth() const { return depth_; }

 private:
  FusionContext& ctx_;
  uint32_t scope_mask_ = 0;
  uint32_t depth_ = 0;
  bool finalized_ = false;
  std::vector<IFusionTxParticipant*> active_participants_;
};

}  // namespace ord::fusion
