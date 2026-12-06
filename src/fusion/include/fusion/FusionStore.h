// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <new>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "odb/dbDeltaBus.h"

namespace odb {
class dbBlock;
class dbInst;
class dbNet;
}  // namespace odb

namespace ord::fusion {

// 64-bit generational handle guarding against ABA slot reuse across edits.
template <typename Tag>
struct Handle
{
  uint32_t index = 0;       // 1-based row index (0 = invalid sentinel)
  uint32_t generation = 0;  // Monotonic slot generation

  constexpr explicit operator bool() const { return index != 0u; }
  constexpr bool operator==(const Handle& other) const = default;
};

struct InstTag
{
};
struct PinTag
{
};
struct NetTag
{
};

using InstHandle = Handle<InstTag>;
using PinHandle = Handle<PinTag>;
using NetHandle = Handle<NetTag>;

// Cacheline-aligned contiguous column storage for SIMD / SoA hot kernels.
template <typename T>
class AlignedColumn
{
  static_assert(std::is_trivially_copyable_v<T>,
                "AlignedColumn requires trivially copyable element type");

 public:
  static constexpr std::size_t kAlignment = 64;

  AlignedColumn() = default;
  ~AlignedColumn() { deallocate(); }

  AlignedColumn(const AlignedColumn& other) { copyFrom(other); }
  AlignedColumn& operator=(const AlignedColumn& other)
  {
    if (this != &other) {
      copyFrom(other);
    }
    return *this;
  }

  AlignedColumn(AlignedColumn&& other) noexcept
      : data_(other.data_),
        size_(other.size_),
        capacity_(other.capacity_),
        version_epoch_(other.version_epoch_)
  {
    other.data_ = nullptr;
    other.size_ = 0;
    other.capacity_ = 0;
    other.version_epoch_ = 0;
  }

  AlignedColumn& operator=(AlignedColumn&& other) noexcept
  {
    if (this != &other) {
      deallocate();
      data_ = other.data_;
      size_ = other.size_;
      capacity_ = other.capacity_;
      version_epoch_ = other.version_epoch_;
      other.data_ = nullptr;
      other.size_ = 0;
      other.capacity_ = 0;
      other.version_epoch_ = 0;
    }
    return *this;
  }

  T* data() { return data_; }
  const T* data() const { return data_; }
  uint32_t size() const { return size_; }
  uint32_t capacity() const { return capacity_; }
  bool empty() const { return size_ == 0u; }

  uint64_t versionEpoch() const { return version_epoch_; }
  void setVersionEpoch(const uint64_t epoch) { version_epoch_ = epoch; }

  T& operator[](const uint32_t idx) { return data_[idx]; }
  const T& operator[](const uint32_t idx) const { return data_[idx]; }

  void reserve(const uint32_t new_cap)
  {
    if (new_cap <= capacity_) {
      return;
    }
    const uint32_t target = std::max(new_cap, std::max(16u, capacity_ * 2u));
    T* next = static_cast<T*>(
        ::operator new(static_cast<std::size_t>(target) * sizeof(T),
                       std::align_val_t{kAlignment}));
    if (size_ > 0u && data_ != nullptr) {
      std::copy_n(data_, size_, next);
    }
    deallocate();
    data_ = next;
    capacity_ = target;
  }

  void resize(const uint32_t new_size, const T& fill = T{})
  {
    if (new_size > capacity_) {
      reserve(new_size);
    }
    if (new_size > size_) {
      std::fill(data_ + size_, data_ + new_size, fill);
    }
    size_ = new_size;
  }

  void push_back(const T& value)
  {
    if (size_ == capacity_) {
      reserve(size_ + 1u);
    }
    data_[size_++] = value;
  }

  void clear() { size_ = 0u; }

 private:
  void deallocate()
  {
    if (data_ != nullptr) {
      ::operator delete(data_, std::align_val_t{kAlignment});
      data_ = nullptr;
      capacity_ = 0;
    }
  }

  void copyFrom(const AlignedColumn& other)
  {
    if (other.size_ == 0u) {
      size_ = 0u;
      version_epoch_ = other.version_epoch_;
      return;
    }
    if (capacity_ < other.size_) {
      deallocate();
      data_ = static_cast<T*>(
          ::operator new(static_cast<std::size_t>(other.size_) * sizeof(T),
                         std::align_val_t{kAlignment}));
      capacity_ = other.size_;
    }
    std::copy_n(other.data_, other.size_, data_);
    size_ = other.size_;
    version_epoch_ = other.version_epoch_;
  }

  T* data_ = nullptr;
  uint32_t size_ = 0;
  uint32_t capacity_ = 0;
  uint64_t version_epoch_ = 0;
};

// Instance bitflags stored in FusionStore::GeometryCols::inst_flags.
enum InstFlag : uint8_t
{
  kInstNone = 0u,
  kInstPlaced = 1u << 0,
  kInstFixed = 1u << 1,
  kInstMacro = 1u << 2,
  kInstDontTouch = 1u << 3,
};

// Parasitic fidelity tier stored per net in FusionStore::AnalysisCols.
enum class ParasiticTier : uint8_t
{
  kNone = 0,
  kSteiner = 1,
  kGlobalRoute = 2,
  kTrack = 3,
  kDetailRoute = 4,
};

// Resident generational Structure-of-Arrays (SoA) view over an odb::dbBlock,
// kept incrementally synchronized via odb::IDeltaSubscriber.
//
// Row 0 is reserved as an invalid sentinel across all entity tables so handle
// index 0 is unambiguously null.
class FusionStore : public odb::IDeltaSubscriber
{
 public:
  struct TopologyCSR
  {
    AlignedColumn<uint32_t> net_pin_offsets;   // size = num_net_rows + 1
    AlignedColumn<uint32_t> net_pins;          // pin row indices
    AlignedColumn<uint32_t> inst_pin_offsets;  // size = num_inst_rows + 1
    AlignedColumn<uint32_t> inst_pins;         // pin row indices
    AlignedColumn<uint32_t> pin_to_net;        // pin row -> net row (0=unconn)
    AlignedColumn<uint32_t> pin_to_inst;       // pin row -> inst row
    uint64_t topo_epoch = 0;
  };

  struct GeometryCols
  {
    // Instance columns (1-based rows; row 0 is sentinel)
    AlignedColumn<int32_t> inst_lx;
    AlignedColumn<int32_t> inst_ly;
    AlignedColumn<int32_t> inst_w;
    AlignedColumn<int32_t> inst_h;
    AlignedColumn<uint8_t> inst_orient;
    AlignedColumn<uint8_t> inst_status;
    AlignedColumn<uint8_t> inst_flags;
    AlignedColumn<uint32_t> inst_master_id;
    AlignedColumn<uint32_t> inst_db_id;
    AlignedColumn<uint32_t> inst_generation;
    AlignedColumn<uint8_t> inst_alive;

    // Pin columns (1-based rows; row 0 is sentinel)
    AlignedColumn<int32_t> pin_x;
    AlignedColumn<int32_t> pin_y;
    AlignedColumn<uint32_t> pin_db_id;
    AlignedColumn<uint32_t> pin_generation;
    AlignedColumn<uint8_t> pin_alive;

    // Net columns (1-based rows; row 0 is sentinel)
    AlignedColumn<uint32_t> net_db_id;
    AlignedColumn<uint32_t> net_generation;
    AlignedColumn<uint8_t> net_alive;

    uint64_t geom_epoch = 0;
  };

  struct AnalysisCols
  {
    AlignedColumn<float> net_worst_slack;
    AlignedColumn<float> net_hold_slack;
    AlignedColumn<float> net_rs_weight;
    AlignedColumn<float> net_total_cap;
    AlignedColumn<float> net_coupling_cap;
    AlignedColumn<uint8_t> net_rc_tier;

    AlignedColumn<float> inst_ir_drop;
    AlignedColumn<float> inst_pin_access_cost;

    uint64_t timing_epoch = 0;
  };

  // Lightweight in-memory snapshot of geometry + analysis columns for fast
  // comparison or branching restoration.
  struct Snapshot
  {
    uint64_t synced_epoch = 0;
    GeometryCols geom;
    AnalysisCols analysis;
    TopologyCSR topo;
    std::vector<uint32_t> db_inst_id_to_row;
    std::vector<uint32_t> db_net_id_to_row;
    std::vector<uint32_t> free_inst_rows;
    std::vector<uint32_t> free_net_rows;
    uint32_t live_inst_count = 0;
    uint32_t live_net_count = 0;
    uint32_t live_pin_count = 0;
    int64_t live_total_area_dbu2 = 0;
  };

  FusionStore() = default;
  explicit FusionStore(odb::dbBlock* block);

  // Full deterministic synchronization from live ODB block (sorted by canonical
  // dbId).
  void syncFromBlock(odb::dbBlock* block);
  odb::dbBlock* block() const { return block_; }

  // odb::IDeltaSubscriber
  uint32_t interestMask() const override
  {
    return odb::toMask(odb::DeltaMask::kAll);
  }
  void onDeltaFlush(const odb::ChangeSet& delta) override;

  // Handle lookup and liveness checks.
  InstHandle findInst(uint32_t db_inst_id) const;
  InstHandle findInst(const odb::dbInst* inst) const;
  NetHandle findNet(uint32_t db_net_id) const;
  NetHandle findNet(const odb::dbNet* net) const;

  bool isAlive(InstHandle handle) const;
  bool isAlive(NetHandle handle) const;
  bool isAlive(PinHandle handle) const;

  // Live entity counts (excluding row 0 sentinel and freed slots).
  uint32_t liveInstCount() const { return live_inst_count_; }
  uint32_t liveNetCount() const { return live_net_count_; }
  uint32_t livePinCount() const { return live_pin_count_; }
  // O(1) incrementally maintained exact sum of live instance areas (DBU^2).
  int64_t liveTotalAreaDbu2() const { return live_total_area_dbu2_; }

  uint64_t syncedEpoch() const { return synced_epoch_; }
  uint64_t incrementalUpdateCount() const { return incremental_update_count_; }
  uint64_t csrRebuildCount() const { return csr_rebuild_count_; }

  const TopologyCSR& topo() const { return topo_; }
  const GeometryCols& geom() const { return geom_; }
  const AnalysisCols& analysis() const { return analysis_; }
  AnalysisCols& mutableAnalysis() { return analysis_; }

  // Snapshots / restores the resident SoA tables in memory.
  Snapshot takeSnapshot() const;
  void restoreSnapshot(const Snapshot& snapshot);

  // Verifies resident SoA geometry, flags, master IDs, and CSR adjacency
  // against live odb::dbBlock. Returns true iff 100% consistent.
  bool validateConsistency(std::string* error_out = nullptr) const;

 private:
  void initSentinelRows();
  uint32_t allocateInstRow(uint32_t db_inst_id);
  void releaseInstRow(uint32_t db_inst_id);
  uint32_t allocateNetRow(uint32_t db_net_id);
  void releaseNetRow(uint32_t db_net_id);

  void writeInstRow(uint32_t row, odb::dbInst* inst);
  void refreshInstPins(uint32_t inst_row, odb::dbInst* inst);
  void rebuildTopologyCSR();

  odb::dbBlock* block_ = nullptr;
  uint64_t synced_epoch_ = 0;
  uint64_t incremental_update_count_ = 0;
  uint64_t csr_rebuild_count_ = 0;

  TopologyCSR topo_;
  GeometryCols geom_;
  AnalysisCols analysis_;

  // Direct-indexed canonical ODB dbId -> row index (0 = absent).
  std::vector<uint32_t> db_inst_id_to_row_;
  std::vector<uint32_t> db_net_id_to_row_;
  std::vector<uint32_t> free_inst_rows_;
  std::vector<uint32_t> free_net_rows_;

  uint32_t live_inst_count_ = 0;
  uint32_t live_net_count_ = 0;
  uint32_t live_pin_count_ = 0;
  int64_t live_total_area_dbu2_ = 0;
};

}  // namespace ord::fusion
