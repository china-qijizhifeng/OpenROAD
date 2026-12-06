// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

#include "fusion/FusionStore.h"

namespace ord::fusion {

// Page-chunked Copy-on-Write (CoW) column slab for fast in-memory checkpoint
// branching across multi-branch RTL-to-GDS exploration without full column
// duplication or disk serialization.
template <typename T, uint32_t kPageSize = 64>
class CowSlab
{
  static_assert(std::is_trivially_copyable_v<T>,
                "CowSlab requires trivially copyable element type");
  static_assert(kPageSize > 0, "CowSlab page size must be positive");

 public:
  static constexpr uint32_t kElementsPerPage = kPageSize;

  struct alignas(64) Page
  {
    std::array<T, kPageSize> values{};
  };

  CowSlab() = default;

  uint32_t size() const { return size_; }
  bool empty() const { return size_ == 0u; }
  uint32_t pageCount() const { return static_cast<uint32_t>(pages_.size()); }

  bool sharesPageWith(const CowSlab& other, const uint32_t page_idx) const
  {
    if (page_idx >= pages_.size() || page_idx >= other.pages_.size()) {
      return false;
    }
    return pages_[page_idx].get() == other.pages_[page_idx].get();
  }

  uint32_t sharedPageCount() const
  {
    uint32_t count = 0u;
    for (const auto& p : pages_) {
      if (p && p.use_count() > 1) {
        ++count;
      }
    }
    return count;
  }

  uint32_t uniquePageCount() const
  {
    uint32_t count = 0u;
    for (const auto& p : pages_) {
      if (p && p.use_count() == 1) {
        ++count;
      }
    }
    return count;
  }

  void resize(const uint32_t new_size, const T& fill = T{})
  {
    const uint32_t needed_pages = (new_size + kPageSize - 1u) / kPageSize;
    if (needed_pages > pages_.size()) {
      const size_t old_pages = pages_.size();
      pages_.resize(needed_pages);
      for (size_t p = old_pages; p < needed_pages; ++p) {
        pages_[p] = std::make_shared<Page>();
        pages_[p]->values.fill(fill);
      }
    } else if (needed_pages < pages_.size()) {
      pages_.resize(needed_pages);
    }
    if (new_size > size_) {
      for (uint32_t i = size_; i < new_size; ++i) {
        set(i, fill);
      }
    }
    size_ = new_size;
  }

  const T& operator[](const uint32_t idx) const
  {
    return pages_[idx / kPageSize]->values[idx % kPageSize];
  }

  T& mutableAt(const uint32_t idx)
  {
    const uint32_t page_idx = idx / kPageSize;
    ensureUniquePage(page_idx);
    return pages_[page_idx]->values[idx % kPageSize];
  }

  // Only breaks page sharing if the new value actually differs from the
  // existing value, maximizing structural sharing across sibling checkpoints.
  bool set(const uint32_t idx, const T& value)
  {
    const uint32_t page_idx = idx / kPageSize;
    const uint32_t offset = idx % kPageSize;
    if (pages_[page_idx]->values[offset] == value) {
      return false;
    }
    ensureUniquePage(page_idx);
    pages_[page_idx]->values[offset] = value;
    return true;
  }

  // Fast page-level memcmp synchronization: preserves shared pages verbatim in
  // one vectorized comparison and copies whole modified pages with memcpy.
  void syncFromColumn(const AlignedColumn<T>& col)
  {
    const uint32_t n = col.size();
    const uint32_t needed_pages = (n + kPageSize - 1u) / kPageSize;
    const size_t old_pages = pages_.size();
    if (needed_pages > old_pages) {
      pages_.resize(needed_pages);
      for (size_t p = old_pages; p < needed_pages; ++p) {
        pages_[p] = std::make_shared<Page>();
      }
    } else if (needed_pages < old_pages) {
      pages_.resize(needed_pages);
    }
    size_ = n;
    const T* src = col.data();
    for (uint32_t p = 0u; p < needed_pages; ++p) {
      const uint32_t base = p * kPageSize;
      const uint32_t count = std::min(kPageSize, n - base);
      const size_t bytes = static_cast<size_t>(count) * sizeof(T);
      if (p < old_pages
          && std::memcmp(pages_[p]->values.data(), src + base, bytes) == 0) {
        continue;
      }
      ensureUniquePage(p);
      std::memcpy(pages_[p]->values.data(), src + base, bytes);
    }
  }

  void copyToColumn(AlignedColumn<T>& col) const
  {
    col.resize(size_);
    T* dst = col.data();
    const uint32_t num_pages = static_cast<uint32_t>(pages_.size());
    for (uint32_t p = 0u; p < num_pages; ++p) {
      const uint32_t base = p * kPageSize;
      const uint32_t count = std::min(kPageSize, size_ - base);
      std::memcpy(dst + base,
                  pages_[p]->values.data(),
                  static_cast<size_t>(count) * sizeof(T));
    }
  }

  // Copies only pages that differ from `current`, skipping shared pages in
  // O(1).
  void copyDiffToColumn(const CowSlab& current, AlignedColumn<T>& col) const
  {
    if (col.size() != size_ || current.size() != size_) {
      copyToColumn(col);
      return;
    }
    T* dst = col.data();
    const uint32_t num_pages = static_cast<uint32_t>(pages_.size());
    for (uint32_t p = 0u; p < num_pages; ++p) {
      if (sharesPageWith(current, p)) {
        continue;
      }
      const uint32_t base = p * kPageSize;
      const uint32_t count = std::min(kPageSize, size_ - base);
      std::memcpy(dst + base,
                  pages_[p]->values.data(),
                  static_cast<size_t>(count) * sizeof(T));
    }
  }

  void clear()
  {
    pages_.clear();
    size_ = 0u;
  }

 private:
  void ensureUniquePage(const uint32_t page_idx)
  {
    if (pages_[page_idx].use_count() > 1) {
      pages_[page_idx] = std::make_shared<Page>(*pages_[page_idx]);
    }
  }

  std::vector<std::shared_ptr<Page>> pages_;
  uint32_t size_ = 0;
};

}  // namespace ord::fusion
