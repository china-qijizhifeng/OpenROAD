// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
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
  struct alignas(64) Page
  {
    std::array<T, kPageSize> values{};
  };

  CowSlab() = default;

  uint32_t size() const { return size_; }
  bool empty() const { return size_ == 0u; }
  uint32_t pageCount() const { return static_cast<uint32_t>(pages_.size()); }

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

  void syncFromColumn(const AlignedColumn<T>& col)
  {
    const uint32_t n = col.size();
    const uint32_t needed_pages = (n + kPageSize - 1u) / kPageSize;
    if (pages_.size() < needed_pages) {
      const size_t old_pages = pages_.size();
      pages_.resize(needed_pages);
      for (size_t p = old_pages; p < needed_pages; ++p) {
        pages_[p] = std::make_shared<Page>();
      }
    } else if (pages_.size() > needed_pages) {
      pages_.resize(needed_pages);
    }
    size_ = n;
    for (uint32_t i = 0u; i < n; ++i) {
      set(i, col[i]);
    }
  }

  void copyToColumn(AlignedColumn<T>& col) const
  {
    col.resize(size_);
    for (uint32_t i = 0u; i < size_; ++i) {
      col[i] = (*this)[i];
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
