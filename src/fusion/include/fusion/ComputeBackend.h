// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace ord::fusion {

enum class BackendKind : uint8_t
{
  kCpuScalar = 0,
  kCpuSimd = 1,
  kGpuOptional = 2,
};

struct BackendCapabilities
{
  BackendKind active_kind = BackendKind::kCpuScalar;
  uint32_t hardware_threads = 1;
  bool simd_available = false;
  bool gpu_available = false;
};

struct DifferentialCheckResult
{
  bool bit_exact = false;
  bool within_tolerance = false;
  double max_abs_diff = 0.0;
};

// Heterogeneous compute backend abstraction with canonical fixed-chunk
// deterministic parallel reduction (guaranteeing 1T == NT IEEE-754 bit-exact
// results across thread counts).
class ComputeBackend
{
 public:
  explicit ComputeBackend(BackendKind preferred = BackendKind::kCpuSimd,
                          uint32_t num_threads = 1);

  BackendCapabilities capabilities() const { return caps_; }
  uint32_t numThreads() const { return num_threads_; }
  void setNumThreads(uint32_t num_threads);

  static std::string kindName(BackendKind kind);

  // Computes sum_{i=0}^{n-1} fn(i) using fixed canonical chunk boundaries so
  // the reduction tree is strictly independent of `num_threads_`.
  double deterministicSum(size_t n,
                          const std::function<double(size_t)>& fn,
                          size_t chunk_size = 256) const;

  // Deterministic inner product over two contiguous float/double buffers.
  double deterministicDot(const float* a,
                          const float* b,
                          size_t n,
                          size_t chunk_size = 256) const;

  static DifferentialCheckResult compareVectors(const std::vector<double>& a,
                                                const std::vector<double>& b,
                                                double abs_tol = 0.0);

 private:
  BackendCapabilities caps_;
  uint32_t num_threads_ = 1;
};

}  // namespace ord::fusion
