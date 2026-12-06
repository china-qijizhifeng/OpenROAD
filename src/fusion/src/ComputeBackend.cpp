// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "fusion/ComputeBackend.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

namespace ord::fusion {

namespace {

bool detectSimdSupport()
{
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(__AVX2__) \
    || defined(__SSE2__)
  return true;
#else
  return false;
#endif
}

}  // namespace

ComputeBackend::ComputeBackend(const BackendKind preferred,
                               const uint32_t num_threads)
{
  caps_.hardware_threads = std::max(1u, std::thread::hardware_concurrency());
  caps_.simd_available = detectSimdSupport();
  caps_.gpu_available = false;

  if (preferred == BackendKind::kGpuOptional && caps_.gpu_available) {
    caps_.active_kind = BackendKind::kGpuOptional;
  } else if (preferred != BackendKind::kCpuScalar && caps_.simd_available) {
    caps_.active_kind = BackendKind::kCpuSimd;
  } else {
    caps_.active_kind = BackendKind::kCpuScalar;
  }
  setNumThreads(num_threads);
}

void ComputeBackend::setNumThreads(const uint32_t num_threads)
{
  num_threads_ = std::max(1u, num_threads);
}

std::string ComputeBackend::kindName(const BackendKind kind)
{
  switch (kind) {
    case BackendKind::kCpuScalar:
      return "cpu_scalar";
    case BackendKind::kCpuSimd:
      return "cpu_simd";
    case BackendKind::kGpuOptional:
      return "gpu_optional";
  }
  return "unknown";
}

double ComputeBackend::deterministicSum(const size_t n,
                                        const std::function<double(size_t)>& fn,
                                        const size_t chunk_size) const
{
  if (n == 0u || !fn) {
    return 0.0;
  }
  const size_t csize = std::max<size_t>(1u, chunk_size);
  const size_t num_chunks = (n + csize - 1u) / csize;
  std::vector<double> chunk_sums(num_chunks, 0.0);

  auto eval_chunk = [&](const size_t c) {
    const size_t begin = c * csize;
    const size_t end = std::min(n, begin + csize);
    double acc = 0.0;
    for (size_t i = begin; i < end; ++i) {
      acc += fn(i);
    }
    chunk_sums[c] = acc;
  };

  const uint32_t workers
      = static_cast<uint32_t>(std::min<size_t>(num_threads_, num_chunks));
  if (workers <= 1u) {
    for (size_t c = 0; c < num_chunks; ++c) {
      eval_chunk(c);
    }
  } else {
    std::vector<std::thread> threads;
    threads.reserve(workers);
    for (uint32_t t = 0; t < workers; ++t) {
      threads.emplace_back([&, t]() {
        for (size_t c = t; c < num_chunks; c += workers) {
          eval_chunk(c);
        }
      });
    }
    for (std::thread& th : threads) {
      th.join();
    }
  }

  // Canonical fixed-order final reduction across chunk sums guarantees
  // bit-exact 1T == NT IEEE-754 reproducibility.
  double total = 0.0;
  for (size_t c = 0; c < num_chunks; ++c) {
    total += chunk_sums[c];
  }
  return total;
}

double ComputeBackend::deterministicDot(const float* a,
                                        const float* b,
                                        const size_t n,
                                        const size_t chunk_size) const
{
  if (a == nullptr || b == nullptr || n == 0u) {
    return 0.0;
  }
  return deterministicSum(
      n,
      [a, b](const size_t i) {
        return static_cast<double>(a[i]) * static_cast<double>(b[i]);
      },
      chunk_size);
}

DifferentialCheckResult ComputeBackend::compareVectors(
    const std::vector<double>& a,
    const std::vector<double>& b,
    const double abs_tol)
{
  DifferentialCheckResult res;
  if (a.size() != b.size()) {
    res.max_abs_diff = std::numeric_limits<double>::infinity();
    return res;
  }
  res.bit_exact = true;
  res.within_tolerance = true;
  for (size_t i = 0; i < a.size(); ++i) {
    uint64_t ba = 0;
    uint64_t bb = 0;
    std::memcpy(&ba, &a[i], sizeof(double));
    std::memcpy(&bb, &b[i], sizeof(double));
    if (ba != bb) {
      res.bit_exact = false;
    }
    const double diff = std::abs(a[i] - b[i]);
    res.max_abs_diff = std::max(res.max_abs_diff, diff);
    if (diff > abs_tol) {
      res.within_tolerance = false;
    }
  }
  return res;
}

}  // namespace ord::fusion
