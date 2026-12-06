// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2018-2025, The OpenROAD Authors

// FFT — the density-grid context — and CpuFftBackend, the Ooura DCT solver.
// doFFT() delegates to the FftBackend chosen at construction. makeFftBackend()
// makes that choice: GpuFftBackend on an ENABLE_GPU build with gpuEnabled(),
// else the always-compiled CpuFftBackend (Ooura DCT).

#include "fft.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

#include "backendContext.h"
#include "fftBackend.h"
#include "omp.h"

#ifdef ENABLE_GPU
#include "gpu/gpuFftBackend.h"
#include "gpu/gpuRuntime.h"
#endif

namespace gpl {

namespace {

// CPU FFT backend: the Ooura DCT Poisson solver. Owns the cos/sin and
// wavenumber tables. Independent row/column transforms run in parallel while
// retaining the native one-dimensional arithmetic.
class CpuFftBackend : public FftBackend
{
 public:
  CpuFftBackend(int bin_cnt_x,
                int bin_cnt_y,
                float bin_size_x,
                float bin_size_y);

  void solve(BinGridSpan density,
             BinGridSpan phi,
             BinGridSpan field_x,
             BinGridSpan field_y,
             bool compute_phi = true) override;

  const char* name() const override { return "CPU (Ooura DCT)"; }
  void setNumThreads(int threads) override { num_threads_ = threads; }

 private:
  void transform(float** rows, int sign, bool sine_x, bool sine_y);
  int num_threads_ = 1;
  std::vector<float> transform_scratch_;
  int bin_cnt_x_;
  int bin_cnt_y_;

  // cos/sin table (prev: w_2d); length max(binCntX, binCntY) * 3 / 2
  std::vector<float> cs_table_;
  // wavenumbers along x (length binCntX) and y (length binCntY)
  std::vector<float> wx_;
  std::vector<float> wx_square_;
  std::vector<float> wy_;
  std::vector<float> wy_square_;
  // work area for bit reversal (prev: ip)
  std::vector<int> work_area_;
};

CpuFftBackend::CpuFftBackend(int bin_cnt_x,
                             int bin_cnt_y,
                             float bin_size_x,
                             float bin_size_y)
    : bin_cnt_x_(bin_cnt_x), bin_cnt_y_(bin_cnt_y)
{
  cs_table_.resize(std::max(bin_cnt_x_, bin_cnt_y_) * 3 / 2, 0);

  wx_.resize(bin_cnt_x_, 0);
  wx_square_.resize(bin_cnt_x_, 0);
  wy_.resize(bin_cnt_y_, 0);
  wy_square_.resize(bin_cnt_y_, 0);

  work_area_.resize(round(sqrt(std::max(bin_cnt_x_, bin_cnt_y_))) + 2, 0);

  constexpr auto kPi = std::numbers::pi_v<long double>;

  for (int i = 0; i < bin_cnt_x_; i++) {
    wx_[i] = kPi * static_cast<float>(i) / static_cast<float>(bin_cnt_x_);
    wx_square_[i] = wx_[i] * wx_[i];
  }

  for (int i = 0; i < bin_cnt_y_; i++) {
    wy_[i] = kPi * static_cast<float>(i) / static_cast<float>(bin_cnt_y_)
             * bin_size_x / bin_size_y;
    wy_square_[i] = wy_[i] * wy_[i];
  }
}

// Build a temporary float** row-pointer table over a flat BinGridSpan so the
// Ooura ddct2d() / ddsct2d() / ddcst2d() API (which expects float**) can be
// called without changing the FFT context's flat storage convention.
namespace {
std::vector<float*> makeRowPtrs(BinGridSpan g)
{
  std::vector<float*> rows(g.bin_cnt_x);
  for (int i = 0; i < g.bin_cnt_x; i++) {
    rows[i] = g.data + static_cast<std::size_t>(i) * g.bin_cnt_y;
  }
  return rows;
}
}  // namespace

void CpuFftBackend::transform(float** rows, int sign, bool sine_x, bool sine_y)
{
  // Keep the original library path for one worker and small grids. Batched
  // 1D transforms have identical arithmetic; only independent rows/columns
  // are scheduled concurrently. Ooura tables must be initialized serially.
  if (num_threads_ == 1 || bin_cnt_x_ * bin_cnt_y_ < 4096) {
    auto transform2d = sine_x ? ddsct2d : sine_y ? ddcst2d : ddct2d;
    transform2d(bin_cnt_x_,
                bin_cnt_y_,
                sign,
                rows,
                nullptr,
                work_area_.data(),
                cs_table_.data());
    return;
  }
  const int n = std::max(bin_cnt_x_, bin_cnt_y_);
  if (n > (work_area_[0] << 2)) {
    makewt(n >> 2, work_area_.data(), cs_table_.data());
  }
  if (n > work_area_[1]) {
    makect(n, work_area_.data(), cs_table_.data() + work_area_[0]);
  }
  const int col_stride = bin_cnt_x_ + 16;
  transform_scratch_.resize(
      static_cast<size_t>(num_threads_) * 4 * col_stride);
  auto row_transform = sine_y ? ddst : ddct;
  auto column_transform = sine_x ? ddst : ddct;
#pragma omp parallel num_threads(num_threads_)
  {
#pragma omp for
    for (int x = 0; x < bin_cnt_x_; ++x) {
      row_transform(
          bin_cnt_y_, sign, rows[x], work_area_.data(), cs_table_.data());
    }
    float* scratch
        = transform_scratch_.data()
          + static_cast<size_t>(omp_get_thread_num()) * 4 * col_stride;
    // The library processes four columns at a time. Retain that batching for
    // contiguous grid access, with padded private scratch per worker (avoids
    // 4KB L1D aliasing on power-of-2 grids) and a barrier after the row stage.
#pragma omp for
    for (int j = 0; j < bin_cnt_y_; j += 4) {
      const int width = std::min(4, bin_cnt_y_ - j);
      for (int x = 0; x < bin_cnt_x_; ++x) {
        for (int k = 0; k < width; ++k) {
          scratch[k * col_stride + x] = rows[x][j + k];
        }
      }
      for (int k = 0; k < width; ++k) {
        column_transform(bin_cnt_x_,
                         sign,
                         scratch + k * col_stride,
                         work_area_.data(),
                         cs_table_.data());
      }
      for (int x = 0; x < bin_cnt_x_; ++x) {
        for (int k = 0; k < width; ++k) {
          rows[x][j + k] = scratch[k * col_stride + x];
        }
      }
    }
  }
}

void CpuFftBackend::solve(BinGridSpan density,
                          BinGridSpan phi,
                          BinGridSpan field_x,
                          BinGridSpan field_y,
                          bool compute_phi)
{
  auto density_rows = makeRowPtrs(density);
  std::vector<float*> phi_rows;
  float** phi_p = nullptr;
  if (compute_phi) {
    phi_rows = makeRowPtrs(phi);
    phi_p = phi_rows.data();
  }
  auto field_x_rows = makeRowPtrs(field_x);
  auto field_y_rows = makeRowPtrs(field_y);
  float** density_p = density_rows.data();
  float** field_x_p = field_x_rows.data();
  float** field_y_p = field_y_rows.data();

  const int total_bins = bin_cnt_x_ * bin_cnt_y_;
  if (num_threads_ <= 1 || total_bins < 4096) {
    transform(density_p, -1, false, false);

    // Normalizations required to perform the inverse operation
    for (int i = 1; i < bin_cnt_x_; i++) {
      density_p[i][0] *= 0.5;
    }
    for (int i = 1; i < bin_cnt_y_; i++) {
      density_p[0][i] *= 0.5;
    }
    for (int i = 0; i < bin_cnt_x_; i++) {
      for (int j = 0; j < bin_cnt_y_; j++) {
        density_p[i][j] *= 4.0 / bin_cnt_x_ / bin_cnt_y_;
      }
    }

    // Solve the PDE in the new basis
    for (int i = 0; i < bin_cnt_x_; i++) {
      float wx = wx_[i];
      float wx2 = wx_square_[i];
      for (int j = 0; j < bin_cnt_y_; j++) {
        float wy = wy_[j];
        float wy2 = wy_square_[j];
        float density_value = density_p[i][j];
        float phi_value = 0;
        float electro_x = 0, electro_y = 0;
        if (i == 0 && j == 0) {
          phi_value = electro_x = electro_y = 0.0f;
        } else {
          phi_value = density_value / (wx2 + wy2);
          electro_x = phi_value * wx;
          electro_y = phi_value * wy;
        }
        if (compute_phi) {
          phi_p[i][j] = phi_value;
        }
        field_x_p[i][j] = electro_x;
        field_y_p[i][j] = electro_y;
      }
    }

    if (compute_phi) {
      transform(phi_p, 1, false, false);
    }
    transform(field_x_p, 1, true, false);
    transform(field_y_p, 1, false, true);
    return;
  }

  // Fused single-region multi-field parallel Poisson solver:
  // 1) Pre-initialize read-only Ooura tables once.
  // 2) Keep L1-resident 4-column per-thread scratch (zero full-grid transpose
  //    copies).
  // 3) Fuse normalization + PDE solve into one parallel pass.
  // 4) Run inverse transforms for field_x, field_y (and phi) concurrently in
  //    the same OpenMP region (2-3x more parallel tasks, 1 team spawn).
  const int n = std::max(bin_cnt_x_, bin_cnt_y_);
  if (n > (work_area_[0] << 2)) {
    makewt(n >> 2, work_area_.data(), cs_table_.data());
  }
  if (n > work_area_[1]) {
    makect(n, work_area_.data(), cs_table_.data() + work_area_[0]);
  }

  const int num_out = compute_phi ? 3 : 2;
  const int col_stride = bin_cnt_x_ + 16;
  transform_scratch_.resize(
      static_cast<size_t>(num_threads_) * 4 * col_stride);

  float** out_rows[3];
  bool out_sine_x[3];
  bool out_sine_y[3];
  int idx_out = 0;
  if (compute_phi) {
    out_rows[idx_out] = phi_p;
    out_sine_x[idx_out] = false;
    out_sine_y[idx_out] = false;
    idx_out++;
  }
  out_rows[idx_out] = field_x_p;
  out_sine_x[idx_out] = true;
  out_sine_y[idx_out] = false;
  idx_out++;
  out_rows[idx_out] = field_y_p;
  out_sine_x[idx_out] = false;
  out_sine_y[idx_out] = true;

  const int col_blocks = (bin_cnt_y_ + 3) / 4;
  const double norm_scale = 4.0 / bin_cnt_x_ / bin_cnt_y_;

#pragma omp parallel num_threads(num_threads_)
  {
    float* scratch
        = transform_scratch_.data()
          + static_cast<size_t>(omp_get_thread_num()) * 4 * col_stride;

    // Stage 1: Forward row DCT on density.
#pragma omp for schedule(static)
    for (int x = 0; x < bin_cnt_x_; ++x) {
      ddct(bin_cnt_y_, -1, density_p[x], work_area_.data(), cs_table_.data());
    }

    // Stage 2: Forward column DCT using L1-resident padded 4-column scratch.
#pragma omp for schedule(static)
    for (int cb = 0; cb < col_blocks; ++cb) {
      const int j = cb * 4;
      const int width = std::min(4, bin_cnt_y_ - j);
      for (int x = 0; x < bin_cnt_x_; ++x) {
        const float* row = density_p[x] + j;
        for (int k = 0; k < width; ++k) {
          scratch[k * col_stride + x] = row[k];
        }
      }
      for (int k = 0; k < width; ++k) {
        ddct(bin_cnt_x_,
             -1,
             scratch + k * col_stride,
             work_area_.data(),
             cs_table_.data());
      }
      for (int x = 0; x < bin_cnt_x_; ++x) {
        float* row = density_p[x] + j;
        for (int k = 0; k < width; ++k) {
          row[k] = scratch[k * col_stride + x];
        }
      }
    }

    // Stage 3: Fused normalization + PDE solve.
#pragma omp for schedule(static)
    for (int i = 0; i < bin_cnt_x_; ++i) {
      const float wx = wx_[i];
      const float wx2 = wx_square_[i];
      const float* den_row = density_p[i];
      float* fx_row = field_x_p[i];
      float* fy_row = field_y_p[i];
      float* phi_row = compute_phi ? phi_p[i] : nullptr;
      for (int j = 0; j < bin_cnt_y_; ++j) {
        float density_value = den_row[j];
        if (i >= 1 && j == 0) {
          density_value *= 0.5;
        }
        if (i == 0 && j >= 1) {
          density_value *= 0.5;
        }
        density_value *= norm_scale;
        float phi_value = 0.0f;
        float electro_x = 0.0f;
        float electro_y = 0.0f;
        if (i != 0 || j != 0) {
          const float wy = wy_[j];
          const float wy2 = wy_square_[j];
          phi_value = density_value / (wx2 + wy2);
          electro_x = phi_value * wx;
          electro_y = phi_value * wy;
        }
        if (compute_phi) {
          phi_row[j] = phi_value;
        }
        fx_row[j] = electro_x;
        fy_row[j] = electro_y;
      }
    }

    // Stage 4: Concurrent inverse row transforms across all output fields.
#pragma omp for schedule(static)
    for (int idx = 0; idx < num_out * bin_cnt_x_; ++idx) {
      const int f = idx / bin_cnt_x_;
      const int x = idx % bin_cnt_x_;
      auto row_fn = out_sine_y[f] ? ddst : ddct;
      row_fn(bin_cnt_y_, 1, out_rows[f][x], work_area_.data(), cs_table_.data());
    }

    // Stage 5: Concurrent inverse column transforms across all output fields.
#pragma omp for schedule(static)
    for (int idx = 0; idx < num_out * col_blocks; ++idx) {
      const int f = idx / col_blocks;
      const int cb = idx % col_blocks;
      const int j = cb * 4;
      const int width = std::min(4, bin_cnt_y_ - j);
      float** rows = out_rows[f];
      auto col_fn = out_sine_x[f] ? ddst : ddct;
      for (int x = 0; x < bin_cnt_x_; ++x) {
        const float* row = rows[x] + j;
        for (int k = 0; k < width; ++k) {
          scratch[k * col_stride + x] = row[k];
        }
      }
      for (int k = 0; k < width; ++k) {
        col_fn(bin_cnt_x_,
               1,
               scratch + k * col_stride,
               work_area_.data(),
               cs_table_.data());
      }
      for (int x = 0; x < bin_cnt_x_; ++x) {
        float* row = rows[x] + j;
        for (int k = 0; k < width; ++k) {
          row[k] = scratch[k * col_stride + x];
        }
      }
    }
  }
}

}  // namespace

std::unique_ptr<FftBackend> makeFftBackend(const BackendContext& ctx)
{
#ifdef ENABLE_GPU
  if (gpuEnabled()) {
    ensureKokkosInitialized();
    return std::make_unique<GpuFftBackend>(ctx.bin_cnt_x,
                                           ctx.bin_cnt_y,
                                           ctx.bin_size_x,
                                           ctx.bin_size_y,
                                           ctx.region_field);
  }
#endif
  return std::make_unique<CpuFftBackend>(
      ctx.bin_cnt_x, ctx.bin_cnt_y, ctx.bin_size_x, ctx.bin_size_y);
}

namespace {
BackendContext makeFftCtx(int bin_cnt_x,
                          int bin_cnt_y,
                          float bin_size_x,
                          float bin_size_y,
                          RegionDensityField* region_field)
{
  BackendContext ctx;
  ctx.bin_cnt_x = bin_cnt_x;
  ctx.bin_cnt_y = bin_cnt_y;
  ctx.bin_size_x = bin_size_x;
  ctx.bin_size_y = bin_size_y;
  ctx.region_field = region_field;
  return ctx;
}
}  // namespace

FFT::FFT(int bin_cnt_x,
         int bin_cnt_y,
         float bin_size_x,
         float bin_size_y,
         RegionDensityField* region_field)
    : bin_density_(static_cast<std::size_t>(bin_cnt_x) * bin_cnt_y, 0.0f),
      electro_phi_(static_cast<std::size_t>(bin_cnt_x) * bin_cnt_y, 0.0f),
      electro_field_x_(static_cast<std::size_t>(bin_cnt_x) * bin_cnt_y, 0.0f),
      electro_field_y_(static_cast<std::size_t>(bin_cnt_x) * bin_cnt_y, 0.0f),
      bin_cnt_x_(bin_cnt_x),
      bin_cnt_y_(bin_cnt_y),
      backend_(makeFftBackend(makeFftCtx(bin_cnt_x,
                                         bin_cnt_y,
                                         bin_size_x,
                                         bin_size_y,
                                         region_field)))
{
}

FFT::~FFT() = default;

void FFT::updateDensity(int x, int y, float density)
{
  bin_density_[static_cast<std::size_t>(x) * bin_cnt_y_ + y] = density;
}

std::pair<float, float> FFT::getElectroField(int x, int y) const
{
  const std::size_t k = static_cast<std::size_t>(x) * bin_cnt_y_ + y;
  return std::make_pair(electro_field_x_[k], electro_field_y_[k]);
}

float FFT::getElectroPhi(int x, int y) const
{
  return electro_phi_[static_cast<std::size_t>(x) * bin_cnt_y_ + y];
}

void FFT::doFFT()
{
  BinGridSpan density{.data = bin_density_.data(),
                      .bin_cnt_x = bin_cnt_x_,
                      .bin_cnt_y = bin_cnt_y_};
  BinGridSpan phi{.data = electro_phi_.data(),
                  .bin_cnt_x = bin_cnt_x_,
                  .bin_cnt_y = bin_cnt_y_};
  BinGridSpan field_x{.data = electro_field_x_.data(),
                      .bin_cnt_x = bin_cnt_x_,
                      .bin_cnt_y = bin_cnt_y_};
  BinGridSpan field_y{.data = electro_field_y_.data(),
                      .bin_cnt_x = bin_cnt_x_,
                      .bin_cnt_y = bin_cnt_y_};
  backend_->solve(density, phi, field_x, field_y);
}

void FFT::solveColumns(const std::vector<float>& density,
                       std::vector<float>& phi,
                       std::vector<float>& field_x,
                       std::vector<float>& field_y,
                       bool compute_phi)
{
  bin_density_ = density;
  backend_->solve({bin_density_.data(), bin_cnt_x_, bin_cnt_y_},
                  {phi.data(), bin_cnt_x_, bin_cnt_y_},
                  {field_x.data(), bin_cnt_x_, bin_cnt_y_},
                  {field_y.data(), bin_cnt_x_, bin_cnt_y_},
                  compute_phi);
}

const char* FFT::getBackendName() const
{
  return backend_->name();
}

}  // namespace gpl
