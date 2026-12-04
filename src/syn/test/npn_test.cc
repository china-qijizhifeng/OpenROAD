// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <cstdint>
#include <random>
#include <set>
#include <vector>

#include "flow/combinational_mapper_npn.h"
#include "gtest/gtest.h"

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}

namespace syn {

namespace {

// Exact scalar reference matching the original combinational_mapper.cc loop.
Truth6 scalarRecode6(const Truth6 t1,
                     const uint32_t* vars1,
                     const int nvars1,
                     const uint32_t* vars2,
                     const int nvars2)
{
  Truth6 t2 = 0;
  for (int i2 = 0; i2 < (1 << nvars2); i2++) {
    int i1 = 0;
    int var2i = 0;
    for (int var1i = 0; var1i < nvars1; var1i++) {
      while (var2i < nvars2 && vars2[var2i] < vars1[var1i]) {
        var2i++;
      }
      if (var2i == nvars2) {
        break;
      }
      if (i2 & (1 << var2i)) {
        i1 |= 1 << var1i;
      }
    }
    if (t1 & (Truth6{1} << i1)) {
      t2 |= Truth6{1} << i2;
    }
  }
  return t2;
}

Truth6 scalarApplyNpn(const Truth6 m, const NPN& npn)
{
  const int n = npn.ninputs();
  Truth6 ret = 0;
  for (int idx1 = 0; idx1 < (1 << n); idx1++) {
    if (!(m & (Truth6{1} << idx1))) {
      continue;
    }
    int idx2 = 0;
    for (int j = 0; j < n; j++) {
      if ((!!(idx1 & (1 << j))) ^ npn.input_complement[j]) {
        idx2 |= 1 << npn.permutation[j];
      }
    }
    ret |= Truth6{1} << idx2;
  }
  if (npn.output_complement) {
    ret ^= mask6(n);
  }
  return ret;
}

// Make `t` independent of variable `var_idx` (copy 0-cofactor to 1-cofactor).
Truth6 dropVarSupport(const Truth6 t, const int var_idx)
{
  const Truth6 co0 = t & ~cofactor_masks[var_idx];
  return co0 | (co0 << (1 << var_idx));
}

}  // namespace

TEST(NpnTest, ClassifyK4)
{
  int K = 4;

  std::set<Truth6> seen;
  int unique_classes = 0;
  for (Truth6 f = 0; f < (1 << (1 << K)); f++) {
    NPN map;
    Truth6 semiclass;
    semiclass = npnSemiclass(f, K, map);

    ASSERT_EQ(semiclass, map(f));
    ASSERT_EQ(semiclass, scalarApplyNpn(f, map));
    NPN map_inv = map.inv();
    ASSERT_EQ(map_inv(semiclass), f);
    ASSERT_TRUE((map_inv * map).isIdentity());
    ASSERT_TRUE((map * map_inv).isIdentity());

    if (seen.contains(semiclass)) {
      continue;
    }

    unique_classes++;

    npnSemiclassAllRepr(f, K, [&](const Truth6 repr, const NPN& npn) {
      ASSERT_EQ(repr, scalarApplyNpn(f, npn));
      seen.insert(repr);
    });
  }

  // See https://oeis.org/A000370
  ASSERT_EQ(unique_classes, 222);
}

TEST(NpnTest, Recode6ExhaustiveStretchAndShrink)
{
  // Exhaustively verify all subsets vars1 <= vars2 over a universe of 6 vars.
  const uint32_t universe[6] = {3, 7, 15, 42, 100, 999};
  std::mt19937_64 rng(0x123456789abcdef0ULL);

  for (int mask2 = 0; mask2 < (1 << 6); mask2++) {
    uint32_t vars2[6];
    int nvars2 = 0;
    for (int b = 0; b < 6; b++) {
      if (mask2 & (1 << b)) {
        vars2[nvars2++] = universe[b];
      }
    }

    // Iterate all submasks mask1 of mask2 (stretch: vars1 subset of vars2).
    for (int mask1 = mask2;; mask1 = (mask1 - 1) & mask2) {
      uint32_t vars1[6];
      int nvars1 = 0;
      for (int b = 0; b < 6; b++) {
        if (mask1 & (1 << b)) {
          vars1[nvars1++] = universe[b];
        }
      }

      const int trials = (nvars1 <= 2) ? (1 << (1 << nvars1)) : 32;
      for (int t_idx = 0; t_idx < trials; t_idx++) {
        const Truth6 t1 = (nvars1 <= 2) ? static_cast<Truth6>(t_idx)
                                        : (rng() & mask6(nvars1));
        const Truth6 expected = scalarRecode6(t1, vars1, nvars1, vars2, nvars2);
        const Truth6 actual = recode6(t1, vars1, nvars1, vars2, nvars2);
        ASSERT_EQ(actual, expected)
            << "Stretch mismatch mask1=" << mask1 << " mask2=" << mask2;

        // Shrink back from vars2 to vars1 (all vars in vars2 \ vars1 are
        // unsupported in `actual`).
        const Truth6 shrunk_expected
            = scalarRecode6(actual, vars2, nvars2, vars1, nvars1);
        const Truth6 shrunk_actual
            = recode6(actual, vars2, nvars2, vars1, nvars1);
        ASSERT_EQ(shrunk_actual, shrunk_expected)
            << "Shrink mismatch mask1=" << mask1 << " mask2=" << mask2;
        ASSERT_EQ(shrunk_actual, t1 & mask6(nvars1));
      }

      if (mask1 == 0) {
        break;
      }
    }
  }
}

TEST(NpnTest, Recode6MixedDropAndInsert)
{
  // Test general recode6 where vars1 has unsupported vars not in vars2 AND
  // vars2 has new don't-care vars not in vars1.
  std::mt19937_64 rng(0xfedcba9876543210ULL);
  for (int trial = 0; trial < 5000; trial++) {
    const int nvars1 = static_cast<int>(rng() % 7);
    const int nvars2 = static_cast<int>(rng() % 7);

    std::vector<uint32_t> pool(12);
    for (int i = 0; i < 12; i++) {
      pool[i] = static_cast<uint32_t>(10 + i * 7);
    }
    std::shuffle(pool.begin(), pool.end(), rng);
    std::vector<uint32_t> v1(pool.begin(), pool.begin() + nvars1);
    std::sort(v1.begin(), v1.end());

    std::shuffle(pool.begin(), pool.end(), rng);
    std::vector<uint32_t> v2(pool.begin(), pool.begin() + nvars2);
    std::sort(v2.begin(), v2.end());

    Truth6 t1 = rng() & mask6(nvars1);
    // Clear support of every variable in v1 that is not present in v2.
    for (int i = 0; i < nvars1; i++) {
      if (!std::binary_search(v2.begin(), v2.end(), v1[i])) {
        t1 = dropVarSupport(t1, i) & mask6(nvars1);
      }
    }

    const Truth6 expected
        = scalarRecode6(t1, v1.data(), nvars1, v2.data(), nvars2);
    const Truth6 actual = recode6(t1, v1.data(), nvars1, v2.data(), nvars2);
    ASSERT_EQ(actual, expected) << "Mixed recode mismatch at trial " << trial;
  }
}

TEST(NpnTest, NpnSemiclassMatchesScalarK1ToK6)
{
  std::mt19937_64 rng(0x0102030405060708ULL);
  for (int k = 1; k <= 6; k++) {
    const int ntrials = (k <= 3) ? (1 << (1 << k)) : 1000;
    for (int idx = 0; idx < ntrials; idx++) {
      const Truth6 f = (k <= 3) ? static_cast<Truth6>(idx) : (rng() & mask6(k));
      NPN npn;
      const Truth6 sc = npnSemiclass(f, k, npn);
      ASSERT_EQ(sc, scalarApplyNpn(f, npn));
      ASSERT_EQ(sc, npn(f));
      const NPN inv = npn.inv();
      ASSERT_EQ(inv(sc), f);
      ASSERT_EQ(scalarApplyNpn(sc, inv), f);
      ASSERT_TRUE((inv * npn).isIdentity());
    }
  }
}

}  // namespace syn
