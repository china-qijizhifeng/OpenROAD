// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cassert>
#include <cstdint>
#include <functional>
#include <utility>

namespace syn {

using Truth6 = uint64_t;

extern const Truth6 cofactor_masks[6];

// Returns the all-ones truth table for a `size`-input function:
// 2^(2^size) - 1, packed into the low bits of a Truth6.
inline Truth6 mask6(const int size)
{
  if (size == 6) {
    return 0xffffffffffffffffULL;
  }
  return (Truth6{1} << (1 << size)) - 1;
}

// Negate input variable `var_idx` (0 <= var_idx < 6) in a 64-bit truth table.
// Preserves zeros in bits above mask6(nvars) when var_idx < nvars.
inline Truth6 flipVar6(const Truth6 t, const int var_idx)
{
  const int shift = 1 << var_idx;
  const Truth6 mask = cofactor_masks[var_idx];
  return ((t & mask) >> shift) | ((t & ~mask) << shift);
}

// Swap input variables `a` and `b` (0 <= a, b < 6) in a 64-bit truth table
// using a bit-parallel delta swap.
inline Truth6 swapVars6(const Truth6 t, int a, int b)
{
  if (a == b) {
    return t;
  }
  if (a > b) {
    std::swap(a, b);
  }
  const Truth6 mask = cofactor_masks[a] & ~cofactor_masks[b];
  const int delta = (1 << b) - (1 << a);
  const Truth6 diff = ((t >> delta) ^ t) & mask;
  return t ^ diff ^ (diff << delta);
}

// Replicate the low 2^nvars bits of `t` across all 64 bits.
inline Truth6 replicate6(const Truth6 t, const int nvars)
{
  switch (nvars) {
    case 0:
      return (t & 1) ? ~Truth6{0} : Truth6{0};
    case 1:
      return (t & 0x3ULL) * 0x5555555555555555ULL;
    case 2:
      return (t & 0xFULL) * 0x1111111111111111ULL;
    case 3:
      return (t & 0xFFULL) * 0x0101010101010101ULL;
    case 4:
      return (t & 0xFFFFULL) * 0x0001000100010001ULL;
    case 5:
      return (t & 0xFFFFFFFFULL) * 0x0000000100000001ULL;
    default:
      return t;
  }
}

// Apply input complements `compls[i]` and permutation `order[j] -> j`
// (old variable `order[j]` moves to position `j`) to `m` (already masked to
// `mask6(ninputs)`) using bit-parallel operations.
inline Truth6 applyVarTransform6(Truth6 m,
                                 const int ninputs,
                                 const bool compls[6],
                                 const int order[6])
{
  for (int i = 0; i < ninputs; i++) {
    if (compls[i]) {
      m = flipVar6(m, i);
    }
  }
  int cur_at[6] = {0, 1, 2, 3, 4, 5};
  int pos_of[6] = {0, 1, 2, 3, 4, 5};
  for (int j = 0; j < ninputs; j++) {
    const int v = order[j];
    const int p = pos_of[v];
    if (p != j) {
      m = swapVars6(m, j, p);
      const int displaced = cur_at[j];
      cur_at[j] = v;
      cur_at[p] = displaced;
      pos_of[v] = j;
      pos_of[displaced] = p;
    }
  }
  return m;
}

// Bit-parallel relabeling of truth table `t1` (over strictly sorted variable
// IDs `vars1[0..nvars1-1]`) onto strictly sorted variable IDs
// `vars2[0..nvars2-1]`. Variables in `vars2 \ vars1` become don't-cares.
// Variables in `vars1 \ vars2` must not be in `t1`'s support.
inline Truth6 recode6(const Truth6 t1,
                      const uint32_t* vars1,
                      const int nvars1,
                      const uint32_t* vars2,
                      const int nvars2)
{
  int src[6];
  int dst[6];
  int ncommon = 0;
  int i1 = 0;
  int i2 = 0;
  while (i1 < nvars1 && i2 < nvars2) {
    if (vars1[i1] == vars2[i2]) {
      src[ncommon] = i1;
      dst[ncommon] = i2;
      ncommon++;
      i1++;
      i2++;
    } else if (vars1[i1] < vars2[i2]) {
      i1++;
    } else {
      i2++;
    }
  }

  Truth6 t = replicate6(t1, nvars1);
  for (int c = 0; c < ncommon; c++) {
    if (src[c] != c) {
      t = swapVars6(t, c, src[c]);
    }
  }
  for (int c = ncommon - 1; c >= 0; c--) {
    if (dst[c] != c) {
      t = swapVars6(t, c, dst[c]);
    }
  }
  return t & mask6(nvars2);
}

// NPN-equivalence transformation between two Boolean functions.
//
// Two functions are NPN-equivalent if one can be obtained from the other by
// some combination of input negation (N), input permutation (P), and output
// negation (N). This struct records such a mapping: input i is optionally
// inverted (input_complement[i]) and routed to position permutation[i], and
// the result is optionally inverted (output_complement).
//
// Apply to a truth table via operator(), compose two transforms with
// operator*, and invert via inv(). The technology mapper uses these to
// describe how the variables of a cut wire up to a library cell's input
// ports, with the inversion bits tracking inverters that fold into the
// match.

struct NPN
{
  bool output_complement = false;
  bool input_complement[6] = {};
  int permutation[6] = {-1, -1, -1, -1, -1, -1};

  static NPN identity(const int ninputs)
  {
    NPN ret;
    for (int i = 0; i < ninputs; i++) {
      ret.permutation[i] = i;
    }
    return ret;
  }

  bool isIdentity() const
  {
    if (output_complement) {
      return false;
    }
    for (int i = 0; i < 6 && permutation[i] != -1; i++) {
      if (permutation[i] != i || input_complement[i]) {
        return false;
      }
    }
    return true;
  }

  int ninputs() const
  {
    int n = 0;
    while (n < 6 && permutation[n] != -1) {
      ++n;
    }
    return n;
  }

  Truth6 operator()(const Truth6 m) const
  {
    const int n = ninputs();
    if (n == 0) {
      return output_complement ? ((m & 1) ^ 1) : (m & 1);
    }
    int order[6] = {};
    for (int j = 0; j < n; j++) {
      assert(permutation[j] >= 0 && permutation[j] < n);
      order[permutation[j]] = j;
    }
    Truth6 ret = applyVarTransform6(m & mask6(n), n, input_complement, order);
    if (output_complement) {
      ret ^= mask6(n);
    }
    return ret;
  }

  NPN operator*(const NPN& other) const
  {
    NPN ret;
    ret.output_complement = output_complement ^ other.output_complement;
    for (int i = 0; i < 6 && permutation[i] != -1; i++) {
      ret.permutation[i] = permutation[other.permutation[i]];
      ret.input_complement[i]
          = input_complement[other.permutation[i]] ^ other.input_complement[i];
    }
    return ret;
  }

  NPN inv() const
  {
    NPN ret;
    ret.output_complement = output_complement;
    for (int i = 0; i < 6 && permutation[i] != -1; i++) {
      ret.permutation[permutation[i]] = i;
      ret.input_complement[permutation[i]] = input_complement[i];
    }
    return ret;
  }

  int cFingerprint() const
  {
    return output_complement | input_complement[0] << 1
           | input_complement[1] << 2 | input_complement[2] << 3
           | input_complement[3] << 4 | input_complement[4] << 5
           | input_complement[5] << 6;
  }

  bool isPermutation() const { return cFingerprint() == 0; }
};

Truth6 npnSemiclass(Truth6 m, int ninputs, NPN& npn);
void npnSemiclassAllRepr(Truth6 m,
                         int ninputs,
                         const std::function<void(Truth6, NPN&)>& cb);

}  // namespace syn
