// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "db/infra/frBox.h"
#include "dr/FlexMazeTypes.h"
#include "drt-global.h"
#include "frBaseTypes.h"

namespace drt {

static_assert(WAVEFRONTBITSIZE <= 8,
              "FlexWavefrontGrid packs backTraceBuffer_ into uint8_t");

class FlexWavefrontGrid
{
 public:
  static constexpr uint8_t kDirMask = (1u << DIRBITSIZE) - 1u;
  static constexpr uint8_t kWavefrontBitMask = (1u << WAVEFRONTBITSIZE) - 1u;
  static constexpr uint8_t kHighDirMask
      = static_cast<uint8_t>(kDirMask << (WAVEFRONTBITSIZE - DIRBITSIZE));

  FlexWavefrontGrid(int xIn,
                    int yIn,
                    int zIn,
                    frCoord vLengthXIn,
                    frCoord vLengthYIn,
                    bool prevViaUpIn,
                    frCoord tLengthIn,
                    frCoord distIn,
                    frCost pathCostIn,
                    frCost costIn,
                    uint8_t backTraceBufferIn = 0,
                    frMIdx parentIdx = -1)
      : cost_(costIn),
        dist_(distIn),
        pathCost_(pathCostIn),
        xIdx_(xIn),
        yIdx_(yIn),
        zIdx_(static_cast<int16_t>(zIn)),
        prevViaUp_(prevViaUpIn ? 1u : 0u),
        backTraceBuffer_(backTraceBufferIn),
        vLengthX_(vLengthXIn),
        vLengthY_(vLengthYIn),
        tLength_(tLengthIn),
        parentIdx_(parentIdx)
  {
  }
  bool operator<(const FlexWavefrontGrid& b) const
  {
    if (cost_ != b.cost_) {
      return cost_ > b.cost_;  // prefer smaller cost
    }
    if (dist_ != b.dist_) {
      return dist_ > b.dist_;  // prefer routing close to pin gravity center
                               // (centerPt)
    }
    if (zIdx_ != b.zIdx_) {
      return zIdx_ < b.zIdx_;  // prefer upper layer
    }
    if (pathCost_ != b.pathCost_) {
      return pathCost_ < b.pathCost_;  // prefer larger pathcost, DFS-style
    }
    if (xIdx_ != b.xIdx_) {
      return xIdx_ > b.xIdx_;  // prefer smaller x for stable tie-breaking
    }
    if (yIdx_ != b.yIdx_) {
      return yIdx_ > b.yIdx_;  // prefer smaller y for stable tie-breaking
    }
    const uint8_t lastDirA = backTraceBuffer_ & kDirMask;
    const uint8_t lastDirB = b.backTraceBuffer_ & kDirMask;
    if (lastDirA != lastDirB) {
      return lastDirA > lastDirB;
    }
    if (prevViaUp_ != b.prevViaUp_) {
      return prevViaUp_ > b.prevViaUp_;
    }
    if (tLength_ != b.tLength_) {
      return tLength_ > b.tLength_;
    }
    if (vLengthX_ != b.vLengthX_) {
      return vLengthX_ > b.vLengthX_;
    }
    if (vLengthY_ != b.vLengthY_) {
      return vLengthY_ > b.vLengthY_;
    }
    return backTraceBuffer_ > b.backTraceBuffer_;
  }
  // getters
  frMIdx x() const { return xIdx_; }
  frMIdx y() const { return yIdx_; }
  frMIdx z() const { return zIdx_; }
  frMIdx getParentIdx() const { return parentIdx_; }
  frCost getPathCost() const { return pathCost_; }
  frCost getCost() const { return cost_; }
  uint8_t getBackTraceBuffer() const { return backTraceBuffer_; }
  frCoord getLength() const { return vLengthX_; }
  void getVLength(frCoord& vLengthXIn, frCoord& vLengthYIn) const
  {
    vLengthXIn = vLengthX_;
    vLengthYIn = vLengthY_;
  }
  bool isPrevViaUp() const { return prevViaUp_ != 0; }
  frCoord getTLength() const { return tLength_; }
  // setters

  void resetLength()
  {
    vLengthX_ = 0;
    vLengthY_ = 0;
  }
  void setPrevViaUp(bool in) { prevViaUp_ = in ? 1u : 0u; }
  frDirEnum getLastDir() const
  {
    return static_cast<frDirEnum>(backTraceBuffer_ & kDirMask);
  }
  bool isBufferFull() const { return (backTraceBuffer_ & kHighDirMask) != 0; }
  frDirEnum shiftAddBuffer(const frDirEnum dir)
  {
    const auto ret = static_cast<frDirEnum>(
        backTraceBuffer_ >> (WAVEFRONTBITSIZE - DIRBITSIZE));
    backTraceBuffer_ = static_cast<uint8_t>(
        ((backTraceBuffer_ << DIRBITSIZE) | static_cast<uint8_t>(dir))
        & kWavefrontBitMask);
    return ret;
  }
  void setSrcTaperBox(const frBox3D* b) { srcTaperBox_ = b; }
  const frBox3D* getSrcTaperBox() const { return srcTaperBox_; }

 private:
  frCost cost_;              // path + est cost
  frCoord dist_;             // to maze center
  frCost pathCost_;          // path cost
  frMIdx xIdx_;
  frMIdx yIdx_;
  int16_t zIdx_;
  uint8_t prevViaUp_;
  uint8_t backTraceBuffer_;
  frCoord vLengthX_;
  frCoord vLengthY_;
  frCoord tLength_;  // length since last turn
  frMIdx parentIdx_;
  const frBox3D* srcTaperBox_ = nullptr;
};

static_assert(sizeof(FlexWavefrontGrid) <= 48,
              "Keep FlexWavefrontGrid compact");

// 4-ary max-heap with hole-sifting for lower heap height and better cache
// locality than std::priority_queue's binary heap.
class myPriorityQueue
{
 public:
  bool empty() const { return data_.empty(); }
  std::size_t size() const { return data_.size(); }
  const FlexWavefrontGrid& top() const { return data_.front(); }

  void push(const FlexWavefrontGrid& val)
  {
    std::size_t idx = data_.size();
    data_.push_back(val);
    while (idx > 0) {
      const std::size_t parent = (idx - 1) >> 2;
      if (data_[parent] < val) {
        data_[idx] = data_[parent];
        idx = parent;
      } else {
        break;
      }
    }
    data_[idx] = val;
  }

  void pop()
  {
    const FlexWavefrontGrid last = data_.back();
    data_.pop_back();
    const std::size_t n = data_.size();
    if (n == 0) {
      return;
    }
    std::size_t idx = 0;
    while (true) {
      const std::size_t first = (idx << 2) + 1;
      if (first >= n) {
        break;
      }
      std::size_t best = first;
      const std::size_t end = std::min(first + 4, n);
      for (std::size_t c = first + 1; c < end; ++c) {
        if (data_[best] < data_[c]) {
          best = c;
        }
      }
      if (last < data_[best]) {
        data_[idx] = data_[best];
        idx = best;
      } else {
        break;
      }
    }
    data_[idx] = last;
  }

  FlexWavefrontGrid popTop()
  {
    FlexWavefrontGrid res = data_.front();
    pop();
    return res;
  }

  void cleanup() { data_.clear(); }
  void fit()
  {
    data_.clear();
    data_.shrink_to_fit();
  }

 private:
  std::vector<FlexWavefrontGrid> data_;
};

class FlexWavefront
{
 public:
  bool empty() const { return wavefrontPQ_.empty(); }
  const FlexWavefrontGrid& top() const { return wavefrontPQ_.top(); }
  void pop() { wavefrontPQ_.pop(); }
  FlexWavefrontGrid popTop() { return wavefrontPQ_.popTop(); }
  bool beatsTop(const FlexWavefrontGrid& candidate) const
  {
    return empty() || top() < candidate;
  }
  void push(const FlexWavefrontGrid& in) { wavefrontPQ_.push(in); }
  unsigned int size() const { return wavefrontPQ_.size(); }
  void cleanup() { wavefrontPQ_.cleanup(); }
  void fit() { wavefrontPQ_.fit(); }

 private:
  myPriorityQueue wavefrontPQ_;
};
}  // namespace drt
