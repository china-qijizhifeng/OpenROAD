// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "TechChar.h"

#include <unistd.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <bitset>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "CtsOptions.h"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "odb/dbSet.h"
#include "rsz/Resizer.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/InternalPower.hh"
#include "sta/Liberty.hh"
#include "sta/LibertyClass.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/PowerClass.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/SearchClass.hh"
#include "sta/StringUtil.hh"
#include "sta/TableModel.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/Transition.hh"
#include "sta/Units.hh"
#include "utl/Logger.h"
#include "utl/algorithms.h"

namespace cts {

using utl::CTS;

namespace {

constexpr char kTechCharCacheMagic[16] = "OR_CTS_TC_V0001";

class Sha256
{
 public:
  void update(const void* data, size_t len)
  {
    const auto* bytes = static_cast<const uint8_t*>(data);
    bit_len_ += static_cast<uint64_t>(len) * 8;
    size_t i = 0;
    if (buf_len_ > 0) {
      while (i < len && buf_len_ < 64) {
        buf_[buf_len_++] = bytes[i++];
      }
      if (buf_len_ == 64) {
        transform(buf_.data());
        buf_len_ = 0;
      }
    }
    while (i + 64 <= len) {
      transform(bytes + i);
      i += 64;
    }
    while (i < len) {
      buf_[buf_len_++] = bytes[i++];
    }
  }

  template <typename T>
  void updateVal(const T& val)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    update(&val, sizeof(T));
  }

  void updateFloat(float v) { updateVal(std::bit_cast<uint32_t>(v)); }
  void updateDouble(double v) { updateVal(std::bit_cast<uint64_t>(v)); }

  void updateStr(const std::string& s)
  {
    const uint64_t n = s.size();
    updateVal(n);
    if (n > 0) {
      update(s.data(), n);
    }
  }

  std::array<uint8_t, 32> digest()
  {
    std::array<uint8_t, 64> pad{};
    std::memcpy(pad.data(), buf_.data(), buf_len_);
    pad[buf_len_] = 0x80;
    if (buf_len_ >= 56) {
      transform(pad.data());
      pad.fill(0);
    }
    for (int i = 0; i < 8; ++i) {
      pad[63 - i] = static_cast<uint8_t>((bit_len_ >> (8 * i)) & 0xFF);
    }
    transform(pad.data());

    std::array<uint8_t, 32> out{};
    for (int i = 0; i < 8; ++i) {
      out[4 * i + 0] = static_cast<uint8_t>((state_[i] >> 24) & 0xFF);
      out[4 * i + 1] = static_cast<uint8_t>((state_[i] >> 16) & 0xFF);
      out[4 * i + 2] = static_cast<uint8_t>((state_[i] >> 8) & 0xFF);
      out[4 * i + 3] = static_cast<uint8_t>(state_[i] & 0xFF);
    }
    return out;
  }

  static std::string toHex(const std::array<uint8_t, 32>& d)
  {
    static constexpr char kHex[] = "0123456789abcdef";
    std::string out(64, '0');
    for (size_t i = 0; i < 32; ++i) {
      out[2 * i] = kHex[(d[i] >> 4) & 0xF];
      out[2 * i + 1] = kHex[d[i] & 0xF];
    }
    return out;
  }

 private:
  static inline uint32_t rotr(uint32_t x, uint32_t n)
  {
    return (x >> n) | (x << (32 - n));
  }

  void transform(const uint8_t block[64])
  {
    static constexpr uint32_t kK[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1,
        0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
        0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786,
        0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
        0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
        0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a,
        0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};

    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
      w[i] = (static_cast<uint32_t>(block[4 * i]) << 24)
             | (static_cast<uint32_t>(block[4 * i + 1]) << 16)
             | (static_cast<uint32_t>(block[4 * i + 2]) << 8)
             | static_cast<uint32_t>(block[4 * i + 3]);
    }
    for (int i = 16; i < 64; ++i) {
      const uint32_t s0
          = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
      const uint32_t s1
          = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }

    uint32_t a = state_[0];
    uint32_t b = state_[1];
    uint32_t c = state_[2];
    uint32_t d = state_[3];
    uint32_t e = state_[4];
    uint32_t f = state_[5];
    uint32_t g = state_[6];
    uint32_t h = state_[7];

    for (int i = 0; i < 64; ++i) {
      const uint32_t s1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
      const uint32_t ch = (e & f) ^ ((~e) & g);
      const uint32_t temp1 = h + s1 + ch + kK[i] + w[i];
      const uint32_t s0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
      const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
      const uint32_t temp2 = s0 + maj;

      h = g;
      g = f;
      f = e;
      e = d + temp1;
      d = c;
      c = b;
      b = a;
      a = temp1 + temp2;
    }

    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
  }

  std::array<uint32_t, 8> state_ = {0x6a09e667,
                                    0xbb67ae85,
                                    0x3c6ef372,
                                    0xa54ff53a,
                                    0x510e527f,
                                    0x9b05688c,
                                    0x1f83d9ab,
                                    0x5be0cd19};
  std::array<uint8_t, 64> buf_{};
  size_t buf_len_ = 0;
  uint64_t bit_len_ = 0;
};

void hashTableModel(Sha256& sha, const sta::TableModel* model)
{
  if (model == nullptr) {
    sha.updateVal(uint8_t{0});
    return;
  }
  sha.updateVal(uint8_t{1});
  const int order = model->order();
  sha.updateVal(static_cast<int32_t>(order));

  auto hash_axis = [&](const sta::TableAxis* axis) {
    if (axis == nullptr) {
      sha.updateVal(uint8_t{0});
      return size_t{1};
    }
    sha.updateVal(uint8_t{1});
    sha.updateVal(static_cast<int32_t>(axis->variable()));
    const sta::FloatSeq& vals = axis->values();
    sha.updateVal(static_cast<uint64_t>(vals.size()));
    for (float v : vals) {
      sha.updateFloat(v);
    }
    return vals.size();
  };

  const size_t n1 = hash_axis(model->axis1());
  const size_t n2 = hash_axis(model->axis2());
  const size_t n3 = hash_axis(model->axis3());

  if (order == 0) {
    sha.updateFloat(model->value(0, 0, 0));
  } else if (order == 1) {
    for (size_t i1 = 0; i1 < n1; ++i1) {
      sha.updateFloat(model->value(i1, 0, 0));
    }
  } else if (order == 2) {
    for (size_t i1 = 0; i1 < n1; ++i1) {
      for (size_t i2 = 0; i2 < n2; ++i2) {
        sha.updateFloat(model->value(i1, i2, 0));
      }
    }
  } else if (order == 3) {
    for (size_t i1 = 0; i1 < n1; ++i1) {
      for (size_t i2 = 0; i2 < n2; ++i2) {
        for (size_t i3 = 0; i3 < n3; ++i3) {
          sha.updateFloat(model->value(i1, i2, i3));
        }
      }
    }
  }
}

void writeBytes(std::vector<uint8_t>& out, const void* data, size_t len)
{
  const auto* p = static_cast<const uint8_t*>(data);
  out.insert(out.end(), p, p + len);
}

template <typename T>
void writePod(std::vector<uint8_t>& out, const T& val)
{
  static_assert(std::is_trivially_copyable_v<T>);
  writeBytes(out, &val, sizeof(T));
}

template <typename T>
bool readPod(const uint8_t*& cur, const uint8_t* end, T& val)
{
  static_assert(std::is_trivially_copyable_v<T>);
  if (static_cast<size_t>(end - cur) < sizeof(T)) {
    return false;
  }
  std::memcpy(&val, cur, sizeof(T));
  cur += sizeof(T);
  return true;
}

// Generate all monotonic non-decreasing buffer configs of length B over
// [0..M-1] in the exact wrap-around order visited by TechChar:
// starting at [M-1, ..., M-1], then [0, ..., 0], ..., up to the predecessor of
// [M-1, ..., M-1].
void generateMonotonicConfigs(const size_t num_buffers,
                              const size_t num_nodes,
                              std::vector<std::vector<size_t>>& out)
{
  out.clear();
  if (num_nodes == 0 || num_buffers == 0) {
    return;
  }
  // Collect all monotonic configs in ascending base-M order of
  // sum(c[i] * M^i), where c[0] <= c[1] <= ... <= c[B-1].
  // Because c[B-1] is the most significant digit, iterating c[B-1] from 0..M-1,
  // c[B-2] from 0..c[B-1], ..., c[0] from 0..c[1] produces the exact same
  // order as incrementing currNumber and filtering by isTopologyMonotonic.
  std::vector<std::vector<size_t>> asc;
  std::vector<size_t> cur(num_nodes, 0);
  auto dfs = [&](auto&& self, int pos, size_t upper) -> void {
    if (pos < 0) {
      asc.push_back(cur);
      return;
    }
    for (size_t v = 0; v <= upper; ++v) {
      cur[pos] = v;
      self(self, pos - 1, v);
    }
  };
  dfs(dfs, static_cast<int>(num_nodes) - 1, num_buffers - 1);

  if (asc.empty()) {
    return;
  }
  // Original code starts at [M-1, ..., M-1] (the last element of asc), then
  // wraps to asc[0], asc[1], ..., asc[asc.size() - 2].
  out.reserve(asc.size());
  out.push_back(asc.back());
  for (size_t i = 0; i + 1 < asc.size(); ++i) {
    out.push_back(std::move(asc[i]));
  }
}

}  // namespace

TechChar::TechChar(CtsOptions* options,
                   odb::dbDatabase* db,
                   sta::dbSta* sta,
                   rsz::Resizer* resizer,
                   est::EstimateParasitics* estimate_parasitics,
                   sta::dbNetwork* db_network,
                   utl::Logger* logger)
    : options_(options),
      db_(db),
      resizer_(resizer),
      estimate_parasitics_(estimate_parasitics),
      openSta_(sta),
      openStaChar_(nullptr),
      db_network_(db_network),
      logger_(logger),
      resPerDBU_(0.0),
      capPerDBU_(0.0)
{
}

void TechChar::compileLut(const std::vector<TechChar::ResultData>& lutSols)
{
  debugPrint(logger_, CTS, "tech char", 1, "Compiling LUT.");
  initLengthUnits();

  minSegmentLength_ = toInternalLengthUnit(minSegmentLength_);
  maxSegmentLength_ = toInternalLengthUnit(maxSegmentLength_);

  reportCharacterizationBounds();  // min and max values already set
  checkCharacterizationBounds();

  unsigned noSlewDegradationCount = 0;
  actualMinInputCap_ = std::numeric_limits<unsigned>::max();
  // For the results in each wire segment...
  for (ResultData lutLine : lutSols) {
    actualMinInputCap_
        = std::min(static_cast<unsigned>(lutLine.totalcap), actualMinInputCap_);
    // Checks the output slew of the wiresegment.
    if (lutLine.isPureWire && lutLine.pinSlew <= lutLine.inSlew) {
      ++noSlewDegradationCount;
      ++lutLine.pinSlew;
    }

    const unsigned length = toInternalLengthUnit(lutLine.wirelength);

    WireSegment& segment = createWireSegment(length,
                                             (unsigned) lutLine.load,
                                             (unsigned) lutLine.pinSlew,
                                             lutLine.totalPower,
                                             (unsigned) lutLine.pinArrival,
                                             (unsigned) lutLine.totalcap,
                                             (unsigned) lutLine.inSlew);

    if (!(lutLine.isPureWire)) {
      // Goes through the topology of the wiresegment and defines the buffer
      // locations and masters.
      int wl2FirstBuffer
          = std::round(std::stod(lutLine.topology[0]) * (double) length);
      int lastWl = 0;
      int maxIndex = 0;
      if (lutLine.topology.size() % 2 == 0) {
        maxIndex = lutLine.topology.size();
      } else {
        maxIndex = lutLine.topology.size() - 1;
        lastWl = std::round(std::stod(lutLine.topology[maxIndex])
                            * (double) length);
      }
      for (int topologyIndex = 0; topologyIndex < maxIndex; topologyIndex++) {
        const std::string topologyS = lutLine.topology[topologyIndex];
        // Each buffered topology always has a wire segment followed by a
        // buffer.
        if (std::ranges::find(masterNames_, topologyS) == masterNames_.end()) {
          // Is a number (i.e. a wire segment).
          segment.addBuffer(std::stod(topologyS));
        } else {
          segment.addBufferMaster(topologyS);
        }
      }
      segment.setLastWl(lastWl);
      segment.setWl2FirstBuffer(wl2FirstBuffer);
    } else {
      int wl = std::round(std::stod(lutLine.topology[0]) * (double) length);
      segment.setLastWl(wl);
      segment.setWl2FirstBuffer(wl);
    }
  }

  if (logger_->debugCheck(utl::CTS, "tech char", 1)
      && noSlewDegradationCount > 0) {
    logger_->warn(CTS,
                  43,
                  "{} wires are pure wire and no slew degradation.\n"
                  "TritonCTS forced slew degradation on these wires.",
                  noSlewDegradationCount);
    logger_->info(
        CTS, 46, "    Number of wire segments: {}.", wireSegments_.size());
    logger_->info(CTS,
                  47,
                  "    Number of keys in characterization LUT: {}.",
                  keyToWireSegments_.size());

    logger_->info(CTS, 48, "    Actual min input cap: {}.", actualMinInputCap_);
  }
}

void TechChar::initLengthUnits()
{
  lengthUnitRatio_ = options_->getWireSegmentUnit() / lengthUnit_;
}

inline void TechChar::reportCharacterizationBounds() const
{
  if (logger_->debugCheck(utl::CTS, "tech char", 1)) {
    logger_->report(
        "Min. len    Max. len    Min. cap    Max. cap    Min. slew   Max. "
        "slew");

    logger_->report("{:<12}{:<12}{:<12}{:<12}{:<12}{:<12}",
                    minSegmentLength_,
                    maxSegmentLength_,
                    minCapacitance_,
                    maxCapacitance_,
                    minSlew_,
                    maxSlew_);
  }
}

inline void TechChar::checkCharacterizationBounds() const
{
  if (minSegmentLength_ > MAX_NORMALIZED_VAL
      || maxSegmentLength_ > MAX_NORMALIZED_VAL
      || minCapacitance_ > MAX_NORMALIZED_VAL
      || maxCapacitance_ > MAX_NORMALIZED_VAL || minSlew_ > MAX_NORMALIZED_VAL
      || maxSlew_ > MAX_NORMALIZED_VAL) {
    logger_->error(
        CTS,
        65,
        "Normalized values in the LUT should be in the range [1, {}\n"
        "    Check the table above to see the normalization ranges and your "
        "    characterization configuration.",
        std::to_string(MAX_NORMALIZED_VAL));
  }
}

inline WireSegment& TechChar::createWireSegment(uint8_t length,
                                                uint8_t load,
                                                uint8_t outputSlew,
                                                double power,
                                                unsigned delay,
                                                uint8_t inputCap,
                                                uint8_t inputSlew)
{
  wireSegments_.emplace_back(
      length, load, outputSlew, power, delay, inputCap, inputSlew);

  const unsigned segmentIdx = wireSegments_.size() - 1;
  const unsigned key = computeKey(length, load, outputSlew);

  if (keyToWireSegments_.find(key) == keyToWireSegments_.end()) {
    keyToWireSegments_[key] = std::deque<unsigned>();
  }

  keyToWireSegments_[key].push_back(segmentIdx);

  return wireSegments_.back();
}

void TechChar::forEachWireSegment(
    const std::function<void(unsigned, const WireSegment&)>& func) const
{
  for (unsigned idx = 0; idx < wireSegments_.size(); ++idx) {
    func(idx, wireSegments_[idx]);
  }
};

void TechChar::forEachWireSegment(
    uint8_t length,
    uint8_t load,
    uint8_t outputSlew,
    const std::function<void(unsigned, const WireSegment&)>& func) const
{
  const unsigned key = computeKey(length, load, outputSlew);

  if (keyToWireSegments_.find(key) != keyToWireSegments_.end()) {
    const std::deque<unsigned>& wireSegmentsIdx = keyToWireSegments_.at(key);
    for (unsigned idx : wireSegmentsIdx) {
      func(idx, wireSegments_[idx]);
    }
  }
}

void TechChar::report() const
{
  logger_->report("\n");
  logger_->report(
      "*********************************************************************");
  logger_->report(
      "*                     Report Characterization                       *");
  logger_->report(
      "*********************************************************************");
  logger_->report(
      "     Idx  Len  Load      Out slew    Power   Delay"
      "   In cap  In slew Buf     Buf Locs");

  forEachWireSegment([&](unsigned idx, const WireSegment& segment) {
    std::string buffLocs;
    for (unsigned idx = 0; idx < segment.getNumBuffers(); ++idx) {
      buffLocs += std::to_string(segment.getBufferLocation(idx)) + " ";
    }

    logger_->report("     {:<5}{:<5}{:<10}{:<12}{:<8}{:<8}{:<8}{:<8}{:<10}{}",
                    idx,
                    segment.getLength(),
                    segment.getLoad(),
                    segment.getOutputSlew(),
                    segment.getPower(),
                    segment.getDelay(),
                    segment.getInputCap(),
                    segment.getInputSlew(),
                    segment.isBuffered(),
                    buffLocs);
  });

  logger_->report(
      "*************************************************************");
}

void TechChar::reportSegments(uint8_t length,
                              uint8_t load,
                              uint8_t outputSlew) const
{
  logger_->report("\n");
  logger_->report(
      "*********************************************************************");
  logger_->report(
      "*                     Report Characterization                       *");
  logger_->report(
      "*********************************************************************");

  logger_->report(
      " Reporting wire segments with length: {} load: {} out slew: {}",
      length,
      load,
      outputSlew);

  logger_->report(
      "     Idx  Len  Load      Out slew    Power   Delay"
      "   In cap  In slew Buf     Buf Locs");

  forEachWireSegment(
      length, load, outputSlew, [&](unsigned idx, const WireSegment& segment) {
        std::string buffLocs;
        for (unsigned idx = 0; idx < segment.getNumBuffers(); ++idx) {
          buffLocs += std::to_string(segment.getBufferLocation(idx)) + " ";
        }
        logger_->report(
            "     {:<5}{:<5}{:<10}{:<12}{:<8}{:<8}{:<8}{:<8}{:<10}{}",
            idx,
            segment.getLength(),
            segment.getLoad(),
            segment.getOutputSlew(),
            segment.getPower(),
            segment.getDelay(),
            segment.getInputCap(),
            segment.getInputSlew(),
            segment.isBuffered(),
            buffLocs);
      });
}

void TechChar::printCharacterization() const
{
  logger_->report("minSegmentLength = {}", minSegmentLength_);
  logger_->report("maxSegmentLength = {}", maxSegmentLength_);
  logger_->report("minCapacitance = {}", minCapacitance_);
  logger_->report("maxCapacitance = {}", maxCapacitance_);
  logger_->report("minSlew = {}", minSlew_);
  logger_->report("maxSlew = {}", maxSlew_);
  logger_->report("wireSegmentUnit = {}", options_->getWireSegmentUnit());

  logger_->report(
      "\n   idx length load outSlew power delay inCap inSlew pureWire Wl2First "
      "LastWl bufLoc");
  forEachWireSegment([&](unsigned idx, const WireSegment& segment) {
    std::string buffer_locations;
    for (unsigned idx = 0; idx < segment.getNumBuffers(); ++idx) {
      buffer_locations += std::to_string(segment.getBufferLocation(idx)) + " ";
    }

    logger_->report("{:6} {:4} {:4} {:4} {:.4e} {:4} {:4} {:4} {} {:4} {:4} {}",
                    idx,
                    (unsigned) segment.getLength(),
                    (unsigned) segment.getLoad(),
                    (unsigned) segment.getOutputSlew(),
                    segment.getPower(),
                    segment.getDelay(),
                    (unsigned) segment.getInputCap(),
                    (unsigned) segment.getInputSlew(),
                    !segment.isBuffered(),
                    segment.getWl2FirstBuffer(),
                    segment.getLastWl(),
                    buffer_locations);
  });
}

void TechChar::printSolution() const
{
  logger_->report("idx <length,buffer>*");
  forEachWireSegment([&](unsigned idx, const WireSegment& segment) {
    std::string report = std::to_string(idx) + " ";

    if (segment.isBuffered()) {
      for (unsigned idx = 0; idx < segment.getNumBuffers(); ++idx) {
        const float wirelengthValue
            = segment.getBufferLocation(idx)
              * ((float) (segment.getLength())
                 * (float) (options_->getWireSegmentUnit()));

        report += std::to_string(lround(wirelengthValue));
        report += "," + segment.getBufferMaster(idx);
        if (!(idx + 1 >= segment.getNumBuffers())) {
          report += ",";
        }
      }
    } else {
      const float wirelengthValue = (float) (segment.getLength())
                                    * (float) (options_->getWireSegmentUnit());
      report += std::to_string(lround(wirelengthValue));
    }

    logger_->report("{}", report);
  });
}

void TechChar::createFakeEntries(unsigned length, unsigned fakeLength)
{
  // This condition would just duplicate wires that already exist
  if (length == fakeLength) {
    return;
  }

  if (logger_->debugCheck(utl::CTS, "tech char", 1)) {
    logger_->warn(CTS, 45, "Creating fake entries in the LUT.");
  }
  for (unsigned load = 1; load <= getMaxCapacitance(); ++load) {
    for (unsigned outSlew = 1; outSlew <= getMaxSlew(); ++outSlew) {
      forEachWireSegment(
          length, load, outSlew, [&](unsigned key, const WireSegment& seg) {
            const unsigned power = seg.getPower();
            const unsigned delay = seg.getDelay();
            const unsigned inputCap = seg.getInputCap();
            const unsigned inputSlew = seg.getInputSlew();
            const int wl2FirstBuffer = seg.getWl2FirstBuffer();
            const int lastWl = seg.getLastWl();

            WireSegment& fakeSeg = createWireSegment(
                fakeLength, load, outSlew, power, delay, inputCap, inputSlew);

            for (unsigned buf = 0; buf < seg.getNumBuffers(); ++buf) {
              fakeSeg.addBuffer(seg.getBufferLocation(buf));
              fakeSeg.addBufferMaster(seg.getBufferMaster(buf));
            }
            fakeSeg.setWl2FirstBuffer(wl2FirstBuffer);
            fakeSeg.setLastWl(lastWl);
          });
    }
  }
}

void TechChar::reportSegment(unsigned key) const
{
  const WireSegment& seg = getWireSegment(key);

  debugPrint(logger_,
             CTS,
             "tech char",
             1,
             "    Key: {} inSlew: {} inCap: {} outSlew: {} load: {} length: {} "
             "wl2fistyBuf: {} lastWL: {} delay: "
             "{}",
             key,
             seg.getInputSlew(),
             seg.getInputCap(),
             seg.getOutputSlew(),
             seg.getLoad(),
             seg.getLength(),
             seg.getWl2FirstBuffer(),
             seg.getLastWl(),
             seg.getDelay());

  for (unsigned idx = 0; idx < seg.getNumBuffers(); ++idx) {
    debugPrint(logger_,
               CTS,
               "tech char",
               1,
               "      location: {} buffer: {}",
               seg.getBufferLocation(idx),
               seg.getBufferMaster(idx));
  }
}

void TechChar::initClockLayerResCap(float dbUnitsPerMicron)
{
  // Clock RC should be set with set_wire_rc -clock
  sta::Scene* corner = openSta_->cmdScene();

  // convert from per meter to per dbu
  capPerDBU_ = estimate_parasitics_->wireClkCapacitance(corner) * 1e-6
               / dbUnitsPerMicron;
  resPerDBU_ = estimate_parasitics_->wireClkResistance(corner) * 1e-6
               / dbUnitsPerMicron;

  if (resPerDBU_ == 0.0 || capPerDBU_ == 0.0) {
    logger_->warn(CTS,
                  104,
                  "Clock wire resistance/capacitance values are zero.\nUse "
                  "set_wire_rc to set them.");
  }
}

// Characterization Methods

void TechChar::initCharacterization()
{
  odb::dbChip* chip = db_->getChip();
  odb::dbBlock* block = chip->getBlock();
  const float dbUnitsPerMicron = block->getDbUnitsPerMicron();

  initClockLayerResCap(dbUnitsPerMicron);

  // Gets the buffer masters and its in/out pins.
  std::vector<std::string> masterVector = options_->getBufferList();
  if (masterVector.empty()) {
    logger_->error(CTS, 73, "Buffer not found. Check your -buf_list input.");
  }

  // Announce root and sink buffers
  finalizeRootSinkBuffers();

  // Trim and sort buffer list in ascending order of max cap limit
  trimSortBufferList(masterVector);

  // Runs after the buffer list sanity checks in trimSortBufferList
  createDelayBufList();

  float maxBuffCap = 0.0;
  std::string bufMasterName;
  std::vector<float> axisSlews, axisLoads;
  for (const std::string& master_name : masterVector) {
    float maxCap = 0.0;
    bool maxCapExist = false;
    odb::dbMaster* buf = db_->findMaster(master_name.c_str());
    sta::Cell* masterCell = db_network_->dbToSta(buf);
    sta::LibertyCell* libertyCell = db_network_->libertyCell(masterCell);
    sta::LibertyPort *input, *output;
    libertyCell->bufferPorts(input, output);
    output->capacitanceLimit(sta::MinMax::max(), maxCap, maxCapExist);
    sta::LibertyLibrary* lib = libertyCell->libertyLibrary();
    if (!maxCapExist) {
      lib->defaultMaxCapacitance(maxCap, maxCapExist);
    }
    if (!maxCapExist) {
      logger_->error(
          CTS, 111, "No max capacitance found for cell {}.", master_name);
    }
    if (maxCap >= maxBuffCap) {
      maxBuffCap = maxCap;
      charBuf_ = buf;
      bufMasterName = master_name;
    }
    // collect slews and caps from NLDM table axis from all buffers in list
    collectSlewsLoadsFromTableAxis(
        libertyCell, input, output, axisSlews, axisLoads);
  }

  if (bufMasterName.empty()) {
    logger_->error(
        CTS,
        113,
        "Characterization buffer is not defined.\n"
        "    Check that -buf_list has supported buffers from platform.");
  } else {
    logger_->info(CTS, 49, "Characterization buffer is {}.", bufMasterName);
  }

  odb::dbMaster* sinkMaster
      = db_->findMaster(options_->getSinkBuffer().c_str());

  for (odb::dbMTerm* masterTerminal : charBuf_->getMTerms()) {
    if (masterTerminal->getIoType() == odb::dbIoType::INPUT
        && (masterTerminal->getSigType() == odb::dbSigType::SIGNAL
            || masterTerminal->getSigType() == odb::dbSigType::CLOCK)) {
      charBufIn_ = masterTerminal;
    } else if (masterTerminal->getIoType() == odb::dbIoType::OUTPUT
               && masterTerminal->getSigType() == odb::dbSigType::SIGNAL) {
      charBufOut_ = masterTerminal;
    }
  }

  if (!charBufIn_) {
    logger_->error(
        CTS, 534, "Could not find buffer input port for {}.", bufMasterName);
  }

  if (!charBufOut_) {
    logger_->error(
        CTS, 541, "Could not find buffer output port for {}.", bufMasterName);
  }

  // Defines the different wirelengths to test and the characterization unit.
  const unsigned wirelengthIterations = options_->getCharWirelengthIterations();
  unsigned maxWirelength = (charBuf_->getHeight() * 10)
                           * wirelengthIterations;  // Hard-coded limit
  if (options_->getWireSegmentUnit() == 0) {
    const unsigned charaunit = charBuf_->getHeight() * 10;
    options_->setWireSegmentUnit(charaunit);
  } else {
    // Updates the units to DBU.
    const unsigned segmentDistance = options_->getWireSegmentUnit();
    options_->setWireSegmentUnit(segmentDistance * dbUnitsPerMicron);
  }

  // Required to make sure that the fake entry for minLengthSinkRegion
  // exists (see HTreeBuilder::run())
  if (options_->isFakeLutEntriesEnabled()) {
    maxWirelength = std::max(maxWirelength, 2 * options_->getWireSegmentUnit());
  }

  for (unsigned wirelengthInter = options_->getWireSegmentUnit();
       (wirelengthInter <= maxWirelength)
       && (wirelengthInter
           <= wirelengthIterations * options_->getWireSegmentUnit());
       wirelengthInter += options_->getWireSegmentUnit()) {
    wirelengthsToTest_.push_back(wirelengthInter);
  }

  if (wirelengthsToTest_.empty()) {
    logger_->error(
        CTS,
        75,
        "Error generating the wirelengths to test.\n"
        "    Check the -wire_unit parameter or the technology files.");
  }

  setLengthUnit(charBuf_->getHeight() * 10 / 2);

  // Gets the max slew and max cap if they weren't added as parameters.
  float maxSlew = 0.0;
  float maxCap = 0.0;
  if (options_->getMaxCharSlew() == 0 || options_->getMaxCharCap() == 0) {
    sta::Cell* masterCell = db_network_->dbToSta(charBuf_);
    sta::Cell* sinkCell = db_network_->dbToSta(sinkMaster);
    sta::LibertyCell* libertyCell = db_network_->libertyCell(masterCell);
    sta::LibertyCell* libertySinkCell = db_network_->libertyCell(sinkCell);
    bool maxSlewExist = false;
    bool maxCapExist = false;

    if (!libertyCell) {
      logger_->error(CTS, 96, "No Liberty cell found for {}.", bufMasterName);
    } else {
      sta::LibertyPort *input, *output;
      libertyCell->bufferPorts(input, output);
      sta::LibertyLibrary* lib = libertyCell->libertyLibrary();

      output->slewLimit(sta::MinMax::max(), maxSlew, maxSlewExist);
      if (!maxSlewExist) {
        input->slewLimit(sta::MinMax::max(), maxSlew, maxSlewExist);
      }
      if (!maxSlewExist) {
        lib->defaultMaxSlew(maxSlew, maxSlewExist);
      }
      if (!maxSlewExist) {
        logger_->error(
            CTS, 107, "No max slew found for cell {}.", bufMasterName);
      }

      output->capacitanceLimit(sta::MinMax::max(), maxCap, maxCapExist);
      if (!maxCapExist) {
        lib->defaultMaxCapacitance(maxCap, maxCapExist);
      }
      if (!maxCapExist) {
        logger_->error(
            CTS, 108, "No max capacitance found for cell {}.", bufMasterName);
      }
      options_->setMaxCharSlew(maxSlew);
      options_->setMaxCharCap(maxCap);
    }
    if (!libertySinkCell) {
      logger_->error(
          CTS, 76, "No Liberty cell found for {}.", options_->getSinkBuffer());
    } else {
      sta::LibertyPort *input, *output;
      libertySinkCell->bufferPorts(input, output);
      options_->setSinkBufferInputCap(input->capacitance());
    }

  } else {
    maxSlew = options_->getMaxCharSlew();
    maxCap = options_->getMaxCharCap();
  }

  if (!axisSlews.empty()) {
    axisSlews.push_back(maxSlew);
    sortAndUniquify(axisSlews, "slews");
  }
  if (!axisLoads.empty()) {
    axisLoads.push_back(maxCap);
    sortAndUniquify(axisLoads, "loads");
  }

  const unsigned slewSteps = options_->getSlewSteps();
  const unsigned loadSteps = options_->getCapSteps();

  charSlewStepSize_ = maxSlew / slewSteps;
  charCapStepSize_ = maxCap / loadSteps;

  if (axisLoads.empty() && axisSlews.empty()) {
    // Create different slews and loads to test in brute force way
    for (int step = 1; step <= slewSteps; ++step) {
      slewsToTest_.push_back(step * charSlewStepSize_);
    }
    for (int step = 1; step <= loadSteps; ++step) {
      loadsToTest_.push_back(step * charCapStepSize_);
    }
  } else {
    reduceOrExpand(axisSlews, slewSteps);
    slewsToTest_ = std::move(axisSlews);
    reduceOrExpand(axisLoads, loadSteps);
    loadsToTest_ = std::move(axisLoads);
  }

  if (loadsToTest_.empty() || slewsToTest_.empty()) {
    logger_->error(
        CTS,
        78,
        "Error generating the wirelengths to test.\n"
        "    Check the parameters -max_cap/-max_slew/-cap_inter/-slew_inter\n"
        "          or the technology files.");
  }
}

sta::ArcDelay TechChar::computeBufferDelay(const std::string& driver,
                                           const std::string& load,
                                           double load_cap)
{
  sta::ArcDelay max_rise_delay = 0;

  odb::dbMaster* driverMaster = db_->findMaster(driver.c_str());
  sta::Cell* driverMasterCell = db_network_->dbToSta(driverMaster);
  sta::LibertyCell* libertyDriverCell
      = db_network_->libertyCell(driverMasterCell);
  sta::LibertyPort *input, *output;
  libertyDriverCell->bufferPorts(input, output);

  odb::dbMaster* loadMaster = db_->findMaster(load.c_str());
  sta::Cell* loadMasterCell = db_network_->dbToSta(loadMaster);
  sta::LibertyCell* libertyLoadCell = db_network_->libertyCell(loadMasterCell);
  sta::LibertyPort *inputLoad, *outputLoad;
  libertyLoadCell->bufferPorts(inputLoad, outputLoad);

  load_cap += inputLoad->capacitance(sta::RiseFall::rise(), sta::MinMax::max());
  for (sta::Scene* corner : openSta_->scenes()) {
    const sta::Pvt* pvt
        = openSta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());

    for (sta::TimingArcSet* arc_set :
         libertyDriverCell->sceneCell(corner, sta::MinMax::max())
             ->timingArcSets(input, output)) {
      for (sta::TimingArc* arc : arc_set->arcs()) {
        sta::GateTimingModel* model
            = dynamic_cast<sta::GateTimingModel*>(arc->model());
        const sta::RiseFall* in_rf = arc->fromEdge()->asRiseFall();
        const sta::RiseFall* out_rf = arc->toEdge()->asRiseFall();
        // Only look at rise-rise arcs
        if (model != nullptr && in_rf == sta::RiseFall::rise()
            && out_rf == sta::RiseFall::rise()) {
          float arc_delay, arc_slew;
          model->gateDelay(pvt, 0.0, load_cap, arc_delay, arc_slew);
          // Cycle the arc_slew through the gate delay calculator once more
          model->gateDelay(pvt, arc_slew, load_cap, arc_delay, arc_slew);
          // and once more
          model->gateDelay(pvt, arc_slew, load_cap, arc_delay, arc_slew);

          if (delayGreater(arc_delay, max_rise_delay, openSta_)) {
            max_rise_delay = arc_delay;
          }
        }
      }
    }
  }

  return max_rise_delay;
}

sta::ArcDelay TechChar::computeBufferDelay(
    const std::string& driver,
    const std::vector<odb::dbITerm*>& loads,
    double load_cap)
{
  sta::ArcDelay max_rise_delay = 0;

  odb::dbMaster* driverMaster = db_->findMaster(driver.c_str());
  sta::Cell* driverMasterCell = db_network_->dbToSta(driverMaster);
  sta::LibertyCell* libertyDriverCell
      = db_network_->libertyCell(driverMasterCell);
  if (!libertyDriverCell) {
    return 0.0;
  }
  sta::LibertyPort *input, *output;
  libertyDriverCell->bufferPorts(input, output);

  for (odb::dbITerm* load : loads) {
    odb::dbMTerm* loadMasterTerm = load->getMTerm();
    if (!loadMasterTerm) {
      continue;
    }
    sta::Port* loadPin = db_network_->dbToSta(loadMasterTerm);
    sta::LibertyPort* loadLibertyPort = db_network_->libertyPort(loadPin);
    if (!loadLibertyPort) {
      continue;
    }
    load_cap += loadLibertyPort->capacitance(sta::RiseFall::rise(),
                                             sta::MinMax::max());
  }

  for (sta::Scene* corner : openSta_->scenes()) {
    const sta::Pvt* pvt
        = openSta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());

    for (sta::TimingArcSet* arc_set :
         libertyDriverCell->sceneCell(corner, sta::MinMax::max())
             ->timingArcSets(input, output)) {
      for (sta::TimingArc* arc : arc_set->arcs()) {
        sta::GateTimingModel* model
            = dynamic_cast<sta::GateTimingModel*>(arc->model());
        const sta::RiseFall* in_rf = arc->fromEdge()->asRiseFall();
        const sta::RiseFall* out_rf = arc->toEdge()->asRiseFall();
        // Only look at rise-rise arcs
        if (model != nullptr && in_rf == sta::RiseFall::rise()
            && out_rf == sta::RiseFall::rise()) {
          float arc_delay, arc_slew;
          model->gateDelay(pvt, 0.0, load_cap, arc_delay, arc_slew);
          // Cycle the arc_slew through the gate delay calculator once more
          model->gateDelay(pvt, arc_slew, load_cap, arc_delay, arc_slew);
          // and once more
          model->gateDelay(pvt, arc_slew, load_cap, arc_delay, arc_slew);

          if (delayGreater(arc_delay, max_rise_delay, openSta_)) {
            max_rise_delay = arc_delay;
          }
        }
      }
    }
  }

  return max_rise_delay;
}

bool TechChar::isClkDlyCell(const std::string& cellName)
{
  return (!cellName.empty() && (cellName.find("clkdly") != std::string::npos));
}

static bool containsIgnoreCase(const std::string& str,
                               const std::string& substr)
{
  auto it = std::ranges::search(str, substr, [](char a, char b) {
    return std::tolower(static_cast<unsigned char>(a))
           == std::tolower(static_cast<unsigned char>(b));
  });
  return !it.empty();  // Check if subrange is non-empty
}

void TechChar::createDelayBufList()
{
  // Find porper delay buffers
  std::vector<std::string> properDlyBuffers;
  if (options_->isBufferListInferred()) {
    const char* lib_name
        = options_->isCtsLibrarySet() ? options_->getCtsLibrary() : nullptr;
    std::vector<std::string> footprintClkDly;
    std::vector<std::string> nameClkDly;
    std::unique_ptr<sta::LibertyLibraryIterator> lib_iter(
        db_network_->libertyLibraryIterator());
    while (lib_iter->hasNext()) {
      sta::LibertyLibrary* lib = lib_iter->next();
      // Filter by library name if provided.
      if (lib_name != nullptr && strcmp(lib->name().c_str(), lib_name) != 0) {
        continue;
      }

      for (sta::LibertyCell* buffer : *lib->buffers()) {
        if (buffer->dontUse() || (resizer_ && resizer_->dontUse(buffer))
            || buffer->alwaysOn() || buffer->isIsolationCell()
            || buffer->isLevelShifter()) {
          continue;
        }
        const std::string footprint = buffer->footprint();
        if (isClkDlyCell(footprint)) {
          footprintClkDly.push_back(std::string(buffer->name()));
        }

        if (containsIgnoreCase(buffer->name(), "CLKDLY")
            || containsIgnoreCase(buffer->name(), "CLKDEL")) {
          nameClkDly.push_back(std::string(buffer->name()));
        }
      }
    }

    if (!footprintClkDly.empty()) {
      properDlyBuffers = std::move(footprintClkDly);
      debugPrint(
          logger_, CTS, "insertion delay", 1, "Using footprint for clkdly");
    } else if (!nameClkDly.empty()) {
      properDlyBuffers = std::move(nameClkDly);
      debugPrint(logger_, CTS, "insertion delay", 1, "Using name for clkdly");
    }
  }

  // Trim clk buffers and add to delay list
  std::vector<std::string> delay_buffers;
  float prevDrvrRes = -1;
  float prevInternalDelay = -1;
  std::vector<std::string> buffersDrvRes = options_->getBufferList();
  // Sort buffers in ascending order of max cap limit
  std::ranges::sort(
      buffersDrvRes, [this](const std::string& buf1, const std::string& buf2) {
        return (this->getDrvrResistance(buf1) < this->getDrvrResistance(buf2));
      });

  for (const std::string& buffer : buffersDrvRes) {
    float drvrRes = getDrvrResistance(buffer);
    float intrinsicDelay = getinternalDelay(buffer);

    if (prevDrvrRes == -1) {
      prevDrvrRes = drvrRes;
      prevInternalDelay = intrinsicDelay;
      delay_buffers.push_back(buffer);
    } else if (drvrRes && ((drvrRes - prevDrvrRes) / drvrRes > 0.1)) {
      delay_buffers.push_back(buffer);
      prevDrvrRes = drvrRes;
      prevInternalDelay = intrinsicDelay;
    } else if (intrinsicDelay > prevInternalDelay) {
      delay_buffers.pop_back();
      delay_buffers.push_back(buffer);
      prevDrvrRes = drvrRes;
      prevInternalDelay = intrinsicDelay;
    }
  }

  std::set<std::string> seen(delay_buffers.begin(), delay_buffers.end());
  for (const auto& buf : properDlyBuffers) {
    if (seen.insert(buf).second) {
      delay_buffers.push_back(buf);
    }
  }
  debugPrint(logger_, CTS, "insertion delay", 1, "Delay buffer list = [");
  for (const std::string& buf : delay_buffers) {
    debugPrint(logger_, CTS, "insertion delay", 1, "  {}", buf);
  }
  debugPrint(logger_, CTS, "insertion delay", 1, "]");

  options_->setDlyBufferList(delay_buffers);
}

void TechChar::finalizeRootSinkBuffers()
{
  // Sink info is not available yet, so defer adjustment till later
  logger_->info(CTS, 50, "Root buffer is {}.", options_->getRootBuffer());
  logger_->info(CTS, 51, "Sink buffer is {}.", options_->getSinkBuffer());
  if (options_->isSinkBufferMaxCapDerateSet()) {
    logger_->info(CTS,
                  53,
                  "Max cap limit derate of {:0.3f} was used to infer root or "
                  "sink buffers.",
                  options_->getSinkBufferMaxCapDerate());
  }
}

void TechChar::trimSortBufferList(std::vector<std::string>& buffers)
{
  // Do some sanity checks
  for (const std::string& buffer : buffers) {
    odb::dbMaster* testBuf = db_->findMaster(buffer.c_str());
    if (testBuf == nullptr) {
      logger_->error(
          CTS, 74, "No physical master cell found for buffer {}.", buffer);
    }
    auto* libertyCell = db_network_->findLibertyCell(buffer.c_str());
    if (libertyCell == nullptr) {
      logger_->error(CTS, 106, "No liberty cell found for buffer {}.", buffer);
    }
  }

  // Trim buffer list only if this was inferred
  if (options_->isBufferListInferred()) {
    // trim buffer list to keep only buffers needed between sink and root
    std::string sinkBuf = options_->getSinkBuffer();
    std::string rootBuf = options_->getRootBuffer();
    float sinkCap = getMaxCapLimit(sinkBuf);
    float rootCap = getMaxCapLimit(rootBuf);
    auto [lowCap, highCap] = std::minmax(rootCap, sinkCap);

    std::vector<std::string>::iterator it = buffers.begin();
    while (it != buffers.end()) {
      std::string buf = *it;
      float cap = getMaxCapLimit(buf);
      if (cap < lowCap || cap > highCap) {
        it = buffers.erase(it);
        // clang-format off
        debugPrint(logger_, CTS, "buffering", 1, "  removing {} outside of low/high max cap", buf);
        // clang-format on
      } else {
        ++it;
      }
    }
  }

  // Sort buffers in ascending order of max cap limit
  std::ranges::sort(
      buffers, [this](const std::string& buf1, const std::string& buf2) {
        return (this->getMaxCapLimit(buf1) < this->getMaxCapLimit(buf2));
      });

  // remove close max cap values within 10% of prev neighbor
  if (options_->isBufferListInferred()) {
    std::vector<std::string>::iterator it = buffers.begin();
    float prev = getMaxCapLimit(*it);
    ++it;
    while (it != buffers.end()) {
      std::string buf = *it;
      float curr = getMaxCapLimit(buf);
      if (std::abs(prev - curr) / curr < 0.1) {
        it = buffers.erase(it);
        // clang-format off
        debugPrint(logger_, CTS, "buffering", 1, "  removing {} within 10% of prev neighbor's max cap", buf);
        // clang-format on
      } else {
        ++it;
        prev = curr;
      }
    }
  }

  logger_->info(CTS, 52, "The following clock buffers will be used for CTS:");
  for (const std::string& bufName : buffers) {
    logger_->report("                    {}", bufName);
    masterNames_.emplace_back(bufName);
  }
}

float TechChar::getMaxCapLimit(const std::string& buf)
{
  odb::dbMaster* master = db_->findMaster(buf.c_str());
  sta::Cell* masterCell = db_network_->dbToSta(master);
  sta::LibertyCell* libCell = db_network_->libertyCell(masterCell);
  sta::LibertyPort *in, *out;
  libCell->bufferPorts(in, out);
  float maxCap = 0.0;
  bool maxCapExists = false;
  out->capacitanceLimit(sta::MinMax::max(), maxCap, maxCapExists);
  return maxCap;
}

float TechChar::getDrvrResistance(const std::string& buf)
{
  odb::dbMaster* master = db_->findMaster(buf.c_str());
  if (!master) {
    return 0.0f;
  }
  sta::Cell* masterCell = db_network_->dbToSta(master);
  if (!masterCell) {
    return 0.0f;
  }
  sta::LibertyCell* libCell = db_network_->libertyCell(masterCell);
  if (!libCell) {
    return 0.0f;
  }
  sta::LibertyPort *in, *out;
  libCell->bufferPorts(in, out);
  return out ? out->driveResistance() : 0.0f;
}

float TechChar::getinternalDelay(const std::string& buf)
{
  odb::dbMaster* master = db_->findMaster(buf.c_str());
  if (!master) {
    return 0.0f;
  }
  sta::Cell* masterCell = db_network_->dbToSta(master);
  if (!masterCell) {
    return 0.0f;
  }
  sta::LibertyCell* libCell = db_network_->libertyCell(masterCell);
  if (!libCell) {
    return 0.0f;
  }
  sta::LibertyPort *in, *out;
  libCell->bufferPorts(in, out);
  return out ? sta::delayAsFloat(out->intrinsicDelay(openSta_)) : 0.0f;
}

void TechChar::collectSlewsLoadsFromTableAxis(sta::LibertyCell* libCell,
                                              sta::LibertyPort* input,
                                              sta::LibertyPort* output,
                                              std::vector<float>& axisSlews,
                                              std::vector<float>& axisLoads)
{
  sta::TimingArcSetSeq timingArcSets = libCell->timingArcSets(input, output);
  sta::TimingArcSeq arcs;

  for (sta::TimingArcSet* arcSet : timingArcSets) {
    arcs = arcSet->arcs();
    // one arcSet is enough
    break;
  }
  for (const sta::TimingArc* arc : arcs) {
    sta::TimingModel* model = arc->model();
    const sta::GateTableModel* gateModel
        = dynamic_cast<sta::GateTableModel*>(model);
    if (gateModel) {
      const sta::TableModel* delayModel = gateModel->delayModel();
      const sta::FloatSeq* slews = nullptr;
      const sta::FloatSeq* loads = nullptr;
      const sta::TableAxis* axis1 = delayModel->axis1();
      if (axis1) {
        if (axis1->variable() == sta::TableAxisVariable::input_net_transition) {
          slews = &axis1->values();
        } else if (axis1->variable()
                   == sta::TableAxisVariable::total_output_net_capacitance) {
          loads = &axis1->values();
        }
      }
      const sta::TableAxis* axis2 = delayModel->axis2();
      if (axis2) {
        if (axis2->variable() == sta::TableAxisVariable::input_net_transition) {
          slews = &axis2->values();
        } else if (axis2->variable()
                   == sta::TableAxisVariable::total_output_net_capacitance) {
          loads = &axis2->values();
        }
      }
      if (slews) {
        for (const float slew : *slews) {
          axisSlews.push_back(slew);
        }
      }
      if (loads) {
        for (const float load : *loads) {
          axisLoads.push_back(load);
        }
      }
    }
  }

  if (logger_->debugCheck(utl::CTS, "tech char", 2)) {
    logger_->report("axis slews at {}", libCell->name());
    for (float slew : axisSlews) {
      logger_->report("{:0.3e} ", slew);
    }
    logger_->report("axis loads at {}", libCell->name());
    for (float load : axisLoads) {
      logger_->report("{:0.3e} ", load);
    }
  }
}

void TechChar::sortAndUniquify(std::vector<float>& values,
                               const std::string& name)
{
  utl::sort_and_unique(values);

  // remove close values within 1% of prev neighbor
  std::vector<float>::iterator iter = values.begin();
  float prev = *iter;
  ++iter;
  while (iter != values.end()) {
    float curr = *iter;
    if (std::abs(prev - curr) / curr < 0.01) {
      iter = values.erase(iter);
    } else {
      ++iter;
      prev = curr;
    }
  }

  if (logger_->debugCheck(utl::CTS, "tech char", 2)) {
    logger_->report("sorted {} axis", name);
    for (float val : values) {
      logger_->report("{:0.3e} ", val);
    }
  }
}

// Reduce or expand values vector per specified limit.
// Reduce vector by removing entries with smallest diff with neighbor.
// Expand vector by adding entries near largest diff neighbor.
void TechChar::reduceOrExpand(std::vector<float>& values, unsigned limit)
{
  if (values.size() > limit) {
    // reduce
    do {
      std::vector<float>::iterator curr = smallestDiffIter(values);
      values.erase(curr);
    } while (values.size() != limit);
  } else if (values.size() < limit) {
    // expand
    do {
      std::vector<float>::iterator curr = largestDiffIter(values);
      auto next = curr + 1;
      float newVal = (*curr + *next) / 2.0;
      values.insert(next, newVal);
    } while (values.size() != limit);
  }

  if (logger_->debugCheck(utl::CTS, "tech char", 2)) {
    logger_->report("final slew/load values");
    for (float val : values) {
      logger_->report("{:0.3e} ", val);
    }
  }
}

std::vector<float>::iterator TechChar::smallestDiffIter(
    std::vector<float>& values)
{
  float minDiff = std::numeric_limits<float>::max();
  std::vector<float>::iterator smallestIter = values.begin();
  std::vector<float>::iterator iter = values.begin();
  float prev = *iter;
  ++iter;
  while (iter != values.end()) {
    float curr = *iter;
    float diff = std::abs(curr - prev);
    if (diff < minDiff) {
      minDiff = diff;
      smallestIter = iter;
    }
    ++iter;
    prev = curr;
  }
  return smallestIter;
}

std::vector<float>::iterator TechChar::largestDiffIter(
    std::vector<float>& values)
{
  float maxDiff = std::numeric_limits<float>::min();
  std::vector<float>::iterator largestIter = values.begin();
  std::vector<float>::iterator iter = values.begin();
  float prev = *iter;
  ++iter;
  while (iter != values.end()) {
    float curr = *iter;
    float diff = std::abs(curr - prev);
    if (diff > maxDiff) {
      maxDiff = diff;
      largestIter = iter - 1;
    }
    ++iter;
    prev = curr;
  }
  return largestIter;
}

std::vector<TechChar::SolutionData> TechChar::createPatterns(
    unsigned setupWirelength)
{
  // Sets the number of nodes (wirelength/characterization unit) that a buffer
  // can be placed and...
  //...the number of topologies (combinations of buffers, considering only 1
  // drive) that can exist.

  const unsigned numberOfNodes
      = setupWirelength / options_->getWireSegmentUnit();
  const unsigned numberOfTopologies = 1 << numberOfNodes;
  std::vector<SolutionData> topologiesVector;
  odb::dbNet* net = nullptr;
  // clang-format off
  debugPrint(logger_, CTS, "tech char", 1, "*createPatterns for #nodes = {}"
             " #topologies = {}", numberOfNodes, numberOfTopologies);
  // clang-format on
  // For each possible topology...
  for (unsigned solutionCounterInt = 0; solutionCounterInt < numberOfTopologies;
       solutionCounterInt++) {
    debugPrint(
        logger_, CTS, "tech char", 1, "**topology {}", solutionCounterInt + 1);
    std::stringstream tmp;
    tmp << "***IN ";
    // Creates a bitset that represents the buffer locations.
    const std::bitset<5> solutionCounter(solutionCounterInt);
    int wireCounter = 0;
    SolutionData topology;
    // Creates the starting net.
    const std::string netName = fmt::format("net_{}_{}_{}",
                                            setupWirelength,
                                            solutionCounter.to_string(),
                                            wireCounter);
    net = odb::dbNet::create(charBlock_, netName.c_str());
    odb::dbWire::create(net);
    net->setSigType(odb::dbSigType::SIGNAL);
    // Creates the input port.
    const std::string inPortName
        = fmt::format("in_{}{}", setupWirelength, solutionCounter.to_string());
    odb::dbBTerm* inPort = odb::dbBTerm::create(
        net, inPortName.c_str());  // sig type is signal by default
    inPort->setIoType(odb::dbIoType::INPUT);
    odb::dbBPin* inPortPin = odb::dbBPin::create(inPort);
    // Updates the topology with the new port.
    topology.inPort = inPortPin;
    // Iterating through possible buffers...
    unsigned nodesWithoutBuf = 0;
    bool isPureWire = true;
    for (unsigned nodeIndex = 0; nodeIndex < numberOfNodes; nodeIndex++) {
      if (solutionCounter[nodeIndex] == 0) {
        // Not a buffer, only a wire segment.
        nodesWithoutBuf++;
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 2, "***wire at node : {}",
                   nodeIndex, solutionCounterInt);
        // clang-format on
      } else {
        // Buffer, need to create the instance and a new net.
        nodesWithoutBuf++;
        for (int i = 0; i < nodesWithoutBuf - 1; i++) {
          tmp << "-- ";
        }
        tmp << "-> ";
        // Creates a new buffer instance.
        const std::string bufName = fmt::format("buf_{}_{}_{}",
                                                setupWirelength,
                                                solutionCounter.to_string(),
                                                wireCounter);
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 2, "***buffer {} at node : {}"
                  , bufName, nodeIndex, solutionCounterInt);
        // clang-format on
        odb::dbInst* bufInstance
            = odb::dbInst::create(charBlock_, charBuf_, bufName.c_str());
        odb::dbITerm* bufInstanceInPin = bufInstance->getITerm(charBufIn_);
        odb::dbITerm* bufInstanceOutPin = bufInstance->getITerm(charBufOut_);
        bufInstanceInPin->connect(net);
        // Updates the topology with the old net and number of nodes that
        // didn't have buffers until now.
        topology.netVector.push_back(net);
        topology.nodesWithoutBufVector.push_back(nodesWithoutBuf);
        // Creates a new net.
        wireCounter++;
        const std::string netName = fmt::format("net_{}_{}_{}",
                                                setupWirelength,
                                                solutionCounter.to_string(),
                                                wireCounter);
        net = odb::dbNet::create(charBlock_, netName.c_str());
        odb::dbWire::create(net);
        bufInstanceOutPin->connect(net);
        net->setSigType(odb::dbSigType::SIGNAL);
        // Updates the topology wih the new instance and the current topology
        // (as a vector of strings).
        topology.instVector.push_back(bufInstance);
        topology.topologyDescriptor.push_back(
            std::to_string(nodesWithoutBuf * options_->getWireSegmentUnit()));
        topology.topologyDescriptor.push_back(charBuf_->getName());
        nodesWithoutBuf = 0;
        isPureWire = false;
      }
    }
    // Finishing up the topology with the output port.
    const std::string outPortName
        = fmt::format("out_{}{}", setupWirelength, solutionCounter.to_string());
    odb::dbBTerm* outPort = odb::dbBTerm::create(
        net, outPortName.c_str());  // sig type is signal by default
    outPort->setIoType(odb::dbIoType::OUTPUT);
    odb::dbBPin* outPortPin = odb::dbBPin::create(outPort);
    // Updates the topology with the output port, old new, possible instances
    // and other attributes.
    for (int i = 0; i < nodesWithoutBuf; i++) {
      tmp << "-- ";
    }
    tmp << "OUT";
    debugPrint(logger_, CTS, "tech char", 1, tmp.str());
    topology.outPort = outPortPin;
    topology.isPureWire = isPureWire;
    topology.netVector.push_back(net);
    topology.nodesWithoutBufVector.push_back(nodesWithoutBuf);
    if (nodesWithoutBuf != 0) {
      topology.topologyDescriptor.push_back(
          std::to_string(nodesWithoutBuf * options_->getWireSegmentUnit()));
    }
    // Go to the next topology.
    topologiesVector.push_back(topology);
  }
  return topologiesVector;
}

void TechChar::createStaInstance()
{
  // Creates a new OpenSTA instance that is used only for the
  // characterization. Creates the new instance based on the charcterization
  // block.
  openStaChar_ = openSta_->makeBlockSta(charBlock_);

  // Create the same scenes in the same order, this will make liberty indices
  // line up and allow sharing the library between the two dbSta instances
  sta::StringSeq scene_names;
  for (auto scene : openSta_->scenes()) {
    scene_names.push_back(scene->name().c_str());
  }
  openStaChar_->makeScenes(scene_names);

  // Gets the corner and other analysis attributes from the new instance.
  charCorner_ = openStaChar_->cmdScene();
}

void TechChar::setParasitics(
    const std::vector<TechChar::SolutionData>& topologiesVector,
    unsigned setupWirelength)
{
  // For each topology...
  for (const SolutionData& solution : topologiesVector) {
    // For each net in the topolgy -> set the parasitics.
    for (unsigned netIndex = 0; netIndex < solution.netVector.size();
         ++netIndex) {
      // Gets the ITerms (instance pins) and BTerms (other high-level pins)
      // from the current net.
      odb::dbNet* net = solution.netVector[netIndex];
      const unsigned nodesWithoutBuf = solution.nodesWithoutBufVector[netIndex];
      odb::dbBTerm* inBTerm = solution.inPort->getBTerm();
      odb::dbBTerm* outBTerm = solution.outPort->getBTerm();
      odb::dbSet<odb::dbBTerm> netBTerms = net->getBTerms();
      odb::dbSet<odb::dbITerm> netITerms = net->getITerms();
      sta::Pin* firstPin = nullptr;
      sta::Pin* lastPin = nullptr;
      // Gets the sta::Pin from the beginning and end of the net.
      if (netBTerms.size() > 1) {  // Parasitics for a purewire segment.
                                   // First and last pin are already available.
        firstPin = db_network_->dbToSta(inBTerm);
        lastPin = db_network_->dbToSta(outBTerm);
      } else if (netBTerms.size()
                 == 1) {  // Parasitics for the end/start of a net.
                          // One Port and one instance pin.
        odb::dbBTerm* netBTerm = net->get1stBTerm();
        odb::dbITerm* netITerm = net->get1stITerm();
        if (netBTerm == inBTerm) {
          firstPin = db_network_->dbToSta(netBTerm);
          lastPin = db_network_->dbToSta(netITerm);
        } else {
          firstPin = db_network_->dbToSta(netITerm);
          lastPin = db_network_->dbToSta(netBTerm);
        }
      } else {  // Parasitics for a net that is between two buffers. Need to
                // iterate over the net ITerms.
        for (odb::dbITerm* iterm : netITerms) {
          if (iterm != nullptr) {
            if (iterm->getIoType() == odb::dbIoType::INPUT) {
              lastPin = db_network_->dbToSta(iterm);
            }

            if (iterm->getIoType() == odb::dbIoType::OUTPUT) {
              firstPin = db_network_->dbToSta(iterm);
            }

            if (firstPin != nullptr && lastPin != nullptr) {
              break;
            }
          }
        }
      }
      // Sets the Pi and Elmore information.
      const unsigned charUnit = options_->getWireSegmentUnit();
      const double wire_cap = nodesWithoutBuf * charUnit * capPerDBU_;
      const double wire_res = nodesWithoutBuf * charUnit * resPerDBU_;
      openStaChar_->makePiElmore(firstPin,
                                 sta::RiseFall::rise(),
                                 sta::MinMaxAll::all(),
                                 wire_cap / 2,
                                 wire_res,
                                 wire_cap / 2);
      openStaChar_->setElmore(firstPin,
                              lastPin,
                              sta::RiseFall::rise(),
                              sta::MinMaxAll::all(),
                              wire_res * wire_cap);
    }
  }
}

TechChar::ResultData TechChar::computeTopologyResults(
    const TechChar::SolutionData& solution,
    sta::Vertex* outPinVert,
    float load,
    float inSlew,
    unsigned setupWirelength)
{
  ResultData results;
  results.wirelength = setupWirelength;
  results.topology = solution.topologyDescriptor;
  results.isPureWire = solution.isPureWire;
  results.load = load;
  results.inSlew = inSlew;
  // Computations for power, requires the PowerResults class from OpenSTA.
  float totalPower = 0;
  if (!solution.isPureWire) {
    // If it isn't a pure wire solution, get the sum of the total power of
    // each buffer.
    for (odb::dbInst* bufferInst : solution.instVector) {
      sta::Instance* bufferInstSta = db_network_->dbToSta(bufferInst);
      sta::PowerResult instResults
          = openStaChar_->power(bufferInstSta, charCorner_);
      totalPower = totalPower + instResults.total();
    }
  }
  results.totalPower = totalPower;
  // Computations for input capacitance.
  float incap = 0;
  if (solution.isPureWire) {
    // For pure-wire, sum of the current load with the capacitance of the net.
    incap = load + (setupWirelength * capPerDBU_);
  } else {
    // For buffered solutions, add the cap of the input of the first buffer
    // with the capacitance of the left-most net.
    float length = std::stod(solution.topologyDescriptor[0]);
    sta::LibertyCell* firstInstLiberty = db_network_->libertyCell(
        db_network_->dbToSta(solution.instVector[0]));
    sta::LibertyPort* firstPinLiberty
        = firstInstLiberty->findLibertyPort(charBufIn_->getName().c_str());
    float firstPinCap = firstPinLiberty->capacitance();
    incap = firstPinCap + length * capPerDBU_;
  }
  const float totalcap
      = std::round(incap / charCapStepSize_) * charCapStepSize_;
  results.totalcap = totalcap;
  // Computations for delay.
  sta::SceneSeq charCorner1({charCorner_});
  const float pinArrival = openStaChar_->arrival(
      outPinVert, sta::RiseFallBoth::fall(), charCorner1, sta::MinMax::max());
  results.pinArrival = pinArrival;
  // Computations for output slew. Avg of rise and fall slew.
  const float pinRise = openStaChar_->slew(
      outPinVert, sta::RiseFallBoth::rise(), charCorner1, sta::MinMax::max());
  const float pinFall = openStaChar_->slew(
      outPinVert, sta::RiseFallBoth::fall(), charCorner1, sta::MinMax::max());
  const float pinSlew = std::round((pinRise + pinFall) / 2 / charSlewStepSize_)
                        * charSlewStepSize_;
  results.pinSlew = pinSlew;

  return results;
}

void TechChar::updateBufferTopologiesOld(TechChar::SolutionData& solution)
{
  unsigned index = 0;
  // Change the buffer topology by increasing the size of the buffers.
  // After testing all the sizes for the current buffer, increment the size of
  // the next one (works like a carry mechanism). Ex for 4 different buffers:
  // 103-> 110 -> 111 -> 112 -> 113 -> 120 ...
  bool done = false;

  // Get the first (the smallest) lib cell and the last (the largest) one.
  // These are purely static and need to be pulled out of the loop.
  std::vector<std::string>::iterator firstMasterItr = masterNames_.begin();
  odb::dbMaster* firstMaster = db_->findMaster((*firstMasterItr).c_str());
  std::vector<std::string>::iterator lastMasterItr = masterNames_.end();
  --lastMasterItr;
  odb::dbMaster* lastMaster = db_->findMaster((*lastMasterItr).c_str());

  while (!done) {
    // Gets the iterator to the beggining of the masterNames_ set.
    std::vector<std::string>::iterator masterItr = std::ranges::find(
        masterNames_, solution.instVector[index]->getMaster()->getName());
    if (masterItr == lastMasterItr) {
      // If the iterator can't increment past the final iterator...
      // change the current buf master to the first lib cell and try to go to
      // next instance.
      odb::dbInst* inst = solution.instVector[index];
      inst->swapMaster(firstMaster);
      // clang-format off
      debugPrint(logger_, CTS, "tech char", 1, "updateBufferTopologies swap "
                 "from {} to {}, index:{}",
                 lastMaster->getName(), firstMaster->getName(), index);
      // clang-format on
      unsigned topologyCounter = 0;
      for (unsigned topologyIndex = 0;
           topologyIndex < solution.topologyDescriptor.size();
           topologyIndex++) {
        // Iterates through the topologyDescriptor to set the new information
        //(string representing the current buffer)
        std::string topologyS = solution.topologyDescriptor[topologyIndex];
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 1, "  topo:{} topoIdx:{}",
                   topologyS, topologyIndex);
        // clang-format on
        if (!(std::ranges::find(masterNames_, topologyS)
              == masterNames_.end())) {
          if (topologyCounter == index) {
            solution.topologyDescriptor[topologyIndex] = *firstMasterItr;
            // clang-format off
            debugPrint(logger_, CTS, "tech char", 1, "  soln topo descript at {} "
                       "set to {}", topologyIndex, *firstMasterItr);
            // clang-format on
            break;
          }
          topologyCounter++;
        }
      }
      index++;
    } else {
      // Increment the iterator and change the current buffer to the new size.
      masterItr++;
      const std::string masterString = *masterItr;
      odb::dbMaster* newBufMaster = db_->findMaster(masterString.c_str());
      odb::dbInst* inst = solution.instVector[index];
      inst->swapMaster(newBufMaster);
      // clang-format off
      --masterItr;
      debugPrint(logger_, CTS, "tech char", 1, "updateBufferTopologies swap "
                 "from {} to {}, index:{}",
                 *(masterItr), newBufMaster->getName(), index);
      masterItr++;
      // clang-format on
      unsigned topologyCounter = 0;
      for (unsigned topologyIndex = 0;
           topologyIndex < solution.topologyDescriptor.size();
           topologyIndex++) {
        const std::string topologyS
            = solution.topologyDescriptor[topologyIndex];
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 1, "  topo:{} topoIdx:{}",
                   topologyS, topologyIndex);
        // clang-format on
        if (!(std::ranges::find(masterNames_, topologyS)
              == masterNames_.end())) {
          if (topologyCounter == index) {
            solution.topologyDescriptor[topologyIndex] = masterString;
            // clang-format off
            debugPrint(logger_, CTS, "tech char", 1, "  soln topo descript at "
                       "{} set to {}", topologyIndex, masterString);
            // clang-format on
            break;
          }
          topologyCounter++;
        }
      }
      done = true;
    }
    if (index >= solution.instVector.size()) {
      // If the next instance doesn't exist, all the topologies were tested ->
      // exit the function.
      done = true;
    }
  }
}

// Change the buffer topology by upsizing the buffers.
// After testing all the sizes for the current buffer, increment the size of
// the next one (works like a carry mechanism). For example, for 2 different
// buffers: 33 -> 00 -> 10 -> 20 -> 30 -> 01 -> 11 -> 21 -> 31 -> 02 -> 12 -> 22
// -> 32 -> 03 -> 13 -> 23 -> 33.
// Avoid high drive strength buffer driving low drive strength buffer.
void TechChar::updateBufferTopologies(TechChar::SolutionData& solution)
{
  // Config refers to buffer topology config
  // For two back-to-back buffers, it's a vector of two numbers, one for
  // each lib cell. If a buf list has 4 lib cells, first is 0, last is 3.
  std::vector<size_t> currConfig = getCurrConfig(solution);
  std::vector<size_t> nextConfig = getNextConfig(currConfig);
  for (unsigned nodeIndex = 0; nodeIndex < solution.instVector.size();
       ++nodeIndex) {
    odb::dbMaster* oldMaster = solution.instVector[nodeIndex]->getMaster();
    odb::dbMaster* newMaster = getMasterFromConfig(nextConfig, nodeIndex);
    if (newMaster != oldMaster) {
      odb::dbInst* inst = solution.instVector[nodeIndex];
      inst->swapMaster(newMaster);
      // clang-format off
      debugPrint(logger_, CTS, "tech char", 1, "***updateBufferTopologies swap "
                 "from {} to {}, index:{}", oldMaster->getName(),
                 newMaster->getName(), nodeIndex);
      // clang-format on
      swapTopologyBuffer(solution, nodeIndex, newMaster->getName());
    }
  }
}

std::vector<size_t> TechChar::getCurrConfig(const SolutionData& solution)
{
  if (solution.isPureWire) {
    debugPrint(logger_, CTS, "tech char", 1, "**currConfig is a pure wire");
    return {};
  }
  std::vector<size_t> config;
  for (auto inst : solution.instVector) {
    size_t masterID = cellNameToID(inst->getMaster()->getName());
    config.emplace_back(masterID);
  }

  if (logger_->debugCheck(CTS, "tech char", 1)) {
    std::stringstream tmp;
    tmp << "**currConfig: ";
    for (unsigned i : config) {
      tmp << i << " ";
    }
    debugPrint(logger_, CTS, "tech char", 1, tmp.str());
  }
  return config;
}

size_t TechChar::cellNameToID(const std::string& masterName)
{
  std::vector<std::string>::iterator masterIter
      = std::ranges::find(masterNames_, masterName);
  return std::distance(masterNames_.begin(), masterIter);
}

// Find a buffer config that is monotonic from current buffer config.
std::vector<size_t> TechChar::getNextConfig(
    const std::vector<size_t>& currConfig)
{
  size_t currNumber = 0;
  size_t numBuffers = masterNames_.size();
  for (size_t i = 0; i < currConfig.size(); ++i) {
    currNumber += currConfig[i] * std::pow(numBuffers, i);
  }

  std::vector<size_t> nextConfig;
  do {
    nextConfig.clear();
    currNumber++;
    size_t nextNumber = currNumber;
    for (size_t i = 0; i < currConfig.size(); ++i) {
      size_t digit = nextNumber % numBuffers;
      nextConfig.emplace_back(digit);
      nextNumber /= numBuffers;
    }
  } while (!isTopologyMonotonic(nextConfig));

  if (logger_->debugCheck(CTS, "tech char", 1)) {
    std::stringstream tmp;
    tmp << "**nextConfig: ";
    for (unsigned i : nextConfig) {
      tmp << i << " ";
    }
    debugPrint(logger_, CTS, "tech char", 1, tmp.str());
  }

  return nextConfig;
}

odb::dbMaster* TechChar::getMasterFromConfig(std::vector<size_t> nextConfig,
                                             unsigned nodeIndex)
{
  for (size_t i = 0; i < masterNames_.size(); ++i) {
    if (nextConfig[nodeIndex] == i) {
      const std::string masterString = masterNames_[i];
      odb::dbMaster* newMaster = db_->findMaster(masterString.c_str());
      return newMaster;
    }
  }

  return nullptr;
}

void TechChar::swapTopologyBuffer(SolutionData& solution,
                                  unsigned nodeIndex,
                                  const std::string& newMasterName)
{
  unsigned topologyCounter = 0;
  for (unsigned topologyIndex = 0;
       topologyIndex < solution.topologyDescriptor.size();
       topologyIndex++) {
    const std::string topologyS = solution.topologyDescriptor[topologyIndex];
    // clang-format off
    debugPrint(logger_, CTS, "tech char", 1, "***topo:{} topoIdx:{}",
               topologyS, topologyIndex);
    // clang-format on
    if (!(std::ranges::find(masterNames_, topologyS) == masterNames_.end())) {
      if (topologyCounter == nodeIndex) {
        solution.topologyDescriptor[topologyIndex] = newMasterName;
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 1, "***soln topo descript at "
                   "{} set to {}", topologyIndex, newMasterName);
        // clang-format on
        break;
      }
      topologyCounter++;
    }
  }
}

std::vector<TechChar::ResultData> TechChar::characterizationPostProcess()
{
  // Post-process of the characterization results.
  std::vector<ResultData> selectedSolutions;
  // Select only a subset of the total results. If, for a combination of input
  // cap, wirelength, load and output slew, more than 3 results exists ->
  // select only 3 of them.
  for (auto& keyResults : solutionMap_) {
    std::vector<ResultData> resultVector = keyResults.second;
    for (const ResultData& selectedResults : resultVector) {
      selectedSolutions.push_back(selectedResults);
    }
  }

  // Creates variables to set the max and min values. These are normalized.
  unsigned minResultWirelength = std::numeric_limits<unsigned>::max();
  unsigned maxResultWirelength = 0;
  unsigned minResultCapacitance = std::numeric_limits<unsigned>::max();
  unsigned maxResultCapacitance = 0;
  unsigned minResultSlew = std::numeric_limits<unsigned>::max();
  unsigned maxResultSlew = 0;

  std::vector<ResultData> convertedSolutions;
  for (ResultData solution : selectedSolutions) {
    if (solution.pinSlew <= options_->getMaxCharSlew()) {
      ResultData convertedResult;
      // Processing and normalizing of output slew.
      convertedResult.pinSlew = normalizeCharResults(
          solution.pinSlew, charSlewStepSize_, &minResultSlew, &maxResultSlew);
      // Processing and normalizing of input slew.
      convertedResult.inSlew = normalizeCharResults(
          solution.inSlew, charSlewStepSize_, &minResultSlew, &maxResultSlew);
      // Processing and normalizing of input cap.
      convertedResult.totalcap = normalizeCharResults(solution.totalcap,
                                                      charCapStepSize_,
                                                      &minResultCapacitance,
                                                      &maxResultCapacitance);
      // Processing and normalizing of load.
      convertedResult.load = normalizeCharResults(solution.load,
                                                  charCapStepSize_,
                                                  &minResultCapacitance,
                                                  &maxResultCapacitance);
      // Processing and normalizing of the wirelength.
      convertedResult.wirelength
          = normalizeCharResults(solution.wirelength,
                                 options_->getWireSegmentUnit(),
                                 &minResultWirelength,
                                 &maxResultWirelength);
      // Processing and normalizing of delay.
      convertedResult.pinArrival
          = std::ceil(solution.pinArrival / (charSlewStepSize_ / 5));
      // Add missing information.
      convertedResult.totalPower = solution.totalPower;
      convertedResult.isPureWire = solution.isPureWire;
      std::vector<std::string> topologyResult;
      for (int topologyIndex = 0; topologyIndex < solution.topology.size();
           topologyIndex++) {
        std::string topologyS = solution.topology[topologyIndex];
        // Normalizes the strings that represents the topology too.
        if (std::ranges::find(masterNames_, topologyS) == masterNames_.end()) {
          // Is a number (i.e. a wire segment).
          topologyResult.push_back(
              std::to_string(std::stod(topologyS) / solution.wirelength));
        } else {
          topologyResult.push_back(topologyS);
        }
      }
      convertedResult.topology = std::move(topologyResult);
      // Send the results to a vector. This will be used to create the
      // wiresegments for CTS.
      convertedSolutions.push_back(convertedResult);
    }
  }

  // Sets the min and max values and returns the result vector.
  minSlew_ = minResultSlew;
  maxSlew_ = maxResultSlew;
  minCapacitance_ = minResultCapacitance;
  maxCapacitance_ = maxResultCapacitance;
  minSegmentLength_ = minResultWirelength;
  maxSegmentLength_ = maxResultWirelength;
  return convertedSolutions;
}

unsigned TechChar::normalizeCharResults(float value,
                                        float iter,
                                        unsigned* min,
                                        unsigned* max)
{
  unsigned normVal = std::ceil(value / iter);
  if (normVal == 0) {
    normVal = 1;
  }
  *min = std::min(*min, normVal);
  *max = std::max(*max, normVal);
  return normVal;
}

std::string TechChar::computeCacheKeyHex() const
{
  Sha256 sha;
  sha.update(kTechCharCacheMagic, sizeof(kTechCharCacheMagic));

  sha.updateVal(static_cast<uint32_t>(options_->getWireSegmentUnit()));
  sha.updateVal(static_cast<uint32_t>(lengthUnit_));
  sha.updateDouble(resPerDBU_);
  sha.updateDouble(capPerDBU_);
  sha.updateFloat(charSlewStepSize_);
  sha.updateFloat(charCapStepSize_);
  sha.updateDouble(options_->getMaxCharSlew());

  sha.updateVal(static_cast<uint64_t>(wirelengthsToTest_.size()));
  for (float wl : wirelengthsToTest_) {
    sha.updateFloat(wl);
  }
  sha.updateVal(static_cast<uint64_t>(loadsToTest_.size()));
  for (float load : loadsToTest_) {
    sha.updateFloat(load);
  }
  sha.updateVal(static_cast<uint64_t>(slewsToTest_.size()));
  for (float slew : slewsToTest_) {
    sha.updateFloat(slew);
  }

  if (const sta::Units* units = openSta_->units()) {
    sha.updateFloat(units->timeUnit()->scale());
    sha.updateFloat(units->capacitanceUnit()->scale());
    sha.updateFloat(units->resistanceUnit()->scale());
    sha.updateFloat(units->powerUnit()->scale());
  }

  sta::Scene* cmd_scene = openSta_->cmdScene();
  sha.updateStr(cmd_scene ? cmd_scene->name() : std::string());
  sha.updateVal(static_cast<uint64_t>(openSta_->scenes().size()));
  for (const sta::Scene* sc : openSta_->scenes()) {
    sha.updateStr(sc->name());
  }

  if (openSta_->cmdMode() && openSta_->cmdMode()->sdc()) {
    const sta::OperatingConditions* op_cond
        = openSta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    if (op_cond != nullptr) {
      sha.updateVal(uint8_t{1});
      sha.updateFloat(op_cond->process());
      sha.updateFloat(op_cond->voltage());
      sha.updateFloat(op_cond->temperature());
    } else {
      sha.updateVal(uint8_t{0});
    }
  }

  sha.updateStr(charBuf_ ? charBuf_->getName() : std::string());
  sha.updateStr(charBufIn_ ? charBufIn_->getName() : std::string());
  sha.updateStr(charBufOut_ ? charBufOut_->getName() : std::string());

  sha.updateVal(static_cast<uint64_t>(masterNames_.size()));
  for (const std::string& master_name : masterNames_) {
    sha.updateStr(master_name);
    odb::dbMaster* master = db_->findMaster(master_name.c_str());
    if (master == nullptr) {
      sha.updateVal(uint8_t{0});
      continue;
    }
    sha.updateVal(uint8_t{1});
    sha.updateVal(static_cast<uint32_t>(master->getWidth()));
    sha.updateVal(static_cast<uint32_t>(master->getHeight()));

    sta::Cell* master_cell = db_network_->dbToSta(master);
    sta::LibertyCell* lib_cell = db_network_->libertyCell(master_cell);
    if (lib_cell == nullptr) {
      sha.updateVal(uint8_t{0});
      continue;
    }
    if (cmd_scene != nullptr) {
      if (sta::LibertyCell* scene_cell
          = lib_cell->sceneCell(cmd_scene, sta::MinMax::max())) {
        lib_cell = scene_cell;
      }
    }
    sha.updateVal(uint8_t{1});
    sha.updateStr(lib_cell->libertyLibrary()->name());
    sha.updateStr(lib_cell->name());

    float leakage = 0.0f;
    bool leakage_exists = false;
    lib_cell->leakagePower(leakage, leakage_exists);
    sha.updateVal(static_cast<uint8_t>(leakage_exists ? 1 : 0));
    if (leakage_exists) {
      sha.updateFloat(leakage);
    }

    sta::LibertyPort* in_port = nullptr;
    sta::LibertyPort* out_port = nullptr;
    lib_cell->bufferPorts(in_port, out_port);
    if (in_port != nullptr && out_port != nullptr) {
      sha.updateVal(uint8_t{1});
      sha.updateStr(in_port->name());
      sha.updateStr(out_port->name());
      sha.updateFloat(in_port->capacitance());
      sha.updateFloat(
          in_port->capacitance(sta::RiseFall::rise(), sta::MinMax::max()));
      sha.updateFloat(
          in_port->capacitance(sta::RiseFall::fall(), sta::MinMax::max()));
      sha.updateFloat(out_port->driveResistance());

      const sta::TimingArcSetSeq arc_sets
          = lib_cell->timingArcSets(in_port, out_port);
      sha.updateVal(static_cast<uint64_t>(arc_sets.size()));
      for (const sta::TimingArcSet* arc_set : arc_sets) {
        const sta::TimingArcSeq& arcs = arc_set->arcs();
        sha.updateVal(static_cast<uint64_t>(arcs.size()));
        for (const sta::TimingArc* arc : arcs) {
          sha.updateVal(static_cast<int32_t>(arc->fromEdge()->index()));
          sha.updateVal(static_cast<int32_t>(arc->toEdge()->index()));
          if (const auto* gate_model
              = dynamic_cast<const sta::GateTableModel*>(arc->model())) {
            sha.updateVal(uint8_t{1});
            hashTableModel(sha, gate_model->delayModel());
            hashTableModel(sha, gate_model->slewModel());
          } else {
            sha.updateVal(uint8_t{0});
          }
        }
      }
    } else {
      sha.updateVal(uint8_t{0});
    }

    const sta::InternalPowerSeq& int_powers = lib_cell->internalPowers();
    sha.updateVal(static_cast<uint64_t>(int_powers.size()));
    for (const sta::InternalPower& pwr : int_powers) {
      sha.updateStr(pwr.port() ? pwr.port()->name() : std::string());
      sha.updateStr(pwr.relatedPort() ? pwr.relatedPort()->name()
                                      : std::string());
      hashTableModel(sha, pwr.model(sta::RiseFall::rise()).model());
      hashTableModel(sha, pwr.model(sta::RiseFall::fall()).model());
    }
  }

  return Sha256::toHex(sha.digest());
}

std::string TechChar::resolveCacheFilePath(const std::string& key_hex) const
{
  std::filesystem::path cache_dir;
  if (const char* env_dir = std::getenv("OPENROAD_CTS_TECHCHAR_CACHE_DIR")) {
    const std::string dir_str(env_dir);
    if (dir_str.empty() || dir_str == "0" || dir_str == "off"
        || dir_str == "OFF" || dir_str == "none" || dir_str == "NONE"
        || dir_str == "false" || dir_str == "FALSE") {
      return {};
    }
    cache_dir = dir_str;
  } else if (const char* test_tmpdir = std::getenv("TEST_TMPDIR")) {
    if (test_tmpdir[0] != '\0') {
      cache_dir = std::filesystem::path(test_tmpdir) / "cts_techchar";
    }
  } else if (const char* xdg = std::getenv("XDG_CACHE_HOME")) {
    if (xdg[0] != '\0') {
      cache_dir = std::filesystem::path(xdg) / "openroad" / "cts_techchar";
    }
  } else if (const char* home = std::getenv("HOME")) {
    if (home[0] != '\0') {
      cache_dir = std::filesystem::path(home) / ".cache" / "openroad"
                  / "cts_techchar";
    }
  }
  if (cache_dir.empty()) {
    return {};
  }
  return (cache_dir / ("techchar_" + key_hex + ".bin")).string();
}

bool TechChar::loadFromDiskCache(const std::string& cache_path,
                                 const std::string& key_hex)
{
  std::ifstream ifs(cache_path, std::ios::binary | std::ios::ate);
  if (!ifs.is_open()) {
    return false;
  }
  const std::streamsize file_size = ifs.tellg();
  if (file_size
      < static_cast<std::streamsize>(sizeof(kTechCharCacheMagic) + 64 + 32)) {
    return false;
  }
  ifs.seekg(0, std::ios::beg);
  std::vector<uint8_t> buf(static_cast<size_t>(file_size));
  if (!ifs.read(reinterpret_cast<char*>(buf.data()), file_size)) {
    return false;
  }

  // Verify trailing SHA-256 over the entire payload.
  const size_t payload_size = buf.size() - 32;
  Sha256 sha;
  sha.update(buf.data(), payload_size);
  const auto computed_digest = sha.digest();
  if (std::memcmp(computed_digest.data(), buf.data() + payload_size, 32) != 0) {
    return false;
  }

  const uint8_t* cur = buf.data();
  const uint8_t* end = buf.data() + payload_size;

  if (std::memcmp(cur, kTechCharCacheMagic, sizeof(kTechCharCacheMagic)) != 0) {
    return false;
  }
  cur += sizeof(kTechCharCacheMagic);

  if (static_cast<size_t>(end - cur) < 64
      || std::memcmp(cur, key_hex.data(), 64) != 0) {
    return false;
  }
  cur += 64;

  uint32_t length_unit = 0;
  uint32_t length_unit_ratio = 0;
  uint32_t min_seg_len = 0;
  uint32_t max_seg_len = 0;
  uint32_t min_cap = 0;
  uint32_t max_cap = 0;
  uint32_t min_slew = 0;
  uint32_t max_slew = 0;
  uint32_t actual_min_cap = 0;
  uint32_t num_segments = 0;

  if (!readPod(cur, end, length_unit) || !readPod(cur, end, length_unit_ratio)
      || !readPod(cur, end, min_seg_len) || !readPod(cur, end, max_seg_len)
      || !readPod(cur, end, min_cap) || !readPod(cur, end, max_cap)
      || !readPod(cur, end, min_slew) || !readPod(cur, end, max_slew)
      || !readPod(cur, end, actual_min_cap)
      || !readPod(cur, end, num_segments)) {
    return false;
  }

  wireSegments_.clear();
  keyToWireSegments_.clear();

  for (uint32_t s = 0; s < num_segments; ++s) {
    uint8_t length = 0;
    uint8_t load = 0;
    uint8_t out_slew = 0;
    uint8_t in_cap = 0;
    uint8_t in_slew = 0;
    double power = 0.0;
    uint32_t delay = 0;
    int32_t wl2_first = 0;
    int32_t last_wl = 0;
    uint32_t num_bufs = 0;

    if (!readPod(cur, end, length) || !readPod(cur, end, load)
        || !readPod(cur, end, out_slew) || !readPod(cur, end, in_cap)
        || !readPod(cur, end, in_slew) || !readPod(cur, end, power)
        || !readPod(cur, end, delay) || !readPod(cur, end, wl2_first)
        || !readPod(cur, end, last_wl) || !readPod(cur, end, num_bufs)) {
      wireSegments_.clear();
      keyToWireSegments_.clear();
      return false;
    }

    WireSegment& seg = createWireSegment(
        length, load, out_slew, power, delay, in_cap, in_slew);
    seg.setWl2FirstBuffer(wl2_first);
    seg.setLastWl(last_wl);

    for (uint32_t b = 0; b < num_bufs; ++b) {
      double loc = 0.0;
      uint32_t master_idx = 0;
      if (!readPod(cur, end, loc) || !readPod(cur, end, master_idx)
          || master_idx >= masterNames_.size()) {
        wireSegments_.clear();
        keyToWireSegments_.clear();
        return false;
      }
      seg.addBuffer(loc);
      seg.addBufferMaster(masterNames_[master_idx]);
    }
  }

  if (cur != end) {
    wireSegments_.clear();
    keyToWireSegments_.clear();
    return false;
  }

  lengthUnit_ = length_unit;
  lengthUnitRatio_ = length_unit_ratio;
  minSegmentLength_ = min_seg_len;
  maxSegmentLength_ = max_seg_len;
  minCapacitance_ = min_cap;
  maxCapacitance_ = max_cap;
  minSlew_ = min_slew;
  maxSlew_ = max_slew;
  actualMinInputCap_ = actual_min_cap;

  reportCharacterizationBounds();
  checkCharacterizationBounds();
  return true;
}

void TechChar::saveToDiskCache(const std::string& cache_path,
                               const std::string& key_hex) const
{
  std::error_code ec;
  const std::filesystem::path target_path(cache_path);
  std::filesystem::create_directories(target_path.parent_path(), ec);
  if (ec) {
    return;
  }

  std::unordered_map<std::string, uint32_t> name_to_idx;
  name_to_idx.reserve(masterNames_.size());
  for (uint32_t i = 0; i < static_cast<uint32_t>(masterNames_.size()); ++i) {
    name_to_idx[masterNames_[i]] = i;
  }

  std::vector<uint8_t> payload;
  payload.reserve(128 + wireSegments_.size() * 64);
  writeBytes(payload, kTechCharCacheMagic, sizeof(kTechCharCacheMagic));
  writeBytes(payload, key_hex.data(), 64);
  writePod(payload, static_cast<uint32_t>(lengthUnit_));
  writePod(payload, static_cast<uint32_t>(lengthUnitRatio_));
  writePod(payload, static_cast<uint32_t>(minSegmentLength_));
  writePod(payload, static_cast<uint32_t>(maxSegmentLength_));
  writePod(payload, static_cast<uint32_t>(minCapacitance_));
  writePod(payload, static_cast<uint32_t>(maxCapacitance_));
  writePod(payload, static_cast<uint32_t>(minSlew_));
  writePod(payload, static_cast<uint32_t>(maxSlew_));
  writePod(payload, static_cast<uint32_t>(actualMinInputCap_));
  writePod(payload, static_cast<uint32_t>(wireSegments_.size()));

  for (const WireSegment& seg : wireSegments_) {
    writePod(payload, seg.getLength());
    writePod(payload, seg.getLoad());
    writePod(payload, seg.getOutputSlew());
    writePod(payload, seg.getInputCap());
    writePod(payload, seg.getInputSlew());
    writePod(payload, seg.getPower());
    writePod(payload, static_cast<uint32_t>(seg.getDelay()));
    writePod(payload, static_cast<int32_t>(seg.getWl2FirstBuffer()));
    writePod(payload, static_cast<int32_t>(seg.getLastWl()));
    const uint32_t num_bufs = seg.getNumBuffers();
    writePod(payload, num_bufs);
    for (uint32_t b = 0; b < num_bufs; ++b) {
      writePod(payload, seg.getBufferLocation(b));
      auto it = name_to_idx.find(seg.getBufferMaster(b));
      if (it == name_to_idx.end()) {
        return;
      }
      writePod(payload, it->second);
    }
  }

  Sha256 sha;
  sha.update(payload.data(), payload.size());
  const auto digest = sha.digest();
  writeBytes(payload, digest.data(), digest.size());

  static std::atomic<uint64_t> tmp_seq{0};
  const std::filesystem::path tmp_path(
      cache_path + ".tmp." + std::to_string(getpid()) + "."
      + std::to_string(tmp_seq.fetch_add(1, std::memory_order_relaxed)));

  {
    std::ofstream ofs(tmp_path, std::ios::binary | std::ios::trunc);
    if (!ofs.is_open()) {
      return;
    }
    ofs.write(reinterpret_cast<const char*>(payload.data()),
              static_cast<std::streamsize>(payload.size()));
    if (!ofs.good()) {
      ofs.close();
      std::filesystem::remove(tmp_path, ec);
      return;
    }
  }
  std::filesystem::rename(tmp_path, target_path, ec);
  if (ec) {
    std::filesystem::remove(tmp_path, ec);
  }
}

void TechChar::create()
{
  //
  // Note that none of the techchar uses anything hierarchical.
  // Techchar builds intermediate structures of (liberty) gates in a separate
  // block Rather than register them as concrete we simply turn off hierarchy
  // here so that the default (flat) dbNetwork apis are used
  // during characterization. This pattern is likely to repeat
  // whenever a "scratchpad" dbBlock and sta are created for characterizing
  // structures.
  //
  const bool is_hierarchical = db_network_->hasHierarchy();
  if (is_hierarchical) {
    db_network_->disableHierarchy();
  }
  // Setup of the attributes required to run the characterization.
  initCharacterization();

  // Check content-hashed disk cache before running scratch STA sweeps.
  const std::string cache_key = computeCacheKeyHex();
  const std::string cache_path = resolveCacheFilePath(cache_key);
  if (!cache_path.empty() && loadFromDiskCache(cache_path, cache_key)) {
    debugPrint(logger_,
               CTS,
               "tech char",
               1,
               "Loaded TechChar LUT from cache: {}",
               cache_path);
    if (logger_->debugCheck(CTS, "characterization", 3)) {
      printCharacterization();
      printSolution();
    }
    if (is_hierarchical) {
      db_network_->setHierarchy();
    }
    return;
  }

  // Create scratch characterization block only on cache miss.
  odb::dbBlock* block = db_->getChip()->getBlock();
  const char* characterizationBlockName = "CharacterizationBlock";
  if (auto char_block = block->findChild(characterizationBlockName)) {
    odb::dbBlock::destroy(char_block);
  }
  charBlock_ = odb::dbBlock::create(block, characterizationBlockName);

  // Pre-resolve buffer dbMasters and input pin capacitances once to avoid
  // repeated string lookups and Liberty queries in the hot sweep loop.
  std::vector<odb::dbMaster*> masterPtrs(masterNames_.size(), nullptr);
  std::vector<float> masterInPinCaps(masterNames_.size(), 0.0f);
  for (size_t m = 0; m < masterNames_.size(); ++m) {
    masterPtrs[m] = db_->findMaster(masterNames_[m].c_str());
    sta::LibertyCell* lib_cell
        = db_network_->libertyCell(db_network_->dbToSta(masterPtrs[m]));
    sta::LibertyPort* in_port
        = lib_cell->findLibertyPort(charBufIn_->getName().c_str());
    masterInPinCaps[m] = in_port->capacitance();
  }

  // Cache monotonic buffer configuration lists by number of buffers in chain.
  std::vector<std::vector<std::vector<size_t>>> monotonicConfigsByDepth(6);
  for (size_t depth = 1; depth < monotonicConfigsByDepth.size(); ++depth) {
    generateMonotonicConfigs(
        masterNames_.size(), depth, monotonicConfigsByDepth[depth]);
  }

  int64_t topologiesCreated = 0;
  for (unsigned setupWirelength : wirelengthsToTest_) {
    // Creates the topologies for the current wirelength.
    debugPrint(
        logger_, CTS, "tech char", 1, "Wirelength = {}", setupWirelength);
    std::vector<SolutionData> topologiesVector
        = createPatterns(setupWirelength);
    // Creates an OpenSTA instance.
    createStaInstance();
    // Setup of the parasitics for each net.
    setParasitics(topologiesVector, setupWirelength);
    // For each topology...
    sta::Graph* graph = openStaChar_->ensureGraph();
    const sta::SceneSeq charCorner1({charCorner_});
    int topoIndex = 0;
    for (SolutionData& solution : topologiesVector) {
      // clang-format off
      debugPrint(logger_, CTS, "tech char", 1, "*genrate combinations for "
                 "topology: {} of {}", topoIndex + 1, topologiesVector.size());
      // clang-format on
      topoIndex++;
      odb::dbBTerm* inBTerm = solution.inPort->getBTerm();
      odb::dbBTerm* outBTerm = solution.outPort->getBTerm();
      odb::dbNet* lastNet = solution.netVector.back();
      sta::Pin* inPin = db_network_->dbToSta(inBTerm);
      sta::Pin* outPin = db_network_->dbToSta(outBTerm);
      sta::Vertex* outPinVert = graph->pinLoadVertex(outPin);
      sta::Vertex* inPinVert = graph->pinDrvrVertex(inPin);

      sta::Pin* firstPinLastNet = nullptr;
      if (lastNet->getBTerms().size() > 1) {
        firstPinLastNet = inPin;
      } else {
        odb::dbITerm* netITerm = lastNet->get1stITerm();
        firstPinLastNet = db_network_->dbToSta(netITerm);
      }

      float c1 = 0.0f;
      float c2 = 0.0f;
      float r1 = 0.0f;
      bool piExists = false;
      openStaChar_->findPiElmore(firstPinLastNet,
                                 sta::RiseFall::rise(),
                                 sta::MinMax::max(),
                                 c2,
                                 r1,
                                 c1,
                                 piExists);

      const size_t num_bufs = solution.instVector.size();
      if (logger_->debugCheck(CTS, "tech char", 1)) {
        // clang-format off
        debugPrint(logger_, CTS, "tech char", 1, "*# bufs = {}; "
                   "# nodes with buf = {}",
                   masterNames_.size(), num_bufs);
        // clang-format on
        getBufferingCombo(masterNames_.size(), num_bufs);
      }
      // Pre-map each buffer instance index to its index in topologyDescriptor
      // and pre-extract sta::Instance* pointers once per topology.
      std::vector<sta::Instance*> instStaVec(num_bufs, nullptr);
      std::vector<size_t> bufTopoIdx(num_bufs, 0);
      if (!solution.isPureWire) {
        for (size_t b = 0; b < num_bufs; ++b) {
          instStaVec[b] = db_network_->dbToSta(solution.instVector[b]);
          // Topology descriptor alternates wire, buffer, wire, buffer, ...
          bufTopoIdx[b] = 2 * b + 1;
        }
      }

      const float first_wire_len
          = solution.isPureWire
                ? static_cast<float>(setupWirelength)
                : static_cast<float>(solution.nodesWithoutBufVector[0]
                                     * options_->getWireSegmentUnit());
      const float first_wire_cap = first_wire_len * capPerDBU_;

      std::vector<std::vector<size_t>> local_configs;
      const std::vector<std::vector<size_t>>* configs = nullptr;
      size_t num_combos = 1;
      if (!solution.isPureWire) {
        if (num_bufs < monotonicConfigsByDepth.size()) {
          configs = &monotonicConfigsByDepth[num_bufs];
        } else {
          generateMonotonicConfigs(
              masterNames_.size(), num_bufs, local_configs);
          configs = &local_configs;
        }
        num_combos = configs->size();
        if (num_combos == 0) {
          continue;
        }
      }

      for (size_t combo_idx = 0; combo_idx < num_combos; ++combo_idx) {
        // Apply buffer masters for this monotonic combination.
        float first_pin_cap = 0.0f;
        if (!solution.isPureWire) {
          const auto& cfg = (*configs)[combo_idx];
          for (size_t b = 0; b < num_bufs; ++b) {
            odb::dbMaster* new_master = masterPtrs[cfg[b]];
            if (solution.instVector[b]->getMaster() != new_master) {
              solution.instVector[b]->swapMaster(new_master);
              solution.topologyDescriptor[bufTopoIdx[b]] = masterNames_[cfg[b]];
            }
          }
          first_pin_cap = masterInPinCaps[cfg[0]];
        }

        // Swapping slews (outer) and loads (inner) preserves the exact entry
        // order within each solutionMap_[CharKey] bucket (since load is part
        // of CharKey), while allowing incremental updateTiming(false) and
        // upstream buffer power (buf[0..B-2]) to be reused across all loads.
        for (float inputslew : slewsToTest_) {
          openStaChar_->setAnnotatedSlew(inPinVert,
                                         charCorner_,
                                         sta::MinMaxAll::all(),
                                         sta::RiseFallBoth::riseFall(),
                                         inputslew);
          bool upstream_power_ready = false;
          float upstream_power = 0.0f;

          for (float load : loadsToTest_) {
            openStaChar_->makePiElmore(firstPinLastNet,
                                       sta::RiseFall::rise(),
                                       sta::MinMaxAll::all(),
                                       c2,
                                       r1,
                                       c1 + load);
            openStaChar_->setElmore(firstPinLastNet,
                                    outPin,
                                    sta::RiseFall::rise(),
                                    sta::MinMaxAll::all(),
                                    r1 * (c1 + c2 + load));

            openStaChar_->updateTiming(false);

            ResultData results;
            results.wirelength = setupWirelength;
            results.topology = solution.topologyDescriptor;
            results.isPureWire = solution.isPureWire;
            results.load = load;
            results.inSlew = inputslew;

            float totalPower = 0.0f;
            if (!solution.isPureWire) {
              if (!upstream_power_ready) {
                for (size_t b = 0; b + 1 < num_bufs; ++b) {
                  sta::PowerResult instResults
                      = openStaChar_->power(instStaVec[b], charCorner_);
                  upstream_power = upstream_power + instResults.total();
                }
                upstream_power_ready = true;
              }
              sta::PowerResult lastResults
                  = openStaChar_->power(instStaVec[num_bufs - 1], charCorner_);
              totalPower = upstream_power + lastResults.total();
            }
            results.totalPower = totalPower;

            const float incap = solution.isPureWire
                                    ? (load + first_wire_cap)
                                    : (first_pin_cap + first_wire_cap);
            results.totalcap
                = std::round(incap / charCapStepSize_) * charCapStepSize_;

            results.pinArrival
                = openStaChar_->arrival(outPinVert,
                                        sta::RiseFallBoth::fall(),
                                        charCorner1,
                                        sta::MinMax::max());
            const float pinRise = openStaChar_->slew(outPinVert,
                                                     sta::RiseFallBoth::rise(),
                                                     charCorner1,
                                                     sta::MinMax::max());
            const float pinFall = openStaChar_->slew(outPinVert,
                                                     sta::RiseFallBoth::fall(),
                                                     charCorner1,
                                                     sta::MinMax::max());
            results.pinSlew
                = std::round((pinRise + pinFall) / 2 / charSlewStepSize_)
                  * charSlewStepSize_;

            CharKey solutionKey;
            solutionKey.wirelength = results.wirelength;
            solutionKey.pinSlew = results.pinSlew;
            solutionKey.load = results.load;
            solutionKey.totalcap = results.totalcap;
            solutionMap_[solutionKey].push_back(std::move(results));

            topologiesCreated++;
            if (logger_->debugCheck(utl::CTS, "tech char", 1)
                && topologiesCreated % 50000 == 0) {
              debugPrint(logger_,
                         CTS,
                         "tech char",
                         1,
                         "Number of created patterns = {}.",
                         topologiesCreated);
            }
          }
        }
      }
    }
    openStaChar_.reset(nullptr);
  }
  if (logger_->debugCheck(utl::CTS, "tech char", 1)) {
    logger_->info(
        CTS, 39, "Number of created patterns = {}.", topologiesCreated);
  }
  // Post-processing of the results.
  const std::vector<ResultData> convertedSolutions
      = characterizationPostProcess();
  compileLut(convertedSolutions);
  if (!cache_path.empty()) {
    saveToDiskCache(cache_path, cache_key);
  }
  if (logger_->debugCheck(CTS, "characterization", 3)) {
    printCharacterization();
    printSolution();
  }
  odb::dbBlock::destroy(charBlock_);
  charBlock_ = nullptr;
  if (is_hierarchical) {
    db_network_->setHierarchy();
  }
}

// Compute possible buffering solution combinations given #buffers and
// #nodes.  This is much less than #buffers ^ #nodes because we assume
// buffers drive buffers of equal or higher drive strength. If #buffers is 4 and
// #nodes is 4, total combinations is only 35 instead of 4^4=256.  Here is an
// example with 4 buffers and 2 nodes.
//
// node0 node1
// ------------
// 0 0 monotonic
// 1 0
// 2 0
// 3 0
// 0 1 monotonic
// 1 1 monotonic
// 2 1
// 3 1
// 0 2 monotonic
// 1 2 monotonic
// 2 2 monotonic
// 3 2
// 0 3 monotonic
// 1 3 monotonic
// 2 3 monotonic
// 3 3 monotonic
unsigned TechChar::getBufferingCombo(size_t numBuffers, size_t numNodes)
{
  // check if this has been computed already
  std::pair iPair(numBuffers, numNodes);
  auto iter = bufferingComboTable_.find(iPair);
  if (iter != bufferingComboTable_.end()) {
    debugPrint(logger_,
               CTS,
               "tech char",
               1,
               "**Monotonic entries are already hashed: {}",
               iter->second);
    return iter->second;
  }

  unsigned totalRows = std::pow(numBuffers, numNodes);
  std::vector<std::vector<size_t>> matrix(totalRows,
                                          std::vector<size_t>(numNodes));

  for (size_t row = 0; row < totalRows; ++row) {
    size_t currentRow = row;
    for (size_t col = 0; col < numNodes; ++col) {
      matrix[row][col] = currentRow % numBuffers;
      currentRow /= numBuffers;
    }
  }

  unsigned numMonotonic = 0;
  for (const auto& row : matrix) {
    std::stringstream tmp;
    tmp << "**";
    for (size_t val : row) {
      if (logger_->debugCheck(CTS, "tech char", 1)) {
        tmp << val << " ";
      }
    }
    if (isTopologyMonotonic(row)) {
      if (logger_->debugCheck(CTS, "tech char", 1)) {
        tmp << "monotonic";
      }
      numMonotonic++;
    }
    debugPrint(logger_, CTS, "tech char", 1, tmp.str());
  }
  debugPrint(
      logger_, CTS, "tech char", 1, "**Monotonic entries: {}", numMonotonic);
  // insert new result into hash table
  bufferingComboTable_[iPair] = numMonotonic;
  return numMonotonic;
}

// Check if buffers in topology are monotonic in that
// a larger driver does not drive a smaller one.
// For example, X4 can drive X4 or X8 but not X2 or X1.
// This doesn't preclude X1 driving X32 though.
bool TechChar::isTopologyMonotonic(const std::vector<size_t>& row)
{
  bool monotonic = true;

  for (size_t i = 1; i < row.size(); ++i) {
    if (row[i] < row[i - 1]) {
      monotonic = false;
    }
  }

  return monotonic;
}

}  // namespace cts
