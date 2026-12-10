// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "RelocateCellGenerator.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#include "RelocateCellCandidate.hh"
#include "db_sta/dbNetwork.hh"
#include "odb/db.h"
#include "rsz/Resizer.hh"

namespace rsz {

RelocateCellGenerator::RelocateCellGenerator(const GeneratorContext& context)
    : MoveGenerator(context)
{
}

std::vector<std::unique_ptr<MoveCandidate>> RelocateCellGenerator::generate(
    const Target& target)
{
  std::vector<std::unique_ptr<MoveCandidate>> out;
  const sta::Pin* drvr_pin = target.driver_pin;
  if (drvr_pin == nullptr) {
    return out;
  }
  sta::dbNetwork* db_network = resizer_.dbNetwork();
  sta::Instance* inst = db_network->instance(drvr_pin);
  if (inst == nullptr || resizer_.dontTouch(inst) || resizer_.isFixed(inst)) {
    return out;
  }
  odb::dbInst* db_inst = nullptr;
  odb::dbModInst* mod_inst = nullptr;
  db_network->staToDb(inst, db_inst, mod_inst);
  if (db_inst == nullptr || db_inst->isFixed()) {
    return out;
  }

  int cur_x = 0;
  int cur_y = 0;
  db_inst->getLocation(cur_x, cur_y);

  double sum_x = 0.0;
  double sum_y = 0.0;
  double sum_w = 0.0;
  int64_t hpwl_before = 0;
  int64_t hpwl_after_est = 0;

  for (odb::dbITerm* iterm : db_inst->getITerms()) {
    odb::dbNet* net = iterm->getNet();
    if (net == nullptr || net->isSpecial() || net->getSigType().isSupply()
        || net->getSigType() == odb::dbSigType::CLOCK) {
      continue;
    }
    const bool is_out = (iterm->getIoType() == odb::dbIoType::OUTPUT);
    const double net_w = is_out ? 3.0 : 1.0;
    int xmin = std::numeric_limits<int>::max();
    int xmax = std::numeric_limits<int>::min();
    int ymin = std::numeric_limits<int>::max();
    int ymax = std::numeric_limits<int>::min();
    int other_cnt = 0;
    for (odb::dbITerm* other : net->getITerms()) {
      if (other->getInst() == db_inst) {
        continue;
      }
      int ox = 0;
      int oy = 0;
      if (other->getAvgXY(&ox, &oy)) {
        xmin = std::min(xmin, ox);
        xmax = std::max(xmax, ox);
        ymin = std::min(ymin, oy);
        ymax = std::max(ymax, oy);
        ++other_cnt;
      }
    }
    for (odb::dbBTerm* bterm : net->getBTerms()) {
      int bx = 0;
      int by = 0;
      if (bterm->getFirstPinLocation(bx, by)) {
        xmin = std::min(xmin, bx);
        xmax = std::max(xmax, bx);
        ymin = std::min(ymin, by);
        ymax = std::max(ymax, by);
        ++other_cnt;
      }
    }
    if (other_cnt == 0) {
      continue;
    }
    const int cx = (xmin + xmax) / 2;
    const int cy = (ymin + ymax) / 2;
    sum_x += net_w * cx;
    sum_y += net_w * cy;
    sum_w += net_w;

    hpwl_before += static_cast<int64_t>(std::max(xmax, cur_x) - std::min(xmin, cur_x))
                   + static_cast<int64_t>(std::max(ymax, cur_y) - std::min(ymin, cur_y));
  }
  if (sum_w <= 0.0) {
    return out;
  }
  const int tgt_x = static_cast<int>(std::llround(sum_x / sum_w));
  const int tgt_y = static_cast<int>(std::llround(sum_y / sum_w));
  const int64_t move_dist
      = std::abs(tgt_x - cur_x) + std::abs(tgt_y - cur_y);
  const int site_w = db_inst->getMaster()->getWidth();
  if (move_dist < std::max<int>(1000, site_w)) {
    return out;
  }

  for (odb::dbITerm* iterm : db_inst->getITerms()) {
    odb::dbNet* net = iterm->getNet();
    if (net == nullptr || net->isSpecial() || net->getSigType().isSupply()
        || net->getSigType() == odb::dbSigType::CLOCK) {
      continue;
    }
    int xmin = tgt_x;
    int xmax = tgt_x;
    int ymin = tgt_y;
    int ymax = tgt_y;
    for (odb::dbITerm* other : net->getITerms()) {
      if (other->getInst() == db_inst) {
        continue;
      }
      int ox = 0;
      int oy = 0;
      if (other->getAvgXY(&ox, &oy)) {
        xmin = std::min(xmin, ox);
        xmax = std::max(xmax, ox);
        ymin = std::min(ymin, oy);
        ymax = std::max(ymax, oy);
      }
    }
    for (odb::dbBTerm* bterm : net->getBTerms()) {
      int bx = 0;
      int by = 0;
      if (bterm->getFirstPinLocation(bx, by)) {
        xmin = std::min(xmin, bx);
        xmax = std::max(xmax, bx);
        ymin = std::min(ymin, by);
        ymax = std::max(ymax, by);
      }
    }
    hpwl_after_est += static_cast<int64_t>(xmax - xmin)
                      + static_cast<int64_t>(ymax - ymin);
  }

  const int64_t gain = hpwl_before - hpwl_after_est;
  if (gain > 0) {
    out.push_back(std::make_unique<RelocateCellCandidate>(
        resizer_, target, inst, odb::Point(tgt_x, tgt_y), gain));
  }
  return out;
}

}  // namespace rsz
