// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2020-2025, The OpenROAD Authors

#include "dpl/OptMirror.h"

#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "PlacementDRC.h"
#include "dpl/Opendp.h"
#include "infrastructure/Grid.h"
#include "infrastructure/Objects.h"
#include "infrastructure/network.h"
#include "odb/db.h"
#include "odb/dbTransform.h"
#include "odb/dbTypes.h"
#include "odb/util.h"
#include "utl/Logger.h"

namespace dpl {

using utl::DPL;

using std::unordered_set;

using odb::dbITerm;
using odb::dbOrientType;

static dbOrientType orientMirrorY(const dbOrientType& orient);

namespace {

struct MasterPinAvg
{
  int64_t sum_x = 0;
  int64_t sum_y = 0;
  int nn = 0;
};

struct FlatPin
{
  odb::dbInst* inst = nullptr;
  odb::dbMTerm* mterm = nullptr;
  int x = 0;
  int y = 0;
  bool has_avg_xy = false;
};

struct CandPinRef
{
  int net_idx = 0;
  int pin_idx = 0;  // index in net_pins[net_idx]
  int new_x = 0;
  int new_y = 0;
};

inline void evalTransformedAvgXY(const MasterPinAvg& avg,
                                 const odb::dbTransform& transform,
                                 int& out_x,
                                 int& out_y)
{
  int64_t rx = 0;
  int64_t ry = 0;
  switch (transform.getOrient().getValue()) {
    case dbOrientType::R0:
      rx = avg.sum_x;
      ry = avg.sum_y;
      break;
    case dbOrientType::R90:
      rx = -avg.sum_y;
      ry = avg.sum_x;
      break;
    case dbOrientType::R180:
      rx = -avg.sum_x;
      ry = -avg.sum_y;
      break;
    case dbOrientType::R270:
      rx = avg.sum_y;
      ry = -avg.sum_x;
      break;
    case dbOrientType::MY:
      rx = -avg.sum_x;
      ry = avg.sum_y;
      break;
    case dbOrientType::MYR90:
      rx = -avg.sum_y;
      ry = -avg.sum_x;
      break;
    case dbOrientType::MX:
      rx = avg.sum_x;
      ry = -avg.sum_y;
      break;
    case dbOrientType::MXR90:
      rx = avg.sum_y;
      ry = avg.sum_x;
      break;
    default:
      rx = avg.sum_x;
      ry = avg.sum_y;
      break;
  }
  const odb::Point offset = transform.getOffset();
  const double xx
      = static_cast<double>(rx + static_cast<int64_t>(avg.nn) * offset.x())
        / avg.nn;
  const double yy
      = static_cast<double>(ry + static_cast<int64_t>(avg.nn) * offset.y())
        / avg.nn;
  out_x = static_cast<int>(xx);
  out_y = static_cast<int>(yy);
}

inline odb::dbTransform mirroredTransform(odb::dbInst* inst,
                                          const odb::Rect& placement_boundary,
                                          const dbOrientType& orient_my)
{
  int loc_x = 0;
  int loc_y = 0;
  inst->getLocation(loc_x, loc_y);
  odb::Rect bbox = placement_boundary;
  odb::dbTransform rot(orient_my);
  rot.apply(bbox);
  return odb::dbTransform(orient_my,
                          odb::Point(loc_x - bbox.xMin(), loc_y - bbox.yMin()));
}

inline int64_t rectHpwl(const odb::Rect& box)
{
  return static_cast<int64_t>(box.dx()) + static_cast<int64_t>(box.dy());
}

}  // namespace

NetBox::NetBox(odb::dbNet* net, const odb::Rect& box, bool ignore)
    : net_(net), box_(box), ignore_(ignore)
{
}

int64_t NetBox::hpwl()
{
  return box_.dy() + box_.dx();
}

void NetBox::saveBox()
{
  box_saved_ = box_;
}

void NetBox::restoreBox()
{
  box_ = box_saved_;
}

////////////////////////////////////////////////////////////////

OptimizeMirroring::OptimizeMirroring(utl::Logger* logger,
                                     odb::dbDatabase* db,
                                     Network* network,
                                     Grid* grid,
                                     PlacementDRC* drc_engine,
                                     int num_threads)
    : logger_(logger),
      db_(db),
      block_(db_->getChip()->getBlock()),
      network_(network),
      grid_(grid),
      drc_engine_(drc_engine),
      num_threads_(std::max(1, num_threads))
{
}

void OptimizeMirroring::run(double pa_weight)
{
  edge_spacing_reject_count_ = 0;
  blocked_layers_reject_count_ = 0;

  // Precompute master pin geometry sums and placement boundaries once so
  // offline pin coordinate evaluation avoids walking dbMPin/dbBox geometry
  // lists or mutating live ODB instances.
  std::unordered_map<odb::dbMTerm*, MasterPinAvg> master_pin_avg;
  std::unordered_map<odb::dbMaster*, odb::Rect> master_boundary;
  for (odb::dbLib* lib : db_->getLibs()) {
    for (odb::dbMaster* master : lib->getMasters()) {
      odb::Rect boundary;
      master->getPlacementBoundary(boundary);
      master_boundary.emplace(master, boundary);
      for (odb::dbMTerm* mterm : master->getMTerms()) {
        MasterPinAvg avg;
        for (odb::dbMPin* mpin : mterm->getMPins()) {
          for (odb::dbBox* box : mpin->getGeometry()) {
            const odb::Rect rect = box->getBox();
            avg.sum_x += static_cast<int64_t>(rect.xMin()) + rect.xMax();
            avg.sum_y += static_cast<int64_t>(rect.yMin()) + rect.yMax();
            avg.nn += 2;
          }
        }
        master_pin_avg.emplace(mterm, avg);
      }
    }
  }

  // Filter active nets once.
  std::vector<odb::dbNet*> active_nets;
  auto all_nets = block_->getNets();
  active_nets.reserve(all_nets.size());
  for (odb::dbNet* net : all_nets) {
    const bool ignore
        = net->getSigType().isSupply() || net->isSpecial()
          || net->getITerms().hasMoreThan(mirror_max_iterm_count_);
    if (ignore) {
      debugPrint(
          logger_, DPL, "opt_mirror", 2, "ignore {}", net->getConstName());
      continue;
    }
    active_nets.push_back(net);
  }

  const int num_active_nets = static_cast<int>(active_nets.size());
  std::vector<odb::Rect> net_boxes(num_active_nets);
  std::vector<odb::Rect> net_fixed_boxes(num_active_nets);
  std::vector<std::vector<FlatPin>> net_pins(num_active_nets);

  // Extract flat pin coordinates and net bounding boxes (parallelizable across
  // nets because ODB net/iterm/bterm/master_pin_avg reads are read-only).
#pragma omp parallel for schedule(static) \
    num_threads(num_threads_) if (num_threads_ > 1 && num_active_nets >= 2048)
  for (int n = 0; n < num_active_nets; ++n) {
    odb::dbNet* net = active_nets[n];
    odb::Rect fixed_box;
    fixed_box.mergeInit();
    odb::Rect box;
    box.mergeInit();

    for (odb::dbBTerm* bterm : net->getBTerms()) {
      for (odb::dbBPin* bpin : bterm->getBPins()) {
        if (bpin->getPlacementStatus().isPlaced()) {
          const odb::Rect pin_bbox = bpin->getBBox();
          const int cx = (pin_bbox.xMin() + pin_bbox.xMax()) / 2;
          const int cy = (pin_bbox.yMin() + pin_bbox.yMax()) / 2;
          const odb::Rect pt(cx, cy, cx, cy);
          fixed_box.merge(pt);
          box.merge(pt);
        }
      }
    }

    auto& pins = net_pins[n];
    for (dbITerm* iterm : net->getITerms()) {
      odb::dbInst* inst = iterm->getInst();
      odb::dbMTerm* mterm = iterm->getMTerm();
      auto avg_it = master_pin_avg.find(mterm);
      int x = 0;
      int y = 0;
      bool has_avg = false;
      if (avg_it != master_pin_avg.end() && avg_it->second.nn > 0) {
        evalTransformedAvgXY(avg_it->second, inst->getTransform(), x, y);
        has_avg = true;
      } else {
        odb::dbBox* inst_box = inst->getBBox();
        x = (inst_box->xMin() + inst_box->xMax()) / 2;
        y = (inst_box->yMin() + inst_box->yMax()) / 2;
      }
      box.merge(odb::Rect(x, y, x, y));
      if (inst->isCore() && !inst->isFixed()) {
        pins.push_back(FlatPin{inst, mterm, x, y, has_avg});
      } else {
        fixed_box.merge(odb::Rect(x, y, x, y));
      }
    }
    net_fixed_boxes[n] = fixed_box;
    net_boxes[n] = box;
  }

  // Sort active nets by descending HPWL, tie-breaking by ascending net ID.
  std::vector<int> sorted_net_indices(num_active_nets);
  for (int n = 0; n < num_active_nets; ++n) {
    sorted_net_indices[n] = n;
  }
  std::ranges::sort(sorted_net_indices, [&](int a, int b) -> bool {
    const int64_t hpwl1 = rectHpwl(net_boxes[a]);
    const int64_t hpwl2 = rectHpwl(net_boxes[b]);
    if (hpwl1 != hpwl2) {
      return hpwl1 > hpwl2;
    }
    return active_nets[a]->getId() < active_nets[b]->getId();
  });

  // Collect mirror candidates: core non-fixed instances with at least one pin
  // on the bounding box of a sorted active net.
  std::vector<odb::dbInst*> mirror_candidates;
  std::unordered_map<odb::dbInst*, int> cand_to_idx;
  for (const int n : sorted_net_indices) {
    const odb::Rect& box = net_boxes[n];
    for (const FlatPin& pin : net_pins[n]) {
      if (pin.has_avg_xy
          && (pin.x == box.xMin() || pin.x == box.xMax() || pin.y == box.yMin()
              || pin.y == box.yMax())) {
        if (cand_to_idx
                .try_emplace(pin.inst,
                             static_cast<int>(mirror_candidates.size()))
                .second) {
          mirror_candidates.push_back(pin.inst);
          debugPrint(logger_,
                     DPL,
                     "opt_mirror",
                     1,
                     "candidate {}",
                     pin.inst->getConstName());
        }
      }
    }
  }

  odb::WireLengthEvaluator eval(block_);
  const int64_t hpwl_before = eval.hpwl();

  // Build per-candidate pin incidence lists with precomputed mirrored pin
  // coordinates. Iterating n = 0..num_active_nets-1 ensures multiple pins of a
  // candidate on the same net are adjacent in cand_pins[c].
  const int num_cands = static_cast<int>(mirror_candidates.size());
  std::vector<dbOrientType> cand_orient_my(num_cands);
  std::vector<odb::dbTransform> cand_mirrored_tf(num_cands);
  for (int c = 0; c < num_cands; ++c) {
    odb::dbInst* inst = mirror_candidates[c];
    cand_orient_my[c] = orientMirrorY(inst->getOrient());
    cand_mirrored_tf[c] = mirroredTransform(
        inst, master_boundary.at(inst->getMaster()), cand_orient_my[c]);
  }

  std::vector<std::vector<CandPinRef>> cand_pins(num_cands);
  for (int n = 0; n < num_active_nets; ++n) {
    const auto& pins = net_pins[n];
    for (int p = 0; p < static_cast<int>(pins.size()); ++p) {
      auto it = cand_to_idx.find(pins[p].inst);
      if (it == cand_to_idx.end()) {
        continue;
      }
      const int c = it->second;
      int new_x = pins[p].x;
      int new_y = pins[p].y;
      if (pins[p].has_avg_xy) {
        evalTransformedAvgXY(master_pin_avg.at(pins[p].mterm),
                             cand_mirrored_tf[c],
                             new_x,
                             new_y);
      }
      cand_pins[c].push_back(CandPinRef{n, p, new_x, new_y});
    }
  }

  // W2-C: Optional PinAccessRiskModel-consistent local pin-pitch conflict table.
  const bool use_pa = pa_weight > 0.0;
  const int pa_pitch_dbu = 600;
  const int pa_bucket_w = pa_pitch_dbu;
  struct PaPinEntry { int x; int y; uint32_t inst_id; };
  std::unordered_map<int64_t, std::vector<PaPinEntry>> pa_grid;
  auto paBucketKey = [&](int x, int y) -> int64_t {
    const int bx = x / pa_bucket_w;
    const int by = y / (pa_bucket_w * 4);
    return (static_cast<int64_t>(bx) << 32) ^ static_cast<uint32_t>(by);
  };
  auto countPinConflicts = [&](int x, int y, uint32_t self_id) -> int {
    int conflicts = 0;
    const int bx = x / pa_bucket_w;
    const int by = y / (pa_bucket_w * 4);
    for (int dx = -1; dx <= 1; ++dx) {
      for (int dy = -1; dy <= 1; ++dy) {
        const int64_t key = (static_cast<int64_t>(bx + dx) << 32) ^ static_cast<uint32_t>(by + dy);
        auto it = pa_grid.find(key);
        if (it == pa_grid.end()) { continue; }
        for (const PaPinEntry& e : it->second) {
          if (e.inst_id == self_id) { continue; }
          if (std::abs(e.x - x) < pa_pitch_dbu && std::abs(e.y - y) < pa_pitch_dbu) {
            ++conflicts;
          }
        }
      }
    }
    return conflicts;
  };
  if (use_pa) {
    pa_grid.reserve(num_active_nets * 2);
    for (int n = 0; n < num_active_nets; ++n) {
      for (const FlatPin& fp : net_pins[n]) {
        pa_grid[paBucketKey(fp.x, fp.y)].push_back(PaPinEntry{fp.x, fp.y, fp.inst->getId()});
      }
    }
  }

  int mirror_count = 0;
  int64_t pa_conflicts_reduced = 0;
  std::vector<std::pair<int, odb::Rect>> pending_box_updates;
  pending_box_updates.reserve(16);

  for (int c = 0; c < num_cands; ++c) {
    odb::dbInst* inst = mirror_candidates[c];
    Node* cell = network_->getNode(inst);
    if (cell == nullptr) {
      logger_->error(
          DPL, 25, "Instance {} is missing its dpl node.", inst->getName());
    }
    const dbOrientType orient_my = cand_orient_my[c];
    if (!isEdgeSpacingLegal(cell, orient_my)) {
      edge_spacing_reject_count_++;
      debugPrint(logger_,
                 DPL,
                 "opt_mirror",
                 1,
                 "reject {} cell edge spacing",
                 inst->getConstName());
      continue;
    }
    if (!isBlockedLayersLegal(cell, orient_my)) {
      blocked_layers_reject_count_++;
      debugPrint(logger_,
                 DPL,
                 "opt_mirror",
                 1,
                 "reject {} blocked layers",
                 inst->getConstName());
      continue;
    }
    if (!isFixedSupplyViasLegal(cell, orient_my)) {
      debugPrint(logger_,
                 DPL,
                 "opt_mirror",
                 1,
                 "reject {} fixed supply vias",
                 inst->getConstName());
      continue;
    }

    const auto& c_pins = cand_pins[c];
    int64_t delta_hpwl = 0;
    pending_box_updates.clear();

    size_t idx = 0;
    while (idx < c_pins.size()) {
      const int n = c_pins[idx].net_idx;
      size_t end = idx + 1;
      while (end < c_pins.size() && c_pins[end].net_idx == n) {
        ++end;
      }
      const int64_t mult = static_cast<int64_t>(end - idx);
      const odb::Rect& old_box = net_boxes[n];
      const auto& pins = net_pins[n];

      // Fast path: if all moved pins are strictly inside old_box both before
      // and after mirroring, the bounding box cannot change.
      bool strictly_interior = true;
      for (size_t k = idx; k < end; ++k) {
        const FlatPin& fp = pins[c_pins[k].pin_idx];
        if (fp.x <= old_box.xMin() || fp.x >= old_box.xMax()
            || fp.y <= old_box.yMin() || fp.y >= old_box.yMax()
            || c_pins[k].new_x < old_box.xMin()
            || c_pins[k].new_x > old_box.xMax()
            || c_pins[k].new_y < old_box.yMin()
            || c_pins[k].new_y > old_box.yMax()) {
          strictly_interior = false;
          break;
        }
      }

      if (!strictly_interior) {
        odb::Rect new_box = net_fixed_boxes[n];
        for (int p = 0; p < static_cast<int>(pins.size()); ++p) {
          int px = pins[p].x;
          int py = pins[p].y;
          if (pins[p].inst == inst) {
            for (size_t k = idx; k < end; ++k) {
              if (c_pins[k].pin_idx == p) {
                px = c_pins[k].new_x;
                py = c_pins[k].new_y;
                break;
              }
            }
          }
          new_box.merge(odb::Rect(px, py, px, py));
        }
        const int64_t diff = rectHpwl(new_box) - rectHpwl(old_box);
        delta_hpwl += mult * diff;
        if (new_box != old_box) {
          pending_box_updates.emplace_back(n, new_box);
        }
      }

      idx = end;
    }

    int delta_pa = 0;
    if (use_pa) {
      const uint32_t self_id = inst->getId();
      int pa_before = 0;
      int pa_after = 0;
      for (const CandPinRef& ref : c_pins) {
        const FlatPin& fp = net_pins[ref.net_idx][ref.pin_idx];
        pa_before += countPinConflicts(fp.x, fp.y, self_id);
        pa_after += countPinConflicts(ref.new_x, ref.new_y, self_id);
      }
      delta_pa = pa_after - pa_before;
    }
    const bool accept = use_pa
                            ? ((static_cast<double>(delta_hpwl)
                                + pa_weight * static_cast<double>(delta_pa) * pa_pitch_dbu) < 0.0
                               || (delta_hpwl <= 0 && delta_pa <= 0))
                            : (delta_hpwl <= 0);
    if (accept) {
      inst->setLocationOrient(orient_my);
      cell->adjustCurrOrient(orient_my);
      if (use_pa) {
        pa_conflicts_reduced -= delta_pa;
        const uint32_t self_id = inst->getId();
        for (const CandPinRef& ref : c_pins) {
          const FlatPin& fp = net_pins[ref.net_idx][ref.pin_idx];
          auto& old_vec = pa_grid[paBucketKey(fp.x, fp.y)];
          for (size_t k = 0; k < old_vec.size(); ++k) {
            if (old_vec[k].inst_id == self_id && old_vec[k].x == fp.x && old_vec[k].y == fp.y) {
              old_vec[k] = old_vec.back();
              old_vec.pop_back();
              break;
            }
          }
          pa_grid[paBucketKey(ref.new_x, ref.new_y)].push_back(
              PaPinEntry{ref.new_x, ref.new_y, self_id});
        }
      }
      for (const CandPinRef& ref : c_pins) {
        net_pins[ref.net_idx][ref.pin_idx].x = ref.new_x;
        net_pins[ref.net_idx][ref.pin_idx].y = ref.new_y;
      }
      for (const auto& [n, new_box] : pending_box_updates) {
        net_boxes[n] = new_box;
      }
      debugPrint(
          logger_, DPL, "opt_mirror", 1, "mirror {}", inst->getConstName());
      mirror_count++;
    }
  }

  if (mirror_count > 0) {
    logger_->info(DPL, 20, "Mirrored {} instances", mirror_count);
    const double hpwl_after = eval.hpwl();
    logger_->info(DPL,
                  21,
                  "HPWL before          {:8.1f} u",
                  block_->dbuToMicrons(hpwl_before));
    logger_->info(DPL,
                  22,
                  "HPWL after           {:8.1f} u",
                  block_->dbuToMicrons(hpwl_after));
    const double hpwl_delta
        = (hpwl_before != 0) ? (hpwl_after - hpwl_before) / hpwl_before * 100
                             : 0.0;
    logger_->info(DPL, 23, "HPWL delta           {:8.1f} %", hpwl_delta);
  }
  if (edge_spacing_reject_count_ > 0) {
    logger_->info(DPL,
                  24,
                  "Skipped {} instances that would violate cell edge spacing "
                  "rules when mirrored",
                  edge_spacing_reject_count_);
  }
  if (blocked_layers_reject_count_ > 0) {
    logger_->info(DPL,
                  40,
                  "Skipped {} instances that would short pins to power via "
                  "metal when mirrored",
                  blocked_layers_reject_count_);
  }
}

bool OptimizeMirroring::isEdgeSpacingLegal(
    const Node* cell,
    const odb::dbOrientType& orient) const
{
  return drc_engine_->checkEdgeSpacing(
      cell, grid_->gridX(cell), grid_->gridRoundY(cell), orient);
}

bool OptimizeMirroring::isBlockedLayersLegal(
    const Node* cell,
    const odb::dbOrientType& orient) const
{
  return drc_engine_->checkBlockedLayers(
      cell, grid_->gridX(cell), grid_->gridRoundY(cell), orient);
}

// apply mirror about Y axis to orient
static dbOrientType orientMirrorY(const dbOrientType& orient)
{
  switch (orient.getValue()) {
    case dbOrientType::R0:
      return dbOrientType::MY;
    case dbOrientType::MX:
      return dbOrientType::R180;
    case dbOrientType::MY:
      return dbOrientType::R0;
    case dbOrientType::R180:
      return dbOrientType::MX;
    case dbOrientType::R90:
      return dbOrientType::MXR90;
    case dbOrientType::MXR90:
      return dbOrientType::R90;
    case dbOrientType::R270:
      return dbOrientType::MYR90;
    case dbOrientType::MYR90:
      return dbOrientType::R270;
  }
  // make lame gcc happy
  std::abort();
  return dbOrientType::R0;
}

bool OptimizeMirroring::isFixedSupplyViasLegal(
    const Node* cell,
    const odb::dbOrientType& orient) const
{
  return drc_engine_->checkFixedSupplyVias(
      cell, grid_->gridX(cell), grid_->gridRoundY(cell), orient);
}

}  // namespace dpl
