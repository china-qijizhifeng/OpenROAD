// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2021-2025, The OpenROAD Authors

////////////////////////////////////////////////////////////////////////////////
// Description:
// An implementation of maximum independent set matching to reduce either
// wirelength of displacement.
//
// The idea is to color the nodes (for wirelength).  Then, one can solve
// a matching problem to optimize for wirelength.  Nodes with the same
// color do not share nets so they can be repositioned without worsening
// wirelength.  Note that for displacement optimization, colors are not
// needed.
//
// There are likely many improvements which can be made to this code
// regarding the selection of nodes, etc.

#include "detailed_mis.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <queue>
#include <string>
#include <utility>
#include <vector>

#include "boost/tokenizer.hpp"
#include "detailed_manager.h"
#include "dpl/Opendp.h"
#include "infrastructure/Coordinates.h"
#include "infrastructure/architecture.h"
#include "infrastructure/detailed_segment.h"
#include "infrastructure/network.h"
#include "lemon/core.h"
#include "lemon/list_graph.h"
#include "lemon/network_simplex.h"
#include "lemon/preflow.h"
#include "odb/geom.h"
#include "util/color.h"
#include "util/journal.h"
#include "util/utility.h"
#include "utl/Logger.h"

using utl::DPL;

namespace dpl {

namespace {

constexpr int kSmallLapLimit = 32;
constexpr int64_t kForbiddenLapCost = int64_t{1} << 50;

struct OtherPinBox
{
  int other_xmin;
  int other_xmax;
  int other_ymin;
  int other_ymax;
  int self_ox_min;
  int self_ox_max;
  int self_oy_min;
  int self_oy_max;
};

bool solveLapHungarianImpl(const int n,
                           const int64_t* cost,
                           const int64_t forbidden_cost,
                           int64_t* u,
                           int64_t* v,
                           int64_t* minv,
                           int* p,
                           int* way,
                           uint8_t* used,
                           std::vector<int>& assign)
{
  constexpr int64_t kInf = std::numeric_limits<int64_t>::max();
  std::fill(u, u + n + 1, int64_t{0});
  std::fill(v, v + n + 1, int64_t{0});
  std::fill(p, p + n + 1, 0);
  std::fill(way, way + n + 1, 0);

  for (int i = 1; i <= n; ++i) {
    p[0] = i;
    int j0 = 0;
    std::fill(minv + 1, minv + n + 1, kInf);
    std::fill(used, used + n + 1, uint8_t{0});
    do {
      used[j0] = 1;
      const int i0 = p[j0];
      int64_t delta = kInf;
      int j1 = 0;
      const int64_t* row = cost + static_cast<size_t>(i0 - 1) * n;
      for (int j = 1; j <= n; ++j) {
        if (!used[j]) {
          const int64_t cur = row[j - 1] - u[i0] - v[j];
          if (cur < minv[j]) {
            minv[j] = cur;
            way[j] = j0;
          }
          if (minv[j] < delta) {
            delta = minv[j];
            j1 = j;
          }
        }
      }
      for (int j = 0; j <= n; ++j) {
        if (used[j]) {
          u[p[j]] += delta;
          v[j] -= delta;
        } else {
          minv[j] -= delta;
        }
      }
      j0 = j1;
    } while (p[j0] != 0);

    do {
      const int j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0 != 0);
  }

  assign.assign(n, -1);
  for (int j = 1; j <= n; ++j) {
    const int i = p[j] - 1;
    if (i < 0 || i >= n) {
      return false;
    }
    assign[i] = j - 1;
  }
  for (int i = 0; i < n; ++i) {
    if (assign[i] < 0
        || cost[static_cast<size_t>(i) * n + assign[i]] >= forbidden_cost) {
      return false;
    }
  }
  return true;
}

}  // namespace

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
struct DetailedMis::Bucket
{
  void clear() { nodes.clear(); }

  std::vector<Node*> nodes;
  double xmin = 0.0;
  double xmax = 0.0;
  double ymin = 0.0;
  double ymax = 0.0;
  int i = 0;
  int j = 0;
  int travId = 0;
};

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
bool DetailedMis::solveLapHungarian(const int n,
                                    const int64_t* cost,
                                    const int64_t forbidden_cost,
                                    std::vector<int>& assign)
{
  if (n <= 0) {
    assign.clear();
    return true;
  }
  if (n == 1) {
    assign.assign(1, 0);
    return cost[0] < forbidden_cost;
  }
  if (n <= kSmallLapLimit) {
    std::array<int64_t, kSmallLapLimit + 1> u{};
    std::array<int64_t, kSmallLapLimit + 1> v{};
    std::array<int64_t, kSmallLapLimit + 1> minv{};
    std::array<int, kSmallLapLimit + 1> p{};
    std::array<int, kSmallLapLimit + 1> way{};
    std::array<uint8_t, kSmallLapLimit + 1> used{};
    return solveLapHungarianImpl(n,
                                 cost,
                                 forbidden_cost,
                                 u.data(),
                                 v.data(),
                                 minv.data(),
                                 p.data(),
                                 way.data(),
                                 used.data(),
                                 assign);
  }
  std::vector<int64_t> u(n + 1, 0);
  std::vector<int64_t> v(n + 1, 0);
  std::vector<int64_t> minv(n + 1, 0);
  std::vector<int> p(n + 1, 0);
  std::vector<int> way(n + 1, 0);
  std::vector<uint8_t> used(n + 1, 0);
  return solveLapHungarianImpl(n,
                               cost,
                               forbidden_cost,
                               u.data(),
                               v.data(),
                               minv.data(),
                               p.data(),
                               way.data(),
                               used.data(),
                               assign);
}

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
DetailedMis::DetailedMis(Architecture* arch, Network* network)
    : arch_(arch), network_(network)
{
}

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
DetailedMis::~DetailedMis()
{
  clearGrid();
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::run(DetailedMgr* mgrPtr, const std::string& command)
{
  // A temporary interface to allow for a string which we will decode to create
  // the arguments.
  boost::char_separator<char> separators(" \r\t\n;");
  boost::tokenizer<boost::char_separator<char>> tokens(command, separators);
  std::vector<std::string> args;
  for (const auto& token : tokens) {
    args.push_back(token);
  }
  run(mgrPtr, args);
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::run(DetailedMgr* mgrPtr, std::vector<std::string>& args)
{
  // Given the arguments, figure out which routine to run to do the reordering.

  mgrPtr_ = mgrPtr;

  // Defaults.
  obj_ = DetailedMis::Hpwl;

  int passes = 1;
  double tol = 0.01;
  for (size_t i = 1; i < args.size(); i++) {
    if (args[i] == "-p" && i + 1 < args.size()) {
      passes = std::atoi(args[++i].c_str());
    } else if (args[i] == "-t" && i + 1 < args.size()) {
      tol = std::atof(args[++i].c_str());
    } else if (args[i] == "-d") {
      obj_ = DetailedMis::Disp;
    }
  }
  tol = std::max(tol, 0.01);
  passes = std::max(passes, 1);

  const char* obj_str
      = (obj_ == DetailedMis::Hpwl) ? "wirelength" : "displacement";
  mgrPtr_->getLogger()->info(
      DPL, 300, "Set matching objective is {:s}.", obj_str);

  // If using displacement objective, then it isn't required to use colors.
  if (obj_ == DetailedMis::Disp) {
    useSameColor_ = false;
  }

  mgrPtr_->resortSegments();
  uint64_t hpwl_x, hpwl_y;
  int64_t curr_hpwl = Utility::hpwl(network_, hpwl_x, hpwl_y);
  const int64_t init_hpwl = curr_hpwl;
  if (obj_ == DetailedMis::Hpwl && init_hpwl == 0) {
    return;
  }

  double tot_disp, max_disp, avg_disp;
  double curr_disp = Utility::disp_l1(network_, tot_disp, max_disp, avg_disp);
  const double init_disp = curr_disp;
  if (obj_ == DetailedMis::Disp && init_disp == 0.0) {
    return;
  }

  // Do some things that only need to be done once regardless
  // of the number of passes.
  collectMovableCells();  // Movable cells.
  if (candidates_.empty()) {
    mgrPtr_->getLogger()->info(DPL, 202, "No movable cells found");
    return;
  }
  colorCells();  // Color the cells.
  buildGrid();   // Grid for searching for neigbours.

  for (int p = 1; p <= passes; p++) {
    const double curr_obj = (obj_ == DetailedMis::Hpwl) ? curr_hpwl : curr_disp;

    mgrPtr_->getLogger()->info(
        DPL, 301, "Pass {:3d} of matching; objective is {:.6e}.", p, curr_obj);

    // Run the algo here...
    place();

    const int64_t last_hpwl = curr_hpwl;
    curr_hpwl = Utility::hpwl(network_, hpwl_x, hpwl_y);
    if (obj_ == DetailedMis::Hpwl
        && (last_hpwl == 0
            || std::abs(curr_hpwl - last_hpwl) / (double) last_hpwl <= tol)) {
      break;
    }
    const double last_disp = curr_disp;
    curr_disp = Utility::disp_l1(network_, tot_disp, max_disp, avg_disp);
    if (obj_ == DetailedMis::Disp
        && (last_disp == 0
            || std::fabs(curr_disp - last_disp) / last_disp <= tol)) {
      break;
    }
  }
  mgrPtr_->resortSegments();

  double curr_imp;
  double curr_obj;
  if (obj_ == DetailedMis::Hpwl) {
    const double hpwl_imp
        = (((init_hpwl - curr_hpwl) / (double) init_hpwl) * 100.);
    curr_imp = hpwl_imp;
    curr_obj = curr_hpwl;
  } else {
    const double disp_imp = (((init_disp - curr_disp) / init_disp) * 100.);
    curr_imp = disp_imp;
    curr_obj = curr_disp;
  }
  mgrPtr_->getLogger()->info(
      DPL,
      302,
      "End of matching; objective is {:.6e}, improvement is {:.2f} percent.",
      curr_obj,
      curr_imp);
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::place()
{
  // Populate the grid.  Used for searching.
  populateGrid();

  const int num_nodes = network_->getNumNodes();
  timesUsed_.assign(num_nodes, 0);

  mgrPtr_->shuffle(candidates_);

  const int num_threads = mgrPtr_->getNumThreads();
  if (num_threads <= 1) {
    for (Node* ndi : candidates_) {
      if (timesUsed_[ndi->getId()] >= maxTimesUsed_) {
        continue;
      }
      if (!gatherNeighbours(ndi)) {
        continue;
      }
      solveMatch();
      for (const Node* ndj : neighbours_) {
        ++timesUsed_[ndj->getId()];
      }
    }
    return;
  }

  // Parallel independent-set wave execution:
  // Partition shuffled candidates by color class (or a single class when
  // useSameColor_ is false for displacement). Within each color class, cells
  // share no evaluated nets, so spatially/cell-disjoint neighborhoods can
  // build cost matrices and solve LAPs concurrently via OpenMP, then commit
  // moves deterministically in wave index order.
  const int color_buckets = useSameColor_ ? std::max(1, numColors_) : 1;
  std::vector<std::vector<Node*>> by_color(color_buckets);
  for (Node* ndi : candidates_) {
    const int c = useSameColor_ ? colors_[ndi->getId()] : 0;
    if (c >= 0 && c < color_buckets) {
      by_color[c].push_back(ndi);
    }
  }

  struct Subproblem
  {
    std::vector<Node*> nodes;
    std::vector<std::pair<DbuX, DbuY>> pos;
  };

  std::vector<int> used_in_wave(num_nodes, 0);
  int wave_id = 0;
  std::vector<Subproblem> wave;
  std::vector<std::vector<int>> assignments;

  for (int c = 0; c < color_buckets; ++c) {
    const auto& color_nodes = by_color[c];
    if (color_nodes.size() <= 1) {
      continue;
    }
    while (true) {
      ++wave_id;
      wave.clear();

      for (Node* ndi : color_nodes) {
        const int id = ndi->getId();
        if (timesUsed_[id] >= maxTimesUsed_ || used_in_wave[id] == wave_id) {
          continue;
        }
        Subproblem sub;
        if (!gatherNeighboursFiltered(ndi, wave_id, used_in_wave, sub.nodes)
            || sub.nodes.size() <= 1) {
          continue;
        }
        sub.pos.resize(sub.nodes.size());
        for (size_t k = 0; k < sub.nodes.size(); ++k) {
          Node* ndj = sub.nodes[k];
          used_in_wave[ndj->getId()] = wave_id;
          sub.pos[k] = std::make_pair(ndj->getLeft(), ndj->getBottom());
        }
        wave.push_back(std::move(sub));
      }

      if (wave.empty()) {
        break;
      }

      assignments.assign(wave.size(), {});
#pragma omp parallel for schedule(dynamic, 2) \
    num_threads(num_threads) if (wave.size() >= 4)
      for (int w = 0; w < static_cast<int>(wave.size()); ++w) {
        computeMatchAssignment(wave[w].nodes, wave[w].pos, assignments[w]);
      }

      // Deterministic sequential application preserves Grid/Segment/DRC
      // invariants identically regardless of thread scheduling.
      for (size_t w = 0; w < wave.size(); ++w) {
        applyMatchAssignment(wave[w].nodes, wave[w].pos, assignments[w]);
        for (const Node* ndj : wave[w].nodes) {
          ++timesUsed_[ndj->getId()];
        }
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::collectMovableCells()
{
  candidates_.clear();
  candidates_.insert(candidates_.end(),
                     mgrPtr_->getSingleHeightCells().begin(),
                     mgrPtr_->getSingleHeightCells().end());
  for (size_t i = 2; i < mgrPtr_->getNumMultiHeights(); i++) {
    candidates_.insert(candidates_.end(),
                       mgrPtr_->getMultiHeightCells(i).begin(),
                       mgrPtr_->getMultiHeightCells(i).end());
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::colorCells()
{
  colors_.resize(network_->getNumNodes());
  std::ranges::fill(colors_, -1);

  movable_.resize(network_->getNumNodes());
  movable_.assign(movable_.size(), false);
  for (const Node* ndi : candidates_) {
    movable_[ndi->getId()] = true;
  }

  ColorGraph gr(network_->getNumNodes());
  for (int e = 0; e < network_->getNumEdges(); e++) {
    const Edge* edi = network_->getEdge(e);

    const int numPins = edi->getNumPins();
    if (numPins <= 1 || numPins > skipEdgesLargerThanThis_) {
      continue;
    }

    for (int pi = 0; pi < edi->getNumPins(); pi++) {
      const Pin* pini = edi->getPins()[pi];
      const Node* ndi = pini->getNode();
      if (!movable_[ndi->getId()]) {
        continue;
      }

      for (int pj = pi + 1; pj < edi->getNumPins(); pj++) {
        const Pin* pinj = edi->getPins()[pj];
        const Node* ndj = pinj->getNode();
        if (!movable_[ndj->getId()]) {
          continue;
        }
        if (ndj == ndi) {
          continue;
        }

        gr.addEdge(ndi->getId(), ndj->getId());
      }
    }
  }

  // The actual coloring.
  gr.greedyColoring();
  numColors_ = gr.getNumColors();

  for (int i = 0; i < network_->getNumNodes(); i++) {
    const Node* ndi = network_->getNode(i);

    const int color = gr.getColor(i);
    if (color < 0 || color >= gr.getNumColors()) {
      mgrPtr_->internalError("Unable to color cells during matching");
    }
    if (movable_[ndi->getId()]) {
      colors_[ndi->getId()] = color;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::buildGrid()
{
  // Builds a coarse grid over the placement region for locating cells.
  traversal_ = 0;

  const double xmin = arch_->getMinX().v;
  const double xmax = arch_->getMaxX().v;
  const double ymin = arch_->getMinY().v;
  const double ymax = arch_->getMaxY().v;

  // Design each grid bin to hold a few hundred cells.  Do this based on the
  // average width and height of the cells.
  double avgH = 0.;
  double avgW = 0.;
  for (const Node* ndi : candidates_) {
    avgH += ndi->getHeight().v;
    avgW += ndi->getWidth().v;
  }
  avgH /= (double) candidates_.size();
  avgW /= (double) candidates_.size();

  stepX_ = avgW * std::sqrt(maxProblemSize_);
  stepY_ = avgH * std::sqrt(maxProblemSize_);

  dimW_ = (int) std::ceil((xmax - xmin) / stepX_);
  dimH_ = (int) std::ceil((ymax - ymin) / stepY_);

  clearGrid();
  grid_.resize(dimW_);
  for (int i = 0; i < dimW_; i++) {
    grid_[i].resize(dimH_);
    for (int j = 0; j < dimH_; j++) {
      auto bucket = new Bucket;
      bucket->xmin = xmin + (i) *stepX_;
      bucket->xmax = xmin + (i + 1) * stepX_;
      bucket->ymin = ymin + (j) *stepY_;
      bucket->ymax = ymin + (j + 1) * stepY_;
      bucket->i = i;
      bucket->j = j;
      bucket->travId = traversal_;
      grid_[i][j] = bucket;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::populateGrid()
{
  // Inserts movable cells into the grid.

  for (auto& row : grid_) {
    for (auto& bucket : row) {
      bucket->clear();
    }
  }

  const double xmin = arch_->getMinX().v;
  const double ymin = arch_->getMinY().v;

  // Insert cells into the constructed grid.
  cellToBin_.assign(network_->getNumNodes(), nullptr);
  for (Node* ndi : candidates_) {
    const double y = ndi->getBottom().v + 0.5 * ndi->getHeight().v;
    const double x = ndi->getLeft().v + 0.5 * ndi->getWidth().v;

    const int j = std::max(std::min((int) ((y - ymin) / stepY_), dimH_ - 1), 0);
    const int i = std::max(std::min((int) ((x - xmin) / stepX_), dimW_ - 1), 0);

    grid_[i][j]->nodes.push_back(ndi);
    cellToBin_[ndi->getId()] = grid_[i][j];
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::clearGrid()
// Clear out any old grid.  The dimensions of the grid are also stored in the
// class...
{
  for (auto& row : grid_) {
    for (auto bucket : row) {
      delete bucket;
    }
    row.clear();
  }
  grid_.clear();
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
bool DetailedMis::gatherNeighbours(Node* ndi)
{
  static const std::vector<int> kNoFilter;
  return gatherNeighboursFiltered(ndi, 0, kNoFilter, neighbours_);
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
bool DetailedMis::gatherNeighboursFiltered(Node* ndi,
                                           const int wave_id,
                                           const std::vector<int>& used_in_wave,
                                           std::vector<Node*>& out_neighbours)
{
  const double singleRowHeight = arch_->getRow(0)->getHeight().v;

  out_neighbours.clear();
  out_neighbours.push_back(ndi);

  const int ndi_id = ndi->getId();
  if (ndi_id < 0 || ndi_id >= static_cast<int>(cellToBin_.size())
      || cellToBin_[ndi_id] == nullptr) {
    return false;
  }

  const int spanned_i = std::lround(ndi->getHeight().v / singleRowHeight);
  const int ndi_color = colors_[ndi_id];
  const bool filter_wave = (wave_id != 0 && !used_in_wave.empty());

  std::queue<Bucket*> Q;
  Q.push(cellToBin_[ndi_id]);
  ++traversal_;
  while (!Q.empty()) {
    Bucket* currPtr = Q.front();
    Q.pop();

    if (currPtr->travId == traversal_) {
      continue;
    }
    currPtr->travId = traversal_;

    // Scan all the cells in this bucket.  If they are compatible with the
    // original cell, then add them to the neighbour list.
    for (Node* ndj : currPtr->nodes) {
      if (ndj == ndi) {
        continue;
      }
      const int ndj_id = ndj->getId();
      if (filter_wave && used_in_wave[ndj_id] == wave_id) {
        continue;
      }

      // Must be the same color to avoid sharing nets.
      if (useSameColor_ && ndi_color != colors_[ndj_id]) {
        continue;
      }

      // Must be the same size.
      if (useSameSize_
          && (ndi->getWidth() != ndj->getWidth()
              || ndi->getHeight() != ndj->getHeight())) {
        continue;
      }

      // Must be in the same region.
      if (ndj->getGroupId() != ndi->getGroupId()) {
        continue;
      }

      // Must span the same number of rows and also be voltage compatible.
      if (ndi->getBottomPower() != ndj->getBottomPower()
          || ndi->getTopPower() != ndj->getTopPower()
          || spanned_i != std::lround(ndj->getHeight().v / singleRowHeight)) {
        continue;
      }

      out_neighbours.push_back(ndj);
    }

    if (static_cast<int>(out_neighbours.size()) >= maxProblemSize_) {
      break;
    }

    // Add more bins to the queue if we have not yet collected enough cells.
    if (currPtr->i > 0) {
      Q.push(grid_[currPtr->i - 1][currPtr->j]);
    }
    if (currPtr->i + 1 < dimW_) {
      Q.push(grid_[currPtr->i + 1][currPtr->j]);
    }
    if (currPtr->j > 0) {
      Q.push(grid_[currPtr->i][currPtr->j - 1]);
    }
    if (currPtr->j + 1 < dimH_) {
      Q.push(grid_[currPtr->i][currPtr->j + 1]);
    }
  }
  return true;
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::solveMatch()
{
  if (neighbours_.size() <= 1) {
    return;
  }
  const std::vector<Node*>& nodes = neighbours_;
  const int nNodes = static_cast<int>(nodes.size());
  const int nSpots = nNodes;

  // Original position of cells.
  std::vector<std::pair<DbuX, DbuY>> pos(nNodes);
  // Original segment assignment of cells.
  std::vector<std::vector<DetailedSeg*>> seg(nNodes);
  for (int i = 0; i < nNodes; ++i) {
    Node* ndi = nodes[i];
    pos[i] = std::make_pair(ndi->getLeft(), ndi->getBottom());
    seg[i] = mgrPtr_->getReverseCellToSegs(ndi->getId());
  }

  lemon::ListDigraph g;
  std::vector<lemon::ListDigraph::Node> nodeForCell(nNodes);
  std::vector<lemon::ListDigraph::Node> nodeForSpot(nNodes);
  for (int i = 0; i < nNodes; ++i) {
    nodeForCell[i] = g.addNode();
    nodeForSpot[i] = g.addNode();
  }
  lemon::ListDigraph::Node supplyNode = g.addNode();
  lemon::ListDigraph::Node demandNode = g.addNode();

  lemon::ListDigraph::ArcMap<int> l_i(g);
  lemon::ListDigraph::ArcMap<int> u_i(g);
  lemon::ListDigraph::ArcMap<int> c_i(g);
  std::map<lemon::ListDigraph::Arc, std::pair<int, int>> reverseMap;

  std::vector<OtherPinBox> edge_boxes;
  constexpr int kIntMax = std::numeric_limits<int>::max();
  constexpr int kIntMin = std::numeric_limits<int>::min();
  const int max_disp_x = mgrPtr_->getMaxDisplacementX();
  const int max_disp_y = mgrPtr_->getMaxDisplacementY();

  for (int i = 0; i < nNodes; ++i) {
    lemon::ListDigraph::Arc arc_sv = g.addArc(supplyNode, nodeForCell[i]);
    l_i[arc_sv] = 0;
    u_i[arc_sv] = 1;
    c_i[arc_sv] = 0;

    lemon::ListDigraph::Arc arc_vt = g.addArc(nodeForSpot[i], demandNode);
    l_i[arc_vt] = 0;
    u_i[arc_vt] = 1;
    c_i[arc_vt] = 0;

    const Node* ndi = nodes[i];
    const int half_w = ndi->getWidth().v / 2;
    const int half_h = ndi->getHeight().v / 2;
    const int orig_left = ndi->getOrigLeft().v;
    const int orig_bot = ndi->getOrigBottom().v;

    if (obj_ == DetailedMis::Hpwl) {
      edge_boxes.clear();
      const int num_node_pins = ndi->getNumPins();
      edge_boxes.reserve(num_node_pins);
      for (int pi = 0; pi < num_node_pins; ++pi) {
        const Edge* edi = ndi->getPins()[pi]->getEdge();
        const int npins = edi->getNumPins();
        if (npins <= 1 || npins > skipEdgesLargerThanThis_) {
          continue;
        }
        OtherPinBox ob{kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin};
        for (int pj = 0; pj < npins; ++pj) {
          const Pin* pinj = edi->getPins()[pj];
          const Node* ndj = pinj->getNode();
          if (ndj == ndi) {
            const int ox = pinj->getOffsetX().v;
            const int oy = pinj->getOffsetY().v;
            ob.self_ox_min = std::min(ob.self_ox_min, ox);
            ob.self_ox_max = std::max(ob.self_ox_max, ox);
            ob.self_oy_min = std::min(ob.self_oy_min, oy);
            ob.self_oy_max = std::max(ob.self_oy_max, oy);
          } else {
            const int x = ndj->getCenterX().v + pinj->getOffsetX().v;
            const int y = ndj->getCenterY().v + pinj->getOffsetY().v;
            ob.other_xmin = std::min(ob.other_xmin, x);
            ob.other_xmax = std::max(ob.other_xmax, x);
            ob.other_ymin = std::min(ob.other_ymin, y);
            ob.other_ymax = std::max(ob.other_ymax, y);
          }
        }
        edge_boxes.push_back(ob);
      }
    }

    for (int j = 0; j < nSpots; ++j) {
      if (i != j) {
        if (std::abs(pos[j].first.v - orig_left) > max_disp_x) {
          continue;
        }
        if (std::abs(pos[j].second.v - orig_bot) > max_disp_y) {
          continue;
        }
      }

      uint64_t icost = 0;
      if (obj_ == DetailedMis::Hpwl) {
        const int xi = pos[j].first.v + half_w;
        const int yi = pos[j].second.v + half_h;
        for (const OtherPinBox& ob : edge_boxes) {
          const int xmin = std::min(ob.other_xmin, xi + ob.self_ox_min);
          const int xmax = std::max(ob.other_xmax, xi + ob.self_ox_max);
          const int ymin = std::min(ob.other_ymin, yi + ob.self_oy_min);
          const int ymax = std::max(ob.other_ymax, yi + ob.self_oy_max);
          if (xmax >= xmin && ymax >= ymin) {
            icost += static_cast<uint64_t>(xmax - xmin)
                     + static_cast<uint64_t>(ymax - ymin);
          }
        }
      } else {
        icost = getDisp(ndi, pos[j].first, pos[j].second);
      }

      lemon::ListDigraph::Arc arc_vu = g.addArc(nodeForCell[i], nodeForSpot[j]);
      l_i[arc_vu] = 0;
      u_i[arc_vu] = 1;
      c_i[arc_vu] = icost > static_cast<uint64_t>(kIntMax)
                        ? kIntMax
                        : static_cast<int>(icost);
      reverseMap[arc_vu] = std::make_pair(i, j);
    }
  }

  lemon::Preflow<lemon::ListDigraph> preflow(g, u_i, supplyNode, demandNode);
  preflow.run();
  const int maxFlow = preflow.flowValue();
  if (maxFlow != nNodes) {
    return;
  }

  lemon::NetworkSimplex<lemon::ListDigraph> mincost(g);
  mincost.lowerMap(l_i);
  mincost.upperMap(u_i);
  mincost.costMap(c_i);
  mincost.stSupply(supplyNode, demandNode, maxFlow);
  if (mincost.run() != lemon::NetworkSimplex<lemon::ListDigraph>::OPTIMAL) {
    return;
  }

  lemon::ListDigraph::ArcMap<int> flow(g);
  mincost.flowMap(flow);
  Journal journal(mgrPtr_->getGrid(), mgrPtr_);
  for (lemon::ListDigraph::ArcMap<int>::ItemIt it(flow); it != lemon::INVALID;
       ++it) {
    if (g.target(it) != demandNode && g.source(it) != supplyNode
        && mincost.flow(it) != 0) {
      auto it1 = reverseMap.find(it);
      if (reverseMap.end() == it1) {
        mgrPtr_->internalError("Unable to interpret flow during matching");
      }
      const int i = it1->second.first;
      const int j = it1->second.second;
      Node* ndi = nodes[i];
      const Node* ndj = nodes[j];
      const int spanned_i = arch_->getCellHeightInRows(ndi);
      const int spanned_j = arch_->getCellHeightInRows(ndj);

      if (ndi != ndj) {
        if (spanned_i != spanned_j || ndi->getWidth() != ndj->getWidth()
            || ndi->getHeight() != ndj->getHeight()) {
          mgrPtr_->internalError("Unable to interpret flow during matching");
        }
        std::vector<DetailedSeg*>& old_segs = seg[i];
        if (spanned_i != static_cast<int>(old_segs.size())) {
          mgrPtr_->internalError("Unable to interpret flow during matching");
        }
        std::vector<int> old_seg_ids;
        old_seg_ids.reserve(old_segs.size());
        for (const DetailedSeg* segPtr : old_segs) {
          const int segId = segPtr->getSegId();
          old_seg_ids.push_back(segId);
          mgrPtr_->removeCellFromSegment(ndi, segId);
        }

        mgrPtr_->eraseFromGrid(ndi);
        ndi->setLeft(DbuX{pos[j].first});
        ndi->setBottom(pos[j].second);
        mgrPtr_->paintInGrid(ndi);

        const std::vector<DetailedSeg*>& new_segs = seg[j];
        if (spanned_i != static_cast<int>(new_segs.size())) {
          mgrPtr_->internalError("Unable to interpret flow during matching");
        }
        std::vector<int> new_seg_ids;
        new_seg_ids.reserve(new_segs.size());
        for (const DetailedSeg* segPtr : new_segs) {
          const int segId = segPtr->getSegId();
          new_seg_ids.push_back(segId);
          mgrPtr_->addCellToSegment(ndi, segId);
        }
        MoveCellAction action(ndi,
                              pos[i].first,
                              pos[i].second,
                              pos[j].first,
                              pos[j].second,
                              true,
                              old_seg_ids,
                              new_seg_ids);
        journal.addAction(action);
      }
    }
  }
  bool viol = false;
  for (const auto* node : nodes) {
    if (mgrPtr_->hasPlacementViolation(node)) {
      viol = true;
      break;
    }
  }
  if (viol) {
    journal.undo();
    journal.clear();
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::computeMatchAssignment(
    const std::vector<Node*>& nodes,
    const std::vector<std::pair<DbuX, DbuY>>& pos,
    std::vector<int>& assign) const
{
  assign.clear();
  const int nNodes = static_cast<int>(nodes.size());
  if (nNodes <= 1) {
    return;
  }

  std::vector<int64_t> cost(static_cast<size_t>(nNodes) * nNodes,
                            kForbiddenLapCost);
  std::vector<OtherPinBox> edge_boxes;
  const int max_disp_x = mgrPtr_->getMaxDisplacementX();
  const int max_disp_y = mgrPtr_->getMaxDisplacementY();
  constexpr int kIntMax = std::numeric_limits<int>::max();
  constexpr int kIntMin = std::numeric_limits<int>::min();

  int64_t identity_cost = 0;
  for (int i = 0; i < nNodes; ++i) {
    const Node* ndi = nodes[i];
    const int half_w = ndi->getWidth().v / 2;
    const int half_h = ndi->getHeight().v / 2;
    const int orig_left = ndi->getOrigLeft().v;
    const int orig_bot = ndi->getOrigBottom().v;

    if (obj_ == DetailedMis::Hpwl) {
      edge_boxes.clear();
      const int num_node_pins = ndi->getNumPins();
      edge_boxes.reserve(num_node_pins);
      for (int pi = 0; pi < num_node_pins; ++pi) {
        const Edge* edi = ndi->getPins()[pi]->getEdge();
        const int npins = edi->getNumPins();
        if (npins <= 1 || npins > skipEdgesLargerThanThis_) {
          continue;
        }
        OtherPinBox ob{kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin,
                       kIntMax,
                       kIntMin};
        for (int pj = 0; pj < npins; ++pj) {
          const Pin* pinj = edi->getPins()[pj];
          const Node* ndj = pinj->getNode();
          if (ndj == ndi) {
            const int ox = pinj->getOffsetX().v;
            const int oy = pinj->getOffsetY().v;
            ob.self_ox_min = std::min(ob.self_ox_min, ox);
            ob.self_ox_max = std::max(ob.self_ox_max, ox);
            ob.self_oy_min = std::min(ob.self_oy_min, oy);
            ob.self_oy_max = std::max(ob.self_oy_max, oy);
          } else {
            const int x = ndj->getCenterX().v + pinj->getOffsetX().v;
            const int y = ndj->getCenterY().v + pinj->getOffsetY().v;
            ob.other_xmin = std::min(ob.other_xmin, x);
            ob.other_xmax = std::max(ob.other_xmax, x);
            ob.other_ymin = std::min(ob.other_ymin, y);
            ob.other_ymax = std::max(ob.other_ymax, y);
          }
        }
        edge_boxes.push_back(ob);
      }
    }

    int64_t* row = cost.data() + static_cast<size_t>(i) * nNodes;
    for (int j = 0; j < nNodes; ++j) {
      if (i != j) {
        if (std::abs(pos[j].first.v - orig_left) > max_disp_x) {
          continue;
        }
        if (std::abs(pos[j].second.v - orig_bot) > max_disp_y) {
          continue;
        }
      }

      uint64_t icost = 0;
      if (obj_ == DetailedMis::Hpwl) {
        const int xi = pos[j].first.v + half_w;
        const int yi = pos[j].second.v + half_h;
        for (const OtherPinBox& ob : edge_boxes) {
          const int xmin = std::min(ob.other_xmin, xi + ob.self_ox_min);
          const int xmax = std::max(ob.other_xmax, xi + ob.self_ox_max);
          const int ymin = std::min(ob.other_ymin, yi + ob.self_oy_min);
          const int ymax = std::max(ob.other_ymax, yi + ob.self_oy_max);
          if (xmax >= xmin && ymax >= ymin) {
            icost += static_cast<uint64_t>(xmax - xmin)
                     + static_cast<uint64_t>(ymax - ymin);
          }
        }
      } else {
        icost = getDisp(ndi, pos[j].first, pos[j].second);
      }

      const int64_t clamped = icost > static_cast<uint64_t>(kIntMax)
                                  ? static_cast<int64_t>(kIntMax)
                                  : static_cast<int64_t>(icost);
      row[j] = clamped;
      if (i == j) {
        identity_cost += clamped;
      }
    }
  }

  if (!solveLapHungarian(nNodes, cost.data(), kForbiddenLapCost, assign)) {
    assign.clear();
    return;
  }

  int64_t opt_cost = 0;
  bool any_moved = false;
  for (int i = 0; i < nNodes; ++i) {
    opt_cost += cost[static_cast<size_t>(i) * nNodes + assign[i]];
    if (assign[i] != i) {
      any_moved = true;
    }
  }
  if (!any_moved || opt_cost >= identity_cost) {
    assign.clear();
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
void DetailedMis::applyMatchAssignment(
    const std::vector<Node*>& nodes,
    const std::vector<std::pair<DbuX, DbuY>>& pos,
    const std::vector<int>& assign)
{
  if (assign.empty()) {
    return;
  }
  const int nNodes = static_cast<int>(nodes.size());

  // Snapshot segment assignments before mutating segments.
  std::vector<std::vector<DetailedSeg*>> seg(nNodes);
  for (int i = 0; i < nNodes; ++i) {
    seg[i] = mgrPtr_->getReverseCellToSegs(nodes[i]->getId());
  }

  // Pass 1: validate and remove all moving cells from old segments and grid
  // so no cell overwrites another moving cell's pixels before erasure.
  std::vector<std::vector<int>> old_seg_ids(nNodes);
  for (int i = 0; i < nNodes; ++i) {
    const int j = assign[i];
    if (i == j) {
      continue;
    }
    Node* ndi = nodes[i];
    const Node* ndj = nodes[j];
    const int spanned_i = arch_->getCellHeightInRows(ndi);
    const int spanned_j = arch_->getCellHeightInRows(ndj);
    if (spanned_i != spanned_j || ndi->getWidth() != ndj->getWidth()
        || ndi->getHeight() != ndj->getHeight()
        || spanned_i != static_cast<int>(seg[i].size())
        || spanned_i != static_cast<int>(seg[j].size())) {
      mgrPtr_->internalError("Unable to interpret flow during matching");
    }
    old_seg_ids[i].reserve(seg[i].size());
    for (const DetailedSeg* segPtr : seg[i]) {
      const int segId = segPtr->getSegId();
      old_seg_ids[i].push_back(segId);
      mgrPtr_->removeCellFromSegment(ndi, segId);
    }
    mgrPtr_->eraseFromGrid(ndi);
  }

  // Pass 2: place all moving cells into their new positions, grid, and
  // segments, recording journal actions for rollback on DRC violations.
  Journal journal(mgrPtr_->getGrid(), mgrPtr_);
  for (int i = 0; i < nNodes; ++i) {
    const int j = assign[i];
    if (i == j) {
      continue;
    }
    Node* ndi = nodes[i];
    ndi->setLeft(DbuX{pos[j].first});
    ndi->setBottom(pos[j].second);
    mgrPtr_->paintInGrid(ndi);

    std::vector<int> new_seg_ids;
    new_seg_ids.reserve(seg[j].size());
    for (const DetailedSeg* segPtr : seg[j]) {
      const int segId = segPtr->getSegId();
      new_seg_ids.push_back(segId);
      mgrPtr_->addCellToSegment(ndi, segId);
    }
    MoveCellAction action(ndi,
                          pos[i].first,
                          pos[i].second,
                          pos[j].first,
                          pos[j].second,
                          true,
                          old_seg_ids[i],
                          new_seg_ids);
    journal.addAction(action);
  }

  bool viol = false;
  for (const auto* node : nodes) {
    if (mgrPtr_->hasPlacementViolation(node)) {
      viol = true;
      break;
    }
  }
  if (viol) {
    journal.undo();
    journal.clear();
  }
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
uint64_t DetailedMis::getDisp(const Node* ndi, DbuX xi, DbuY yi) const
{
  // Compute displacement of cell ndi if placed at (xi,y1) from its orig pos.
  const DbuX dx = abs(xi - ndi->getOrigLeft());
  const DbuY dy = abs(yi - ndi->getOrigBottom());
  return dx.v + dy.v;
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////
uint64_t DetailedMis::getHpwl(const Node* ndi, DbuX xi, DbuY yi) const
{
  // Compute the HPWL of nets connected to ndi assuming ndi is at the
  // specified (xi,yi).

  uint64_t hpwl = 0;
  for (int pi = 0; pi < ndi->getNumPins(); pi++) {
    const Pin* pini = ndi->getPins()[pi];

    const Edge* edi = pini->getEdge();

    const int npins = edi->getNumPins();
    if (npins <= 1 || npins > skipEdgesLargerThanThis_) {
      continue;
    }
    odb::Rect box;
    box.mergeInit();
    for (int pj = 0; pj < edi->getNumPins(); pj++) {
      const Pin* pinj = edi->getPins()[pj];

      const Node* ndj = pinj->getNode();

      const DbuX x = (ndj == ndi) ? (xi + pinj->getOffsetX())
                                  : (ndj->getCenterX() + pinj->getOffsetX());
      const DbuY y = (ndj == ndi) ? (yi + pinj->getOffsetY())
                                  : (ndj->getCenterY() + pinj->getOffsetY());

      box.merge(odb::Point(x.v, y.v));
    }
    if (box.xMax() >= box.xMin() && box.yMax() >= box.yMin()) {
      hpwl += (box.dx() + box.dy());
    }
  }

  return hpwl;
}

}  // namespace dpl
