// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

#include "db/drObj/drPin.h"
#include "db/tech/frLayer.h"
#include "dr/FlexDR.h"
#include "dr/FlexGridGraph.h"
#include "dr/FlexMazeTypes.h"
#include "dr/FlexWavefront.h"
#include "dr/WatermarkCost.h"
#include "drt-global.h"
#include "frBaseTypes.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

using odb::dbTechLayerDir;

namespace drt {
const int debugMazeIter = std::numeric_limits<int>::max();

void FlexGridGraph::printExpansion(const FlexWavefrontGrid& currGrid,
                                   const std::string& keyword)
{
  auto dir = currGrid.getLastDir();
  auto gridX = currGrid.x();
  auto gridY = currGrid.y();
  auto gridZ = currGrid.z();
  dir = (frDirEnum) (OPPOSITEDIR - (int) dir);
  bool gridCost = hasGridCost(gridX, gridY, gridZ, dir);
  bool apCost = hasApCost(gridX, gridY, gridZ, dir);
  bool drcCost = hasRouteShapeCostAdj(gridX, gridY, gridZ, dir, false);
  bool markerCost = hasMarkerCostAdj(gridX, gridY, gridZ, dir);
  bool shapeCost = hasFixedShapeCostAdj(gridX, gridY, gridZ, dir, false);
  bool blockCost = isBlocked(gridX, gridY, gridZ, dir);
  bool guideCost = hasGuide(gridX, gridY, gridZ, dir);
  frCoord edgeLength = getEdgeLength(gridX, gridY, gridZ, dir);
  odb::Point pt;
  getPoint(pt, currGrid.x(), currGrid.y());
  dump_file_ << fmt::format(
      "{} {} pt {} cost {} pathCost {} lastDir {} estCost {} gridX {} gridY "
      "{} ",
      keyword,
      currGrid.z(),
      pt,
      currGrid.getCost(),
      currGrid.getPathCost(),
      currGrid.getLastDir(),
      currGrid.getCost() - currGrid.getPathCost(),
      gridX,
      gridY);
  dump_file_ << fmt::format(
      "gridCost {} apCost {} drcCost {} markerCost {} shapeCost {} blockCost "
      "{} "
      "guideCost {} edgeLength {} ",
      gridCost,
      apCost,
      drcCost,
      markerCost,
      shapeCost,
      blockCost,
      guideCost,
      edgeLength);
  dump_file_ << fmt::format("id {}\n", curr_id_);
  dump_file_.flush();
}

FlexGridGraph::SearchDstInfo FlexGridGraph::makeSearchDstInfo(
    const FlexMazeIdx& dstMazeIdx1,
    const FlexMazeIdx& dstMazeIdx2) const
{
  SearchDstInfo info;
  info.dstX1 = xCoords_[dstMazeIdx1.x()];
  info.dstY1 = yCoords_[dstMazeIdx1.y()];
  info.dstX2 = xCoords_[dstMazeIdx2.x()];
  info.dstY2 = yCoords_[dstMazeIdx2.y()];
  info.dstZHeight1 = zHeights_[dstMazeIdx1.z()];
  info.dstZHeight2 = zHeights_[dstMazeIdx2.z()];
  if (dstMazeIdx1.z() == dstMazeIdx2.z()) {
    info.dstZ = dstMazeIdx1.z();
    const frLayerNum layerNum = (info.dstZ + 1) * 2;
    const frLayer* layer = getTech()->getLayer(layerNum);
    if (!router_cfg_->USENONPREFTRACKS || layer->isUnidirectional()) {
      const bool isH = layer->isHorizontal();
      if (isH && dstMazeIdx1.y() == dstMazeIdx2.y()) {
        info.checkForbiddenH = true;
      } else if (!isH && dstMazeIdx1.x() == dstMazeIdx2.x()) {
        info.checkForbiddenV = true;
      }
      if (info.checkForbiddenH || info.checkForbiddenV) {
        info.belowBottom = (layerNum - 2 < router_cfg_->BOTTOM_ROUTING_LAYER);
        info.aboveTop = (layerNum + 2 > getTech()->getTopLayerNum());
        info.forbiddenCostMult
            = (drWorker_->getDRIter() >= 3 ? 2 * ggMarkerCost_ : 2 * ggDRCCost_);
      }
    }
  }
  return info;
}

void FlexGridGraph::expand(FlexWavefrontGrid& currGrid,
                           const frMIdx currIdx,
                           const frDirEnum dir,
                           const frMIdx nextX,
                           const frMIdx nextY,
                           const frMIdx nextZ,
                           const frMIdx nextIdx,
                           const SearchDstInfo& dstInfo,
                           const odb::Point& centerPt,
                           const bool route_with_jumpers,
                           std::optional<FlexWavefrontGrid>* inline_grid)
{
  const frMIdx currX = currGrid.x();
  const frMIdx currY = currGrid.y();
  const frMIdx currZ = currGrid.z();
  frCoord edgeLength = 0;
  switch (dir) {
    case frDirEnum::E:
      edgeLength = xCoords_[nextX] - xCoords_[currX];
      break;
    case frDirEnum::W:
      edgeLength = xCoords_[currX] - xCoords_[nextX];
      break;
    case frDirEnum::N:
      edgeLength = yCoords_[nextY] - yCoords_[currY];
      break;
    case frDirEnum::S:
      edgeLength = yCoords_[currY] - yCoords_[nextY];
      break;
    case frDirEnum::U:
      edgeLength = zHeights_[nextZ] - zHeights_[currZ];
      break;
    case frDirEnum::D:
      edgeLength = zHeights_[currZ] - zHeights_[nextZ];
      break;
    case frDirEnum::UNKNOWN:
      break;
  }

  // get cost
  const frCost nextEstCost
      = getEstCost(nextX, nextY, nextZ, dstInfo, dir, edgeLength);
  const frCost nextPathCost = getNextPathCost(
      currGrid, dir, currIdx, nextIdx, edgeLength, route_with_jumpers);
  const frCoord currDist = std::abs(xCoords_[nextX] - centerPt.x())
                           + std::abs(yCoords_[nextY] - centerPt.y());

  // vlength calculation
  frCoord currVLengthX = 0;
  frCoord currVLengthY = 0;
  currGrid.getVLength(currVLengthX, currVLengthY);
  frCoord nextVLengthX = currVLengthX;
  frCoord nextVLengthY = currVLengthY;
  bool nextIsPrevViaUp = currGrid.isPrevViaUp();
  const bool isVia = (dir == frDirEnum::U || dir == frDirEnum::D);
  if (isVia) {
    nextVLengthX = 0;
    nextVLengthY = 0;
    nextIsPrevViaUp = (dir == frDirEnum::D);  // up via if current path goes down
  } else if (currVLengthX != std::numeric_limits<frCoord>::max()
             && currVLengthY != std::numeric_limits<frCoord>::max()) {
    if (dir == frDirEnum::W || dir == frDirEnum::E) {
      nextVLengthX += edgeLength;
    } else {
      nextVLengthY += edgeLength;
    }
  }

  // tlength calculation
  frCoord nextTLength;
  if (isVia) {
    nextTLength = std::numeric_limits<frCoord>::max();
  } else {
    const frDirEnum lastDir = currGrid.getLastDir();
    if (lastDir != frDirEnum::UNKNOWN && lastDir != dir) {
      nextTLength = edgeLength;
    } else {
      nextTLength = currGrid.getTLength();
      if (nextTLength != std::numeric_limits<frCoord>::max()) {
        nextTLength += edgeLength;
      }
    }
  }

  FlexWavefrontGrid nextWavefrontGrid(
      nextX,
      nextY,
      nextZ,
      nextVLengthX,
      nextVLengthY,
      nextIsPrevViaUp,
      nextTLength,
      currDist,
      nextPathCost,
      wrong_way_watermark_multiplier_ != 1.0f
          ? addWatermarkCosts(nextPathCost, nextEstCost)
          : nextPathCost + nextEstCost,
      currGrid.getBackTraceBuffer(),
      currIdx);
  if (currGrid.getSrcTaperBox()
      && currGrid.getSrcTaperBox()->contains(nextX, nextY, nextZ)) {
    nextWavefrontGrid.setSrcTaperBox(currGrid.getSrcTaperBox());
  }
  // update wavefront buffer
  const frDirEnum tailDir = nextWavefrontGrid.shiftAddBuffer(dir);
  const auto enqueue = [&]() {
    if (debug_) {
      ++curr_id_;
      printExpansion(nextWavefrontGrid, "Pushing");
    }
    if (inline_grid != nullptr) {
      *inline_grid = nextWavefrontGrid;
    } else {
      wavefront_.push(nextWavefrontGrid);
    }
  };
  // commit grid prev direction if needed
  if (tailDir != frDirEnum::UNKNOWN) {
    // The two buffered steps from the child lead through currGrid to its
    // parent, including when either step crosses a layer.
    static_assert(WAVEFRONTBUFFERSIZE == 2);
    const frMIdx tailFlatIdx = currGrid.getParentIdx();
    const frDirEnum prevTailDir = getPrevAstarNodeDirIdx(tailFlatIdx);
    if (prevTailDir == frDirEnum::UNKNOWN || prevTailDir == tailDir) {
      setPrevAstarNodeDirIdx(tailFlatIdx, tailDir);
      enqueue();
    }
  } else {
    enqueue();
  }
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "Creating " << nextWavefrontGrid.x() << " "
              << nextWavefrontGrid.y() << " " << nextWavefrontGrid.z()
              << " coords: " << xCoords_[nextWavefrontGrid.x()] << " "
              << yCoords_[nextWavefrontGrid.y()] << " cost "
              << nextWavefrontGrid.getCost() << " g "
              << nextWavefrontGrid.getPathCost() << "\n";
  }
}

void FlexGridGraph::expandWavefront(
    FlexWavefrontGrid& currGrid,
    const frMIdx currIdx,
    const SearchDstInfo& dstInfo,
    const odb::Point& centerPt,
    const bool route_with_jumpers,
    std::optional<FlexWavefrontGrid>& inline_grid)
{
  // Equal heap keys are interchangeable for ordinary nets. For NDR nets
  // the source taper box can differ between equal keys and affect later cost.
  const auto straight = (!ndr_ && !debug_ && !graphics_) ? currGrid.getLastDir()
                                                         : frDirEnum::UNKNOWN;
  for (const auto dir : frDirEnumAll) {
    frMIdx nextX, nextY, nextZ, nextIdx;
    if (isExpandable(currGrid, currIdx, dir, nextX, nextY, nextZ, nextIdx)) {
      expand(currGrid,
             currIdx,
             dir,
             nextX,
             nextY,
             nextZ,
             nextIdx,
             dstInfo,
             centerPt,
             route_with_jumpers,
             dir == straight ? &inline_grid : nullptr);
    }
  }
  // All siblings have committed their backtrace and entered the heap in the
  // usual expansion order. Carry only a strictly better straight continuation.
  if (inline_grid && !wavefront_.beatsTop(*inline_grid)) {
    wavefront_.push(*inline_grid);
    inline_grid.reset();
  }
}

frCost FlexGridGraph::getEstCost(const frMIdx nextX,
                                 const frMIdx nextY,
                                 const frMIdx nextZ,
                                 const SearchDstInfo& dstInfo,
                                 const frDirEnum dir,
                                 const frCoord edgeLength) const
{
  const frCoord sx = xCoords_[nextX];
  const frCoord sy = yCoords_[nextY];
  const frCoord sz = zHeights_[nextZ];

  frCoord minCostX = 0;
  if (sx < dstInfo.dstX1) {
    minCostX = dstInfo.dstX1 - sx;
  } else if (sx > dstInfo.dstX2) {
    minCostX = sx - dstInfo.dstX2;
  }

  frCoord minCostY = 0;
  if (sy < dstInfo.dstY1) {
    minCostY = dstInfo.dstY1 - sy;
  } else if (sy > dstInfo.dstY2) {
    minCostY = sy - dstInfo.dstY2;
  }

  frCoord minCostZ = 0;
  if (sz < dstInfo.dstZHeight1) {
    minCostZ = dstInfo.dstZHeight1 - sz;
  } else if (sz > dstInfo.dstZHeight2) {
    minCostZ = sz - dstInfo.dstZHeight2;
  }

  int bendCnt = 0;
  if (dir != frDirEnum::UNKNOWN) {
    if (minCostX && dir != frDirEnum::E && dir != frDirEnum::W) {
      ++bendCnt;
    }
    if (minCostY && dir != frDirEnum::S && dir != frDirEnum::N) {
      ++bendCnt;
    }
    if (minCostZ && dir != frDirEnum::U && dir != frDirEnum::D) {
      ++bendCnt;
    }
  }

  frCost forbiddenPenalty = 0;
  if (nextZ == dstInfo.dstZ) {
    if (dstInfo.checkForbiddenH) {
      const frCoord gap = std::abs(sy - dstInfo.dstY1);
      if (gap
          && (dstInfo.belowBottom
              || getTech()->isVia2ViaForbiddenLen(
                  nextZ - 1, false, false, false, gap, ndr_))
          && (dstInfo.aboveTop
              || getTech()->isVia2ViaForbiddenLen(
                  nextZ + 1, true, true, false, gap, ndr_))) {
        forbiddenPenalty = dstInfo.forbiddenCostMult * edgeLength;
      }
    } else if (dstInfo.checkForbiddenV) {
      const frCoord gap = std::abs(sx - dstInfo.dstX1);
      if (gap
          && (dstInfo.belowBottom
              || getTech()->isVia2ViaForbiddenLen(
                  nextZ - 1, false, false, true, gap, ndr_))
          && (dstInfo.aboveTop
              || getTech()->isVia2ViaForbiddenLen(
                  nextZ + 1, true, true, true, gap, ndr_))) {
        forbiddenPenalty = dstInfo.forbiddenCostMult * edgeLength;
      }
    }
  }
  return (minCostX + minCostY + minCostZ + bendCnt + forbiddenPenalty);
}

frDirEnum FlexGridGraph::getLastDir(const uint8_t buffer) const
{
  return static_cast<frDirEnum>(buffer & FlexWavefrontGrid::kDirMask);
}

void FlexGridGraph::getNextGrid(frMIdx& gridX,
                                frMIdx& gridY,
                                frMIdx& gridZ,
                                const frDirEnum dir) const
{
  switch (dir) {
    case frDirEnum::E:
      ++gridX;
      break;
    case frDirEnum::S:
      --gridY;
      break;
    case frDirEnum::W:
      --gridX;
      break;
    case frDirEnum::N:
      ++gridY;
      break;
    case frDirEnum::U:
      ++gridZ;
      break;
    case frDirEnum::D:
      --gridZ;
      break;
    case frDirEnum::UNKNOWN:
      break;
  }
}

void FlexGridGraph::getPrevGrid(frMIdx& gridX,
                                frMIdx& gridY,
                                frMIdx& gridZ,
                                const frDirEnum dir) const
{
  switch (dir) {
    case frDirEnum::E:
      --gridX;
      break;
    case frDirEnum::S:
      ++gridY;
      break;
    case frDirEnum::W:
      ++gridX;
      break;
    case frDirEnum::N:
      --gridY;
      break;
    case frDirEnum::U:
      --gridZ;
      break;
    case frDirEnum::D:
      ++gridZ;
      break;
    case frDirEnum::UNKNOWN:
      break;
  }
}

frCost FlexGridGraph::getNextPathCost(const FlexWavefrontGrid& currGrid,
                                      const frDirEnum dir,
                                      const frMIdx currIdx,
                                      const frMIdx dstIdx,
                                      const frCoord edgeLength,
                                      const bool route_with_jumpers) const
{
  // One test per expansion decides which arithmetic the whole step uses.
  if (wrong_way_watermark_multiplier_ != 1.0f) {
    return getNextPathCostImpl<true>(
        currGrid, dir, currIdx, dstIdx, edgeLength, route_with_jumpers);
  }
  return getNextPathCostImpl<false>(
      currGrid, dir, currIdx, dstIdx, edgeLength, route_with_jumpers);
}

template <bool kWatermark>
frCost FlexGridGraph::getNextPathCostImpl(const FlexWavefrontGrid& currGrid,
                                          const frDirEnum dir,
                                          const frMIdx currIdx,
                                          const frMIdx dstIdx,
                                          const frCoord edgeLength,
                                          const bool route_with_jumpers) const
{
  // The ordinary path keeps the router's 32-bit unsigned arithmetic exactly;
  // the watermark path widens so a saturated edge cannot wrap the total.
  using Cost = std::conditional_t<kWatermark, uint64_t, frCost>;
  const frMIdx gridZ = currGrid.z();
  Cost nextPathCost = currGrid.getPathCost();
  // bending cost
  const frDirEnum currDir = currGrid.getLastDir();

  if (currDir != dir && currDir != frDirEnum::UNKNOWN) {
    // original
    ++nextPathCost;
  }

  // via2viaForbiddenLen enablement
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    frCoord currVLengthX = 0;
    frCoord currVLengthY = 0;
    currGrid.getVLength(currVLengthX, currVLengthY);
    const bool isCurrViaUp = (dir == frDirEnum::U);
    const bool prevViaDown = !currGrid.isPrevViaUp();
    bool isForbiddenVia2Via = false;
    // check only y
    if (currVLengthX == 0 && currVLengthY > 0) {
      isForbiddenVia2Via = getTech()->isVia2ViaForbiddenLen(
          gridZ, prevViaDown, !isCurrViaUp, false, currVLengthY, ndr_);
      // check only x
    } else if (currVLengthX > 0 && currVLengthY == 0) {
      isForbiddenVia2Via = getTech()->isVia2ViaForbiddenLen(
          gridZ, prevViaDown, !isCurrViaUp, true, currVLengthX, ndr_);
      // check both x and y
    } else {
      if (getTech()->isVia2ViaPRL(
              gridZ, prevViaDown, !isCurrViaUp, false, currVLengthY)
          || getTech()->isVia2ViaPRL(
              gridZ, prevViaDown, !isCurrViaUp, true, currVLengthX)) {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(
                  gridZ, prevViaDown, !isCurrViaUp, false, currVLengthY, ndr_)
              || getTech()->isVia2ViaForbiddenLen(
                  gridZ, prevViaDown, !isCurrViaUp, true, currVLengthX, ndr_);
      } else {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(
                  gridZ, prevViaDown, !isCurrViaUp, false, currVLengthY, ndr_)
              && getTech()->isVia2ViaForbiddenLen(
                  gridZ, prevViaDown, !isCurrViaUp, true, currVLengthX, ndr_);
      }
    }

    if (isForbiddenVia2Via) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenVia2Via\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        }
      }
    }
  }

  // via2turn forbidden len enablement
  if (currDir != frDirEnum::UNKNOWN && currDir != dir) {
    bool isForbiddenTLen = false;
    // next dir is a via
    if (dir == frDirEnum::U || dir == frDirEnum::D) {
      const bool isTLengthViaUp = (dir == frDirEnum::U);
      // if there was a turn before
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        const frCoord tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        const frCoord tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
      // curr is a planar turn
    } else {
      const bool isTLengthViaUp = currGrid.isPrevViaUp();
      frCoord tLength = std::numeric_limits<frCoord>::max();
      frCoord tLengthDummy = 0;
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        currGrid.getVLength(tLength, tLengthDummy);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        currGrid.getVLength(tLengthDummy, tLength);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
    }
    if (isForbiddenTLen) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenTLen\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        }
      }
    }
  }
  nextPathCost += getCostsImpl<kWatermark>(gridZ,
                                           dir,
                                           currIdx,
                                           dstIdx,
                                           edgeLength,
                                           useNDRCosts(currGrid),
                                           route_with_jumpers);

  if constexpr (kWatermark) {
    // A saturated watermark edge must not wrap when added to the path.
    return saturateWatermarkCost(nextPathCost);
  } else {
    return nextPathCost;
  }
}

frCost FlexGridGraph::getCosts(frMIdx gridX,
                               frMIdx gridY,
                               frMIdx gridZ,
                               frDirEnum dir,
                               frLayer* /*layer*/,
                               bool considerNDR,
                               bool route_with_jumpers) const
{
  const frMIdx currIdx = getIdx(gridX, gridY, gridZ);
  frMIdx dstX = gridX;
  frMIdx dstY = gridY;
  frMIdx dstZ = gridZ;
  getNextGrid(dstX, dstY, dstZ, dir);
  const frMIdx dstIdx = getIdx(dstX, dstY, dstZ);
  const frCoord edgeLength = getEdgeLength(gridX, gridY, gridZ, dir);
  if (wrong_way_watermark_multiplier_ != 1.0f) {
    return getCostsImpl<true>(
        gridZ, dir, currIdx, dstIdx, edgeLength, considerNDR, route_with_jumpers);
  }
  return getCostsImpl<false>(
      gridZ, dir, currIdx, dstIdx, edgeLength, considerNDR, route_with_jumpers);
}

template <bool kWatermark>
frCost FlexGridGraph::getCostsImpl(const frMIdx gridZ,
                                   const frDirEnum dir,
                                   const frMIdx currIdx,
                                   const frMIdx dstIdx,
                                   const frCoord edgeLength,
                                   const bool considerNDR,
                                   const bool route_with_jumpers) const
{
  // Edge flags live at the lower endpoint (currIdx for E/N/U, dstIdx for W/S/D),
  // while planar costs and guides belong to dstIdx.
  const bool isLowerSrc
      = (dir == frDirEnum::E || dir == frDirEnum::N || dir == frDirEnum::U);
  const Node& edge = nodes_[isLowerSrc ? currIdx : dstIdx];

  bool gridCost;
  bool apCost;
  bool blockCost = false;
  if (dir == frDirEnum::E || dir == frDirEnum::W) {
    gridCost = edge.hasGridCostEast;
    apCost = edge.hasApCostEast;
    blockCost = edge.isBlockedEast;
  } else if (dir == frDirEnum::N || dir == frDirEnum::S) {
    gridCost = edge.hasGridCostNorth;
    apCost = edge.hasApCostNorth;
    blockCost = edge.isBlockedNorth;
  } else {
    gridCost = edge.hasGridCostUp;
    apCost = edge.hasApCostUp;
    blockCost
        = (dir == frDirEnum::U || dir == frDirEnum::D) && edge.isBlockedUp;
  }

  if constexpr (!kWatermark) {
    if (!considerNDR && !route_with_jumpers && !blockCost && guides_[dstIdx]) {
      const Node& dst = nodes_[dstIdx];
      const auto penalties
          = dir == frDirEnum::U || dir == frDirEnum::D
                ? (edge.routeShapeCostVia | edge.markerCostVia
                   | edge.fixedShapeCostVia)
                : (dst.routeShapeCostPlanar | dst.markerCostPlanar
                   | dst.fixedShapeCostPlanarHorz
                   | dst.fixedShapeCostPlanarVert);
      if (penalties == 0) {
        return edgeLength
               + (gridCost || apCost ? router_cfg_->GRIDCOST * edgeLength : 0);
      }
    }
  }

  bool drcCost;
  bool markerCost;
  bool shapeCost;
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    drcCost
        = edge.routeShapeCostVia || (considerNDR && edge.routeShapeCostViaNDR);
    markerCost = edge.markerCostVia;
    shapeCost = !edge.overrideShapeCostVia
                && (edge.fixedShapeCostVia
                    || (considerNDR && edge.fixedShapeCostViaNDR));
  } else {
    const Node& dst = nodes_[dstIdx];
    drcCost = dst.routeShapeCostPlanar
              || (considerNDR && dst.routeShapeCostPlanarNDR);
    markerCost = dst.markerCostPlanar;
    if (dir == frDirEnum::W || dir == frDirEnum::E) {
      shapeCost = dst.fixedShapeCostPlanarHorz
                  || (considerNDR && dst.fixedShapeCostPlanarHorzNDR);
    } else {
      shapeCost = dst.fixedShapeCostPlanarVert
                  || (considerNDR && dst.fixedShapeCostPlanarVertNDR);
    }
  }
  const bool guideCost = guides_[dstIdx] != 0;

  // increase cost when a net has jumper
  const frUInt4 jumper_cost = route_with_jumpers ? 10 : 1;

  if constexpr (!kWatermark) {
    return edgeLength
           + (gridCost || apCost ? router_cfg_->GRIDCOST * edgeLength : 0)
           + (drcCost ? ggDRCCost_ * edgeLength : 0)
           + (markerCost ? ggMarkerCost_ * edgeLength : 0)
           + (shapeCost ? ggFixedShapeCost_ * edgeLength : 0)
           + (blockCost ? static_cast<frCost>(zBlockCost_[gridZ]) : 0)
           + (!guideCost ? (router_cfg_->GUIDECOST * jumper_cost) * edgeLength
                         : 0);
  } else {
    uint64_t gridCostVal = (gridCost || apCost)
                               ? uint64_t{router_cfg_->GRIDCOST} * edgeLength
                               : 0;
    if (isWrongWayEdge(gridZ, dir)) {
      gridCostVal
          = scaledWatermarkCost(uint64_t{router_cfg_->GRIDCOST} * edgeLength,
                                wrong_way_watermark_multiplier_);
    }
    const uint64_t cost
        = static_cast<uint64_t>(edgeLength) + gridCostVal
          + (drcCost ? uint64_t{ggDRCCost_} * edgeLength : 0)
          + (markerCost ? uint64_t{ggMarkerCost_} * edgeLength : 0)
          + (shapeCost ? uint64_t{ggFixedShapeCost_} * edgeLength : 0)
          + (blockCost ? zBlockCost_[gridZ] : 0)
          + (!guideCost
                 ? uint64_t{router_cfg_->GUIDECOST} * jumper_cost * edgeLength
                 : 0);
    return saturateWatermarkCost(cost);
  }
}

bool FlexGridGraph::useNDRCosts(const FlexWavefrontGrid& p) const
{
  if (ndr_) {
    if (p.getSrcTaperBox()
        && p.getSrcTaperBox()->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    if (dstTaperBox_ && dstTaperBox_->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    return true;
  }
  return false;
}

frMIdx FlexGridGraph::getLowerBoundIndex(const frVector<frCoord>& tracks,
                                         frCoord v) const
{
  return std::ranges::lower_bound(tracks, v) - tracks.begin();
}

frMIdx FlexGridGraph::getUpperBoundIndex(const frVector<frCoord>& tracks,
                                         frCoord v) const
{
  auto it = std::ranges::upper_bound(tracks, v);
  if (it == tracks.end()) {
    it = std::prev(it);
  }
  return it - tracks.begin();
}

bool FlexGridGraph::isExpandable(const FlexWavefrontGrid& currGrid,
                                 const frMIdx currIdx,
                                 const frDirEnum dir,
                                 frMIdx& nextX,
                                 frMIdx& nextY,
                                 frMIdx& nextZ,
                                 frMIdx& nextIdx) const
{
  // Reject immediately if stepping back in the opposite direction (no memory
  // access).
  if (static_cast<int>(currGrid.getLastDir()) + static_cast<int>(dir)
      == OPPOSITEDIR) {
    return false;
  }

  nextX = currGrid.x();
  nextY = currGrid.y();
  nextZ = currGrid.z();
  switch (dir) {
    case frDirEnum::E:
      if (!nodes_[currIdx].hasEastEdge) {
        return false;
      }
      ++nextX;
      nextIdx = currIdx + xStride_[nextZ];
      break;
    case frDirEnum::W:
      if (nextX == 0) {
        return false;
      }
      --nextX;
      nextIdx = currIdx - xStride_[nextZ];
      if (!nodes_[nextIdx].hasEastEdge) {
        return false;
      }
      break;
    case frDirEnum::N:
      if (!nodes_[currIdx].hasNorthEdge) {
        return false;
      }
      ++nextY;
      nextIdx = currIdx + yStride_[nextZ];
      break;
    case frDirEnum::S:
      if (nextY == 0) {
        return false;
      }
      --nextY;
      nextIdx = currIdx - yStride_[nextZ];
      if (!nodes_[nextIdx].hasNorthEdge) {
        return false;
      }
      break;
    case frDirEnum::U:
      if (!nodes_[currIdx].hasUpEdge) {
        return false;
      }
      ++nextZ;
      nextIdx = getIdx(nextX, nextY, nextZ);
      break;
    case frDirEnum::D:
      if (nextZ == 0) {
        return false;
      }
      --nextZ;
      nextIdx = getIdx(nextX, nextY, nextZ);
      if (!nodes_[nextIdx].hasUpEdge) {
        return false;
      }
      break;
    case frDirEnum::UNKNOWN:
      return false;
  }

  if (isSrcIdx(nextIdx)
      || getPrevAstarNodeDirIdx(nextIdx) != frDirEnum::UNKNOWN) {
    return false;
  }
  if (ndr_) {
    frCoord halfWidth = (frCoord) zLayers_[currGrid.z()]->getWidth() / 2;
    if (ndr_->getWidth(currGrid.z()) > 2 * halfWidth && !isSrcIdx(currIdx)) {
      halfWidth = ndr_->getWidth(currGrid.z()) / 2;
      // if the expansion goes parallel to a die border and the wire goes out of
      // the die box, forbid expansion
      if (dir == frDirEnum::N || dir == frDirEnum::S) {
        if (xCoords_[currGrid.x()] - halfWidth < dieBox_.xMin()
            || xCoords_[currGrid.x()] + halfWidth > dieBox_.xMax()) {
          return false;
        }
      } else if (dir == frDirEnum::E || dir == frDirEnum::W) {
        if (yCoords_[currGrid.y()] - halfWidth < dieBox_.yMin()
            || yCoords_[currGrid.y()] + halfWidth > dieBox_.yMax()) {
          return false;
        }
      }
    }
  }

  return true;
}

void FlexGridGraph::traceBackPath(const FlexWavefrontGrid& currGrid,
                                  std::vector<FlexMazeIdx>& path,
                                  std::vector<FlexMazeIdx>& root,
                                  FlexMazeIdx& ccMazeIdx1,
                                  FlexMazeIdx& ccMazeIdx2) const
{
  frDirEnum prevDir = frDirEnum::UNKNOWN, currDir = frDirEnum::UNKNOWN;
  int currX = currGrid.x(), currY = currGrid.y(), currZ = currGrid.z();
  // pop content in buffer
  uint8_t backTraceBuffer = currGrid.getBackTraceBuffer();
  for (int i = 0; i < WAVEFRONTBUFFERSIZE; ++i) {
    // current grid is src
    if (isSrc(currX, currY, currZ)) {
      break;
    }
    // get last direction
    currDir = getLastDir(backTraceBuffer);
    backTraceBuffer >>= DIRBITSIZE;
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    root.emplace_back(currX, currY, currZ);
    // push point to path
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // trace back according to grid prev dir
  while (!isSrc(currX, currY, currZ)) {
    // get last direction
    currDir = getPrevAstarNodeDir({currX, currY, currZ});
    root.emplace_back(currX, currY, currZ);
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // add final path to src, only add when path exists; no path exists (src =
  // dst)
  if (!path.empty()) {
    path.emplace_back(currX, currY, currZ);
  }
  for (auto& mi : path) {
    ccMazeIdx1.set(std::min(ccMazeIdx1.x(), mi.x()),
                   std::min(ccMazeIdx1.y(), mi.y()),
                   std::min(ccMazeIdx1.z(), mi.z()));
    ccMazeIdx2.set(std::max(ccMazeIdx2.x(), mi.x()),
                   std::max(ccMazeIdx2.y(), mi.y()),
                   std::max(ccMazeIdx2.z(), mi.z()));
  }
}

MazeSearchStatus FlexGridGraph::search(
    std::vector<FlexMazeIdx>& connComps,
    drPin* nextPin,
    std::vector<FlexMazeIdx>& path,
    FlexMazeIdx& ccMazeIdx1,
    FlexMazeIdx& ccMazeIdx2,
    const odb::Point& centerPt,
    std::map<FlexMazeIdx, frBox3D*>& mazeIdx2TaperBox,
    bool route_with_jumpers)
{
  if (debug_) {
    dump_file_.open("expansions.dump");
  }
  curr_id_ = 1;
  ++probe_searches_;
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "INIT search: target pin " << nextPin->getName()
              << "\nsource points:\n";
    for (auto& idx : connComps) {
      std::cout << idx.x() << " " << idx.y() << " " << idx.z()
                << " coords: " << xCoords_[idx.x()] << " " << yCoords_[idx.y()]
                << "\n";
    }
  }
  // prep nextPinBox
  frMIdx xDim, yDim, zDim;
  getDim(xDim, yDim, zDim);
  FlexMazeIdx dstMazeIdx1(xDim - 1, yDim - 1, zDim - 1);
  FlexMazeIdx dstMazeIdx2(0, 0, 0);
  for (auto& ap : nextPin->getAccessPatterns()) {
    FlexMazeIdx mi = ap->getMazeIdx();
    dstMazeIdx1.set(std::min(dstMazeIdx1.x(), mi.x()),
                    std::min(dstMazeIdx1.y(), mi.y()),
                    std::min(dstMazeIdx1.z(), mi.z()));
    dstMazeIdx2.set(std::max(dstMazeIdx2.x(), mi.x()),
                    std::max(dstMazeIdx2.y(), mi.y()),
                    std::max(dstMazeIdx2.z(), mi.z()));
  }
  const SearchDstInfo dstInfo = makeSearchDstInfo(dstMazeIdx1, dstMazeIdx2);

  wavefront_.cleanup();
  // init wavefront
  for (auto& idx : connComps) {
    const frMIdx flatIdx = getIdx(idx.x(), idx.y(), idx.z());
    if (isDstIdx(flatIdx)) {
      path.emplace_back(idx.x(), idx.y(), idx.z());
      return MazeSearchStatus::kFound;
    }
    const frCoord currDist = std::abs(xCoords_[idx.x()] - centerPt.x())
                             + std::abs(yCoords_[idx.y()] - centerPt.y());
    FlexWavefrontGrid currGrid(
        idx.x(),
        idx.y(),
        idx.z(),
        std::numeric_limits<frCoord>::max(),
        std::numeric_limits<frCoord>::max(),
        true,
        std::numeric_limits<frCoord>::max(),
        currDist,
        0,
        getEstCost(
            idx.x(), idx.y(), idx.z(), dstInfo, frDirEnum::UNKNOWN, 0));
    if (ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS) {
      auto it = mazeIdx2TaperBox.find(idx);
      if (it != mazeIdx2TaperBox.end()) {
        currGrid.setSrcTaperBox(it->second);
      }
    }
    if (debug_) {
      ++curr_id_;
      printExpansion(currGrid, "Pushing");
    }
    wavefront_.push(currGrid);
  }
  std::optional<FlexWavefrontGrid> inline_grid;
  while (inline_grid || !wavefront_.empty()) {
    auto currGrid = inline_grid ? *inline_grid : wavefront_.popTop();
    inline_grid.reset();
    if (debug_) {
      printExpansion(currGrid, "Popping");
    }
    // A detached worker's result is never written back (runGridWorkersAhead).
    if (drWorker_->pollCancelAfterAstarPop()) {
      return MazeSearchStatus::kCancelled;
    }
    ++probe_pops_;
    const frMIdx currIdx = getIdx(currGrid.x(), currGrid.y(), currGrid.z());
    if (getPrevAstarNodeDirIdx(currIdx) != frDirEnum::UNKNOWN) {
      continue;
    }
    if (graphics_) {
      graphics_->searchNode(this, currGrid);
    }
    if (drWorker_->getDRIter() >= debugMazeIter) {
      std::cout << "Expanding " << currGrid.x() << " " << currGrid.y() << " "
                << currGrid.z() << " coords: " << xCoords_[currGrid.x()] << " "
                << yCoords_[currGrid.y()] << " cost " << currGrid.getCost()
                << " g " << currGrid.getPathCost() << "\n";
    }
    if (isDstIdx(currIdx)) {
      traceBackPath(currGrid, path, connComps, ccMazeIdx1, ccMazeIdx2);
      return MazeSearchStatus::kFound;
    }
    // expand and update wavefront
    expandWavefront(
        currGrid, currIdx, dstInfo, centerPt, route_with_jumpers, inline_grid);
  }
  return MazeSearchStatus::kNoPath;
}

}  // namespace drt
