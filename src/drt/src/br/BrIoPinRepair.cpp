// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BrIoPinRepair.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <set>
#include <utility>
#include <vector>

#include "br/BrIoPinArea.h"
#include "db/obj/frBTerm.h"
#include "db/obj/frBlock.h"
#include "db/obj/frMarker.h"
#include "db/obj/frNet.h"
#include "db/obj/frShape.h"
#include "db/obj/frVia.h"
#include "db/tech/frConstraint.h"
#include "db/tech/frLayer.h"
#include "db/tech/frTechObject.h"
#include "db/tech/frViaDef.h"
#include "drt-global.h"
#include "frBaseTypes.h"
#include "frDesign.h"
#include "frRegionQuery.h"
#include "gc/FlexGC.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt::br {
namespace {

Box toBox(const odb::Rect& box)
{
  return {box.xMin(), box.yMin(), box.xMax(), box.yMax()};
}

// Compare the real rule checker with and without a prospective patch.
// initPA0 reads the existing design; addPAObj adds only the candidate to
// the checker's temporary polygons. The routed design is unchanged.
bool patchClean(frDesign* design,
                utl::Logger* logger,
                RouterConfiguration* router_cfg,
                frNet* net,
                frPatchWire& patch,
                std::set<MarkerId>& resolved)
{
  odb::Rect drc_box;
  odb::Rect ext_box;
  patch.getBBox().bloat(router_cfg->DRCSAFEDIST, drc_box);
  patch.getBBox().bloat(router_cfg->MTSAFEDIST, ext_box);
  std::set<MarkerId> before;
  std::set<MarkerId> after;
  resolved.clear();
  for (const bool candidate : {false, true}) {
    FlexGCWorker checker(design->getTech(), logger, router_cfg);
    checker.setDrcBox(drc_box);
    checker.setExtBox(ext_box);
    checker.initPA0(design);
    if (candidate) {
      checker.addPAObj(&patch, net);
    }
    checker.initPA1();
    checker.setTargetNet(net);
    checker.main();
    for (const auto& marker : checker.getMarkers()) {
      const MarkerId key{marker->getBBox(),
                         marker->getLayerNum(),
                         marker->getConstraint(),
                         marker->getSrcs()};
      if (candidate && !before.contains(key)) {
        return false;
      }
      if (!candidate) {
        before.insert(key);
      } else {
        after.insert(key);
      }
    }
  }
  for (const MarkerId& key : before) {
    if (!after.contains(key)) {
      resolved.insert(key);
    }
  }
  return true;
}

struct LayerMetal
{
  std::vector<Box> pieces;
  std::vector<odb::Point> anchors;
};

LayerMetal layerMetal(const frNet* net, const frLayerNum layer)
{
  LayerMetal result;
  // Surviving via origins first, then surviving wire ends.
  for (const auto& via : net->getVias()) {
    const frViaDef* def = via->getViaDef();
    if (def->getLayer1Num() == layer) {
      result.pieces.push_back(toBox(via->getLayer1BBox()));
      result.anchors.push_back(via->getOrigin());
    }
    if (def->getLayer2Num() == layer) {
      result.pieces.push_back(toBox(via->getLayer2BBox()));
      result.anchors.push_back(via->getOrigin());
    }
  }
  for (const auto& shape : net->getShapes()) {
    if (shape->typeId() != frcPathSeg || shape->getLayerNum() != layer) {
      continue;
    }
    const auto* seg = static_cast<const frPathSeg*>(shape.get());
    result.pieces.push_back(toBox(seg->getBBox()));
    const auto [begin, end] = seg->getPoints();
    result.anchors.push_back(begin);
    result.anchors.push_back(end);
  }
  for (const auto& patch : net->getPatchWires()) {
    if (patch->getLayerNum() == layer) {
      result.pieces.push_back(toBox(patch->getBBox()));
    }
  }
  return result;
}

std::set<MarkerId> localMarkers(frDesign* design,
                                utl::Logger* logger,
                                RouterConfiguration* cfg,
                                const odb::Rect& box)
{
  odb::Rect drc, ext;
  box.bloat(cfg->DRCSAFEDIST, drc);
  box.bloat(cfg->MTSAFEDIST, ext);
  FlexGCWorker checker(design->getTech(), logger, cfg);
  checker.setDrcBox(drc);
  checker.setExtBox(ext);
  checker.init(design);
  checker.main();
  std::set<MarkerId> ids;
  for (const auto& m : checker.getMarkers()) {
    if (m->getBBox().intersects(drc)) {
      ids.insert(
          {m->getBBox(), m->getLayerNum(), m->getConstraint(), m->getSrcs()});
    }
  }
  return ids;
}

// Check a substitution on the actual routing and restore it unless it
// removes the requested marker without creating any new local markers.
bool tryVia(frDesign* design,
            utl::Logger* logger,
            RouterConfiguration* cfg,
            frVia* via,
            const frViaDef* alt,
            const MarkerId& target)
{
  const auto* old = via->getViaDef();
  const frVia replacement(alt, via->getOrigin());
  odb::Rect box = via->getBBox();
  box.merge(replacement.getBBox());
  box.merge(target.box);
  auto replace = [&](const frViaDef* def) {
    design->getRegionQuery()->removeDRObj(via);
    via->setViaDef(def);
    design->getRegionQuery()->addDRObj(via);
  };
  const auto before = localMarkers(design, logger, cfg, box);
  if (!before.contains(target)) {
    return false;
  }
  replace(alt);
  const auto after = localMarkers(design, logger, cfg, box);
  if (!after.contains(target)
      && std::ranges::includes(before, after, std::less<>{})) {
    return true;
  }
  replace(old);
  return false;
}

// Only bridge an existing gap or extend metal on an existing
// connection. Commit candidates only after checking the exact polygon.
bool tryFill(frDesign* design,
             utl::Logger* logger,
             RouterConfiguration* cfg,
             frNet* net,
             const MarkerId& target)
{
  const auto layer = target.lNum;
  auto* tech_layer = design->getTech()->getLayer(layer);
  frCoord width = tech_layer->getWidth();
  if (net->hasNDR() && layer >= 2) {
    width = std::max(width, net->getNondefaultRule()->getWidth(layer / 2 - 1));
  }
  const frCoord grid
      = std::max<frCoord>(1, design->getTech()->getManufacturingGrid());
  const auto& box = target.box;
  if (width <= 0 || box.maxDXDY() > 6 * width) {
    return false;
  }
  const auto metal = layerMetal(net, layer);
  if (metal.anchors.empty()) {
    return false;
  }
  const auto center = box.center();
  const auto anchor
      = *std::ranges::min_element(metal.anchors, {}, [&](const odb::Point& p) {
          return odb::Point::manhattanDistance(p, center);
        });
  if (odb::Point::manhattanDistance(anchor, center) > 4 * width) {
    return false;
  }
  const auto type = target.con->typeId();
  std::vector<odb::Rect> candidates;
  if (type == frConstraintTypeEnum::frcNonSufficientMetalConstraint) {
    odb::Rect pad;
    odb::Rect(anchor, anchor).bloat(width / 2, pad);
    candidates.push_back(pad);
  } else if (type == frConstraintTypeEnum::frcAreaConstraint) {
    auto* area = tech_layer->getAreaConstraint();
    if (!area || area->getMinArea() <= 0) {
      return false;
    }
    // Try both one-sided extensions as well as a centred one. In a via
    // stack the nearest foreign wire often blocks only one side.
    const int64_t count = (area->getMinArea() + int64_t{width} * grid - 1)
                          / (int64_t{width} * grid);
    const frCoord length = std::max<frCoord>(width, count * grid);
    const frCoord half = width / 2;
    // Between two close neighbors the legal extension can be asymmetric
    // without fitting entirely on either side of the vias.
    const frCoord quarter = (length - width) / (4 * grid) * grid;
    for (bool horizontal :
         {tech_layer->isHorizontal(), !tech_layer->isHorizontal()}) {
      for (frCoord back : {length / (2 * grid) * grid,
                           half,
                           length - half,
                           half + quarter,
                           length - half - quarter}) {
        const frCoord front = length - back;
        const odb::Rect candidate(anchor.x() - (horizontal ? back : half),
                                  anchor.y() - (horizontal ? half : back),
                                  anchor.x() + (horizontal ? front : half),
                                  anchor.y() + (horizontal ? half : front));
        if (std::ranges::find(candidates, candidate) == candidates.end()) {
          candidates.push_back(candidate);
        }
      }
    }
  } else {
    // Prefer the actual gap. A narrow overlap may require extending
    // the fill into one of the two touching pieces.
    candidates.push_back(box);
    const int dx = std::max(0, width - box.dx());
    const int dy = std::max(0, width - box.dy());
    for (int sx : {0, dx}) {
      for (int sy : {0, dy}) {
        odb::Rect extra(box.xMin() - sx,
                        box.yMin() - sy,
                        box.xMax() + dx - sx,
                        box.yMax() + dy - sy);
        if (std::ranges::find(candidates, extra) == candidates.end()) {
          candidates.push_back(extra);
        }
      }
    }
  }
  for (const auto& rect : candidates) {
    if (rect.minDXDY() <= 0
        || !design->getTopBlock()->getDieBox().contains(rect)
        || rect.xMin() % grid || rect.xMax() % grid || rect.yMin() % grid
        || rect.yMax() % grid) {
      continue;
    }
    auto patch = std::make_unique<frPatchWire>();
    patch->setLayerNum(layer);
    patch->setOrigin(anchor);
    odb::Rect offset = rect;
    offset.moveDelta(-anchor.x(), -anchor.y());
    patch->setOffsetBox(offset);
    odb::Rect region = rect;
    region.merge(box);
    const auto before = localMarkers(design, logger, cfg, region);
    if (!before.contains(target)) {
      return false;
    }
    auto* obj = patch.get();
    net->addPatchWire(std::move(patch));
    design->getRegionQuery()->addDRObj(obj);
    const auto after = localMarkers(design, logger, cfg, region);
    if (!after.contains(target)
        && std::ranges::includes(before, after, std::less<>{})) {
      return true;
    }
    design->getRegionQuery()->removeDRObj(obj);
    net->removePatchWire(obj);
  }
  return false;
}

}  // namespace

int repairMarkers(frDesign* design,
                  utl::Logger* logger,
                  RouterConfiguration* cfg,
                  const std::list<std::unique_ptr<frMarker>>& markers)
{
  int fills = 0;
  int swaps = 0;
  int attempts = 0;
  for (const auto& marker : markers) {
    const MarkerId target{marker->getBBox(),
                          marker->getLayerNum(),
                          marker->getConstraint(),
                          marker->getSrcs()};
    const auto type = target.con->typeId();
    using C = frConstraintTypeEnum;
    const bool spacing = type == C::frcSpacingConstraint
                         || type == C::frcSpacingTablePrlConstraint
                         || type == C::frcSpacingTableTwConstraint;
    const bool cut = type == C::frcCutSpacingConstraint;
    const bool metal = type == C::frcNonSufficientMetalConstraint
                       || type == C::frcAreaConstraint;
    if ((!spacing && !cut && !metal) || ++attempts > 512) {
      continue;
    }
    for (auto* src : target.srcs) {
      if (src->typeId() != frcNet) {
        continue;
      }
      auto* net = static_cast<frNet*>(src);
      if (net->isSpecial() || net->isFixed() || net->isFake()
          || (net->hasNDR() && type != C::frcAreaConstraint)
          || !net->hasInitialRouting()) {
        continue;
      }
      if ((metal || spacing) && target.srcs.size() == 1
          && tryFill(design, logger, cfg, net, target)) {
        net->setModified(true);
        ++fills;
        break;
      }
      if (!cut && !(spacing && target.srcs.size() == 2)) {
        continue;
      }
      bool repaired = false;
      for (auto& via : net->getVias()) {
        const auto* old = via->getViaDef();
        if ((cut
             && (!old->isMultiCut() || old->getCutLayerNum() != target.lNum))
            || (!cut && old->getLayer1Num() != target.lNum
                && old->getLayer2Num() != target.lNum)
            || !via->getBBox().intersects(target.box)) {
          continue;
        }
        const auto* layer = design->getTech()->getLayer(old->getCutLayerNum());
        for (const auto* alt : layer->getViaDefs()) {
          if (alt == old || alt->isMultiCut()
              || alt->getLayer1Num() != old->getLayer1Num()
              || alt->getLayer2Num() != old->getLayer2Num()
              || alt->getLayer1Figs().size() != 1
              || alt->getLayer2Figs().size() != 1
              || alt->getCutFigs().size() != 1
              || alt->getCutLayerNum() != old->getCutLayerNum()
              || !alt->getCutShapeBox().overlaps(odb::Point(0, 0))
              || !alt->getLayer1ShapeBox().overlaps(odb::Point(0, 0))
              || !alt->getLayer2ShapeBox().overlaps(odb::Point(0, 0))) {
            continue;
          }
          if (tryVia(design, logger, cfg, via.get(), alt, target)) {
            net->setModified(true);
            ++swaps;
            repaired = true;
            break;
          }
        }
        if (repaired) {
          break;
        }
      }
      if (repaired) {
        break;
      }
    }
  }
  logger->report(
      "BonnRoute marker repair: {} markers, {} patches, {} via substitutions.",
      markers.size(),
      fills,
      swaps);
  return fills + swaps;
}

void repairIoPinArea(frDesign* design,
                     utl::Logger* logger,
                     RouterConfiguration* router_cfg)
{
  int64_t components = 0;
  int64_t below = 0;
  int64_t patched = 0;
  const GeoCoord grid
      = std::max<GeoCoord>(1, design->getTech()->getManufacturingGrid());
  const Box die = toBox(design->getTopBlock()->getDieBox());
  for (const auto& owned_net : design->getTopBlock()->getNets()) {
    frNet* net = owned_net.get();
    if (net->isSpecial() || net->isFake() || net->isFixed()
        || net->getType() == odb::dbSigType::POWER
        || net->getType() == odb::dbSigType::GROUND
        || net->getBTerms().empty()) {
      continue;
    }
    std::vector<frRect> pins;
    for (frBTerm* pin : net->getBTerms()) {
      pin->getShapes(pins);
    }
    for (const frRect& pin : pins) {
      const frLayerNum layer_num = pin.getLayerNum();
      frLayer* layer = design->getTech()->getLayer(layer_num);
      frAreaConstraint* area = layer->getAreaConstraint();
      if (area == nullptr || area->getMinArea() <= 0) {
        continue;
      }
      const Box pin_box = toBox(pin.getBBox());
      LayerMetal metal = layerMetal(net, layer_num);
      for (const auto& group : metalOnPinComponents(metal.pieces, pin_box)) {
        components++;
        IoPinPatchRequest request;
        for (const size_t k : group) {
          request.group.push_back(metal.pieces[k]);
        }
        if (unionArea(request.group) >= area->getMinArea()) {
          continue;
        }
        below++;
        request.horizontal = layer->isHorizontal();
        request.half_width = layer->getWidth() / 2;
        request.min_area = area->getMinArea();
        request.grid = grid;
        request.die = die;
        // Try local anchors in survivor order; a rejected extension at one
        // anchor need not prevent a legal extension at another.
        for (const auto& anchor : metal.anchors) {
          if (!pin_box.containsClosed(anchor.x(), anchor.y())
              || !std::ranges::any_of(group, [&](const size_t k) {
                   return metal.pieces[k].containsClosed(anchor.x(),
                                                         anchor.y());
                 })) {
            continue;
          }
          request.anchor = {anchor.x(), anchor.y()};
          std::set<MarkerId> resolved;
          request.legal = [&](const Box& candidate) {
            for (const Box& other : metal.pieces) {
              const GeoCoord prl = std::max<GeoCoord>(
                  0,
                  request.horizontal
                      ? std::min(candidate.xhi, other.xhi)
                            - std::max(candidate.xlo, other.xlo)
                      : std::min(candidate.yhi, other.yhi)
                            - std::max(candidate.ylo, other.ylo));
              const GeoCoord spacing = layer->getMinSpacingValue(
                  std::min(candidate.width(), candidate.height()),
                  std::min(other.width(), other.height()),
                  prl,
                  false);
              if (patchLeavesNarrowGap(candidate, other, spacing)) {
                return false;
              }
            }
            frPatchWire patch;
            patch.setLayerNum(layer_num);
            patch.setOrigin(anchor);
            odb::Rect offset(
                candidate.xlo, candidate.ylo, candidate.xhi, candidate.yhi);
            offset.moveDelta(-anchor.x(), -anchor.y());
            patch.setOffsetBox(offset);
            return patchClean(design, logger, router_cfg, net, patch, resolved);
          };
          const auto candidate = ioPinPatch(request);
          if (!candidate) {
            continue;
          }
          auto patch = std::make_unique<frPatchWire>();
          patch->setLayerNum(layer_num);
          patch->setOrigin(anchor);
          odb::Rect offset(
              candidate->xlo, candidate->ylo, candidate->xhi, candidate->yhi);
          offset.moveDelta(-anchor.x(), -anchor.y());
          patch->setOffsetBox(offset);
          frPatchWire* object = patch.get();
          net->addPatchWire(std::move(patch));
          design->getRegionQuery()->addDRObj(object);
          net->setModified(true);
          // A partial route may still have area markers. Keep the public
          // DRV count consistent with the real checker after an accepted
          // patch removes one of them.
          std::vector<frMarker*> remove;
          for (const auto& marker : design->getTopBlock()->getMarkers()) {
            if (resolved.contains({marker->getBBox(),
                                   marker->getLayerNum(),
                                   marker->getConstraint(),
                                   marker->getSrcs()})) {
              remove.push_back(marker.get());
            }
          }
          for (frMarker* marker : remove) {
            design->getRegionQuery()->removeMarker(marker);
            design->getTopBlock()->removeMarker(marker);
          }
          metal.pieces.push_back(*candidate);
          patched++;
          break;
        }
      }
    }
  }
  logger->info(utl::DRT,
               9263,
               "BonnRoute DR IO pins after FlexDR: {} routed components on "
               "top-level pin shapes, {} below the layer's minimum area "
               "without the pin, {} patched to it.",
               components,
               below,
               patched);
}

}  // namespace drt::br
