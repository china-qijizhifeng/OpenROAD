// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2020-2025, The OpenROAD Authors

#include "Polygon.hh"

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "AntennaCheckerImpl.hh"
#include "boost/polygon/polygon.hpp"
#include "odb/PtrSetMap.h"
#include "odb/db.h"
#include "odb/dbShape.h"
#include "odb/dbTransform.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

namespace ant {

namespace {
constexpr size_t kSpatialIndexThreshold = 32;

inline bool strictOverlap(const odb::Rect& a,
                          const int bx0,
                          const int by0,
                          const int bx1,
                          const int by1)
{
  return a.xMax() > bx0 && a.xMin() < bx1 && a.yMax() > by0 && a.yMin() < by1;
}
}  // namespace

GraphNode::GraphNode(int id, bool is_via, const Polygon& pol)
    : id(id), is_via(is_via), pol(pol)
{
  gtl::rectangle_data<int> ext;
  if (gtl::extents(ext, pol)) {
    bbox = odb::Rect(gtl::xl(ext), gtl::yl(ext), gtl::xh(ext), gtl::yh(ext));
  }
  area = static_cast<int64_t>(gtl::area(pol));
  is_rect = (area > 0
             && area == static_cast<int64_t>(bbox.dx())
                            * static_cast<int64_t>(bbox.dy()));
}

LayerNodeIndex::LayerNodeIndex(const GraphNodes& nodes) : nodes_(&nodes)
{
  if (nodes.size() <= kSpatialIndexThreshold) {
    return;
  }
  sorted_.reserve(nodes.size());
  for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
    const odb::Rect& r = nodes[i]->bbox;
    sorted_.push_back({r.xMin(), r.xMax(), r.yMin(), r.yMax(), i});
  }
  std::sort(sorted_.begin(),
            sorted_.end(),
            [](const Entry& a, const Entry& b) { return a.x_min < b.x_min; });
  prefix_max_x_.resize(sorted_.size());
  int cur_max = sorted_[0].x_max;
  for (size_t i = 0; i < sorted_.size(); ++i) {
    if (sorted_[i].x_max > cur_max) {
      cur_max = sorted_[i].x_max;
    }
    prefix_max_x_[i] = cur_max;
  }
}

void LayerNodeIndex::findIntersections(const Polygon& pol,
                                       const odb::Rect& pol_bbox,
                                       const bool pol_is_rect,
                                       std::vector<int>& out) const
{
  out.clear();
  if (nodes_ == nullptr || nodes_->empty()) {
    return;
  }
  const int qx0 = pol_bbox.xMin() - 1;
  const int qy0 = pol_bbox.yMin() - 1;
  const int qx1 = pol_bbox.xMax() + 1;
  const int qy1 = pol_bbox.yMax() + 1;

  bool has_scaled = false;
  Polygon scaled_pol;
  auto check_exact = [&](const GraphNode& node) -> bool {
    if (pol_is_rect && node.is_rect) {
      return true;
    }
    if (!has_scaled) {
      if (pol_is_rect) {
        scaled_pol = rectToPolygon(odb::Rect(qx0, qy0, qx1, qy1));
      } else {
        using gtl::operators::operator+=;
        PolygonSet obj;
        obj += pol;
        obj += 1;
        if (obj.empty()) {
          return false;
        }
        scaled_pol = std::move(obj[0]);
      }
      has_scaled = true;
    }
    using gtl::operators::operator&;
    return gtl::area(node.pol & scaled_pol) > 0;
  };

  if (sorted_.empty()) {
    const int n = static_cast<int>(nodes_->size());
    for (int i = 0; i < n; ++i) {
      const GraphNode& node = *(*nodes_)[i];
      if (strictOverlap(node.bbox, qx0, qy0, qx1, qy1) && check_exact(node)) {
        out.push_back(i);
      }
    }
    return;
  }

  auto hi_it = std::lower_bound(
      sorted_.begin(),
      sorted_.end(),
      qx1,
      [](const Entry& e, int val) { return e.x_min < val; });
  const int hi = static_cast<int>(hi_it - sorted_.begin());
  for (int j = hi - 1; j >= 0; --j) {
    if (prefix_max_x_[j] <= qx0) {
      break;
    }
    const Entry& e = sorted_[j];
    if (e.x_max > qx0 && e.y_max > qy0 && e.y_min < qy1) {
      const GraphNode& node = *(*nodes_)[e.idx];
      if (check_exact(node)) {
        out.push_back(e.idx);
      }
    }
  }
}

void LayerNodeIndex::findRectIntersections(const odb::Rect& rect,
                                           std::vector<int>& out) const
{
  out.clear();
  if (nodes_ == nullptr || nodes_->empty() || rect.dx() <= 0
      || rect.dy() <= 0) {
    return;
  }
  const int qx0 = rect.xMin() - 1;
  const int qy0 = rect.yMin() - 1;
  const int qx1 = rect.xMax() + 1;
  const int qy1 = rect.yMax() + 1;

  bool has_scaled = false;
  Polygon scaled_pol;
  auto check_exact = [&](const GraphNode& node) -> bool {
    if (node.is_rect) {
      return true;
    }
    if (!has_scaled) {
      scaled_pol = rectToPolygon(odb::Rect(qx0, qy0, qx1, qy1));
      has_scaled = true;
    }
    using gtl::operators::operator&;
    return gtl::area(node.pol & scaled_pol) > 0;
  };

  if (sorted_.empty()) {
    const int n = static_cast<int>(nodes_->size());
    for (int i = 0; i < n; ++i) {
      const GraphNode& node = *(*nodes_)[i];
      if (strictOverlap(node.bbox, qx0, qy0, qx1, qy1) && check_exact(node)) {
        out.push_back(i);
      }
    }
    return;
  }

  auto hi_it = std::lower_bound(
      sorted_.begin(),
      sorted_.end(),
      qx1,
      [](const Entry& e, int val) { return e.x_min < val; });
  const int hi = static_cast<int>(hi_it - sorted_.begin());
  for (int j = hi - 1; j >= 0; --j) {
    if (prefix_max_x_[j] <= qx0) {
      break;
    }
    const Entry& e = sorted_[j];
    if (e.x_max > qx0 && e.y_max > qy0 && e.y_min < qy1) {
      const GraphNode& node = *(*nodes_)[e.idx];
      if (check_exact(node)) {
        out.push_back(e.idx);
      }
    }
  }
}

Polygon rectToPolygon(const odb::Rect& rect)
{
  const Point points[4] = {gtl::construct<Point>(rect.xMin(), rect.yMin()),
                           gtl::construct<Point>(rect.xMin(), rect.yMax()),
                           gtl::construct<Point>(rect.xMax(), rect.yMax()),
                           gtl::construct<Point>(rect.xMax(), rect.yMin())};
  Polygon pol;
  gtl::set_points(pol, points, points + 4);
  return pol;
}

void wiresToPolygonSetMap(
    odb::dbWire* wires,
    odb::PtrMap<odb::dbTechLayer, Polygon90Set>& set_by_layer)
{
  odb::dbShape shape;
  odb::dbWireShapeItr shapes_it;
  std::vector<odb::dbShape> via_boxes;

  // Accumulate all rectangles into polygon_90_set_data so each layer merges
  // in O(S log S) instead of O(S^2 log S) incremental PolygonSet unions.
  for (shapes_it.begin(wires); shapes_it.next(shape);) {
    if (shape.isVia()) {
      // Get three polygon upper_cut - via - lower_cut
      odb::dbShape::getViaBoxes(shape, via_boxes);
      for (const odb::dbShape& box : via_boxes) {
        odb::dbTechLayer* layer = box.getTechLayer();
        const odb::Rect via_rect = box.getBox();
        set_by_layer[layer].insert(gtl::construct<Rect90>(via_rect.xMin(),
                                                          via_rect.yMin(),
                                                          via_rect.xMax(),
                                                          via_rect.yMax()));
      }
    } else {
      odb::dbTechLayer* layer = shape.getTechLayer();
      const odb::Rect wire_rect = shape.getBox();
      set_by_layer[layer].insert(gtl::construct<Rect90>(wire_rect.xMin(),
                                                        wire_rect.yMin(),
                                                        wire_rect.xMax(),
                                                        wire_rect.yMax()));
    }
  }
}

void addPinShapes(odb::dbNet* db_net,
                  odb::PtrMap<odb::dbTechLayer, Polygon90Set>& set_by_layer)
{
  for (odb::dbITerm* iterm : db_net->getITerms()) {
    odb::dbMTerm* mterm = iterm->getMTerm();
    const bool is_block = mterm->getMaster()->getType().isBlock();
    std::vector<std::pair<double, odb::dbTechLayer*>> partial_areas;
    if (is_block) {
      mterm->getPartialMetalArea(partial_areas);
    }
    auto hasPartialArea = [&](const odb::dbTechLayer* layer) {
      return std::ranges::any_of(partial_areas, [&](const auto& entry) {
        return entry.second == nullptr || entry.second == layer;
      });
    };
    const odb::dbTransform transform = iterm->getInst()->getTransform();
    for (odb::dbMPin* mpin : mterm->getMPins()) {
      for (odb::dbBox* box : mpin->getGeometry()) {
        odb::dbTechLayer* tech_layer = box->getTechLayer();
        if (tech_layer == nullptr
            || tech_layer->getType() != odb::dbTechLayerType::ROUTING) {
          continue;
        }
        if (is_block && !hasPartialArea(tech_layer)) {
          continue;
        }
        odb::Rect pin_rect = box->getBox();
        transform.apply(pin_rect);
        set_by_layer[tech_layer].insert(
            gtl::construct<Rect90>(pin_rect.xMin(),
                                   pin_rect.yMin(),
                                   pin_rect.xMax(),
                                   pin_rect.yMax()));
      }
    }
  }
}

}  // namespace ant
