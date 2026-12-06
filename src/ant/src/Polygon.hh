// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2020-2025, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "AntennaCheckerImpl.hh"
#include "ant/AntennaChecker.hh"
#include "boost/functional/hash.hpp"
#include "boost/polygon/polygon.hpp"
#include "odb/PtrSetMap.h"
#include "odb/db.h"
#include "odb/geom.h"

namespace ant {

namespace gtl = boost::polygon;

using Polygon = gtl::polygon_90_data<int>;
using PolygonSet = std::vector<Polygon>;
using Polygon90Set = gtl::polygon_90_set_data<int>;
using Rect90 = gtl::rectangle_data<int>;
using Point = gtl::polygon_traits<Polygon>::point_type;

struct GraphNode
{
  int id{0};
  bool is_via{false};
  bool is_rect{false};
  int64_t area{0};
  odb::Rect bbox;
  Polygon pol;
  std::vector<int> low_adj;
  std::shared_ptr<const std::vector<odb::dbITerm*>> gates;
  GraphNode() = default;
  GraphNode(int id, bool is_via, const Polygon& pol);
};

class LayerNodeIndex
{
 public:
  LayerNodeIndex() = default;
  explicit LayerNodeIndex(const GraphNodes& nodes);

  void findIntersections(const Polygon& pol,
                         const odb::Rect& pol_bbox,
                         bool pol_is_rect,
                         std::vector<int>& out) const;
  void findRectIntersections(const odb::Rect& rect,
                             std::vector<int>& out) const;

 private:
  struct Entry
  {
    int x_min;
    int x_max;
    int y_min;
    int y_max;
    int idx;
  };
  const GraphNodes* nodes_{nullptr};
  std::vector<Entry> sorted_;
  std::vector<int> prefix_max_x_;
};

Polygon rectToPolygon(const odb::Rect& rect);
void wiresToPolygonSetMap(
    odb::dbWire* wires,
    odb::PtrMap<odb::dbTechLayer, Polygon90Set>& set_by_layer);
// Adds the shapes of db_net's pins to its routed metal.  A pin's own metal
// is antenna area: LEF gives a pin's metal area as its shape plus its
// ANTENNAPARTIALMETALAREA (LEF/DEF 5.8, p. 144), and the area values in LEF
// leave the pin out because the router counts it (Appendix C, p. 1079).
// A block pin without a partial area on a layer is the exception: its
// shape there is often an abstract of the block, not its metal, so only the
// routed metal over it counts.
void addPinShapes(odb::dbNet* db_net,
                  odb::PtrMap<odb::dbTechLayer, Polygon90Set>& set_by_layer);

}  // namespace ant
