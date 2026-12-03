// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2020-2025, The OpenROAD Authors

#include "DensityFill.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "boost/lexical_cast.hpp"
#include "boost/polygon/polygon.hpp"
#include "graphics.h"
#include "odb/db.h"
#include "odb/dbShape.h"
#include "odb/dbTransform.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"
#include "polygon.h"
#include "utl/Logger.h"

namespace fin {

using utl::FIN;

namespace pt = boost::property_tree;

using odb::dbBlock;
using odb::dbBox;
using odb::dbChip;
using odb::dbDatabase;
using odb::dbFill;
using odb::dbMaster;
using odb::dbMPin;
using odb::dbMTerm;
using odb::dbShape;
using odb::dbTech;
using odb::dbTechLayer;
using odb::dbTechLayerDir;
using odb::dbTechVia;
using odb::dbTransform;
using odb::dbVia;
using odb::dbWire;
using odb::dbWireShapeItr;
using odb::Rect;

// The rules for OPC or non-OPC shapes on a layer from the JSON config
struct DensityFillShapesConfig
{
  // width & height of fill shapes to try (in order)
  std::vector<std::pair<int, int>> shapes;
  int space_to_fill;
  int space_to_non_fill;
  int space_line_end;
};

// The rules for a layer from the JSON config
struct DensityFillLayerConfig
{
  int space_to_outline;
  int num_masks;
  int opc_halo;
  bool has_opc;

  DensityFillShapesConfig opc;
  DensityFillShapesConfig non_opc;
};

static double getValue(pt::ptree& tree)
{
  return boost::lexical_cast<double>(tree.data());
}

static double getValue(const char* key, pt::ptree& tree)
{
  return getValue(tree.get_child(key));
}

////////////////////////////////////////////////////////////////

DensityFill::DensityFill(dbDatabase* db, utl::Logger* logger, bool debug)
    : db_(db), logger_(logger)
{
  if (debug && Graphics::guiActive()) {
    graphics_ = std::make_unique<Graphics>();
  }
}

// must be in the .cpp due to forward decl
DensityFill::~DensityFill() = default;

// Converts the user's JSON configuration file in per layer
// DensityFillLayerConfig objects.
//
// In the configuration you can group layers together that have
// similar rules.  This method expands such groupings into per layer
// values.  It also translates from microns to DBU and layer names
// to dbTechLayer*.
void DensityFill::readAndExpandLayers(dbTech* tech, pt::ptree& tree)
{
  int dbu = tech->getDbUnitsPerMicron();

  auto& layers = tree.get_child("layers");
  for (auto& [name, layer] : layers) {
    DensityFillLayerConfig cfg;
    cfg.space_to_outline = getValue("space_to_outline", layer) * dbu;

    // non-OPC data
    {
      auto& non_opc = layer.get_child("non-opc");
      auto& scfg = cfg.non_opc;
      scfg.space_to_fill = getValue("space_to_fill", non_opc) * dbu;
      scfg.space_to_non_fill = getValue("space_to_non_fill", non_opc) * dbu;
      scfg.space_line_end = 0;  // n/a for non-OPC
      cfg.num_masks = non_opc.get_child("datatype").size();

      auto widths = non_opc.get_child("width");
      auto heights = non_opc.get_child("height");

      std::ranges::transform(widths,
                             heights,
                             std::back_inserter(scfg.shapes),
                             [dbu](auto& w, auto& h) {
                               return std::make_pair(getValue(w.second) * dbu,
                                                     getValue(h.second) * dbu);
                             });
    }

    // OPC data, if any
    auto opc_it = layer.find("opc");
    cfg.has_opc = opc_it != layer.not_found();
    if (cfg.has_opc) {
      auto& opc = layer.get_child("opc");
      auto& scfg = cfg.opc;
      cfg.opc_halo = getValue("halo", opc) * dbu;
      scfg.space_to_fill = getValue("space_to_fill", opc) * dbu;
      scfg.space_to_non_fill = getValue("space_to_non_fill", opc) * dbu;
      if (opc.find("space_line_end") != opc.not_found()) {
        scfg.space_line_end = getValue("space_line_end", opc) * dbu;
      } else {
        scfg.space_line_end = 0;
      }

      auto widths = opc.get_child("width");
      auto heights = opc.get_child("height");

      std::ranges::transform(widths,
                             heights,
                             std::back_inserter(scfg.shapes),
                             [dbu](auto& w, auto& h) {
                               return std::make_pair(getValue(w.second) * dbu,
                                                     getValue(h.second) * dbu);
                             });
    }

    auto it = layer.find("names");
    if (it != layer.not_found()) {
      // Expand names
      for (auto& [name, layer_name] : layer.get_child("names")) {
        auto tech_layer = tech->findLayer(layer_name.data().c_str());
        if (!tech_layer) {
          logger_->error(FIN,
                         1,
                         "Layer {} in names was not found.",
                         layer.get_child("name").data());
        }
        layers_[tech_layer] = cfg;
      }
    } else {
      // No expansion, just a single layer
      auto tech_layer = tech->findLayer(layer.get_child("name").data().c_str());
      if (!tech_layer) {
        logger_->error(
            FIN, 2, "Layer {} not found.", layer.get_child("name").data());
      }
      layers_[tech_layer] = std::move(cfg);
    }
  }
}

void DensityFill::loadConfig(const char* cfg_filename, dbTech* tech)
{
  // Read the json config file using Boost's property_tree
  pt::ptree tree;
  pt::json_parser::read_json(cfg_filename, tree);
  readAndExpandLayers(tech, tree);
}

struct FillRect
{
  int x_lo;
  int y_lo;
  int x_hi;
  int y_hi;
  int mask;
  bool needs_opc;
};

struct LayerFillResult
{
  size_t non_opc_area_count{0};
  size_t opc_area_count{0};
  std::vector<FillRect> non_opc_fills;
  std::vector<FillRect> opc_fills;
};

struct MasterRect
{
  int layer_idx;
  Rect box;
};

struct MasterVia
{
  dbTechVia* via;
  Rect box;
};

struct MasterLayerShapes
{
  std::vector<MasterRect> rects;
  std::vector<MasterVia> vias;
};

// Collect all non-fill shapes across all configured layers in a single ODB
// traversal (wires, special wires, instance pins/OBS, and fill obstructions).
static std::vector<std::vector<Rectangle>> collectNonFills(
    dbBlock* block,
    const std::vector<dbTechLayer*>& active_layers,
    const std::vector<int>& layer_max_space,
    const Rect& fill_bounds)
{
  const size_t num_active = active_layers.size();
  std::vector<std::vector<Rectangle>> buckets(num_active);
  if (num_active == 0) {
    return buckets;
  }

  int max_layer_num = 0;
  for (dbTechLayer* layer : active_layers) {
    max_layer_num = std::max(max_layer_num, layer->getNumber());
  }
  std::vector<int> layer_to_idx(max_layer_num + 1, -1);
  for (size_t i = 0; i < num_active; ++i) {
    layer_to_idx[active_layers[i]->getNumber()] = static_cast<int>(i);
  }

  struct ClipBounds
  {
    int64_t x_lo;
    int64_t y_lo;
    int64_t x_hi;
    int64_t y_hi;
  };
  std::vector<ClipBounds> clips(num_active);
  for (size_t i = 0; i < num_active; ++i) {
    const int64_t pad = layer_max_space[i];
    clips[i] = {static_cast<int64_t>(fill_bounds.xMin()) - pad,
                static_cast<int64_t>(fill_bounds.yMin()) - pad,
                static_cast<int64_t>(fill_bounds.xMax()) + pad,
                static_cast<int64_t>(fill_bounds.yMax()) + pad};
  }

  auto lookup_layer = [&](dbTechLayer* layer) -> int {
    if (layer == nullptr) {
      return -1;
    }
    const int num = layer->getNumber();
    if (num < 0 || num > max_layer_num) {
      return -1;
    }
    return layer_to_idx[num];
  };

  auto add_rect = [&](dbTechLayer* layer, int x1, int y1, int x2, int y2) {
    const int idx = lookup_layer(layer);
    if (idx < 0) {
      return;
    }
    const ClipBounds& c = clips[idx];
    if (x2 < c.x_lo || x1 > c.x_hi || y2 < c.y_lo || y1 > c.y_hi) {
      return;
    }
    buckets[idx].emplace_back(x1, y1, x2, y2);
  };

  auto add_shape = [&](const dbShape& shape) {
    const auto type = shape.getType();
    switch (type) {
      case dbShape::VIA: {
        dbVia* via = shape.getVia();
        if (lookup_layer(via->getTopLayer()) < 0
            && lookup_layer(via->getBottomLayer()) < 0) {
          return;
        }
        int vx = 0;
        int vy = 0;
        shape.getViaXY(vx, vy);
        for (dbBox* box : via->getBoxes()) {
          add_rect(box->getTechLayer(),
                   box->xMin() + vx,
                   box->yMin() + vy,
                   box->xMax() + vx,
                   box->yMax() + vy);
        }
        break;
      }
      case dbShape::TECH_VIA: {
        dbTechVia* via = shape.getTechVia();
        if (lookup_layer(via->getTopLayer()) < 0
            && lookup_layer(via->getBottomLayer()) < 0) {
          return;
        }
        int vx = 0;
        int vy = 0;
        shape.getViaXY(vx, vy);
        for (dbBox* box : via->getBoxes()) {
          add_rect(box->getTechLayer(),
                   box->xMin() + vx,
                   box->yMin() + vy,
                   box->xMax() + vx,
                   box->yMax() + vy);
        }
        break;
      }
      case dbShape::SEGMENT:
      case dbShape::TECH_VIA_BOX:
      case dbShape::VIA_BOX:
        add_rect(shape.getTechLayer(),
                 shape.xMin(),
                 shape.yMin(),
                 shape.xMax(),
                 shape.yMax());
        break;
    }
  };

  // Single pass over nets: regular wires and special wires
  dbShape shape;
  dbWireShapeItr shapes;
  for (auto net : block->getNets()) {
    dbWire* wire = net->getWire();
    if (wire != nullptr) {
      for (shapes.begin(wire); shapes.next(shape);) {
        add_shape(shape);
      }
    }
    for (auto swire : net->getSWires()) {
      for (auto sbox : swire->getWires()) {
        if (sbox->isVia()) {
          dbVia* via = sbox->getBlockVia();
          if (via != nullptr
              && (lookup_layer(via->getTopLayer()) >= 0
                  || lookup_layer(via->getBottomLayer()) >= 0)) {
            const Rect rect = sbox->getBox();
            shape.setVia(via, rect);
            int vx = 0;
            int vy = 0;
            shape.getViaXY(vx, vy);
            for (dbBox* box : via->getBoxes()) {
              add_rect(box->getTechLayer(),
                       box->xMin() + vx,
                       box->yMin() + vy,
                       box->xMax() + vx,
                       box->yMax() + vy);
            }
          }
        } else {
          add_rect(sbox->getTechLayer(),
                   sbox->xMin(),
                   sbox->yMin(),
                   sbox->xMax(),
                   sbox->yMax());
        }
      }
    }
  }

  // Single pass over instances using per-master cached shapes filtered to
  // active layers (matches dbInstShapeItr(/*expand_vias=*/false, ALL)).
  std::unordered_map<dbMaster*, MasterLayerShapes> master_cache;
  auto get_master_shapes = [&](dbMaster* master) -> const MasterLayerShapes& {
    auto [it, inserted] = master_cache.try_emplace(master);
    if (!inserted) {
      return it->second;
    }
    MasterLayerShapes& ms = it->second;
    auto collect_box = [&](dbBox* box) {
      dbTechVia* via = box->getTechVia();
      if (via != nullptr) {
        if (lookup_layer(via->getTopLayer()) >= 0
            || lookup_layer(via->getBottomLayer()) >= 0) {
          ms.vias.push_back({via, box->getBox()});
        }
      } else {
        const int idx = lookup_layer(box->getTechLayer());
        if (idx >= 0) {
          ms.rects.push_back({idx, box->getBox()});
        }
      }
    };
    for (dbMTerm* mterm : master->getMTerms()) {
      for (dbMPin* mpin : mterm->getMPins()) {
        for (dbBox* box : mpin->getGeometry()) {
          collect_box(box);
        }
      }
    }
    for (dbBox* box : master->getObstructions()) {
      collect_box(box);
    }
    return ms;
  };

  for (auto inst : block->getInsts()) {
    const MasterLayerShapes& ms = get_master_shapes(inst->getMaster());
    if (ms.rects.empty() && ms.vias.empty()) {
      continue;
    }
    const dbTransform transform = inst->getTransform();
    for (const MasterRect& mr : ms.rects) {
      Rect r = mr.box;
      transform.apply(r);
      const ClipBounds& c = clips[mr.layer_idx];
      if (r.xMax() >= c.x_lo && r.xMin() <= c.x_hi && r.yMax() >= c.y_lo
          && r.yMin() <= c.y_hi) {
        buckets[mr.layer_idx].emplace_back(
            r.xMin(), r.yMin(), r.xMax(), r.yMax());
      }
    }
    for (const MasterVia& mv : ms.vias) {
      Rect r = mv.box;
      transform.apply(r);
      shape.setVia(mv.via, r);
      add_shape(shape);
    }
  }

  // Single pass over fill obstructions
  for (auto obstruction : block->getObstructions()) {
    if (obstruction->isFillObstruction()) {
      auto* box = obstruction->getBBox();
      add_rect(box->getTechLayer(),
               box->xMin(),
               box->yMin(),
               box->xMax(),
               box->yMax());
    }
  }

  return buckets;
}

static std::pair<int, int> getSpacing(bool is_horiz,
                                      const DensityFillShapesConfig& cfg)
{
  int space_x = cfg.space_to_fill;
  int space_y = space_x;
  if (is_horiz) {
    space_x = std::max(space_x, cfg.space_line_end);
  } else {
    space_y = std::max(space_y, cfg.space_line_end);
  }

  return std::make_pair(space_x, space_y);
}

// Two different polygons might be less than min space apart and this
// can lead to DRVs when they are filled independently.  To avoid this
// we exclude a min-space area around each polygon.  This is somewhat
// conservative as we may not actually put a fill where a DRV would be
// caused but is much faster than updating the fill area after every
// polygon is filled.
static void prune(Polygon90Set& fill_area,
                  bool is_horiz,
                  const DensityFillShapesConfig& cfg)
{
  auto [space_x, space_y] = getSpacing(is_horiz, cfg);

  // From Boost on grow_and:
  //   Same as bloating non-overlapping regions and then applying self
  //   intersect to retain only the overlaps introduced by the bloat.
  Polygon90Set pruned(fill_area);
  grow_and(pruned, space_x, space_x, space_y, space_y);
  fill_area -= pruned;
}

// Tile a sub_fill_area polygon on the regular grid anchored at bounds' lower
// left using 1D interval sweeps over its vertical rectangle decomposition.
// Emits every grid rectangle [x, x+w] x [y, y+h] completely contained in
// sub_fill_area in deterministic row-major (y ascending, x ascending) order,
// matching Boost.Polygon's (all_fills & sub_fill_area) + keep() +
// get_rectangles().
template <typename EmitFn>
static void tileSubFillArea(const Polygon90& sub_fill_area,
                            int w,
                            int h,
                            int space_x,
                            int space_y,
                            EmitFn&& emit)
{
  Rectangle bounds;
  extents(bounds, sub_fill_area);
  const int x0 = xl(bounds);
  const int y0 = yl(bounds);
  const int x1 = xh(bounds);
  const int y1 = yh(bounds);
  if (x1 - x0 < w || y1 - y0 < h) {
    return;
  }

  const int64_t step_x = static_cast<int64_t>(w) + space_x;
  const int64_t step_y = static_cast<int64_t>(h) + space_y;

  Polygon90Set sub_set;
  sub_set.insert(sub_fill_area);
  std::vector<Rectangle> vrects;
  sub_set.get_rectangles(vrects, boost::polygon::VERTICAL);
  if (vrects.empty()) {
    return;
  }

  // Fast path: sub_fill_area is a single axis-aligned rectangle.
  if (vrects.size() == 1) {
    const int rx0 = xl(vrects[0]);
    const int rx1 = xh(vrects[0]);
    const int ry0 = yl(vrects[0]);
    const int ry1 = yh(vrects[0]);
    for (int64_t y = ry0; y + h <= ry1; y += step_y) {
      const int y_lo = static_cast<int>(y);
      const int y_hi = y_lo + h;
      for (int64_t x = rx0; x + w <= rx1; x += step_x) {
        const int x_lo = static_cast<int>(x);
        emit(x_lo, y_lo, x_lo + w, y_hi);
      }
    }
    return;
  }

  struct VRect
  {
    int xl;
    int xh;
    int yl;
    int yh;
  };

  std::vector<VRect> rects;
  rects.reserve(vrects.size());
  for (const Rectangle& r : vrects) {
    if (yh(r) - yl(r) >= h) {
      rects.push_back({xl(r), xh(r), yl(r), yh(r)});
    }
  }
  if (rects.empty()) {
    return;
  }

  std::sort(rects.begin(), rects.end(), [](const VRect& a, const VRect& b) {
    if (a.yl != b.yl) {
      return a.yl < b.yl;
    }
    return a.xl < b.xl;
  });

  const auto by_xl = [](const VRect& a, const VRect& b) { return a.xl < b.xl; };

  std::vector<VRect> active;
  std::vector<VRect> entering;
  std::vector<std::pair<int, int>> merged;
  size_t next_idx = 0;
  int min_active_yh = std::numeric_limits<int>::max();

  for (int64_t y = y0; y + h <= y1; y += step_y) {
    bool active_changed = false;

    if (min_active_yh < y + h) {
      int new_min_yh = std::numeric_limits<int>::max();
      size_t write = 0;
      for (size_t read = 0; read < active.size(); ++read) {
        if (active[read].yh >= y + h) {
          if (active[read].yh < new_min_yh) {
            new_min_yh = active[read].yh;
          }
          if (write != read) {
            active[write] = active[read];
          }
          ++write;
        }
      }
      if (write != active.size()) {
        active.resize(write);
        active_changed = true;
      }
      min_active_yh = new_min_yh;
    }

    if (next_idx < rects.size() && rects[next_idx].yl <= y) {
      entering.clear();
      while (next_idx < rects.size() && rects[next_idx].yl <= y) {
        const VRect& r = rects[next_idx++];
        if (r.yh >= y + h) {
          entering.push_back(r);
          if (r.yh < min_active_yh) {
            min_active_yh = r.yh;
          }
        }
      }
      if (!entering.empty()) {
        if (active.empty()) {
          active.swap(entering);
          std::sort(active.begin(), active.end(), by_xl);
        } else {
          const size_t mid = active.size();
          active.insert(active.end(), entering.begin(), entering.end());
          std::sort(active.begin() + static_cast<std::ptrdiff_t>(mid),
                    active.end(),
                    by_xl);
          std::inplace_merge(active.begin(),
                             active.begin() + static_cast<std::ptrdiff_t>(mid),
                             active.end(),
                             by_xl);
        }
        active_changed = true;
      }
    }

    if (active_changed) {
      merged.clear();
      for (const VRect& r : active) {
        if (!merged.empty() && r.xl <= merged.back().second) {
          merged.back().second = std::max(merged.back().second, r.xh);
        } else {
          merged.emplace_back(r.xl, r.xh);
        }
      }
    }

    if (merged.empty()) {
      continue;
    }

    const int y_lo = static_cast<int>(y);
    const int y_hi = static_cast<int>(y + h);
    for (const auto& [u, v] : merged) {
      if (v - u < w || v - w < x0) {
        continue;
      }
      const int64_t i_min
          = (static_cast<int64_t>(u) - x0 + step_x - 1) / step_x;
      const int64_t i_max = (static_cast<int64_t>(v) - w - x0) / step_x;
      for (int64_t i = i_min; i <= i_max; ++i) {
        const int x_lo = static_cast<int>(x0 + i * step_x);
        emit(x_lo, y_lo, x_lo + w, y_hi);
      }
    }
  }
}

// Fill a polygon (area) using the given configuration.
// Num_masks is used to color the generated fills.
// filled_rects, if given, collects the generated fills without bloating.
static void fillPolygon(const Polygon90& area,
                        bool is_horiz,
                        const DensityFillShapesConfig& cfg,
                        int num_masks,
                        bool needs_opc,
                        Graphics* graphics,
                        std::vector<FillRect>& out_fills,
                        std::vector<Rectangle>* filled_rects = nullptr)
{
  // Convert the area polygon to a polygon set as we will remove areas
  // filled by one fill shape from consideration by future shapes,
  // which may result in the polygon breaking apart into a set of
  // remaining polygons
  Polygon90Set fill_area;
  fill_area += area;

  auto [space_x, space_y] = getSpacing(is_horiz, cfg);
  const int num_mask = std::max(num_masks, 1);

  for (size_t shape_idx = 0; shape_idx < cfg.shapes.size(); ++shape_idx) {
    auto [w, h] = cfg.shapes[shape_idx];
    // Ensure the longer direction is in the preferred direction
    if ((is_horiz && w < h) || (!is_horiz && h < w)) {
      std::swap(w, h);
    }

    const bool has_more_shapes = (shape_idx + 1 < cfg.shapes.size());

    // Use a shrink/bloat cycle to remove any areas that are too small to fill
    // with this fill shape.  A benefit is that it helps break up big polygons
    // which makes it easier to fill them
    Polygon90Set pruned_fill_area = fill_area;

    const int ew_sizing = w / 2 - 1;
    const int ns_sizing = h / 2 - 1;
    shrink(pruned_fill_area, ew_sizing, ew_sizing, ns_sizing, ns_sizing);
    bloat(pruned_fill_area, ew_sizing, ew_sizing, ns_sizing, ns_sizing);

    // The polygon may break into parts that could be less than min-space
    // apart so prune the result.
    prune(pruned_fill_area, is_horiz, cfg);

    if (graphics) {
      graphics->status("Fill Area for " + std::to_string(w) + " "
                       + std::to_string(h));
      graphics->drawPolygon90Set(pruned_fill_area);
    }

    Polygon90Set all_iter_fills;
    bool emitted_any = false;
    std::vector<Polygon90> sub_fill_areas;
    pruned_fill_area.get(sub_fill_areas);
    for (const auto& sub_fill_area : sub_fill_areas) {
      int cnt = 0;
      auto record_fill = [&](int x_lo, int y_lo, int x_hi, int y_hi) {
        const int mask = (num_mask == 1) ? 0 : (cnt++ % num_mask + 1);
        out_fills.push_back({x_lo, y_lo, x_hi, y_hi, mask, needs_opc});
        if (filled_rects != nullptr) {
          filled_rects->emplace_back(x_lo, y_lo, x_hi, y_hi);
        }
        if (has_more_shapes) {
          all_iter_fills.insert(Rectangle(
              x_lo - space_x, y_lo - space_y, x_hi + space_x, y_hi + space_y));
          emitted_any = true;
        }
      };

      if (w > 0 && h > 0 && space_x > 0 && space_y > 0) {
        tileSubFillArea(sub_fill_area, w, h, space_x, space_y, record_fill);
      } else {
        // Fallback for degenerate zero/negative spacing where adjacent tiles
        // may touch and merge in Boost.Polygon.
        Rectangle bounds;
        extents(bounds, sub_fill_area);
        Polygon90Set all_fills;
        for (int x = xl(bounds); x < xh(bounds); x += w + space_x) {
          for (int y = yl(bounds); y < yh(bounds); y += h + space_y) {
            all_fills.insert(Rectangle(x, y, x + w, y + h));
          }
        }
        Polygon90Set fills = all_fills & sub_fill_area;
        keep(fills, w * h, w * h, w - 1, w, h - 1, h);

        std::vector<Rectangle> polygons;
        fills.get_rectangles(polygons);
        for (const auto& f : polygons) {
          record_fill(xl(f), yl(f), xh(f), yh(f));
        }
      }
    }
    // Remove filled area from use by future shapes
    if (has_more_shapes && emitted_any) {
      fill_area -= all_iter_fills;
    }
  }
}

// Run fillPolygon across all independent polygons on a layer, optionally
// splitting into OpenMP tasks while preserving exact polygon index order.
static void fillPolygonsOrdered(const std::vector<Polygon90>& polys,
                                bool is_horiz,
                                const DensityFillShapesConfig& scfg,
                                int num_masks,
                                bool needs_opc,
                                Graphics* graphics,
                                bool allow_polygon_tasks,
                                std::vector<FillRect>& dest_fills,
                                Polygon90Set* filled_set)
{
  const size_t n = polys.size();
  if (n == 0) {
    return;
  }

  size_t num_chunks = 1;
#ifdef _OPENMP
  if (allow_polygon_tasks && graphics == nullptr && n > 1) {
    const int max_threads = omp_get_max_threads();
    if (max_threads > 1) {
      num_chunks = std::min<size_t>(n, static_cast<size_t>(max_threads) * 4);
    }
  }
#else
  (void) allow_polygon_tasks;
#endif

  if (num_chunks <= 1) {
    std::vector<Rectangle> local_filled;
    std::vector<Rectangle>* filled_ptr = filled_set ? &local_filled : nullptr;
    for (const auto& poly : polys) {
      fillPolygon(poly,
                  is_horiz,
                  scfg,
                  num_masks,
                  needs_opc,
                  graphics,
                  dest_fills,
                  filled_ptr);
    }
    if (filled_set != nullptr) {
      for (const Rectangle& r : local_filled) {
        filled_set->insert(r);
      }
    }
    return;
  }

  std::vector<std::vector<FillRect>> chunk_fills(num_chunks);
  std::vector<std::vector<Rectangle>> chunk_rects(filled_set ? num_chunks : 0);
  const size_t chunk_size = (n + num_chunks - 1) / num_chunks;
  const bool collect_rects = (filled_set != nullptr);

  for (size_t c = 0; c < num_chunks; ++c) {
    const size_t begin = c * chunk_size;
    if (begin >= n) {
      continue;
    }
    const size_t end = std::min(n, begin + chunk_size);
#pragma omp task shared(polys, scfg, chunk_fills, chunk_rects) \
    firstprivate(c, begin, end, is_horiz, num_masks, needs_opc, collect_rects)
    {
      std::vector<Rectangle>* rect_out
          = collect_rects ? &chunk_rects[c] : nullptr;
      for (size_t p = begin; p < end; ++p) {
        fillPolygon(polys[p],
                    is_horiz,
                    scfg,
                    num_masks,
                    needs_opc,
                    nullptr,
                    chunk_fills[c],
                    rect_out);
      }
    }
  }
#pragma omp taskwait

  size_t total_fills = 0;
  for (const auto& cf : chunk_fills) {
    total_fills += cf.size();
  }
  dest_fills.reserve(dest_fills.size() + total_fills);
  for (size_t c = 0; c < num_chunks; ++c) {
    dest_fills.insert(
        dest_fills.end(), chunk_fills[c].begin(), chunk_fills[c].end());
    if (filled_set != nullptr) {
      for (const Rectangle& r : chunk_rects[c]) {
        filled_set->insert(r);
      }
    }
  }
}

// Compute all fills for a single layer without mutating ODB (thread-safe when
// graphics == nullptr).
static LayerFillResult computeLayerFill(
    const std::vector<Rectangle>& non_fill_rects,
    const Rect& fill_bounds_rect,
    const DensityFillLayerConfig& cfg,
    bool is_horiz,
    Graphics* graphics,
    bool allow_polygon_tasks)
{
  LayerFillResult result;

  Polygon90Set non_fill;
  for (const Rectangle& r : non_fill_rects) {
    non_fill.insert(r);
  }

  Polygon90Set fill_bounds;
  fill_bounds.insert(Rectangle(fill_bounds_rect.xMin(),
                               fill_bounds_rect.yMin(),
                               fill_bounds_rect.xMax(),
                               fill_bounds_rect.yMax()));

  // Do non-OPC fill
  Polygon90Set fill_area;
  if (cfg.has_opc) {
    fill_area = fill_bounds - (non_fill + cfg.non_opc.space_to_non_fill);
  } else {
    bloat(non_fill, cfg.non_opc.space_to_non_fill);
    fill_area = fill_bounds;
    fill_area -= non_fill;
  }

  if (graphics) {
    graphics->status("Non-OPC Area");
    graphics->drawPolygon90Set(fill_area);
  }

  prune(fill_area, is_horiz, cfg.non_opc);

  std::vector<Polygon90> polygons;
  fill_area.get(polygons);
  result.non_opc_area_count = polygons.size();

  Polygon90Set non_opc_fill_area;
  fillPolygonsOrdered(polygons,
                      is_horiz,
                      cfg.non_opc,
                      cfg.num_masks,
                      false,
                      graphics,
                      allow_polygon_tasks,
                      result.non_opc_fills,
                      cfg.has_opc ? &non_opc_fill_area : nullptr);

  if (!cfg.has_opc) {
    return result;
  }

  Polygon90Set opc_fill_area
      = fill_bounds - (non_fill + cfg.opc.space_to_non_fill)
        - (non_opc_fill_area + cfg.non_opc.space_to_fill);

  if (graphics) {
    graphics->status("OPC Area");
    graphics->drawPolygon90Set(opc_fill_area);
  }

  prune(opc_fill_area, is_horiz, cfg.opc);

  polygons.clear();
  opc_fill_area.get(polygons);
  result.opc_area_count = polygons.size();

  fillPolygonsOrdered(polygons,
                      is_horiz,
                      cfg.opc,
                      cfg.num_masks,
                      true,
                      graphics,
                      allow_polygon_tasks,
                      result.opc_fills,
                      nullptr);

  if (graphics) {
    graphics->status("OPC Area");
    graphics->drawPolygon90Set(opc_fill_area);
  }

  return result;
}

// Fill the design according to the given cfg file
void DensityFill::fill(const char* cfg_filename, const odb::Rect& fill_area)
{
  dbTech* tech = db_->getTech();
  loadConfig(cfg_filename, tech);

  dbChip* chip = db_->getChip();
  dbBlock* block = chip->getBlock();

  // Build ordered layer list matching tech->getLayers() so logging and DB
  // commits remain deterministic and identical to serial execution.
  std::vector<dbTechLayer*> all_layers;
  std::vector<dbTechLayer*> active_layers;
  std::vector<int> layer_active_idx;
  std::vector<const DensityFillLayerConfig*> active_cfgs;
  std::vector<bool> active_is_horiz;
  std::vector<int> active_max_space;

  for (dbTechLayer* layer : tech->getLayers()) {
    all_layers.push_back(layer);
    auto it = layers_.find(layer);
    if (it == layers_.end()) {
      layer_active_idx.push_back(-1);
      continue;
    }
    layer_active_idx.push_back(static_cast<int>(active_layers.size()));
    active_layers.push_back(layer);
    const DensityFillLayerConfig& cfg = it->second;
    active_cfgs.push_back(&cfg);
    active_is_horiz.push_back(layer->getDirection()
                              == dbTechLayerDir::HORIZONTAL);
    const int max_space = cfg.has_opc ? std::max(cfg.non_opc.space_to_non_fill,
                                                 cfg.opc.space_to_non_fill)
                                      : cfg.non_opc.space_to_non_fill;
    active_max_space.push_back(max_space);
  }

  // Single-pass ODB traversal to bucket non-fill shapes across all layers.
  auto layer_non_fills
      = collectNonFills(block, active_layers, active_max_space, fill_area);

  const size_t num_active = active_layers.size();
  std::vector<LayerFillResult> results(num_active);

  if (graphics_ || num_active == 0) {
    for (size_t i = 0; i < num_active; ++i) {
      results[i] = computeLayerFill(layer_non_fills[i],
                                    fill_area,
                                    *active_cfgs[i],
                                    active_is_horiz[i],
                                    graphics_.get(),
                                    /*allow_polygon_tasks=*/false);
    }
  } else {
#pragma omp parallel
    {
#pragma omp single
      {
        for (size_t i = 0; i < num_active; ++i) {
#pragma omp task shared(                                                   \
        layer_non_fills, fill_area, active_cfgs, active_is_horiz, results) \
    firstprivate(i)
          {
            results[i] = computeLayerFill(layer_non_fills[i],
                                          fill_area,
                                          *active_cfgs[i],
                                          active_is_horiz[i],
                                          nullptr,
                                          /*allow_polygon_tasks=*/true);
          }
        }
      }
    }
  }

  // Commit generated fills to ODB and log serially in deterministic layer
  // order.
  for (size_t idx = 0; idx < all_layers.size(); ++idx) {
    dbTechLayer* layer = all_layers[idx];
    const int active_idx = layer_active_idx[idx];
    if (active_idx < 0) {
      logger_->warn(FIN, 10, "Skipping layer {}.", layer->getConstName());
      continue;
    }

    const LayerFillResult& res = results[active_idx];
    const DensityFillLayerConfig& cfg = *active_cfgs[active_idx];

    logger_->info(FIN, 3, "Filling layer {}.", layer->getConstName());
    logger_->info(
        FIN, 9, "Filling {} areas with non-OPC fill.", res.non_opc_area_count);
    for (const FillRect& f : res.non_opc_fills) {
      dbFill::create(
          block, f.needs_opc, f.mask, layer, f.x_lo, f.y_lo, f.x_hi, f.y_hi);
    }
    logger_->info(FIN, 4, "Total fills: {}.", block->getFills().size());

    if (!cfg.has_opc) {
      continue;
    }

    logger_->info(
        FIN, 5, "Filling {} areas with OPC fill.", res.opc_area_count);
    for (const FillRect& f : res.opc_fills) {
      dbFill::create(
          block, f.needs_opc, f.mask, layer, f.x_lo, f.y_lo, f.x_hi, f.y_hi);
    }
    logger_->info(FIN, 6, "Total fills: {}.", block->getFills().size());
  }
}

}  // namespace fin
