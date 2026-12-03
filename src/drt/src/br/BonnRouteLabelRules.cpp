// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "br/BonnRouteLabelRules.h"

#include <cstddef>
#include <cstdint>
#include <iterator>
#include <utility>
#include <vector>

#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrGeometry.h"
#include "br/BrSameNetLabels.h"
#include "br/BrWireModel.h"
#include "db/obj/frNet.h"
#include "db/tech/frTechObject.h"
#include "frDesign.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace drt {

BonnRouteDRImpl::LabelRules::LabelRules(
    const BonnRouteDRImpl& router,
                                    const NetData& net,
                                    const std::vector<std::vector<char>>& valid)
    : br::SameNetLabelRules(router.shape_classes_,
                            router.graph_,
                            router.wire_types_[net.wire_type]),
      router_(router),
      net_(net),
      source_valid_(&valid),
      added_term_option_(net.terms.size(), -1)
{
  const bool pairs = router.logger_->debugCheck(
      utl::DRT, "bonnroute_same_net_label_pairs", 1);
  setDiagnostics(
      pairs
      || router.logger_->debugCheck(utl::DRT, "bonnroute_same_net_labels", 1));
  setPairDiagnostics(pairs);
  if (router.params_.same_net_label_notch_exempt && router.params_.notch_fill) {
    // fillNotches joins pieces that overlap by the layer's minimum width.
    std::vector<br::Coord> min_width(router.shape_classes_.numLayers(), 0);
    for (int z = 0; z < router.graph_.numLayers(); z++) {
      const int g = br::wiringGridLayer(z);
      if (g < router.track_grid_layers_
          && g < static_cast<int>(min_width.size())) {
        min_width[g] = static_cast<br::Coord>(
            router.layers_[z].layer->getMinWidth());
      }
    }
    setNotchFillable(std::move(min_width));
  }
}

template <typename Sink>
void BonnRouteDRImpl::LabelRules::place(const RShape& shape, Sink&& sink) const
{
  const int g = router_.gridLayer(shape.layer);
  if (g < 0 || g >= router_.track_grid_layers_) {
    return;
  }
  const odb::Rect& r = shape.rect;
  sink(g,
       br::Rect{r.xMin(), r.yMin(), r.xMax(), r.yMax()},
       router_.shapeClass(shape, g));
}

template <typename Sink>
void BonnRouteDRImpl::LabelRules::placeOption(const AccessOption& option,
                                          Sink&& sink)
{
  scratch_.clear();
  for (const OutVia& via : option.vias) {
    router_.viaShapes(via, scratch_);
  }
  for (const OutWire& wire : option.wires) {
    scratch_.push_back(router_.wireShape(wire));
  }
  for (const RShape& shape : scratch_) {
    place(shape, sink);
  }
}

void BonnRouteDRImpl::LabelRules::prepare(const br::SearchRequest& request)
{
  request_ = &request;
  source_options_.clear();
  // connectInRegion: before the net's first connection the sources are the
  // legal access options of term 0 in their order, without those outside
  // the search area (all options of a vertex stay or go together).
  if (net_.terms[0].chosen < 0) {
    const Term& term = net_.terms[0];
    size_t k = 0;
    for (size_t o = 0; o < term.options.size() && k < request.sources.size();
         o++) {
      if ((*source_valid_)[0][o]
          && request.sources[k].first == term.options[o].vertex
          && request.sources[k].second == term.options[o].cost) {
        source_options_.push_back(static_cast<int>(o));
        k++;
      }
    }
    if (k != request.sources.size()) {
      source_options_.clear();
    }
  }
  target_vertices_.clear();
  for (const br::SearchRequest::Target& target : request.targets) {
    target_vertices_.push_back(target.vertex);
  }
  setEntries(static_cast<int>(source_options_.size()), target_vertices_);
}

void BonnRouteDRImpl::LabelRules::fillStatic()
{
  auto sink = [this](const int g, const br::Rect& rect, const br::ClassId cls) {
    addStaticShape(g, rect, cls);
  };
  if (!pins_added_) {
    pins_added_ = true;
    for (const RShape& pin : net_.pins) {
      place(pin, sink);
    }
  }
  // The routed connections: connectInRegion appends to the net's wires and
  // vias after every connection.
  for (; added_wires_ < net_.wires.size(); added_wires_++) {
    place(router_.wireShape(net_.wires[added_wires_]), sink);
  }
  scratch_.clear();
  for (; added_vias_ < net_.vias.size(); added_vias_++) {
    router_.viaShapes(net_.vias[added_vias_], scratch_);
  }
  for (const RShape& shape : scratch_) {
    place(shape, sink);
  }
  // The access paths of joined terms (part of the net's geometry at the
  // latest when the net is complete).
  for (size_t t = 0; t < net_.terms.size(); t++) {
    const Term& term = net_.terms[t];
    if (term.chosen >= 0 && added_term_option_[t] != term.chosen) {
      added_term_option_[t] = term.chosen;
      placeOption(term.options[term.chosen], sink);
    }
  }
}

void BonnRouteDRImpl::LabelRules::fillSource(const int source)
{
  const AccessOption& option = net_.terms[0].options[source_options_[source]];
  placeOption(option,
              [&](const int g, const br::Rect& rect, const br::ClassId cls) {
                addSourceShape(source, g, rect, cls);
              });
}

void BonnRouteDRImpl::LabelRules::fillTarget(const int target)
{
  // connectInRegion: target id = term * 1024 + option.
  const int id = request_->targets[target].id;
  const AccessOption& option = net_.terms[id / 1024].options[id % 1024];
  placeOption(option,
              [&](const int g, const br::Rect& rect, const br::ClassId cls) {
                addTargetShape(target, g, rect, cls);
              });
}

void BonnRouteDRImpl::LabelRules::reportConflicts(const uint8_t outcome)
{
  static constexpr const char* kOutcomes[]
      = {"off",
         "clean",
         "resolved",
         "improved",
         "no_progression",
         "repeated_vertex",
         "not_better",
         "effort",
         "observed"};
  static constexpr const char* kRules[] = {"net", "via", "source", "target"};
  static constexpr const char* kFamilies[]
      = {"cut", "spacing", "line_end", "side_corner"};
  static constexpr const char* kGaps[]
      = {"open", "filled_other", "filled_own", "diagonal"};
  frTechObject* tech = router_.design_->getTech();
  for (const ConflictPair& pair : conflictPairs()) {
    frLayerNum fr = -1;
    for (int l = 0; l < static_cast<int>(router_.grid_of_fr_.size()); l++) {
      if (router_.grid_of_fr_[l] == pair.grid_layer) {
        fr = l;
      }
    }
    router_.logger_->report(
        "BonnRoute DR same-net label pair: net {} outcome {} rule {} family "
        "{} gap {} layer {} a {} {} {} {} b {} {} {} {}",
        net_.net->getName(),
        outcome < std::size(kOutcomes) ? kOutcomes[outcome] : "?",
        kRules[pair.rule],
        kFamilies[pair.family],
        kGaps[pair.gap],
        fr >= 0 ? tech->getLayer(fr)->getName() : "?",
        pair.a.xlo,
        pair.a.ylo,
        pair.a.xhi,
        pair.a.yhi,
        pair.b.xlo,
        pair.b.ylo,
        pair.b.xhi,
        pair.b.yhi);
  }
}

}  // namespace drt
