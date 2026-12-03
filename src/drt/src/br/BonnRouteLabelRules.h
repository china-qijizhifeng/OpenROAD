// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Same-net label rules of one net during BonnRouteDR::connectInRegion
// (SameNetLabels.md): fills br::SameNetLabelRules with the net's pins and
// routed connections and with the access paths of the sources and targets
// of each search.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "br/BrCore.h"
#include "br/BrDRInternal.h"
#include "br/BrSameNetLabels.h"

namespace drt {

class BonnRouteDRImpl::LabelRules final : public br::SameNetLabelRules
{
 public:
  // `valid`: the legal access options per term of the connect call.
  LabelRules(const BonnRouteDRImpl& router,
             const NetData& net,
             const std::vector<std::vector<char>>& valid);

  void setSourceValid(const std::vector<std::vector<char>>& valid)
  {
    source_valid_ = &valid;
  }
  void prepare(const br::SearchRequest& request) override;
  // Debug group bonnroute_same_net_label_pairs: one line per conflicting
  // shape pair of the checked path (net, outcome, rule, family, gap, layer,
  // both rectangles in DBU).
  void reportConflicts(uint8_t outcome) override;

 protected:
  void fillStatic() override;
  void fillSource(int source) override;
  void fillTarget(int target) override;

 private:
  // Calls sink(shape-grid layer, rectangle, class) for the shape when its
  // layer belongs to the track graph.
  template <typename Sink>
  void place(const RShape& shape, Sink&& sink) const;
  template <typename Sink>
  void placeOption(const AccessOption& option, Sink&& sink);

  const BonnRouteDRImpl& router_;
  const NetData& net_;
  const std::vector<std::vector<char>>* source_valid_;
  const br::SearchRequest* request_ = nullptr;
  // Access option of term 0 behind each source entry of the first
  // connection; empty for later connections (their sources are the routed
  // tree, which is part of the static shapes).
  std::vector<int> source_options_;
  std::vector<size_t> target_vertices_;
  // Static shapes added so far: the pins, the first wires and vias of the
  // net and the access paths of joined terms.
  bool pins_added_ = false;
  size_t added_wires_ = 0;
  size_t added_vias_ = 0;
  std::vector<int> added_term_option_;
  std::vector<RShape> scratch_;
};

}  // namespace drt
