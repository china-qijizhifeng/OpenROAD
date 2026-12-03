// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "RepairHold.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "PathGroupFilter.hh"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "odb/dbObject.h"
#include "odb/geom.h"
#include "rsz/Resizer.hh"
#include "sta/ClkNetwork.hh"
#include "sta/ContainerHelpers.hh"
#include "sta/Delay.hh"
#include "sta/Fuzzy.hh"
#include "sta/Graph.hh"
#include "sta/GraphClass.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/LibertyClass.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/NetworkClass.hh"
#include "sta/Parasitics.hh"
#include "sta/Path.hh"
#include "sta/PathExpanded.hh"
#include "sta/PortDirection.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/SearchPred.hh"
#include "sta/TimingArc.hh"
#include "sta/Transition.hh"
#include "utl/Logger.h"
#include "utl/mem_stats.h"

namespace rsz {

using std::min;
using std::string;
using std::vector;

using utl::RSZ;

namespace {

constexpr size_t kMinHoldBatchEndpoints = 64;
constexpr size_t kMaxHoldBatchSize = 64;
constexpr size_t kMaxHoldConeVertices = 256;

bool collectBoundedHoldLoadCone(const sta::PinSeq& load_pins,
                                sta::Graph* graph,
                                const size_t limit,
                                std::vector<sta::Vertex*>& cone)
{
  cone.clear();
  std::unordered_set<sta::Vertex*> visited;
  visited.reserve(std::min<size_t>(limit, 64));
  for (const sta::Pin* load_pin : load_pins) {
    sta::Vertex* load_vertex = graph->pinLoadVertex(load_pin);
    if (load_vertex != nullptr && visited.insert(load_vertex).second) {
      if (cone.size() >= limit) {
        return false;
      }
      cone.push_back(load_vertex);
    }
  }
  size_t head = 0;
  while (head < cone.size()) {
    sta::Vertex* vertex = cone[head++];
    sta::VertexOutEdgeIterator edge_iter(vertex, graph);
    while (edge_iter.hasNext()) {
      sta::Edge* edge = edge_iter.next();
      if (edge->role()->isTimingCheck()) {
        continue;
      }
      sta::Vertex* to = edge->to(graph);
      if (visited.insert(to).second) {
        if (cone.size() >= limit) {
          return false;
        }
        cone.push_back(to);
      }
    }
  }
  return true;
}

}  // namespace

RepairHold::RepairHold(Resizer* resizer) : resizer_(resizer)
{
}

void RepairHold::init()
{
  logger_ = resizer_->logger_;
  dbStaState::init(resizer_->sta_);
  db_network_ = resizer_->db_network_;
  estimate_parasitics_ = resizer_->estimate_parasitics_;
  initial_design_area_ = resizer_->computeDesignArea();
  clk_tree_pins_.clear();
  clk_tree_pins_valid_ = false;
}

bool RepairHold::repairHold(
    const double setup_margin,
    const double hold_margin,
    const bool allow_setup_violations,
    // Max buffer count as percent of design instance count.
    const float max_buffer_percent,
    const int max_passes,
    const int max_iterations,
    const bool verbose)
{
  bool repaired = false;
  init();
  sta_->checkSlewsPreamble();
  sta_->checkCapacitancesPreamble(sta_->scenes());
  sta::LibertyCell* buffer_cell = findHoldBuffer();

  sta_->findRequireds();
  sta::VertexSet& ends = sta_->search()->endpoints();
  const PathGroupFilter path_group_filter(resizer_);
  sta::VertexSeq ends1;
  if (path_group_filter.enabled()) {
    // Hold paths are min delay paths, so ask the group against min_. One
    // query returns every endpoint whose own hold slack in the group needs
    // repairing; merely hosting an in-group path would let nearly every
    // register through.
    for (const auto& [pin, slack] :
         path_group_filter.groupEndpointSlacks(min_, hold_margin)) {
      // slack_max is inclusive; the margin test here is strict.
      sta::Vertex* vertex = graph_->pinLoadVertex(pin);
      if (vertex != nullptr && sta::fuzzyLess(slack, hold_margin)) {
        ends1.push_back(vertex);
      }
    }
  } else {
    ends1.assign(ends.begin(), ends.end());
  }
  sta::sort(ends1, sta::VertexIdLess(graph_));

  int max_buffer_count = max_buffer_percent * network_->instanceCount();
  // Prevent it from being too small on trivial designs
  max_buffer_count = std::max(max_buffer_count, 100);

  {
    est::IncrementalParasiticsGuard guard(estimate_parasitics_);
    repaired = repairHold(ends1,
                          buffer_cell,
                          setup_margin,
                          hold_margin,
                          allow_setup_violations,
                          max_buffer_count,
                          max_passes,
                          max_iterations,
                          verbose);
  }

  return repaired;
}

// For testing/debug.
void RepairHold::repairHold(const sta::Pin* end_pin,
                            const double setup_margin,
                            const double hold_margin,
                            const bool allow_setup_violations,
                            const float max_buffer_percent,
                            const int max_passes)
{
  init();
  sta_->checkSlewsPreamble();
  sta_->checkCapacitancesPreamble(sta_->scenes());
  sta::LibertyCell* buffer_cell = findHoldBuffer();

  sta::Vertex* end = graph_->pinLoadVertex(end_pin);
  sta::VertexSeq ends;
  ends.push_back(end);

  sta_->findRequireds();
  const int max_buffer_count = max_buffer_percent * network_->instanceCount();

  {
    est::IncrementalParasiticsGuard guard(estimate_parasitics_);
    repairHold(ends,
               buffer_cell,
               setup_margin,
               hold_margin,
               allow_setup_violations,
               max_buffer_count,
               max_passes,
               // set max_iterations to max_passes for testing
               max_passes,
               false);
  }
}

sta::LibertyCell* RepairHold::reportHoldBuffer()
{
  init();
  return findHoldBuffer();
}

// Find a good hold buffer using delay/area as the metric.
sta::LibertyCell* RepairHold::findHoldBuffer()
{
  // Build a vector of buffers sorted by the metric
  struct MetricBuffer
  {
    float metric;
    sta::LibertyCell* cell;
  };
  std::vector<MetricBuffer> buffers;
  sta::LibertyCellSeq* hold_buffers = nullptr;
  sta::LibertyCellSeq buffer_list;
  if (resizer_->disable_buffer_pruning_) {
    hold_buffers = &resizer_->buffer_cells_;
  } else {
    filterHoldBuffers(buffer_list);
    hold_buffers = &buffer_list;
  }

  for (sta::LibertyCell* buffer : *hold_buffers) {
    const float buffer_area = buffer->area();
    if (buffer_area != 0.0) {
      const float buffer_cost = bufferHoldDelay(buffer) / buffer_area;
      buffers.push_back({buffer_cost, buffer});
    }
  }

  std::ranges::sort(buffers,
                    [](const MetricBuffer& lhs, const MetricBuffer& rhs) {
                      return lhs.metric < rhs.metric;
                    });

  if (buffers.empty()) {
    return nullptr;
  }

  // Select the highest metric
  MetricBuffer& best_buffer = *buffers.rbegin();
  const MetricBuffer& highest_metric = best_buffer;

  // See if there is a smaller choice with nearly as good a metric.
  const float margin = 0.95;
  for (auto itr = buffers.rbegin() + 1; itr != buffers.rend(); itr++) {
    if (itr->metric >= margin * highest_metric.metric) {
      // buffer within margin, so check if area is smaller
      const float best_buffer_area = best_buffer.cell->area();
      const float buffer_area = itr->cell->area();

      if (buffer_area < best_buffer_area) {
        best_buffer = *itr;
      }
    }
  }

  return best_buffer.cell;
}

// Only DEL, DLY, and dlygate are supported in current PDKs
// leading  3 nm:  DEL
// common   7 nm:  DLY
//         12 nm:  DLY
// skywater130hs:  dlygate
static bool isDelayCell(const std::string& cell_name)
{
  return (!cell_name.empty()
          && (cell_name.find("DEL") != std::string::npos
              || cell_name.find("DLY") != std::string::npos
              || cell_name.find("dlygate") != std::string::npos));
}

void RepairHold::filterHoldBuffers(sta::LibertyCellSeq& hold_buffers)
{
  sta::LibertyCellSeq buffer_list;
  resizer_->getBufferList(buffer_list);

  // Pick the least leaky VT for multiple VTs
  int best_vt_index = -1;
  int num_vt = resizer_->lib_data_->sorted_vt_categories.size();
  if (num_vt > 0) {
    best_vt_index = resizer_->lib_data_->sorted_vt_categories[0].first.vt_index;
  }

  // Pick the shortest cell site because this offers the most flexibility for
  // hold fixing
  int best_height = std::numeric_limits<int>::max();
  odb::dbSite* best_site = nullptr;
  for (const auto& site_data : resizer_->lib_data_->cells_by_site) {
    int height = site_data.first->getHeight();
    if (height < best_height) {
      best_height = height;
      best_site = site_data.first;
    }
  }

  // Use DELAY cell footprint if available
  bool lib_has_footprints = false;
  for (const auto& [ft_str, count] : resizer_->lib_data_->cells_by_footprint) {
    if (isDelayCell(ft_str)) {
      lib_has_footprints = true;
      break;
    }
  }

  bool match = false;
  // Match site, footprint and vt
  if (addMatchingBuffers(buffer_list,
                         hold_buffers,
                         best_vt_index,
                         best_site,
                         lib_has_footprints,
                         true /* match_site */,
                         true /* match_vt */,
                         true /* match_footprint */)) {
    match = true;
    // Match footprint and vt only
  } else if (addMatchingBuffers(buffer_list,
                                hold_buffers,
                                best_vt_index,
                                best_site,
                                lib_has_footprints,
                                false /* match_site */,
                                true /* match_vt */,
                                true /* match_footprint */)) {
    match = true;
    // Match footprint only
  } else if (addMatchingBuffers(buffer_list,
                                hold_buffers,
                                best_vt_index,
                                best_site,
                                lib_has_footprints,
                                false /* match_site */,
                                false /* match_vt */,
                                true /* match_footprint */)) {
    match = true;
    // Relax all
  } else if (addMatchingBuffers(buffer_list,

                                hold_buffers,
                                best_vt_index,
                                best_site,
                                lib_has_footprints,
                                false /* match_site */,
                                false /* match_vt */,
                                false /* match_footprint */)) {
    match = true;
  }

  if (!match) {
    logger_->error(RSZ, 167, "No suitable hold buffers have been found");
  }
}

bool RepairHold::addMatchingBuffers(const sta::LibertyCellSeq& buffer_list,
                                    sta::LibertyCellSeq& hold_buffers,
                                    int best_vt_index,
                                    odb::dbSite* best_site,
                                    bool lib_has_footprints,
                                    bool match_site,
                                    bool match_vt,
                                    bool match_footprint)
{
  bool hold_buffer_found = false;
  for (sta::LibertyCell* buffer : buffer_list) {
    odb::dbMaster* master = db_network_->staToDb(buffer);

    bool site_matches = true;
    if (match_site) {
      site_matches = master->getSite() == best_site;
    }

    bool vt_matches = true;
    if (match_vt) {
      auto vt_type = resizer_->cellVTType(master);
      vt_matches = best_vt_index == -1 || vt_type.vt_index == best_vt_index;
    }

    bool footprint_matches = true;
    if (match_footprint) {
      const std::string& footprint = buffer->footprint();
      footprint_matches = !lib_has_footprints || isDelayCell(footprint);
    }

    if (site_matches && vt_matches && footprint_matches) {
      hold_buffers.emplace_back(buffer);
      debugPrint(logger_,
                 RSZ,
                 "resizer",
                 1,
                 "{} added to hold buffer",
                 buffer->name());
      hold_buffer_found = true;
    }
  }

  return hold_buffer_found;
}

float RepairHold::bufferHoldDelay(sta::LibertyCell* buffer)
{
  sta::Delay delays[sta::RiseFall::index_count];
  bufferHoldDelays(buffer, delays);
  return min(delays[sta::RiseFall::riseIndex()],
             delays[sta::RiseFall::fallIndex()]);
}

// Min self delay across corners; buffer -> buffer
void RepairHold::bufferHoldDelays(sta::LibertyCell* buffer,
                                  // Return values.
                                  sta::Delay delays[sta::RiseFall::index_count])
{
  sta::LibertyPort *input, *output;
  buffer->bufferPorts(input, output);

  for (int rf_index : sta::RiseFall::rangeIndex()) {
    delays[rf_index] = sta::MinMax::min()->initValue();
  }
  for (sta::Scene* corner : sta_->scenes()) {
    const sta::LibertyPort* corner_port
        = static_cast<const sta::LibertyPort*>(input)->scenePort(
            corner->libertyIndex(max_));

    const float load_cap = corner_port->capacitance();
    sta::ArcDelay gate_delays[sta::RiseFall::index_count];
    sta::Slew slews[sta::RiseFall::index_count];
    resizer_->gateDelays(output, load_cap, corner, max_, gate_delays, slews);
    for (int rf_index : sta::RiseFall::rangeIndex()) {
      delays[rf_index] = min(delays[rf_index], gate_delays[rf_index]);
    }
  }
}

bool RepairHold::repairHold(sta::VertexSeq& ends,
                            sta::LibertyCell* buffer_cell,
                            const double setup_margin,
                            const double hold_margin,
                            const bool allow_setup_violations,
                            const int max_buffer_count,
                            const int max_passes,
                            const int max_iterations,
                            const bool verbose)
{
  bool repaired = false;
  // Find endpoints with hold violations.
  sta::VertexSeq hold_failures;
  sta::Slack worst_slack;
  findHoldViolations(ends, hold_margin, worst_slack, hold_failures);
  inserted_buffer_count_ = 0;
  resize_count_ = 0;
  if (!hold_failures.empty()) {
    logger_->info(RSZ,
                  46,
                  "Found {} endpoints with hold violations.",
                  hold_failures.size());
    bool progress = true;
    printProgress(0, true, false);
    int pass = 1;
    while (worst_slack < hold_margin && progress && !resizer_->overMaxArea()
           && inserted_buffer_count_ <= max_buffer_count && pass <= max_passes
           && (max_iterations < 0 || pass <= max_iterations)) {
      if (verbose || pass == 1) {
        printProgress(pass, false, false);
      }
      debugPrint(logger_,
                 RSZ,
                 "repair_hold",
                 1,
                 "pass {} hold slack {} setup slack {}",
                 pass,
                 delayAsString(worst_slack, 3, sta_),
                 delayAsString(sta_->worstSlack(max_), 3, sta_));
      int hold_buffer_count_before = inserted_buffer_count_;
      repairHoldPass(hold_failures,
                     buffer_cell,
                     setup_margin,
                     hold_margin,
                     allow_setup_violations,
                     max_buffer_count,
                     verbose,
                     pass);
      debugPrint(logger_,
                 RSZ,
                 "repair_hold",
                 1,
                 "inserted {}",
                 inserted_buffer_count_ - hold_buffer_count_before);
      sta_->findRequireds();
      findHoldViolations(ends, hold_margin, worst_slack, hold_failures);
      progress = inserted_buffer_count_ > hold_buffer_count_before;
    }
    printProgress(pass, true, true);
    if (hold_margin == 0.0 && sta::fuzzyLess(worst_slack, 0.0)) {
      logger_->warn(RSZ, 66, "Unable to repair all hold violations.");
    } else if (sta::fuzzyLess(worst_slack, hold_margin)) {
      logger_->warn(RSZ, 64, "Unable to repair all hold checks within margin.");
    }

    if (resize_count_ > 0) {
      logger_->info(RSZ, 132, "Resized {} instances.", resize_count_);
    }
    if (inserted_buffer_count_ > 0) {
      repaired = true;
      logger_->info(
          RSZ, 32, "Inserted {} hold buffers.", inserted_buffer_count_);
    }
    if (inserted_buffer_count_ > max_buffer_count) {
      logger_->error(RSZ, 60, "Max buffer count reached.");
    }
    if (resizer_->overMaxArea()) {
      logger_->error(RSZ, 50, "Max utilization reached.");
    }
  } else {
    repaired = false;
    logger_->info(RSZ, 33, "No hold violations found.");
  }
  logger_->metric("design__instance__count__hold_buffer",
                  inserted_buffer_count_);

  return repaired;
}

sta::Slack RepairHold::holdSlack(sta::Vertex* end) const
{
  if (resizer_->pathGroup().empty()) {
    return sta_->slack(end, min_);
  }
  // A worse hold path of another group at the same endpoint is not this
  // repair's to fix, and would keep the endpoint failing once its group
  // path is met. An endpoint with no path in the group has none to fix.
  return PathGroupFilter(resizer_).groupSlack(end, min_).value_or(sta::INF);
}

void RepairHold::findHoldViolations(sta::VertexSeq& ends,
                                    const double hold_margin,
                                    // Return values.
                                    sta::Slack& worst_slack,
                                    sta::VertexSeq& hold_violations)
{
  worst_slack = sta::INF;
  hold_violations.clear();
  debugPrint(logger_, RSZ, "repair_hold", 3, "Hold violations");
  for (sta::Vertex* end : ends) {
    const sta::Slack slack = holdSlack(end);
    // Skip endpoints that lie on the clock network so we do not try to fix
    // hold on the clock tree itself.  isClock() reports any pin in a clock
    // network's combinational fanout, which incorrectly includes register
    // data (D) pins that sample a signal sourced from a clock (e.g. a clock
    // used as data crossing into a different sampling-clock domain).  Such
    // register data pins are genuine hold endpoints: they carry a timing
    // check (hasChecks()).  Only exclude clock pins that are NOT data check
    // endpoints, so real cross-clock-domain hold violations are not silently
    // skipped.  See OpenROAD issue #8075.
    const bool clk_tree_endpoint
        = sta_->isClock(end->pin(), sta_->cmdMode()) && !end->hasChecks();
    if (!clk_tree_endpoint && slack < hold_margin) {
      debugPrint(logger_,
                 RSZ,
                 "repair_hold",
                 3,
                 " {} hold_slack={} setup_slack={}",
                 end->name(sdc_network_),
                 delayAsString(slack, sta_),
                 delayAsString(sta_->slack(end, max_), sta_));
      worst_slack = std::min(slack, worst_slack);
      hold_violations.push_back(end);
    }
  }
}

void RepairHold::repairHoldPass(sta::VertexSeq& hold_failures,
                                sta::LibertyCell* buffer_cell,
                                const double setup_margin,
                                const double hold_margin,
                                const bool allow_setup_violations,
                                const int max_buffer_count,
                                bool verbose,
                                int& pass)
{
  estimate_parasitics_->updateParasitics();
  // Under -path_group each slack is a path query, so read it once per
  // endpoint rather than on every comparison.
  std::unordered_map<sta::Vertex*, sta::Slack> end_slacks;
  end_slacks.reserve(hold_failures.size());
  for (sta::Vertex* end : hold_failures) {
    end_slacks[end] = holdSlack(end);
  }
  sta::sort(hold_failures, [&](sta::Vertex* end1, sta::Vertex* end2) {
    return end_slacks.at(end1) < end_slacks.at(end2);
  });

  const PathGroupFilter path_group_filter(resizer_);
  const bool group_only = path_group_filter.enabled();
  const float buf_delay = bufferHoldDelay(buffer_cell);

  size_t idx = 0;
  while (idx < hold_failures.size()) {
    if (verbose) {
      printProgress(pass, false, false);
    }

    size_t chunk_size = 1;
    if (!group_only && hold_failures.size() >= kMinHoldBatchEndpoints
        && hold_failures.size() - idx > 1) {
      const sta::Slack worst_chunk_slack = end_slacks.at(hold_failures[idx]);
      const int est_bufs_per_end
          = (buf_delay > 0.0f)
                ? std::max(1,
                           static_cast<int>(std::ceil(
                               std::max(0.0, hold_margin - worst_chunk_slack)
                               / buf_delay))
                               + 1)
                : 1;
      const int remaining_budget = max_buffer_count - inserted_buffer_count_;
      const int budget_chunk
          = (remaining_budget > 0) ? (remaining_budget / est_bufs_per_end) : 1;
      chunk_size = static_cast<size_t>(
          std::clamp(budget_chunk, 1, static_cast<int>(kMaxHoldBatchSize)));
      chunk_size = std::min(chunk_size, hold_failures.size() - idx);
      if (verbose) {
        const int next_print = ((pass / print_interval_) + 1) * print_interval_;
        const size_t until_print
            = static_cast<size_t>(std::max(1, next_print - pass));
        chunk_size = std::min(chunk_size, until_print);
      }
    }

    if (chunk_size <= 1) {
      repairEndHold(hold_failures[idx],
                    buffer_cell,
                    setup_margin,
                    hold_margin,
                    allow_setup_violations);
      pass++;
      idx++;
    } else {
      repairHoldChunk(hold_failures,
                      idx,
                      chunk_size,
                      buffer_cell,
                      setup_margin,
                      hold_margin,
                      allow_setup_violations,
                      max_buffer_count);
      pass += static_cast<int>(chunk_size);
      idx += chunk_size;
    }

    if (inserted_buffer_count_ > max_buffer_count) {
      break;
    }
  }
}

class RepairHoldPredicate : public sta::SearchPred1
{
 public:
  RepairHoldPredicate(sta::StaState* sta) : sta::SearchPred1(sta) {}

  bool searchThru(sta::Edge* edge, const sta::Mode* mode) const override
  {
    const sta::TimingRole* role = edge->role();
    return sta::SearchPred1::searchThru(edge, mode)
           && role != sta::TimingRole::latchDtoQ();
  }
};

bool RepairHold::isClockTreeDriver(const sta::Pin* drvr_pin)
{
  if (!sta_->isClock(drvr_pin, sta_->cmdMode())) {
    return false;
  }
  if (!clk_tree_pins_valid_) {
    findClockTreePins();
  }
  return clk_tree_pins_.contains(drvr_pin);
}

// Walk backward from every clock sink in the clock network (register or
// timing-check clock pins and clock output ports) through clock-network
// fanin.  The pins reached form the clock tree proper.  Clock-network pins
// that only feed data pins (clock used as data) are not included.
void RepairHold::findClockTreePins()
{
  clk_tree_pins_.clear();
  const sta::Mode* mode = sta_->cmdMode();
  sta_->ensureClkNetwork(mode);
  sta::ClkNetwork* clk_network = mode->clkNetwork();
  std::vector<const sta::Pin*> queue;
  for (const sta::Clock* clk : mode->sdc()->clocks()) {
    const sta::PinSet* clk_pins = clk_network->pins(clk);
    if (clk_pins == nullptr) {
      continue;
    }
    for (const sta::Pin* pin : *clk_pins) {
      const bool clk_sink = network_->isRegClkPin(pin)
                            || network_->isCheckClk(pin)
                            || (network_->isTopLevelPort(pin)
                                && network_->direction(pin)->isAnyOutput());
      if (clk_sink && clk_tree_pins_.insert(pin).second) {
        queue.push_back(pin);
      }
    }
  }
  while (!queue.empty()) {
    const sta::Pin* pin = queue.back();
    queue.pop_back();
    sta::Vertex* vertex;
    sta::Vertex* bidir_drvr_vertex;
    graph_->pinVertices(pin, vertex, bidir_drvr_vertex);
    for (sta::Vertex* to_vertex : {vertex, bidir_drvr_vertex}) {
      if (to_vertex == nullptr) {
        continue;
      }
      sta::VertexInEdgeIterator edge_iter(to_vertex, graph_);
      while (edge_iter.hasNext()) {
        sta::Edge* edge = edge_iter.next();
        if (edge->role()->isTimingCheck()) {
          continue;
        }
        const sta::Pin* from_pin = edge->from(graph_)->pin();
        if (clk_network->isClock(from_pin)
            && clk_tree_pins_.insert(from_pin).second) {
          queue.push_back(from_pin);
        }
      }
    }
  }
  clk_tree_pins_valid_ = true;
  debugPrint(logger_,
             RSZ,
             "repair_hold",
             2,
             "found {} clock tree pins",
             clk_tree_pins_.size());
}

std::optional<RepairHold::HoldInsertionCandidate>
RepairHold::findHoldCandidateAtDriver(sta::Vertex* path_vertex,
                                      sta::Vertex* path_load,
                                      sta::Mode* mode,
                                      sta::LibertyCell* buffer_cell,
                                      const double setup_margin,
                                      const double hold_margin,
                                      const bool allow_setup_violations,
                                      const bool group_only,
                                      const sta::Slack group_hold_slack)
{
  sta::Pin* path_pin = path_vertex->pin();
  // Hold paths that start at a clock source (clock used as data)
  // run through clock-network drivers.  Only buffer on the data
  // side so the clock latency of other sinks is not changed.
  if (!path_vertex->isDriver(network_) || !resizer_->okToBufferNet(path_pin)
      || isClockTreeDriver(path_pin)) {
    return std::nullopt;
  }

  RepairHoldPredicate pred(sta_);
  sta::PinSeq load_pins;
  Slacks slacks;
  mergeInit(slacks);
  bool loads_have_out_port = false;
  sta::VertexOutEdgeIterator edge_iter(path_vertex, graph_);
  while (edge_iter.hasNext()) {
    sta::Edge* edge = edge_iter.next();
    sta::Vertex* fanout = edge->to(graph_);
    if (pred.searchTo(fanout, mode) && pred.searchThru(edge, mode)) {
      const sta::Slack fanout_hold_slack = sta_->slack(fanout, min_);
      sta::Pin* load_pin = fanout->pin();
      if (load_pin == nullptr) {
        continue;
      }
      if (!network_->direction(load_pin)->isAnyInput()
          && !network_->isTopLevelPort(load_pin)) {
        continue;
      }
      if (fanout_hold_slack < hold_margin) {
        load_pins.push_back(load_pin);
        Slacks fanout_slacks;
        sta_->slacks(fanout, fanout_slacks);
        if (group_only) {
          // The buffer delays both transitions by what the group
          // needs; setup still answers for every path.
          fanout_slacks[rise_index_][min_index_] = group_hold_slack;
          fanout_slacks[fall_index_][min_index_] = group_hold_slack;
        }
        mergeInto(fanout_slacks, slacks);
        if (network_->direction(load_pin)->isAnyOutput()
            && network_->isTopLevelPort(load_pin)) {
          loads_have_out_port = true;
        }
      }
    }
  }
  if (load_pins.empty()) {
    return std::nullopt;
  }

  debugPrint(logger_,
             RSZ,
             "repair_hold",
             3,
             " {} hold_slack={}/{} setup_slack={}/{} fanouts={}",
             path_vertex->name(network_),
             delayAsString(slacks[rise_index_][min_index_], sta_),
             delayAsString(slacks[fall_index_][min_index_], sta_),
             delayAsString(slacks[rise_index_][max_index_], sta_),
             delayAsString(slacks[fall_index_][max_index_], sta_),
             load_pins.size());
  sta::Scene* corner = sta_->cmdScene();
  // Compute load cap as the sum of the pin capacitances that the
  // inserted hold buffer will drive. Using loadCap on the driver pin
  // would include the full original-net parasitics which are absent
  // on the post-split net, causing the guard below to over-reject
  // valid insertions.
  float load_cap = 0.0;
  for (const sta::Pin* load_pin : load_pins) {
    sta::LibertyPort* load_port = network_->libertyPort(load_pin);
    if (load_port) {
      load_cap += load_port->capacitance();
    }
  }
  sta::ArcDelay buffer_delays[sta::RiseFall::index_count];
  sta::Slew buffer_slews[sta::RiseFall::index_count];
  resizer_->bufferDelays(
      buffer_cell, load_cap, corner, max_, buffer_delays, buffer_slews);
  // setup_slack > -hold_slack
  if (allow_setup_violations
      || (slacks[rise_index_][max_index_] - setup_margin
              > -(slacks[rise_index_][min_index_] - hold_margin)
          && slacks[fall_index_][max_index_] - setup_margin
                 > -(slacks[fall_index_][min_index_] - hold_margin)
          // enough slack to insert the buffer
          // setup_slack > buffer_delay
          && (slacks[rise_index_][max_index_] - setup_margin)
                 > buffer_delays[rise_index_]
          && (slacks[fall_index_][max_index_] - setup_margin)
                 > buffer_delays[fall_index_])) {
    const odb::Point path_load_loc = db_network_->location(path_load->pin());
    const odb::Point drvr_loc = db_network_->location(path_vertex->pin());
    const odb::Point buffer_loc((drvr_loc.x() + path_load_loc.x()) / 2,
                                (drvr_loc.y() + path_load_loc.y()) / 2);
    return HoldInsertionCandidate{
        path_vertex, std::move(load_pins), loads_have_out_port, buffer_loc};
  }
  return std::nullopt;
}

bool RepairHold::tryCommitSingleHoldCandidate(
    const HoldInsertionCandidate& candidate,
    sta::LibertyCell* buffer_cell,
    const double setup_margin,
    const bool allow_setup_violations)
{
  // Despite checking for setup slack to insert the buffer, increased slews
  // downstream can increase delays and reduce setup slack in ways that are
  // too expensive to predict. Open a journal so a failed hold fix can be
  // rolled back via journalRestore().
  resizer_->journalBegin();
  const sta::Slack setup_slack_before = sta_->worstSlack(max_);
  const sta::Slew slew_before = sta_->slew(
      candidate.drvr, sta::RiseFallBoth::riseFall(), sta_->scenes(), max_);
  sta::PinSeq load_pins = candidate.load_pins;
  const HoldMoveStats move = makeHoldDelay(candidate.drvr,
                                           load_pins,
                                           candidate.loads_have_out_port,
                                           buffer_cell,
                                           candidate.buffer_loc);
  const sta::Slew slew_after = sta_->slew(
      candidate.drvr, sta::RiseFallBoth::riseFall(), sta_->scenes(), max_);
  const sta::Slack setup_slack_after = sta_->worstSlack(max_);
  const float slew_factor = (slew_before > 0) ? slew_after / slew_before : 1.0f;

  if (slew_factor > 1.20
      || (!allow_setup_violations
          && sta::fuzzyLess(setup_slack_after, setup_slack_before)
          && setup_slack_after < setup_margin)) {
    resizer_->journalRestore();
    return false;
  }
  resizer_->journalEnd();
  inserted_buffer_count_ += move.buffers;
  resize_count_ += move.resizes;
  return true;
}

void RepairHold::tryCommitBatchHoldCandidates(
    const std::vector<HoldInsertionCandidate>& candidates,
    const size_t start,
    const size_t count,
    sta::LibertyCell* buffer_cell,
    const double setup_margin,
    const bool allow_setup_violations)
{
  if (count == 0) {
    return;
  }
  if (count == 1) {
    tryCommitSingleHoldCandidate(
        candidates[start], buffer_cell, setup_margin, allow_setup_violations);
    return;
  }

  const sta::Slack setup_slack_before = sta_->worstSlack(max_);
  std::vector<sta::Slew> slews_before;
  slews_before.reserve(count);
  for (size_t i = 0; i < count; i++) {
    slews_before.push_back(sta_->slew(candidates[start + i].drvr,
                                      sta::RiseFallBoth::riseFall(),
                                      sta_->scenes(),
                                      max_));
  }

  resizer_->journalBegin();
  std::vector<sta::Pin*> inserted_buf_out_pins;
  inserted_buf_out_pins.reserve(count);
  for (size_t i = 0; i < count; i++) {
    const HoldInsertionCandidate& candidate = candidates[start + i];
    sta::Pin* buf_out_pin = insertHoldBufferOnly(
        candidate.drvr, candidate.load_pins, buffer_cell, candidate.buffer_loc);
    if (buf_out_pin != nullptr) {
      inserted_buf_out_pins.push_back(buf_out_pin);
    }
  }

  if (inserted_buf_out_pins.empty()) {
    resizer_->journalCommit();
    return;
  }

  // One batched parasitics + delay calculation for the entire disjoint-cone
  // round instead of once per inserted hold buffer.
  estimate_parasitics_->updateParasitics();
  sta_->findDelays();

  int batch_resizes = 0;
  for (sta::Pin* buf_out_pin : inserted_buf_out_pins) {
    if (!checkMaxSlewCap(buf_out_pin)
        && resizer_->resizeToTargetSlew(buf_out_pin)) {
      batch_resizes++;
    }
  }
  if (batch_resizes > 0) {
    estimate_parasitics_->updateParasitics();
    sta_->findDelays();
  }

  bool slew_ok = true;
  for (size_t i = 0; i < count; i++) {
    const sta::Slew slew_after = sta_->slew(candidates[start + i].drvr,
                                            sta::RiseFallBoth::riseFall(),
                                            sta_->scenes(),
                                            max_);
    const float slew_factor
        = (slews_before[i] > 0) ? slew_after / slews_before[i] : 1.0f;
    if (slew_factor > 1.20) {
      slew_ok = false;
      break;
    }
  }

  const sta::Slack setup_slack_after = sta_->worstSlack(max_);
  const bool setup_ok
      = allow_setup_violations
        || !sta::fuzzyLess(setup_slack_after, setup_slack_before)
        || !(setup_slack_after < setup_margin);

  if (slew_ok && setup_ok) {
    resizer_->journalEnd();
    inserted_buffer_count_ += static_cast<int>(inserted_buf_out_pins.size());
    resize_count_ += batch_resizes;
    return;
  }

  // Roll back the batch once and bisect recursively so only setup- or
  // slew-violating insertions are isolated and rejected in O(log B) STA
  // updates.
  resizer_->journalRestore();
  const size_t half = count / 2;
  tryCommitBatchHoldCandidates(candidates,
                               start,
                               half,
                               buffer_cell,
                               setup_margin,
                               allow_setup_violations);
  tryCommitBatchHoldCandidates(candidates,
                               start + half,
                               count - half,
                               buffer_cell,
                               setup_margin,
                               allow_setup_violations);
}

void RepairHold::repairHoldChunk(const sta::VertexSeq& hold_failures,
                                 const size_t chunk_start,
                                 const size_t chunk_size,
                                 sta::LibertyCell* buffer_cell,
                                 const double setup_margin,
                                 const double hold_margin,
                                 const bool allow_setup_violations,
                                 const int max_buffer_count)
{
  struct EndpointWork
  {
    sta::Vertex* end_vertex = nullptr;
    sta::Mode* mode = nullptr;
    sta::VertexSeq path_vertices;
    size_t next_idx = 0;
    bool started = false;
    bool done = false;
  };

  std::vector<EndpointWork> works(chunk_size);
  for (size_t j = 0; j < chunk_size; j++) {
    works[j].end_vertex = hold_failures[chunk_start + j];
  }

  std::vector<HoldInsertionCandidate> round_moves;
  std::vector<sta::Vertex*> cone;
  std::unordered_set<sta::Vertex*> round_drvrs;
  std::unordered_set<sta::Vertex*> round_cone_vertices;
  std::unordered_set<sta::Vertex*> round_path_vertices;

  while (inserted_buffer_count_ <= max_buffer_count) {
    round_moves.clear();
    round_drvrs.clear();
    round_cone_vertices.clear();
    round_path_vertices.clear();

    bool any_active = false;
    for (size_t j = 0; j < chunk_size; j++) {
      EndpointWork& work = works[j];
      if (work.done) {
        continue;
      }

      if (!work.started) {
        sta::Path* end_path = sta_->vertexWorstSlackPath(work.end_vertex, min_);
        if (end_path == nullptr) {
          work.done = true;
          continue;
        }
        sta::PathExpanded expanded(end_path, sta_);
        const int path_length = expanded.size();
        if (path_length <= 1) {
          work.done = true;
          continue;
        }
        sta::VertexSeq path_vertices;
        path_vertices.reserve(path_length - expanded.startIndex());
        bool path_blocked = false;
        for (int i = expanded.startIndex(); i < path_length; i++) {
          sta::Vertex* v = expanded.path(i)->vertex(sta_);
          if (round_cone_vertices.contains(v) || round_drvrs.contains(v)) {
            path_blocked = true;
            break;
          }
          path_vertices.push_back(v);
        }
        if (path_blocked) {
          any_active = true;
          continue;
        }
        work.mode = end_path->mode(sta_);
        work.path_vertices = std::move(path_vertices);
        work.next_idx = 0;
        work.started = true;
      }

      // Check if an earlier insertion in this round feeds any remaining vertex
      // on this endpoint's path; if so, defer to the next round after timing
      // refresh.
      bool blocked = false;
      for (size_t i = work.next_idx; i < work.path_vertices.size(); i++) {
        if (round_cone_vertices.contains(work.path_vertices[i])
            || round_drvrs.contains(work.path_vertices[i])) {
          blocked = true;
          break;
        }
      }
      if (blocked) {
        any_active = true;
        continue;
      }

      bool found_or_deferred = false;
      bool stop_round_collection = false;
      for (size_t i = work.next_idx; i + 1 < work.path_vertices.size(); i++) {
        std::optional<HoldInsertionCandidate> cand
            = findHoldCandidateAtDriver(work.path_vertices[i],
                                        work.path_vertices[i + 1],
                                        work.mode,
                                        buffer_cell,
                                        setup_margin,
                                        hold_margin,
                                        allow_setup_violations,
                                        /*group_only=*/false,
                                        /*group_hold_slack=*/sta::INF);
        if (!cand.has_value()) {
          continue;
        }

        // Only the load_pins moved behind the new hold buffer receive added
        // delay; non-violating sibling fanouts of cand->drvr are not delayed.
        bool conflicts = round_drvrs.contains(cand->drvr)
                         || round_cone_vertices.contains(cand->drvr)
                         || round_path_vertices.contains(cand->drvr);
        if (!conflicts) {
          const bool bounded = collectBoundedHoldLoadCone(
              cand->load_pins, graph_, kMaxHoldConeVertices, cone);
          conflicts = !bounded;
          if (!conflicts) {
            for (sta::Vertex* v : cone) {
              if (round_cone_vertices.contains(v)
                  || round_path_vertices.contains(v)
                  || round_drvrs.contains(v)) {
                conflicts = true;
                break;
              }
            }
          }
        }

        if (conflicts) {
          if (!round_moves.empty()) {
            // Defer to the next round so this driver does not share a cone
            // with earlier insertions in the current round.
            work.next_idx = i;
            found_or_deferred = true;
            any_active = true;
            break;
          }
          // Solo large-cone move: run alone in this round.
          work.next_idx = i + 1;
          round_moves.push_back(std::move(*cand));
          found_or_deferred = true;
          any_active = true;
          stop_round_collection = true;
          break;
        }

        round_drvrs.insert(cand->drvr);
        for (sta::Vertex* v : cone) {
          round_cone_vertices.insert(v);
        }
        for (size_t k = i; k < work.path_vertices.size(); k++) {
          round_path_vertices.insert(work.path_vertices[k]);
        }
        work.next_idx = i + 1;
        round_moves.push_back(std::move(*cand));
        found_or_deferred = true;
        any_active = true;
        break;
      }

      if (!found_or_deferred) {
        work.done = true;
      }
      if (stop_round_collection) {
        break;
      }
    }

    if (round_moves.empty()) {
      break;
    }

    tryCommitBatchHoldCandidates(round_moves,
                                 0,
                                 round_moves.size(),
                                 buffer_cell,
                                 setup_margin,
                                 allow_setup_violations);
  }
}

void RepairHold::repairEndHold(sta::Vertex* end_vertex,
                               sta::LibertyCell* buffer_cell,
                               const double setup_margin,
                               const double hold_margin,
                               const bool allow_setup_violations)
{
  // The endpoint is here because the group's hold slack violates, which its
  // worst hold path need not belong to. Repair the group's own path so the
  // buffers land on what was asked for.
  const PathGroupFilter path_group_filter(resizer_);
  sta::Path* end_path = path_group_filter.findWorstSlackPath(end_vertex, min_);
  if (end_path) {
    sta::Mode* mode = end_path->mode(sta_);
    debugPrint(logger_,
               RSZ,
               "repair_hold",
               3,
               "repair end {} hold_slack={} setup_slack={}",
               end_vertex->name(network_),
               delayAsString(end_path->slack(sta_), sta_),
               delayAsString(sta_->slack(end_vertex, max_), sta_));
    // Under -path_group a load's own hold slack also counts other groups'
    // paths, so it neither decides where a buffer goes nor how much delay
    // it must add: only the group's path at this endpoint does, until it is
    // met. Other failing loads still share the buffer, setup checked.
    const bool group_only = path_group_filter.enabled();
    sta::Slack group_hold_slack = end_path->slack(sta_);
    sta::PathExpanded expanded(end_path, sta_);
    const int path_length = expanded.size();
    if (path_length > 1) {
      sta::VertexSeq path_vertices;
      // Inserting buffers invalidates the paths so copy out the vertices
      // in the path.
      for (int i = expanded.startIndex(); i < path_length; i++) {
        path_vertices.push_back(expanded.path(i)->vertex(sta_));
      }
      // Stop one short of the end so we can get the load.
      for (int i = 0; i < path_vertices.size() - 1; i++) {
        if (group_only && !(group_hold_slack < hold_margin)) {
          break;
        }
        std::optional<HoldInsertionCandidate> cand
            = findHoldCandidateAtDriver(path_vertices[i],
                                        path_vertices[i + 1],
                                        mode,
                                        buffer_cell,
                                        setup_margin,
                                        hold_margin,
                                        allow_setup_violations,
                                        group_only,
                                        group_hold_slack);
        if (cand.has_value()
            && tryCommitSingleHoldCandidate(
                *cand, buffer_cell, setup_margin, allow_setup_violations)
            && group_only) {
          group_hold_slack = holdSlack(end_vertex);
        }
      }
    }
  }
}

void RepairHold::mergeInit(Slacks& slacks)
{
  slacks[rise_index_][min_index_] = sta::INF;
  slacks[fall_index_][min_index_] = sta::INF;
  slacks[rise_index_][max_index_] = sta::INF;
  slacks[fall_index_][max_index_] = sta::INF;
}

void RepairHold::mergeInto(Slacks& from, Slacks& result)
{
  result[rise_index_][min_index_]
      = min(result[rise_index_][min_index_], from[rise_index_][min_index_]);
  result[fall_index_][min_index_]
      = min(result[fall_index_][min_index_], from[fall_index_][min_index_]);
  result[rise_index_][max_index_]
      = min(result[rise_index_][max_index_], from[rise_index_][max_index_]);
  result[fall_index_][max_index_]
      = min(result[fall_index_][max_index_], from[fall_index_][max_index_]);
}

sta::Pin* RepairHold::insertHoldBufferOnly(sta::Vertex* drvr,
                                           const sta::PinSeq& load_pins,
                                           sta::LibertyCell* buffer_cell,
                                           const odb::Point& loc)
{
  sta::Pin* drvr_pin = drvr->pin();
  odb::dbNet* drvr_dbnet = db_network_->findFlatDbNet(drvr_pin);
  sta::Net* drvr_net = db_network_->dbToSta(drvr_dbnet);

  sta::PinSet load_pins_set(network_);
  for (const sta::Pin* load_pin : load_pins) {
    if (load_pin != nullptr) {
      if (resizer_->dontTouch(load_pin)) {
        continue;
      }
      load_pins_set.insert(const_cast<sta::Pin*>(load_pin));
    }
  }
  if (load_pins_set.empty()) {
    return nullptr;
  }

  sta::Instance* buffer = resizer_->insertBufferBeforeLoads(
      drvr_net, &load_pins_set, buffer_cell, &loc, "hold");
  if (buffer == nullptr) {
    const std::string drvr_pin_name = db_network_->pathName(drvr_pin);
    logger_->error(RSZ,
                   3009,
                   "insert_buffer failed on drvr_pin '{}'.",
                   drvr_pin_name.empty() ? "<unknown>" : drvr_pin_name);
    return nullptr;
  }

  odb::dbInst* new_buffer = db_network_->staToDb(buffer);
  debugPrint(
      logger_, RSZ, "repair_hold", 3, " insert {}", new_buffer->getName());
  return db_network_->dbToSta(new_buffer->getFirstOutput());
}

RepairHold::HoldMoveStats RepairHold::makeHoldDelay(
    sta::Vertex* drvr,
    sta::PinSeq& load_pins,
    bool loads_have_out_port,  // top level port
    sta::LibertyCell* buffer_cell,
    const odb::Point& loc)
{
  HoldMoveStats stats;
  sta::Pin* buffer_out_pin
      = insertHoldBufferOnly(drvr, load_pins, buffer_cell, loc);
  if (buffer_out_pin == nullptr) {
    return stats;
  }
  stats.buffers = 1;

  // Update RC and delay. Resize if necessary
  sta::Vertex* buffer_out_vertex = graph_->pinDrvrVertex(buffer_out_pin);
  estimate_parasitics_->updateParasitics();
  // Sta::checkMaxSlewCap does not force dcalc update so do it explicitly.
  sta_->findDelays(buffer_out_vertex);
  if (!checkMaxSlewCap(buffer_out_pin)
      && resizer_->resizeToTargetSlew(buffer_out_pin)) {
    estimate_parasitics_->updateParasitics();
    stats.resizes = 1;
  }
  return stats;
}

bool RepairHold::checkMaxSlewCap(const sta::Pin* drvr_pin)
{
  float cap, limit, slack;
  const sta::Scene* corner;
  const sta::RiseFall* tr;
  float slack_limit_ratio;

  sta_->checkCapacitance(
      drvr_pin, sta_->scenes(), max_, cap, limit, slack, tr, corner);
  // checkCapacitance returns sentinel limit=-1E+30 when no
  // limit exists, making slack/limit=-1.0 which falsely fails the threshold
  // check.
  if (corner) {
    slack_limit_ratio = slack / limit;
    if (slack_limit_ratio < hold_slack_limit_ratio_max_) {
      return false;
    }
  }

  sta::Slew slew;
  sta_->checkSlew(
      drvr_pin, sta_->scenes(), max_, false, slew, limit, slack, tr, corner);
  // checkSlew returns sentinel limit=0.0 when no limit exists, avoid
  // divide-by-zero
  if (corner) {
    slack_limit_ratio = slack / limit;
    if (slack_limit_ratio < hold_slack_limit_ratio_max_) {
      return false;
    }
  }

  resizer_->checkLoadSlews(drvr_pin, 0.0, slew, limit, slack, corner);
  slack_limit_ratio = slack / limit;
  return slack_limit_ratio >= hold_slack_limit_ratio_max_;
}

void RepairHold::printProgress(int iteration, bool force, bool end) const
{
  const bool start = iteration == 0;

  if (start) {
    logger_->report(
        "Iteration | Resized | Buffers | Cloned Gates |   Area   |   WNS   "
        "|   TNS   | Endpoint");
    logger_->report("{:->86}", "");
  }

  if (iteration % print_interval_ == 0 || force || end) {
    sta::Slack wns = sta::INF;
    sta::Vertex* worst_vertex = nullptr;
    sta::Slack tns = 0.0;
    const PathGroupFilter path_group_filter(resizer_);
    if (path_group_filter.enabled()) {
      // Report the group being repaired, as the setup progress table does.
      const std::optional<PathGroupFilter::GroupWorst> worst
          = path_group_filter.groupWorst(min_);
      if (worst.has_value()) {
        wns = worst->slack;
        worst_vertex = graph_->pinLoadVertex(worst->endpoint);
      }
      for (const auto& [endpoint_pin, slack] :
           path_group_filter.groupEndpointSlacks(min_, 0.0)) {
        tns = sta::delayAsFloat(tns) + sta::delayAsFloat(slack);
      }
    } else {
      sta_->worstSlack(min_, wns, worst_vertex);
      tns = sta_->totalNegativeSlack(min_);
    }

    std::string itr_field = fmt::format("{}", iteration);
    if (end) {
      itr_field = "final";
    }

    const double design_area = resizer_->computeDesignArea();
    const double area_growth = design_area - initial_design_area_;

    logger_->report(
        "{: >9s} | {: >7d} | {: >7d} | {: >12d} | {: >+7.1f}% | {: >7s} | {: "
        ">7s} | {}",
        itr_field,
        resize_count_,
        inserted_buffer_count_,
        cloned_gate_count_,
        area_growth / initial_design_area_ * 1e2,
        delayAsString(wns, 3, sta_),
        delayAsString(tns, 3, sta_),
        worst_vertex != nullptr ? worst_vertex->name(network_) : "");

    debugPrint(logger_, RSZ, "memory", 1, "RSS = {}", utl::getCurrentRSS());
  }

  if (end) {
    logger_->report("{:->86}", "");
  }
}

}  // namespace rsz
