// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// Configuration parameters for BonnRoute detailed routing (BonnRouteDR).

#pragma once

#include <cstdint>
#include <string>

namespace drt {

struct BonnRouteDRParams
{
  // Via cost in pitches of the lower layer (gamma of Sec. 4.1).
  int via_cost = 4;
  // Jog cost factor (beta of Sec. 4.1).
  int jog_factor = 4;
  // Per-layer wrong-way jog factor (10x) and via base cost derived from the
  // number of additional tracks blocked by a k-pitch jog vs. a 2-via bridge
  // (Ahrens et al., arXiv:2111.06169, Sec. 5.1); 0 keeps the global constants.
  bool layer_blocked_track_costs = false;
  // Vertex search: jogs cost jog_factor_low (0: off) in GCells whose global
  // routing usage of the layer is at most jog_low_utilization percent of
  // its capacity; jog_factor elsewhere.
  int jog_factor_low = 0;
  int jog_low_utilization = 50;
  // Rip-up penalty per vertex, in pitches of the bottom layer.
  int ripup_cost = 40;
  int max_ripups = 3;
  // Sec. 3.3 / 4.4: rip-up level of the routed shapes of critical nets
  // (clock and NDR nets, routed first; critical_nets); other nets have
  // level 1. A rip-up sequence of the first pass removes shapes up to
  // first_pass_ripup_level, later passes up to 6 ("higher ripup effort").
  // Defaults 1 and 1: every routed shape is removable in every pass.
  int critical_ripup_level = 1;
  int first_pass_ripup_level = 1;
  // Sec. 3.4 / 4.4: component-level partial rip-up. On conflict, remove only
  // the victim shapes conflicting with the new route (plus coupled patches and
  // dead-end stubs) and reconnect only the disconnected multi-terminal
  // components and detached singletons. 0: full victim tear-down (default);
  // 1: partial rip-up; 2: partial rip-up with fallback to full victim tear-down
  // if partial reconnection fails.
  int partial_ripup = 2;
  // Also retry partial rip-up when a nested victim or a search limit failed.
  bool partial_fallback_all = false;
  // Sec. 4.4: dynamically generate new off-track access paths during rip-up
  // mode when feasible or rip-up-free access options fall below
  // offtrack_regenerate, respecting worker.limit and max_ripup_level.
  bool ripup_regenerate_access = true;
  // Sec. 4.4: dynamically generate new off-track access paths in speculative
  // tail passes while keeping generated options inside each net's scheduled
  // tile box (race-free, deterministic across thread counts, partition_check
  // clean). 0: off (default); 1: all tail passes; 2: deferred pass plus
  // 0-option pins in earlier tail passes.
  int tail_regenerate_access = 1;
  // Sec. 4.4 / 5.1: a net whose connection fails inside its partition
  // region gets a rip-up sequence there (victims resident in the region, at
  // most first_pass_ripup_level); the sequences of a region settle at most
  // this percentage of the vertices its connections settled. 0: none (the
  // serial rip-up phase handles every failed net).
  int region_ripup_effort = 0;
  // D1 S2 (design/D1-connection-unit.md): a net whose connection fails in
  // a partition region keeps the connections it closed (committed, its
  // reservations stay active); later stages route only the terms not joined
  // yet. Nets still partial after the rip-up phase are removed and left to
  // FlexDR whole. 0: a failed net keeps nothing.
  bool keep_partial = true;
  // D1 (level per connection): in a plain connect, every connection is
  // searched in its own guide-path area first, also when the net continues
  // in the dilated area or a later rip-up pass widened it; only a connection
  // without a path there is searched in the net's whole dilated area.
  // 2: also in rip-up mode, where a connection is first searched without
  // rip-up in its guide-path area and with rip-up in the whole dilated area
  // when that finds no path. 0: a net in a dilated area and a net in rip-up
  // mode search every remaining connection in the whole dilated area.
  int connection_path_first = 0;
  // Parallel rip-up (Sec. 4.4 / 5.1): before each pass of the serial rip-up
  // queue, this many rounds of partition regions run the queued nets'
  // rip-up sequences in parallel, victims resident in the region; each
  // region gets the serial budget times its share of the queued nets. The
  // serial loop handles the rest. 0: serial only.
  int ripup_partitions = 0;
  // Rip-up sequences scheduled by net boxes (BrOrderedBoxSchedule.h): the
  // rip-up queue runs in chunks of ripup_box_chunk nets; a net's sequence
  // stays inside its routing area widened by ripup_box_margin tiles
  // (victims resident there) and starts when the earlier sequences of the
  // chunk whose boxes meet its box returned, so results equal the serial
  // order of the chunk at every thread count. A sequence that failed at
  // the limit of its box runs again with 4 x the margin, then over the
  // whole chip. Takes precedence over ripup_partitions. 0: serial queue.
  // Under an effort budget (final_ripup_effort) the first chunk of a pass
  // holds at most 16 sequences and a later chunk at most the remaining
  // budget divided by the mean effort of the pass's sequences so far, so a
  // chunk ends near the budget.
  bool ripup_boxes = true;
  int ripup_box_margin = 4;
  int ripup_box_chunk = 64;
  // ripup_box_chunk_retry: a sequence that failed at the limit of its box
  // with the margin runs again with 4 x the margin in the same chunk, after
  // the chunk's first sequences (in their order), scheduled by the larger
  // box; 0: in the next chunk. ripup_box_order: a chunk's sequences run in
  // layers of pairwise disjoint boxes (OrderedBoxSchedule::
  // disjointLayerOrder, layers formed in queue order), so a chain of waiting
  // sequences holds at most one sequence per layer; 0: queue order. Both
  // change the serial order the results equal, not their determinism.
  bool ripup_box_chunk_retry = false;
  bool ripup_box_order = false;
  // Off-track pin access: largest jog to a track, in pitches.
  int max_access_jog = 2;
  int max_access_options = 8;
  // Extra cost of a non-preferred access point, in pitches.
  int pin_cost = 2;
  // Routing area: guide tiles plus this many adjacent layers / tiles.
  int layer_dilation = 1;
  int retry_dilation = 2;
  // Width of the corridor: the guide area (path regions and the net's whole
  // area) includes this many tiles around the guide tiles. 0 keeps the
  // global routing corridor; the dilated area of a retry adds
  // retry_dilation on top.
  int guide_dilation = 0;
  // Vertex search: wires and jogs in the tiles around the guide tiles (the
  // guide_dilation and retry_dilation parts of the routing area) cost this
  // percentage more than in the guide tiles; 0: the same. With
  // use_intervals it is set to 0 (DRT-9131).
  int corridor_cost = 0;
  bool use_intervals = false;
  bool ripup = false;
  // Sec. 4.4: search area of a connection = GR tiles of a shortest path
  // along the guides from the source component to another component.
  bool component_regions = true;
  // Sec. 5.1 partition sequence; 0 selects batches of nets with disjoint
  // bounding boxes. partition_regions = 0 uses twice the thread count.
  bool partitions = true;
  int partition_regions = 0;
  // The speculative tail (tail_batch) takes over at the first partition
  // with fewer regions than this; 0 uses the thread count. The routing
  // depends on the thread count only through these two defaults: with both
  // parameters set, every thread count gives the same result.
  int tail_regions = 0;
  // Late partitions with fewer regions than threads are replaced by batches
  // of this many pending nets, searched in parallel on the unchanged
  // routing space and committed in net order; a net whose shapes conflict
  // with a commit earlier in its batch is searched again in the next batch.
  // Results depend on the net order and the batch size only. 0 keeps the
  // partition sequence to its end.
  int tail_batch = 32;
  // D6 (BrTailPipeline.h, TailBatchPolicy): batches of at least
  // tail_batch_min and at most tail_batch nets; the size halves after a
  // batch with more than tail_batch_high percent conflicts per attempt and
  // doubles below tail_batch_low percent. 0: every batch has tail_batch
  // nets. Barrier batches and the lookahead follow the same sizes.
  int tail_batch_min = 0;
  int tail_batch_high = 50;
  int tail_batch_low = 20;
  // D6 growth: above tail_batch, batches start at tail_batch nets and grow
  // up to tail_batch_max under the same rule (doubling below
  // tail_batch_low percent conflicts, halving above tail_batch_high, never
  // below tail_batch_min or, with tail_batch_min 0, tail_batch). The
  // deferred pass starts at tail_deferred_batch. 0, or at most the start
  // size: no growth.
  int tail_batch_max = 0;
  // Threads of the speculative batches; 0 uses all router threads. The
  // batch results do not depend on it (a check of that determinism).
  int tail_threads = 0;
  // Within a batch, start the searches with the largest estimated cost
  // first (longest processing time first); results do not depend on it.
  bool tail_order = true;
  // Pipeline instead of a barrier per batch (BrTailPipeline.h; off by
  // default: 27-49% shorter tails, but TNS 1-3% outside the measured noise
  // on sky130 designs): batches of
  // tail_batch nets keep their semantics (searched on the commits of the
  // earlier batches, decided in order), a conflicting net is searched again
  // tail_retry_delay batches later, and searches and decisions of nets with
  // disjoint tile boxes overlap across batches. Results depend on the net
  // order, tail_batch and tail_retry_delay only.
  bool tail_pipeline = false;
  int tail_retry_delay = 1;
  // Tail lookahead (BrTailPipeline.h, TailLookahead): the batches of the
  // barrier version (tail_batch nets, conflicting nets first in the next
  // batch), decided as soon as the searches and decisions of interacting
  // nets of the batch are done; idle threads search nets that certainly
  // belong to the next batch and whose boxes no undecided net of the
  // current batch can still write. Results equal the barrier version for
  // every thread count. Takes precedence over tail_pipeline.
  bool tail_lookahead = true;
  // Settled vertices a net may use in its speculative tail attempt; a net
  // that needs more (almost always one without a route, left to FlexDR) is
  // deferred to a final pass of the stage without a budget, so it does not
  // hold up the batches. 0 disables the budget.
  int tail_defer_settled = 300000;
  // Staged budgets: the first pass of a tail stage gives every net this
  // smaller budget, so a batch (whose wall time is its longest search)
  // holds short searches only; the nets over it are searched again in a
  // second pass with tail_defer_settled. 0, or a value at or above
  // tail_defer_settled: one pass with tail_defer_settled.
  int tail_first_settled = 100000;
  // The final pass of the stage for the deferred nets. 0 hands them to the
  // rip-up phase instead (final_ripup), whose rip-up mode search finds a
  // legal path at no penalty when one exists and does not exhaust the area
  // when none exists.
  bool tail_deferred_pass = true;
  // Settled vertices a net may use in the deferred pass; nets over it go to
  // the rip-up phase (most deferred nets have no route: jpeg 37 of 39).
  // 0: no budget.
  int tail_deferred_settled = 0;
  // Batch size of the deferred pass. Its searches are long and few of them
  // end with a route, so larger batches cost few conflicts and fewer
  // barriers. 0: tail_batch.
  int tail_deferred_batch = 128;
  // Sec. 5.1: a critical net routing step before the partitions; clock
  // nets are routed first, serially, on the whole chip.
  bool critical_nets = true;
  // Sec. 3.2 / 5.1: route nets with nondefault rules with their wire type
  // (NDR width, vias and spacing) in the critical-net step; 0 leaves them
  // to FlexDR as before.
  bool route_ndr_nets = true;
  // Sec. 3.6: wire types held by the fast grid ("a restricted set of
  // frequent wire types"): the default rule and the NDRs used by the most
  // nets, at most 5 (FastGrid::kMaxWireTypes), each by at least
  // fast_ndr_permille / 1000 of the nets; the others are answered by the
  // distance rule checker. Every fast wire type adds its fields to every
  // fast-grid build and update over the whole chip.
  int fast_wire_types = 5;
  int fast_ndr_permille = 10;
  // Interval property (ii) also for vias (Sec. 4.1); 0 relaxes vias per
  // vertex and lets intervals ignore via availability.
  bool interval_via_property = true;
  // Among interval events with equal key, process the one with the
  // smallest future cost first; Algorithm 4 (line 12) takes the largest.
  // Both are exact; this order reaches targets without labeling the whole
  // last flat layer of equal-length shortest paths.
  bool interval_nearest_first = false;
  // Sec. 4.4: bound on the depth of a rip-up sequence; a failed sequence
  // restores the original routing.
  int ripup_depth = 3;
  // Later passes over unrouted nets use more rip-up effort and a larger
  // routing area (Sec. 4.4, last sentence).
  int ripup_passes = 2;
  // Ahrens et al., arXiv:2111.06169, Sec. 5.2: legal track-assignment wires
  // become reservations of their net, usable by it at cost factor
  // discount_numerator / discount_denominator and blocked for other nets.
  bool reservations = false;
  int discount_numerator = 3;
  int discount_denominator = 4;
  // Lowest track-graph layer (0 = bottom routing layer) with reservations.
  int reserve_min_layer = 0;
  // Future cost: 0 = pi_H of the 2013 paper (Sec. 4.1); arXiv:2111.06169
  // potentials 1 = l1 (Table 3), 2 = simple model (Theorem 3), 3 = general
  // model (Section 4, guide area and discounts), 4 = Gester et al. 2013,
  // Sec. 4.1: the general (blockage-aware) model only for connections
  // whose guide path detours by at least potential_detour_tiles, pi_H
  // otherwise, 5 = hybrid: simple model by default, general model when the
  // guide path detours (or a dilated fallback runs) and the search area has
  // at least potential_general_min_tiles allowed tiles.
  int potential = 2;
  int potential_detour_tiles = 2;
  int potential_general_min_tiles = 400;
  // Cluster nearby target access options per (pin, layer) into compact
  // single-layer TargetBoxes for both pi_H and PotentialOracle.
  bool target_box_clustering = true;
  // Vertex search: inline zero-reduced-cost / direct-continuation preferred-
  // direction ray fast-forward with single-unpack fast-grid words and
  // neighbor-track spread/jog reuse. Bit-exact with the plain vertex search.
  bool ray_fast_forward = true;
  // Vertex search: exact O(1) L/Z pattern probe before setting up the search
  // window and A* heap (accepts only globally optimal legal paths).
  bool pattern_fast_path = true;
  // Debug: repeat every search that used a potential with pi_H and count
  // cost differences (a feasible potential has none).
  bool potential_check = false;
  // pi_H with the exact via-stack bound lb_via of Sec. 4.1 and the
  // smallest terminal cost per target box; 0 keeps dz * (cheapest via).
  bool exact_future_cost = true;
  // Sec. 4.2 wire spreading: extra cost (pitches of the layer) of a wire
  // vertex beside an occupied track, in GCells whose global routing
  // utilization (dbGCellGrid usage / capacity) is at most
  // spread_utilization percent. Selects the vertex search.
  bool spreading = true;
  // After routing, replace "via up, a wire on the layer above, via down"
  // (nothing else of the net on that wire) by a wrong-way wire on the lower
  // layer when it is legal against other nets: two vias fewer.
  bool collapse_bridges = true;
  // Also the reverse: a wire on the lower layer between two vias up (nothing
  // else of the net on it) becomes a wrong-way wire on the upper layer.
  bool collapse_lower_bridges = true;
  // Honor GR antenna jumpers (net->hasJumpers()): penalize off-guide tiles
  // during search and skip collapsing upper bridges on jumpered nets.
  bool preserve_antenna_jumpers = true;
  // Post-route DRC-verified antenna layer-jumper insertion before writeNets()
  // to resolve residual lower-layer antenna violations without diode ECOs.
  bool post_route_antenna_jumpers = true;
  // Post-route multi-cut (double-via) DFM upgrade before writeNets():
  // 0 = off, 1 = explicit LEF multi-cut vias only, 2 = also synthesize
  // 1x2 / 2x1 double-cut vias from VIARULE GENERATE rules.
  int multi_cut_vias = 1;
  // Also spread on layers whose wires must stay on tracks in the preferred
  // direction (unidirectional, LEF58 right-way-on-grid-only).
  bool spread_unidirectional = false;
  int spread_cost = 1;
  int spread_utilization = 70;
  // Sec. 2.1 / 4.2: spread where global routing assigned the net extra
  // space (net property of `global_route -bonnroute` with extra_space 1);
  // without any such property the GCell congestion tiles are used.
  bool spread_from_extra_space = true;
  // Timing-driven targeted wire spreading (Issue #39, all opt-in / default
  // off): when spread_critical_only is enabled, only clock nets (if
  // spread_critical_clocks), nets with GR extra space, and timing-critical
  // signal nets (from kTimingProperty) incur spreading; non-critical nets skip
  // spreading to recover the chip-wide spreading runtime/via overhead.
  bool spread_critical_only = false;
  double spread_critical_share = 0.0;
  double spread_slack_margin_ps = 0.0;
  bool spread_critical_clocks = true;
  // Optional: non-critical nets spread only away from critical-level wires
  // (RipupLevel >= critical_ripup_level) instead of all occupied tracks.
  bool spread_protect_critical = false;
  // P24 Sec. 5.1 per-net layer-range additive penalty (0 = disabled):
  // layers with 1-based routing level < min_layer incur an additive wire/jog
  // penalty of penalty * (min_layer - level) * wire_unit per DBU.
  int clock_min_layer = 0;
  int clock_layer_penalty = 0;
  double clock_layer_min_hpwl = 0.0;  // microns (0 = all clock nets)
  int critical_min_layer = 0;
  int critical_layer_penalty = 0;
  double critical_layer_share = 0.0;
  double critical_layer_min_hpwl = 0.0;  // microns (0 = all critical nets)
  // Include the top-N (or top share) worst-slack timing-critical signal nets
  // in the critical_nets priority routing step before regular nets.
  int critical_signal_priority = 0;
  double critical_signal_priority_share = 0.0;
  // Off-track pin access (Sec. 3.7, 3.8, 4.3, 4.4): per pin a catalogue of
  // shortest tau-feasible paths on the blockage grid to on-track points
  // within `offtrack_radius` pitches, primary paths per circuit class by
  // destructive bounding. 0 selects the previous access stubs from
  // OpenROAD access points and greedy reservations.
  bool offtrack_access = true;
  int offtrack_radius = 2;
  // Regenerate a pin's catalogue when fewer of its paths remain feasible
  // (Sec. 4.4 "If no or only a small number of access paths remains
  // feasible, we dynamically generate new access paths").
  int offtrack_regenerate = 2;
  // Minimum segment length tau in DBU; 0 derives it from the same-net
  // rules (Sec. 3.7). `offtrack_notch_tau` adds notch spacing + width.
  int offtrack_tau = 0;
  bool offtrack_notch_tau = false;
  // Blockage grid of a catalogue search: the Hanan lines alone, and one
  // search state per grid vertex, where tau is at most the manufacturing
  // grid (every coordinate is on that grid, so any two lines are at least
  // tau apart and every Hanan-grid path is tau-feasible). 0 keeps
  // Algorithm 3's lines at multiples of tau and the five direction states.
  bool offtrack_hanan_grid = true;
  // Among catalogue paths of equal cost, prefer the least preferred-
  // direction wire off the tracks of the search layers (lexicographic
  // tie-break; path costs unchanged): paths jog onto a track at the access
  // point instead of running beside the tracks. 0: ties resolve by the
  // search order.
  bool offtrack_on_track_ties = true;
  // D10: catalogues per pin class instead of per circuit class. The key of
  // a pin holds only its own search inputs that are equal between
  // instances of a master (local frame): master, pin, access points with
  // their vias and preferred marks, the instance's own shapes and the
  // tracks within the pin's search reach. Each class's catalogue is
  // generated at its first pin; every other pin maps it, keeps the paths
  // legal at the member, and generates its own catalogue when fewer than
  // min(offtrack_regenerate, catalogue size) remain. Selection per
  // instance. Needs access_classes.
  bool offtrack_pin_classes = true;
  // Parallelize buildOffTrackAccess member mapping, legality checking,
  // selection and reservation setup via deterministic spatial checkerboard
  // rounds. 0: serial member resolution/reservations (baseline); 1: parallel
  // checkerboard with incremental FastGrid updates; 2: parallel checkerboard
  // with batched ShapeGrid reservations + parallel FastGrid rebuild on touched
  // layers.
  int offtrack_parallel_setup = 2;
  // M3 statistics (verbose log, results unchanged): circuit classes with
  // one signature component left out, pin-key classes, and the blockage
  // grid lines of both grids.
  bool offtrack_access_stats = false;
  // D10 sampled comparison: every n-th member pin also generates its own
  // catalogue, compared with the mapped one (0: off; results unchanged).
  int offtrack_catalogue_sample = 0;
  // Access report (verbose log, results unchanged): wire sharing of the
  // catalogues and off-track wire and blocked tracks of the primary paths
  // after setup; pins without a primary path, pins of failed connects
  // (no feasible access option) and nets left to FlexDR, each listed up to
  // this many lines (0: off).
  int offtrack_access_report = 0;
  // With offtrack_hanan_grid: an instance whose selection leaves a pin with
  // a catalogue unassigned recomputes its catalogues on the Algorithm 3
  // grid (five states, no on-track ties) and solves again; the result that
  // assigns more pins is kept (ties: the Hanan one). 0: Hanan catalogues
  // only.
  bool offtrack_algorithm3_fallback = true;
  // An instance whose selection leaves a pin with a catalogue without a
  // primary path repeats the selection with other catalogues of its pins
  // (br::selectionCompletionVariants): every access point of a pin at equal
  // cost (the preference for the access point pin access chose fills a
  // catalogue with that point's paths), on the configured grid and on the
  // Algorithm 3 grid, then twice more with one more pitch of radius and
  // twice the paths. The first selection that gives every pin a primary
  // path is kept (DRT-9240). 2: the catalogues with all access points
  // alike at the catalogue size come before the Algorithm 3 fallback; 1:
  // all of them after it; 0: off. An instance whose selection is complete
  // keeps its catalogues and primary paths.
  int offtrack_complete_selection = 2;
  // Reuse a circuit class's catalogues and conflict-free solution for all
  // its instances; 0 solves every instance separately.
  bool access_classes = true;
  // Circuit signature area: the instance box expanded by this many pitches
  // of the lowest track layers (Sec. 4.3 "expanding the bounding area").
  // Paths mapped from the class representative are checked at each member.
  int access_class_margin = 0;
  // Off-track access also for pins of block (macro) instances; 0 keeps the
  // access stubs there (see OffTrack.md).
  bool offtrack_macro_pins = false;
  int access_node_limit = 20000;
  // Weights of the conflict-free solution (Sec. 4.3), in pitches of the
  // bottom track layer: per blocked track, per missing on-track
  // continuation direction; spreading per DBU two endpoints are closer than
  // two pitches.
  int access_track_weight = 1;
  int access_direction_weight = 1;
  int access_spread_weight = 1;
  // LEF58 end-of-line spacing (ENDTOEND), EOLKEEPOUT, CORNERSPACING and
  // cut class spacing tables in the routing space (Lef58Rules.md); 0 keeps
  // drt's EOL summary as the line-end rule and the plain cut spacing.
  bool lef58_rules = true;
  // Same-net cut spacing and via pad rules between the vias of a net: the
  // vertex search refuses a via whose cut or far pad violates them against
  // the via that entered the layer, or whose cut violates them against the
  // net's earlier cuts (Lef58Rules.md).
  bool same_net_vias = true;
  // Same-net rules in the vertex search as a label system (SameNetLabels.md;
  // Ahrens 2020, Sec. 4.5 to 4.7). Every path of a search is checked against
  // the rules between its vias, the access paths at its two ends and the
  // net's pins and routed connections. 1: a path that violates a rule is
  // searched again on (vertex, label type), and the new path replaces it
  // when it has fewer violations. 2: that search runs for every path (a
  // measurement; the routing equals that of 1). 3: the paths are checked
  // and kept, no label search (an observation; the routing equals that of
  // 0). 0: off.
  int same_net_labels = 1;
  // The label search of a connection settles at most this multiple of the
  // vertices its plain search settled (0: no bound).
  int same_net_label_effort = 32;
  // The path of the label search costs at most this many pitches of the
  // bottom layer more than the plain path (0: no bound).
  int same_net_label_detour = 0;
  // With notch_fill: pairs of the net's metal that notch_fill can join
  // (SameNetLabelRules::notchFillable) are no violation of the label rules.
  // 0: every separated pair closer than the rules counts.
  bool same_net_label_notch_exempt = true;
  // Same-net post-processing of each connection (Sec. 4.4).
  bool postprocess = true;
  // Fill the gap between two separated pieces of one net's metal (wires,
  // via pads, patches, pins) that are closer than drt's spacing, with a
  // patch wire, when the fill is legal against other nets (same-net
  // spacing of via pads and pins, which the path post-processing does not
  // see).
  bool notch_fill = true;
  // Rip-up sequences (Sec. 4.4) for the nets the parallel phases leave,
  // also when `ripup` is off (2013-improved).
  bool final_ripup = true;
  // Effort budget of that phase in percent of the vertices settled by the
  // parallel phases (0: unlimited).
  int final_ripup_effort = 10;
  // The base of that budget leaves out the vertices settled by speculative
  // tail attempts decided as conflicts (searched again in a later batch), so
  // larger tail batches (tail_batch_max) do not lengthen the serial rip-up
  // phase by their re-searches. 0: every settled vertex counts.
  bool ripup_effort_conflicts_excluded = false;
  // A fixed budget of that phase in settled vertices, in place of the
  // percentage (for comparisons at an equal budget, e.g. the budget a
  // default run logged in DRT-9136). 0: final_ripup_effort.
  int64_t final_ripup_budget = 0;
  // Number of root rip-up searches to precompute in parallel. Decisions,
  // recursive victims, history and effort budgets keep their serial order.
  // 0 disables; incremental and spatial rip-up strategies use their own path.
  int speculative_ripup = 0;
  // Skip that phase when more than this percentage of the nets failed.
  int final_ripup_max_share = 2;
  // Bounded, cross-partition recovery of the last unresolved connections.
  int conflict_passes = 0;
  // Experimental number of alternate conflict groups per residual net.
  int joint_repair = 0;
  // Reconnect rejected alternatives on the selected layout. 2 also retries
  // incomplete groups with the pin constraints learned during search. At
  // 3 and 4, reserve work for displaced routes and follow new pin failures.
  int joint_augment = 0;
  // Protect nearby pin entries and reuse the last tree on the first retry.
  // Half-window along the track, in layer pitches. Zero disables.
  int joint_pin_radius = 0;
  // 0: conventional cleanup, 1: accept a clean native solution, 2: require it.
  int native_closure = 0;
  // Check local via and same-net metal repairs against the geometry checker.
  bool repair_markers = false;
  // Catalogue paths start at the pin's OpenROAD access points (1) or
  // anywhere on the pin (0, as in the paper). FlexDR's clean-up needs every
  // pin contact at an access point, so 0 is incompatible with it (see
  // OffTrack.md; the final contact guard then drops affected nets).
  bool offtrack_from_access_points = true;
  // Prefer the access point pin access chose for each pin (its
  // conflict-free pattern): paths from the pin's other access points start
  // with a penalty of pin_cost pitches, as for the access stubs; 0 treats
  // all access points alike.
  bool offtrack_preferred_access_points = true;
  // Sec. 4.1 searches: per-worker label budget in MB (0: unlimited); a
  // search that would exceed it stops without a path (counted).
  int search_label_mb = 512;
  // Fast grid (Sec. 3.6) in the dense encoding: layers keep one word per
  // track-graph vertex (and via position) instead of runs, within
  // fast_grid_memory_mb MB of dense arrays, layers taken bottom-up; the
  // other layers keep the run encoding. Same words, same results.
  bool fast_grid_dense = false;
  int fast_grid_memory_mb = 512;
  // FlexDR clean-up after BonnRoute. FlexDR's iterations 0-2 run in
  // incremental mode, which reroutes only nets without initial routing
  // (the nets BonnRoute left) and keeps every BonnRoute net fixed; iteration
  // 3 is the first that rips up nets at violations. After iteration 0 (which
  // routes the left nets and checks every tile), the clean-up runs the first
  // cleanup_incremental_iterations of the incremental iterations 1 and 2 and
  // continues with iteration 3; 2 is FlexDR's own sequence. With 1, the
  // left nets get one more reroute pass before iteration 3 and the result
  // stays within the spread of BonnRoute routings; 0 hands more markers to
  // iteration 3, which then rips up BonnRoute nets (more vias).
  int cleanup_incremental_iterations = 1;
  // Attempts per net and worker while the BonnRoute wires are locked.
  // Zero keeps FlexDR's schedule. Unlike cleanup_incremental_iterations,
  // this preserves the shifted passes and their boundary changes.
  int cleanup_incremental_attempts = 0;
  // In the incremental iterations, a FlexDR worker whose nets all carry
  // initial routing has nothing to reroute; it runs the design-rule check
  // (with FlexGC's patches) and writes back the same result without
  // building the maze grid graph. The routing result equals that of the
  // full worker (bit-identical result files).
  bool cleanup_check_only_workers = true;
  // Before FlexDR's iteration 0, run the connectivity check that otherwise
  // follows iteration 0 over BonnRoute's nets (all are marked modified): it
  // removes objects that are not on a connecting path (e.g. a pin-layer
  // segment next to a via whose pad already touches the pin) and shrinks
  // overshooting segments. Iteration 0 then checks the geometry FlexDR keeps;
  // the Recheck markers of this check are dropped, since iteration 0 checks
  // every tile.
  bool cleanup_normalize_initial_routing = true;
  // In FlexDR's marker-driven grid iterations (iteration 3 on), workers of
  // later checkerboard batches start ahead of their batch on idle threads;
  // a worker's result is kept when it read the design state its batch starts
  // from. The routing result equals that of the batch-by-batch run
  // (bit-identical result files); 0 runs batch by batch.
  bool cleanup_grid_workers_ahead = true;
  // FlexDR's clean-up after the first routing, iterations 3 to 16: how often
  // a worker reroutes one net (FlexDR's mazeEndIter, 8 in its own flow). A
  // worker that still has violations after that many reroutes of a net ends;
  // its result is written back when it has no more markers than before, and
  // the next iteration continues with shifted tiles. 0 keeps FlexDR's value.
  // From iteration 17 on FlexDR's value applies.
  // Default 0: with 4 the FlexDR time spread over ibex routings narrows on
  // the tuning routings but widens on held-out ones (round ga6).
  int cleanup_reroutes_per_net = 0;
  // Track assignment runs after BonnRoute instead of before it, for the nets
  // left to FlexDR only, and sees BonnRoute's routing as obstacles. FlexDR
  // reads track assignment only for those nets (their tile-boundary pins in
  // iteration 0). With reservations 1, BonnRoute reads track assignment
  // before routing, so track assignment keeps its place before BonnRoute.
  bool left_net_track_assignment = true;
  // Debug (Sec. 5.1): record the global routing tiles that the search and
  // the commit of every net read and write in the shape grid and the fast
  // grid, compare them with the net's tile box and its partition region, and
  // report how far beyond the net's core tile box each step reaches. The
  // routing is unchanged.
  bool partition_check = false;
  // Debug (dependency replay): with partition_check, write per region net
  // (partitions) and per rip-up box task the seconds, the schedule box and
  // the accessed tiles per structure, layer and read / write (tile boxes for
  // region nets, tiles for rip-up tasks) and the nets a rip-up task changed
  // to $RESULTS_DIR/bonnroute_dependency_trace.txt. Setting it sets
  // partition_check. The routing is unchanged.
  bool dependency_trace = false;
  // Ahrens et al., arXiv:2111.06169, Sec. 5.2 incremental routing: a
  // detailed_route -bonnroute call on a design that already carries routing
  // (the antenna-repair ECO) routes the nets that need routing against the
  // existing routing (rip-up and reroute included) and writes them; FlexDR
  // then only checks the changed regions and repairs markers
  // (BrIncremental.cpp). Default in every profile: the full-flow E2E (eco
  // line, round r1) gives final DRC 0 and no more antenna nets than the
  // FlexDR ECO on jpeg/ibex sky130hd, aes nangate45/asap7.
  bool incremental = true;
  // Keep the routing space alive across detailed_route calls and update it
  // with the design changes since the previous call; 0 rebuilds it from the
  // design and its routing in every incremental call.
  bool incremental_resident = true;
  // Input wires shorter than this many pitches of their layer that connect
  // only to illegal input wires get no reservation (Sec. 5.2).
  int reserve_short_pitches = 2;
  // In incremental calls (whatever the profile), legal input wires are
  // reservations of their net at the discount (Sec. 5.2: the input is a
  // legal detailed routing); the first call is unaffected. The search of
  // incremental calls is then the vertex search with discounted runs.
  bool incremental_reservations = true;
  // Future cost of incremental calls (values of `potential`); 3 is the
  // general model with discounts used in the paper's Tables 4 and 6.
  int incremental_potential = 3;
  // Rip-up sequences (ripup_depth, ripup_passes) for the nets that fail in
  // incremental calls, whatever `ripup` is for the first call.
  bool incremental_ripup = true;
  // Debug: at the start of every incremental call, count the routing shapes
  // of the design (wires, vias, patches of nets whose routing did not
  // change) that no shape of the routing space covers. 1 reports the count,
  // 2 also stops with an error when it is not 0.
  int incremental_check = 0;
  // C5 step 1 (design lead/cleanup/C5-revised.md): after routing, check
  // every via whose bottom pad lies on a pin shape of its own net with
  // FlexPA's via check (FlexGC, as FlexPA::isViaViolationFree), and with
  // every other via definition of the access point when it fails. Prints
  // statistics and one line per failing via; the routing is unchanged.
  int start_check = 0;
  // After FlexDR, extend routed metal on IO pins to the layer's minimum
  // area without counting pin-purpose shapes. Each patch is checked against
  // the final geometry with FlexGC before it is written. Summary DRT-9263.
  bool io_pin_area = true;
  // C5 step 2 (lead/cleanup/C5-revised.md, rule 3'): the searches place a
  // via whose bottom pad overlaps a pin shape of its own net only at an
  // access point whose FlexPA via definitions include the via, or where the
  // start check passes with same-net markers only; elsewhere on the pin the
  // path leaves the pin on the pin layer first. The check runs once per
  // instance class (master, orientation, offset in master coordinates, via
  // definition) before routing; the searches look the result up.
  bool planar_first = true;
  // Incremental calls: a new antenna-cell pin (diode of repair_antennas
  // -keep_detailed_wires) of a net whose kept routing joins all its other
  // pins connects on the lowest track layer to the kept metal of the nearest
  // other pin's node at that layer (the gate the diode serves), so that the
  // diode is on the gate's node for every antenna ratio of that layer and
  // above. Falls back to the unrestricted connection when that fails.
  bool incremental_diode_node = true;
  bool verbose = true;
  // Algorithm profile: 0 = 2013-improved (default), 1 = 2013-reimpl,
  // 2 = 2021 (2013-reimpl plus Ahrens et al., arXiv:2111.06169).
  // Setting `profile` assigns the bundle in applyProfile(); parameters set
  // afterwards override it.
  int profile = 0;

  bool set(const std::string& name, double value);
  bool operator==(const BonnRouteDRParams&) const = default;
  void applyProfile(int which);
  const char* profileName() const;
};

}  // namespace drt
