# Detailed Routing

The Detailed Routing (`drt`) module in OpenROAD is based on the open-source
detailed router, TritonRoute. TritonRoute consists of several main 
building blocks, including pin access analysis, track assignment,
initial detailed routing,  search and repair, and a DRC engine.
The initial development of the
[router](https://vlsicad.ucsd.edu/Publications/Conferences/363/c363.pdf)
is inspired by the [ISPD-2018 initial detailed routing
contest](http://www.ispd.cc/contests/18/).  However, the current framework
differs and is built from scratch, aiming for an industrial-oriented scalable
and flexible flow.

TritonRoute provides industry-standard LEF/DEF interface with
support of [ISPD-2018](http://www.ispd.cc/contests/18/) and
[ISPD-2019](http://www.ispd.cc/contests/19/) contest-compatible route
guide format.

## Commands

```{note}
- Parameters in square brackets `[-param param]` are optional.
- Parameters without square brackets `-param2 param2` are required.
```

### Detailed Route

This command performs detailed routing.

For incremental routing, the final track-assignment repair pass skips panels
whose guides all belong to nets with existing detailed wiring. Panels that
contain unwired nets retain the full guide cost context. Earlier passes and
passes spanning multiple worker batches retain every panel, since their
assignments can affect subsequent track assignment.

Developer arguments
- `-or_seed`, `-or_k`

Distributed arguments
- `-distributed` , `-remote_host`, `-remote_port`, `-shared_volume`, `-cloud_size`

Pin Access arguments
- `-via_in_pin_bottom_layer`, `-via_in_pin_top_layer`, `-via_access_layer`, `-min_access_points`

```tcl
detailed_route 
    [-output_maze filename]
    [-output_drc filename]
    [-output_guide_coverage filename]
    [-drc_report_iter_step step]
    [-db_process_node name]
    [-disable_via_gen]
    [-droute_end_iter iter]
    [-via_in_pin_bottom_layer layer]
    [-via_in_pin_top_layer layer]
    [-via_access_layer layer]
    [-or_seed seed]
    [-or_k k]
    [-bottom_routing_layer layer]
    [-top_routing_layer layer]
    [-verbose level]
    [-distributed]
    [-remote_host rhost]
    [-remote_port rport]
    [-shared_volume vol]
    [-cloud_size sz]
    [-clean_patches]
    [-no_pin_access]
    [-bonnroute]
    [-min_access_points count]
    [-save_guide_updates]
    [-repair_pdn_vias layer]
    [-single_step_dr]
    [-adaptive_strategy]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-output_maze` | Path to output maze log file (e.g. `output_maze.log`). |
| `-output_drc` | Path to output DRC report file (e.g. `output_drc.rpt`). |
| `-output_guide_coverage` | Path to output guide coverage file (e.g. `sample_coverage.csv`). |
| `-drc_report_iter_step` | Report DRC on each iteration which is a multiple of this step. The default value is `0`, and the allowed values are integers `[0, MAX_INT]`. |
| `-db_process_node` | Specify the process node. |
| `-disable_via_gen` | Option to diable via generation with bottom and top routing layer. The default value is disabled. | 
| `-droute_end_iter` | Number of detailed routing iterations. The default value is `-1`, and the allowed values are integers `[1, 64]`. |
| `-via_in_pin_bottom_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-via_in_pin_top_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-via_access_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-min_access_points` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-or_seed` | Refer to developer arguments [here](#developer-arguments). |
| `-or_k` | Refer to developer arguments [here](#developer-arguments). |
| `-bottom_routing_layer` | Deprecated. Use the `set_routing_layers` command instead. |
| `-top_routing_layer` | Deprecated. Use the `set_routing_layers` command instead. |
| `-verbose` | Sets verbose mode if the value is greater than 1, else non-verbose mode (must be integer, or error will be triggered.) |
| `-distributed` | Refer to distributed arguments [here](#distributed-arguments). |
| `-remote_host` | Refer to distributed arguments [here](#distributed-arguments). |
| `-remote_port` | Refer to distributed arguments [here](#distributed-arguments). |
| `-shared_volume` | Refer to distributed arguments [here](#distributed-arguments). |
| `-cloud_size` | Refer to distributed arguments [here](#distributed-arguments). |
| `-clean_patches` | Clean unneeded patches during detailed routing. | 
| `-no_pin_access` | Disables pin access for routing. |
| `-bonnroute` | Run the experimental BonnRoute detailed router, followed by FlexDR routing and DRC repair by default. See `native_closure` to gate or disable the search. |
| `-save_guide_updates` | Flag to save guides updates. |
| `-repair_pdn_vias` | This option is used for PDKs where M1 and M2 power rails run in parallel. |
| `-adaptive_strategy` | Enable closed-loop adaptive search-and-repair schedule. The default value is disabled. |

#### Developer arguments

Some arguments that are helpful for developers are listed here.  

| Switch Name | Description |
| ----- | ----- |
| `-or_seed` | Random seed for the order of nets to reroute. The default value is `-1`, and the allowed values are integers `[0, MAX_INT]`. | 
| `-or_k` | Number of swaps is given by $k * sizeof(rerouteNets)$. The default value is `0`, and the allowed values are integers `[0, MAX_INT]`. |

### BonnRoute Profile

Select one of two BonnRoute algorithm profiles for global
(`global_route -bonnroute`) and detailed (`detailed_route -bonnroute`)
routing. Parameters set afterwards with `set_bonnroute_param` or
`set_bonnroute_dr_param` override the profile.

```tcl
set_bonnroute_profile name
```

| Name | Meaning |
| ----- | ----- |
| `2013-improved` | Default. Gester et al. 2013 with measured optimizations: vertex search, speculative tail batches, unresolved nets to FlexDR; GR oracle with the l1 goal-oriented bound and deterministic frozen-price batches. |
| `2021` | `2013-reimpl` plus the bulk routing setting of Ahrens et al., arXiv:2111.06169 (Table 3): the general-model potential for every DR search, in the interval search. Reservations with the 3/4 discount (`set_bonnroute_dr_param reservations 1`) belong to that paper's incremental routing, which starts from a legal detailed routing; see the 2021 TODO list in [the fidelity notes](BonnRouteFidelity.md#2021-todo). |
| `2013-reimpl` | Gester et al. 2013 as written: interval search with property (ii) for vias and the Algorithm 4 tie order, rip-up sequences, the partition sequence to its end; GR oracle with landmark goal orientation and concurrent price updates. Results vary between runs. See [the fidelity notes](BonnRouteFidelity.md) for what remains different. |

### BonnRoute Detailed Routing Parameters

Set BonnRoute detailed routing parameters before `detailed_route -bonnroute`.
Unknown names are errors.

```tcl
set_bonnroute_dr_param name value
```

| Name | Default | Meaning |
| ----- | ----- | ----- |
| `via_cost` | `4` | Via cost in pitches of the lower routing layer. |
| `collapse_bridges` | `1` | After routing, replace a via up, one wire on the layer above and a via down (nothing else of the net on that wire) by a wrong-way wire on the lower layer when it is legal against other nets and the layer allows wrong-way wires: two vias fewer. |
| `collapse_lower_bridges` | `1` | With `collapse_bridges`, also the reverse: a wire on the lower layer between two vias up (nothing else of the net on it) becomes a wrong-way wire on the upper layer when that is legal. |
| `jog_factor` | `4` | Non-preferred direction wire cost multiplier. |
| `jog_factor_low` / `jog_low_utilization` | `0` / `50` | Vertex search: jogs cost `jog_factor_low` (0: off) in GCells whose global routing usage of the layer is at most `jog_low_utilization` percent of its capacity, `jog_factor` elsewhere (a wrong-way wire blocks the crossing tracks it uses). |
| `ripup_cost` | `40` | Base rip-up penalty in pitches of the bottom routing layer. |
| `max_ripups` | `3` | Maximum rip-ups per net. |
| `conflict_passes` | `0` | Up to 8 serial passes on unresolved nets across partition boundaries. Check access paths against protected shapes during rip-up even with a single rip-up level. Each pass adds a million settled vertices to the total budget, one more allowed rip-up per victim and up to two extra levels of recursion. Retain partial high-fanout trees on the first pass, vary the starting pin on later attempts and roll back an incomplete group. |
| `repair_markers` | `0` | Prefer pin access clear of foreign corners, allow same-net notch fills to overlap and try bounded local metal patches and via substitutions on the first routing. Each trial must remove its target without creating a new local marker. |
| `native_closure` | `0` | `0`: normal FlexDR cleanup. `1`: skip FlexDR search if the BonnRoute result passes connectivity normalization and full-design DRC; otherwise use the normal fallback. `2`: require closure, reporting an error before fallback. Strict mode requires local, non-step routing. Imported markers or MAXSPACING rules require fallback. |
| `critical_ripup_level` | `1` | Rip-up level (1..6) of the routed shapes of critical nets (clock and NDR nets, routed first); other nets have level 1. |
| `first_pass_ripup_level` | `1` | The first rip-up pass removes routed shapes up to this level; later passes up to 6. A rip-up sequence whose victims include a net above the pass's level is rolled back. |
| `region_ripup_effort` | `0` | A net whose connection fails inside its partition region gets a rip-up sequence there: victims at most `first_pass_ripup_level` whose area dilated by `retry_dilation` lies inside the region, rerouted there; the sequences of a region settle at most this percentage of the vertices its connections settled. A failed sequence is rolled back and the net goes on to the serial rip-up phase. `0`: no region sequences. |
| `keep_partial` | `1` | A net whose connection fails in a partition region keeps the connections it closed (committed; its reservations stay active); every later stage (dilated retry, tail, rip-up) routes only the terms not joined yet. Nets still partial after the rip-up phase are removed and left to FlexDR whole. |
| `connection_path_first` | `0` | Level per connection (paper Sec. 4.4: the routing area belongs to a connection). `1`: in a connect without rip-up, every connection is searched in its own guide-path area first, also when the net continues in the dilated area (`retry_dilation`) or a later rip-up pass widened it; a connection without a path there is searched in the net's whole dilated area. With `keep_partial`, a net that continues in the dilated area keeps the connections its attempt in the guide area closed and searches only the remaining ones. `2`: also in rip-up mode, where a connection is first searched without rip-up in its guide-path area, between the access options that are legal without rip-up, and with rip-up in the whole dilated area when that finds no path. `0`: a net in a dilated area and a net in rip-up mode search every remaining connection in the whole dilated area. |
| `ripup_partitions` | `0` | Before each pass of the serial rip-up queue, this many rounds of partition regions run the queued nets' rip-up sequences in parallel (victims resident in the region; each region gets the serial budget times its share of the queued nets); the serial loop handles the rest. `0`: serial only. |
| `speculative_ripup` | `0` | Precompute root rip-up searches for a batch of at most this many queue entries (maximum 256), then validate read dependencies and make decisions in the original serial order. Changed dependencies trigger serial re-search. The settled-vertex budget counts accepted work once; discarded precomputations are reported separately. Incremental routing, `ripup_boxes`, `ripup_partitions` and zero-depth sequences keep their existing execution. See [the execution contract](src/br/SpeculativeRipup.md). |
| `ripup_boxes` | `0` | The rip-up queue runs in chunks under an ordered box schedule: a net's rip-up sequence stays inside its routing area widened by `ripup_box_margin` tiles (victims resident there) and starts when every earlier sequence of the chunk whose box meets its box has returned, so the results equal the serial order of the chunk at every thread count. A sequence that failed at the limit of its box runs again with 4 x the margin, then over the whole chip. Takes precedence over `ripup_partitions`; incremental calls keep the serial queue. |
| `ripup_box_margin`, `ripup_box_chunk` | `4`, `64` | Margin of a sequence's box in global routing tiles, and the largest chunk. Under an effort budget (`final_ripup_effort`) the first chunk of a pass holds at most 16 sequences and a later chunk at most the remaining budget divided by the mean effort of the pass's sequences so far. |
| `ripup_box_chunk_retry`, `ripup_box_order` | `0`, `0` | With `ripup_boxes`: `ripup_box_chunk_retry 1` runs a sequence that failed at the limit of its box again with 4 x the margin in the same chunk, after the chunk's first sequences and scheduled by the larger box (`0`: in the next chunk). `ripup_box_order 1` runs a chunk's sequences in layers of pairwise disjoint boxes (first fit in queue order), so a chain of waiting sequences holds at most one sequence per layer. Both define the serial order the results equal; results stay the same at every thread count. |
| `max_access_jog` | `2` | Maximum pin-to-track jog in pitches (access stubs, `offtrack_access 0`). |
| `max_access_options` | `8` | Maximum access options (catalogue paths) retained per pin. |
| `pin_cost` | `2` | Extra cost of a non-preferred access point, in pitches (access stubs). |
| `offtrack_access` | `1` | Off-track pin access (Sections 3.8, 4.3): per pin a catalogue of shortest minimum-segment-length paths on the blockage grid, primary paths per circuit class by destructive bounding; `0` uses OpenROAD access points with short stubs and greedy reservations. |
| `offtrack_radius` | `2` | Radius of the on-track endpoints of catalogue paths around the pin, in pitches. |
| `offtrack_regenerate` | `2` | Generate a pin's catalogue again against the current routing when fewer of its paths are feasible (Section 4.4). |
| `offtrack_tau` | `0` | Minimum segment length in DBU; `0` derives it per layer from the same-net rules (Section 3.7). |
| `offtrack_notch_tau` | `0` | `1` adds notch spacing plus width to the derived minimum segment length. |
| `offtrack_hanan_grid` | `1` | Catalogue searches on the Hanan grid with one state per grid vertex where the minimum segment length is at most the manufacturing grid (same path costs, fewer vertices); `0` uses Algorithm 3's grid and five direction states. |
| `offtrack_on_track_ties` | `1` | Among catalogue paths of equal cost, the one with the least preferred-direction wire off the tracks (lexicographic tie-break; path costs unchanged). |
| `offtrack_pin_classes` | `0` | Off-track catalogues per pin class: the key holds only the pin's own search inputs (master, pin, access points with vias and preferred marks, the instance's own shapes and the tracks within the pin's reach, local frame). Each class's catalogue is generated at its first pin; other pins map it, keep the paths legal there and generate their own when fewer than `min(offtrack_regenerate, catalogue size)` remain; selection per instance. |
| `offtrack_access_stats` | `0` | `1` logs the off-track access statistics (circuit classes with one signature component left out, pin-key classes, blockage-grid lines of both grids); results unchanged. |
| `offtrack_catalogue_sample` | `0` | With `offtrack_pin_classes 1`: every n-th member pin also generates its own catalogue and compares (target, cost) with the mapped one (log only). |
| `offtrack_access_report` | `0` | Verbose log only: wire sharing of the catalogues, off-track wire and blocked tracks of the primary paths, pins without a primary path, pins of connects failed for access and nets left to FlexDR (DRT-9160 to DRT-9164), up to n lines per list. |
| `offtrack_algorithm3_fallback` | `1` | With `offtrack_hanan_grid 1`: an instance whose selection leaves a pin with a catalogue unassigned recomputes its catalogues on the Algorithm 3 grid (five states, no on-track ties), solves again and keeps the result that assigns more pins (DRT-9165). |
| `offtrack_complete_selection` | `2` | An instance whose selection leaves a pin with a catalogue without a primary path repeats the selection with other catalogues of its pins: every access point of a pin at equal cost, on the configured grid and on the Algorithm 3 grid, then twice more with one more pitch of radius and twice the paths. The first selection that gives every pin a primary path is kept (DRT-9240). `2` tries the catalogues with all access points alike before the Algorithm 3 fallback, `1` tries all of them after it, `0` keeps the fallback alone. Instances whose selection is complete are unchanged. |
| `access_classes` | `1` | Share catalogues and conflict-free solutions within circuit classes; `0` solves every instance separately. |
| `access_node_limit` | `20000` | Node limit of destructive bounding per circuit; beyond it the greedy choice is used. |
| `access_track_weight` / `access_direction_weight` / `access_spread_weight` | `1` / `1` / `1` | Weights of the conflict-free solution: pitches per blocked track, pitches per missing on-track continuation, cost per DBU two endpoints are closer than two pitches. |
| `postprocess` | `1` | Same-net post-processing of each connection (Section 4.4). `offtrack_access 0` with `postprocess 0` is the previous behaviour. |
| `access_class_margin` | `0` | Circuit-class signature area: the instance box plus this many pitches (Section 4.3). Paths mapped from the class representative are re-checked at every member; a pin left without a legal path gets its own catalogue. |
| `offtrack_macro_pins` | `0` | `1` builds off-track catalogues also for pins of block (macro) instances; by default they keep the access stubs (their pins abut the macro obstruction, so no minimum-segment-length path leaves them). |
| `offtrack_preferred_access_points` | `1` | Prefer the access point pin access chose for each pin: paths from its other access points start with a penalty of `pin_cost` pitches, as for the access stubs; `0` treats all access points alike. Access points off the manufacturing grid are never used. |
| `offtrack_from_access_points` | `1` | Start catalogue paths at the pin's OpenROAD access points. `0` starts anywhere on the pin, as in the paper; it is incompatible with the FlexDR clean-up, whose workers need every pin contact at an access point (the contact guard then leaves the affected nets to FlexDR). |
| `layer_dilation` | `1` | Extra routing layers around a guide. |
| `guide_dilation` | `0` | Width of the detailed routing corridor: the guide area of a net (its path regions and its whole area) includes this many tiles around the guide tiles. `0` keeps the global routing corridor. |
| `corridor_cost` | `0` | Vertex search: wires and jogs in the tiles around the guide tiles (the `guide_dilation` and `retry_dilation` parts of the routing area) cost this percentage more than in the guide tiles. Vertex search only: with `use_intervals 1` it is set to 0 (DRT-9131). |
| `retry_dilation` | `2` | A net whose connections fail in its guide area is routed again in the area dilated by this many tiles. A partition thread does so where the dilated area's tile box lies inside its region; otherwise the net continues in a later partition or the tail. |
| `use_intervals` | `0` | Use vertex search by default; `1` selects interval label sets. |
| `ripup` | `0` | Leave unresolved nets to FlexDR by default; `1` enables serial rip-up and rerouting. |
| `interval_via_property` | `1` | Interval property (ii) of Section 4.1 also for vias; `0` relaxes vias per vertex. |
| `interval_nearest_first` | `0` | Among interval events with equal key, take the smallest future cost first instead of the largest (Algorithm 4, line 12). Exact either way; `1` stops at targets without labeling the whole last layer of equal-length paths. |
| `component_regions` | `1` | Search each connection first inside the GR tiles of a shortest guide-tile path to another component (Section 4.4). |
| `ripup_depth` | `3` | Maximum depth of a rip-up sequence; a failed sequence restores the original routing (Section 4.4). |
| `ripup_passes` | `2` | Rip-up passes over unrouted nets; each later pass enlarges the routing area by one tile. |
| `partitions` | `1` | Route in a sequence of balanced thread partitions with decreasing region counts (Section 5.1); `0` uses batches of nets with disjoint boxes. |
| `critical_nets` | `1` | Route clock nets and, with `route_ndr_nets 1`, nets with nondefault rules first, serially on the whole chip (critical net routing step of Section 5.1). |
| `route_ndr_nets` | `1` | Route nets with nondefault rules with their wire type: NDR width, NDR preferred vias and NDR spacing (Sections 3.2, 3.6); `0` leaves them to FlexDR. |
| `fast_wire_types` | `5` | Wire types held by the fast grid: the default rule and the NDRs with the most nets, at most 5; other wire types are answered by the distance rule checker. |
| `fast_ndr_permille` | `10` | An NDR becomes a fast wire type only if at least this many per mille of the nets use it; every fast wire type adds its fields to every fast-grid build and update. CTS clock NDRs (a few nets) stay with the checker. |
| `tail_batch` | `32` | Once a partition would have fewer regions than threads, route the remaining nets in batches of this size: searched in parallel on the unchanged routing space, committed in net order, and searched again in the next batch on a conflict with an earlier commit of the same batch. `0` keeps the partition sequence to its end. |
| `tail_batch_min`, `tail_batch_high`, `tail_batch_low` | `0`, `50`, `20` | Adaptive tail batches: a batch holds every retry of the previous batch, then fresh nets up to its size; the size halves after a batch with more than `tail_batch_high` percent conflicts per attempt and doubles below `tail_batch_low` percent (the batch two before decides, so the lookahead knows the next size), within [`tail_batch_min`, `tail_batch`]. `tail_batch_min 0`: every batch has `tail_batch` nets. |
| `tail_batch_max` | `0` | Growing tail batches: above `tail_batch`, batches start at `tail_batch` nets and grow up to `tail_batch_max` under the rule of `tail_batch_high` / `tail_batch_low`, never below `tail_batch_min` (with `0`: `tail_batch`). The deferred pass starts at `tail_deferred_batch`. `0`: no growth. |
| `tail_threads` | `0` | Threads of the speculative batches; `0` uses all router threads. The batch results are the same for every thread count. |
| `tail_order` | `1` | Start the searches of a batch with the largest estimated effort (guide tiles times terminals) first. Every search of a batch reads the same routing space, so results are the same either way; `0` starts them in net order. |
| `tail_pipeline` | `0` | `1` runs the batches as a pipeline: each batch keeps its semantics (searched on the commits of the earlier batches, decided in net order), and searches and commits of nets with disjoint tile boxes (including the interaction halo) overlap across batches instead of waiting at a barrier per batch. A conflicting net is searched again `tail_retry_delay` batches later. Results depend on the net order, `tail_batch` and `tail_retry_delay` only, not on the thread count. The default `0` uses a barrier per batch and searches a conflicting net again at the front of the next batch: in the E2E runs the pipeline shortened the tail by a further 12-33% (aes_nangate45 most), with TNS 1-3% worse than the noise of the barrier batches on the sky130 designs. |
| `tail_retry_delay` | `1` | With `tail_pipeline 1`, the batch distance at which a net that conflicted with an earlier commit of its batch is searched again. |
| `tail_defer_settled` | `300000` | Settled vertices a net may use in its speculative attempt (checked before each of its searches). A net that needs more, almost always one without a route that goes to FlexDR anyway, is deferred to a final pass of the stage without a budget, in net order, so its long search does not hold up the other nets. `0` disables the budget. |
| `tail_first_settled` | `100000` | Staged budgets: the first pass of a tail stage gives every net this smaller budget of settled vertices, and the nets over it are searched again in a second pass (`long searches`) with `tail_defer_settled`. A batch costs its longest search, so batches of similar searches keep the threads busy. `0`, or a value at or above `tail_defer_settled`: one pass. |
| `tail_deferred_pass` | `1` | The final pass of a tail stage for the nets over `tail_defer_settled`. `0` hands those nets to the rip-up phase (`final_ripup`) without a second search. |
| `tail_deferred_settled` | `0` | Settled vertices a net may use in the tail's deferred pass; nets over it go to the rip-up phase. `0`: no budget. |
| `tail_deferred_batch` | `128` | Batch size of the deferred pass, whose searches are long and rarely end with a route. `0`: `tail_batch`. |
| `partition_regions` | `0` | Regions of the first partition; `0` means twice the thread count. |
| `tail_regions` | `0` | With `tail_batch`, the speculative tail takes over at the first partition with fewer regions than this; `0` means the thread count. With `partition_regions` and `tail_regions` both set, the routing is the same for every thread count. |
| `reservations` | `0` | Reserve legal track-assignment wires for their nets and discount them (Ahrens et al., arXiv:2111.06169, Section 5.2). Selects the vertex search. |
| `discount_numerator` / `discount_denominator` | `3` / `4` | Cost factor of reserved edges for their own net. |
| `reserve_min_layer` | `0` | Lowest track-graph layer whose input wires become reservations. |
| `incremental` | `1` | Incremental routing (Ahrens et al., arXiv:2111.06169, Section 5.2): a `detailed_route -bonnroute` call on a design that already carries routing (the antenna-repair ECO) routes the nets that need routing with BonnRoute against the existing routing, with rip-up and reroute, and writes them; FlexDR then checks the changed regions and repairs markers only. Nets with routing whose pins changed (see `repair_antennas -keep_detailed_wires`) or that became illegal keep their legal pin-to-pin paths and reserve their other legal wires (Figure 9); the reservations are used at the discount in incremental calls of any profile (`incremental_reservations`). `incremental 1` works with every profile; the first call keeps its own settings (reservations stay off unless `reservations 1`). In these calls FlexDR's clean-up runs iteration 0 with check-only workers on the changed regions and continues with iteration 3 on the workers with markers. Every profile sets `1`; `0` routes the later calls with FlexDR (track assignment and FlexDR's incremental flow). |
| `incremental_resident` | `1` | Keep the BonnRoute routing space alive across `detailed_route` calls and update it with the design changes; it is kept after the first route only when the technology has antenna rules (the antenna loop's ECO routes can follow), otherwise freed before FlexDR's clean-up. `0` rebuilds it from the design and its routing in every incremental call. |
| `reserve_short_pitches` | `2` | Incremental routing: legal input wires shorter than this many pitches that connect only to illegal input wires get no reservation (Section 5.2). |
| `incremental_reservations` | `1` | Incremental calls (any profile): legal input wires that are not kept become reservations of their net at `discount_numerator`/`discount_denominator` (Section 5.2), searched with the vertex search; the first call's costs and search are unchanged. |
| `incremental_potential` | `3` | Future cost in incremental calls (values of `potential`); `3` is the general model with discounts of the paper's Tables 4 and 6. |
| `incremental_ripup` | `1` | Incremental calls (any profile): nets whose search fails get rip-up sequences (`ripup_depth`, `ripup_passes`, Section 4.4) before they are left to FlexDR; `ripup` keeps its meaning for the first call. |
| `incremental_diode_node` | `1` | Incremental calls: a new antenna-cell pin (diode of `repair_antennas -keep_detailed_wires`) of a net whose kept routing joins all its other pins is paired with the nearest gate pin that the antenna checker reports violating (nearest other pin when it reports none) and connected on its own to that gate's kept metal, with the search capped at the gate's lowest violating layer and raised one track layer at a time when that fails; joined at or below layer k, the diode is on the gate's antenna node for every ratio of layer k and above. Without a connection under any cap the unrestricted connection is used. |
| `incremental_check` | `0` | Debug: at the start of every incremental call, count the routing shapes of the design that no shape of the routing space covers (`BonnRoute incremental check` line); `2` stops with DRT-9190 when the count is not 0. Any value from `1` also checks the end of each incremental call: nets written in one component, and nets with a new pin (Figure 9) that is connected or handed to FlexDR; `2` stops with DRT-9192 otherwise, and with DRT-9193 when a diode connected under a layer cap (`incremental_diode_node`) is not on its gate's node at that layer. A net with a new pin that has no guides and cannot be connected keeps its routing (DRT-9191 warning). |
| `potential` | `0` | Future cost: `0` l1 bound of the 2013 paper; arXiv:2111.06169 potentials `1` l1 (Table 3), `2` simple model (Theorem 3), `3` general model on the search area with discounts (Section 4); `4` uses the general model only for connections whose guide path detours (Gester et al. 2013, Section 4.1), the l1 bound otherwise. |
| `exact_future_cost` | `1` | The l1 future cost uses the exact via-stack cost to the nearest target layer (`lb_via` of Section 4.1) and the cheapest terminal cost of each target box; `0` uses the layer distance times the cheapest via. |
| `lef58_rules` | `1` | Model the LEF58 end-of-line spacing with ENDTOEND, EOLKEEPOUT (CORNERONLY), CORNERSPACING CONVEXCORNER and the cut-class spacing tables in the routing space (side rules on the real sides and corners of shapes, see `src/br/Lef58Rules.md`); `0` keeps drt's end-of-line summary as the line-end rule and the plain cut spacing. |
| `same_net_vias` | `1` | Vertex search: refuse a via whose cut or far pad violates the rules against the via by which the path entered the layer (a bridge), or whose cut violates them against the net's earlier cuts (`src/br/Lef58Rules.md`). |
| `same_net_labels` | `0` | Vertex search: same-net rules as a label system (`src/br/SameNetLabels.md`). Every path is checked against the rules between its vias, the access paths at its two ends and the net's pins and routed connections. `1`: a path that violates a rule is searched again on (vertex, label type), and the new path replaces it when it has fewer violations. `2`: that search runs for every path (a measurement; same routing as `1`). `3`: the paths are checked and kept without a label search (an observation; same routing as `0`). The statistics are reported in DRT-9300. |
| `same_net_label_effort` | `32` | The label search of a connection settles at most this multiple of the vertices its plain search settled. `0`: no bound. |
| `same_net_label_detour` | `0` | The path of the label search costs at most this many pitches of the bottom layer more than the plain path. `0`: no bound. |
| `same_net_label_notch_exempt` | `0` | With `notch_fill`: pairs of the net's metal that the notch fill can join (a gap in x or in y, an overlap of at least the layer's minimum width, only the spacing requirement violated) are no violation of the label rules. `0`: every separated pair closer than the rules counts. |
| `notch_fill` | `1` | Fill gaps between separated pieces of one net's metal on a layer (wires, via pads, patches, pins) that are closer than drt's spacing with patch wires, when the fill is legal against other nets: same-net spacing of via pads and pins, which the path post-processing does not model. |
| `io_pin_area` | `1` | For non-distributed `detailed_route -bonnroute` calls, after FlexDR and before the database writer, extend routed metal components touching top-level IO pins to the layer minimum area without counting pin-purpose geometry. Each proposed patch is checked against the final routed geometry with FlexGC; patches that create new markers are rejected. Existing routed wires are preserved. `0` skips this repair. |
| `final_ripup` | `1` | Rip-up sequences (`ripup_depth`, `ripup_passes`, Section 4.4) for the nets the parallel phases leave, also when `ripup` is `0`; nets left to FlexDR are routed in its iteration 0 against the fixed BonnRoute routing. |
| `final_ripup_effort` | `10` | Effort budget of that phase (without `ripup`) in percent of the vertices settled by the parallel phases; nets beyond it are left to FlexDR, smallest nets first. `0`: unlimited. |
| `ripup_effort_conflicts_excluded` | `0` | `1`: the base of the `final_ripup_effort` budget leaves out the vertices settled by speculative tail attempts decided as conflicts (searched again in a later batch), so larger tail batches do not lengthen the serial rip-up phase through their re-searches. |
| `final_ripup_budget` | `0` | A fixed budget of the final rip-up phase in settled vertices, in place of the `final_ripup_effort` percentage (for comparisons at an equal budget, such as the budget a default run reports in DRT-9136). `0`: the percentage. |
| `dependency_trace` | `0` | Debug: `1` writes, per net of the partition regions and per rip-up box task, its seconds, its schedule box and the tiles it read and wrote per structure (shape grid, wide-shape lists, fast grid), layer and access kind (tile boxes for region nets, tiles for rip-up tasks), and the nets a rip-up task changed, to `$RESULTS_DIR/bonnroute_dependency_trace.txt` for an offline dependency replay. Sets `partition_check`; the routing is unchanged. |
| `final_ripup_max_share` | `2` | Skip that phase when more than this percentage of the routed nets failed in the parallel phases (failures then come from rules the routing space does not model, which FlexDR cleans up anyway). |
| `potential_check` | `0` | Debug: repeat each search that used a potential with the l1 bound and report how many shortest path costs differ (expected 0). |
| `partition_check` | `0` | Debug: record the global routing tiles that the search and the commit of every net read and write in the shape grid and the fast grid, compare them with the net's tile box and its partition region (expected: no access outside), and report per step how many tiles beyond the net's core tile box (guides, access options, pins) the accesses reach. The routing is unchanged. |
| `potential_detour_tiles` | `2` | Detour, in GCells beyond the tile distance of its ends, from which `potential 4` uses the general model. |
| `spreading` | `1` | Wire spreading (Section 4.2): in GCells whose global routing utilization is at most `spread_utilization` percent, a wire vertex beside an occupied track costs `spread_cost` pitches more. Reads the congestion that `global_route` stores in the database. Selects the vertex search. Not on layers whose wires stay on tracks in the preferred direction unless `spread_unidirectional 1`. Without spreading, routes had 1.4–4.0% more signal coupling capacitance than FlexDR's and worse setup slack. |
| `spread_from_extra_space` | `1` | With `spreading 1`, spread a net where BonnRoute global routing assigned it extra space (`set_bonnroute_param extra_space 1`, Section 2.1); designs without that information use the GCell congestion tiles. |
| `spread_cost` / `spread_utilization` | `1` / `70` | Spreading cost in pitches of the bottom layer; utilization threshold in percent. |
| `cleanup_incremental_iterations` | `1` | FlexDR clean-up: how many of FlexDR's incremental iterations 1 and 2 follow iteration 0 (which routes the nets BonnRoute left and checks every tile). Incremental iterations reroute only nets without BonnRoute routing and keep every BonnRoute net fixed; iteration 3, the first that rips up nets at violations, follows the last one. Range `0`–`2`. Fewer incremental iterations pay off when few nets are left to FlexDR; designs with many left nets clean up faster with both. |
| `cleanup_incremental_attempts` | `0` | On the first BonnRoute call, limit the attempts per leftover subnet in each FlexDR worker during incremental iterations 0–2. `0` keeps the strategy's budget. Values `1`–`3` include the first attempt. For example, `set_bonnroute_dr_param cleanup_incremental_attempts 1` after selecting a profile avoids retries against the same locked wires while retaining the shifted windows. This can change the routing and move work to later repairs. It does not limit iteration 3 onwards or subsequent incremental ECO calls. |
| `cleanup_normalize_initial_routing` | `0` | FlexDR clean-up: before iteration 0, the connectivity check that otherwise follows iteration 0 normalises BonnRoute's nets (removes objects off every connecting path, shrinks overshooting segments), so that iteration 0 checks the geometry FlexDR keeps; the Recheck markers of that check are dropped because iteration 0 checks every tile. |
| `left_net_track_assignment` | `1` | Track assignment runs after BonnRoute, for the nets left to FlexDR only, with BonnRoute's routing as obstacles; FlexDR reads track assignment only for those nets (tile-boundary pins in iteration 0). With `reservations 1` track assignment stays before BonnRoute, which reads it. |
| `cleanup_check_only_workers` | `1` | FlexDR clean-up, incremental iterations 0–2: a worker whose nets all carry BonnRoute's routing has no net to reroute and runs only the design-rule check (with FlexDR's patches), without the maze grid graph. The result equals the full worker's. |
| `cleanup_grid_workers_ahead` | `1` | FlexDR clean-up, marker-driven grid iterations (3 on): workers of later checkerboard batches start ahead of their batch on idle threads; a result is kept when the worker read the design state its batch starts from, and results are written in the batch-by-batch order. The result equals the batch-by-batch run's; `0` runs batch by batch. |
| `cleanup_reroutes_per_net` | `0` | FlexDR clean-up after the first routing, iterations 3 to 16: reroutes of one net per worker (FlexDR's own flow uses 8). A worker that still has violations after that many reroutes of a net ends; its result is written back when it has no more markers than before, and the next iteration continues with shifted tiles. `0` keeps FlexDR's value and the routing result; values 1 to 16 change the routing result. |
| `start_check` | `0` | C5 step 1: after routing, every via whose bottom pad lies on a pin shape of its own net is checked with FlexPA's via check (FlexGC as `FlexPA::isViaViolationFree`), and with the access point's other via definitions and the cut layer's other one-cut definitions when it fails; prints statistics and one line per failing via (`BonnRoute DR start check`). The routing is unchanged. |
| `planar_first` | `1` | C5 step 2: the searches place a via whose bottom pad overlaps a pin shape of its own net only at an access point whose FlexPA via definitions include it, or where FlexPA's via check (same-net markers only) passes; elsewhere the path leaves the pin on the pin layer first. Checked once per instance class before routing (`BonnRoute DR planar-first rule`). |
| `verbose` | `1` | Print coverage and search statistics. |

The debug group `bonnroute_connect` (`set_debug_level DRT bonnroute_connect 1`) prints one line per search of a connection (net, phase, area dilation, path region or whole area, tile box of the area, settled vertices, result, milliseconds) and one line per partition region.

The log line `BonnRoute DR left nets` attributes the nets left to FlexDR: the output guard that dropped a routed net, or the step at which the net's last connection attempt failed (a pin without a feasible access option, with the kind of shapes that block its options at the end; no path; a search budget) and the outcome of its last rip-up sequence. The debug group `bonnroute_left` prints one line per such net.

The interval search maintains reduced-distance label envelopes on tracks,
removes dominated labels, and propagates jog labels between intervals
(Gester et al., TODAES 18(2), 2013, Section 4.1, Algorithm 4). Via edges are
relaxed per vertex because adjacent layers can have different track pitches.
The fast grid checks wire and jog edges as well as their endpoints, including
obstacles that lie strictly between track vertices.

With `offtrack_access 1` pin access follows Sections 3.7, 3.8 and 4.3:
same-net rules are mapped to a minimum segment length per layer, each pin gets
a catalogue of shortest minimum-segment-length paths on the blockage grid
(Algorithm 3) to nearby on-track points, and a conflict-free primary path per
pin is chosen per circuit class by destructive bounding and reserved. Each
connection is combined with its access paths and post-processed for same-net
rules (Section 4.4). The interpretation choices are listed in
[OffTrack.md](src/br/OffTrack.md). Diff-net legality of off-track geometry
still uses the adapter's spacing model; the paper's full shape-grid exception
checker and blockage-aware future cost are not implemented.
By default, unrouted nets and rule violations are handled by FlexDR. Final DRC, wirelength
and runtime therefore describe the combined flow. The log reports BonnRoute's
own routed/skipped/failed counts, search effort and elapsed time separately.

To require BonnRoute routing without CUGR maze cleanup or FlexDR search,
apply the settings after the profile and repeat the routing flags on ECO calls:

```tcl
set_bonnroute_profile 2013-improved
set_bonnroute_param early_stop 1
set_bonnroute_param goal_target_boxes 1
set_bonnroute_param overflow_passes 12
set_bonnroute_param native_only 1
global_route -bonnroute

set_bonnroute_dr_param conflict_passes 4
set_bonnroute_dr_param repair_markers 1
set_bonnroute_dr_param native_closure 2
detailed_route -bonnroute -output_drc route.rpt
```

This still uses OpenROAD's grid, guide processing, pin access, track
assignment, connectivity checker, geometry checker and database writer.
Use `native_only 0`, `maze_cleanup 1` and `native_closure 1` for automatic fallback.
If the final geometry check fails in strict mode, `-output_drc` records
the remaining markers before the command raises an error.
Check the final routing, DRC and antenna reports separately. A successful
global route alone does not establish zero fractional edge overflow; inspect
the BonnRoute overflow and congested-net reports as well.

By default, nets unresolved after the partitioned phase go straight to
FlexDR. With `ripup 1`, each unresolved net starts a rip-up sequence: victims
are removed, the new route is committed and the victims are reconnected,
recursively up to `ripup_depth`; if any step fails, every net touched by the
sequence is restored. Primary pin access paths are reserved as complete
geometry before routing and released when their net is connected.

See the [paper-fidelity notes](BonnRouteFidelity.md) for what remains
different from the paper. Configuration comparisons in the combined flow are
tradeoffs of that flow, not evidence about a faithful reproduction.

The database-independent search core has a Bazel regression target:

```shell
bazelisk test //src/drt/test:bonnroute_core_test
```

It checks obstacle-edge geometry and compares interval and vertex searches
with a plain Dijkstra reference on generated graphs, including returned path
costs, pin ownership, restricted regions, via edges and rip-up penalties.

The off-track modules have their own randomized test and a measurement
binary on generated standard-cell rows:

```shell
bazelisk test //src/drt/test:bonnroute_offtrack_test
bazelisk run //src/drt/test:bonnroute_offtrack_bench -- 12 40 1
```

The test compares Algorithm 3 with a literal transcription, shortest paths on
the path-preserving digraph with brute-force shortest minimum-segment-length
paths (Theorem 3.2, one and two layers), destructive bounding with exhaustive
enumeration, circuit signatures under the eight lattice isometries, and the
post-processing invariants.

### Detailed Route Debugging

The following command and arguments are useful when debugging error
messages from `drt` and to understand its behavior.

```tcl
detailed_route_debug 
    [-pa]
    [-ta]
    [-dr]
    [-maze]
    [-net name]
    [-pin name]
    [-box x1 y1 x2 y2]
    [-iter iter]
    [-pa_markers]
    [-dump_dr]
    [-dump_dir dir]
    [-snapshot_dir dir]
    [-dump_last_worker]
    [-pa_edge]
    [-pa_commit]
    [-write_net_tracks]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-pa` | Enable debug for pin access. |
| `-ta` | Enable debug for track assignment. |
| `-dr` | Enable debug for detailed routing. |
| `-maze` | Enable debug for maze routing. | 
| `-net` | Enable debug for net name. |
| `-pin` | Enable debug for pin name. |
| `-box` | Set the box for debugging given by lower left/upper right coordinates. |
| `-worker` | Debugs routes that pass through the point `{x, y}`. |
| `-iter` | Specifies the number of debug iterations. The default value is `0`, and the accepted values are integers `[0, MAX_INT`. |
| `-pa_markers` | Enable pin access markers. |
| `-dump_dr` | Filename for detailed routing dump. |
| `-dump_dir` | Directory for detailed routing dump. |
| `-snapshot_dir` | Directory for snapshots produced if the debug level of `DRT snapshot` is set to 1. |
| `-pa_edge` | Enable visibility of pin access edges. |
| `-pa_commit` | Enable visibility of pin access commits. |
| `-write_net_tracks` | Enable writing of net track assigments. |

### Check Pin Access

This function checks pin access.

```tcl
pin_access
    [-db_process_node name]
    [-bottom_routing_layer layer]
    [-top_routing_layer layer]
    [-via_access_layer layer]
    [-via_in_pin_bottom_layer layer]
    [-via_in_pin_top_layer layer]
    [-min_access_points count]
    [-verbose level]
    [-distributed]
    [-remote_host rhost]
    [-remote_port rport]
    [-shared_volume vol]
    [-cloud_size sz]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-db_process_node` | Specify process node. |
| `-bottom_routing_layer` | Deprecated. Use the `set_routing_layers` command instead. |
| `-top_routing_layer` | Deprecated. Use the `set_routing_layers` command instead. |
| `-via_access_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-via_in_pin_bottom_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-via_in_pin_top_layer` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-min_access_points` | Refer to pin access arguments [here](#pin-access-arguments). |
| `-verbose` | Sets verbose mode if the value is greater than 1, else non-verbose mode (must be integer, or error will be triggered.) |
| `-distributed` | Refer to distributed arguments [here](#distributed-arguments). |
| `-remote_host` | Refer to distributed arguments [here](#distributed-arguments). |
| `-remote_port` | Refer to distributed arguments [here](#distributed-arguments). |
| `-shared_volume` | Refer to distributed arguments [here](#distributed-arguments). |
| `-cloud_size` | Refer to distributed arguments [here](#distributed-arguments). |

#### Pin Access Arguments

We have compiled all pin access related arguments in this section.

| Switch Name | Description |
| ----- | ----- |
| `-via_access_layer` | Top via access layer name. Any pin on this layer or below can only be accessed through a via, disallowing planar access. |
| `-via_in_pin_bottom_layer` | Via-in pin bottom layer name. Used in conjunction with via_in_pin_top_layer to specify the layer range for via-in-pin rules. |
| `-via_in_pin_top_layer` | Via-in pin top layer name. Used in conjunction with via_in_pin_bottom_layer to specify the layer range for via-in-pin rules. For pins within this layer range, any via enclosure must be fully contained within the pin boundary and cannot extend beyond the pin edges. |
| `-min_access_points` | Minimum number of access points per pin. |

#### Distributed Arguments

We have compiled all distributed arguments in this section.

```{note}
Additional setup is required. Please refer to this [guide](./doc/Distributed.md).
```

| Switch Name | Description |
| ----- | ----- |
| `-distributed` | Enable distributed mode with Kubernetes and Google Cloud. |
| `-remote_host` | The host IP. |
| `-remote_port` | The value of the port to access from. |
| `-shared_volume` | The mount path of the nfs shared folder. |
| `-cloud_size` | The number of workers. |

### Set Routing Watermark Strength

This command sets the cost multiplier the detailed router applies to wiring
against a layer's preferred direction on nets tagged by `set_routing_watermark`.
A larger value suppresses wrong-way wiring more strongly on those nets, which is
what carries the routing watermark. Preferred-direction wiring, pin access and
untagged nets are unaffected. This is router configuration and does not
persist in the database, so call it in the same process as `detailed_route`,
before it.

```tcl
set_routing_watermark_strength
    strength
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `strength` | Finite cost multiplier from `0` to `10000` inclusive. `1` tags nets without biasing them. Defaults to `100`. |

Scaled edge costs and the path costs built from them saturate at the router's
maximum cost rather than wrapping. Very large strengths make distinct expensive
paths indistinguishable, which is why the range is bounded.

### Get Routing Watermark Strength

This command returns the cost multiplier currently in effect.

```tcl
get_routing_watermark_strength
```

## Useful Developer Commands

If you are a developer, you might find these useful. More details can be found in the [source file](./src/TritonRoute.cpp) or the [swig file](./src/TritonRoute.i).

| Command Name | Description |
| ----- | ----- |
| `detailed_route_set_default_via` | Set default via. |
| `detailed_route_set_unidirectional_layer` | Set unidirectional layer. |
| `step_dr` | Refer to function `detailed_route_step_drt`. | 
| `check_drc` | Refer to function `check_drc_cmd`. |



## Example scripts

Example script demonstrating how to run TritonRoute on a sample design of `gcd`
in the Nangate45 technology node.

```shell
# single machine example 
./test/gcd_nangate45.tcl

# distributed example
./test/gcd_nangate45_distributed.tcl
```

## Regression tests

There are a set of regression tests in `./test`. For more information, refer to this [section](../../README.md#regression-tests). 

Simply run the following command:

```shell
bazelisk test //src/drt/...
```

## Experimental routing research

Opt-in routing probes, bounded route trials, and joint checkpoint helpers are
documented in [the route-trial research notes](test/route_trials/README.md).
These interfaces require isolated checkpoints and independent physical and
electrical validation; they are not enabled as a production via optimizer.

## Limitations

## References

Please cite the following paper(s) for publication:

1.   A. B. Kahng, L. Wang and B. Xu, "TritonRoute: The Open Source Detailed
    Router", IEEE Transactions on Computer-Aided Design of Integrated Circuits
    and Systems (2020), doi:10.1109/TCAD.2020.3003234. [(.pdf)](https://ieeexplore.ieee.org/ielaam/43/9358030/9120211-aam.pdf)
1.   A. B. Kahng, L. Wang and B. Xu, "The Tao of PAO: Anatomy of a Pin Access
    Oracle for Detailed Routing", Proc. ACM/IEEE Design Automation Conf., 2020,
    pp. 1-6. [(.pdf)](https://vlsicad.ucsd.edu/Publications/Conferences/377/c377.pdf)

## Authors

TritonRoute was developed by graduate students Lutong Wang and
Bangqi Xu from UC San Diego, and serves as the detailed router in the
[OpenROAD](https://theopenroadproject.org/) project.

## License

BSD 3-Clause License. See [LICENSE](../../LICENSE) file.
