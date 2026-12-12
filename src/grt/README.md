# Global Routing

The global routing module in OpenROAD (`grt`) is based on FastRoute, an
open-source global router originally derived from Iowa State University's
FastRoute4.1 algorithm.

## Commands

```{note}
- Parameters in square brackets `[-param param]` are optional.
- Parameters without square brackets `-param2 param2` are required.
```

### Global Route

This command performs global routing with the option to use a `guide_file`.
You may also choose to use incremental global routing using `-start_incremental`.

```tcl
global_route
    [-guide_file out_file]
    [-congestion_iterations iterations]
    [-congestion_report_file file_name]
    [-congestion_report_iter_step steps]
    [-grid_origin {x y}]
    [-critical_nets_percentage percent]
    [-skip_large_fanout_nets fanout]
    [-allow_congestion]
    [-snapshot_batched_width width]
    [-verbose]
    [-start_incremental]
    [-end_incremental]
    [-use_cugr]
    [-bonnroute]
    [-resistance_aware]
    [-res_aware_nets_percentage percent]
    [-infinite_cap]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-guide_file` | Set the output guides file name (e.g., `route.guide`). |
| `-congestion_iterations` | Set the maximum number of iterations made to remove the congestion of the routing; the router stops earlier once the iterations no longer reduce it. The default value is `50` for FastRoute and `5` when `-use_cugr` is set; the allowed values are integers `[0, MAX_INT]`. |
| `-congestion_report_file` | Set the file name to save the congestion report. The file generated can be read by the DRC viewer in the GUI (e.g., `report_file.rpt`). |
| `-congestion_report_iter_step` | Set the number of iterations to report. The default value is `0`, and the allowed values are integers `[0, MAX_INT]`. |
| `-grid_origin` | Set the (x, y) origin of the routing grid in DBU. For example, `-grid_origin {1 1}` corresponds to the die (0, 0) + 1 DBU in each x--, y- direction. |
| `-critical_nets_percentage` | Set the percentage of nets with the worst slack value that are considered timing critical, having preference over other nets during congestion iterations (e.g. `-critical_nets_percentage 30`). The default value is `0`, and the allowed values are integers `[0, MAX_INT]`. |
| `-skip_large_fanout_nets` | Skips routing for nets with a fanout higher than the specified limit. Nets above this pin count threshold are ignored by the global router and will not have routing guides, meaning they will also be skipped during detailed routing. This option is useful in debugging or estimation flows where high-fanout nets (such as pre-CTS clock nets) can be ignored. The default value is 0, indicating no fanout limit. The default value is `MAX_INT`. The allowed values are integers `[0, MAX_INT]`. |
| `-allow_congestion` | Allow global routing results to be generated with remaining congestion. The default is false. |
| `-verbose` | This flag enables the full reporting of the global routing. |
| `-start_incremental` | This flag initializes the GRT listener to get the net modified. The default is false. |
| `-end_incremental` | This flag run incremental GRT with the nets modified. The default is false. |
| `-use_cugr` | This flag run GRT using CUGR as the router solver. NOTE: this is not ready for production. |
| `-bonnroute` | Run the experimental BonnRoute resource-sharing engine on CUGR's grid, followed by CUGR congestion cleanup by default. |
| `-resistance_aware` | This flag enables resistance-aware layer assignment and 3D routing. NOTE: this is not ready for production. |
| `-res_aware_nets_percentage` | Set the percentage of resistance-aware nets (e.g. `-res_aware_nets_percentage 100` (for 100%)). The default value is `15` with resistance-aware enabled and `0` otherwise, and the allowed values are floats between `[0, 100]`. |
| `-infinite_cap` | Enables "infinite" gcell capacity for testing purpose. NOTE: this is not recommended for production flows. |
| `-snapshot_batched_width` | Set the semantic width of snapshot-batched routing (max batches per wave). The default is `0`, preserving the non-batched behavior. Set a positive integer to enable batched routing; allowed values are integers `[1, MAX_INT]`. Execution width still follows `set_thread_count`. NOTE: this is not recommended for production flows; it is intended for exploration and research projects. |

### BonnRoute Parameters

Set BonnRoute global routing parameters before `global_route -bonnroute`.
Unknown names are errors.

```tcl
set_bonnroute_param name value
```

This implementation follows the path-composition and resource-sharing framework
of Gester et al., *BonnRoute: Algorithms and Data Structures for Fast and Good
VLSI Routing*, TODAES 18(2), 2013, Sections 2.1–2.5.

| Name | Default | Meaning |
| ----- | ----- | ----- |
| `phases` | `125` | Number of resource-sharing phases. |
| `epsilon` | `1.0` | Exponential price update factor. |
| `reuse_tolerance` | `0.1` | Allowed cost growth relative to the previous oracle value and the objective-based reuse bound. |
| `objective_slack` | `0.05` | Slack above the congestion-free objective used for the objective resource bound. |
| `wire_weight`, `via_weight` | `0.5`, `4.0` | Objective cost per M2 pitch of wire and per via. |
| `margin`, `margin_ratio` | `3`, `0.25` | Expansion of each net's search bounding box. A failed search retries on the full grid. |
| `min_capacity` | `0.25` | Capacity floor for normalizing blocked-edge usage. |
| `batch_size` | `128` | Number of nets using a frozen price vector before ordered updates. Set to `1` for sequential Algorithm 2 updates. |
| `threads` | OpenROAD thread count | Number of parallel oracle workers. |
| `seed` | `1` | Randomized-rounding seed. |
| `repair_passes` | `8` | Candidate re-selection passes after rounding. |
| `early_stop` | `0` | Stop resource sharing on convergence after at least `min_phases` phases (default 25). |
| `goal_target_boxes` | `0` | Use per-terminal target boxes for the goal-oriented search. |
| `overflow_passes` | `0` | Up to 16 passes after re-selection. Generate new trees only for nets touching overloaded edges. Small remaining sets are repriced after removing each net's own usage. If single changes stall, the remaining passes may exchange capacity between nets at temporary prices. For a lone remaining net, these prices account for a wire and its own via pad sharing a tight edge. Keep only changes or groups that decrease total overflow. Skipped when extra space is active. Does not disable CUGR cleanup. |
| `pin_sets` | `1` | Represent each pin by the cells of its access points (its shape cells if it has none), joined by zero-cost pin connections (Sections 2.1–2.2). Exported pin bridges remain free of routing demand when antenna repair rebuilds the tree; `0` uses CUGR's pre-selected cell. |
| `capacity_model` | `1` | Edge capacities: `1` estimates them as in Section 2.5; `0` keeps CUGR's capacity model. |
| `profile` | `0` | Algorithm profile, also set by `set_bonnroute_profile`: `0` = `2013-improved`, `1` = `2013-reimpl`, `2` = `2021` (GR as `2013-reimpl`; see the drt documentation). |
| `goal_orientation` | `1` | Goal-oriented Dijkstra in the oracle (Section 2.2); `0` plain Dijkstra. |
| `landmarks` | `0` | Landmarks of the ALT bound combined with the l1 bound; `2013-reimpl` uses `8`, as Section 2.2 describes. |
| `concurrent_prices` | `0` | Barrier-free concurrent price updates (Section 2.3, `2013-reimpl`); results then vary between runs. `0` uses deterministic frozen-price batches of `batch_size` nets. |
| `gcell_scale` | `1` | Experimental: merge this many GCells per GR tile in each direction (the paper's tiles hold 50 to 100 wires). |
| `capacity_single_tile` | `1` | Route nets whose pins share one gcell inside that gcell first and remove the track-graph vertices they use. |
| `capacity_intra_tile` | `1` | Reduce capacities by the in-gcell Steiner length of the other nets. |
| `capacity_stacked_vias` | `1` | Reduce intermediate-layer capacities by the statistical loss from stacked vias. |
| `capacity_blockage_extension` | `1.0` | Blockage extension along the tracks, in units of the wire keep-out across them. |
| `capacity_single_tile_layers`, `capacity_single_tile_margin` | `2`, `0.25` | Layers above the lowest routable one, and the gcell growth fraction, available to single-gcell nets. |
| `full_graph` | `0` | Search the whole grid instead of the expanded bounding box. |
| `maze_cleanup` | `1` | Run CUGR maze routing and iterative rip-up and reroute after BonnRoute. |
| `native_only` | `0` | Require BonnRoute tree construction for initial and incremental routing. Disables CUGR maze cleanup and reports an error if pattern routing would be needed. After adopting existing routes, incremental routing can start from grid utilization without saved prices. Does not change congestion acceptance. |
| `extra_space` | `0` (`1` in profiles `2013-reimpl` and `2021`) | Extra space assignment s(n, e) with the power and yield resources (Section 2.1, Fig. 1). |
| `extra_space_step`, `extra_space_max` | `0.5`, `2.0` | Grid of extra-space values in tracks: 0, step, ..., max. |
| `power_target`, `yield_target` | `1.0`, `1.0` | Bound of the power / yield resource as a multiple of its congestion-free value without extra space; a value `<= 0` drops the resource. |
| `coupling_fraction` | `0.5` | Share of a wire's capacitance per length that couples to the neighbor wires at minimum spacing. |
| `resource_adapt` | `1` | Raise a power / yield bound when that resource's load exceeds the larger of 1 and the largest edge load (checked after phase 1 and every 25 phases). |
| `verbose` | `1` | Print resource-sharing and oracle-cost diagnostics. |

For an experiment with full-grid searches, sequential price updates and no
CUGR maze cleanup:

```tcl
set_bonnroute_param full_graph 1
set_bonnroute_param batch_size 1
set_bonnroute_param maze_cleanup 0
global_route -bonnroute -allow_congestion -guide_file bonnroute.guide
```

These settings isolate more of the resource-sharing algorithm, but do not
reproduce every feature of the paper. Resources are wire edges with CUGR's
via-pad demand plus a wirelength/via objective.

With `extra_space 1` a net may take extra space s >= 0 (in tracks) next to
its wire on each edge it uses: the edge then carries w(n, e) + s, where w is
the net's NDR factor. Two more resources follow Fig. 1 of the paper, both
convex and decreasing in s: power, the wire's switched capacitance (ground
capacitance plus coupling to both neighbors, inversely proportional to the
gap pitch - width + s * pitch / 2), and yield loss, the critical area of
shorts to both neighbors (x0^2 / gap for a defect density proportional to
x0^2 / x^3) plus that of opens (x0^2 / (2 width)). The capacitance per
length is odb's area capacitance times the width plus twice its edge
capacitance (the LEF `CPERSQDIST` / `EDGECAPACITANCE` values, or what
`set_layer_rc` stores, which keeps the whole wire capacitance in the area
term), split by `coupling_fraction` into coupling and ground; x0 is the smallest
width or gap of the routing layers; all nets have activity 1. The oracle
prices each wire edge with the s that minimizes its cost, in closed form on
the grid of s values, and the candidate keeps s through rounding and
re-choosing. The power and yield bounds start at their targets times the
congestion-free value and are adapted as described for `resource_adapt`.
After rounding, the extra space of each edge is scaled down to the capacity
left after all wires; CUGR's demand holds the wires only. Detailed routing
reads the result from the net property defined in
`include/grt/BonnRouteExtraSpace.h`; nets that CUGR's clean-up reroutes keep
no extra space.

A pin's cells are joined at zero cost, so branches of one net can attach to
different cells of the same pin. The routing tree keeps such a connection as
a pin link that carries no demand; the exported route and guides bridge it on
the lowest routable horizontal and vertical layers so that they stay
connected, and GRT's wirelength report leaves the bridge out.

With `capacity_model 1` the edge capacities (in tracks) count the usable
track-graph vertices between the gcell centers after blockage extension,
minus the vertices of single-gcell nets routed in their gcell, minus the
in-gcell Steiner length of the other nets, minus the expected excess loss of
stacked vias on intermediate layers over CUGR's linear via-pad demand; the
via-stack counts come from the congestion-free oracle pass. The user layer
adjustment is applied afterwards as for CUGR's capacities. They replace
CUGR's capacities for the whole run, so the congestion report measures
overflow against them; `BonnRoute final overflow` also reports the overflow
against CUGR's capacity model. The estimator (`BonnRouteCapacity.h`) takes
plain grid, track, blockage and pin data, so other global routers can use it.
The single-gcell routes come from a shortest-path router on the track graph
rather than BonnRoute's detailed router.

When an ECO rebuilds the grid from existing wires or guides, the grid deducts
obstacles and charges the adopted routes directly. With `overflow_passes`
enabled, BonnRoute can move neighboring nets even for less than half a track
of added overflow after a pin access update. Intermediate timing trials with
provisional pin locations retain the whole-track threshold for moving neighbors.
To distinguish existing overload from new demand, use
`set_debug_level GRT rrr 1` and inspect the incremental overflow report.

The reuse bound
preserves an oracle approximation factor only when that factor is valid for
the selected graph and cost model; the paper's approximation theorem has not
been established for this adapter. Report cleanup settings alongside quality
and timing measurements.

See the [paper-fidelity notes](../drt/BonnRouteFidelity.md) for the pin and
capacity models, DR execution differences, and limits of the performance
comparisons. The current configuration is a partial implementation combined
with CUGR and FlexDR; its timings do not measure a complete paper reproduction.

### Set Routing Layers

This command sets the minimum and maximum routing layers for signal and clock nets.
Example: `set_routing_layers -signal Metal2-Metal10 -clock Metal6-Metal9`

<!-- checker: skip -->
```tcl
set_routing_layers
    [-signal min-max]
    [-clock min-max]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-signal` | Set the min and max routing signal layer (names) in this format "%s-%s". |
| `-clock` | Set the min and max routing clock layer (names) in this format "%s-%s". |

### Set Macro Extension

This command sets the halo (in terms of GCells) along the boundaries of macros.
A `GCell` is typically defined in terms of `Mx` routing tracks.
Example: `set_macro_extension 2`

```tcl
set_macro_extension extension
```

#### Options

| Argument Name | Description |
| ----- | ----- |
| `extension` | Number of `GCells` added to the blockage boundaries from macros. The default `GCell` size is 15 `M3` pitches. |

### Set Global Routing Thread Limit

Global routing (FastRoute and BonnRoute GR) uses at most `limit` of the
threads set by `set_thread_count` (default 8). The routing does not depend
on the number of threads; more threads mostly add synchronisation and
kernel time to these short parallel steps.

```tcl
set_global_routing_thread_limit limit
```

| Argument Name | Description |
| ----- | ----- |
| `limit` | Largest number of global routing threads, a positive integer. |

### Set Global Routing Layer Adjustment

The `set_global_routing_layer_adjustment` command sets routing resource
adjustments in the routing layers of the design.  Such adjustments reduce the number of
routing tracks that the global router assumes to exist. This promotes the spreading of routing
and reduces peak congestion, to reduce challenges for detailed routing.

You can set adjustment for a
specific layer, e.g., `set_global_routing_layer_adjustment Metal4 0.5` reduces
the routing resources of routing layer `Metal4` by 50%.  You can also set adjustment
for all layers at once using `*`, e.g., `set_global_routing_layer_adjustment * 0.3` reduces the routing resources of all routing layers by 30%.  And, you can
also set resource adjustment for a layer range, e.g.: `set_global_routing_layer_adjustment
Metal4-Metal8 0.3` reduces the routing resources of routing layers  `Metal4`,
`Metal5`, `Metal6`, `Metal7` and `Metal8` by 30%.

Negative adjustment values can be used to increase the capacity of a given metal layer. For example,
`set_global_routing_layer_adjustment Metal5 -0.5` will increase the total capacity of `Metal5` by 50%.

```tcl
set_global_routing_layer_adjustment layer adjustment
```

#### Options

| Argument Name | Description |
| ----- | ----- |
| `layer` | String for the layer name. |
| `adjustment` | Float indicating the percentage reduction of each edge in the specified layer. |


### Set Global Routing Region Adjustment

Set global routing region adjustment.
Example: `set_global_routing_region_adjustment {1.5 2 20 30.5} -layer Metal4 -adjustment 0.7`

```tcl
set_global_routing_region_adjustment
    {lower_left_x lower_left_y upper_right_x upper_right_y}
    -layer layer
    -adjustment adjustment
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `lower_left_x`, `lower_left_y`, `upper_right_x` , `upper_right_y` | Bounding box to consider. |
| `-layer` | String for the layer name. |
| `-adjustment` | Float indicating the percentage reduction of each edge in the specified layer. |

### Set Global Routing Randomness

The command randomizes global routing by shuffling the order of the nets
and randomly subtracts or adds to the capacities of a random set of edges.

Example:
`set_global_routing_random -seed 42 \
  -capacities_perturbation_percentage 50 \
  -perturbation_amount 2`

```tcl
set_global_routing_random
    [-seed seed]
    [-capacities_perturbation_percentage percent]
    [-perturbation_amount value]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-seed` | Sets the random seed (must be non-zero for randomization). |
| `-capacities_perturbation_percentage` | Sets the percentage of edges whose capacities are perturbed. By default, the edge capacities are perturbed by adding or subtracting 1 (track) from the original capacity.  |
| `-perturbation_amount` | Sets the perturbation value of the edge capacities. This option is only meaningful when `-capacities_perturbation_percentage` is used. |

### Set Specific Nets to Route

The `set_nets_to_route` command defines a list of nets to route. Only the nets
defined in this command are routed, leaving the remaining nets without any
global route guides.

```tcl
set_nets_to_route
    net_names
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `net_names` | Tcl list of set of nets (e.g. `{net1, net2}`). |

### Repair Antennas

The `repair_antennas` command checks the global routing for antenna
violations and repairs the violations by inserting jumpers and diodes
near the gates of the violating nets. Both methods are applied unless
`-jumper_only` or `-diode_only` restricts repair to one of them.
By default the command runs only one
iteration to repair antennas. Filler instances added by the
`filler_placement` command should NOT be in the database when
`repair_antennas` is called.

See LEF/DEF 5.8 Language Reference, Appendix C, "Calculating and
Fixing Process Antenna Violations" for a [description](https://coriolis.lip6.fr/doc/lefdef/lefdefref/lefdefref.pdf)
of antenna violations.

A jumper replaces two gcells of a wire of the violating layer by a wire two
routing layers above it, with a via stack at each end, at least one gcell away
from the vias and branches of the wire. With CUGR (`global_route -use_cugr`
or `-bonnroute`) a jumper is inserted where its wire and the pads of its two
via stacks fit the resources left on every edge they charge. On the jumper's
layer the pads lie on the jumper's own track, so they charge no edge the
jumper wire runs over; the wire charges one track on each of its edges, and
the pads charge the outer flank edges of that layer and the edges of the two
layers below. `set_debug_level GRT jumper_rejections 1` logs the search: the
violations of each check, every candidate segment with the scan of its
positions and its outcome, every insertion attempt, the routing resources per
layer before and after the jumpers, and every edge whose overflow grows when a
jumpered route is adopted.

If no `diode_cell` argument is specified the LEF cell with class CORE, ANTENNACELL will be used.
The optional `-local_jumpers` stage tries at most four additional jumpers per
residual violating net, on gate-connected segments one layer below a violation.
Each trial must reduce predicted diode demand without introducing or worsening
any gate/layer antenna ratio violation. Connectivity and pin coverage are checked
before committing engine resources. Rejected trials restore the route and guides;
remaining violations use the ordinary diode repair. This stage is off by default
and only applies before detailed routing.
If any repairs are made the filler instances are remove and must be
placed with the `filler_placement` command.

If the LEF technology layer `ANTENNADIFFSIDEAREARATIO` properties are constant
instead of PWL, inserting diodes will not improve the antenna ratios,
and thus, no
diodes are inserted. The following warning message will be reported:

```
[WARNING GRT-0243] Unable to repair antennas on net with diodes.
```

```tcl
repair_antennas
    [diode_cell]
    [-iterations iterations]
    [-ratio_margin margin]
    [-jumper_only]
    [-diode_only]
    [-local_jumpers]
    [-keep_detailed_wires]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `diode_cell` | Diode cell to fix antenna violations. |
| `-iterations` | Number of iterations. The default value is `1`, and the allowed values are integers `[0, MAX_INT]`. |
| `-ratio_margin` | Add a margin to the antenna ratios. The default value is `0`, and the allowed values are integers `[0, 100]`. |
| `-jumper_only` | Fix antenna violations using jumper insertion only, without inserting diodes. Mutually exclusive with `-diode_only`. |
| `-diode_only` | Fix antenna violations using diode insertion only, without inserting jumpers. Mutually exclusive with `-jumper_only`. |
| `-local_jumpers` | Try bounded, antenna-checked jumpers one routing layer below residual violations before diode fallback. Off by default; mutually exclusive with `-diode_only`. |
| `-keep_detailed_wires` | On a detailed routing, the nets that receive diodes keep their detailed wires and guides instead of being routed again; the next `detailed_route` connects the diodes. Off by default (the wires are removed and the nets routed again). Used with `detailed_route -bonnroute` incremental routing (`set_bonnroute_dr_param incremental 1`), which keeps legal pin-to-pin paths and routes the diode connections (Ahrens et al., arXiv:2111.06169, Section 5.2). |


### Draw Route Segments

The `draw_route_segments` command draws the route segments for a set of nets in the GUI.

```tcl
draw_route_segments
    net_names
    [-show_pin_locations]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `net_names` | Tcl list of nets (e.g. `{net1 net2}`). |
| `-show_pin_locations` | Draw circles for the pin positions on the routing grid. |

### Report Wirelength

The `report_wire_length` command reports the wire length of the nets. Use the `-global_route`
and the `-detailed_route` flags to report the wire length from global and detailed routing,
respectively. If none of these flags are used, the tool will identify the state of the design
and report the wire length accordingly.

Example: `report_wire_length -net {clk net60} -global_route -detailed_route -verbose -file out.csv`

```tcl
report_wire_length
    [-net net_list]
    [-file file]
    [-global_route]
    [-detailed_route]
    [-verbose]
    [-summary]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-net` | List of nets to report the wirelength. Use `*` to report the wire length for all nets of the design. |
| `-file` | The name of the file for the wirelength report. |
| `-global_route` | Report the wire length of the global routing. |
| `-detailed_route` | Report the wire length of the detailed routing. |
| `-verbose` | This flag enables the full reporting of the layer-wise wirelength information. |
| `-summary` | This flag reports the wire length for each layer of the design. |

### Report Net Detours

The `report_net_detours` command reports how much each net's global route
detours from its initial Steiner tree, as the difference and the ratio between
the routed wirelength and the Steiner tree wirelength. Both are measured from
the center of the gcell where each pin is accessed, and the routed wirelength
only counts planar wire length, so a route that follows the Steiner tree has a
ratio of 1. The Steiner wirelength is captured by `global_route` and refreshed
for the nets rerouted by incremental global routing, with both FastRoute and
CUGR. For a design read with global routing guides, it is computed from the
pins when the command runs. Without `-net`, the command reports the totals over
all routed nets and the nets with the largest detour ratio. Local nets, with
all pins in the same gcell, are skipped. This command is read-only and does not
change the routing.

Example: `report_net_detours -top_n 20 -file detours.txt`

```tcl
report_net_detours
    [-net net_list]
    [-file file]
    [-top_n count]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-net` | List of nets to report the detour. When set, `-top_n` is ignored. |
| `-file` | The name of the file where a `grt_detour: net initial_um final_um delta_um ratio` line is appended for each reported net. Without `-net`, all analyzed nets are written. |
| `-top_n` | Number of nets with the largest detour ratio to report. The default value is `10`. |

### Report Congestion

The `report_congestion` command reports the overflow of the current global
routing per routing layer, in the same table `global_route -verbose` prints at
the end of the routing. It works with FastRoute and CUGR. Unlike FastRoute,
CUGR can finish an incremental global routing with congestion, so use it with
`has_congestion` to report that congestion. Run `global_route` first.

Example: `if { [has_congestion] } { report_congestion }`

```tcl
report_congestion
```

### Has Congestion

The `has_congestion` command returns 1 if the current global routing has
overflow and 0 otherwise. Run `global_route` first.

```tcl
has_congestion
```

### Global Route Debug Mode

The `global_route_debug` command allows you to start a debug mode to view the status of the Steiner Trees.
It also allows you to dump the input positions for the Steiner tree creation of a net.
This must be used before calling the `global_route` command.
Set the name of the net and the trees that you want to visualize.

The `-st`/`-rst`/`-tree2D`/`-tree3D`/`-edges3D` flags apply to the default
FastRoute engine, the `-cugr_*` flags to CUGR (`global_route -use_cugr`). Each
selected stage redraws the net and pauses; a stage CUGR skips is silently
inactive.

With `set_debug_level GRT cugr_slack 1` each selected stage also logs the debug
net's slack: the stage's result, then in parentheses the cached slack CUGR
ordered that stage with and the delta between them. This needs no GUI. The
trace re-estimates parasitics to report a stage's result, so post-route timing
can differ slightly from a run without it.

```tcl
global_route_debug
    [-st]
    [-rst]
    [-tree2D]
    [-tree3D]
	[-edges3D]
    [-cugr_pattern]
    [-cugr_res_aware]
    [-cugr_detours]
    [-cugr_maze]
    [-cugr_rrr]
    [-saveSttInput file_name]
    [-net net_name]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `-st` | Show the Steiner Tree generated by `stt`. |
| `-rst` | Show the Rectilinear Steiner Tree generated by `grt`. |
| `-tree2D` | Show the Rectilinear Steiner Tree generated by `grt` after the congestion iterations. |
| `-tree3D` | Show the 3D Rectilinear Steiner Tree post-layer assignment. |
| `-edges3D` | Show each edge being rerouted post-layer assignment. |
| `-cugr_pattern` | CUGR: topology after pattern routing (stage 1). |
| `-cugr_res_aware` | CUGR: topology after the resistance-aware re-route (stage 2). |
| `-cugr_detours` | CUGR: topology after pattern routing with detours (stage 3). |
| `-cugr_maze` | CUGR: topology after maze routing (stage 4). |
| `-cugr_rrr` | CUGR: topology after each rip-up and re-route iteration (stage 5). |
| `-saveSttInput` | File name to save `stt` input of a net. |
| `-net` | The name of the net name to be displayed. |

### Read Global Routing Guides

This command reads global routing guides.

```tcl
read_guides file_name
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `file_name` | Path to global routing guide. |

### Write Global Routing Segments

This command writes global routing segments, the raw routing data generated by
the global routing tool.

```tcl
write_global_route_segments file_name
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `file_name` | Path to global routing segments file. |

### Read Global Routing Segments

This command reads global routing segments, the raw routing data generated by
the global routing tool. Reading this format allows to perform parasitics
extraction, repair antennas and incremental routing over the input segments
file.

```tcl
read_global_route_segments file_name
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `file_name` | Path to global routing segments file. |

### Estimate Path Resistance Between Two Pins

This command calculates the path resistance between two pins considering the
vias and wires connecting them. The two pins need to be connected by the same
wire.

```tcl
estimate_path_resistance pin_name_1 pin_name_2 [-verbose]
```

#### Options

| Switch Name | Description |
| ----- | ----- |
| `pin_name_1` | Pin name 1 (e.g., `_437_/Y`). |
| `pin_name_2` | Pin name 1 (e.g., `_438_/A`). |
| `-verbose` | Print path details. |

## Example scripts

Examples scripts demonstrating how to run FastRoute on a sample design of `gcd` as follows:

```shell
./test/gcd.tcl
```

## Useful Developer Commands

If you are a developer, you might find these useful. More details can be found in the [source file](./src/GlobalRouter.cpp) or the [swig file](./src/GlobalRouter.i).

| Command Name | Description |
| ----- | ----- |
| `check_routing_layer` | Check if the layer is within the min/max routing layer specified. |
| `parse_layer_name` | Get routing layer number from layer name |
| `parse_layer_range` | Parses a range from `layer_range` argument of format (%s-%s). `cmd` argument is not used. |
| `check_region` | Checks the defined region if its within the die area. |
| `have_detailed_route` | Checks if block has detailed route already. |
| `design_is_placed` | Checks if every pin and every instance on a signal net is placed. |
| `have_congested_routes` | Checks if block has global routes that are congested and were not accepted with `-allow_congestion`. |

## Regression tests

There are a set of regression tests in `./test`. For more information, refer to this [section](../../README.md#regression-tests).

Simply run the following command:

```shell
bazelisk test //src/grt/...
```

## Limitations

## Using the Python interface to grt

```{warning}
The `Python` interface is currently in development and is subject to change.
```

The `Python` API tries to stay close to the API defined in the `C++` class
`GlobalRouter` that is located [here](./include/grt/GlobalRouter.h)

When initializing a design, a sequence of `Python` commands might look like
the following:

```python
from openroad import Design, Tech
tech = Tech()
tech.readLef(...)
design = Design(tech)
design.readDef(...)
gr = design.getGlobalRouter()
```

Here are some options to the `global_route`
command. (See `GlobalRouter.h` for a complete list)

```python
gr.setGridOrigin(x, y)                     # int, default 0,0
gr.setCongestionReportFile(file_name)      # string
gr.setCongestionIterations(n)                # int, default 50
gr.setAllowCongestion(allowCongestion)     # boolean, default False
gr.setCriticalNetsPercentage(percentage)   # float
gr.setMinRoutingLayer(minLayer)            # int
gr.setMaxRoutingLayer(maxLayer)            # int
gr.setMinLayerForClock(minLayer)           # int
gr.setMaxLayerForClock(maxLayer)           # int
gr.setVerbose(v)                           # boolean, default False
```

and when ready to actually do the global route:

```python
gr.globalRoute(save_guides)                # boolean, default False
```

If you have set `save_guides` to True, you can then save the guides in `file_name` with:

```python
design.getBlock().writeGuides(file_name)
```

You can find the index of a named layer with

```python
lindex = tech.getDB().getTech().findLayer(layer_name)
```

or, if you only have the `Python` design object

```python
lindex = design.getTech().getDB().getTech().findLayer(layer_name)
```

Be aware that much of the error checking is done in `Tcl`, so that with
the current `C++` / `Python` API, that might be an issue to deal
with. There are also some useful `Python` functions located in the `grt_aux.py` [file](./test/grt_aux.py)
but these are not considered a part of the *final* API and may be subject to change.

## References

-   Database comes from [OpenDB](https://github.com/The-OpenROAD-Project/OpenDB)
-   [FastRoute 4.1 documentation](./src/fastroute/README.md).  The FastRoute4.1
    version was received from [Yue Xu](mailto:yuexu@iastate.edu) on June 15, 2019.
-   Min Pan, Yue Xu, Yanheng Zhang and Chris Chu. "FastRoute: An Efficient and
    High-Quality Global Router. VLSI Design, Article ID 608362, 2012."
    Available [here](https://onlinelibrary.wiley.com/doi/10.1155/2012/608362).
-   C. J. Alpert, T. C. Hu, J. H. Huang, A. B. Kahng and
    D. Karger, "Prim-Dijkstra Tradeoffs for Improved Performance-Driven
    Global Routing", IEEE Transactions on Computer-Aided Design of
    Integrated Circuits and Systems 14(7) (1995), pp. 890-896. Available
    [here](https://vlsicad.ucsd.edu/Publications/Journals/j18.pdf).


## License

BSD 3-Clause License. See [LICENSE](../../LICENSE) file.
