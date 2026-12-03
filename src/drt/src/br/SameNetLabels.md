# Same-net rules in the vertex search as a label system

`set_bonnroute_dr_param same_net_labels 1` (default 0). Sources: Ahrens,
*Efficient Algorithms for Routing a Net Subject to VLSI Design Rules* (PhD
thesis, Bonn 2020), Sec. 4.5 to 4.7; Gester, *VLSI Routing for Advanced
Technology* (PhD thesis, Bonn 2015), Sec. 5.4.2. The label types below are
this implementation's; the sources give the framework (label system,
multi-label progression, the search loop around it).

## Rules

A rule relates two objects of one net; a path satisfies the rules when
every pair of its objects does:

| pair | interface (`br::SameNetLabels`) |
| --- | --- |
| a via of the path and the net's pins and routed connections | `viaAllowed` |
| two vias of the path | `viaPairAllowed` |
| a via of the path and the access path of the path's source | `viaSourceAllowed` |
| a via of the path and the access path of the path's target | `viaTargetAllowed` |

`br::SameNetLabelRules` answers them on shapes: two shapes of the net on one
shape-grid layer conflict when they are separate (metal: they neither
overlap nor touch; cuts: they are different cuts) and violate the layer's
distance rules of the routing space (`br::shapesViolate`: spacing by width
and run length, line ends, LEF58 side rules, cut spacing and cut classes).
FlexGC reports such pairs as same-net Metal Spacing, end-of-line, keep-out
and Cut Spacing markers. Two metal shapes that lie diagonally (apart in x
and in y) conflict through the diagonal spacing requirement only: FlexGC's
corner spacing needs a convex polygon corner away from a short line end,
which two pieces of one net rarely form (`same_net_labels 3` with the pair
diagnostics: none of 384 diagonal corner or side pairs of aes_asap7
reported at the hand-off, 49 of 53 diagonal spacing pairs of
jpeg_sky130hd and ibex_sky130hd reported). A path via is the via model of the net's wire
type. `BonnRouteDR::LabelRules` adds the net's pin shapes, the wires and
vias of its routed connections, and the vias and wires of the access
options behind the source and target entries of a search.

Straight runs (`br::LabelRun`): when the path runs along one track of a
layer between two consecutive vias, from its source to its first via, or
from its last via to its target, without a jog, the wire of that run (the
wire type's preferred model swept along it) joins the metal it touches.
Two metal shapes on the run's layer that touch the run's wire and stay
inside its band across the track are one bar and never conflict, as in
FlexGC's polygons (asap7: pads as wide as the wire). Pads wider than the
wire protrude from the band and keep their rule.

Filled gaps: two metal shapes that face each other across a gap (in x with
an overlap in y, or the converse) are one polygon when the net's known
metal covers the gap's rectangle; they never conflict. FlexGC sees no edge
between them then. The known metal of a query is the net's pins and routed
connections, for a via against an access path that path's vias and wires,
and the wire of the straight run. The check of a found path
(`PathSearch::labelViolations`, `SameNetLabels::setPath`) adds the path's
own wires and via pads. Typical cases: asap7 pads as wide as the wire on a
wire of an earlier connection, or joined to an access pad by the access
wire. Pads that protrude from the filling metal keep their rule.

With `same_net_label_notch_exempt 1` (and `notch_fill`), a metal pair that
the notch fill can join is no conflict: a gap in x or in y, an overlap of
at least the layer's minimum width along the gap, and only the spacing
requirement violated (`SameNetLabelRules::notchFillable`).

The wires of the path itself carry no rule: a pad beside a wire of its own
path and pieces below the minimum area stay with the post-processing
(`notch_fill`, minimum-area extensions). The label search sees the path's
own metal only along straight runs, so it is stricter than the check of a
found path: a plain path whose gaps only its own wires fill is kept
without a label search.

## Label types and transitions

A label is a vertex with a type: `free`, a via of the path (its *anchor*),
or the access path of the source entry the path starts from.

| step | condition | type at the head |
| --- | --- | --- |
| start at a source vertex | the plain search's entry of the vertex (first cheapest) | the entry's access path if it has shapes, else `free` |
| wire | legality and cost of the plain search | the same type with its straight run inside its window, `free` outside |
| jog | legality and cost of the plain search | the same type without the straight run inside its window, `free` outside |
| via | plain legality, `viaAllowed`, and against the type with its straight run: `viaPairAllowed` (via), `viaSourceAllowed` (source) | the new via with a straight run of length 0 |
| end at a target entry of the vertex | `viaTargetAllowed` for a via type, with its straight run | — |

Windows (`viaReaches`, `sourceReaches`): a via stays a label's type while a
via placed at the label's vertex can still violate a rule against it
(`SameNetLabelRules::pairReach`), and on the way to the vertex of a target
entry whose access path it violates. Types cost nothing and keep
themselves along wires, so subdividing a wire changes no progression
(property 1 of Definition 4.3 in the thesis).

Dominance: a `free` label of a vertex with at most the cost of a typed
label replaces it (it allows every continuation), and so does the label of
the same type with a straight run for the one without; labels of different
types are kept side by side.

The search is Dijkstra's algorithm on (vertex, type) with the edge costs,
penalties, legality queries and future cost of the plain search
(`BrLabelSearch.cpp`). The number of types per vertex is at most 1 + the
via positions of a window + the sources, so the bound of Theorem 4.8 of
the thesis applies with a constant number of label types.

## Progressions and the check

The label search returns a cost-minimal *progression*: a label that leaves
a window forgets its type, so a walk may come back and violate the rule the
type stood for, or visit a vertex twice (the path version of the problem is
NP-hard: thesis Theorems 4.1 and 4.5). Every result is therefore checked
pair by pair (`PathSearch::labelViolations`):

1. the plain search runs as before; its path is checked;
2. a path without violations is kept (`kLabelsClean`);
3. otherwise the label search runs; its progression replaces the plain
   path when it visits no vertex twice and has fewer violations
   (`kLabelsResolved` with none left, `kLabelsImproved`);
4. in every other case the plain path is kept: no progression, a repeated
   vertex, no fewer violations, or the effort or detour bound
   (`same_net_label_effort` times the vertices the plain search settled
   plus `SearchRequest::same_net_label_effort_base`;
   `same_net_label_detour`).

A connection the plain search finds is therefore never lost, and with
`same_net_labels 0` the search is the plain search.

Since every simple path that satisfies the rules of the label search is a
progression of the label graph, an accepted label path without violations
is a cheapest simple path that satisfies those rules
(`bonnroute_same_net_labels_test` compares it with an enumeration of the
simple paths, and every checked path with the shapes written out).

## Statistics

DRT-9300 (verbose): paths checked, violating paths by rule, label searches
by outcome, violations left, labels settled against the vertices the plain
searches of the same connections settled, added path cost, thread time.
The counters of the plain search (settled vertices, heap pops, legality
queries) and every budget derived from them count the plain search only.
DRT-9301 warns when the counters do not conserve (one label search per
violating path, per checked path with `same_net_labels 2`, and one outcome
per label search). With the debug group `bonnroute_same_net_labels`, one
line per rule and rule family counts the shape pairs of the violating
plain paths that conflict before the filled-gap rule, by what fills their
gap (`SameNetLabelRules::countConflicts`).

## Observation and pair diagnostics

`same_net_labels 3` checks every path of the vertex search like mode 1 and
keeps it: no label search runs, the routing equals that of `0`, and DRT-9300
counts the violating paths (outcome "observed"). With the debug group
`bonnroute_same_net_label_pairs`, every checked path that violates a rule
writes one line per conflicting shape pair (net, outcome, rule, family, what
fills the gap, layer, both rectangles in DBU) after the search decided its
outcome; with mode 3 these lines describe the routing of `same_net_labels 0`,
so they can be matched with the markers FlexDR's checker reports there.
