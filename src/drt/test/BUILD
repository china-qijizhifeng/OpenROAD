# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2022-2025, The OpenROAD Authors

load("@rules_cc//cc:cc_binary.bzl", "cc_binary")
load("@rules_cc//cc:cc_test.bzl", "cc_test")
load("@rules_python//python:defs.bzl", "py_library", "py_test")
load("//test:regression.bzl", "doc_check_test", "regression_test")

package(features = ["layering_check"])

cc_test(
    name = "bonnroute_core_test",
    size = "small",
    srcs = ["BonnRouteCoreTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_same_net_labels_test",
    size = "medium",
    srcs = [
        "BonnRouteRoutingSpaceTestUtil.h",
        "BonnRouteSameNetLabelsTest.cpp",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_ray_and_potential_test",
    size = "small",
    srcs = ["BonnRouteRayAndPotentialTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_timing_test",
    size = "small",
    srcs = ["BonnRouteTimingTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_wire_junctions_test",
    size = "small",
    srcs = ["BonnRouteWireJunctionsTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_speculative_ripup_test",
    size = "small",
    srcs = ["BonnRouteSpeculativeRipupTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_joint_selection_test",
    size = "small",
    srcs = ["BonnRouteJointSelectionTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_partial_ripup_test",
    size = "small",
    srcs = ["BonnRoutePartialRipupTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_incremental_test",
    size = "small",
    srcs = ["BonnRouteIncrementalTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_potential_test",
    size = "medium",
    srcs = ["BonnRoutePotentialTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_offtrack_test",
    size = "medium",
    srcs = [
        "BonnRouteOffTrackTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_fixed_shapes_test",
    size = "small",
    srcs = [
        "BonnRouteFixedShapesTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_binary(
    name = "bonnroute_offtrack_bench",
    testonly = True,
    srcs = ["BonnRouteOffTrackBench.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_wire_model_test",
    size = "small",
    srcs = [
        "BonnRouteRoutingSpaceTestUtil.h",
        "BonnRouteWireModelTest.cpp",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_blocked_track_cost_test",
    size = "small",
    srcs = ["BonnRouteBlockedTrackCostTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_shape_grid_test",
    size = "small",
    srcs = [
        "BonnRouteRoutingSpaceTestUtil.h",
        "BonnRouteShapeGridTest.cpp",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_distance_rules_test",
    size = "small",
    srcs = [
        "BonnRouteDistanceRulesTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_fast_grid_test",
    size = "small",
    srcs = [
        "BonnRouteFastGridTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_fast_grid_dense_test",
    size = "small",
    srcs = [
        "BonnRouteFastGridDenseTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_io_pin_area_test",
    size = "small",
    srcs = ["BonnRouteIoPinAreaTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_search_queue_test",
    size = "small",
    srcs = ["BonnRouteSearchQueueTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_access_footprint_test",
    size = "small",
    srcs = [
        "BonnRouteAccessFootprintTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_partition_test",
    size = "small",
    srcs = [
        "BonnRoutePartitionTest.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_ordered_box_schedule_test",
    size = "small",
    srcs = ["BonnRouteOrderedBoxScheduleTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

cc_test(
    name = "bonnroute_worker_cancel_test",
    size = "small",
    srcs = ["BonnRouteWorkerCancelTest.cpp"],
    deps = ["//src/drt:base_types"],
)

cc_test(
    name = "bonnroute_tail_pipeline_test",
    size = "small",
    srcs = ["BonnRouteTailPipelineTest.cpp"],
    deps = ["//src/drt:bonnroute_core"],
)

# Measurements of the routing-space data structures on random instances.
cc_binary(
    name = "bonnroute_routing_space_bench",
    testonly = True,
    srcs = [
        "BonnRouteRoutingSpaceBench.cpp",
        "BonnRouteRoutingSpaceTestUtil.h",
    ],
    deps = [
        "//src/drt:bonnroute_core",
        "@boost.geometry",
    ],
)

exports_files(
    [
        "sky130hs/sky130hs.tlef",
        "sky130hs/sky130hs_std_cell.lef",
        "top_level_term2.def",
    ],
    visibility = ["//src/dbSta/test:__pkg__"],
)

COMPULSORY_TESTS = [
    "down_access_term",
    "drc_test",
    "ispd18_sample",
    "ispd18_sample_incr",
    "ispd18_sample_incr_no_pin_access",
    "ispd18_sample_reroute",
    "ndr_vias1",
    "ndr_vias2",
    "ndr_vias3",
    "ndr_no_auto_taper",
    "obstruction",
    "pa_above_top_layer",
    "pa_single_pin",
    "single_cut_minimumcut",
    "single_step",
    "ta_ap_aligned",
    "ta_pin_aligned",
    "top_level_term",
    "top_level_term2",
    "via_access_layer",
]

PASSFAIL_TESTS = [
]

regression_test(
    name = "drc_window",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "drc_window.def",
    ],
)

regression_test(
    name = "bonnroute_incremental_fallback",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "ta_ap_aligned.def",
        "ta_ap_aligned.route_guide",
    ],
)

regression_test(
    name = "bonnroute_native_closure",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "ta_ap_aligned.def",
        "ta_ap_aligned.route_guide",
    ],
)

regression_test(
    name = "bonnroute_incremental_keep",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "ta_ap_aligned.def",
        "ta_ap_aligned.route_guide",
    ],
)

regression_test(
    name = "pa_incremental",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "ta_ap_aligned.def",
        "ta_ap_aligned.route_guide",
    ],
    env = {"DRT_PA_INCREMENTAL_CHECK": "1"},
)

regression_test(
    name = "bonnroute_incremental_ndr",
    check_log = False,
    check_passfail = True,
    data = [
        ":regression_resources",
        "ta_ap_aligned.def",
        "ta_ap_aligned.route_guide",
    ],
)

ALL_TESTS = COMPULSORY_TESTS + PASSFAIL_TESTS

BIG_TESTS = [
    "ndr_vias1",
    "ndr_vias2",
    "ndr_no_auto_taper",
]

PY_TESTS = [
    "ispd18_sample",
    "single_step",
    "top_level_term",
    "top_level_term2",
]

filegroup(
    name = "regression_resources",
    # Dependencies could be specified more narrowly per test case,
    # but at least it is not a glob of everything and there are
    # per test glob patterns below.
    srcs = [
        "Nangate45/Nangate45_stdcell.lef",
        "Nangate45/Nangate45_tech.lef",
        "drt_aux.py",
        "gcd_nangate45.route_guide",
        "gcd_nangate45.tcl",
        "gcd_nangate45_distributed.tcl",
        "gcd_nangate45_dump_worker.tcl",
        "gcd_nangate45_preroute.def",
        "gcd_nangate45_test_worker.tcl",
        "gcd_sky130hd.def",
        "gcd_sky130hd.guide",
        "helpers.py",
        "helpers.tcl",
        "sky130hd/sky130_fd_sc_hd__ff_n40C_1v95.lib",
        "sky130hd/sky130_fd_sc_hd__ss_n40C_1v40.lib",
        "sky130hd/sky130_fd_sc_hd__tt_025C_1v80.lib",
        "sky130hd/sky130_fd_sc_hd_merged.lef",
        "sky130hd/sky130hd.pdn.tcl",
        "sky130hd/sky130hd.rc",
        "sky130hd/sky130hd.rcx_rules",
        "sky130hd/sky130hd.tlef",
        "sky130hd/sky130hd.tracks",
        "sky130hd/sky130hd.vars",
        "sky130hd/sky130hd_multi_patterned.tlef",
        "sky130hd/sky130hd_std_cell.lef",
        "sky130hd/sky130hd_std_cell_vt.lef",
        "sky130hd/sky130hd_tt.lib",
        "sky130hd/sky130hd_vt.tlef",
        "sky130hd/work_around_yosys/formal_pdk.v",
        "sky130hs/sky130_fd_sc_hs__tt_025C_1v80.lib",
        "sky130hs/sky130_fd_sc_hs_merged.lef",
        "sky130hs/sky130hs.pdn.tcl",
        "sky130hs/sky130hs.rc",
        "sky130hs/sky130hs.rcx_rules",
        "sky130hs/sky130hs.tlef",
        "sky130hs/sky130hs.tracks",
        "sky130hs/sky130hs.vars",
        "sky130hs/sky130hs_ip_global.cfg",
        "sky130hs/sky130hs_std_cell.lef",
        "sky130hs/sky130hs_tt.lib",
        "testcase/ispd18_sample/ispd18_sample.input.def",
        "testcase/ispd18_sample/ispd18_sample.input.guide",
        "testcase/ispd18_sample/ispd18_sample.input.lef",
    ],
)

[
    filegroup(
        name = test_name + "_resources",
        srcs = [":regression_resources"] + glob(
            [
                test_name + ".*",
            ],
        ) + ([
            "ispd18_sample.defok",
        ] if test_name in [
            "ispd18_sample_incr",
            "ispd18_sample_incr_no_pin_access",
            "single_step",
        ] else []) + ([
            "gf180/gf180mcu_5LM_1TM_9K_9t_tech.lef",
        ] if test_name == "pa_single_pin" else []),
    )
    for test_name in ALL_TESTS
]

[
    regression_test(
        name = test_name,
        size = "large" if test_name in BIG_TESTS else "small",
        check_passfail = True if test_name in PASSFAIL_TESTS else False,
        data = [":" + test_name + "_resources"],
        visibility = ["//visibility:public"],
    )
    for test_name in ALL_TESTS
]

# BonnRoute DR end-to-end regressions: pass/fail on the last log line (the
# log carries timings, so it is not compared with a golden file).
BONNROUTE_TCL_TESTS = [
    "bonnroute_access_completion",
    "bonnroute_port_contact",
]

[
    filegroup(
        name = test_name + "_resources",
        srcs = [":regression_resources"] + glob([test_name + ".*"]),
    )
    for test_name in BONNROUTE_TCL_TESTS
]

[
    regression_test(
        name = test_name,
        size = "small",
        check_log = False,
        check_passfail = True,
        data = [":" + test_name + "_resources"],
    )
    for test_name in BONNROUTE_TCL_TESTS
]

py_library(
    name = "helpers",
    srcs = [
        "drt_aux.py",
        "helpers.py",
    ],
    imports = ["."],
    deps = [
        "//python/openroad:openroadpy",
    ],
)

[
    py_test(
        name = test_name,
        srcs = [test_name + ".py"],
        data = [":" + test_name + "_resources"],
        tags = ["py"],
        deps = [
            ":helpers",
            "//python/openroad:openroadpy",
        ],
    )
    for test_name in PY_TESTS
]

cc_test(
    name = "bonnroute_io_pin_repair_test",
    size = "medium",
    srcs = [
        "BonnRouteIoPinRepairTest.cpp",
        "fixture.cpp",
        "fixture.h",
    ],
    includes = [
        "../src",
    ],
    deps = [
        "//src/drt:base_types",
        "//src/drt:bonnroute_core",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)
cc_test(
    name = "bonnroute_lef58_diff_test",
    size = "medium",
    srcs = [
        "BonnRouteLef58DiffTest.cpp",
        "fixture.cpp",
        "fixture.h",
    ],
    includes = [
        "../src",
    ],
    deps = [
        "//src/drt:base_types",
        "//src/drt:bonnroute_core",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

test_suite(
    name = "gc_test",
    tests = [":gc_unittest"],
)

cc_test(
    name = "gc_unittest",
    srcs = [
        "fixture.cpp",
        "fixture.h",
        "gcTest.cpp",
    ],
    includes = [
        "../src",
    ],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

test_suite(
    name = "ta_test",
    tests = [":ta_unittest"],
)

cc_test(
    name = "ta_unittest",
    srcs = [
        "fixture.cpp",
        "fixture.h",
        "taTest.cpp",
    ],
    includes = [
        "../src",
    ],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

py_test(
    name = "drt_man_tcl_check",
    srcs = ["drt_man_tcl_check.py"],
    data = ["//src/drt:doc_files"],
    tags = [
        "doc_check",
        "py",
    ],
    deps = ["//docs/src/scripts:extract_utils"],
)

doc_check_test(
    name = "drt_readme_msgs_check",
    data = [
        "//src/drt:doc_files",
        "//src/drt:messages_txt",
    ],
    visibility = ["//visibility:public"],
)

regression_test(
    name = "aes_nangate45",
    timeout = "long",
    check_log = False,
    data = [
        "aes_nangate45.route_guide",
        "aes_nangate45_preroute.def",
        ":regression_resources",
    ],
    tags = ["manual"],
    visibility = ["//visibility:public"],
)

cc_test(
    name = "WatermarkCostTest",
    srcs = ["WatermarkCostTest.cpp"],
    deps = [
        "//src/drt:base_types",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "spacing_geometry_test",
    srcs = ["spacingGeometryTest.cpp"],
    deps = [
        "//src/drt:base_types",
        "//src/odb/src/db",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "layer_spacing_test",
    srcs = ["layerSpacingTest.cpp"],
    includes = ["../src"],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "via_cleanup_unittest",
    srcs = [
        "ViaCleanupTest.cpp",
        "fixture.cpp",
        "fixture.h",
    ],
    includes = ["../src"],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "flex_dr_init_unittest",
    srcs = [
        "FlexDRInitTest.cpp",
        "FlexMazeSearchTest.cpp",
        "fixture.cpp",
        "fixture.h",
    ],
    includes = [
        "../src",
    ],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "route_trial_unittest",
    srcs = [
        "RouteTrialTest.cpp",
        "fixture.cpp",
        "fixture.h",
    ],
    includes = ["../src"],
    deps = [
        "//src/drt:base_types",
        "//src/drt:drt_impl",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)
