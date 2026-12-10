# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2025, The OpenROAD Authors

load("@rules_cc//cc:cc_binary.bzl", "cc_binary")
load("@rules_cc//cc:cc_library.bzl", "cc_library")
load("//bazel:python_wrap_cc.bzl", "python_wrap_cc", "python_wrap_library")
load("//bazel:tcl_encode_or.bzl", "tcl_encode")
load("//bazel:tcl_wrap_cc.bzl", "tcl_wrap_cc")
load("//test:regression.bzl", "messages_txt")

package(
    default_visibility = ["//:__subpackages__"],
    features = ["layering_check"],
)

cc_library(
    name = "abstract-fastroute",
    hdrs = [
        "src/fastroute/include/AbstractFastRouteRenderer.h",
        "src/fastroute/include/DataType.h",
    ],
    includes = ["src/fastroute/include"],
    visibility = ["//visibility:private"],
    deps = [
        "//src/stt",
        "//src/utl",
    ],
)

cc_library(
    name = "abstract-cugr",
    hdrs = [
        "src/cugr/include/AbstractCugrRenderer.h",
    ],
    includes = ["src/cugr/include"],
    visibility = ["//visibility:private"],
    deps = [
        ":groute",
        "//src/odb/src/db",
    ],
)

cc_library(
    name = "groute",
    hdrs = ["include/grt/GRoute.h"],
    includes = [
        "include",
    ],
    deps = ["//src/odb/src/db"],
)

# Extra space of BonnRoute global routing for detailed routing (odb
# property format, header only).
cc_library(
    name = "bonnroute_extra_space",
    hdrs = ["include/grt/BonnRouteExtraSpace.h"],
    includes = [
        "include",
    ],
    visibility = [
        "//src/drt:__subpackages__",
        "//src/grt:__subpackages__",
    ],
)

# Timing attributes handed from OpenSTA / global routing to BonnRoute
# global and detailed routing (odb property format, header only).
cc_library(
    name = "bonnroute_timing",
    hdrs = ["include/grt/BonnRouteTiming.h"],
    includes = [
        "include",
    ],
    visibility = [
        "//src/drt:__subpackages__",
        "//src/grt:__subpackages__",
    ],
)

cc_library(
    name = "route_pt",
    hdrs = ["include/grt/RoutePt.h"],
    includes = [
        "include",
    ],
)

cc_library(
    name = "fastroute",
    srcs = [
        "src/fastroute/src/FastRoute.cpp",
        "src/fastroute/src/RSMT.cpp",
        "src/fastroute/src/RipUp.cpp",
        "src/fastroute/src/graph2d.cpp",
        "src/fastroute/src/maze.cpp",
        "src/fastroute/src/maze3D.cpp",
        "src/fastroute/src/route.cpp",
        "src/fastroute/src/utility.cpp",
    ],
    hdrs = [
        "src/fastroute/include/FastRoute.h",
        "src/fastroute/include/Graph2D.h",
        "src/fastroute/include/Overflow.h",
    ],
    copts = [
        "-fopenmp",
    ],
    includes = [
        "include",
        "src/fastroute/include",
    ],
    deps = [
        ":abstract-fastroute",
        ":groute",
        "//src/dbSta",
        "//src/dbSta:dbNetwork",
        "//src/est:parasitics_service",
        "//src/odb/src/db",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/utl",
        "@boost.container_hash",
        "@boost.icl",
        "@boost.multi_array",
    ],
)

cc_library(
    name = "cugr",
    srcs = [
        "src/cugr/src/BonnRoute.cpp",
        "src/cugr/src/BonnRouteCapacity.cpp",
        "src/cugr/src/BonnRouteOracle.cpp",
        "src/cugr/src/BonnRouteParams.cpp",
        "src/cugr/src/BonnRouteResources.cpp",
        "src/cugr/src/BonnRouteSharing.cpp",
        "src/cugr/src/CUGR.cpp",
        "src/cugr/src/Design.cpp",
        "src/cugr/src/GRNet.cpp",
        "src/cugr/src/GRTree.cpp",
        "src/cugr/src/GeoTypes.cpp",
        "src/cugr/src/GridGraph.cpp",
        "src/cugr/src/Layers.cpp",
        "src/cugr/src/MazeRoute.cpp",
        "src/cugr/src/MazeRoute.h",
        "src/cugr/src/Netlist.cpp",
        "src/cugr/src/PatternRoute.cpp",
        "src/cugr/src/PatternRoute.h",
    ],
    # The internal headers are public so that //src/grt/test unit tests
    # can exercise BonnRoute on a GridGraph.
    hdrs = [
        "src/cugr/include/CUGR.h",
        "src/cugr/src/BonnRoute.h",
        "src/cugr/src/BonnRouteCapacity.h",
        "src/cugr/src/BonnRouteResources.h",
        "src/cugr/src/Design.h",
        "src/cugr/src/GRNet.h",
        "src/cugr/src/GRTree.h",
        "src/cugr/src/GeoTypes.h",
        "src/cugr/src/GridGraph.h",
        "src/cugr/src/Layers.h",
        "src/cugr/src/Netlist.h",
        "src/cugr/src/geo.h",
        "src/cugr/src/robin_hood.h",
    ],
    copts = [
        "-fopenmp",
    ],
    includes = [
        "include",
        "src",
        "src/cugr/include",
        "src/cugr/src",
    ],
    deps = [
        ":abstract-cugr",
        ":bonnroute_extra_space",
        ":bonnroute_timing",
        ":groute",
        "//src/dbSta",
        "//src/dbSta:dbNetwork",
        "//src/est:parasitics_service",
        "//src/odb/src/db",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/utl",
        "@openmp",
    ],
)

cc_library(
    name = "grt_impl",
    srcs = [
        "src/GlobalRouter.cpp",
        "src/Grid.cpp",
        "src/Grid.h",
        "src/Net.cpp",
        "src/Pin.cpp",
        "src/RepairAntennas.cpp",
        "src/RoutingCongestion.cpp",
        "src/RoutingTracks.h",
        "src/Rudy.cpp",
    ],
    hdrs = [
        "include/grt/GlobalRouter.h",
        "include/grt/PinGridLocation.h",
        "include/grt/RoutingCongestion.h",
        "include/grt/Rudy.h",
        "src/AbstractGrouteRenderer.h",
        "src/AbstractRoutingCongestionDataSource.h",
        "src/LocalAntennaRepair.h",
        "src/Net.h",
        "src/Pin.h",
        "src/RepairAntennas.h",
    ],
    copts = [
        "-fopenmp",
    ],
    includes = [
        "include",
        "src",
    ],
    visibility = [
        "//src/grt:__subpackages__",
    ],
    deps = [
        ":abstract-fastroute",
        ":bonnroute_timing",
        ":cugr",
        ":fastroute",
        ":groute",
        ":route_pt",
        "//src/ant",
        "//src/dbSta",
        "//src/dbSta:dbNetwork",
        "//src/dpl",
        "//src/drt:pin_access_service",
        "//src/fusion",
        "//src/odb/src/db",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/utl",
        "@boost.geometry",
        "@boost.graph",
        "@boost.icl",
        "@boost.iterator",
        "@boost.polygon",
        "@openmp",
    ],
)

cc_library(
    name = "grt",
    hdrs = [
        "include/grt/GlobalRouter.h",
        "include/grt/PinGridLocation.h",
        "include/grt/RoutingCongestion.h",
        "include/grt/Rudy.h",
    ],
    includes = [
        "include",
    ],
    deps = [
        ":groute",
        ":grt_impl",
        ":route_pt",
        "//src/odb/src/db",
        "//src/utl",
    ],
)

cc_library(
    name = "ui",
    srcs = [
        "src/GrouteRenderer.cpp",
        "src/GrouteRenderer.h",
        "src/MakeGlobalRouter.cpp",
        "src/cugr/src/CugrRenderer.cpp",
        "src/fastroute/src/FastRouteRenderer.cpp",
        "src/heatMap.cpp",
        "src/heatMap.h",
        "src/heatMapRudy.cpp",
        "src/heatMapRudy.h",
        ":swig",
        ":tcl",
    ],
    hdrs = [
        "include/grt/MakeGlobalRouter.h",
        "src/cugr/include/CugrRenderer.h",
        "src/fastroute/include/FastRouteRenderer.h",
    ],
    copts = [
        "-Wno-missing-braces",  # from TCL swigging
        "-fopenmp",
    ],
    includes = [
        "include",
        "src",
        "src/cugr/include",
        "src/fastroute/include",
    ],
    deps = [
        ":abstract-cugr",
        ":abstract-fastroute",
        ":cugr",
        ":fastroute",
        ":groute",
        ":grt_impl",
        "//:ord",
        "//src/odb/src/db",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/utl",
        "//src/web:core",
        "@boost.stacktrace",
        "@tcl_lang//:tcl",
    ],
)

tcl_encode(
    name = "tcl",
    srcs = [
        "src/GlobalRouter.tcl",
    ],
    char_array_name = "grt_tcl_inits",
    namespace = "grt",
)

tcl_wrap_cc(
    name = "swig",
    srcs = [
        "src/GlobalRouter.i",
        "//:error_swig",
    ],
    module = "grt",
    namespace_prefix = "grt",
    root_swig_src = "src/GlobalRouter.i",
    swig_includes = [
        "src",
    ],
    deps = [
        "//src/odb:swig",
    ],
)

python_wrap_cc(
    name = "swig-py",
    srcs = [
        "include/grt/GlobalRouter.h",
        "src/GlobalRouter-py.i",
        "//:error_swig-py",
    ],
    module = "grt_py",
    root_swig_src = "src/GlobalRouter-py.i",
    swig_includes = [
        "include",
        "src",
    ],
)

filegroup(
    name = "doc_files",
    srcs = [
        "README.md",
        "src/GlobalRouter.tcl",
    ],
    visibility = ["//src/grt/test:__pkg__"],
)

messages_txt(
    visibility = [
        "//docs:__pkg__",
        "//src/grt/test:__pkg__",
    ],
)

python_wrap_library(
    name = "py_wrap",
    includes = ["src"],
    deps = [":grt"],
)

# HeLEM global router core (no OpenDB dependency) and ISPD 2024 file I/O.
cc_library(
    name = "helem_core",
    srcs = [
        "src/helem/core/HelemRouter.cpp",
        "src/helem/ispd24/Ispd24Io.cpp",
    ],
    hdrs = [
        "src/helem/core/GCellGraph.h",
        "src/helem/core/HelemRouter.h",
        "src/helem/ispd24/Ispd24Io.h",
    ],
    copts = ["-fopenmp"],
    includes = ["src/helem"],
    visibility = ["//visibility:private"],
    deps = ["@openmp"],
)

# Runs HeLEM on ISPD 2024 contest inputs (.cap/.net).
cc_binary(
    name = "helem_route",
    srcs = ["src/helem/ispd24/helem_route_main.cpp"],
    copts = ["-fopenmp"],
    deps = [
        ":helem_core",
        "//src/stt",
        "@openmp",
    ],
)

# Runs OpenROAD's FastRoute core on the same ISPD 2024 inputs, for
# comparison with helem_route on an identical grid, capacity and pin access.
cc_binary(
    name = "fastroute_ispd24",
    srcs = ["src/helem/ispd24/fastroute_ispd24_main.cpp"],
    copts = ["-fopenmp"],
    deps = [
        ":fastroute",
        ":groute",
        # GSegment's operator== and hash are defined in GlobalRouter.cpp.
        ":grt_impl",
        ":helem_core",
        "//src/dbSta",
        "//src/odb/src/db",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/utl",
        "@openmp",
        "@tcl_lang//:tcl",
    ],
)
