# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

load("@rules_cc//cc:cc_test.bzl", "cc_test")

package(
    features = ["layering_check"],
)

cc_test(
    name = "TestFusionStore",
    srcs = ["TestFusionStore.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestFusionTx",
    srcs = ["TestFusionTx.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestDplFusionTx",
    srcs = ["TestDplFusionTx.cpp"],
    deps = [
        "//src/dpl",
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestCongestionGrid",
    srcs = ["TestCongestionGrid.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestUnifiedMoveEvaluator",
    srcs = ["TestUnifiedMoveEvaluator.cpp"],
    deps = [
        "//src/dpl",
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestPinAccessRiskModel",
    srcs = ["TestPinAccessRiskModel.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestTrackAssigner",
    srcs = ["TestTrackAssigner.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestPatchEcoCoordinator",
    srcs = ["TestPatchEcoCoordinator.cpp"],
    deps = [
        "//src/dpl",
        "//src/drt:bonnroute_core",
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestCowCheckpoint",
    srcs = ["TestCowCheckpoint.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestComputeAndSurrogate",
    srcs = ["TestComputeAndSurrogate.cpp"],
    deps = [
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "TestFusionEndToEndFlow",
    srcs = ["TestFusionEndToEndFlow.cpp"],
    deps = [
        "//src/cts:skew_schedule",
        "//src/dpl",
        "//src/drt:bonnroute_core",
        "//src/est",
        "//src/fusion",
        "//src/odb/src/db",
        "//src/odb/test/cpp/helper",
        "//src/syn:physical",
        "//src/syn/src/ir",
        "@googletest//:gtest",
    ],
)

cc_test(
    name = "TestFusionEngineWiring",
    srcs = ["TestFusionEngineWiring.cpp"],
    deps = [
        "//src/ant",
        "//src/cts:skew_schedule",
        "//src/dbSta",
        "//src/dbSta:dbNetwork",
        "//src/dpl",
        "//src/drt:bonnroute_core",
        "//src/est",
        "//src/fusion",
        "//src/gpl",
        "//src/grt",
        "//src/odb/src/db",
        "//src/rsz",
        "//src/sta:opensta_lib",
        "//src/stt",
        "//src/tst",
        "//src/tst:loaded_design",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
    ],
)
