# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

load("@rules_cc//cc:cc_test.bzl", "cc_test")

package(
    features = ["layering_check"],
)

cc_test(
    name = "TestDensityFill",
    srcs = ["TestDensityFill.cpp"],
    copts = ["-fopenmp"],
    deps = [
        "//src/fin",
        "//src/odb/src/db",
        "//src/utl",
        "@googletest//:gtest",
        "@googletest//:gtest_main",
        "@openmp",
    ],
)
