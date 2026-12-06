# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

load("@rules_cc//cc:cc_library.bzl", "cc_library")

package(
    default_visibility = ["//:__subpackages__"],
    features = ["layering_check"],
)

cc_library(
    name = "fusion",
    srcs = [
        "src/CongestionGrid.cpp",
        "src/FusionStore.cpp",
        "src/FusionTx.cpp",
        "src/PatchEcoCoordinator.cpp",
        "src/PinAccessRiskModel.cpp",
        "src/TrackAssigner.cpp",
        "src/UnifiedMoveEvaluator.cpp",
    ],
    hdrs = [
        "include/fusion/CongestionGrid.h",
        "include/fusion/FusionStore.h",
        "include/fusion/FusionTx.h",
        "include/fusion/PatchEcoCoordinator.h",
        "include/fusion/PinAccessRiskModel.h",
        "include/fusion/TrackAssigner.h",
        "include/fusion/UnifiedMoveEvaluator.h",
    ],
    includes = ["include"],
    deps = [
        "//src/odb/src/db",
    ],
)
