// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2023-2025, The OpenROAD Authors

#include <utility>
#include <vector>

#include "cts/TritonCTS.h"
#include "gtest/gtest.h"
#include "src/cts/src/Clock.h"
#include "src/cts/src/Clustering.h"
#include "src/cts/src/HTreeBuilder.h"
#include "src/cts/src/SinkClustering.h"
#include "utl/Logger.h"

namespace cts {

TEST(HTreeBuilderTest, Instantiates)
{
  Clock clock(/*netName=*/"clk",
              /*clockPin=*/"p0",
              /*sdcClockName=*/"clk",
              /*clockPinX=*/0,
              /*clockPinY=*/0);

  utl::Logger logger;
  HTreeBuilder instance(
      /*options=*/nullptr, clock, /*parent=*/nullptr, &logger, nullptr);
}

TEST(Cluster, BranchingPointIsDisabledIfNoBranchesAreProvided)
{
  utl::Logger logger;
  CKMeans::Clustering clustering_engine(/*sinks=*/
                                        {{10, 20},
                                         {10, 10},
                                         {40, 40},
                                         {50, 50}},
                                        &logger);
  std::vector<std::pair<float, float>> means_without_branching
      = {{16, 41}, {33, 18}};

  // Better names
  //  iter
  //  number_of_clusters
  //  max_cluster_size
  //  maximum_iteration_count
  //  power
  clustering_engine.iterKmeans(/*iter=*/1,
                               /*n=*/2,
                               /*cap=*/2,
                               /*max*/ 5,
                               /*power*/ 4,
                               means_without_branching);

  CKMeans::Clustering clustering_engine_with_branching(/*sinks=*/
                                                       {{10, 20},
                                                        {10, 10},
                                                        {40, 40},
                                                        {50, 50}},
                                                       0,
                                                       0,
                                                       &logger);
  std::vector<std::pair<float, float>> means_with_branching
      = {{16, 41}, {33, 18}};
  clustering_engine_with_branching.iterKmeans(/*iter=*/1,
                                              /*n=*/2,
                                              /*cap=*/2,
                                              /*max*/ 5,
                                              /*power*/ 4,
                                              means_with_branching);

  EXPECT_NE(means_without_branching[0].first, means_with_branching[0].first);
}

// Check that we avoid a divide-by-zero error when the region has
// zero height.
TEST(SinkClusteringTest, ZeroHeightRegion)
{
  // Setup
  utl::Logger logger;
  CtsOptions options(&logger, nullptr);
  TechChar techChar(
      &options, nullptr, nullptr, nullptr, nullptr, nullptr, &logger);
  Clock net("clock", "clock", "clock", 0, 0);
  HTreeBuilder HTree(&options, net, nullptr, &logger, nullptr);
  SinkClustering clustering(&options, &techChar, &HTree);
  for (int i = 0; i < 3; ++i) {
    clustering.addPoint(i, 0);
    clustering.addCap(0);
  }

  // Run
  unsigned best_size;
  float best_diameter;
  clustering.run(1, 1, 1, best_size, best_diameter);

  // Pass == no crash
}

TEST(SinkClusteringTest, ParallelMatchesSingleThreadAndSpatialRepair)
{
  auto run_with_threads =
      [](int threads, int num_sinks, unsigned group_size, float max_diameter) {
        utl::Logger logger;
        CtsOptions options(&logger, nullptr);
        options.setNumThreads(threads);
        options.setSinkClusteringSize(group_size);
        options.setMaxDiameter(max_diameter);
        TechChar techChar(
            &options, nullptr, nullptr, nullptr, nullptr, nullptr, &logger);
        Clock net("clock", "clock", "clock", 0, 0);
        HTreeBuilder HTree(&options, net, nullptr, &logger, nullptr);
        SinkClustering clustering(&options, &techChar, &HTree);
        for (int i = 0; i < num_sinks; ++i) {
          const double x = static_cast<double>((i * 37) % 1000);
          const double y = static_cast<double>((i * 73) % 1000);
          clustering.addPoint(x, y);
          clustering.addCap(1e-15f);
        }
        unsigned best_size = 0;
        float best_diameter = 0.0f;
        clustering.run(group_size, max_diameter, 1, best_size, best_diameter);
        return clustering.sinkClusteringSolution();
      };

  // Exercises both parallel cyclic shifts (>64 sinks, group_size=20) and the
  // spatial-grid repair path (>64 clusters with small diameter).
  const auto sol_1t = run_with_threads(1, 320, 20, 120.0f);
  const auto sol_4t = run_with_threads(4, 320, 20, 120.0f);
  ASSERT_FALSE(sol_1t.empty());
  EXPECT_EQ(sol_1t, sol_4t);
}

TEST(Cluster, BalancedTwoClusterFastPath)
{
  utl::Logger logger;
  std::vector<std::pair<float, float>> sinks;
  sinks.reserve(100);
  for (int i = 0; i < 100; ++i) {
    sinks.emplace_back(static_cast<float>((i * 19) % 100),
                       static_cast<float>((i * 43) % 100));
  }
  CKMeans::Clustering engine(sinks, 50.0f, 50.0f, &logger);
  engine.setUseFastTwoCluster(true);
  std::vector<std::pair<float, float>> means = {{25.0f, 50.0f}, {75.0f, 50.0f}};
  engine.iterKmeans(/*iter=*/1,
                    /*n=*/2,
                    /*cap=*/50,
                    /*max=*/5,
                    /*power=*/2,
                    means);
  std::vector<std::vector<unsigned>> clusters;
  engine.getClusters(clusters);
  ASSERT_EQ(clusters.size(), 2u);
  EXPECT_EQ(clusters[0].size(), 50u);
  EXPECT_EQ(clusters[1].size(), 50u);
}

}  // namespace cts
