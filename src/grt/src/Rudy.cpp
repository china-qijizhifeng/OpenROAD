// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2024-2025, The OpenROAD Authors

#include "grt/Rudy.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <climits>
#include <cstdint>
#include <optional>
#include <set>
#include <utility>

#include "grt/GRoute.h"
#include "grt/GlobalRouter.h"
#include "odb/PtrSetMap.h"
#include "odb/dbShape.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace grt {

Rudy::Rudy(odb::dbBlock* block, grt::GlobalRouter* grouter)
    : block_(block), grouter_(grouter)
{
  grid_block_ = block_->getDieArea();
  if (grid_block_.area() == 0) {
    return;
  }

  if (!grouter_->isInitialized()) {
    int min_layer, max_layer;
    grouter_->setDbBlock(block);
    grouter_->getMinMaxLayer(min_layer, max_layer);
    // Designs with invalid pin placement can still be evaluated by RUDY.
    grouter_->initFastRoute(min_layer, max_layer, false);
  }

  // The wire width is the harmonic average pitch divided by the number of
  // routing layers.
  double pitch_terms = 0;
  const int min_routing_layer = grouter->getMinRoutingLayer();
  const int max_routing_layer = grouter->getMaxRoutingLayer();
  const auto tech = block_->getTech();
  for (int layer_idx = min_routing_layer; layer_idx <= max_routing_layer;
       ++layer_idx) {
    const auto layer = tech->findRoutingLayer(layer_idx);
    int pitch = layer->getPitch();
    if (pitch == 0) {
      pitch = layer->getWidth() + layer->getSpacing();
    }
    pitch_terms += 1.0 / pitch;
  }

  if (pitch_terms != 0) {
    wire_width_
        = (1 / pitch_terms) * 1.25;  // = harm. mean / num_routing_layers
  }

  int x_grids, y_grids;
  grouter_->getGridSize(x_grids, y_grids);
  tile_size_ = grouter_->getGridTileSize();
  setGridConfig(grid_block_, x_grids, y_grids);
  makeGrid();
}

void Rudy::setGridConfig(odb::Rect block, int tile_cnt_x, int tile_cnt_y)
{
  grid_block_ = block;
  tile_cnt_x_ = tile_cnt_x;
  tile_cnt_y_ = tile_cnt_y;
}

void Rudy::makeGrid()
{
  const int grid_lx = grid_block_.xMin();
  const int grid_ly = grid_block_.yMin();

  odb::Point upper_die_bounds(grid_block_.xMax(), grid_block_.yMax());
  odb::Point upper_grid_bounds(tile_cnt_x_ * tile_size_,
                               tile_cnt_y_ * tile_size_);
  int x_extra = upper_die_bounds.x() - upper_grid_bounds.x();
  int y_extra = upper_die_bounds.y() - upper_grid_bounds.y();

  grid_.resize(tile_cnt_x_);
  int cur_x = grid_lx;
  for (int x = 0; x < grid_.size(); x++) {
    grid_[x].resize(tile_cnt_y_);
    int cur_y = grid_ly;
    for (int y = 0; y < grid_[x].size(); y++) {
      Tile& grid = grid_[x][y];
      int x_ext = x == grid_.size() - 1 ? x_extra : 0;
      int y_ext = y == grid_[x].size() - 1 ? y_extra : 0;
      grid.setRect(
          cur_x, cur_y, cur_x + tile_size_ + x_ext, cur_y + tile_size_ + y_ext);
      cur_y += tile_size_;
    }
    cur_x += tile_size_;
  }
}

void Rudy::getResourceReductions()
{
  CapacityReductionData cap_usage_data;
  grouter_->getCapacityReductionData(cap_usage_data);
  for (int x = 0; x < grid_.size(); x++) {
    for (int y = 0; y < grid_[x].size(); y++) {
      Tile& tile = getEditableTile(x, y);
      const uint8_t tile_cap = cap_usage_data[x][y].capacity;
      const float tile_reduction = cap_usage_data[x][y].reduction;
      if (tile_cap == 0) {
        // No nominal capacity at all, so there is nothing here to route on.
        tile.setBlockage(1.0f);
        continue;
      }
      tile.setBlockage(std::min(tile_reduction / tile_cap, 1.0f));
    }
  }
}

void Rudy::calculateRudy(std::optional<odb::PtrSet<odb::dbNet>*> selection)
{
  // Clear previous computation
  for (auto& grid_column : grid_) {
    for (auto& tile : grid_column) {
      tile.clear();
    }
  }

  getResourceReductions();

  std::vector<odb::dbNet*> nets;
  if (selection.has_value()) {
    nets.reserve(selection.value()->size());
    for (auto net : *selection.value()) {
      if (!net->getSigType().isSupply()) {
        nets.push_back(net);
      }
    }
  } else {
    auto block_nets = block_->getNets();
    nets.reserve(block_nets.size());
    for (auto net : block_nets) {
      if (!net->getSigType().isSupply()) {
        nets.push_back(net);
      }
    }
  }

  const size_t grid_size = static_cast<size_t>(tile_cnt_x_) * tile_cnt_y_;
#ifdef _OPENMP
  const int threads = std::max(1, omp_get_max_threads());
#else
  const int threads = 1;
#endif
  if (threads > 1 && nets.size() >= 256 && grid_size > 0) {
    // Thread-local demand grids merged in deterministic thread order.
    std::vector<std::vector<float>> local_demands(
        threads, std::vector<float>(grid_size, 0.0f));
#pragma omp parallel num_threads(threads)
    {
      const int tid = omp_get_thread_num();
      float* demand_grid = local_demands[tid].data();
#pragma omp for schedule(dynamic, 64)
      for (size_t i = 0; i < nets.size(); ++i) {
        const auto net_rect = nets[i]->getTermBBox();
        visitNetTiles(net_rect, [demand_grid, this](int x, int y, float d) {
          demand_grid[static_cast<size_t>(x) * tile_cnt_y_ + y] += d;
        });
      }
    }
    for (int x = 0; x < tile_cnt_x_; ++x) {
      for (int y = 0; y < tile_cnt_y_; ++y) {
        const size_t idx = static_cast<size_t>(x) * tile_cnt_y_ + y;
        float sum = 0.0f;
        for (int t = 0; t < threads; ++t) {
          sum += local_demands[t][idx];
        }
        if (sum != 0.0f) {
          getEditableTile(x, y).addDemand(sum);
        }
      }
    }
  } else {
    for (auto net : nets) {
      processNet(net);
    }
  }
}

void Rudy::processNet(odb::dbNet* net)
{
  // refer: https://ieeexplore.ieee.org/document/4211973
  if (!net->getSigType().isSupply()) {
    const auto net_rect = net->getTermBBox();
    processIntersectionSignalNet(net_rect);
  }
}

void Rudy::processIntersectionSignalNet(const odb::Rect net_rect)
{
  visitNetTiles(net_rect, [this](int x, int y, float demand) {
    getEditableTile(x, y).addDemand(demand);
  });
}

std::vector<std::pair<odb::dbNet*, float>> Rudy::getNetDemandInTiles(
    const std::vector<bool>& selected) const
{
  std::vector<std::pair<odb::dbNet*, float>> net_demand;
  if (tile_cnt_y_ == 0) {
    return net_demand;
  }

  auto block_nets = block_->getNets();
  std::vector<odb::dbNet*> nets;
  nets.reserve(block_nets.size());
  for (odb::dbNet* net : block_nets) {
    if (!net->getSigType().isSupply()) {
      nets.push_back(net);
    }
  }

  std::vector<float> demands(nets.size(), 0.0f);
#ifdef _OPENMP
  const int threads = std::max(1, omp_get_max_threads());
#else
  const int threads = 1;
#endif
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64) \
    if (threads > 1 && nets.size() >= 256)
  for (size_t i = 0; i < nets.size(); ++i) {
    float demand = 0;
    visitNetTiles(nets[i]->getTermBBox(),
                  [&selected, &demand, this](int x, int y, float tile_demand) {
                    const size_t index
                        = static_cast<size_t>(x) * tile_cnt_y_ + y;
                    if (index < selected.size() && selected[index]) {
                      demand += tile_demand;
                    }
                  });
    demands[i] = demand;
  }
  for (size_t i = 0; i < nets.size(); ++i) {
    if (demands[i] > 0) {
      net_demand.emplace_back(nets[i], demands[i]);
    }
  }
  return net_demand;
}

std::pair<int, int> Rudy::getGridSize() const
{
  if (grid_.empty()) {
    return {0, 0};
  }
  return {grid_.size(), grid_.at(0).size()};
}

void Rudy::Tile::setRect(int lx, int ly, int ux, int uy)
{
  rect_ = odb::Rect(lx, ly, ux, uy);
}

void Rudy::Tile::addDemand(float demand)
{
  demand_ += demand;
}

void Rudy::Tile::setBlockage(float blockage)
{
  blockage_ = blockage;
}

void Rudy::Tile::clear()
{
  demand_ = 0.0;
  blockage_ = 0.0;
}

}  // namespace grt
