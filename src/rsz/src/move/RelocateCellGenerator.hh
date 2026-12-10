// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <memory>
#include <vector>

#include "MoveGenerator.hh"

namespace rsz {

class RelocateCellGenerator : public MoveGenerator
{
 public:
  explicit RelocateCellGenerator(const GeneratorContext& context);

  MoveType type() const override { return MoveType::kRelocateCell; }
  std::vector<std::unique_ptr<MoveCandidate>> generate(
      const Target& target) override;
};

}  // namespace rsz
