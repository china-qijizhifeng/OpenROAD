// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "br/BrDRInternal.h"
#include "br/BrJointSelection.h"
#include "db/obj/frNet.h"
#include "utl/Logger.h"

namespace drt {

using namespace br_detail;

// Generate complete alternatives against the same layout, then choose a
// compatible set. No neighbor is displaced until a whole plan is available.
void BonnRouteDRImpl::repairJointly()
{
  std::vector<int> roots;
  for (const auto& net : nets_) {
    if (!net.skip && !net.routed && net.terms.size() >= 2) {
      roots.push_back(net.id);
    }
  }
  if (incremental_active_ || roots.empty() || roots.size() > 32) {
    return;
  }
  std::ranges::stable_sort(
      roots, [&](int a, int b) { return nets_[a].hpwl < nets_[b].hpwl; });
  const double start = omp_get_wtime();
  const bool trace = logger_->debugCheck(utl::DRT, "bonnroute_joint", 1);
  auto& w = workers_.front();
  const int64_t settled = w.settled;
  const bool defer = w.defer_history;
  const size_t history = w.history_bumps.size();
  const auto old_level = w.max_ripup_level;
  w.defer_history = true;
  w.max_ripup_level = 1;
  // These trunks are about to be dropped. Keep each partial state for
  // resumption but remove the metal from the shared snapshot. Pin access
  // reservations stay in place until the winning plans are committed.
  for (int id : roots) {
    if (nets_[id].partial) {
      uncommitShapes(nets_[id], nullptr);
    }
  }

  struct Piece
  {
    int layer;
    br::PlacedShape shape;
    br::Rect window;
  };
  struct Route
  {
    NetData net;
    std::vector<Piece> pieces;
    std::vector<int> blocked;
  };
  struct Plan
  {
    int trial;
    std::vector<Route> routes;
  };
  // Project cuts just like changeShape. Use the same pairwise geometry
  // rules between candidates and against existing removable metal.
  auto classify = [&](Route& route) {
    auto& net = route.net;
    shapesOf(net, net.shapes);
    for (const auto& s : net.shapes) {
      auto project = [&](const RShape& shape, int layer) {
        const auto r = brRect(shape.rect);
        const auto reach = shape_classes_.reach(layer);
        route.pieces.push_back({layer,
                                {r, shapeClass(shape, layer), 3},
                                r.bloated(reach + 1, reach + 1)});
      };
      const int g = gridLayer(s.layer);
      if (g >= 0) {
        project(s, g);
        const int above = projectionLayer(g);
        if (above >= 0) {
          RShape upper = s;
          upper.role = br::ShapeRole::kCutProjection;
          project(upper, above);
        }
      }
    }
    br::GridWindow window;
    bool legal = true;
    for (const auto& piece : route.pieces) {
      shape_grid_.collect(piece.layer, piece.window, window, false);
      for (const auto& p : window.pieces) {
        // Fixed pin/via exceptions are handled during pin access.
        if (p.owner == net.id
            || (p.type != br::ShapeType::kReservation
                && !br::isRemovable(p.type))) {
          continue;
        }
        if (br::shapesViolate(shape_classes_,
                              piece.shape,
                              {p.rect, p.cls, p.line_end_ends})) {
          if (p.owner < 0 || p.type == br::ShapeType::kReservation
              || shape_grid_.netRipupLevel(p.owner) > w.max_ripup_level
              || !nets_[p.owner].routed || nets_[p.owner].skip
              || nets_[p.owner].input_present
              || nets_[p.owner].ripups >= params_.max_ripups + 4) {
            legal = false;
          } else {
            route.blocked.push_back(p.owner);
          }
        }
      }
    }
    auto& hits = route.blocked;
    std::ranges::sort(hits);
    hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
    return legal;
  };
  auto clash = [&](const Route& a, const Route& b) {
    if (a.net.id == b.net.id) {
      return true;
    }
    for (const auto& p : a.pieces) {
      for (const auto& q : b.pieces) {
        if (p.layer == q.layer && p.window.overlaps(q.shape.rect)
            && br::shapesViolate(shape_classes_, p.shape, q.shape)) {
          return true;
        }
      }
    }
    return false;
  };

  std::vector<Plan> plans;
  std::vector<std::vector<int>> groups;
  int attempts = 0;
  int changed = 0;
  int paths = 0;
  int branches = 0;
  int unique_roots = 0;
  int complete_roots = 0;
  int retries = 0;
  int p0 = 0;
  int p0_no_conflicts = 0;
  int truncated = 0;
  RipupState scratch;
  for (int root : roots) {
    auto& group = groups.emplace_back();
    std::vector<std::vector<Piece>> alternatives;
    int root_avoid = -1;
    // Learn only from a failed pin, not the victim's entire wire. The
    // original pin stub plus its landing vertex is one witness that this
    // pin was accessible before the proposed repair.
    struct Portal
    {
      int id;
      int term;
      std::vector<RShape> shapes;
    };
    std::vector<Portal> portals;
    auto learn = [&](int id, int term, int round) {
      const auto& original = nets_[id];
      if (id == root || term < 0
          || term >= static_cast<int>(original.terms.size())
          || std::ranges::any_of(
              portals,
              [&](const Portal& p) { return p.id == id && p.term == term; })) {
        return;
      }
      const auto& pin = original.terms[term];
      if (pin.chosen < 0
          || pin.chosen >= static_cast<int>(pin.options.size())) {
        return;
      }
      const auto& path = pin.options[pin.chosen];
      Portal portal{id, term, {}};
      accessShapes(path, portal.shapes);
      auto [x, y] = graph_.point(path.vertex);
      const odb::Point point(x, y);
      portal.shapes.push_back(wireShape(
          {layers_[path.z].fr, point, point, false, original.wire_type}));
      if (trace) {
        logger_->report(
            "BR_PORTAL root={} round={} id={} term={} options={} shapes={} "
            "z={} x={} y={}",
            root,
            round,
            id,
            term,
            pin.options.size(),
            portal.shapes.size(),
            path.z,
            x,
            y);
      }
      portals.push_back(std::move(portal));
    };
    bool new_entry = false;
    for (int round = 0; round < params_.joint_repair; ++round) {
      // Expanding the last, widest region is useful only if the previous
      // attempt found an additional pin to avoid and no plan has closed.
      if (round == 3 && (!group.empty() || !new_entry)) {
        break;
      }
      const size_t known_entries = portals.size();
      Plan plan{round, {}};
      const int64_t before = w.settled;
      w.effort_start = before;
      w.effort_budget = 420000;
      w.effort_exceeded = false;
      int remaining = 16;
      int peak = 0;
      int root_hits = -1;
      int first = -1;
      int dead = -1;
      int depth = -1;
      int left_step = -1;
      std::string reason = "none";
      // Replan only one member in a private copy. The selected parent
      // columns are temporary hard constraints, not committed routes.
      auto generate = [&](int id, int variant, int avoid, Route& next) {
        --remaining;
        ++attempts;
        auto& trial = next.net;
        const auto& original = nets_[id];
        trial = original;
        std::vector<RShape> reserved;
        for (const auto& prev : plan.routes) {
          reserved.insert(
              reserved.end(), prev.net.shapes.begin(), prev.net.shapes.end());
        }
        if (id != root) {
          if (variant != 0 || !params_.partial_ripup
              || !partialRipupVictim(trial, reserved, nullptr, scratch)) {
            ripupNet(trial);
          }
        } else if (variant != 0) {
          trial.partial = false;
          trial.partial_state = {};
        }
        auto constraints = [&](bool add) {
          br::FastGridBuilder::PendingRemovals pending;
          auto protect = [&](const NetData& net) {
            for (const auto& s : net.shapes) {
              changeShape(s,
                          br::ShapeType::kReservation,
                          net.id,
                          add,
                          nullptr,
                          &pending);
            }
          };
          for (const auto& prev : plan.routes) {
            protect(prev.net);
          }
          if (avoid >= 0) {
            protect(nets_[avoid]);
          }
          if (id == root && round >= 2) {
            for (const auto& portal : portals) {
              for (const auto& s : portal.shapes) {
                changeShape(s,
                            br::ShapeType::kReservation,
                            portal.id,
                            add,
                            nullptr,
                            &pending);
              }
            }
          }
          if (!add) {
            fast_builder_.flush(pending);
          }
        };
        constraints(true);
        const size_t seed
            = variant && !trial.partial && !trial.terms.empty()
                  ? (variant * trial.terms.size() / 4 + 1) % trial.terms.size()
                  : 0;
        if (seed != 0) {
          std::swap(trial.terms[0], trial.terms[seed]);
        }
        bool ok = trial.routed;
        if (!ok && id != root && variant == 0) {
          ok = connect(trial, false, w, 2);
        }
        if (!ok && !w.effort_exceeded) {
          ok = connect(trial, true, w, 2 + variant);
        }
        if (seed != 0) {
          std::swap(trial.terms[0], trial.terms[seed]);
          if (trial.left_term == 0) {
            trial.left_term = seed;
          } else if (trial.left_term == static_cast<int>(seed)) {
            trial.left_term = 0;
          }
        }
        w.history_bumps.resize(history);
        constraints(false);
        if (id != root) {
          uncommitShapes(trial, nullptr);
          for (const auto& s : original.shapes) {
            changeShape(s, routedType(s.role), id, true, nullptr);
          }
        }
        trial.partial = false;
        trial.partial_state = {};
        trial.routed = false;
        trial.failed = false;
        trial.left_guard = kGuardNone;
        if (!ok) {
          return false;
        }
        ++paths;
        return true;
      };
      auto covered = [&](int id) {
        return std::ranges::any_of(
            plan.routes, [&](const Route& r) { return r.net.id == id; });
      };
      auto solve = [&](auto&& self, int id) -> bool {
        const int level = plan.routes.size();
        peak = std::max(peak, level);
        auto fail = [&](const char* why, int step = -1) {
          if (level >= depth) {
            reason = why;
            dead = id;
            depth = level;
            left_step = step;
          }
          return false;
        };
        if (level >= 8) {
          return fail("group");
        }
        int avoid = id == root && (round % 2) ? root_avoid : -1;
        for (int branch = 0; branch < (id == root ? 1 : 2); ++branch) {
          if (remaining <= 0 || w.effort_exceeded
              || w.settled - before >= w.effort_budget) {
            return fail("budget");
          }
          Route option;
          if (branch != 0) {
            ++retries;
          }
          if (!generate(id, id == root ? round : branch, avoid, option)) {
            if (option.net.left_step == kLeftAccess) {
              learn(id, option.net.left_term, round);
            }
            fail("search", option.net.left_step);
            avoid = -1;
            continue;
          }
          const bool allowed = classify(option);
          if (id == root) {
            root_hits = option.blocked.size();
            ++p0;
            p0_no_conflicts += root_hits == 0 && allowed;
            auto same = [&](const std::vector<Piece>& pieces) {
              return std::ranges::equal(
                  pieces, option.pieces, [](const Piece& a, const Piece& b) {
                    return a.layer == b.layer && a.shape.rect == b.shape.rect
                           && a.shape.cls == b.shape.cls;
                  });
            };
            if (std::ranges::any_of(alternatives, same)) {
              return fail("duplicate");
            }
            alternatives.push_back(option.pieces);
          }
          if (!allowed) {
            fail("protected");
            avoid = -1;
            continue;
          }
          if (std::ranges::any_of(plan.routes, [&](const Route& p) {
                return clash(p, option);
              })) {
            fail("geometry");
            avoid = -1;
            continue;
          }
          ++branches;
          plan.routes.push_back(std::move(option));
          int next = -1;
          std::vector<int> needed;
          for (const auto& prior : plan.routes) {
            for (int other : prior.blocked) {
              if (!covered(other)
                  && std::ranges::find(needed, other) == needed.end()) {
                needed.push_back(other);
                if (next < 0
                    || nets_[other].terms.size() > nets_[next].terms.size()) {
                  next = other;
                }
              }
            }
          }
          if (id == root) {
            first = root_avoid = next;
          }
          if (trace) {
            std::string blockers;
            for (int b : plan.routes.back().blocked) {
              blockers += std::to_string(b) + ",";
            }
            logger_->report(
                "BR_COLUMN root={} round={} level={} id={} branch={} avoid={} "
                "blocks={} next={}",
                root,
                round,
                level,
                id,
                branch,
                avoid,
                blockers,
                next);
          }
          if (next < 0) {
            return true;
          }
          if (needed.size() + plan.routes.size() > 8) {
            fail("group");
          } else if (self(self, next)) {
            return true;
          }
          plan.routes.pop_back();
          avoid = next;
        }
        return false;
      };
      const bool ok = solve(solve, root);
      const int64_t work = w.settled - before;
      truncated += !ok
                   && (w.effort_exceeded || work >= w.effort_budget
                       || remaining <= 0);
      if (trace) {
        logger_->report(
            "BR_TRIAL root={} name={} round={} hits={} first={} depth={} "
            "calls={} solved={} size={} reason={} dead={} level={} step={} "
            "settled={}",
            root,
            nets_[root].net->getName(),
            round,
            root_hits,
            first,
            peak,
            16 - remaining,
            int(ok),
            plan.routes.size(),
            ok ? "done" : reason,
            dead,
            depth,
            left_step,
            work);
      }
      if (ok) {
        group.push_back(plans.size());
        plans.push_back(std::move(plan));
        // A successful initial connection without a learned obstruction
        // needs no speculative retry from another pin.
        if (round == 0 && portals.empty()) {
          break;
        }
      }
      new_entry = portals.size() > known_entries;
    }
    unique_roots += alternatives.size();
    complete_roots += !group.empty();
  }
  w.effort_budget = 0;
  w.effort_exceeded = false;
  w.defer_history = defer;
  w.max_ripup_level = old_level;

  int shared = 0;
  int geometry = 0;
  std::vector<std::vector<char>> conflict(plans.size(),
                                          std::vector<char>(plans.size()));
  for (size_t i = 0; i < plans.size(); ++i) {
    for (size_t j = 0; j < i; ++j) {
      if (plans[i].routes.front().net.id == plans[j].routes.front().net.id) {
        continue;
      }
      bool duplicate = false;
      bool overlap = false;
      for (const auto& a : plans[i].routes) {
        for (const auto& b : plans[j].routes) {
          if (a.net.id == b.net.id) {
            duplicate = true;
          } else if (!overlap && clash(a, b)) {
            overlap = true;
          }
        }
      }
      conflict[i][j] = conflict[j][i] = duplicate || overlap;
      shared += duplicate;
      geometry += !duplicate && overlap;
      if (trace && (duplicate || overlap)) {
        logger_->report("BR_EDGE a={} b={} shared={} geometry={}",
                        i,
                        j,
                        int(duplicate),
                        int(overlap));
      }
    }
  }
  auto singles = groups;
  for (auto& choices : singles) {
    std::erase_if(choices, [&](int i) { return plans[i].trial != 0; });
  }
  const auto baseline = br::selectRepairs(singles, conflict, 50000);
  const auto selected = br::selectRepairs(groups, conflict, 50000);
  for (int p : selected.best) {
    for (const Route& route : plans[p].routes) {
      NetData& old = nets_[route.net.id];
      if (old.routed) {
        ripupNet(old);
        ++changed;
      }
    }
  }
  for (int p : selected.best) {
    for (Route& route : plans[p].routes) {
      const int id = route.net.id;
      if (trace) {
        logger_->report(
            "BR_PICK plan={} round={} id={}", p, plans[p].trial, id);
      }
      auto& net = nets_[id];
      net = std::move(route.net);
      commitNet(net);
      setReservations(net, false);
    }
  }
  logger_->report(
      "BR_JOINT roots={} width={} attempts={} paths={} branches={} retries={} "
      "root_paths={} direct={} unique={} plans={} feasible={} truncated={} "
      "shared={} geometry={} first_greedy={} first_best={} greedy={} "
      "selected={} changed={} nodes={} limit={} settled={} seconds={:.3f}",
      roots.size(),
      params_.joint_repair,
      attempts,
      paths,
      branches,
      retries,
      p0,
      p0_no_conflicts,
      unique_roots,
      plans.size(),
      complete_roots,
      truncated,
      shared,
      geometry,
      baseline.greedy.size(),
      baseline.best.size(),
      selected.greedy.size(),
      selected.best.size(),
      changed,
      selected.nodes,
      int(selected.truncated),
      w.settled - settled,
      omp_get_wtime() - start);
}

}  // namespace drt
