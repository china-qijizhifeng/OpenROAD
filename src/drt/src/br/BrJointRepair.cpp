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
  std::vector<std::vector<int>> groups(roots.size());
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
  struct Portal
  {
    int id;
    int term;
    std::vector<RShape> shapes;
  };
  struct Residual
  {
    std::vector<Portal> portals;
    NetData seed;
    size_t applied = 0;
    int exhausted = -1;
    int64_t work = 0;
  };
  std::vector<Residual> residuals(roots.size());
  auto explore = [&](size_t index, bool augment) {
    const int root = roots[index];
    auto& group = groups[index];
    auto& residual = residuals[index];
    auto& portals = residual.portals;
    std::vector<std::vector<Piece>> alternatives;
    int root_avoid = -1;
    // Learn only from a failed pin, not the victim's entire wire. The
    // original pin stub plus its landing vertex is one witness that this
    // pin was accessible before the proposed repair.
    const bool cluster = params_.joint_pin_radius > 0;
    auto remember = [&](int id, int term, int round) {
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
    auto learn = [&](int id, int term, int round) {
      const auto count = portals.size();
      remember(id, term, round);
      if (!cluster || portals.size() == count) {
        return;
      }
      // A detour around one pin often consumes the landing of the next
      // pin along that track. Preserve those entries together.
      const Term& pin = nets_[id].terms[term];
      const auto& path = pin.options[pin.chosen];
      const auto [x, y] = graph_.point(path.vertex);
      const auto& layer = layers_[path.z];
      const auto along = params_.joint_pin_radius * layer.pitch;
      const auto cross = layer.pitch;
      const auto area = br::Rect{x, y, x, y}.bloated(
          layer.horizontal ? along : cross, layer.horizontal ? cross : along);
      br::GridWindow window;
      shape_grid_.collect(gridLayer(layer.fr), area, window, false);
      std::vector<int> owners;
      for (const auto& p : window.pieces) {
        if (p.owner >= 0 && br::isRemovable(p.type) && nets_[p.owner].routed
            && p.owner != root) {
          owners.push_back(p.owner);
        }
      }
      std::ranges::sort(owners);
      owners.erase(std::unique(owners.begin(), owners.end()), owners.end());
      for (int other : owners) {
        const auto& terms = nets_[other].terms;
        for (int t = 0; t < static_cast<int>(terms.size()); ++t) {
          const auto& neighbor = terms[t];
          if (neighbor.chosen < 0
              || neighbor.chosen >= static_cast<int>(neighbor.options.size())) {
            continue;
          }
          const auto& choice = neighbor.options[neighbor.chosen];
          const auto [nx, ny] = graph_.point(choice.vertex);
          if (choice.z == path.z && area.contains({nx, ny})) {
            remember(other, t, round);
          }
        }
      }
    };
    bool new_entry = false;
    const int rounds = augment ? params_.joint_augment : params_.joint_repair;
    for (int attempt = 0; attempt < rounds; ++attempt) {
      const int round = augment ? 4 + attempt : attempt;
      // Expanding the last, widest region is useful only if the previous
      // attempt found an additional pin to avoid and no plan has closed.
      if (round == 3 && (!group.empty() || !new_entry)) {
        break;
      }
      const size_t known_entries = portals.size();
      Plan plan{round, {}};
      const int64_t before = w.settled;
      w.effort_start = before;
      w.effort_budget = augment ? 260000 : 420000;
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
        // The original blockers are stale once selected routes have moved.
        // Keep the seed tree except where it crosses a recovered root or a
        // previously inaccessible pin. Other neighbors remain movable.
        std::vector<int> keep;
        const bool local = cluster && round == 1 && !portals.empty();
        const bool reuse = id == root && (local || (augment && attempt == 0))
                           && residual.seed.net != nullptr;
        if (reuse) {
          Route seed;
          seed.net = residual.seed;
          classify(seed);
          for (int b : seed.blocked) {
            if (std::ranges::find(roots, b) != roots.end()) {
              keep.push_back(b);
              const auto& shapes = nets_[b].shapes;
              reserved.insert(reserved.end(), shapes.begin(), shapes.end());
            }
          }
          if (group.empty()) {
            for (size_t k = residual.applied; k < portals.size(); ++k) {
              const auto& portal = portals[k];
              reserved.insert(
                  reserved.end(), portal.shapes.begin(), portal.shapes.end());
            }
          }
          trial = std::move(seed.net);
          if (reserved.empty()) {
            trial.routed = true;
            trial.shapes.clear();
          } else {
            // partialRipupVictim operates on installed metal. Install just
            // for the cut, then remove the surviving pieces after search.
            commitNet(trial);
            if (!params_.partial_ripup
                || !partialRipupVictim(trial, reserved, nullptr, scratch)) {
              ripupNet(trial);
            }
          }
          if (trace) {
            logger_->report(
                "BR_SEED root={} round={} solved={} hits={} fixed={} pins={} "
                "kept={} "
                "direct={}",
                root,
                round,
                int(!group.empty()),
                seed.blocked.size(),
                keep.size(),
                portals.size(),
                trial.shapes.size(),
                int(trial.routed));
          }
        } else if (id != root) {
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
          for (int b : keep) {
            protect(nets_[b]);
          }
          // A failed pin may have been consumed by a *neighbor* in the
          // chain. Protect its landing during backtracking too. A route
          // can use its own pin, and a chosen parent has already moved.
          if ((id == root && (round >= 2 || local))
              || (augment && params_.joint_augment >= 3 && id != root)) {
            for (const auto& portal : portals) {
              if (portal.id == id
                  || std::ranges::any_of(plan.routes, [&](const Route& p) {
                       return p.net.id == portal.id;
                     })) {
                continue;
              }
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
        if (id != root || reuse) {
          uncommitShapes(trial, nullptr);
        }
        if (id != root) {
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
        int avoid = id == root && (round % 2) && !(cluster && round == 1)
                        ? root_avoid
                        : -1;
        // A partial reconnect that consumed the entire group budget is
        // unlikely to improve on replay. Try a new tree first for that net.
        const bool reverse = params_.joint_augment >= 3 && id != root
                             && residual.exhausted == id;
        for (int order = 0; order < (id == root ? 1 : 2); ++order) {
          const int branch = reverse ? 1 - order : order;
          if (remaining <= 0 || w.effort_exceeded
              || w.settled - before >= w.effort_budget) {
            return fail("budget");
          }
          Route option;
          if (order != 0) {
            ++retries;
          }
          if (!generate(id, id == root ? round : branch, avoid, option)) {
            if (branch == 0 && id != root
                && (w.effort_exceeded
                    || w.settled - before >= w.effort_budget)) {
              residual.exhausted = id;
            }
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
          if (id == root && !augment && (params_.joint_augment >= 2 || cluster)
              && group.empty()) {
            residual.seed = option.net;
            residual.applied = (round >= 2 || cluster) ? known_entries : 0;
          }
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
            // The last tree search can consume the entire allowance while
            // still returning a usable path. Give its displaced neighbors a
            // separate, bounded opportunity to close the group.
            if (params_.joint_augment >= 3 && next >= 0) {
              w.effort_budget = std::max<int64_t>(w.effort_budget,
                                                  w.settled - before + 180000);
            }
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
        if (augment || cluster || (round == 0 && portals.empty())) {
          break;
        }
      }
      new_entry = portals.size() > known_entries;
      if (augment && !new_entry
          && (reason == "budget"
              || (attempt > 0 && left_step != kLeftAccess))) {
        break;
      }
    }
    unique_roots += alternatives.size();
    complete_roots += !group.empty();
  };
  for (size_t i = 0; i < roots.size(); ++i) {
    const int64_t before = w.settled;
    explore(i, false);
    residuals[i].work = w.settled - before;
  }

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
  // Among equally large compatible sets prefer the expensive trees. This
  // leaves the cheaper alternatives to adapt to the selected layout.
  auto ordered = groups;
  if (params_.joint_augment >= 3) {
    std::vector<size_t> order;
    for (size_t i = 0; i < roots.size(); ++i) {
      order.push_back(i);
    }
    std::ranges::stable_sort(order, [&](size_t a, size_t b) {
      return residuals[a].work > residuals[b].work;
    });
    for (size_t i = 0; i < order.size(); ++i) {
      ordered[i] = groups[order[i]];
    }
  }
  auto singles = ordered;
  for (auto& choices : singles) {
    std::erase_if(choices, [&](int i) { return plans[i].trial != 0; });
  }
  const auto baseline = br::selectRepairs(singles, conflict, 50000);
  const auto selected = br::selectRepairs(ordered, conflict, 50000);
  if (trace && params_.joint_augment) {
    for (const auto& choices : groups) {
      for (int p : choices) {
        for (int q : selected.best) {
          if (!conflict[p][q]) {
            continue;
          }
          for (const auto& a : plans[p].routes) {
            for (const auto& b : plans[q].routes) {
              if (clash(a, b)) {
                logger_->report(
                    "BR_PAIR plan={} winner={} root={} other={} a={} b={} "
                    "shared={}",
                    p,
                    q,
                    plans[p].routes.front().net.id,
                    plans[q].routes.front().net.id,
                    a.net.id,
                    b.net.id,
                    int(a.net.id == b.net.id));
              }
            }
          }
        }
      }
    }
  }
  auto remove = [&](int p) {
    for (const Route& route : plans[p].routes) {
      NetData& old = nets_[route.net.id];
      if (old.routed) {
        ripupNet(old);
        ++changed;
      }
    }
  };
  auto install = [&](int p, bool augment) {
    const int root = plans[p].routes.front().net.id;
    for (Route& route : plans[p].routes) {
      const int id = route.net.id;
      if (trace && augment) {
        logger_->report(
            "BR_ADD root={} round={} id={}", root, plans[p].trial, id);
      } else if (trace) {
        logger_->report(
            "BR_PICK plan={} round={} id={}", p, plans[p].trial, id);
      }
      auto& net = nets_[id];
      net = std::move(route.net);
      commitNet(net);
      setReservations(net, false);
    }
  };
  for (int p : selected.best) {
    remove(p);
  }
  for (int p : selected.best) {
    install(p, false);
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
  if (params_.joint_augment) {
    const double begin = omp_get_wtime();
    const int64_t before = w.settled;
    const int initial_changes = changed;
    const int initial_attempts = attempts;
    int tried = 0;
    int added = 0;
    // Replay one rejected root at a time against the actual layout. Each
    // new group has to reconnect *every* displaced route, even if it was
    // already rerouted for another root. A failed group changes nothing.
    for (size_t i = 0; i < roots.size(); ++i) {
      if (nets_[roots[i]].routed) {
        continue;
      }
      const auto& group = groups[i];
      if (!group.empty()) {
        residuals[i].seed = plans[group.front()].routes.front().net;
      } else if (params_.joint_augment == 1) {
        continue;
      }
      ++tried;
      const size_t count = plans.size();
      explore(i, true);
      if (plans.size() > count) {
        remove(group.back());
        install(group.back(), true);
        ++added;
      }
    }
    logger_->report(
        "BR_AUGMENT mode={} tried={} added={} changed={} attempts={} "
        "settled={} seconds={:.3f}",
        params_.joint_augment,
        tried,
        added,
        changed - initial_changes,
        attempts - initial_attempts,
        w.settled - before,
        omp_get_wtime() - begin);
  }
  w.effort_budget = 0;
  w.effort_exceeded = false;
  w.defer_history = defer;
  w.max_ripup_level = old_level;
}

}  // namespace drt
