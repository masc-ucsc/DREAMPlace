// BSD-3-Clause. See LICENSE.
// Options::interact: neutral until it pins, pins hold cells and macros, releases free them.
#include <cmath>
#include <iostream>
#include <source_location>
#include <stdexcept>

#include "dreamplace/native/placement.hpp"
using namespace DreamPlace::native;
void check(bool ok, std::source_location where = std::source_location::current()) {
  if (!ok) {
    throw std::runtime_error("interact assertion failed at line " + std::to_string(where.line()));
  }
}
Design fixture() {
  Design d;
  d.layout = {0, 0, 80, 40, 1, 1};
  d.num_movable = 4;  // three cells and one movable macro, then two terminals
  d.node_x = {10, 20, 30, 40, 0, 80};
  d.node_y = {10, 20, 10, 20, 20, 20};
  d.node_size_x = {2, 2, 2, 8, 0, 0};
  d.node_size_y = {1, 1, 1, 6, 0, 0};
  d.node_macro = {0, 0, 0, 1, 0, 0};
  d.pin2node = {4, 0, 0, 1, 1, 2, 2, 3, 3, 5};
  d.pin_offset_x.assign(10, 0);
  d.pin_offset_y.assign(10, 0);
  d.flat_net2pin = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
  d.flat_net2pin_start = {0, 2, 4, 6, 8, 10};
  d.build_maps();
  return d;
}
Options base() {
  Options o;
  o.max_iterations = 40;
  o.schedule_iterations = 40;
  o.legalize = o.detailed_place = false;
  o.bins_x = o.bins_y = 8;
  o.stop_overflow = 0;
  return o;
}
int main() {
  try {
    auto plain = fixture();
    place(plain, base());
    // Holding a cell at the position it already occupies changes the live
    // optimizer (including momentum and the hold mask), not its visible pose.
    // This must also survive the callback that exposes unpadded coordinates.
    auto last_frame = [](bool hold, bool observe) {
      auto d = fixture();
      d.node_halo_x = d.node_halo_y = {0, 0, 0, 1, 0, 0};
      auto opts = base();
      opts.interact_interval = opts.max_iterations;
      opts.interact_optimizer_identity = observe;
      std::uint64_t id = 0;
      std::vector<double> pose;
      opts.interact = [&](const InteractView &v) {
        InteractUpdate update;
        if (v.iteration == opts.max_iterations) {
          if (v.finishing) {
            pose.assign(v.x, v.x + v.count);
            pose.insert(pose.end(), v.y, v.y + v.count);
            id = v.optimizer_identity;
          } else if (hold) {
            update.pins.push_back({0, v.x[0], v.y[0], 0});
          }
        }
        return update;
      };
      place(d, opts);
      check(!pose.empty());
      return std::pair{pose, id};
    };
    const auto live = last_frame(false, true);
    const auto held_frame = last_frame(true, true);
    check(live.first == held_frame.first && live.second && held_frame.second &&
          live.second != held_frame.second);
    check(last_frame(false, true) == live);
    check(last_frame(false, false) == std::pair{live.first, std::uint64_t{0}});
    // GP pins survive row packing and detailed placement. A host can change
    // the active set at the final gate; it sees its original node numbering
    // and physical origins even on a halo-padded solve.
    for (bool release : {false, true}) {
      auto d = fixture();
      d.node_halo_x = d.node_halo_y = {0, 0, 0, 1, 0, 0};
      auto opts = base();
      opts.legalize = opts.detailed_place = opts.macro_snap = true;
      opts.interact_interval = 1;
      opts.interact = [](const InteractView &v) {
        InteractUpdate u;
        if (v.first)
          u.pins = {{0, 12, 14, 0}, {3, 50, 12, 0}};
        return u;
      };
      opts.before_legalize = [&](Design &physical) {
        check(physical.legalization_fixed(0) && physical.legalization_fixed(3));
        check(physical.node_x[0] == 12 && physical.node_y[0] == 14);
        check(physical.node_x[3] == 50 && physical.node_y[3] == 12);
        // Put another cell on the pinned cell. Switch which one owns this
        // anchor on release; in both cases the other must move to a free site.
        physical.node_x[1] = 12;
        physical.node_y[1] = 14;
        if (release) {
          physical.node_legalize_fixed[0] = 0;
          physical.node_legalize_fixed[1] = 1;
        }
      };
      int refinements = 0;
      opts.after_macro_legalize = [&](Design &physical) {
        ++refinements;
        check(physical.num_movable == 4 && physical.node_size_x[3] == 8 &&
              physical.node_x[3] == 50 && physical.node_y[3] == 12);
        check(physical.legalization_fixed(release ? 1 : 0));
      };
      place(d, opts);
      int held = release ? 1 : 0, free = 1 - held;
      check(refinements == 1 && is_legal(d) && d.node_legalize_fixed.empty());
      check(d.node_x[3] == 50 && d.node_y[3] == 12);
      check(d.node_x[held] == 12 && d.node_y[held] == 14);
      check(d.node_x[free] != 12 || d.node_y[free] != 14);
    }
    // At a zero-iteration gate the host can pin every movable, including
    // fractional macro locations. There is no free row or detail work.
    {
      auto d = fixture();
      d.node_x[3] = 40.5;
      auto opts = base();
      opts.max_iterations = 0;
      opts.legalize = opts.detailed_place = true;
      opts.before_legalize = [](Design &physical) {
        physical.node_legalize_fixed.assign(physical.node_x.size(), 1);
      };
      opts.after_macro_legalize = [](Design &physical) {
        check(physical.legalization_fixed(3) && physical.node_x[3] == 40.5);
      };
      const auto initial = d;
      place(d, opts);
      check(d.node_x == initial.node_x && d.node_y == initial.node_y &&
            d.node_legalize_fixed.empty() && is_legal(d));
      opts.after_macro_legalize = [](Design &physical) { ++physical.node_x[3]; };
      bool refused = false;
      try {
        place(d, opts);
      } catch (const std::runtime_error &e) {
        refused = std::string(e.what()).find("fixed legalization obstacle") != std::string::npos;
      }
      check(refused && d.node_x == initial.node_x);
    }
    // Installed but idle: identical to no hook at all.
    auto idle = fixture();
    auto o = base();
    int calls = 0, last = 0, finishes = 0;
    o.interact_interval = 5;
    o.interact = [&](const InteractView &v) {
      if (v.first) {
        check(v.iteration == 1);
      } else if (v.finishing) {
        check(v.iteration == 40);
        ++finishes;
      } else {
        ++calls;
        last = v.iteration;
      }
      check(v.count == 6 && v.design && v.x && v.y);
      return InteractUpdate{};
    };
    place(idle, o);
    check(calls == 8 && last == 40 && finishes == 1);
    for (int i = 0; i < 6; ++i) {
      check(idle.node_x[i] == plain.node_x[i] && idle.node_y[i] == plain.node_y[i]);
    }
    // Pin a cell and the movable macro at iteration 10; both stay put until released.
    auto held = fixture();
    o = base();
    o.interact_interval = 10;
    o.interact = [&](const InteractView &v) {
      InteractUpdate u;
      if (v.iteration == 10) {
        u.pins = {{0, 12, 14, 0}, {3, 50, 12, 0}};
      } else if (v.iteration == 20 || v.iteration == 30) {
        check(v.x[0] == 12 && v.y[0] == 14 && v.x[3] == 50 && v.y[3] == 12);
        if (v.iteration == 30) {
          u.releases = {0};
        }
      }
      return u;
    };
    place(held, o);
    check(held.node_x[3] == 50 && held.node_y[3] == 12);  // macro stayed pinned to the end
    check(held.node_x[0] != 12 || held.node_y[0] != 14);  // the released cell moved again
    check(std::abs(held.node_x[1] - plain.node_x[1]) + std::abs(held.node_y[1] - plain.node_y[1]) > 0);  // others reacted
    // A one-shot move at the last callback updates the returned pose. When
    // followed by more GP it is free to move away without a release.
    for (bool extend : {false, true}) {
      auto moved = fixture();
      o = base();
      o.interact_interval = 10;
      bool applied = false;
      o.interact = [&](const InteractView &view) {
        InteractUpdate update;
        if (view.finishing && !applied) {
          applied = true;
          update.moves = {{0, 12, 14, 0}};
          update.extend = extend ? 10 : 0;
        }
        return update;
      };
      place(moved, o);
      check(applied &&
            ((moved.node_x[0] == 12 && moved.node_y[0] == 14) != extend));
    }
    // The host extends a solve that is about to stop; the stop rules wait for the extra steps.
    auto more = fixture();
    o = base();
    o.interact_interval = 10;
    int finishing = 0;
    o.interact = [&](const InteractView &v) {
      InteractUpdate u;
      if (v.finishing) {
        ++finishing;
        check(v.iteration == 40 || v.iteration == 55);
        u.extend = finishing == 1 ? 15 : 0;  // once
      }
      return u;
    };
    const auto result = place(more, o);
    check(finishing == 2 && result.iterations == 55);
    // Centroid targets: dragging a group's target pulls its members; release restores the moving centroids.
    {
      Design d;
      d.layout = {0, 0, 1000, 1000, 1, 1};
      d.num_movable = 8;
      d.node_x = {100, 160, 220, 600, 660, 720, 300, 900, 950};
      d.node_y = {200, 230, 260, 500, 530, 560, 400, 100, 950};
      d.node_size_x = d.node_size_y = {30, 30, 30, 30, 30, 30, 1, 1, 1};
      d.node_macro = {1, 1, 1, 1, 1, 1, 0, 0, 0};
      d.centroid_node_area = {900, 900, 900, 900, 900, 900, 1, 1, 1};
      d.node_centroid_color = {0, 1, 2, 0, 3, 4, 0, 0, -1};
      d.centroid_color_names = {"shared", "a1", "a2", "b1", "b2"};
      d.pin2node = {0, 1, 2, 3, 4, 5, 6, 7, 8};
      d.pin_offset_x.assign(9, 1);
      d.pin_offset_y.assign(9, 1);
      d.flat_net2pin = {0, 1, 2, 3, 4, 5, 6, 7, 8};
      d.flat_net2pin_start = {0, 4, 9};
      d.build_maps();
      const std::vector<std::string> paths = {"top.a.m0", "top.a.m1", "top.a.m2", "top.b.m0", "top.b.m1",
                                              "top.b.m2", "top.a.logic", "outside.logic", "fixed"};
      const std::vector<std::string> masters = {"ram", "ram", "ram", "ram", "ram", "ram", "and", "and", "and"};
      d.centroid_groups = detail::centroid_candidates(d, paths, masters, 2000, 2);
      d.validate();
      Options oc;
      oc.max_iterations = 120;
      oc.bins_x = oc.bins_y = 8;
      oc.add_fillers = oc.legalize = oc.detailed_place = false;
      oc.centroid_weight = .25;
      oc.centroid_ramp = 20;
      oc.target_density = 1;
      auto undragged = d, dragged = d;
      place(undragged, oc);
      const auto before = detail::centroid_summary(undragged);
      check(before.size() == 2);
      oc.interact_interval = 10;
      oc.interact_centroids = true;
      int seen = 0;
      oc.interact = [&](const InteractView &v) {
        InteractUpdate u;
        if (v.centroids) {
          check(v.centroids->size() == 2);
          ++seen;
        }
        if (v.iteration == 20) {
          u.centroid_targets = {{0, 100, 900}};  // drag group 0 to the top-left corner
        }
        return u;
      };
      place(dragged, oc);
      const auto after = detail::centroid_summary(dragged);
      check(seen > 5);
      check(dragged.centroid_targets.empty());  // the caller's design is not rewritten
      const double d_plain = std::hypot(before[0].x - 100, before[0].y - 900);
      const double d_drag = std::hypot(after[0].x - 100, after[0].y - 900);
      std::cout << "centroid 0 distance to target: plain " << d_plain << " dragged " << d_drag << "\n";
      check(d_drag < d_plain - 10);  // the group's members follow its dragged target
    }
    // A fixed macro the host moves mid-solve: the cells keep their positions at
    // that step and the following steps push them out of the new obstacle.
    for (double halo : {0., 1.}) {
      const int cells = 48, macro = cells, terminal = cells + 1;
      const auto build = [&](double mx = 60, double my = 24) {
        Design d;
        d.layout = {0, 0, 80, 40, 1, 1};
        d.num_movable = cells;
        for (int i = 0; i < cells; ++i) { // a block of cells on the left
          d.node_x.push_back(12 + 2 * (i % 8));
          d.node_y.push_back(12 + 2 * (i / 8));
          d.node_size_x.push_back(2);
          d.node_size_y.push_back(1);
          d.node_macro.push_back(0);
        }
        d.node_x.insert(d.node_x.end(),
                        {mx, 0}); // the fixed macro and a terminal
        d.node_y.insert(d.node_y.end(), {my, 20});
        d.node_size_x.insert(d.node_size_x.end(), {12, 0});
        d.node_size_y.insert(d.node_size_y.end(), {10, 0});
        d.node_macro.insert(d.node_macro.end(), {1, 0});
        d.flat_net2pin_start = {0};
        const auto net = [&](int a, int b) {
          for (int node : {a, b}) {
            d.flat_net2pin.push_back(int(d.pin2node.size()));
            d.pin2node.push_back(node);
          }
          d.flat_net2pin_start.push_back(int(d.flat_net2pin.size()));
        };
        for (int i = 0; i + 1 < cells; ++i) {
          net(i, i + 1);
        }
        net(0, terminal);
        net(cells - 1, macro);
        d.pin_offset_x.assign(d.pin2node.size(), 0);
        d.pin_offset_y.assign(d.pin2node.size(), 0);
        if (halo > 0) {
          d.node_halo_x.assign(d.node_x.size(), 0);
          d.node_halo_y.assign(d.node_x.size(), 0);
          d.node_halo_x[macro] = d.node_halo_y[macro] = halo;
        }
        d.build_maps();
        return d;
      };
      Options om;
      om.max_iterations = om.schedule_iterations = 300;
      om.legalize = om.detailed_place = false;
      om.bins_x = om.bins_y = 16;
      om.stop_overflow = 0;
      om.interact_interval = 1;
      const double tx = 14, ty = 12; // on top of the cells
      const auto covered = [&](const double *x, const double *y) {
        double area = 0;
        for (int i = 0; i < cells; ++i) {
          area +=
              std::max(0., std::min(tx + 12, x[i] + 2) - std::max(tx, x[i])) *
              std::max(0., std::min(ty + 10, y[i] + 1) - std::max(ty, y[i]));
        }
        return area;
      };
      auto reference = build();
      om.interact = [](const InteractView &) { return InteractUpdate{}; };
      place(reference, om);
      // A move to the pose the macro already has changes nothing.
      auto same = build();
      om.interact = [&](const InteractView &v) {
        InteractUpdate u;
        if (v.iteration == 30) {
          u.fixed_moves = {{macro, 60, 24, 0}};
        }
        return u;
      };
      place(same, om);
      check(same.node_x == reference.node_x && same.node_y == reference.node_y);
      // ... also at the core corner, where its halo hangs over the edge.
      auto corner_reference = build(68, 30), corner = build(68, 30);
      om.interact = [](const InteractView &) { return InteractUpdate{}; };
      place(corner_reference, om);
      om.interact = [&](const InteractView &v) {
        InteractUpdate u;
        if (v.iteration == 30) {
          u.fixed_moves = {{macro, 68, 30, 0}};
        }
        return u;
      };
      place(corner, om);
      check(corner.node_x == corner_reference.node_x &&
            corner.node_y == corner_reference.node_y);
      auto d = build();
      std::vector<double> at_move;
      double covered_at_move = 0, step = 0;
      om.interact = [&](const InteractView &v) {
        InteractUpdate u;
        if (v.iteration == 30 && !v.finishing) {
          at_move.assign(v.x, v.x + cells);
          at_move.insert(at_move.end(), v.y, v.y + cells);
          covered_at_move = covered(v.x, v.y);
          check(v.design->node_x[macro] == 60 && v.design->node_y[macro] == 24);
          u.fixed_moves = {{macro, tx, ty, 0}};
        } else if (v.iteration == 31 && !v.finishing) {
          // The host sees the body where it put it; the cells did one ordinary
          // step from where they were.
          check(v.design->node_x[macro] == tx && v.design->node_y[macro] == ty);
          for (int i = 0; i < cells; ++i) {
            step = std::max(step, std::hypot(v.x[i] - at_move[i],
                                             v.y[i] - at_move[cells + i]));
          }
        }
        return u;
      };
      place(d, om);
      const double covered_end = covered(d.node_x.data(), d.node_y.data());
      std::cout << "fixed macro move (halo " << halo << "): covered "
                << covered_at_move << " -> " << covered_end << ", first step "
                << step << "\n";
      check(d.node_x[macro] == tx && d.node_y[macro] == ty);
      check(!at_move.empty() && covered_at_move > 20 &&
            covered_end < covered_at_move / 4 && step < 8);
      // Only a fixed hard macro can be moved this way.
      for (int node : {0, terminal}) {
        auto bad = build();
        om.interact = [&](const InteractView &v) {
          InteractUpdate u;
          if (v.first) {
            u.fixed_moves = {{node, 30, 20, 0}};
          }
          return u;
        };
        const auto before = bad;
        bool refused = false;
        try {
          place(bad, om);
        } catch (const std::invalid_argument &) {
          refused = true;
        }
        // Refused before anything of the host's design was written.
        check(refused && bad.node_x == before.node_x &&
              bad.node_y == before.node_y);
      }
    }
    // A fenced movable macro (node_boxes) held outside its box is clamped to the box; the same hold with a box
    // update in the same InteractUpdate (the user re-homed it) lands where it was put, also with a halo.
    for (const double h : {0., 1.}) {
      const auto fenced_hold = [&](bool rehome) {
        auto d = fixture();
        d.node_halo_x = d.node_halo_y = {0, 0, 0, h, 0, 0};
        d.node_boxes.assign(d.node_x.size(), {0, 0, 80, 40});
        d.node_boxes[3] = {30, 10, 40, 30};  // the macro's chunk
        auto opts = base();
        opts.interact_interval = 1;
        opts.interact = [&](const InteractView &v) {
          InteractUpdate u;
          if (v.iteration == 10 && !v.finishing) {
            if (rehome) {
              u.boxes = {{3, {50, 10, 70, 30}}};
            }
            u.pins = {{3, 60, 20, 0}};
          }
          return u;
        };
        place(d, opts);
        return std::pair{d.node_x[3], d.node_y[3]};
      };
      const auto [cx, cy] = fenced_hold(false);
      check(cx <= 40 + 1e-9 && cy >= 10 - 1e-9 && cy <= 30 + 1e-9);
      const auto [rx, ry] = fenced_hold(true);
      check(std::abs(rx - 60) < 1e-9 && std::abs(ry - 20) < 1e-9);
    }
    std::cout << "interact smoke ok\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
