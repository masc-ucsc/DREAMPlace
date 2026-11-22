// BSD-3-Clause. See LICENSE. Checks remain active under -c opt.
#include "dreamplace/native/placement.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace DreamPlace::native;
void check(bool value, const char *message) {
  if (!value)
    throw std::runtime_error(message);
}
void near(double a, double b, double tolerance, const char *message) {
  check(std::abs(a - b) <= tolerance, message);
}
template <class F> void rejects(F f) {
  bool caught = false;
  try {
    f();
  } catch (const std::invalid_argument &) {
    caught = true;
  }
  check(caught, "invalid cohesion accepted");
}
Design fixture() {
  Design d;
  d.layout = {0, 0, 1000, 1000, 1, 1};
  d.num_movable = 2;
  d.node_x = {100, 800, 700};
  d.node_y = {200, 700, 800};
  d.node_size_x = {4, 8, 5};
  d.node_size_y = {2, 3, 4};
  d.cohesion_groups = {{{0, 1}, 2, {}}, {{2}, 1, {}}};
  d.build_maps();
  d.validate();
  return d;
}
int main() {
  try {
    auto d = fixture();
    const double lambda = .3;
    auto grad = detail::cohesion(d, lambda);
    near(grad.x[0] + grad.x[1], 0, 1e-10, "cohesion translates group");
    near(grad.y[0] + grad.y[1], 0, 1e-10, "cohesion translates group");
    near(grad.x[2], 0, 0, "singleton force");
    for (int axis = 0; axis < 2; ++axis)
      for (int i = 0; i < 2; ++i) {
        auto hi = d, lo = d;
        auto &hp = axis ? hi.node_y : hi.node_x;
        auto &lp = axis ? lo.node_y : lo.node_x;
        const double eps = 1e-3;
        hp[i] += eps;
        lp[i] -= eps;
        double fd = (detail::cohesion(hi, lambda).value -
                     detail::cohesion(lo, lambda).value) /
                    (2 * eps);
        near(fd, axis ? grad.y[i] : grad.x[i], 1e-5,
             "centroid derivative disagrees with finite difference");
      }
    auto translated = d;
    for (auto &x : translated.node_x)
      x += 120;
    for (auto &y : translated.node_y)
      y -= 50;
    near(detail::cohesion(translated, lambda).value, grad.value, 1e-9,
         "translation changes cohesion energy");
    auto padded = d;
    for (auto &g : padded.cohesion_groups)
      for (int i : g.nodes)
        g.areas.push_back(d.node_size_x[i] * d.node_size_y[i]);
    for (int i = 0; i < 3; ++i) {
      padded.node_x[i] -= 10;
      padded.node_y[i] -= 10;
      padded.node_size_x[i] += 20;
      padded.node_size_y[i] += 20;
    }
    near(detail::cohesion(padded, lambda).value, grad.value, 1e-9,
         "halo changes physical-area cohesion");
    {
      // A group target pulls the area-weighted center, and a singleton may carry one.
      auto t = d;
      t.cohesion_groups[1].has_target = true;
      t.cohesion_groups[1].target_x = 300;
      t.cohesion_groups[1].target_y = 400;
      t.cohesion_groups[0].has_target = true;
      t.cohesion_groups[0].target_x = 500;
      t.cohesion_groups[0].target_y = 500;
      t.cohesion_groups[0].target_weight = 2;
      t.validate();
      const auto g = detail::cohesion(t, lambda);
      near(g.x[2], 2 * lambda * (700 + 5. / 2 - 300), 1e-9, "singleton target force");
      for (int axis = 0; axis < 2; ++axis)
        for (int i = 0; i < 3; ++i) {
          auto hi = t, lo = t;
          auto &hp = axis ? hi.node_y : hi.node_x;
          auto &lp = axis ? lo.node_y : lo.node_x;
          const double eps = 1e-3;
          hp[i] += eps;
          lp[i] -= eps;
          const double fd = (detail::cohesion(hi, lambda).value - detail::cohesion(lo, lambda).value) / (2 * eps);
          near(fd, axis ? g.y[i] : g.x[i], 1e-5, "target derivative disagrees with finite difference");
        }
      auto empty = t;
      empty.cohesion_groups = {CohesionGroup{}};
      empty.cohesion_groups.front().has_target = true;
      empty.validate();
      check(detail::cohesion(empty, lambda).value == 0,
            "empty target group changes the objective");
      auto bad_target = t;
      bad_target.cohesion_groups[0].target_x = std::nan("");
      rejects([&] { bad_target.validate(); });
    }
    auto bad = d;
    bad.cohesion_groups[0].nodes.push_back(0);
    rejects([&] { bad.validate(); });
    bad = d;
    bad.cohesion_groups[0].nodes[0] = 100;
    rejects([&] { bad.validate(); });
    bad = d;
    bad.cohesion_groups[0].weight = -1;
    rejects([&] { bad.validate(); });
    Options o;
    o.max_iterations = 20;
    o.bins_x = o.bins_y = 8;
    o.add_fillers = false;
    o.legalize = o.detailed_place = false;
    o.initial_density_weight = 1e-8;
    auto plain = d;
    plain.cohesion_groups.clear();
    place(plain, o);
    auto disabled = d;
    place(disabled, o);
    check(plain.node_x == disabled.node_x && plain.node_y == disabled.node_y,
          "disabled cohesion changes GP");
    auto enabled = d;
    o.cohesion_weight = 1;
    place(enabled, o);
    plain.cohesion_groups = d.cohesion_groups;
    check(detail::cohesion(enabled, 1).value < detail::cohesion(plain, 1).value,
          "cohesion fails to reduce scatter");
    check(enabled.node_x[2] == d.node_x[2] && enabled.node_y[2] == d.node_y[2],
          "cohesion moves fixed node");
    {
      // Groups installed at a checkpoint pull like groups present from the start.
      auto none = d, installed = d;
      none.cohesion_groups.clear();
      installed.cohesion_groups.clear();
      Options c = o;
      c.cohesion_weight = 1;
      c.max_iterations = 40;
      place(none, c);
      c.checkpoint_interval = 5;
      int calls = 0;
      c.checkpoint = [&](const Design &, int iteration) {
        GpUpdate update;
        if (iteration > 0 && calls++ == 0) {
          CohesionGroup g;
          g.nodes = {0, 1};
          g.weight = 4;
          update.cohesion_groups = std::vector<CohesionGroup>{g};
        }
        return update;
      };
      place(installed, c);
      check(calls > 0, "checkpoint never ran");
      auto group = d.cohesion_groups;
      group.resize(1);
      group[0].weight = 4;
      none.cohesion_groups = installed.cohesion_groups = group;
      check(detail::cohesion(installed, 1).value < detail::cohesion(none, 1).value,
            "checkpoint cohesion groups do not pull");
    }
    o.cohesion_weight = -1;
    rejects([&] { place(enabled, o); });
    std::cout << "cohesion gradient, translation, halo weights, opt-in GP and "
                 "fixed-node checks passed\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
