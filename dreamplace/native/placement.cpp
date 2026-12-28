// BSD-3-Clause. See LICENSE.
#include "dreamplace/native/placement.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <future>
#include <limits>
#include <map>
#include <mutex>
#include <numbers>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>

#include "dreamplace/native/local_density.hpp"
#include "dreamplace/native/magnet.hpp"
#include "dreamplace/native/rudy.hpp"
#include "dreamplace/native/spectral.hpp"

namespace DreamPlace::native {
bool macro_transparent(const MacroTransparency &o, int completed_steps) {
  if (o.always) {
    return true;
  }
  const auto end =
      std::int64_t(o.warmup) + 2 * std::int64_t(o.period) * o.cycles;
  return o.cycles > 0 && o.period > 0 && completed_steps >= o.warmup &&
         completed_steps < end &&
         ((completed_steps - o.warmup) / o.period) % 2 == 0;
}
double vanished_memory_scale(int iteration, double initial_scale,
                             int growth_iterations, int start_iteration) {
  return initial_scale + (1 - initial_scale) *
                             std::clamp((double(iteration) - start_iteration) /
                                            growth_iterations,
                                        0., 1.);
}
double vanished_memory_local_weight(double initial, int iteration, double floor,
                                    int start_iteration) {
  return std::max(
      floor, initial - .05 * std::max(0., double(iteration) - start_iteration));
}
int select_gp_trial(const std::vector<GpTrialScore> &scores,
                    const GpSearch &policy, std::string *reason) {
  if (scores.empty()) {
    throw std::invalid_argument("empty GP candidate set");
  }
  for (double t : {policy.route_tolerance, policy.timing_tolerance,
                   policy.hpwl_tolerance}) {
    if (!std::isfinite(t) || t < 0 || t > .1) {
      throw std::invalid_argument("invalid GP trial comparison tolerance");
    }
  }
  std::vector<int> active(scores.size());
  std::iota(active.begin(), active.end(), 0);
  for (const auto &s : scores) {
    for (double v : {s.route_overflow, s.wns, s.hpwl, s.tns}) {
      if (!std::isfinite(v)) {
        throw std::invalid_argument("nonfinite GP trial score");
      }
    }
  }
  const auto filter = [&](auto cost, double tolerance, const char *name) {
    if (active.size() == 1) {
      return;
    }
    double best = std::numeric_limits<double>::infinity();
    for (int i : active) {
      best = std::min(best, cost(scores[i]));
    }
    const double band = tolerance * std::max(std::abs(best), 1e-12);
    std::erase_if(active, [&](int i) { return cost(scores[i]) > best + band; });
    if (reason && active.size() == 1) {
      *reason = name;
    }
  };
  if (reason) {
    *reason = "tie_keep_first";
  }
  filter([](const auto &s) { return s.route_overflow; }, policy.route_tolerance,
         "rsmt_rudy");
  filter([](const auto &s) { return -s.wns; }, policy.timing_tolerance, "wns");
  filter([](const auto &s) { return s.hpwl; }, policy.hpwl_tolerance, "hpwl");
  filter([](const auto &s) { return -s.tns; }, policy.timing_tolerance, "tns");
  return active.front();
}
namespace {
// Pairwise short-range repulsion between movable standard cells (Options::cell_repulsion_*): discs of the cells'
// own area, interacting within reach * (r_i + r_j); energy sum of depth^2, gradient into gx/gy. Returns the sum of
// |gradient|.
//
// The pair order (and so every floating-point sum) is that of a uniform grid of buckets 2 * rmax wide visited
// bucket by bucket (3x3 around the cell's bucket, x outer, y inner; ascending index inside a bucket). The search
// itself uses a dense grid sized by the 99th percentile radius, so one wide (inflated) cell does not make every
// bucket hold hundreds of cells; the few cells wider than that bucket (and their pairs) are found separately, and
// each cell's partners are then visited in the reference order: the result does not depend on the search grid.
double cell_repulsion_gradient(const Design &d, double reach, std::vector<double> &gx,
                               std::vector<double> &gy) {
  const int n = d.num_movable;
  gx.assign(n, 0);
  gy.assign(n, 0);
  std::vector<double> r(n, 0);
  std::vector<double> active_r;
  double rmax = 0;
  for (int i = 0; i < n; ++i) {
    if (!d.node_macro.empty() && d.node_macro[i])
      continue;
    r[i] = reach * std::sqrt(d.node_size_x[i] * d.node_size_y[i] / std::numbers::pi);
    rmax = std::max(rmax, r[i]);
    if (r[i] > 0)
      active_r.push_back(r[i]);
  }
  if (rmax <= 0)
    return 0;
  const double ref_cell = 2 * rmax;  // the reference bucket width (pair order)
  std::vector<double> cx(n), cy(n);
  std::vector<std::int64_t> ox(n), oy(n);  // reference bucket of each cell
  double xmin = std::numeric_limits<double>::infinity(), ymin = xmin, xmax = -xmin, ymax = -xmin;
  for (int i = 0; i < n; ++i) {
    if (r[i] <= 0)
      continue;
    cx[i] = d.node_x[i] + d.node_size_x[i] / 2;
    cy[i] = d.node_y[i] + d.node_size_y[i] / 2;
    ox[i] = std::int64_t(std::floor(cx[i] / ref_cell));
    oy[i] = std::int64_t(std::floor(cy[i] / ref_cell));
    xmin = std::min(xmin, cx[i]);
    xmax = std::max(xmax, cx[i]);
    ymin = std::min(ymin, cy[i]);
    ymax = std::max(ymax, cy[i]);
  }
  // Search bucket width: 2 * the 99th percentile radius, widened if the dense grid would exceed ~8 buckets a cell.
  const size_t q = std::min(active_r.size() - 1, size_t(0.99 * double(active_r.size())));
  std::nth_element(active_r.begin(), active_r.begin() + q, active_r.end());
  double cell = std::min(ref_cell, 2 * active_r[q]);
  const auto span = [&](double lo, double hi, double w) {
    return std::int64_t(std::floor(hi / w)) - std::int64_t(std::floor(lo / w)) + 1;
  };
  const double max_buckets = 8.0 * double(active_r.size()) + 1024;
  while (cell < ref_cell && double(span(xmin, xmax, cell)) * double(span(ymin, ymax, cell)) > max_buckets)
    cell = std::min(ref_cell, cell * 1.5);
  const bool reference_grid = cell == ref_cell;  // the search grid is the reference one: no reordering
  const std::int64_t gx0 = std::int64_t(std::floor(xmin / cell)), gy0 = std::int64_t(std::floor(ymin / cell));
  const std::int64_t nbx = span(xmin, xmax, cell), nby = span(ymin, ymax, cell);
  const auto bucket_x = [&](int i) { return std::int64_t(std::floor(cx[i] / cell)) - gx0; };
  const auto bucket_y = [&](int i) { return std::int64_t(std::floor(cy[i] / cell)) - gy0; };
  // Small cells (r <= cell / 2) in the dense grid (CSR, ascending index per bucket); larger ones apart.
  double small_rmax = 0;
  std::vector<int> large;
  std::vector<std::int64_t> head(size_t(nbx * nby) + 1, 0);
  std::vector<std::int64_t> bucket(n, -1);
  for (int i = 0; i < n; ++i) {
    if (r[i] <= 0)
      continue;
    if (2 * r[i] > cell) {
      large.push_back(i);
      continue;
    }
    small_rmax = std::max(small_rmax, r[i]);
    bucket[i] = bucket_x(i) * nby + bucket_y(i);
    ++head[size_t(bucket[i]) + 1];
  }
  for (size_t b = 1; b < head.size(); ++b)
    head[b] += head[b - 1];
  std::vector<int> items(size_t(head.back()));
  {
    std::vector<std::int64_t> fill(head.begin(), head.end() - 1);
    for (int i = 0; i < n; ++i)
      if (bucket[i] >= 0)
        items[size_t(fill[size_t(bucket[i])]++)] = i;
  }
  // depth > 0 exactly as the gradient loop computes it; a squared-distance test with slack rejects most pairs first.
  // Returns the center distance of an overlapping pair (the gradient reuses it: hypot is symmetric in the sign of
  // its arguments, so either order of the pair gives the same bits), or -1.
  const auto overlaps = [&](int i, int j) {
    const double dx = cx[i] - cx[j], dy = cy[i] - cy[j], reach2 = (r[i] + r[j]) * (r[i] + r[j]);
    if (dx * dx + dy * dy > reach2 * (1 + 1e-9))
      return -1.;
    const double dist = std::hypot(dx, dy);
    return r[i] + r[j] - dist > 0 ? dist : -1.;
  };
  // Pairs with a large cell, as (lower index, higher index, distance).
  struct Extra {
    int i, j;
    double dist;
    bool operator<(const Extra &o) const { return i != o.i ? i < o.i : j < o.j; }
  };
  std::vector<Extra> extra;
  for (const int l : large) {
    const std::int64_t k = std::int64_t(std::floor((r[l] + small_rmax) / cell)) + 1;
    const std::int64_t bx = bucket_x(l), by = bucket_y(l);
    for (std::int64_t ax = std::max<std::int64_t>(0, bx - k); ax <= std::min(nbx - 1, bx + k); ++ax) {
      for (std::int64_t ay = std::max<std::int64_t>(0, by - k); ay <= std::min(nby - 1, by + k); ++ay) {
        const size_t b = size_t(ax * nby + ay);
        for (std::int64_t t = head[b]; t < head[b + 1]; ++t) {
          const int s = items[size_t(t)];
          if (const double dist = overlaps(l, s); dist >= 0)
            extra.push_back({std::min(l, s), std::max(l, s), dist});
        }
      }
    }
  }
  if (large.size() > 1) {  // large with large: buckets of the reference width, 3x3
    std::unordered_map<std::int64_t, std::vector<int>> coarse;
    const auto key = [](std::int64_t a, std::int64_t b) { return (a << 32) ^ (b & 0xffffffff); };
    for (const int l : large)
      coarse[key(ox[l], oy[l])].push_back(l);
    for (const int l : large)
      for (std::int64_t ax = ox[l] - 1; ax <= ox[l] + 1; ++ax)
        for (std::int64_t ay = oy[l] - 1; ay <= oy[l] + 1; ++ay) {
          const auto it = coarse.find(key(ax, ay));
          if (it == coarse.end())
            continue;
          for (const int m : it->second)
            if (m > l)
              if (const double dist = overlaps(l, m); dist >= 0)
                extra.push_back({l, m, dist});
        }
  }
  std::sort(extra.begin(), extra.end());
  size_t next_extra = 0;
  struct Partner {
    int slot, j;  // reference 3x3 slot, partner
    double dist;
    bool operator<(const Partner &o) const { return slot != o.slot ? slot < o.slot : j < o.j; }
  };
  std::vector<Partner> partners;
  for (int i = 0; i < n; ++i) {
    if (r[i] <= 0)
      continue;
    partners.clear();
    if (bucket[i] >= 0) {
      const std::int64_t bx = bucket_x(i), by = bucket_y(i);
      for (std::int64_t ax = std::max<std::int64_t>(0, bx - 1); ax <= std::min(nbx - 1, bx + 1); ++ax) {
        for (std::int64_t ay = std::max<std::int64_t>(0, by - 1); ay <= std::min(nby - 1, by + 1); ++ay) {
          const size_t b = size_t(ax * nby + ay);
          for (std::int64_t t = head[b]; t < head[b + 1]; ++t) {
            const int j = items[size_t(t)];
            if (j > i)
              if (const double dist = overlaps(i, j); dist >= 0)
                partners.push_back({0, j, dist});
          }
        }
      }
    }
    for (; next_extra < extra.size() && extra[next_extra].i == i; ++next_extra)
      partners.push_back({0, extra[next_extra].j, extra[next_extra].dist});
    if (!reference_grid || !large.empty()) {
      for (auto &p : partners)
        p.slot = int((ox[p.j] - ox[i] + 1) * 3 + (oy[p.j] - oy[i] + 1));
      std::sort(partners.begin(), partners.end());
    }
    for (const auto &[slot, j, dist] : partners) {
      double dx = cx[i] - cx[j], dy = cy[i] - cy[j];
      const double depth = r[i] + r[j] - dist;
      if (depth <= 0)
        continue;
      if (dist > 0) {
        dx /= dist;
        dy /= dist;
      } else {  // exactly stacked: a deterministic direction, equal and opposite
        const std::uint64_t h = (std::uint64_t(i) + 1) * 0x9e3779b97f4a7c15ULL ^ (std::uint64_t(j) + 1) * 0xbf58476d1ce4e5b9ULL;
        const double angle = 2 * std::numbers::pi * double(h % 1024) / 1024;
        dx = std::cos(angle);
        dy = std::sin(angle);
      }
      const double s = -2 * depth;
      gx[i] += s * dx;
      gy[i] += s * dy;
      gx[j] -= s * dx;
      gy[j] -= s * dy;
    }
  }
  double force = 0;
  for (int i = 0; i < n; ++i)
    force += std::abs(gx[i]) + std::abs(gy[i]);
  return force;
}
// Hash values rather than object bytes: padding, pointers and elapsed time
// are not part of a reproducible numerical baseline.
struct OptimizerHash {
  std::uint64_t value = 14695981039346656037ULL;
  template<class T> void scalar(T v) {
    if constexpr (std::is_same_v<T, double>) {
      scalar(std::bit_cast<std::uint64_t>(v));
    } else {
      value = (value ^ static_cast<std::uint64_t>(v)) * 1099511628211ULL;
    }
  }
  template<class... T> void fields(T... v) { (scalar(v), ...); }
  template<class Range> void range(const Range &r) {
    scalar(r.size());
    for (auto v : r) scalar(v);
  }
};

void require(bool condition, const char *message) {
  if (!condition) {
    throw std::invalid_argument(message);
  }
}
bool finite(double v) { return std::isfinite(v); }
bool aligned(double v) { return std::abs(v - std::round(v)) <= 1e-6; }
int count(size_t n) {
  require(n <= static_cast<size_t>(std::numeric_limits<int>::max()),
          "array exceeds 32-bit kernel indices");
  return static_cast<int>(n);
}
void validate_external_route(const RudyResult &r, int bins_x, int bins_y) {
  const size_t bins = size_t(bins_x) * size_t(bins_y);
  const auto map = [&](const std::vector<double> &values, bool optional,
                       double upper = std::numeric_limits<double>::infinity()) {
    return (optional && values.empty()) ||
           (values.size() == bins &&
            std::all_of(values.begin(), values.end(), [&](double value) {
              return finite(value) && value >= 0 && value <= upper;
            }));
  };
  require(map(r.horizontal, false) && map(r.vertical, false) &&
              map(r.pin_utilization, false) &&
              map(r.blocked_fraction, true, 1),
          "invalid external route map dimensions or utilization");
  require(finite(r.overflow) && r.overflow >= 0 && finite(r.max_utilization) &&
              r.max_utilization >= 0 && finite(r.detour_wirelength) &&
              r.detour_wirelength >= 0 && r.measured_nets >= 0 &&
              r.degenerate_nets >= 0 && r.unroutable_nets >= 0 &&
              r.blocked_pins >= 0,
          "invalid external route summary");
  double peak = 0, excess = 0;
  for (size_t i = 0; i < bins; ++i) {
    const double use =
        std::max({r.horizontal[i], r.vertical[i], r.pin_utilization[i]});
    peak = std::max(peak, use);
    excess += std::max(0., use - 1) / double(bins);
  }
  require(r.max_utilization + 1e-12 * std::max(1., peak) >= peak &&
              r.overflow + 1e-12 * std::max(1., excess) >= excess,
          "external route summary understates its utilization map");
}
// Stage-wide route-switch decisions. Result, GpState and the magnet runtime
// carry them under the same names; copy all of them in one place.
template <class To, class From>
void copy_route_switch(To &to, const From &from) {
  to.route_probed = from.route_probed;
  to.route_switch_iteration = from.route_switch_iteration;
  to.route_switch_rudy = from.route_switch_rudy;
  to.route_switch_rsmt = from.route_switch_rsmt;
  to.route_probe_overflow = from.route_probe_overflow;
}
// `pin_pull`: detail::pin_timing_strength(d). A strong pull on a few nodes must
// not set the common step length for all others.
double placement_preconditioner(const Design &d, int i, double density_weight,
                                const std::vector<double> &pin_pull) {
  const double degree =
      i < int(d.flat_node2pin_start.size()) - 1
          ? d.flat_node2pin_start[i + 1] - d.flat_node2pin_start[i]
          : 0;
  return std::max(1., degree + (pin_pull.empty() ? 0. : pin_pull[i]) +
                          density_weight * d.node_size_x[i] * d.node_size_y[i]);
}
void csr_check(const std::vector<int> &flat, const std::vector<int> &start,
               int objects, int pins, const std::vector<int> &inverse) {
  require(start.size() == static_cast<size_t>(objects) + 1 &&
              start.front() == 0 && start.back() == pins,
          "invalid CSR start/end");
  require(flat.size() == static_cast<size_t>(pins),
          "CSR must contain every pin exactly once");
  std::vector<bool> seen(pins, false);
  for (int n = 0; n < objects; ++n) {
    require(start[n] <= start[n + 1] && start[n] >= 0 && start[n + 1] <= pins,
            "nonmonotonic CSR");
    for (int j = start[n]; j < start[n + 1]; ++j) {
      int p = flat[j];
      require(p >= 0 && p < pins && !seen[p], "invalid or duplicate CSR pin");
      seen[p] = true;
      require(inverse[p] == n, "CSR disagrees with inverse map");
    }
  }
}

// Minimum excess of one rectangle over all translations on an infinite grid.
// Along one axis it covers either n full bins plus two edges summing to r,
// or n-1 full bins plus two edges summing to 1+r. For each case convexity
// minimizes excess when the edges are equal. Applying that independently on
// both axes leaves four combinations; ignoring fixed occupancy is conservative.
double rectangle_overflow_floor(double w, double h, double dx, double dy,
                                double density, double charge) {
  const double area = dx * dy;
  if (charge * std::min(w, dx) * std::min(h, dy) <= density * area) {
    return 0;
  }
  const double nx = std::floor(w / dx), ny = std::floor(h / dy);
  const double rx = w / dx - nx, ry = h / dy - ny;
  const auto excess = [&](double overlap) {
    return std::max(0., charge * overlap - density);
  };
  double best = charge * w * h;
  for (int x = 0; x != 2; ++x) {
    if (nx < x)
      continue;
    const double full_x = nx - x, edge_x = (rx + x) / 2;
    for (int y = 0; y != 2; ++y) {
      if (ny < y)
        continue;
      const double full_y = ny - y, edge_y = (ry + y) / 2;
      const double value =
          full_x * full_y * excess(1) + 2 * full_x * excess(edge_y) +
          2 * full_y * excess(edge_x) + 4 * excess(edge_x * edge_y);
      best = std::min(best, area * value);
    }
  }
  return best;
}

// Exact physical overflow, excluding fillers; fixed area reduces bin capacity.
double overflow(const Design &d, int bx, int by, double target_density,
                bool scale_macro = false, bool ignore_fixed_macros = false,
                double fixed_macro_scale = 1, bool include_reservations = true,
                double *floor = nullptr) {
  const auto &l = d.layout;
  double dx = (l.xh - l.xl) / bx, dy = (l.yh - l.yl) / by;
  std::vector<double> movable(bx * by), fixed(bx * by);
  double total = 0, grid_excess = 0;
  // Exact rectangle/bin overlap. Clamp before the int conversion: fixed nodes
  // may lie far outside the core.
  const auto deposit = [&](std::vector<double> &map, double x, double y,
                           double w, double h, double charge) {
    const auto [x0, x1] = detail::clamped_span(x, x + w, l.xl, dx, bx);
    const auto [y0, y1] = detail::clamped_span(y, y + h, l.yl, dy, by);
    for (int k = x0; k < x1; ++k) {
      for (int j = y0; j < y1; ++j) {
        const double a = std::max(0., std::min(x + w, l.xl + (k + 1) * dx) -
                                          std::max(x, l.xl + k * dx));
        const double b = std::max(0., std::min(y + h, l.yl + (j + 1) * dy) -
                                          std::max(y, l.yl + j * dy));
        map[k * by + j] += charge * a * b;
      }
    }
  };
  for (int i = 0; i < count(d.node_x.size()); ++i) {
    if (ignore_fixed_macros && i >= d.num_movable && !d.node_macro.empty() &&
        d.node_macro[i]) {
      continue;
    }
    double x = d.node_x[i], y = d.node_y[i], w = d.node_size_x[i],
           h = d.node_size_y[i];
    if (fixed_macro_scale != 1 && i >= d.num_movable && !d.node_macro.empty() &&
        d.node_macro[i]) {
      x += w * (1 - fixed_macro_scale) / 2;
      y += h * (1 - fixed_macro_scale) / 2;
      w *= fixed_macro_scale;
      h *= fixed_macro_scale;
    }
    const double charge = scale_macro && i < d.num_movable &&
                                  !d.node_macro.empty() && d.node_macro[i]
                              ? target_density
                              : 1;
    if (i < d.num_movable) {
      total += charge * w * h;
      if (floor) {
        grid_excess +=
            rectangle_overflow_floor(w, h, dx, dy, target_density, charge);
      }
    }
    deposit(i < d.num_movable ? movable : fixed, x, y, w, h, charge);
  }
  if (include_reservations) {
    for (const auto &r : d.density_reservations) {
      if (r.materialized_node >= 0)
        continue;
      total += r.width * r.height;
      deposit(movable, r.x, r.y, r.width, r.height, 1);
    }
  }
  double excess = 0, capacity = 0;
  for (int i = 0; i < bx * by; ++i) {
    const double available = target_density * std::max(0., dx * dy - fixed[i]);
    excess += std::max(0., movable[i] - available);
    capacity += available;
  }
  if (floor) {
    // sum(max(0, charge-capacity)) >= max(0, total_charge-total_capacity).
    // Use the same clipped fixed occupancy and charge as the overflow metric.
    // Also max(0, sum(charges)-capacity) >= sum(max(0, charge-capacity))
    // in every bin. Sum each cell's independent minimum, then take the
    // stronger of the grid-resolution and whole-core capacity bounds.
    *floor = total
                 ? std::max(grid_excess, std::max(0., total - capacity)) / total
                 : 0;
  }
  return total ? excess / total : 0;
}

double memory_settled_iteration(const Options &o) {
  return o.vanished_memory_start + 20. +
         std::max(double(o.vanished_memory_growth_iterations),
                  std::ceil(
                      (o.local_density_weight - o.vanished_memory_local_floor) /
                      .05));
}

void options_check(const Options &o) {
  const auto &search = o.gp_search;
  require(search.start >= 220 && search.interval > search.steps &&
              search.steps >= 1 && search.steps <= 3 && search.rounds >= 0 &&
              search.rounds <= 100 && finite(search.filler_step) &&
              search.filler_step > 0 && search.filler_step <= 1 &&
              finite(search.local_step) && search.local_step > 0 &&
              search.local_step <= 1,
          "invalid GP A/B search controls");
  for (double t : {search.route_tolerance, search.timing_tolerance,
                   search.hpwl_tolerance}) {
    require(finite(t) && t >= 0 && t <= .1,
            "invalid GP A/B comparison tolerance");
  }
  if (o.trial_tuning) {
    require(!search.enabled && finite(o.trial_tuning->filler_charge) &&
                o.trial_tuning->filler_charge >= 0 &&
                o.trial_tuning->filler_charge <= 1 &&
                finite(o.trial_tuning->local_weight) &&
                o.trial_tuning->local_weight >= 0 &&
                o.trial_tuning->local_weight <= 1,
            "invalid internal GP trial tuning");
  }
  const auto &cycle = o.macro_transparency;
  require(cycle.cycles >= 0 && cycle.warmup >= 0 && cycle.period > 0,
          "invalid macro transparency schedule");
  require(!cycle.always || cycle.cycles == 0,
          "always-transparent mode cannot be combined with cycling");
  if (cycle.cycles > 0) {
    require(std::int64_t(cycle.warmup) +
                    (2 * std::int64_t(cycle.cycles) + 1) * cycle.period <=
                o.max_iterations,
            "macro transparency requires a final fully opaque settling period");
  }
  require(finite(o.vanished_memory_local_floor) &&
              o.vanished_memory_local_floor >= 0 &&
              o.vanished_memory_local_floor <= o.local_density_weight &&
              (o.vanished_memory || o.vanished_memory_local_floor == 0),
          "vanished_memory local floor requires the schedule and a value from "
          "zero to initial local weight");
  require(
      finite(o.vanished_memory_initial_scale) &&
          o.vanished_memory_initial_scale >= 0 &&
          o.vanished_memory_initial_scale <= 1 &&
          o.vanished_memory_growth_iterations > 0 &&
          o.vanished_memory_growth_iterations <= 1000000 &&
          o.vanished_memory_start >= 0 && o.vanished_memory_start <= 1000000 &&
          (o.vanished_memory || (o.vanished_memory_initial_scale == .6 &&
                                 o.vanished_memory_growth_iterations == 25 &&
                                 o.vanished_memory_start == 70)),
      "invalid vanished_memory initial scale, growth duration or start");
  if (o.vanished_memory) {
    require(!search.enabled || search.start >= memory_settled_iteration(o),
            "GP A/B search must start after memory growth and local-pressure "
            "settling");
    require(!cycle.enabled(),
            "vanished_memory cannot be combined with transparency cycling");
    require((o.trial_tuning ? o.schedule_iterations : o.max_iterations) >=
                memory_settled_iteration(o),
            "vanished_memory requires settling after the local-pressure ramp");
  }
  if (cycle.enabled() || o.vanished_memory) {
    require(
        o.macro_cell_density_weight == 0 && o.macro_density_pull_weight == 0,
        "macro transparency requires movable-macro density forces disabled");
  }
  require(o.max_iterations >= 0 && o.bins_x >= 2 && o.bins_x <= 1024 &&
              o.bins_y >= 2 && o.bins_y <= 1024,
          "invalid iteration limit or bin count (2..1024)");
  require(std::isfinite(o.cell_repulsion_weight) && o.cell_repulsion_weight >= 0 &&
              std::isfinite(o.cell_repulsion_reach) && o.cell_repulsion_reach > 0 &&
              o.cell_repulsion_reach <= 4 && o.cell_repulsion_overflow > 0 &&
              o.cell_repulsion_overflow <= 1,
          "invalid cell repulsion options");
  require(finite(o.local_density_weight) && o.local_density_weight >= 0 &&
              finite(o.local_density_range) && o.local_density_range > 0 &&
              finite(o.local_density_jitter) && o.local_density_jitter >= 0 &&
              o.local_density_jitter <= .1 && o.local_density_bins >= 8 &&
              o.local_density_bins <= 1024 &&
              std::has_single_bit(unsigned(o.local_density_bins)) &&
              (o.auxiliary_bins == 0 ||
               (o.auxiliary_bins >= 2 && o.auxiliary_bins <= 1024)),
          "invalid local density controls");
  require(finite(o.local_density_target) &&
              (o.local_density_target == -1 ||
               (o.local_density_target >= 0 && o.local_density_target <= 1)),
          "local density target must be -1 (inherit) or in [0,1]");
  require(finite(o.timing_spread_weight) && o.timing_spread_weight >= 0 &&
              o.timing_spread_weight <= 1,
          "timing spreading weight must be in [0,1]");
  require(finite(o.macro_cell_density_weight) &&
              o.macro_cell_density_weight >= 0,
          "invalid macro cell density weight");
  require(finite(o.macro_cell_density_reach) && o.macro_cell_density_reach > 0,
          "invalid macro cell density reach");
  require(
      finite(o.macro_density_pull_weight) && o.macro_density_pull_weight >= 0 &&
          o.macro_density_pull_weight <= 1 &&
          finite(o.macro_density_pull_range) &&
          o.macro_density_pull_range > 0 && o.macro_density_pull_range <= 32,
      "invalid macro density pull controls");
  require(o.filler_max_count >= 0 && o.filler_max_count <= 100000000 &&
              finite(o.filler_min_per_bin) && o.filler_min_per_bin >= 0 &&
              o.filler_min_per_bin <= 64 &&
              finite(o.filler_macro_fraction) && o.filler_macro_fraction >= 0 &&
              o.filler_macro_fraction <= 1 &&
              !(o.filler_macro_fraction > 0 && o.filler_width > 0) &&
              finite(o.filler_cell_scale) && o.filler_cell_scale > 0 &&
              finite(o.filler_bin_fraction) && o.filler_bin_fraction > 0 &&
              o.filler_bin_fraction <= 1 && finite(o.filler_area_fraction) &&
              o.filler_area_fraction > 0 && o.filler_area_fraction <= 2,
          "invalid virtual filler budget");
  require(o.num_threads > 0 && o.num_threads <= 128,
          "thread count must be 1..128");
  require(finite(o.target_density) && o.target_density > 0 &&
              o.target_density <= 1,
          "density must be in (0,1]");
  require(o.macro_pull_settle_iterations >= 0,
          "negative macro pull settling budget");
  require(finite(o.stop_overflow) && o.stop_overflow >= 0 &&
              o.stop_overflow <= 1,
          "invalid overflow threshold");
  require(o.runaway_plateau_samples >= 0, "negative runaway plateau samples");
  require(!o.density_weight_seed ||
              (finite(*o.density_weight_seed) && *o.density_weight_seed > 0),
          "invalid normalized density weight seed");
  require(finite(o.initial_density_weight) && o.initial_density_weight > 0,
          "invalid density weight");
  require(finite(o.max_step) && o.max_step > 0 && o.max_step <= 1,
          "max_step must be in (0,1]");
  require(o.min_iterations >= 0, "negative minimum GP iterations");
  require(o.min_slice_iterations >= 0 &&
              o.min_slice_iterations <= o.max_iterations,
          "invalid minimum GP slice iterations");
  require(o.post_density_factor >= 0 && o.post_density_factor <= 100 &&
              finite(o.convergence_tolerance) && o.convergence_tolerance >= 0 &&
              o.convergence_tolerance <= 1,
          "invalid post-density convergence controls");
  require(o.post_density_patience >= 0, "negative post-density patience");
  require(finite(o.wirelength_gamma_end) && o.wirelength_gamma_end > 0 &&
              o.wirelength_gamma_end <= 1,
          "wirelength gamma ratio must be in (0,1]");
  require(finite(o.wirelength_gamma_start) && o.wirelength_gamma_start > 0 &&
              o.wirelength_gamma_start <= 1,
          "wirelength initial gamma ratio must be in (0,1]");
  require(finite(o.fixed_macro_overlap_weight) &&
              o.fixed_macro_overlap_weight >= 0,
          "invalid fixed-macro overlap weight");
  require(o.detailed_iterations >= 1 && o.detailed_iterations <= 100,
          "detailed placement iterations must be 1..100");
  require(!o.detailed_place || o.legalize,
          "detailed placement requires legalization");
  require(!o.macro_only_legalize || (o.legalize && !o.detailed_place),
          "macro-only legalization requires legalization without cell detail");
  require(finite(o.filler_width) && o.filler_width >= 0 &&
              finite(o.order_weight) && o.order_weight >= 0 &&
              finite(o.order_growth) && o.order_growth > 0 &&
              o.schedule_iterations >= 0,
          "invalid H2D GP hook options");
  validate_route_policy(o.route);
  require(o.route.model != RouteModel::external ||
              (o.route_external && o.route_external_interval > 0),
          "external route model requires a callback and positive sampling "
          "interval");
  require(o.route.model != RouteModel::external || !o.route.probe,
          "external route model cannot switch to an estimator probe");
  require(!o.routability ||
              (finite(o.route_capacity_h) && o.route_capacity_h > 0 &&
               finite(o.route_capacity_v) && o.route_capacity_v > 0),
          "invalid routing capacity");
  require(finite(o.route_cell_pin_capacity) && o.route_cell_pin_capacity >= 0,
          "invalid standard-cell pin capacity");
  require(finite(o.routability_macro_weight) &&
              o.routability_macro_weight >= 0 &&
              finite(o.routability_macro_range) &&
              o.routability_macro_range > 0 && o.routability_macro_range <= 16,
          "invalid macro routing pressure controls");
  require(finite(o.macro_overlap_weight) && o.macro_overlap_weight >= 0 &&
              finite(o.macro_jitter) && o.macro_jitter >= 0 &&
              o.macro_jitter <= .1,
          "invalid macro repulsion controls");
  require(
      finite(o.macro_align_weight) && o.macro_align_weight >= 0 &&
          finite(o.macro_align_sigma) && o.macro_align_sigma >= 0 &&
          finite(o.macro_align_overlap_boost) &&
          o.macro_align_overlap_boost >= 0 &&
          (!o.macro_align_weight || (o.macro_align_start >= 0 &&
                                     o.macro_align_start < o.macro_align_full)),
      "invalid macro alignment controls");
  require(finite(o.macro_snap_tolerance) && o.macro_snap_tolerance >= 0 &&
              o.macro_snap_weight > 0 && o.macro_snap_weight <= 1000000,
          "invalid macro snap controls");
  for (double value : {o.macro_snap_options.alignment_tolerance,
                       o.macro_snap_options.spacing_tolerance,
                       o.macro_snap_options.spacing_penalty,
                       o.macro_snap_options.symmetry_tolerance,
                       o.macro_snap_options.max_displacement}) {
    require(finite(value) && value >= 0, "invalid macro regularity control");
  }
  require(o.macro_pull_interval >= 0, "invalid virtual macro pull interval");
  require(finite(o.macro_pull_max_weight) && o.macro_pull_max_weight >= 1,
          "invalid virtual macro pull weight cap");
  require(finite(o.cohesion_weight) && o.cohesion_weight >= 0,
          "invalid cohesion weight");
  require(o.terminal_interval >= 0, "negative terminal update interval");
  require(o.movable_interval >= 0, "negative movable update interval");
  require(o.interact_interval >= 0, "negative interact interval");
  require(o.checkpoint_interval >= 0, "negative GP checkpoint interval");
  require(o.checkpoint_start >= 0, "negative GP checkpoint start");
  double previous_milestone = std::numeric_limits<double>::infinity();
  for (double milestone : o.checkpoint_overflow_milestones) {
    require(finite(milestone) && milestone >= 0 &&
                milestone < previous_milestone,
            "GP checkpoint overflow milestones must be nonnegative and "
            "strictly descending");
    previous_milestone = milestone;
  }
  require(o.checkpoint_overflow_milestones.empty() ||
              !o.checkpoint_after_density,
          "GP checkpoint milestones and checkpoint_after_density are separate "
          "policies");
  require(!o.observer || o.observer_interval > 0,
          "observer interval must be positive");
}
bool has_halo(const Design &d) {
  const auto positive = [](double value) { return value > 0; };
  return std::any_of(d.node_halo_x.begin(), d.node_halo_x.end(), positive) ||
         std::any_of(d.node_halo_y.begin(), d.node_halo_y.end(), positive);
}
double halo(const std::vector<double> &values, int i, double pitch) {
  return values.empty() ? 0 : std::ceil(values[i] / pitch - 1e-9) * pitch;
}
Design padded_design(const Design &source) {
  Design d = source;
  d.node_pad_x.assign(d.node_x.size(), 0);
  d.node_pad_y.assign(d.node_x.size(), 0);
  for (auto &group : d.cohesion_groups) {
    if (group.areas.empty()) {
      for (int i : group.nodes) {
        group.areas.push_back(source.node_size_x[i] * source.node_size_y[i]);
      }
    }
  }
  for (int i = 0; i < count(d.node_x.size()); ++i) {
    const double x = halo(source.node_halo_x, i, d.layout.site_width);
    const double y = halo(source.node_halo_y, i, d.layout.row_height);
    if (!d.node_boxes.empty()) {
      d.node_boxes[i].xl -= x;
      d.node_boxes[i].xh -= x;
      d.node_boxes[i].yl -= y;
      d.node_boxes[i].yh -= y;
    }
    d.node_x[i] -= x;
    d.node_y[i] -= y;
    if (!d.node_legalize_anchor_x.empty()) {
      d.node_legalize_anchor_x[i] -= x;
      d.node_legalize_anchor_y[i] -= y;
    }
    d.node_pad_x[i] = x;
    d.node_pad_y[i] = y;
    d.node_size_x[i] += 2 * x;
    d.node_size_y[i] += 2 * y;
    for (int k = d.flat_node2pin_start[i]; k < d.flat_node2pin_start[i + 1];
         ++k) {
      const int p = d.flat_node2pin[k];
      d.pin_offset_x[p] += x;
      d.pin_offset_y[p] += y;
    }
  }
  for (auto &edge : d.order_edges) {
    const double a =
        edge.axis == Axis::x
            ? halo(source.node_halo_x, edge.from, d.layout.site_width)
            : halo(source.node_halo_y, edge.from, d.layout.row_height);
    const double b =
        edge.axis == Axis::x
            ? halo(source.node_halo_x, edge.to, d.layout.site_width)
            : halo(source.node_halo_y, edge.to, d.layout.row_height);
    // Preserve a relation on physical footprints under origin padding.
    edge.separation -= a + b;
  }
  d.node_halo_x.clear();
  d.node_halo_y.clear();
  return d;
}
} // namespace

namespace detail {
bool post_density_restore_pays(double sample_excess, double sample_cost,
                               double last_excess, double last_cost,
                               double stop_overflow) {
  return sample_cost > 0 &&
         sample_excess - last_excess <=
             stop_overflow * std::max(.5, last_cost / sample_cost - 1);
}
double density_price(double wirelength, double excess, double stop_overflow) {
  return wirelength * std::max(1., excess / std::max(stop_overflow, 1e-12));
}
bool post_density_wirelength_drift(double sample_cost, double cost,
                                   bool iterate_feasible, bool stopping,
                                   double convergence_tolerance) {
  return iterate_feasible || stopping
             ? sample_cost * 1.05 < cost
             : sample_cost <= cost * (1 + convergence_tolerance);
}
std::vector<MacroPullForce>
macro_pull_forces(const Design &d, const std::vector<MacroPull> &pulls,
                  const Gradient &wire, const Gradient &density,
                  double density_weight) {
  std::vector<MacroPullForce> result;
  if (pulls.empty()) {
    return result;
  }
  result.reserve(pulls.size());
  const auto pin_pull = pin_timing_strength(d);
  double reference = 0, minimum_reference = 0, length = 0;
  for (const auto &pull : pulls) {
    const int i = pull.node;
    const double pre =
        placement_preconditioner(d, i, density_weight, pin_pull);
    reference += (std::abs(wire.x[i] + density_weight * density.x[i]) +
                  std::abs(wire.y[i] + density_weight * density.y[i])) /
                 pre;
    minimum_reference += 1 / pre;
    length += std::max(d.node_size_x[i], d.node_size_y[i]);
  }
  reference = std::max(reference, minimum_reference) / pulls.size();
  length = std::max(1e-12, length / pulls.size());
  for (const auto &pull : pulls) {
    const int i = pull.node;
    const double dx = d.node_x[i] + d.node_size_x[i] / 2 - pull.x;
    const double dy = d.node_y[i] + d.node_size_y[i] / 2 - pull.y;
    // Shared default length and identical far-target cap: no per-macro size
    // in the displacement factor. Keep the same softening floor for explicit
    // lengths, including an exact-anchor pull with a tiny positive length.
    // Multiplying by pre cancels the optimizer's division.
    const double soft = std::max(1e-12, pull.length > 0 ? pull.length : length);
    const double scale = pull.weight * reference *
                         placement_preconditioner(d, i, density_weight, pin_pull) /
                         std::max(soft, std::hypot(dx, dy));
    result.push_back({i, scale * dx, scale * dy});
  }
  return result;
}
Design unpad_snapshot(const Design &snapshot, const Design &reference) {
  if (snapshot.node_pad_x.empty()) {
    return snapshot;
  }
  require(snapshot.node_x.size() == reference.node_x.size() &&
              snapshot.node_pad_x.size() == snapshot.node_x.size() &&
              snapshot.node_pad_y.size() == snapshot.node_x.size(),
          "physical snapshot reference size mismatch");
  Design physical = snapshot;
  for (int i = 0; i < count(physical.node_x.size()); ++i) {
    const double hx = snapshot.node_pad_x[i], hy = snapshot.node_pad_y[i];
    physical.node_x[i] += hx;
    physical.node_y[i] += hy;
    if (!physical.node_legalize_anchor_x.empty()) {
      physical.node_legalize_anchor_x[i] += hx;
      physical.node_legalize_anchor_y[i] += hy;
    }
    physical.node_size_x[i] -= 2 * hx;
    physical.node_size_y[i] -= 2 * hy;
    for (int k = physical.flat_node2pin_start[i];
         k < physical.flat_node2pin_start[i + 1]; ++k) {
      const int pin = physical.flat_node2pin[k];
      physical.pin_offset_x[pin] -= hx;
      physical.pin_offset_y[pin] -= hy;
    }
  }
  physical.node_halo_x = reference.node_halo_x;
  physical.node_halo_y = reference.node_halo_y;
  physical.node_pad_x.clear();
  physical.node_pad_y.clear();
  physical.node_boxes = reference.node_boxes;
  physical.order_edges = reference.order_edges;
  physical.cohesion_groups = reference.cohesion_groups;
  return physical;
}
} // namespace detail

void Design::build_maps() {
  int nodes = count(node_x.size()), pins = count(pin2node.size());
  require(!flat_net2pin_start.empty(), "missing net CSR");
  int nets = count(flat_net2pin_start.size() - 1);
  // Build into temporary arrays so a malformed design does not leave partial
  // maps.
  std::vector<int> p2n(pins, -1);
  require(flat_net2pin.size() == static_cast<size_t>(pins) &&
              flat_net2pin_start.front() == 0 &&
              flat_net2pin_start.back() == pins,
          "invalid net CSR");
  for (int n = 0; n < nets; ++n) {
    int a = flat_net2pin_start[n], b = flat_net2pin_start[n + 1];
    require(a >= 0 && a <= b && b <= pins, "nonmonotonic net CSR");
    for (int j = a; j < b; ++j) {
      int p = flat_net2pin[j];
      require(p >= 0 && p < pins && p2n[p] == -1,
              "invalid or duplicate net pin");
      p2n[p] = n;
    }
  }
  std::vector<int> start(nodes + 1), flat(pins);
  for (int i : pin2node) {
    require(i >= 0 && i < nodes, "invalid pin2node");
    ++start[i + 1];
  }
  std::partial_sum(start.begin(), start.end(), start.begin());
  auto next = start;
  for (int p = 0; p < pins; ++p) {
    flat[next[pin2node[p]]++] = p;
  }
  if (net_weights.empty()) {
    net_weights.assign(nets, 1);
  }
  if (net_mask.empty()) {
    net_mask.resize(nets);
    for (int n = 0; n < nets; ++n) {
      net_mask[n] = flat_net2pin_start[n + 1] - flat_net2pin_start[n] > 1;
    }
  }
  pin2net = std::move(p2n);
  flat_node2pin_start = std::move(start);
  flat_node2pin = std::move(flat);
}

void Design::validate() const {
  for (const auto &r : routing_exclusions)
    require(finite(r[0]) && finite(r[1]) && finite(r[2]) && finite(r[3]) &&
                r[0] < r[2] && r[1] < r[3],
            "invalid routing exclusion");
  int n = count(node_x.size()), p = count(pin2node.size()),
      nets = count(net_weights.size());
  require(num_movable >= 0 && num_movable <= n, "invalid movable count");
  const auto &l = layout;
  require(finite(l.xl) && finite(l.yl) && finite(l.xh) && finite(l.yh) &&
              l.xh > l.xl && l.yh > l.yl && finite(l.xh - l.xl) &&
              finite(l.yh - l.yl),
          "invalid core bounds");
  require(finite(l.site_width) && l.site_width > 0 && finite(l.row_height) &&
              l.row_height > 0,
          "invalid site/row pitch");
  require((l.xh - l.xl) / l.site_width < std::numeric_limits<int>::max() &&
              (l.yh - l.yl) / l.row_height < std::numeric_limits<int>::max(),
          "layout exceeds kernel site indices");
  require(aligned((l.xh - l.xl) / l.site_width) &&
              aligned((l.yh - l.yl) / l.row_height),
          "core must contain whole sites/rows");
  require(node_y.size() == node_x.size() &&
              node_size_x.size() == node_x.size() &&
              node_size_y.size() == node_x.size(),
          "node array size mismatch");
  require(node_legalize_fixed.empty() || node_legalize_fixed.size() == node_x.size(),
          "legalization hold size mismatch");
  require(node_legalize_weights.empty() ||
              node_legalize_weights.size() == node_x.size(),
          "legalization weight array size mismatch");
  require(node_legalize_last.empty() ||
              node_legalize_last.size() == node_x.size(),
          "legalization deferred array size mismatch");
  require((node_legalize_anchor_x.empty() && node_legalize_anchor_y.empty()) ||
              (node_legalize_anchor_x.size() == node_x.size() &&
               node_legalize_anchor_y.size() == node_x.size()),
          "legalization anchor array size mismatch");
  for (double weight : node_legalize_weights) {
    require(finite(weight) && weight >= 1,
            "invalid legalization displacement weight");
  }
  require((node_halo_x.empty() || node_halo_x.size() == node_x.size()) &&
              (node_halo_y.empty() || node_halo_y.size() == node_x.size()),
          "halo array size mismatch");
  require((node_pad_x.empty() || node_pad_x.size() == node_x.size()) &&
              (node_pad_y.empty() || node_pad_y.size() == node_x.size()),
          "pad array size mismatch");
  require(node_orientation.empty() || node_orientation.size() == node_x.size(),
          "orientation array size mismatch");
  require(node_orientation_fixed.empty() ||
              (node_orientation_fixed.size() == node_x.size() &&
               std::all_of(node_orientation_fixed.begin(),
                           node_orientation_fixed.end(),
                           [](auto v) { return v <= 1; })),
          "invalid frozen orientation mask");
  require(node_group_id.empty() || node_group_id.size() == node_x.size(),
          "group identity array size mismatch");
  require(node_boxes.empty() || node_boxes.size() == node_x.size(),
          "position box size mismatch");
  for (const auto *capacity :
       {&node_blocked_capacity_h, &node_blocked_capacity_v}) {
    require(capacity->empty() ||
                (capacity->size() == node_x.size() &&
                 std::all_of(capacity->begin(), capacity->end(),
                             [](double v) { return finite(v) && v >= 0; })),
            "invalid macro blocked capacity");
  }
  require(node_align_class.empty() ||
              (node_align_class.size() == node_x.size() &&
               std::all_of(node_align_class.begin(), node_align_class.end(),
                           [](int v) { return v >= -1; })),
          "invalid macro alignment classes");
  require(node_snap_class.empty() ||
              (node_snap_class.size() == node_x.size() &&
               std::all_of(node_snap_class.begin(), node_snap_class.end(),
                           [](int c) { return c >= -1; })),
          "invalid macro snap classes");
  require(node_macro.empty() || node_macro.size() == node_x.size(),
          "macro mask size mismatch");
  require(std::all_of(node_macro.begin(), node_macro.end(),
                      [](auto v) { return v <= 1; }),
          "invalid macro mask");
  require(node_placement_mask.empty() ||
              node_placement_mask.size() == node_x.size(),
          "placement mask size mismatch");
  for (int i = 0; i < n; ++i) {
    const auto mask = placement_mask(i);
    require(mask <= PlacementMask::soft, "invalid placement mask kind");
    if (mask != PlacementMask::none) {
      require(i >= num_movable && !node_macro.empty() && node_macro[i] &&
                  flat_node2pin_start.size() == node_x.size() + 1 &&
                  flat_node2pin_start[i] == flat_node2pin_start[i + 1],
              "placement masks must be fixed pinless macro geometry");
      require((node_halo_x.empty() || node_halo_x[i] == 0) &&
                  (node_halo_y.empty() || node_halo_y[i] == 0) &&
                  (node_orientation.empty() ||
                   node_orientation[i] == Orientation::N),
              "placement masks must have zero halo and N orientation");
    }
  }
  require(node_inflatable.empty() || node_inflatable.size() == node_x.size(),
          "inflation mask size mismatch");
  for (const auto &e : order_edges) {
    require(e.from >= 0 && e.from < n && e.to >= 0 && e.to < n &&
                e.from != e.to && (e.axis == Axis::x || e.axis == Axis::y) &&
                finite(e.separation) && finite(e.strength.weight) &&
                e.strength.weight >= 0,
            "invalid relative order");
  }
  for (int i = 0; i < n; ++i) {
    double w = node_size_x[i], h = node_size_y[i];
    if (!node_orientation.empty()) {
      require(valid_orientation(node_orientation[i]),
              "invalid node orientation");
      require((w > 0 && h > 0) || node_orientation[i] == Orientation::N,
              "terminal cannot be flipped");
    }
    const double hx = node_halo_x.empty() ? 0 : node_halo_x[i];
    const double hy = node_halo_y.empty() ? 0 : node_halo_y[i];
    require(finite(hx) && finite(hy) && hx >= 0 && hy >= 0,
            "invalid node halo");
    require((hx == 0 && hy == 0) || (w > 0 && h > 0),
            "halo requires a positive-area node");
    require(finite(node_x[i]) && finite(node_y[i]) && finite(w) && finite(h) &&
                w >= 0 && h >= 0 && finite(w * h),
            "nonfinite position or invalid node size");
    require(finite(node_x[i] + w) && finite(node_y[i] + h),
            "node bounds overflow");
    if (!node_boxes.empty()) {
      const auto &b = node_boxes[i];
      require(finite(b.xl) && finite(b.yl) && finite(b.xh) && finite(b.yh) &&
                  b.xl <= b.xh && b.yl <= b.yh,
              "invalid position box");
      if (i < num_movable) {
        require(std::max(l.xl, b.xl) <= std::min(l.xh - w, b.xh) &&
                    std::max(l.yl, b.yl) <= std::min(l.yh - h, b.yh),
                "position box outside core");
      }
    }
    if (!node_inflatable.empty()) {
      require(node_inflatable[i] <= 1, "invalid inflation mask");
    }
    if (i < num_movable) {
      require(w > 0 && h > 0 && w <= l.xh - l.xl && h <= l.yh - l.yl,
              "movable node does not fit core");
      // Macro legalization uses private site/row-rounded occupancy envelopes.
      // Keep the caller's physical dimensions and pin offsets unchanged.
    }
  }
  std::vector<bool> grouped(node_x.size(), false);
  require(centroid_targets.empty() ||
              centroid_targets.size() == centroid_groups.size(),
          "centroid target size mismatch");
  for (auto [x, y] : centroid_targets) {
    require(finite(x) && finite(y), "nonfinite frozen centroid target");
  }
  if (!centroid_groups.empty()) {
    require(centroid_node_area.size() == node_x.size() &&
                node_centroid_color.size() == node_x.size(),
            "centroid physical area/color metadata size mismatch");
    std::vector<bool> populated(centroid_color_names.size(), false);
    for (size_t node = 0; node < node_x.size(); ++node) {
      require(finite(centroid_node_area[node]) && centroid_node_area[node] >= 0,
              "invalid centroid physical area");
      const int c = node_centroid_color[node];
      require(c >= -1 && c < static_cast<int>(centroid_color_names.size()) &&
                  (c < 0 || centroid_node_area[node] > 0),
              "invalid centroid color identity");
      if (c >= 0) {
        populated[c] = true;
      }
    }
    for (size_t g = 0; g < centroid_groups.size(); ++g) {
      const auto &group = centroid_groups[g];
      require(group.parent >= -1 && group.parent < static_cast<int>(g) &&
                  group.family >= 0 && group.repulsion_scope >= -1,
              "invalid centroid family/parent/repulsion scope");
      require(finite(group.repulsion_area) &&
                  (group.repulsion_area == -1 || group.repulsion_area >= 0),
              "invalid centroid repulsion area");
      require(!group.nodes.empty() || !group.colors.empty(),
              "empty centroid group");
      require(
          (group.areas.empty() || group.areas.size() == group.nodes.size()) &&
              (group.offsets.empty() ||
               group.offsets.size() == group.nodes.size()),
          "centroid logical member metadata size mismatch");
      std::set<int> nodes, colors;
      for (size_t k = 0; k < group.nodes.size(); ++k) {
        const int node = group.nodes[k];
        const bool unique = nodes.insert(node).second;
        require(
            node >= 0 && node < static_cast<int>(node_x.size()) &&
                (unique || (!group.areas.empty() && !group.offsets.empty())) &&
                std::find(group.colors.begin(), group.colors.end(),
                          node_centroid_color[node]) == group.colors.end() &&
                centroid_node_area[node] > 0,
            "invalid or duplicate explicit centroid member");
        if (!group.areas.empty()) {
          require(finite(group.areas[k]) && group.areas[k] > 0,
                  "invalid centroid logical member area");
        }
        if (!group.offsets.empty()) {
          require(finite(group.offsets[k].first) &&
                      finite(group.offsets[k].second),
                  "nonfinite centroid logical member offset");
        }
      }
      for (int c : group.colors) {
        require(c >= 0 && c < static_cast<int>(centroid_color_names.size()) &&
                    colors.insert(c).second && populated[c],
                "invalid or duplicate centroid anchor color");
      }
    }
  }
  for (const auto &anchor : pair_anchors) {
    require(anchor.first >= 0 && anchor.first < num_movable &&
                anchor.second >= 0 && anchor.second < num_movable &&
                anchor.first != anchor.second && finite(anchor.weight) && anchor.weight >= 0,
            "invalid placement pair anchor");
  }
  for (const auto &group : cohesion_groups) {
    require(finite(group.weight) && group.weight >= 0,
            "invalid cohesion group weight");
    require(!group.has_target ||
                (finite(group.target_x) && finite(group.target_y) &&
                 finite(group.target_weight) && group.target_weight >= 0),
            "invalid cohesion group target");
    require(group.areas.empty() || group.areas.size() == group.nodes.size(),
            "cohesion area size mismatch");
    require(group.offsets.empty() || group.offsets.size() == group.nodes.size(),
            "cohesion offset size mismatch");
    for (size_t k = 0; k < group.nodes.size(); ++k) {
      int i = group.nodes[k];
      require(i >= 0 && i < n && (!grouped[i] || !group.offsets.empty()),
              "invalid or overlapping cohesion membership");
      if (!group.offsets.empty()) {
        require(finite(group.offsets[k].first) &&
                    finite(group.offsets[k].second),
                "invalid cohesion member offset");
      }
      grouped[i] = true;
      double a = group.areas.empty() ? node_size_x[i] * node_size_y[i]
                                     : group.areas[k];
      require(finite(a) && a > 0 && node_size_x[i] > 0 && node_size_y[i] > 0,
              "cohesion requires physical positive-area nodes");
    }
  }
  require(pin2net.size() == pin2node.size() &&
              pin_offset_x.size() == pin2node.size() &&
              pin_offset_y.size() == pin2node.size() &&
              net_mask.size() == net_weights.size(),
          "pin/net array size mismatch");
  for (int i = 0; i < p; ++i) {
    require(pin2node[i] >= 0 && pin2node[i] < n && pin2net[i] >= 0 &&
                pin2net[i] < nets,
            "invalid pin map index");
    require(finite(pin_offset_x[i]) && finite(pin_offset_y[i]),
            "nonfinite pin offset");
  }
  for (int i = 0; i < nets; ++i) {
    require(finite(net_weights[i]) && net_weights[i] >= 0 && net_mask[i] <= 1,
            "invalid net weight/mask");
  }
  csr_check(flat_net2pin, flat_net2pin_start, nets, p, pin2net);
  csr_check(flat_node2pin, flat_node2pin_start, n, p, pin2node);
  for (int i = 0; i < nets; ++i) {
    require(!net_mask[i] ||
                flat_net2pin_start[i + 1] - flat_net2pin_start[i] >= 2,
            "active net needs at least two pins");
  }
  detail::validate_pin_timing(*this);
  reservation_charge(*this);
}

double density_overflow(const Design &d, int bx, int by, double density,
                        bool scale_macro) {
  d.validate();
  require(bx > 0 && by > 0 && bx <= 4096 && by <= 4096,
          "invalid density metric bins");
  require(finite(density) && density > 0 && density <= 1,
          "invalid density metric target");
  return overflow(d, bx, by, density, scale_macro, false, 1, false);
}

double reservation_density_overflow(const Design &d, int bx, int by,
                                    double density, bool scale_macro) {
  d.validate();
  require(bx > 0 && by > 0 && bx <= 4096 && by <= 4096,
          "invalid density metric bins");
  require(finite(density) && density > 0 && density <= 1,
          "invalid density metric target");
  return overflow(d, bx, by, density, scale_macro, false, 1, true);
}
double hpwl(const Design &d) {
  d.validate();
  double wl = 0;
  for (int n = 0; n < count(d.net_weights.size()); ++n) {
    if (!d.net_mask[n]) {
      continue;
    }
    double xmin = std::numeric_limits<double>::infinity(), ymin = xmin,
           xmax = -xmin, ymax = -xmin;
    for (int j = d.flat_net2pin_start[n]; j < d.flat_net2pin_start[n + 1];
         ++j) {
      int p = d.flat_net2pin[j], i = d.pin2node[p];
      double x = d.node_x[i] + d.pin_offset_x[p],
             y = d.node_y[i] + d.pin_offset_y[p];
      xmin = std::min(xmin, x);
      xmax = std::max(xmax, x);
      ymin = std::min(ymin, y);
      ymax = std::max(ymax, y);
    }
    wl += d.net_weights[n] * (xmax - xmin + ymax - ymin);
  }
  return wl;
}

bool macros_are_legal(const Design &d, std::string *reason) {
  d.validate();
  Design macros;
  macros.layout = d.layout;
  // Retain all fixed obstacles. Movable cells are provisional and must neither
  // obstruct the macros nor require row/site legality during macro planning.
  const auto append = [&](int i) {
    macros.node_x.push_back(d.node_x[i]);
    macros.node_y.push_back(d.node_y[i]);
    macros.node_size_x.push_back(d.node_size_x[i]);
    macros.node_size_y.push_back(d.node_size_y[i]);
    macros.node_macro.push_back(d.node_macro.empty() ? 0 : d.node_macro[i]);
    macros.node_placement_mask.push_back(d.placement_mask(i));
    if (!d.node_halo_x.empty()) {
      macros.node_halo_x.push_back(d.node_halo_x[i]);
    }
    if (!d.node_halo_y.empty()) {
      macros.node_halo_y.push_back(d.node_halo_y[i]);
    }
    if (!d.node_orientation.empty()) {
      macros.node_orientation.push_back(d.node_orientation[i]);
    }
  };
  for (int i = 0; i < d.num_movable; ++i) {
    if (!d.node_macro.empty() && d.node_macro[i]) {
      append(i);
    }
  }
  macros.num_movable = macros.node_x.size();
  for (int i = d.num_movable; i < count(d.node_x.size()); ++i) {
    append(i);
  }
  macros.build_maps();
  return is_legal(macros, reason);
}

bool is_legal(const Design &d, std::string *reason) {
  if (reason) {
    reason->clear();
  }
  d.validate();
  if (has_halo(d)) {
    return is_legal(padded_design(d), reason);
  }
  const auto &l = d.layout;
  constexpr double eps = 1e-6;
  struct Interval {
    double x, end;
    int id;
  };
  std::vector<std::vector<Interval>> rows(
      static_cast<size_t>(std::round((l.yh - l.yl) / l.row_height)));
  for (int i = 0; i < count(d.node_x.size()); ++i) {
    double x = d.node_x[i], y = d.node_y[i], w = d.node_size_x[i],
           h = d.node_size_y[i];
    if (!w || !h || d.placement_mask(i) == PlacementMask::soft) {
      continue;
    }
    if (i < d.num_movable && (x < l.xl - eps || y < l.yl - eps ||
                              x + w > l.xh + eps || y + h > l.yh + eps ||
                              ((d.node_macro.empty() || !d.node_macro[i]) &&
                               (!aligned((x - l.xl) / l.site_width) ||
                                !aligned((y - l.yl) / l.row_height))))) {
      if (reason) {
        *reason = "bounds or grid: node " + std::to_string(i) +
                  " x=" + std::to_string(x) + " y=" + std::to_string(y) +
                  " site=" + std::to_string(l.site_width) +
                  " row=" + std::to_string(l.row_height);
      }
      return false;
    }
    // Fixed nodes may lie anywhere (validate() only needs finite coordinates).
    // Clamp in floating point: converting an out-of-range double to int is
    // undefined and indexed rows[INT_MIN] for a node far above the core.
    const double row_count = static_cast<double>(rows.size());
    const int first = static_cast<int>(
        std::clamp(std::floor((y - l.yl + eps) / l.row_height), 0., row_count));
    const int last = static_cast<int>(std::clamp(
        std::ceil((y + h - l.yl - eps) / l.row_height), 0., row_count));
    for (int r = first; r < last; ++r) {
      rows[r].push_back({x, x + w, i});
    }
  }
  const bool movable_macros =
      !d.node_macro.empty() &&
      std::any_of(d.node_macro.begin(), d.node_macro.begin() + d.num_movable,
                  [](auto macro) { return macro != 0; });
  for (auto &row : rows) {
    std::sort(row.begin(), row.end(), [](auto a, auto b) { return a.x < b.x; });
    if (movable_macros) {
      // Off-row macro rectangles can share a bucket without sharing physical Y.
      // Keep the usual fixed/fixed exemption, but check exact Y intersections.
      std::multimap<double, int> active, movable;
      for (const auto v : row) {
        while (!active.empty() && active.begin()->first <= v.x + eps) {
          active.erase(active.begin());
        }
        while (!movable.empty() && movable.begin()->first <= v.x + eps) {
          movable.erase(movable.begin());
        }
        const auto &candidates = v.id < d.num_movable ? active : movable;
        for (const auto &[end, other] : candidates) {
          (void)end;
          if (d.node_y[other] < d.node_y[v.id] + d.node_size_y[v.id] - eps &&
              d.node_y[v.id] < d.node_y[other] + d.node_size_y[other] - eps) {
            if (reason) {
              *reason = "overlap: node " + std::to_string(other) + "; node " +
                        std::to_string(v.id);
            }
            return false;
          }
        }
        active.emplace(v.end, v.id);
        if (v.id < d.num_movable) {
          movable.emplace(v.end, v.id);
        }
      }
      continue;
    }
    double end_all = -std::numeric_limits<double>::infinity(),
           end_movable = end_all;
    int end_all_node = -1, end_movable_node = -1;
    for (auto v : row) {
      if (v.id < d.num_movable ? v.x < end_all - eps
                               : v.x < end_movable - eps) {
        if (reason) {
          const int other =
              v.id < d.num_movable ? end_all_node : end_movable_node;
          *reason = "overlap: node " + std::to_string(other) +
                    " x=" + std::to_string(d.node_x[other]) +
                    " y=" + std::to_string(d.node_y[other]) +
                    " w=" + std::to_string(d.node_size_x[other]) +
                    " h=" + std::to_string(d.node_size_y[other]) + "; node " +
                    std::to_string(v.id) +
                    " x=" + std::to_string(d.node_x[v.id]) +
                    " y=" + std::to_string(d.node_y[v.id]) +
                    " w=" + std::to_string(d.node_size_x[v.id]) +
                    " h=" + std::to_string(d.node_size_y[v.id]);
        }
        return false;
      }
      if (v.end > end_all) {
        end_all = v.end;
        end_all_node = v.id;
      }
      if (v.id < d.num_movable && v.end > end_movable) {
        end_movable = v.end;
        end_movable_node = v.id;
      }
    }
  }
  return true;
}

const char *stage_name(PlacementStage stage) {
  switch (stage) {
  case PlacementStage::centroid_start:
    return "centroid attraction start";
  case PlacementStage::initial:
    return "initial";
  case PlacementStage::global_placement:
    return "global placement";
  case PlacementStage::legalization:
    return "legalization";
  case PlacementStage::detailed_placement:
    return "detailed placement";
  case PlacementStage::finished:
    return "finished";
  }
  return "unknown";
}

const char *route_model_name(RouteModel model) {
  switch (model) {
  case RouteModel::off:
    return "off";
  case RouteModel::rudy:
    return "rudy";
  case RouteModel::rsmt:
    return "rsmt";
  case RouteModel::automatic:
    return "auto";
  case RouteModel::external:
    return "external";
  }
  throw std::invalid_argument("invalid route model");
}
RouteModel route_model_from_name(std::string_view name) {
  for (auto model :
       {RouteModel::off, RouteModel::rudy, RouteModel::rsmt,
        RouteModel::automatic, RouteModel::external})
    if (name == route_model_name(model))
      return model;
  throw std::invalid_argument("invalid route model: " + std::string(name));
}
void validate_route_policy(const RoutePolicy &p) {
  require(finite(p.switch_overflow) && finite(p.target_overflow) &&
              p.target_overflow >= 0 &&
              p.switch_overflow >= p.target_overflow && p.hold >= 1 &&
              p.hold <= 1000 && p.degree >= 2 && p.degree <= 1000 &&
              p.accuracy >= 1 && p.accuracy <= 10 && p.probe_iterations >= 1 &&
              p.probe_iterations <= 10000,
          "invalid route switch, target, hold, degree, accuracy or probe "
          "budget");
  route_model_name(p.model);
}
bool route_latches(const RoutePolicy &p) {
  return p.model == RouteModel::automatic ||
         (p.probe && p.model == RouteModel::rudy);
}
namespace {
GpState rebind_state(const Design &design, const GpState &old,
                     const GpRebind &request) {
  require(old.signature && !old.physical.node_x.empty(),
          "GP rebind requires an initialized physical checkpoint");
  const auto &before = old.physical;
  const size_t previous = before.node_x.size(), current = design.node_x.size();
  const auto &a = before.layout;
  const auto &b = design.layout;
  require(
      a.xl == b.xl && a.yl == b.yl && a.site_width == b.site_width &&
          a.row_height == b.row_height && b.xh >= a.xh && b.yh >= a.yh,
      "GP rebind may grow the core but must preserve its origin and lattice");
  for (const auto *v : {&old.x, &old.y, &old.prev_x, &old.prev_y, &old.old_gx,
                        &old.old_gy, &old.old_ex, &old.old_ey, &old.inflation})
    require(v->size() == old.x.size() && v->size() >= previous &&
                std::all_of(v->begin(), v->end(),
                            [](double x) { return finite(x); }),
            "invalid GP rebind optimizer arrays");
  require(old.movable_holds.size() == size_t(before.num_movable),
          "invalid GP rebind holds");
  auto mapping = request.previous_node;
  if (mapping.empty()) {
    require(current == previous, "GP rebind changed nodes without a mapping");
    mapping.resize(current);
    std::iota(mapping.begin(), mapping.end(), 0);
  }
  require(mapping.size() == current, "GP rebind node mapping size mismatch");
  const auto terminal = [](const Design &d, size_t i) {
    return i >= size_t(d.num_movable) && d.node_size_x[i] == 0 &&
           d.node_size_y[i] == 0;
  };
  const auto macro = [](const Design &d, size_t i) {
    return !d.node_macro.empty() && d.node_macro[i];
  };
  std::vector<bool> seen(previous);
  auto next = old;
  next.x = design.node_x;
  next.y = design.node_y;
  next.inflation.assign(current, 1);
  next.movable_holds.assign(design.num_movable, 0);
  for (size_t i = 0; i < current; ++i) {
    const int from = mapping[i];
    require(from >= -1 && (from < 0 || size_t(from) < previous),
            "invalid GP rebind node index");
    if (from < 0) {
      require(terminal(design, i) ||
                  (i < size_t(design.num_movable) && !macro(design, i)),
              "GP rebind may only insert cells or region terminals");
      continue;
    }
    require(!seen[from] &&
                (i < size_t(design.num_movable)) ==
                    (from < before.num_movable) &&
                macro(design, i) == macro(before, from),
            "GP rebind changed or duplicated a node identity");
    seen[from] = true;
    if (from >= before.num_movable || macro(before, from)) {
      require(before.node_size_x[from] == design.node_size_x[i] &&
                  before.node_size_y[from] == design.node_size_y[i],
              "GP rebind resized a fixed node or macro");
      if (!terminal(before, from) && from >= before.num_movable) {
        const bool macro_handoff =
            request.allow_fixed_macro_move && macro(before, from) &&
            before.placement_mask(from) == PlacementMask::none &&
            design.placement_mask(i) == PlacementMask::none;
        const auto old_orientation = before.node_orientation.empty()
                                         ? Orientation::N
                                         : before.node_orientation[from];
        const auto new_orientation = design.node_orientation.empty()
                                         ? Orientation::N
                                         : design.node_orientation[i];
        require(macro_handoff || (before.node_x[from] == design.node_x[i] &&
                                  before.node_y[from] == design.node_y[i] &&
                                  old_orientation == new_orientation),
                "GP rebind moved or reoriented a fixed body");
      }
    }
    next.inflation[i] = old.inflation[from];
    if (i < size_t(design.num_movable))
      next.movable_holds[i] = old.movable_holds[from];
  }
  for (size_t i = 0; i < previous; ++i)
    require(seen[i] || terminal(before, i) ||
                (i < size_t(before.num_movable) && !macro(before, i)),
            "GP rebind removed a fixed body or macro");
  if (request.reset_routing_inflation) {
    for (int i = 0; i < design.num_movable; ++i) {
      if (!macro(design, i))
        next.inflation[i] = 1;
    }
  }
  next.x.insert(next.x.end(), old.x.begin() + previous, old.x.end());
  next.y.insert(next.y.end(), old.y.begin() + previous, old.y.end());
  next.inflation.insert(next.inflation.end(), old.inflation.begin() + previous,
                        old.inflation.end());
  next.prev_x = next.old_ex = next.x;
  next.prev_y = next.old_ey = next.y;
  next.old_gx.assign(next.x.size(), 0);
  next.old_gy.assign(next.y.size(), 0);
  next.restart = true;
  next.momentum = 1;
  next.step = 0;
  next.convergence = {};
  next.last_checkpoint = next.iteration;
  next.previous_hpwl = -1;
  next.previous_overflow = -1;
  // Its coefficient was measured against the forces of the old objective.
  next.cell_repulsion_scale = std::min(next.cell_repulsion_scale, 0.);
  next.checkpoint_invoked = false;
  next.align_pairs.clear();
  next.routing_utilization.clear();
  next.route_hold = 0;
  next.route_probe_deadline = 0;
  next.route_probed = false;
  next.route_external_last_iteration = -1;
  next.route_external_overflow = next.route_external_peak = 0;
  next.route_external_unroutable_nets = next.route_external_blocked_pins = 0;
  next.physical = design;
  next.pin_timing = design.pin_timing;
  next.density_reservations = design.density_reservations;
  next.reservation_accounting = !design.density_reservations.empty();
  next.rebound_fillers = true;
  next.filler_replenish_pending = true;
  next.filler_rounding_loss = 0;
  return next;
}
} // namespace
Result place(Design &design, const Options &options, GpState *state,
             const GpRebind *rebind) {
  design.validate();
  require(!rebind || state, "GP rebind requires a continuation destination");
  Options o = options;
  if (o.route.model == RouteModel::off) {
    o.routability = false;
  }
  if (o.automatic_bins) {
    const auto bins = detail::automatic_bins(design);
    o.bins_x = bins.first;
    o.bins_y = bins.second;
    o.automatic_bins = false;
  }
  if (o.dynamic_bins && design.node_pad_x.empty()) {
    require(o.bin_max >= 32 && o.bin_max <= 1024 &&
                std::has_single_bit(unsigned(o.bin_max)),
            "invalid dynamic bin cap");
    const auto bins = detail::dynamic_bins(design, o.target_density, o.bin_max);
    o.bins_x = bins.first;
    o.bins_y = bins.second;
  }
  // Selecting a grid must not also select different arithmetic for the same
  // grid. Retain the legacy transform through 64 bins; larger grids need the
  // fast transform regardless of whether their dimensions were explicit.
  const bool fast_density_transform = o.bins_x > 64 || o.bins_y > 64;
  if (o.gp_search.enabled && !o.schedule_iterations) {
    o.schedule_iterations = o.max_iterations;
  }
  options_check(o);
  o.magnet.validate();
  if (o.magnet.enabled) {
    require(!state && !o.magnet_runtime,
            "macro magnet requires one solve without external continuation");
    require(o.legalize, "macro magnet requires placement with legalization");
    return detail::magnet_place(design, o);
  }
  if (o.gp_search.enabled) {
    require(!state && !o.trial_tuning && o.trial_timing && o.add_fillers &&
                o.routability && o.improved_routability &&
                o.route.model == RouteModel::rsmt &&
                !o.macro_transparency.enabled() && !o.terminal_update &&
                !o.movable_update && !o.macro_pull_update &&
                o.centroid_weight == 0 && o.macro_align_weight == 0 &&
                o.macro_cell_density_weight == 0 &&
                o.macro_density_pull_weight == 0 &&
                o.local_density_jitter == 0 && o.local_density_weight > 0 &&
                o.local_density_weight <= 1 &&
                std::int64_t(o.gp_search.start) + o.gp_search.steps + 20 <=
                    o.max_iterations,
            "GP A/B search requires final fixed-macro RSMT placement, fillers, "
            "timing and settling budget");
    require(design.node_macro.empty() ||
                std::none_of(design.node_macro.begin(),
                             design.node_macro.begin() + design.num_movable,
                             [](auto v) { return v != 0; }),
            "GP A/B search cannot move macros");
  }
  if (o.checkpoint_rollback) {
    require(o.checkpoint && o.checkpoint_interval > 0 && !state &&
                !o.gp_search.enabled && !o.trial_tuning && !o.magnet_runtime &&
                !o.macro_transparency.enabled() && !o.vanished_memory &&
                !o.terminal_update && !o.movable_update &&
                !o.macro_pull_update && !o.routability &&
                !o.post_density_factor && o.local_density_weight == 0 &&
                o.centroid_weight == 0 && o.centroid_parent_weight == 0 &&
                o.centroid_align_weight == 0 && o.macro_align_weight == 0 &&
                o.macro_cell_density_weight == 0 &&
                o.macro_density_pull_weight == 0 && o.order_weight == 0 &&
                o.cohesion_weight == 0 && !o.macro_motion_observer &&
                !o.macro_step_observer,
            "GP rollback requires a fixed-footprint checkpoint solve without "
            "mutable auxiliary policies");
    require(design.node_macro.empty() ||
                std::none_of(design.node_macro.begin(),
                             design.node_macro.begin() + design.num_movable,
                             [](auto v) { return v != 0; }),
            "GP rollback cannot move macros");
  }
  if (o.trial_tuning) {
    require(state && state->signature &&
                state->iteration >=
                    std::max(220., o.vanished_memory
                                       ? memory_settled_iteration(o)
                                       : 220.),
            "GP trial requires an opaque full optimizer checkpoint");
  }
  const int aux_x = o.auxiliary_bins ? o.auxiliary_bins : o.bins_x;
  const int aux_y = o.auxiliary_bins ? o.auxiliary_bins : o.bins_y;
  require(
      finite(o.centroid_weight) && o.centroid_weight >= 0 &&
          finite(o.centroid_attraction_outside) &&
          o.centroid_attraction_outside >= 0 &&
          finite(o.centroid_repulsion_weight) &&
          o.centroid_repulsion_weight >= 0 && o.centroid_ramp > 0 &&
          (!o.centroid_repulsion_weight || o.centroid_weight > 0) &&
          finite(o.centroid_stop_overlap) && o.centroid_stop_overlap >= 0 &&
          o.centroid_stop_overlap < 1 &&
          (!o.centroid_adaptive_repulsion || o.centroid_repulsion_weight > 0),
      "invalid centroid attraction/repulsion controls");
  const bool centroids =
      o.centroid_weight > 0 && !design.centroid_groups.empty();
  const bool separate_circles = centroids && o.centroid_adaptive_repulsion;
  require(!centroids || !o.centroid_anchor_macros_only ||
              !design.centroid_targets.empty(),
          "macro-only centroid anchors require frozen targets");
  require(finite(o.centroid_align_weight) && o.centroid_align_weight >= 0 &&
              finite(o.centroid_align_sigma) && o.centroid_align_sigma >= 0 &&
              (!o.centroid_align_weight ||
               (o.centroid_weight > 0 && design.centroid_targets.empty() &&
                o.centroid_align_start >= 0 &&
                o.centroid_align_full > o.centroid_align_start)),
          "invalid centroid alignment controls");
  const bool align_centroids = centroids && o.centroid_align_weight > 0;
  require(finite(o.centroid_parent_weight) && o.centroid_parent_weight >= 0 &&
              finite(o.centroid_parent_outside) &&
              o.centroid_parent_outside >= 0 &&
              (!o.centroid_parent_weight ||
               (o.centroid_weight > 0 && design.centroid_targets.empty())),
          "invalid parent-centroid attraction controls");
  const bool parent_centroids = centroids && o.centroid_parent_weight > 0;
  require(
      !centroids || !state,
      "centroid placement requires one GP solve without external continuation");
  require(
      !(o.macro_transparency.enabled() || o.vanished_memory) || !state ||
          (o.trial_tuning && !o.macro_transparency.enabled()),
      "macro transparency requires one GP solve without external continuation");
  if (o.macro_transparency.enabled() || o.vanished_memory) {
    require(design.node_macro.empty() ||
                std::none_of(design.node_macro.begin(),
                             design.node_macro.begin() + design.num_movable,
                             [](auto value) { return value != 0; }),
            "macro transparency is final-placement only: macros must be fixed");
  }
  if (has_halo(design)) {
    Design padded = padded_design(design);
    Options control = o;
    if (o.observer) {
      control.observer = [&](const Design &snapshot, PlacementStage stage,
                             int iteration) {
        Design physical = design;
        for (int i = 0; i < physical.num_movable; ++i) {
          physical.node_x[i] =
              snapshot.node_x[i] +
              halo(design.node_halo_x, i, design.layout.site_width);
          physical.node_y[i] =
              snapshot.node_y[i] +
              halo(design.node_halo_y, i, design.layout.row_height);
        }
        if (o.checkpoint && o.checkpoint_interval > 0) {
          physical.net_weights = snapshot.net_weights;
          physical.pin_timing = snapshot.pin_timing;
          physical.pin_offset_x = snapshot.pin_offset_x;
          physical.pin_offset_y = snapshot.pin_offset_y;
          for (int i = 0; i < count(physical.node_x.size()); ++i) {
            const double hx =
                halo(design.node_halo_x, i, design.layout.site_width);
            const double hy =
                halo(design.node_halo_y, i, design.layout.row_height);
            physical.node_size_x[i] = snapshot.node_size_x[i] - 2 * hx;
            physical.node_size_y[i] = snapshot.node_size_y[i] - 2 * hy;
            for (int k = physical.flat_node2pin_start[i];
                 k < physical.flat_node2pin_start[i + 1]; ++k) {
              const int pin = physical.flat_node2pin[k];
              physical.pin_offset_x[pin] -= hx;
              physical.pin_offset_y[pin] -= hy;
            }
          }
        }
        o.observer(physical, stage, iteration);
      };
    }
    Design halo_model = design;
    const auto unpad = [&](const Design &snapshot) {
      return detail::unpad_snapshot(snapshot, halo_model);
    };
    if (o.route.model == RouteModel::external) {
      control.route_physical_snapshot =
          [&, expand = o.route_physical_snapshot](const Design &snapshot) {
            auto physical = unpad(snapshot);
            return expand ? expand(physical) : physical;
          };
    }
    if (o.trial_timing) {
      control.trial_timing = [&](const Design &snapshot) {
        return o.trial_timing(unpad(snapshot));
      };
    }
    if (o.macro_pull_update && o.macro_pull_interval > 0) {
      control.macro_pull_update = [&](const Design &snapshot, int iteration) {
        return o.macro_pull_update(unpad(snapshot), iteration);
      };
    }
    if (o.checkpoint && o.checkpoint_interval > 0) {
      if (o.observer) {
        control.observer = [&](const Design &snapshot, PlacementStage stage,
                               int iteration) {
          o.observer(unpad(snapshot), stage, iteration);
        };
      }
      control.checkpoint = [&](const Design &snapshot, int iteration) {
        auto physical = unpad(snapshot);
        auto update = o.checkpoint(physical, iteration);
        if (update.replacement) {
          // Fail on a malformed host netlist before padded_design indexes it.
          Design candidate = std::move(*update.replacement);
          candidate.validate();
          halo_model = std::move(candidate);
          update.replacement = padded_design(halo_model);
        } else {
          for (int i = 0; i < count(physical.node_x.size()); ++i) {
            const double hx =
                halo(halo_model.node_halo_x, i, design.layout.site_width);
            const double hy =
                halo(halo_model.node_halo_y, i, design.layout.row_height);
            if (!update.node_size_x.empty()) {
              update.node_size_x.at(i) += 2 * hx;
            }
            if (!update.node_size_y.empty()) {
              update.node_size_y.at(i) += 2 * hy;
            }
            for (int k = physical.flat_node2pin_start[i];
                 k < physical.flat_node2pin_start[i + 1]; ++k) {
              const int pin = physical.flat_node2pin[k];
              if (!update.pin_offset_x.empty()) {
                update.pin_offset_x.at(pin) += hx;
              }
              if (!update.pin_offset_y.empty()) {
                update.pin_offset_y.at(pin) += hy;
              }
            }
          }
        }
        return update;
      };
    }
    if (o.before_legalize) {
      control.before_legalize = [&](Design &snapshot) {
        auto physical = unpad(snapshot);
        o.before_legalize(physical);
        physical.validate();
        halo_model = std::move(physical);
        snapshot = padded_design(halo_model);
      };
    }
    if (o.after_macro_legalize) {
      control.after_macro_legalize = [&](Design &snapshot) {
        auto physical = unpad(snapshot);
        o.after_macro_legalize(physical);
        physical.validate();
        halo_model = std::move(physical);
        snapshot = padded_design(halo_model);
      };
    }
    if (o.terminal_update && o.terminal_interval > 0) {
      control.terminal_update = [&](const Design &snapshot, int iteration) {
        return o.terminal_update(unpad(snapshot), iteration);
      };
      if (o.observer) {
        control.observer = [&](const Design &snapshot, PlacementStage stage,
                               int iteration) {
          o.observer(unpad(snapshot), stage, iteration);
        };
      }
    }
    if (o.movable_update && o.movable_interval > 0) {
      control.movable_update = [&](const Design &snapshot, int iteration) {
        auto updates = o.movable_update(unpad(snapshot), iteration);
        for (auto &position : updates) {
          require(position.node >= 0 && position.node < snapshot.num_movable,
                  "invalid movable update index");
          position.x -= halo(halo_model.node_halo_x, position.node,
                             snapshot.layout.site_width);
          position.y -= halo(halo_model.node_halo_y, position.node,
                             snapshot.layout.row_height);
        }
        return updates;
      };
    }
    if (o.interact && o.interact_interval > 0) {
      // The solver works on halo-padded origins; the host sees physical ones.
      control.interact = [&](const InteractView &view) {
        std::vector<double> px(view.x, view.x + view.count),
            py(view.y, view.y + view.count);
        for (int i = 0; i < design.num_movable && i < view.count; ++i) {
          px[i] += halo(design.node_halo_x, i, design.layout.site_width);
          py[i] += halo(design.node_halo_y, i, design.layout.row_height);
        }
        auto update = o.interact(
            InteractView{&design, px.data(), py.data(), view.count,
                         view.iteration, view.first, view.finishing,
                         view.centroids, view.optimizer_identity});
        for (auto *positions : {&update.moves, &update.pins})
          for (auto &pin : *positions) {
            require(pin.node >= 0 && pin.node < design.num_movable,
                    "invalid interactive pin index");
            pin.x -=
                halo(design.node_halo_x, pin.node, design.layout.site_width);
            pin.y -=
                halo(design.node_halo_y, pin.node, design.layout.row_height);
          }
        for (auto &b : update.boxes) { // physical origin box -> padded, as the pins
          require(b.node >= 0 && b.node < design.num_movable,
                  "invalid interactive box index");
          const double hx =
              halo(design.node_halo_x, b.node, design.layout.site_width);
          const double hy =
              halo(design.node_halo_y, b.node, design.layout.row_height);
          b.box = {b.box.xl - hx, b.box.yl - hy, b.box.xh - hx, b.box.yh - hy};
        }
        for (auto &pin : update.fixed_moves) {
          // Checked here as the solver checks it: the host's reference design
          // is written below, and a refused move must leave it as it was.
          require(pin.node >= design.num_movable &&
                      pin.node < count(design.node_x.size()) &&
                      !design.node_macro.empty() &&
                      design.node_macro[pin.node] &&
                      design.placement_mask(pin.node) == PlacementMask::none &&
                      finite(pin.x) && finite(pin.y),
                  "invalid interactive fixed macro move");
          // The physical body stays inside the core; its halo may hang over
          // the edge, as it may for any fixed node. The host's reference
          // design shows the origin the solver holds: the same sum unpad()
          // returns at the end.
          const auto &l = design.layout;
          const double pin_x = std::clamp(
              pin.x, l.xl, std::max(l.xl, l.xh - design.node_size_x[pin.node]));
          const double pin_y = std::clamp(
              pin.y, l.yl, std::max(l.yl, l.yh - design.node_size_y[pin.node]));
          design.node_x[pin.node] = pin_x;
          design.node_y[pin.node] = pin_y;
          pin.x = pin_x - halo(design.node_halo_x, pin.node, l.site_width);
          pin.y = pin_y - halo(design.node_halo_y, pin.node, l.row_height);
        }
        return update;
      };
    }
    const auto result = place(padded, control, state, rebind);
    if ((o.checkpoint && o.checkpoint_interval > 0) ||
        (o.terminal_update && o.terminal_interval > 0) ||
        (o.movable_update && o.movable_interval > 0) || o.before_legalize ||
        o.after_macro_legalize) {
      design = unpad(padded);
      return result;
    }
    for (int i = 0; i < design.num_movable; ++i) {
      design.node_x[i] = padded.node_x[i] +
                         halo(design.node_halo_x, i, design.layout.site_width);
      design.node_y[i] = padded.node_y[i] +
                         halo(design.node_halo_y, i, design.layout.row_height);
    }
    return result;
  }
  GpState *destination = state;
  std::optional<GpState> rebound;
  if (rebind && state->signature) {
    rebound = rebind_state(design, *state, *rebind);
    if (rebind->restart_wirelength) {
      rebound->wirelength_epoch = rebound->iteration;
    }
    if (rebind->renormalize_density) {
      rebound->density_weight = o.initial_density_weight;
      rebound->density_initialized = false;
    }
    const auto requested_route = o.route.model;
    if (!o.routability) {
      rebound->route_model = RouteModel::off;
    } else if (requested_route != RouteModel::automatic) {
      rebound->route_model = requested_route;
    } else if (rebound->route_model == RouteModel::off ||
               rebound->route_model == RouteModel::external) {
      rebound->route_model = RouteModel::rudy;
    }
    state = &*rebound;
  } else if (state && state->signature && state->filler_replenish_pending &&
             o.max_iterations) {
    // Refilling extends optimizer arrays. Keep those edits private until the
    // entire resumed slice succeeds, just as for an immediate model rebind.
    rebound = *state;
    state = &*rebound;
  }
  GpState next;
  const bool warm = state && state->signature;
  // FNV over geometry/connectivity. Coordinates, pin offsets and weights may
  // evolve between H2D checkpoints; changing the solver topology cannot reuse
  // it.
  std::uint64_t signature = 14695981039346656037ULL;
  auto salt = [&](std::uint64_t v) {
    signature = (signature ^ v) * 1099511628211ULL;
  };
  salt(design.num_movable);
  salt(o.bins_x);
  salt(o.bins_y);
  salt(o.add_fillers);
  if (o.add_fillers) {
    if (o.filler_macro_fraction > 0) {
      salt(std::bit_cast<std::uint64_t>(o.filler_macro_fraction));
    }
    salt(std::bit_cast<std::uint64_t>(o.filler_cell_scale));
    salt(std::bit_cast<std::uint64_t>(o.filler_bin_fraction));
    salt(o.filler_max_count);
    if (o.filler_min_per_bin > 0) {
      salt(std::bit_cast<std::uint64_t>(o.filler_min_per_bin));
    }
    salt(std::bit_cast<std::uint64_t>(o.filler_area_fraction));
    if (o.filler_cell_space) {
      salt(0x63656c6c73706163ULL);
    }
  }
  if (o.dynamic_bins || o.local_density_weight || o.macro_cell_density_weight ||
      o.macro_density_pull_weight || o.auxiliary_bins) {
    salt(o.dynamic_bins);
    salt(o.bin_max);
    salt(o.auxiliary_bins);
    salt(o.local_density_bins);
    for (double v : {o.local_density_weight, o.local_density_range,
                     o.local_density_target, o.local_density_jitter}) {
      salt(std::bit_cast<std::uint64_t>(v));
    }
  }
  if (o.cell_repulsion_weight > 0) {
    salt(0x63656c6c72657075ULL);
    salt(std::bit_cast<std::uint64_t>(o.cell_repulsion_weight));
    salt(std::bit_cast<std::uint64_t>(o.cell_repulsion_reach));
    salt(std::bit_cast<std::uint64_t>(o.cell_repulsion_overflow));
  }
  if (o.macro_cell_density_weight) {
    salt(0x6d6163726f726563ULL); // long-range, stage-calibrated cell pressure
    salt(std::bit_cast<std::uint64_t>(o.macro_cell_density_weight));
    salt(std::bit_cast<std::uint64_t>(o.macro_cell_density_reach));
  }
  if (o.timing_spread_weight) {
    salt(0x74696d6573707264ULL);
    salt(std::bit_cast<std::uint64_t>(o.timing_spread_weight));
  }
  if (o.macro_density_pull_weight) {
    salt(std::bit_cast<std::uint64_t>(o.macro_density_pull_weight));
    salt(std::bit_cast<std::uint64_t>(o.macro_density_pull_range));
  }
  if (o.density_upper_bound) {
    salt(o.density_upper_bound);
  }
  if (o.min_iterations != 40) {
    salt(o.min_iterations);
  }
  if (o.post_density_factor) {
    salt(0x706f737464656e73ULL);
    salt(std::bit_cast<std::uint64_t>(o.post_density_factor));
    salt(std::bit_cast<std::uint64_t>(o.convergence_tolerance));
  }
  if (o.density_weight_seed) {
    salt(0x64656e7369747973ULL);
    salt(std::bit_cast<std::uint64_t>(*o.density_weight_seed));
  }
  if (o.hold_overflow) {
    salt(0x686f6c646f766572ULL);
  }
  if (o.fillers_in_whitespace) {
    salt(0x77686974657370ULL);
  }
  if (o.wirelength_gamma_end != 0.05) {
    salt(std::bit_cast<std::uint64_t>(o.wirelength_gamma_end));
  }
  if (o.wirelength_gamma_start != 1) {
    salt(0x67616d6d61737461ULL);
    salt(std::bit_cast<std::uint64_t>(o.wirelength_gamma_start));
  }
  if (o.vanished_memory) {
    salt(std::bit_cast<std::uint64_t>(o.vanished_memory_initial_scale));
    salt(o.vanished_memory_growth_iterations);
    salt(o.vanished_memory_start);
  }
  salt(o.seed);
  for (double v :
       {design.layout.xl, design.layout.yl, design.layout.xh, design.layout.yh,
        design.layout.site_width, design.layout.row_height, o.target_density,
        o.filler_width}) {
    salt(std::bit_cast<std::uint64_t>(v));
  }
  for (double v : design.node_size_x) {
    salt(std::bit_cast<std::uint64_t>(v));
  }
  for (double v : design.node_size_y) {
    salt(std::bit_cast<std::uint64_t>(v));
  }
  if (!design.node_orientation_fixed.empty()) {
    salt(0x7269676964666978ULL);
    for (auto fixed : design.node_orientation_fixed) {
      salt(fixed);
    }
  }
  for (int v : design.pin2node) {
    salt(v);
  }
  for (int v : design.flat_net2pin) {
    salt(v);
  }
  for (int v : design.flat_net2pin_start) {
    salt(v);
  }
  for (const auto &a : design.pair_anchors) {
    salt(a.first);
    salt(a.second);
    salt(std::bit_cast<std::uint64_t>(a.weight));
  }
  if (o.cohesion_weight > 0) {
    salt(std::bit_cast<std::uint64_t>(o.cohesion_weight));
    if (o.cohesion_auxiliary)
      salt(0x6175786c696172ULL);
    for (const auto &group : design.cohesion_groups) {
      salt(group.nodes.size());
      salt(std::bit_cast<std::uint64_t>(group.weight));
      if (group.has_target) {
        salt(0x7461726765743031ULL);
        salt(std::bit_cast<std::uint64_t>(group.target_x));
        salt(std::bit_cast<std::uint64_t>(group.target_y));
        salt(std::bit_cast<std::uint64_t>(group.target_weight));
      }
      for (int i : group.nodes) {
        salt(i);
      }
      for (double a : group.areas) {
        salt(std::bit_cast<std::uint64_t>(a));
      }
      if (!group.offsets.empty()) {
        salt(0x72696769646f6666ULL);
        for (auto [x, y] : group.offsets) {
          salt(std::bit_cast<std::uint64_t>(x));
          salt(std::bit_cast<std::uint64_t>(y));
        }
      }
    }
  }
  if (!design.routing_exclusions.empty()) {
    salt(design.routing_exclusions.size());
    for (const auto &rect : design.routing_exclusions)
      for (double edge : rect)
        salt(std::bit_cast<uint64_t>(edge));
  }
  for (auto mask : design.node_placement_mask) {
    salt(static_cast<unsigned>(mask));
  }
  if (o.fixed_macro_overlap_weight > 0) {
    salt(std::uint64_t{0x66697865646d6163});
    salt(std::bit_cast<std::uint64_t>(o.fixed_macro_overlap_weight));
    for (auto v : design.node_macro) {
      salt(v);
    }
  }
  if (o.exact_cell_density) {
    salt(std::uint64_t{0x657861637463656c});
  }
  if (o.scale_macro_density || o.exact_macro_density || o.adaptive_density ||
      o.macro_overlap_weight || o.macro_jitter || o.improved_routability) {
    salt(o.scale_macro_density);
    salt(o.exact_macro_density);
    salt(o.adaptive_density);
    salt(o.improved_routability);
    if (o.improved_routability) {
      salt(std::bit_cast<std::uint64_t>(o.route_capacity_h));
      salt(std::bit_cast<std::uint64_t>(o.route_capacity_v));
      salt(std::bit_cast<std::uint64_t>(o.route_cell_pin_capacity));
      for (const auto *values :
           {&design.node_blocked_capacity_h, &design.node_blocked_capacity_v}) {
        for (double v : *values) {
          salt(std::bit_cast<std::uint64_t>(v));
        }
      }
      for (auto v : design.node_inflatable) {
        salt(v);
      }
    }
    salt(std::bit_cast<std::uint64_t>(o.macro_overlap_weight));
    salt(std::bit_cast<std::uint64_t>(o.macro_jitter));
    for (auto m : design.node_macro) {
      salt(m);
    }
  }
  if (o.improved_routability && !o.routability_charge_compensation) {
    salt(0x524f555445434847ULL);
  }
  if (o.improved_routability && o.routability_charge_compensation &&
      o.routability_fixed_charge_level) {
    salt(0x4649584c4556454cULL);
  }
  if (o.routability && o.routability_macro_weight > 0) {
    salt(0x525544594d414352ULL);
    salt(std::bit_cast<std::uint64_t>(o.routability_macro_weight));
    salt(std::bit_cast<std::uint64_t>(o.routability_macro_range));
  }
  if (o.macro_align_weight > 0) {
    if (o.macro_align_global) {
      salt(0x5354524950414c49ULL);
    }
    salt(std::bit_cast<std::uint64_t>(o.macro_align_weight));
    salt(std::bit_cast<std::uint64_t>(o.macro_align_sigma));
    salt(std::bit_cast<std::uint64_t>(o.macro_align_overlap_boost));
    salt(o.macro_align_start);
    salt(o.macro_align_full);
    salt(o.macro_align_nearest);
    for (auto c : design.node_align_class) {
      salt(c);
    }
    for (auto m : design.node_macro) {
      salt(m);
    }
  }
  salt(static_cast<std::uint64_t>(o.route.model));
  if (o.route.model == RouteModel::external) {
    salt(o.route_external_interval);
  }
  salt(std::bit_cast<std::uint64_t>(o.route.switch_overflow));
  salt(std::bit_cast<std::uint64_t>(o.route.target_overflow));
  salt(o.route.hold);
  salt(o.route.degree);
  salt(o.route.accuracy);
  salt(o.route.probe);
  salt(o.route.probe_iterations);
  salt(bool(o.route_physical_snapshot));
  if (warm && !rebind && state->signature != signature) {
    throw std::invalid_argument("GP continuation options changed");
  }
  require(!warm || state->pin_timing == design.pin_timing,
          "GP continuation pin timing changed outside a checkpoint");
  require(!warm || state->density_reservations == design.density_reservations,
          "GP continuation density reservations changed outside a checkpoint");
  if (rebound) {
    state->signature = signature;
    if (!o.max_iterations)
      next = *state;
  }
  Result r;
  r.bins_x = o.bins_x;
  r.bins_y = o.bins_y;
  r.initial_hpwl = hpwl(design);
  Design d = design;
  Design model = design;
  int original = count(d.node_x.size());
  const bool fixed_macro_obstacles =
      !d.node_macro.empty() &&
      std::any_of(d.node_macro.begin() + d.num_movable, d.node_macro.end(),
                  [](auto m) { return m != 0; });
  const double fixed_macro_weight =
      fixed_macro_obstacles && !o.macro_transparency.always
          ? o.fixed_macro_overlap_weight
          : 0;
  if (!d.node_boxes.empty()) {
    for (int i = 0; i < d.num_movable; ++i) {
      const auto &b = d.node_boxes[i];
      d.node_x[i] = std::clamp(d.node_x[i], std::max(d.layout.xl, b.xl),
                               std::min(d.layout.xh - d.node_size_x[i], b.xh));
      d.node_y[i] = std::clamp(d.node_y[i], std::max(d.layout.yl, b.yl),
                               std::min(d.layout.yh - d.node_size_y[i], b.yh));
    }
  }
  if (o.observer) {
    o.observer(d, PlacementStage::initial,
               warm ? state->iteration : o.iteration_offset);
  }
  const auto &l = d.layout;
  const double width = l.xh - l.xl, height = l.yh - l.yl;
  double dx = width / o.bins_x, dy = height / o.bins_y;
  // A local engine owns all temporary/filler state. No global RNG or settings.
  std::mt19937 rng(o.seed);
  std::uniform_real_distribution<double> unit(0, 1);
  double area = 0, fixed_area = 0, macro_area = 0, fixed_macro_area = 0;
  for (int i = 0; i < original; ++i) {
    double a = d.node_size_x[i] * d.node_size_y[i];
    if (i < d.num_movable) {
      area += a;
      if (!d.node_macro.empty() && d.node_macro[i]) {
        macro_area += a;
      }
    } else {
      double w = std::max(0., std::min(l.xh, d.node_x[i] + d.node_size_x[i]) -
                                  std::max(l.xl, d.node_x[i]));
      double h = std::max(0., std::min(l.yh, d.node_y[i] + d.node_size_y[i]) -
                                  std::max(l.yl, d.node_y[i]));
      fixed_area += w * h;
      if (!d.node_macro.empty() && d.node_macro[i]) {
        fixed_macro_area += w * h;
      }
    }
  }
  // A supplied core may make even the requested overflow tolerance impossible.
  // For static cell solves, schedule the handoff against excess above that
  // mathematical floor. Density forces and the requested target are unchanged;
  // a handoff above the requested tolerance never certifies convergence.
  // Continuation, strict upper bounds and scheduled geometry keep their
  // contract.
  const bool allow_density_floor =
      !state && !o.density_upper_bound && !o.magnet_runtime &&
      !o.trial_tuning && !centroids && !o.movable_update &&
      !o.macro_pull_update && !o.macro_transparency.enabled() &&
      !o.vanished_memory && macro_area == 0;
  const auto excess_overflow = [&](double value, double floor) {
    return allow_density_floor && d.density_reservations.empty() &&
                   floor > o.stop_overflow + 1e-12
               ? std::max(0., value - floor)
               : value;
  };
  // Reserve physical macro bodies, not their halos or their current overlap
  // union: these bodies must eventually fit even when initial poses overlap.
  double cell_space = width * height;
  if (o.filler_cell_space) {
    for (int i = 0; i < original; ++i) {
      if (!d.node_macro.empty() && d.node_macro[i]) {
        const double px = d.node_pad_x.empty() ? 0 : d.node_pad_x[i];
        const double py = d.node_pad_y.empty() ? 0 : d.node_pad_y[i];
        cell_space -= std::max(0., d.node_size_x[i] - 2 * px) *
                      std::max(0., d.node_size_y[i] - 2 * py);
      } else if (i >= d.num_movable) {
        cell_space -=
            std::max(0., std::min(l.xh, d.node_x[i] + d.node_size_x[i]) -
                             std::max(l.xl, d.node_x[i])) *
            std::max(0., std::min(l.yh, d.node_y[i] + d.node_size_y[i]) -
                             std::max(l.yl, d.node_y[i]));
      }
    }
    cell_space = std::max(0., cell_space);
  }
  bool reservation_accounting =
      warm ? state->reservation_accounting : !d.density_reservations.empty();
  // Owners, rectangle overlap and virtual area stay fixed between reservation
  // edits. Only materialized cells change their charge during inflation.
  std::optional<ReservationCharge> fixed_reservation_charge;
  std::vector<size_t> materialized_reservations;
  const auto current_reservation_charge = [&](const std::vector<double> &inflation) {
    if (!fixed_reservation_charge) {
      fixed_reservation_charge = reservation_charge(d);
      materialized_reservations.clear();
      for (const auto &reservation : d.density_reservations)
        if (reservation.materialized_node >= 0)
          materialized_reservations.push_back(reservation.materialized_node);
    }
    auto charge = *fixed_reservation_charge;
    charge.materialized_area = 0;
    for (size_t node : materialized_reservations) {
      require(inflation.empty() ||
                  (node < inflation.size() && std::isfinite(inflation[node]) &&
                   inflation[node] >= 1),
              "invalid reservation inflation");
      charge.materialized_area += d.node_size_x[node] * d.node_size_y[node] *
                                  (inflation.empty() ? 1 : inflation[node]);
    }
    return charge;
  };
  double filler_rounding_loss = 0;
  const auto gp_start = std::chrono::steady_clock::now();
  if (d.num_movable && o.max_iterations) {
    auto active = [&](int i) { return i < d.num_movable || i >= original; };
    std::vector<int> movable_holds =
        warm ? state->movable_holds : std::vector<int>(d.num_movable, 0);
    std::vector<char> interact_pins(d.num_movable, 0); // permanent holds
    require(movable_holds.size() == size_t(d.num_movable) &&
                std::all_of(movable_holds.begin(), movable_holds.end(),
                            [](int n) { return n >= 0; }),
            "invalid GP continuation movable holds");
    const auto can_move = [&](int i) {
      return active(i) && (i >= d.num_movable ||
                           (movable_holds[i] == 0 && !interact_pins[i]));
    };
    // Area without the halo padding a place() wrapper added to node_size.
    const auto physical_area = [&](int i) {
      const double px = d.node_pad_x.empty() ? 0 : d.node_pad_x[i];
      const double py = d.node_pad_y.empty() ? 0 : d.node_pad_y[i];
      return (d.node_size_x[i] - 2 * px) * (d.node_size_y[i] - 2 * py);
    };
    auto project = [&](int i, double &x, double &y) {
      const PositionBox box =
          i < original && !d.node_boxes.empty()
              ? d.node_boxes[i]
              : PositionBox{l.xl, l.yl, l.xh - d.node_size_x[i],
                            l.yh - d.node_size_y[i]};
      x = std::clamp(x, std::max(l.xl, box.xl),
                     std::min(l.xh - d.node_size_x[i], box.xh));
      y = std::clamp(y, std::max(l.yl, box.yl),
                     std::min(l.yh - d.node_size_y[i], box.yh));
    };
    for (int i = 0; i < d.num_movable; ++i) {
      if (!warm && !o.iteration_offset && o.macro_jitter > 0 &&
          !d.node_macro.empty() && d.node_macro[i]) {
        // Index-local RNG avoids changing fillers or other nodes when a mask
        // changes.
        std::mt19937 local(o.seed ^ (0x9e3779b9U * (unsigned(i) + 1)));
        std::uniform_real_distribution<double> jitter(-o.macro_jitter,
                                                      o.macro_jitter);
        d.node_x[i] += jitter(local) * d.node_size_x[i];
        d.node_y[i] += jitter(local) * d.node_size_y[i];
      }
      if (!warm && o.local_density_weight > 0 && o.local_density_jitter > 0 &&
          (d.node_macro.empty() || !d.node_macro[i])) {
        std::mt19937 local(o.seed ^ (0x85ebca6bU * (unsigned(i) + 1)));
        std::uniform_real_distribution<double> jitter(-o.local_density_jitter,
                                                      o.local_density_jitter);
        d.node_x[i] += jitter(local) * d.node_size_x[i];
        d.node_y[i] += jitter(local) * d.node_size_y[i];
      }
      project(i, d.node_x[i], d.node_y[i]);
    }
    if (centroids) {
      r.centroid.started = true;
      if (o.observer) {
        o.observer(d, PlacementStage::centroid_start, 0);
      }
    }
    if (o.add_fillers && (!warm || rebind || state->filler_replenish_pending)) {
      double target_area =
          std::max(0., o.target_density * (width * height - fixed_area) - area +
                           reservation_charge(d).materialized_area +
                           (o.scale_macro_density
                                ? (1 - o.target_density) * macro_area
                                : 0)) *
          o.filler_area_fraction;
      if (o.filler_cell_space) {
        target_area =
            (1 - o.target_density) * cell_space * o.filler_area_fraction;
      }
      double fw = o.filler_width > 0 ? o.filler_width
                                     : area / d.num_movable / l.row_height;
      double fh = l.row_height;
      if (o.filler_macro_fraction > 0) {
        double smallest_area = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < d.node_x.size(); ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            continue;
          }
          const double w = d.node_size_x[i] -
                           (d.node_pad_x.empty() ? 0 : 2 * d.node_pad_x[i]);
          const double h = d.node_size_y[i] -
                           (d.node_pad_y.empty() ? 0 : 2 * d.node_pad_y[i]);
          if (w > 0 && h > 0 && w * h < smallest_area) {
            smallest_area = w * h;
            fw = o.filler_macro_fraction * w;
            fh = o.filler_macro_fraction * h;
          }
        }
        require(finite(smallest_area),
                "macro-sized fillers require a physical macro");
      } else if (o.filler_width == 0) {
        // Use the central 90% of real standard-cell dimensions, independently
        // on each axis. SRAM area must not turn virtual particles into long
        // row-height strips, including with no count guard.
        std::vector<double> widths, heights;
        for (int i = 0; i < d.num_movable; ++i) {
          if ((d.node_macro.empty() || !d.node_macro[i]) &&
              d.node_size_x[i] > 0 && d.node_size_y[i] > 0) {
            widths.push_back(d.node_size_x[i]);
            heights.push_back(d.node_size_y[i]);
          }
        }
        const auto trimmed_mean = [](std::vector<double> &v) {
          std::sort(v.begin(), v.end());
          const size_t trim = v.size() / 20;
          return std::accumulate(v.begin() + trim, v.end() - trim, 0.) /
                 (v.size() - 2 * trim);
        };
        if (!widths.empty()) {
          fw = o.filler_cell_scale * trimmed_mean(widths);
          fh = o.filler_cell_scale * trimmed_mean(heights);
        }
      }
      // Macro-stage particles intentionally bypass the cell-resolution bin
      // cap. Their entire footprint remains private density charge.
      const double max_fw = o.filler_macro_fraction > 0
                                ? width
                                : std::min(width, dx * o.filler_bin_fraction);
      const double max_fh = o.filler_macro_fraction > 0
                                ? height
                                : std::min(height, dy * o.filler_bin_fraction);
      fw = std::clamp(fw, l.site_width, std::max(l.site_width, max_fw));
      fh = std::clamp(fh, l.row_height, std::max(l.row_height, max_fh));
      // The charge that an empty bin gets.
      const double bin_charge =
          (o.filler_cell_space ? 1 - o.target_density : o.target_density) * dx *
          dy * o.filler_area_fraction;
      const double most_fillers = std::max(
          double(o.filler_max_count),
          bin_charge > 0
              ? std::ceil(o.filler_min_per_bin * target_area / bin_charge)
              : 0.);
      if (o.filler_max_count > 0 && target_area > fw * fh * most_fillers) {
        r.filler_count_limited = true;
        const double scale = std::sqrt(target_area / (fw * fh * most_fillers));
        fw = std::min(width, fw * scale);
        fh = std::min(height, fh * scale);
        // Compensate if one dimension hit the outline before the other.
        fw = std::min(width, std::max(fw, target_area / (fh * most_fillers)));
        fh = std::min(height, std::max(fh, target_area / (fw * most_fillers)));
      }
      if (o.magnet_runtime) {
        // Contraction preserves padded macro area, but changes node count.
        // Keep the first solve's particle geometry rather than changing its
        // charge/discretization just because two nodes became one.
        if (o.magnet_runtime->filler_width > 0) {
          fw = o.magnet_runtime->filler_width;
          fh = o.magnet_runtime->filler_height;
        } else {
          o.magnet_runtime->filler_width = fw;
          o.magnet_runtime->filler_height = fh;
        }
      }
      // Explicit model rebinding retains existing particles but replenishes
      // their discretization when an expanded core needs more whitespace
      // charge. A nearly full initial core must not leave every later solve
      // with a handful of disproportionately charged particles.
      const size_t retained =
          warm ? state->x.size() - state->physical.node_x.size() : 0;
      if (retained) {
        fw = state->filler_size_x;
        fh = state->filler_size_y;
        require(fw > 0 && fh > 0 && fw <= width && fh <= height,
                "GP continuation fillers do not fit the requested model");
      }
      double desired = std::floor(target_area / (fw * fh));
      if (o.filler_max_count > 0) {
        desired = std::min(desired, most_fillers);
      }
      desired = std::max(desired, double(retained));
      require(desired <= double(std::numeric_limits<int>::max() - original),
              "filler index capacity exceeded; configure filler size or an "
              "explicit count guard");
      int fillers = desired;
      r.filler_count = fillers;
      r.filler_area = fillers * fw * fh;
      filler_rounding_loss =
          warm ? 0 : std::max(0., target_area - r.filler_area);
      r.filler_size_x = fw;
      r.filler_size_y = fh;
      // fillers_in_whitespace: cumulative free capacity per bin (target density
      // area minus the real nodes' overlap), sampled bin by bin
      std::vector<double> room;
      if (o.fillers_in_whitespace && fillers > 0) {
        const int bx = o.bins_x, by = o.bins_y;
        std::vector<double> used(size_t(bx) * by, 0);
        for (int i = 0; i < original; ++i) {
          const double x0 = d.node_x[i], x1 = x0 + d.node_size_x[i];
          const double y0 = d.node_y[i], y1 = y0 + d.node_size_y[i];
          const int ix0 = std::clamp(int((x0 - l.xl) / dx), 0, bx - 1);
          const int ix1 = std::clamp(int((x1 - l.xl) / dx), 0, bx - 1);
          const int iy0 = std::clamp(int((y0 - l.yl) / dy), 0, by - 1);
          const int iy1 = std::clamp(int((y1 - l.yl) / dy), 0, by - 1);
          for (int iy = iy0; iy <= iy1; ++iy) {
            const double oy = std::min(y1, l.yl + (iy + 1) * dy) -
                              std::max(y0, l.yl + iy * dy);
            for (int ix = ix0; ix <= ix1; ++ix) {
              const double ox = std::min(x1, l.xl + (ix + 1) * dx) -
                                std::max(x0, l.xl + ix * dx);
              used[size_t(iy) * bx + ix] += std::max(0., ox) * std::max(0., oy);
            }
          }
        }
        room.resize(used.size());
        double sum = 0;
        for (size_t k = 0; k < used.size(); ++k) {
          sum += std::max(0., o.target_density * dx * dy - used[k]);
          room[k] = sum;
        }
        if (sum <= 0) {
          room.clear();
        }
      }
      for (size_t i = 0; i < retained; ++i) {
        d.node_x.push_back(state->x[size_t(original) + i]);
        d.node_y.push_back(state->y[size_t(original) + i]);
        d.node_size_x.push_back(fw);
        d.node_size_y.push_back(fh);
      }
      if (warm) {
        // New particles are reproducible for this retained prefix and never
        // perturb the original cold-start random stream.
        rng.seed(o.seed ^ (0x9e3779b9U * (unsigned(retained) + 1)));
      }
      for (int i = int(retained); i < fillers; ++i) {
        if (!room.empty()) {
          const auto k = size_t(std::upper_bound(room.begin(), room.end(),
                                                 unit(rng) * room.back()) -
                                room.begin());
          const size_t bin = std::min(k, room.size() - 1);
          const double cx = l.xl + (bin % o.bins_x + unit(rng)) * dx;
          const double cy = l.yl + (bin / o.bins_x + unit(rng)) * dy;
          d.node_x.push_back(std::clamp(cx - fw / 2, l.xl, l.xl + width - fw));
          d.node_y.push_back(std::clamp(cy - fh / 2, l.yl, l.yl + height - fh));
        } else {
          d.node_x.push_back(l.xl + unit(rng) * (width - fw));
          d.node_y.push_back(l.yl + unit(rng) * (height - fh));
        }
        d.node_size_x.push_back(fw);
        d.node_size_y.push_back(fh);
      }
      d.build_maps();
      if (warm) {
        for (size_t i = state->x.size(); i < d.node_x.size(); ++i) {
          for (auto *values : {&state->x, &state->prev_x, &state->old_ex})
            values->push_back(d.node_x[i]);
          for (auto *values : {&state->y, &state->prev_y, &state->old_ey})
            values->push_back(d.node_y[i]);
          state->old_gx.push_back(0);
          state->old_gy.push_back(0);
          state->inflation.push_back(1);
        }
        state->filler_size_x = fw;
        state->filler_size_y = fh;
        state->filler_rounding_loss = 0;
      }
    } else if (warm) {
      const size_t previous = state->physical.node_x.size();
      require(state->x.size() >= previous && state->filler_size_x >= 0 &&
                  state->filler_size_y >= 0,
              "invalid GP continuation filler geometry");
      const size_t fillers = state->x.size() - previous;
      require(!fillers ||
                  (o.add_fillers && state->filler_size_x > 0 &&
                   state->filler_size_y > 0 && state->filler_size_x <= width &&
                   state->filler_size_y <= height),
              "GP continuation fillers do not fit the requested model");
      r.filler_count = count(fillers);
      r.filler_size_x = state->filler_size_x;
      r.filler_size_y = state->filler_size_y;
      r.filler_area = fillers * r.filler_size_x * r.filler_size_y;
      filler_rounding_loss = state->filler_rounding_loss;
      for (size_t i = previous; i < state->x.size(); ++i) {
        d.node_x.push_back(state->x[i]);
        d.node_y.push_back(state->y[i]);
        d.node_size_x.push_back(r.filler_size_x);
        d.node_size_y.push_back(r.filler_size_y);
      }
      d.build_maps();
    }
    int n = count(d.node_x.size());
    if (warm) {
      for (const auto *a :
           {&state->x, &state->y, &state->prev_x, &state->prev_y,
            &state->old_gx, &state->old_gy, &state->old_ex, &state->old_ey,
            &state->inflation}) {
        require(a->size() == static_cast<size_t>(n) &&
                    std::all_of(a->begin(), a->end(),
                                [](double v) { return finite(v); }),
                "invalid GP continuation arrays");
      }
      require(state->iteration >= 0 && state->wirelength_epoch >= 0 &&
                  state->wirelength_epoch <= state->iteration &&
                  state->route_external_last_iteration >= -1 &&
                  state->route_external_last_iteration < state->iteration &&
                  finite(state->route_external_overflow) &&
                  state->route_external_overflow >= 0 &&
                  finite(state->route_external_peak) &&
                  state->route_external_peak >= 0 &&
                  state->route_external_unroutable_nets >= 0 &&
                  state->route_external_blocked_pins >= 0 &&
                  finite(state->density_weight) && state->density_weight > 0 &&
                  finite(state->momentum) && state->momentum >= 1 &&
                  finite(state->step) && state->step >= 0,
              "invalid GP continuation scalars");
    }
    std::vector<double> inflation(n, 1);
    if (warm) {
      inflation = state->inflation;
    }
    // Refresh only when weights/connectivity change, not on every GP step.
    // The maximum protects a critical branch even if other incident nets have
    // slack. Masked nets, macros, fixed nodes and virtual fillers do not enter.
    const auto make_spread_mobility = [&] {
      std::vector<double> mobility;
      r.timing_spread_cells = 0;
      r.timing_spread_min_mobility = 1;
      if (o.timing_spread_weight == 0) {
        return mobility;
      }
      mobility.assign(n, 1);
      for (int i = 0; i < d.num_movable; ++i) {
        if (!d.node_macro.empty() && d.node_macro[i]) {
          continue;
        }
        double weight = 1;
        for (int k = d.flat_node2pin_start[i]; k < d.flat_node2pin_start[i + 1];
             ++k) {
          const int net = d.pin2net[d.flat_node2pin[k]];
          if (d.net_mask[net]) {
            weight = std::max(weight, d.net_weights[net]);
          }
        }
        mobility[i] =
            1 - o.timing_spread_weight + o.timing_spread_weight / weight;
        if (mobility[i] < 1) {
          ++r.timing_spread_cells;
          r.timing_spread_min_mobility =
              std::min(r.timing_spread_min_mobility, mobility[i]);
        }
      }
      return mobility;
    };
    auto spread_mobility = make_spread_mobility();
    std::vector<double> sx(n), sy(n), ox(n), oy(n), ratio(n);
    std::vector<double> margin_base_sx, margin_base_sy;
    std::vector<bool> margin_applied;
    const auto sharp = [&](int i) {
      return (i < d.num_movable && o.exact_cell_density &&
              (d.node_macro.empty() || !d.node_macro[i])) ||
             (i < original && o.exact_macro_density && !d.node_macro.empty() &&
              d.node_macro[i]);
    };
    for (int i = 0; i < n; ++i) {
      sx[i] = active(i) && !sharp(i)
                  ? std::max(d.node_size_x[i], std::sqrt(2.) * dx)
                  : d.node_size_x[i];
      sy[i] = active(i) && !sharp(i)
                  ? std::max(d.node_size_y[i], std::sqrt(2.) * dy)
                  : d.node_size_y[i];
      ox[i] = (d.node_size_x[i] - sx[i]) / 2;
      oy[i] = (d.node_size_y[i] - sy[i]) / 2;
      ratio[i] = sx[i] * sy[i] != 0
                     ? d.node_size_x[i] * d.node_size_y[i] / (sx[i] * sy[i])
                     : 0;
      if (!active(i) || (o.scale_macro_density && i < original &&
                         !d.node_macro.empty() && d.node_macro[i])) {
        ratio[i] *= o.target_density;
      }
    }
    PoissonSolver solver(o.bins_x, o.bins_y, width, height,
                         fast_density_transform, 0, o.num_threads);
    std::unique_ptr<detail::LocalDensity> local_density;
    std::unique_ptr<detail::LocalDensity> macro_cell_density;
    double macro_cell_scale = -1;
    double cell_repulsion_scale = warm ? state->cell_repulsion_scale : -1;
    // A solve that settles an already spread placement (hold_overflow: region
    // refinement, area resume) has no clumped start to wait out.
    if (cell_repulsion_scale < 0 &&
        (o.hold_overflow || o.cell_repulsion_overflow >= 1)) {
      cell_repulsion_scale = 0;
    }
    const auto rebuild_macro_cell_density = [&] {
      if (o.macro_cell_density_weight <= 0) {
        return;
      }
      const double reach = detail::macro_cell_screening_length(
          model, o.macro_cell_density_reach);
      r.macro_cell_density_screening_length = reach;
      const double pitch = std::sqrt(width * height) / o.local_density_bins;
      macro_cell_density = std::make_unique<detail::LocalDensity>(
          model, o.local_density_bins, std::max(reach / pitch, 1e-12),
          o.target_density, o.num_threads);
      macro_cell_scale = -1;
    };
    rebuild_macro_cell_density();

    const double local_target =
        o.local_density_target < 0 ? o.target_density : o.local_density_target;
    if (o.local_density_weight > 0 || o.macro_cell_density_weight > 0 ||
        o.macro_density_pull_weight > 0) {
      // The local field is stateless (rebuilt from positions every step and calibrated against the ordinary force),
      // and its settings are in the solver signature, so a continuation slice may carry it like a fresh solve.
      local_density = std::make_unique<detail::LocalDensity>(
          model, o.local_density_bins, o.local_density_range, local_target,
          o.num_threads);
    }
    std::vector<double> map, fx, fy, reserved_map;
    bool reservation_map_dirty = true;
    auto x = d.node_x, y = d.node_y, prev_x = x, prev_y = y;
    std::vector<double> old_gx(n), old_gy(n), old_ex(n), old_ey(n);
    double density_weight =
               o.density_weight_seed.value_or(o.initial_density_weight),
           t = 1, alpha = 0;
    double held_overflow = -1; // hold_overflow: the overflow to keep
    bool density_initialized =
        warm ? state->density_initialized
             : (o.density_weight_seed.has_value() ||
                (o.magnet_runtime && o.magnet_runtime->density_initialized));
    const int offset = warm ? state->iteration : o.iteration_offset;
    int wirelength_epoch = warm ? state->wirelength_epoch : 0;
    double previous_overflow = warm ? state->previous_overflow : -1;
    int macro_pull_changed =
        o.magnet_runtime ? o.magnet_runtime->macro_pull_changed : -1;
    double previous_hpwl = warm ? state->previous_hpwl : r.initial_hpwl;
    double route_overflow = 0, inflated_ratio = 1;
    const auto *rigid_route = o.magnet_runtime && o.magnet_runtime->routing
                                  ? &*o.magnet_runtime->routing
                                  : nullptr;
    const bool cycling = o.macro_transparency.cycles > 0;
    const auto transparency_end =
        std::int64_t(o.macro_transparency.warmup) +
        2 * std::int64_t(o.macro_transparency.period) *
            o.macro_transparency.cycles;
    bool transparent = false;
    double exclusion_scale = 1;
    // An explicit RSMT model starts there; the rest start on RUDY (automatic
    // latches later).
    const auto requested_route = o.route.model;
    RouteModel active_route = warm          ? state->route_model
                              : rigid_route ? rigid_route->model
                              : requested_route == RouteModel::rsmt
                                  ? requested_route
                                  : RouteModel::rudy;
    // A host can switch the route provider during an explicit physical rebind.
    // The previous estimator must not hide the external request (or survive
    // after switching back to a native model).
    if (requested_route == RouteModel::external ||
        active_route == RouteModel::external) {
      active_route = requested_route == RouteModel::automatic ? RouteModel::rudy
                                                              : requested_route;
    }
    if (!o.routability) {
      active_route = RouteModel::off;
    }
    int route_hold = warm ? state->route_hold : 0;
    int external_last = warm && active_route == RouteModel::external &&
                                state->route_model == RouteModel::external
                            ? state->route_external_last_iteration
                            : -1;
    if (active_route == RouteModel::external && external_last >= 0) {
      route_overflow = state->route_external_overflow;
    } else if (active_route == RouteModel::external) {
      route_hold = 0;
    }
    int probe_deadline = warm          ? state->route_probe_deadline
                         : rigid_route ? rigid_route->probe_deadline
                                       : 0;
    if (warm)
      copy_route_switch(r, *state);
    else if (rigid_route)
      copy_route_switch(r, *rigid_route);
    double route_sample_seconds = 0, route_peak_utilization = 0;
    if (external_last >= 0)
      route_peak_utilization = state->route_external_peak;
    bool route_sampled = false;
    int route_blocked_pins = 0, route_unroutable_nets = 0, route_calls = 0;
    if (external_last >= 0) {
      route_blocked_pins = state->route_external_blocked_pins;
      route_unroutable_nets = state->route_external_unroutable_nets;
    }
    double route_rudy_seconds = 0, route_rsmt_seconds = 0,
           route_external_seconds = 0;
    r.route_model = active_route;
    auto measure_route = [&](const Design &physical, RouteModel route_model,
                             bool record_history = true) {
      const auto started = std::chrono::steady_clock::now();
      RudyOptions route_options{aux_x,
                                aux_y,
                                o.route_capacity_h,
                                o.route_capacity_v,
                                o.improved_routability,
                                o.improved_routability};
      route_options.model =
          route_model == RouteModel::rsmt ? RudyModel::rsmt : RudyModel::bbox;
      route_options.degree = o.route.degree;
      route_options.accuracy = o.route.accuracy;
      route_options.initialize = o.route_initialize;
      route_options.fixed_macro_scale = exclusion_scale;
      route_options.cell_pin_capacity = o.route_cell_pin_capacity;
      if (transparent) {
        route_options.macro_blockages = false;
        route_options.pin_access = false;
      }
      std::optional<Design> expanded;
      if (o.route_physical_snapshot)
        expanded = o.route_physical_snapshot(physical);
      auto result =
          route_model == RouteModel::external
              ? o.route_external(expanded ? *expanded : physical, aux_x, aux_y)
              : rudy(expanded ? *expanded : physical, route_options);
      if (route_model == RouteModel::external)
        validate_external_route(result, aux_x, aux_y);
      const double seconds = std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - started)
                                 .count();
      r.rudy_seconds += seconds;
      ++r.rudy_calls;
      if (route_model == RouteModel::external) {
        r.route_external_seconds += seconds;
        ++r.route_external_calls;
      }
      // Trial scores have their own trace. Do not let a losing candidate
      // overwrite the selected trajectory's most recent routing sample.
      if (record_history) {
        route_sample_seconds += seconds;
        ++route_calls;
        route_sampled = true;
        if (route_model == RouteModel::external) {
          route_external_seconds += seconds;
        } else if (route_model == RouteModel::rsmt) {
          route_rsmt_seconds += seconds;
        } else {
          route_rudy_seconds += seconds;
        }
        route_blocked_pins = result.blocked_pins;
        route_unroutable_nets = result.unroutable_nets;
      }
      return result;
    };
    auto latch_route = [&](const Design &physical, RudyResult old,
                           int iteration) {
      auto result = measure_route(physical, RouteModel::rsmt);
      r.route_switch_iteration = iteration;
      r.route_switch_rudy = old.overflow;
      r.route_switch_rsmt = result.overflow;
      active_route = r.route_model = RouteModel::rsmt;
      return result;
    };
    auto estimate_route = [&](const Design &physical, int iteration) {
      auto result = measure_route(physical, active_route);
      if (active_route == RouteModel::external) {
        external_last = iteration - 1;
        route_hold = result.overflow <= o.route.target_overflow &&
                             result.unroutable_nets == 0 &&
                             result.blocked_pins == 0
                         ? route_hold + 1
                         : 0;
      }
      if (active_route == RouteModel::rudy &&
          o.route.model == RouteModel::automatic) {
        route_hold =
            result.overflow <= o.route.switch_overflow ? route_hold + 1 : 0;
        if (route_hold >= o.route.hold) {
          result = latch_route(physical, std::move(result), iteration);
        }
      }
      route_peak_utilization = result.max_utilization;
      return result;
    };
    const auto invalidate_external_route = [&] {
      if (active_route == RouteModel::external) {
        external_last = -1;
        route_hold = 0;
      }
    };
    auto route_history = [&](GpSample &sample) {
      sample.route_blocked_pins = route_blocked_pins;
      sample.route_unroutable_nets = route_unroutable_nets;
      sample.route_peak_utilization = route_peak_utilization;
      sample.route_calls = route_calls;
      sample.route_rudy_seconds = route_rudy_seconds;
      sample.route_rsmt_seconds = route_rsmt_seconds;
      sample.route_external_seconds = route_external_seconds;
      sample.route_probe_overflow = r.route_probe_overflow;
      route_calls = 0;
      route_rudy_seconds = route_rsmt_seconds = 0;
      route_external_seconds = 0;
      sample.route_model = active_route;
      sample.route_sampled = route_sampled;
      sample.route_seconds = route_sample_seconds;
      sample.route_switch_iteration = r.route_switch_iteration;
      sample.route_switch_rudy = r.route_switch_rudy;
      sample.route_switch_rsmt = r.route_switch_rsmt;
      sample.route_probe = r.route_probed;
      sample.route_bins = aux_x * aux_y;
      route_sample_seconds = 0;
      route_sampled = false;
    };

    const bool macro_routing =
        o.routability && o.improved_routability &&
        o.routability_macro_weight > 0 && !d.node_macro.empty() &&
        std::any_of(d.node_macro.begin(), d.node_macro.begin() + d.num_movable,
                    [](auto macro) { return macro != 0; });
    auto routing_utilization =
        warm ? state->routing_utilization : std::vector<double>{};
    require(
        routing_utilization.empty() ||
            (routing_utilization.size() == size_t(aux_x * aux_y) &&
             std::all_of(routing_utilization.begin(), routing_utilization.end(),
                         [](double u) { return finite(u) && u >= 0; })),
        "invalid GP routing continuation");
    double macro_routing_force = 0, macro_routing_force_peak = 0;
    std::uint64_t macro_routing_channels = 0, macro_routing_channels_peak = 0;
    // With a soft upper bound, density pressure may overshoot a better feasible
    // placement while waiting for the minimum iteration window. Preserve that
    // placement for a static solve, without changing continuation/checkpoint
    // state or any of the classic density path.
    const bool keep_feasible =
        o.density_upper_bound && !state && !o.magnet_runtime && !o.checkpoint &&
        !centroids && !(o.order_weight > 0 && !design.order_edges.empty()) &&
        !o.macro_align_weight && !macro_routing &&
        !(o.macro_pull_update && o.macro_pull_interval > 0);
    double best_feasible_hpwl = std::numeric_limits<double>::infinity();
    std::vector<MacroPull> macro_pulls = o.magnet_runtime
                                             ? o.magnet_runtime->macro_pulls
                                             : std::vector<MacroPull>{};
    std::vector<double> best_feasible_x, best_feasible_y;
    int best_feasible_iteration = 0;
    // Runaway guard: when the target density is infeasible for the fixed
    // geometry (blocked area the overflow floor does not see), the density
    // weight grows without bound and drags the iterate far from the best
    // spread it already reached (vortex with 5 um macro halos: overflow 0.13
    // at 1.75M um HPWL, then 0.30 at 101M um and a weight of 1e6). With no
    // density-feasible sample to fall back on, keep the least-overflow sample
    // and return it instead of the runaway. Only for a static solve whose
    // trajectory nothing outside observes (as the feasible record above).
    // Timing checkpoints may reweight nets mid-solve; the least-overflow
    // coordinates stay a valid pose for the same cells (checked at restore).
    const bool guard_runaway = !state && !o.magnet_runtime && !o.trial_tuning &&
                               !o.interact && !centroids;
    std::vector<double> least_x, least_y;
    double least_overflow = std::numeric_limits<double>::infinity();
    double least_hpwl = 0, least_weight = 0;
    int least_iteration = 0;
    bool runaway = false;
    // The best trade of wirelength against density on the way. A density that
    // stalls just above its target keeps raising the weight, which spreads all
    // cells for the last percent (a small core around five memories: overflow
    // 0.11 at 61k um HPWL, then 0.06 at 330k um). Once the iterate costs a
    // quarter more than this sample under eight times its weight, stop and
    // return the sample. Otherwise it only replaces a result that costs as much
    // more. When the best trade meets the target, the drift from it is up to
    // the post-density record below.
    struct TradeSample {
      std::vector<double> x, y;
      double price = std::numeric_limits<double>::infinity();
      double excess = 0, overflow = 0, density_weight = 0;
      int iteration = 0;
    } trade;
    constexpr double overpriced_ratio = 1.25, overpriced_weight = 8;
    bool overpriced = false;
    // runaway_plateau_samples: samples since the overflow last fell by 1%.
    double plateau_overflow = std::numeric_limits<double>::infinity();
    int plateau_samples = 0;
    // Post-density continuation record (see Options::post_density_patience):
    // the feasible samples with the least wirelength and the least routing
    // violation, and the anchors that define meaningful progress. Restoring
    // raw coordinates is only meaningful while nothing outside this call
    // observes the trajectory and the post-feasibility objective is
    // wirelength plus density/routing continuation; macro-stage alignment and
    // centroid objectives, relative order and cohesion are not measured by the
    // selection cost.
    struct PostDensitySample {
      std::vector<double> x, y;
      double cost = 0, violation = 0, density_weight = 0, excess = 0;
      int iteration = 0;
    };
    struct PostDensityRecord {
      PostDensitySample shortest, least_violation;
      double anchor_cost = std::numeric_limits<double>::infinity();
      double anchor_violation = std::numeric_limits<double>::infinity();
      int improved = 0;
      RouteModel model = RouteModel::off;
      bool empty() const { return !shortest.iteration; }
    } post_best;
    const bool track_post_density =
        o.post_density_factor > 0 && o.post_density_patience > 0 && !state &&
        !o.magnet_runtime && !o.trial_tuning && !centroids &&
        !o.macro_align_weight && !(o.cohesion_weight && !o.cohesion_auxiliary) &&
        !(o.order_weight > 0 && !design.order_edges.empty());
    // A routing estimate is noisy: violations within 5% (+1e-3) tie.
    const auto route_band = [](double v) { return .05 * v + 1e-3; };
    // A retained sample replaces an iterate (cost, violation, feasible) only
    // when the iterate drifted from it: no better routed, and wirelength
    // longer by a material 5% (legalization moves cells by more than the
    // convergence tolerance, so smaller differences are noise there), or
    // density-infeasible without being shorter or better routed. Among the
    // samples that qualify, the shortest one wins.
    //
    // Restoring (`excess` set: the iterate's density overflow beyond the
    // floor) also requires the sample's overflow to be close to the
    // iterate's (detail::post_density_restore_pays): within half the
    // feasibility threshold, or a larger gap paid for by the wirelength the
    // sample saves (one stop_overflow per 100% of wirelength). A runaway that
    // doubled the wirelength restores any feasible sample; a moderate drift
    // that bought a much better spread keeps the iterate.
    //
    // Stopping (no `excess`) always requires the material wirelength drift
    // (detail::post_density_wirelength_drift): a density-infeasible iterate
    // within 5% of a feasible sample may still settle into a feasible point
    // no retained sample replaces, so the continuation runs on; once it is
    // materially longer, reaching feasibility only adds wirelength and every
    // point it can reach is replaced anyway.
    const auto drifted_from = [&](double cost, double violation, bool feasible,
                                  int iteration,
                                  std::optional<double> excess = {}) {
      PostDensitySample *chosen = nullptr;
      for (auto *c : {&post_best.shortest, &post_best.least_violation}) {
        if (!c->iteration || c->iteration == iteration ||
            c->violation > violation + route_band(violation)) {
          continue;
        }
        if (excess && !detail::post_density_restore_pays(
                          c->excess, c->cost, *excess, cost, o.stop_overflow)) {
          continue;
        }
        const bool beats = detail::post_density_wirelength_drift(
            c->cost, cost, feasible, !excess, o.convergence_tolerance);
        if (beats && (!chosen || c->cost < chosen->cost)) {
          chosen = c;
        }
      }
      return chosen;
    };
    // What the retained samples are compared by: the wirelength and what the
    // host adds to it. A solve that pulls critical pins together makes other
    // nets longer on purpose, and after the density target it can lose that
    // gain again, so the pull counts like the nets it competes with.
    const auto selection_cost_of = [&](Design &physical, double length) {
      physical.pin_timing = d.pin_timing;
      return length + detail::pin_timing_length(physical) +
             (fixed_macro_weight > 0
                  ? detail::fixed_macro_overlap(physical, o.bins_x, o.bins_y,
                                                fixed_macro_weight)
                        .value
                  : 0);
    };
    // A saved point belongs to the objective, netlist and routing model it was
    // measured under; every reset of the classic feasible point resets both.
    const auto forget_feasible = [&] {
      best_feasible_x.clear();
      best_feasible_y.clear();
      best_feasible_hpwl = std::numeric_limits<double>::infinity();
      post_best = {};
    };
    bool restart = o.trial_tuning.has_value() || (warm && state->restart);
    int last_checkpoint = warm ? state->last_checkpoint : -1;
    bool movable_updates_retired = warm && state->movable_updates_retired;
    bool movable_updates_active =
        o.movable_update && o.movable_interval > 0 && !movable_updates_retired;
    bool checkpoint_invoked =
        (warm && state->checkpoint_invoked) ||
        (o.magnet_runtime && o.magnet_runtime->checkpoint_invoked);
    const bool density_gated_checkpoints =
        o.checkpoint_after_density && o.checkpoint && o.checkpoint_interval > 0;
    auto convergence = warm ? state->convergence
                            : (o.magnet_runtime && o.magnet_runtime->convergence
                                   ? *o.magnet_runtime->convergence
                                   : GpConvergence{});
    if (!warm && o.magnet_runtime) {
      // Current poses seed a cold solver after contraction/snap. Objective
      // samples from the previous geometry cannot establish convergence.
      convergence.previous_hpwl = convergence.previous_inflation = -1;
      convergence.stable_samples = 0;
    }
    std::vector<AlignmentPair> align_pairs =
        warm ? state->align_pairs : std::vector<AlignmentPair>{};
    double align_residual = 0, align_ramp = 0, align_force_peak = 0;
    const auto alignment_pairs = [&](const Design &view) {
      return o.macro_align_global
                 ? detail::macro_grid_align_pairs(view, o.macro_align_nearest)
                 : detail::macro_align_pairs(view, o.macro_align_nearest);
    };
    double centroid_repulsion_weight = o.centroid_repulsion_weight;
    std::uint64_t centroid_parent_edges = 0;
    double centroid_parent_distance = 0, centroid_parent_force = 0;
    std::uint64_t centroid_align_pairs = 0;
    double centroid_align_residual = 0, centroid_align_ramp = 0,
           centroid_align_force = 0;
    auto centroid_alignment_schedule = o;
    centroid_alignment_schedule.macro_align_start = o.centroid_align_start;
    centroid_alignment_schedule.macro_align_full = o.centroid_align_full;
    double previous_circle_overlap = 1;
    if (warm && o.improved_routability) {
      double inflated = 0;
      for (int i = 0; i < d.num_movable; ++i) {
        inflated += d.node_size_x[i] * d.node_size_y[i] * inflation[i];
      }
      inflated_ratio = area ? inflated / area : 1;
    }
    if (warm) {
      for (const auto &p : state->align_pairs) {
        require(
            p.a >= 0 && p.b >= 0 && p.a < d.num_movable &&
                p.b < d.num_movable && p.a != p.b &&
                (p.axis == Axis::x || p.axis == Axis::y) &&
                !d.node_align_class.empty() && d.node_align_class[p.a] >= 0 &&
                d.node_align_class[p.a] == d.node_align_class[p.b] &&
                !d.node_macro.empty() && d.node_macro[p.a] && d.node_macro[p.b],
            "invalid GP continuation alignment pairs");
      }
      x = state->x;
      y = state->y;
      prev_x = state->prev_x;
      prev_y = state->prev_y;
      old_gx = state->old_gx;
      old_gy = state->old_gy;
      old_ex = state->old_ex;
      old_ey = state->old_ey;
      density_weight = state->density_weight;
      t = state->momentum;
      alpha = state->step;
      // External compaction may have moved physical nodes since the checkpoint.
      for (int i = 0; i < original; ++i) {
        if (i >= d.num_movable) {
          // Refreshed fixed pseudo-terminals must retain the caller's exact
          // coordinates. Translating old state by (new - old) can lose an ulp.
          x[i] = prev_x[i] = old_ex[i] = d.node_x[i];
          y[i] = prev_y[i] = old_ey[i] = d.node_y[i];
          continue;
        }
        const double shift_x = d.node_x[i] - x[i], shift_y = d.node_y[i] - y[i];
        x[i] += shift_x;
        y[i] += shift_y;
        prev_x[i] += shift_x;
        prev_y[i] += shift_y;
        old_ex[i] += shift_x;
        old_ey[i] += shift_y;
      }
    }
    // Telemetry has its own lifetime and never enables magnet force/stopping
    // rules. Rigid placement uses its existing shared runtime instead.
    std::optional<detail::MagnetRuntime> step_recorder;
    if (o.macro_step_observer && !o.magnet_runtime) {
      step_recorder.emplace(o);
    }
    if (step_recorder) {
      step_recorder->observe(model, x, y, offset);
    }
    if (o.magnet_runtime) {
      o.magnet_runtime->observe(model, x, y, offset);
    }
    if (o.macro_motion_observer) {
      o.macro_motion_observer(model, x, y, offset);
    }
    const auto save_state = [&](int iteration) {
      GpState s;
      s.physical = model;
      s.physical.node_x.assign(x.begin(), x.begin() + original);
      s.physical.node_y.assign(y.begin(), y.begin() + original);
      s.filler_size_x = r.filler_size_x;
      s.filler_size_y = r.filler_size_y;
      s.filler_rounding_loss = filler_rounding_loss;
      s.rebound_fillers = warm && state->rebound_fillers;
      s.pin_timing = d.pin_timing;
      s.density_reservations = d.density_reservations;
      s.reservation_accounting = reservation_accounting;
      s.convergence = convergence;
      s.signature = signature;
      s.iteration = iteration;
      s.wirelength_epoch = wirelength_epoch;
      s.restart = restart;
      s.last_checkpoint = last_checkpoint;
      s.checkpoint_invoked = checkpoint_invoked;
      s.movable_holds = movable_holds;
      s.movable_updates_retired = movable_updates_retired;
      s.x = x;
      s.y = y;
      s.prev_x = prev_x;
      s.prev_y = prev_y;
      s.old_gx = old_gx;
      s.old_gy = old_gy;
      s.old_ex = old_ex;
      s.old_ey = old_ey;
      s.density_weight = density_weight;
      s.density_initialized = density_initialized;
      s.previous_overflow = previous_overflow;
      s.previous_hpwl = previous_hpwl;
      s.cell_repulsion_scale = cell_repulsion_scale;
      s.momentum = t;
      s.step = alpha;
      s.inflation = inflation;
      s.routing_utilization = routing_utilization;
      s.route_model = active_route;
      s.route_external_last_iteration = external_last;
      s.route_external_overflow =
          active_route == RouteModel::external ? route_overflow : 0;
      s.route_external_peak =
          active_route == RouteModel::external ? route_peak_utilization : 0;
      s.route_external_unroutable_nets =
          active_route == RouteModel::external ? route_unroutable_nets : 0;
      s.route_external_blocked_pins =
          active_route == RouteModel::external ? route_blocked_pins : 0;
      s.route_hold = route_hold;
      s.route_probe_deadline = probe_deadline;
      copy_route_switch(s, r);
      s.align_pairs = align_pairs;
      return s;
    };
    // Inverse of save_state for optimizer, objective and routing decisions.
    // Callers own design, filler geometry and reservation bookkeeping. An
    // rvalue state is moved from; a retained one is copied member by member
    // (each member is forwarded once).
    const auto restore_state = [&]<class State>(State &&saved) {
      x = std::forward<State>(saved).x;
      y = std::forward<State>(saved).y;
      prev_x = std::forward<State>(saved).prev_x;
      prev_y = std::forward<State>(saved).prev_y;
      old_gx = std::forward<State>(saved).old_gx;
      old_gy = std::forward<State>(saved).old_gy;
      old_ex = std::forward<State>(saved).old_ex;
      old_ey = std::forward<State>(saved).old_ey;
      density_weight = saved.density_weight;
      density_initialized = saved.density_initialized;
      previous_overflow = saved.previous_overflow;
      previous_hpwl = saved.previous_hpwl;
      cell_repulsion_scale = saved.cell_repulsion_scale;
      t = saved.momentum;
      alpha = saved.step;
      convergence = saved.convergence;
      wirelength_epoch = saved.wirelength_epoch;
      restart = saved.restart;
      last_checkpoint = saved.last_checkpoint;
      checkpoint_invoked = saved.checkpoint_invoked;
      movable_holds = std::forward<State>(saved).movable_holds;
      movable_updates_retired = saved.movable_updates_retired;
      movable_updates_active = o.movable_update && o.movable_interval > 0 &&
                               !movable_updates_retired;
      inflation = std::forward<State>(saved).inflation;
      routing_utilization = std::forward<State>(saved).routing_utilization;
      active_route = saved.route_model;
      external_last = saved.route_external_last_iteration;
      if (active_route == RouteModel::external) {
        route_overflow = saved.route_external_overflow;
        route_peak_utilization = saved.route_external_peak;
        route_unroutable_nets = saved.route_external_unroutable_nets;
        route_blocked_pins = saved.route_external_blocked_pins;
      }
      route_hold = saved.route_hold;
      probe_deadline = saved.route_probe_deadline;
      copy_route_switch(r, saved);
      align_pairs = std::forward<State>(saved).align_pairs;
    };
    struct RetainedCheckpoint {
      Design design, model;
      GpState state;
      bool restart = false;
      double overflow = 0;
      std::vector<double> sx, sy, ox, oy, ratio;
      double effective_filler_area = 0;
    };
    std::optional<RetainedCheckpoint> retained_checkpoint;
    // A GP trial is a what-if on a copy: it holds what the host pins, but a
    // fixed macro the host moves meanwhile belongs to the solve that goes on.
    // The trials of a round have ended before this is read again.
    std::vector<MovablePosition> trial_fixed_moves;
    std::vector<NodeBoxUpdate> trial_boxes; // the trial applies them too
    std::mutex trial_fixed_mutex;
    int restored_selection = 0;
    GpTrialTuning tuning = o.trial_tuning.value_or(
        GpTrialTuning{1, o.vanished_memory ? o.vanished_memory_local_floor
                                           : o.local_density_weight});
    int search_round = 0;
    bool tuned = o.trial_tuning.has_value();
    const auto interact_orig_targets = d.centroid_targets;
    // The host's design must not keep targets the user dragged: restore on every exit of the GP loop.
    struct RestoreTargets {
      Design &design;
      const std::vector<std::pair<double, double>> &original;
      ~RestoreTargets() { design.centroid_targets = original; }
    } restore_targets{d, interact_orig_targets};
    int max_iter = o.max_iterations, forced_until = 0;
    // Interactive host (Options::interact): applies pins/releases, returns the requested extension.
    const auto interact_apply = [&](int global_next, bool first, bool finishing) -> int {
      std::vector<CentroidSample> centroid_view;
      if (o.interact_centroids && !d.centroid_groups.empty()) {
        centroid_view = detail::centroid_summary(d);
      }
      InteractView view{&model, x.data(), y.data(), int(original),
                        global_next, first, finishing};
      if (!centroid_view.empty()) {
        view.centroids = &centroid_view;
      }
      if (o.interact_optimizer_identity) {
        OptimizerHash h;
        h.fields(signature, global_next, first, finishing, max_iter, forced_until,
                 wirelength_epoch, restart, last_checkpoint, checkpoint_invoked,
                 movable_updates_active, movable_updates_retired,
                 density_weight, density_initialized, t, alpha, previous_hpwl,
                 previous_overflow, held_overflow, macro_cell_scale,
                 cell_repulsion_scale, macro_pull_changed,
                 convergence.checkpoint_milestone, convergence.density_iteration,
                 convergence.deadline, convergence.stable_samples, convergence.previous_hpwl,
                 convergence.previous_inflation, convergence.timing_observed,
                 convergence.timing_satisfied, active_route, route_hold,
                 probe_deadline, external_last, route_overflow, route_peak_utilization,
                 route_blocked_pins, route_unroutable_nets, route_sampled, inflated_ratio,
                 r.route_probed, r.route_switch_iteration, r.route_probe_overflow,
                 transparent, exclusion_scale,
                 best_feasible_hpwl, best_feasible_iteration, reservation_accounting);
        for (const auto *v : {&x, &y, &prev_x, &prev_y, &old_gx, &old_gy,
                              &old_ex, &old_ey, &inflation, &routing_utilization,
                              &best_feasible_x, &best_feasible_y}) {
          h.range(*v);
        }
        h.range(interact_pins);
        h.range(movable_holds);
        h.range(d.net_weights);
        h.range(d.node_size_x);
        h.range(d.node_size_y);
        h.fields(post_best.anchor_cost, post_best.anchor_violation, post_best.improved, post_best.model);
        for (const auto *sample : {&post_best.shortest, &post_best.least_violation}) {
          h.fields(sample->iteration, sample->cost, sample->violation, sample->density_weight, sample->excess);
          h.range(sample->x);
          h.range(sample->y);
        }
        h.scalar(macro_pulls.size());
        for (const auto &p : macro_pulls) h.fields(p.node, p.x, p.y, p.weight, p.jump, p.length);
        h.scalar(align_pairs.size());
        for (const auto &p : align_pairs) h.fields(p.a, p.b, p.axis);
        h.scalar(d.centroid_targets.size());
        for (const auto &[tx, ty] : d.centroid_targets) h.fields(tx, ty);
        h.scalar(d.density_reservations.size());
        for (const auto &rsv : d.density_reservations)
          h.fields(rsv.x, rsv.y, rsv.width, rsv.height, rsv.materialized_node);
        h.scalar(bool(d.pin_timing));
        if (const auto &p = d.pin_timing) {
          h.fields(p->coefficient, p->growth_distance, p->growth_limit,
                   p->maximum_gap_fraction, p->gap_pulls.size());
          h.range(p->driver);
          h.range(p->weight);
          for (const auto &g : p->gap_pulls) {
            h.fields(g.driver, g.x, g.y, g.fraction, g.critical);
            h.range(g.suppressed_sinks);
          }
        }
        view.optimizer_identity = h.value ? h.value : 1;
      }
      auto update = o.interact(view);
      // Fixed macros the host moved, and boxes it changed, while a GP trial held the callback.
      update.fixed_moves.insert(update.fixed_moves.begin(),
                                trial_fixed_moves.begin(),
                                trial_fixed_moves.end());
      trial_fixed_moves.clear();
      update.boxes.insert(update.boxes.begin(), trial_boxes.begin(),
                          trial_boxes.end());
      trial_boxes.clear();
      bool changed = false;
      const bool moving_parents = o.centroid_parent_weight > 0 && interact_orig_targets.empty();
      if (update.release_centroids && !moving_parents) {
        changed |= d.centroid_targets != interact_orig_targets;
        d.centroid_targets = interact_orig_targets;
      }
      if (!update.centroid_targets.empty() && !moving_parents &&
          !d.centroid_groups.empty()) {
        if (d.centroid_targets.empty()) {
          for (const auto &c : detail::centroid_summary(d)) {
            d.centroid_targets.emplace_back(c.x, c.y);
          }
        }
        for (const auto &target : update.centroid_targets) {
          require(target.group >= 0 &&
                      size_t(target.group) < d.centroid_groups.size() &&
                      finite(target.x) && finite(target.y),
                  "invalid interactive centroid target");
          d.centroid_targets[target.group] = {target.x, target.y};
          changed = true;
        }
      }
      for (const int i : update.releases) {
        require(i >= 0 && i < d.num_movable, "invalid interactive release");
        changed |= interact_pins[i] != 0;
        interact_pins[i] = 0;
      }
      // A box first: the moves and pins below are projected into the new one.
      for (const auto &b : update.boxes) {
        const int i = b.node;
        require(i >= 0 && i < d.num_movable && finite(b.box.xl) &&
                    finite(b.box.yl) && finite(b.box.xh) &&
                    finite(b.box.yh) && b.box.xl <= b.box.xh &&
                    b.box.yl <= b.box.yh,
                "invalid interactive box");
        if (d.node_boxes.empty()) {
          continue; // nothing bounds the node
        }
        auto &box = d.node_boxes[i];
        changed |= box.xl != b.box.xl || box.yl != b.box.yl ||
                   box.xh != b.box.xh || box.yh != b.box.yh;
        box = b.box;
      }
      for (auto *positions : {&update.moves, &update.pins})
        for (const auto &pin : *positions) {
          const int i = pin.node;
          require(i >= 0 && i < d.num_movable && finite(pin.x) && finite(pin.y),
                  "invalid interactive pin");
          double px = pin.x, py = pin.y;
          project(i, px, py); // clamp into the legal origin bounds
          const bool hold = positions == &update.pins;
          changed |= (hold && !interact_pins[i]) || x[i] != px || y[i] != py;
          if (hold)
            interact_pins[i] = 1;
          x[i] = d.node_x[i] = model.node_x[i] = px;
          y[i] = d.node_y[i] = model.node_y[i] = py;
        }
      bool fixed_moved = false;
      for (const auto &pin : update.fixed_moves) {
        const int i = pin.node;
        require(i >= d.num_movable && i < original && !d.node_macro.empty() &&
                    d.node_macro[i] &&
                    d.placement_mask(i) == PlacementMask::none &&
                    finite(pin.x) && finite(pin.y),
                "invalid interactive fixed macro move");
        // The physical body inside the core: a halo pad may hang over it.
        const double pad_x = d.node_pad_x.empty() ? 0 : d.node_pad_x[i];
        const double pad_y = d.node_pad_y.empty() ? 0 : d.node_pad_y[i];
        const double px =
            std::clamp(pin.x, l.xl - pad_x,
                       std::max(l.xl - pad_x, l.xh - d.node_size_x[i] + pad_x));
        const double py =
            std::clamp(pin.y, l.yl - pad_y,
                       std::max(l.yl - pad_y, l.yh - d.node_size_y[i] + pad_y));
        if (x[i] == px && y[i] == py) {
          continue;
        }
        // Capacity accounting counts the part of a fixed body inside the core.
        const auto inside = [&](double nx, double ny) {
          return std::max(0., std::min(l.xh, nx + d.node_size_x[i]) -
                                  std::max(l.xl, nx)) *
                 std::max(0., std::min(l.yh, ny + d.node_size_y[i]) -
                                  std::max(l.yl, ny));
        };
        const double delta = inside(px, py) - inside(x[i], y[i]);
        fixed_area += delta;
        fixed_macro_area += delta;
        x[i] = prev_x[i] = old_ex[i] = d.node_x[i] = model.node_x[i] = px;
        y[i] = prev_y[i] = old_ey[i] = d.node_y[i] = model.node_y[i] = py;
        if (retained_checkpoint) {
          // A rollback returns the cells to the retained pose, never the
          // obstacle to the place the host took it from.
          auto &saved = *retained_checkpoint;
          for (auto *xs : {&saved.design.node_x, &saved.model.node_x,
                           &saved.state.physical.node_x, &saved.state.x,
                           &saved.state.prev_x, &saved.state.old_ex}) {
            xs->at(i) = px;
          }
          for (auto *ys : {&saved.design.node_y, &saved.model.node_y,
                           &saved.state.physical.node_y, &saved.state.y,
                           &saved.state.prev_y, &saved.state.old_ey}) {
            ys->at(i) = py;
          }
        }
        fixed_moved = changed = true;
      }
      if (fixed_moved) {
        // Everything measured against the old obstacle is stale: the local
        // capacity maps, and every saved pose of the cells around it.
        if (local_density) {
          local_density = std::make_unique<detail::LocalDensity>(
              model, o.local_density_bins, o.local_density_range, local_target,
              o.num_threads);
        }
        rebuild_macro_cell_density();
        reservation_map_dirty = true;
        forget_feasible();
        least_x.clear();
        least_y.clear();
        least_overflow = std::numeric_limits<double>::infinity();
        least_iteration = 0;
      }
      if (changed || (finishing && update.extend > 0)) {
        invalidate_external_route();
        t = 1;
        prev_x = x;
        prev_y = y;
        restart = true;
        last_checkpoint = global_next;
        convergence.previous_hpwl = -1;
        convergence.previous_inflation = -1;
        convergence.stable_samples = 0;
        previous_hpwl = -1;
        best_feasible_x.clear();
        best_feasible_y.clear();
        best_feasible_hpwl = std::numeric_limits<double>::infinity();
      }
      return finishing ? std::max(0, update.extend) : 0;
    };
    const auto try_extend = [&](int next_iter, int global_next) {
      if (!o.interact || o.interact_interval <= 0) {
        return false;
      }
      const int extra = interact_apply(global_next, false, true);
      if (extra <= 0) {
        return false;
      }
      max_iter = forced_until = next_iter + extra;
      r.converged = r.density_stalled = false;
      return true;
    };
    for (int iter = 0;; ++iter) {
      if (iter >= max_iter && !try_extend(iter, offset + iter)) {
        break;
      }
      const int global_iter = offset + iter;
      bool retain_checkpoint = false;
      restored_selection = 0;
      if (o.gp_search.enabled && global_iter >= o.checkpoint_start &&
          global_iter >= o.gp_search.start &&
          (global_iter - o.gp_search.start) % o.gp_search.interval == 0 &&
          (o.gp_search.rounds == 0 || search_round < o.gp_search.rounds) &&
          iter + o.gp_search.steps + 20 <= o.max_iterations) {
        Design parent = model;
        std::copy_n(x.begin(), original, parent.node_x.begin());
        std::copy_n(y.begin(), original, parent.node_y.begin());
        GpTrialSample sample;
        sample.iteration = global_iter;
        sample.steps = o.gp_search.steps;
        sample.round = search_round++;
        sample.adjusting_fillers = sample.round % 2 == 0;
        sample.settings.push_back(tuning); // unchanged control is always first
        for (int direction : {-1, 1}) {
          auto candidate = tuning;
          double &value = sample.adjusting_fillers ? candidate.filler_charge
                                                   : candidate.local_weight;
          value = std::clamp(value + direction * (sample.adjusting_fillers
                                                      ? o.gp_search.filler_step
                                                      : o.gp_search.local_step),
                             0., 1.);
          if (candidate.filler_charge != tuning.filler_charge ||
              candidate.local_weight != tuning.local_weight) {
            sample.settings.push_back(candidate);
          }
        }
        const auto score = [&](const Design &physical) {
          GpTrialScore q;
          const auto route = measure_route(physical, RouteModel::rsmt, false);
          q.route_overflow = route.overflow;
          q.route_unroutable_nets = route.unroutable_nets;
          q.route_blocked_pins = route.blocked_pins;
          q.route_measured_nets = route.measured_nets;
          q.route_congestion_overflow =
              std::max(0., route.overflow - double(route.unroutable_nets +
                                                   route.blocked_pins) /
                                                (aux_x * aux_y));
          q.route_peak_utilization = route.max_utilization;
          q.route_detour_wirelength = route.detour_wirelength;
          const auto [wns, tns] = o.trial_timing(physical);
          q.wns = wns;
          q.tns = tns;
          auto unweighted = physical;
          std::fill(unweighted.net_weights.begin(),
                    unweighted.net_weights.end(), 1.);
          q.hpwl = hpwl(unweighted);
          q.physical_overflow =
              overflow(physical, o.bins_x, o.bins_y, o.target_density,
                       o.scale_macro_density);
          return q;
        };
        sample.before = score(parent);
        auto checkpoint = save_state(global_iter);
        // Every candidate, including unchanged control, starts with the same
        // objective-boundary momentum restart. Retain filler positions, density
        // normalization, inflation, weights and the global smoothing schedule.
        checkpoint.momentum = 1;
        checkpoint.step = 0;
        checkpoint.prev_x = checkpoint.x;
        checkpoint.prev_y = checkpoint.y;
        checkpoint.old_ex = checkpoint.x;
        checkpoint.old_ey = checkpoint.y;
        std::fill(checkpoint.old_gx.begin(), checkpoint.old_gx.end(), 0.);
        std::fill(checkpoint.old_gy.begin(), checkpoint.old_gy.end(), 0.);
        struct Trial {
          Design physical;
          GpState state;
          Result result;
        };
        std::vector<std::future<Trial>> futures;
        // Small thread budgets must not launch one worker per candidate in
        // addition to each candidate's own native worker team.
        const bool parallel_trials =
            o.num_threads >= int(sample.settings.size());
        for (const auto &setting : sample.settings) {
          auto child = o;
          child.gp_search.enabled = false;
          child.trial_tuning = setting;
          child.max_iterations = sample.steps;
          child.legalize = child.detailed_place = false;
          child.before_legalize = {};
          child.after_macro_legalize = {};
          child.checkpoint = {};
          child.checkpoint_interval = 0;
          child.checkpoint_observer = {};
          child.observer = {};
          child.progress_observer = {};
          child.trial_timing = {};
          child.trial_observer = {};
          if (o.interact) {
            child.interact = [&trial_fixed_moves, &trial_boxes,
                              &trial_fixed_mutex,
                              host = o.interact](const InteractView &view) {
              auto update = host(view);
              if (!update.fixed_moves.empty() || !update.boxes.empty()) {
                std::lock_guard lock(trial_fixed_mutex);
                trial_fixed_moves.insert(trial_fixed_moves.end(),
                                         update.fixed_moves.begin(),
                                         update.fixed_moves.end());
                update.fixed_moves.clear();
                // a re-homed node: the solve that goes on takes the box too
                trial_boxes.insert(trial_boxes.end(), update.boxes.begin(),
                                   update.boxes.end());
              }
              return update;
            };
          }
          child.num_threads = parallel_trials
                                  ? o.num_threads / int(sample.settings.size())
                                  : o.num_threads;
          futures.push_back(std::async(
              parallel_trials ? std::launch::async : std::launch::deferred,
              [parent, checkpoint, child]() mutable {
                Trial trial{std::move(parent), std::move(checkpoint), {}};
                trial.result = place(trial.physical, child, &trial.state);
                return trial;
              }));
        }
        std::vector<Trial> trials;
        for (auto &f : futures) {
          trials.push_back(f.get());
        }
        // STA/host graph access is serialized; losing trials never refresh the
        // shared timing weights, observer stream or placement state.
        for (const auto &trial : trials) {
          require(trial.state.iteration == global_iter + sample.steps,
                  "unequal GP trial horizon");
          sample.scores.push_back(score(trial.physical));
        }
        sample.selected =
            select_gp_trial(sample.scores, o.gp_search, &sample.reason);
        if (o.trial_observer) {
          o.trial_observer(sample);
        }
        auto &winner = trials[sample.selected];
        tuning = sample.settings[sample.selected];
        tuned = true;
        restore_state(std::move(winner.state));
        model = std::move(winner.physical);
        double inflated = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          inflated += d.node_size_x[i] * d.node_size_y[i] * inflation[i];
        }
        inflated_ratio = area ? inflated / area : 1;
        route_overflow = sample.scores[sample.selected].route_overflow;
        r.overflow = sample.scores[sample.selected].physical_overflow;
        restart = false;
        last_checkpoint = global_iter + sample.steps;
        convergence.previous_hpwl = -1;
        convergence.previous_inflation = -1;
        convergence.stable_samples = 0;
        forget_feasible();
        for (const auto &h : winner.result.history) {
          r.history.push_back(h);
          if (o.progress_observer) {
            o.progress_observer(h);
          }
        }
        iter += sample.steps - 1;
        r.iterations = iter + 1;
        if (o.observer) {
          o.observer(model, PlacementStage::global_placement,
                     offset + r.iterations);
        }
        continue;
      }
      const double next_scale =
          o.vanished_memory
              ? vanished_memory_scale(global_iter + 1,
                                      o.vanished_memory_initial_scale,
                                      o.vanished_memory_growth_iterations,
                                      o.vanished_memory_start)
              : 1;
      const double local_weight =
          tuned ? tuning.local_weight
          : o.vanished_memory
              ? vanished_memory_local_weight(
                    o.local_density_weight, global_iter + 1,
                    o.vanished_memory_local_floor, o.vanished_memory_start)
              : o.local_density_weight;
      const bool next_transparent =
          o.vanished_memory
              ? next_scale == 0
              : macro_transparent(o.macro_transparency, global_iter);
      const bool schedule_boundary =
          o.vanished_memory &&
          (global_iter + 1 ==
               o.vanished_memory_start + o.vanished_memory_growth_iterations ||
           global_iter + 1 == o.vanished_memory_start + 1 ||
           (global_iter >= o.vanished_memory_start + 1 &&
            local_weight == o.vanished_memory_local_floor &&
            vanished_memory_local_weight(o.local_density_weight, global_iter,
                                         o.vanished_memory_local_floor,
                                         o.vanished_memory_start) >
                o.vanished_memory_local_floor));
      exclusion_scale = next_scale;
      if (next_transparent != transparent || schedule_boundary) {
        transparent = next_transparent;
        t = 1;
        prev_x = x;
        prev_y = y;
        restart = true;
        last_checkpoint = global_iter;
        convergence.previous_hpwl = -1;
        convergence.previous_inflation = -1;
        convergence.stable_samples = 0;
        previous_hpwl = -1;
        forget_feasible();
        // Inflation from a blocked routing model must not persist through a
        // transparent phase (or vice versa). Re-estimate using the new model.
        std::fill(inflation.begin(), inflation.end(), 1);
        inflated_ratio = 1;
        routing_utilization.clear();
      }
      const bool opacity_settled =
          o.vanished_memory ? global_iter + 1 >= memory_settled_iteration(o)
                            : (!cycling || global_iter + 1 >=
                                               transparency_end +
                                                   o.macro_transparency.period);
      double progress = std::min(
          1., double(global_iter) /
                  std::max(1, (o.schedule_iterations ? o.schedule_iterations
                                                     : o.max_iterations) -
                                  1));
      const double wirelength_progress = std::min(
          1., double(global_iter - wirelength_epoch) /
                  std::max(1, (o.schedule_iterations ? o.schedule_iterations
                                                     : o.max_iterations) -
                                  1));
      double gamma = std::max(l.site_width, 4 * std::max(dx, dy) *
                                                std::pow(o.wirelength_gamma_end,
                                                         wirelength_progress));
      if (o.wirelength_gamma_start != 1) {
        gamma = std::max(
            l.site_width,
            4 * std::max(dx, dy) * o.wirelength_gamma_start *
                std::pow(o.wirelength_gamma_end / o.wirelength_gamma_start,
                         wirelength_progress));
      }
      double nt = (1 + std::sqrt(1 + 4 * t * t)) / 2, momentum = (t - 1) / nt;
      for (int i = 0; i < n; ++i) {
        if (can_move(i)) {
          d.node_x[i] = x[i] + momentum * (x[i] - prev_x[i]);
          d.node_y[i] = y[i] + momentum * (y[i] - prev_y[i]);
          project(i, d.node_x[i], d.node_y[i]);
        }
      }
      auto wg = detail::wirelength(d, gamma, o.num_threads);
      double pin_timing_cost = 0;
      if (d.pin_timing && d.pin_timing->enabled()) {
        const auto timing = detail::pin_timing_force(d, gamma);
        pin_timing_cost = timing.value;
        wg.value += timing.value;
        for (int i = 0; i < n; ++i) {
          wg.x[i] += timing.x[i];
          wg.y[i] += timing.y[i];
        }
      }
      const double lambda =
          o.order_weight * std::pow(o.order_growth, global_iter);
      require(finite(lambda), "relative-order schedule overflow");
      if (lambda) {
        for (const auto &e : d.order_edges) {
          const bool horizontal = e.axis == Axis::x;
          const auto &pos = horizontal ? d.node_x : d.node_y;
          const auto &size = horizontal ? d.node_size_x : d.node_size_y;
          const double violation = std::max(0., pos[e.from] + size[e.from] +
                                                    e.separation - pos[e.to]);
          auto &g = horizontal ? wg.x : wg.y;
          const double force = 2 * lambda * e.strength.weight * violation;
          g[e.from] += force;
          g[e.to] -= force;
        }
      }
      const bool external_route = active_route == RouteModel::external;
      if (o.routability &&
          (external_route
               ? external_last < 0 ||
                     global_iter - external_last >= o.route_external_interval
               : (global_iter % 20 == 0 ||
                  (o.vanished_memory &&
                   global_iter >= o.vanished_memory_start &&
                   global_iter < o.vanished_memory_start +
                                     o.vanished_memory_growth_iterations))) &&
          (external_route || !o.improved_routability ||
           (previous_overflow >= 0 && previous_overflow < .3))) {
        Design physical = model;
        std::copy_n(d.node_x.begin(), original, physical.node_x.begin());
        std::copy_n(d.node_y.begin(), original, physical.node_y.begin());
        const auto route = estimate_route(physical, global_iter + 1);
        route_overflow = route.overflow;
        if (macro_routing) {
          routing_utilization.resize(route.horizontal.size());
          for (size_t k = 0; k < routing_utilization.size(); ++k) {
            routing_utilization[k] =
                std::max({route.horizontal[k], route.vertical[k],
                          route.pin_utilization[k]});
          }
        }
        auto proposed = inflation;
        double added = 0, current = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          current += d.node_size_x[i] * d.node_size_y[i] * inflation[i];
        }
        for (int i = 0; i < d.num_movable; ++i) {
          if (!d.node_inflatable.empty() && d.node_inflatable[i]) {
            const int bx =
                std::clamp(int((d.node_x[i] + d.node_size_x[i] / 2 - l.xl) /
                               (width / aux_x)),
                           0, aux_x - 1);
            const int by =
                std::clamp(int((d.node_y[i] + d.node_size_y[i] / 2 - l.yl) /
                               (height / aux_y)),
                           0, aux_y - 1);
            const double demand =
                std::clamp(std::max({route.pin_utilization[bx * aux_y + by],
                                     route.horizontal[bx * aux_y + by],
                                     route.vertical[bx * aux_y + by]}),
                           1., 3.);
            proposed[i] = o.improved_routability
                              ? std::max(inflation[i], demand)
                              : demand;
            added += (proposed[i] - inflation[i]) * d.node_size_x[i] *
                     d.node_size_y[i];
          }
        }
        const double budget = o.improved_routability && added > 0
                                  ? std::min(1., .05 * current / added)
                                  : 1.;
        double inflated = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          inflation[i] += budget * (proposed[i] - inflation[i]);
          inflated += d.node_size_x[i] * d.node_size_y[i] * inflation[i];
        }
        // Inflation lowers the effective target to target/ratio. It must stay
        // within what the free core (outside fixed, padded bodies) can hold at
        // the requested target, or no spread meets it: the density weight then
        // grows without bound and drags the cells apart (vortex with 5 um
        // macro halos inflated to 2.4x where 1.5x fits, overflow 0.13 -> 0.30
        // and 1.75M -> 101M um HPWL). Scale every cell's extra charge back
        // proportionally to that ceiling.
        if (o.improved_routability && area > 0 && inflated > area) {
          const double cap = std::max(
              1., .95 * std::max(0., width * height - fixed_area) *
                      o.target_density / area);
          if (inflated > cap * area) {
            const double f = (cap * area - area) / (inflated - area);
            inflated = 0;
            for (int i = 0; i < d.num_movable; ++i) {
              inflation[i] = 1 + f * (inflation[i] - 1);
              inflated += d.node_size_x[i] * d.node_size_y[i] * inflation[i];
            }
          }
        }
        inflated_ratio = area ? inflated / area : 1;
      }
      const double target =
          o.target_density / (o.improved_routability ? inflated_ratio : 1);
      double filler_scale = 1;
      double excluded_macro_area = transparent ? 0 : fixed_macro_area;
      if (o.vanished_memory && exclusion_scale > 0 && exclusion_scale < 1) {
        excluded_macro_area = 0;
        for (int i = d.num_movable; i < original; ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            continue;
          }
          const auto m = detail::scaled_footprint(d, i, exclusion_scale);
          excluded_macro_area +=
              std::max(0., std::min(l.xh, m.x + m.w) - std::max(l.xl, m.x)) *
              std::max(0., std::min(l.yh, m.y + m.h) - std::max(l.yl, m.y));
        }
      }
      // Whitespace charge left for fillers. Keep total charge consistent with
      // the effective capacity; a uniform target shift is the discarded DC
      // mode and cannot change forces. Materialized reservations already
      // carry their cells' charge.
      const auto filler_budget = [&](double current_target,
                                     double materialized_area) {
        const double real_charge =
            area * inflated_ratio -
            (o.scale_macro_density ? (1 - current_target) * macro_area : 0);
        const double freed_macro_area =
            o.vanished_memory ? fixed_macro_area - excluded_macro_area
                              : (transparent ? fixed_macro_area : 0);
        return o.filler_cell_space
                   ? (1 - o.target_density) * cell_space *
                         o.filler_area_fraction
                   : std::max(0.,
                              current_target * (width * height - fixed_area +
                                                freed_macro_area) -
                                  (real_charge - materialized_area)) *
                         o.filler_area_fraction;
      };
      if (((warm && state->rebound_fillers) || o.gp_search.enabled ||
           o.trial_tuning || o.vanished_memory ||
           (o.improved_routability && o.routability_charge_compensation) ||
           (o.macro_transparency.always ||
            (cycling && global_iter >= o.macro_transparency.warmup))) &&
          n > original) {
        double filler_area = 0;
        for (int i = original; i < n; ++i) {
          filler_area += d.node_size_x[i] * d.node_size_y[i];
        }
        filler_scale = filler_area ? filler_budget(target, 0) / filler_area : 0;
        for (int i = original; i < n; ++i) {
          ratio[i] = filler_scale * d.node_size_x[i] * d.node_size_y[i] /
                     (sx[i] * sy[i]);
        }
        // Compensation lowers the fixed charge to target/ratio, but the free
        // core holds the inflated cells at area * ratio / free_area when that
        // exceeds the target (fillers vanish). Fixed bodies below that level
        // are potential wells: a rising density weight pulls cells into them
        // and the overflow inside them never falls (NVDLA p: overflow 0.125
        // all inside macro bodies, weight 1e-6 -> 1e8, HPWL +50%). Optionally
        // keep fixed bodies at least at the free core's level.
        double fixed_target = target;
        if (o.routability_fixed_charge_level && o.improved_routability &&
            o.routability_charge_compensation) {
          const double free_area =
              width * height - fixed_area +
              (o.vanished_memory ? fixed_macro_area - excluded_macro_area
                                 : (transparent ? fixed_macro_area : 0));
          const double real_charge =
              area * inflated_ratio -
              (o.scale_macro_density ? (1 - target) * macro_area : 0);
          if (free_area > 0) {
            fixed_target = std::max(target, real_charge / free_area);
          }
        }
        for (int i = d.num_movable; i < original; ++i) {
          ratio[i] = sx[i] * sy[i] > 0 ? fixed_target * d.node_size_x[i] *
                                             d.node_size_y[i] / (sx[i] * sy[i])
                                       : 0;
        }
      }
      if (tuned) {
        filler_scale *= tuning.filler_charge;
        for (int i = original; i < n; ++i) {
          ratio[i] *= tuning.filler_charge;
        }
      }
      const auto apply_reservation_fillers = [&](double current_target) {
        require(o.add_fillers,
                "density reservations require enabled filler accounting");
        const auto charge = current_reservation_charge(inflation);
        const double budget =
            filler_budget(current_target, charge.materialized_area);
        const double effective = detail::reservation_filler_area(
            budget * (tuned ? tuning.filler_charge : 1), filler_rounding_loss,
            charge);
        require(r.filler_area > 0 || effective == 0,
                "density reservations require available filler particles");
        filler_scale = r.filler_area > 0 ? effective / r.filler_area : 0;
        for (int i = original; i < n; ++i)
          ratio[i] = filler_scale * d.node_size_x[i] * d.node_size_y[i] /
                     (sx[i] * sy[i]);
        r.effective_filler_area = effective;
      };
      if (reservation_accounting)
        apply_reservation_fillers(target);

      r.effective_filler_area = r.filler_area * filler_scale;
      if (o.macro_transparency.always ||
          (cycling && global_iter >= o.macro_transparency.warmup)) {
        for (int i = d.num_movable; i < original; ++i) {
          const bool hidden =
              transparent && !d.node_macro.empty() && d.node_macro[i];
          ratio[i] = !hidden && sx[i] * sy[i] > 0
                         ? target * d.node_size_x[i] * d.node_size_y[i] /
                               (sx[i] * sy[i])
                         : 0;
        }
      }
      if (o.routability) {
        for (int i = 0; i < d.num_movable; ++i) {
          const double factor = std::sqrt(inflation[i]);
          sx[i] = std::max(d.node_size_x[i] * factor,
                           sharp(i) ? 0. : std::sqrt(2.) * dx);
          sy[i] = std::max(d.node_size_y[i] * factor,
                           sharp(i) ? 0. : std::sqrt(2.) * dy);
          ox[i] = (d.node_size_x[i] - sx[i]) / 2;
          oy[i] = (d.node_size_y[i] - sy[i]) / 2;
          ratio[i] = d.node_size_x[i] * d.node_size_y[i] * inflation[i] /
                     (sx[i] * sy[i]);
          if (o.scale_macro_density && !d.node_macro.empty() &&
              d.node_macro[i]) {
            ratio[i] *=
                o.routability_charge_compensation ? target : o.target_density;
          }
        }
        // These are fresh routing footprints, even if their sizes happen to
        // equal the preceding iteration's margin-inflated footprints.
        std::fill(margin_applied.begin(), margin_applied.end(), false);
      }
      if (o.vanished_memory) {
        for (int i = d.num_movable; i < original; ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            continue;
          }
          sx[i] = d.node_size_x[i] * exclusion_scale;
          sy[i] = d.node_size_y[i] * exclusion_scale;
          ox[i] = (d.node_size_x[i] - sx[i]) / 2;
          oy[i] = (d.node_size_y[i] - sy[i]) / 2;
          ratio[i] = exclusion_scale > 0 ? target : 0;
        }
      }
      if (o.macro_density_margin) {
        // Only undo inflation that this schedule still owns. Routing and
        // checkpoint rebuilds explicitly invalidate that ownership.
        const double margin = o.macro_density_margin(global_iter);
        require(finite(margin) && margin >= 0 && margin < 1,
                "invalid macro density margin");
        const int movable = std::min(d.num_movable, n);
        margin_applied.resize(movable, false);
        margin_base_sx.resize(movable, 0);
        margin_base_sy.resize(movable, 0);
        for (int i = 0; i < movable; ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            continue;
          }
          if (margin_applied[i]) {
            sx[i] = margin_base_sx[i];
            sy[i] = margin_base_sy[i];
            ox[i] = (d.node_size_x[i] - sx[i]) / 2;
            oy[i] = (d.node_size_y[i] - sy[i]) / 2;
          }
          margin_applied[i] = false;
          if (margin > 0) {
            margin_base_sx[i] = sx[i];
            margin_base_sy[i] = sy[i];
            // Unchanged ratio: the inflated ring is charged at the macro's
            // own density, like a halo pad.
            sx[i] *= 1 + 2 * margin;
            sy[i] *= 1 + 2 * margin;
            ox[i] = (d.node_size_x[i] - sx[i]) / 2;
            oy[i] = (d.node_size_y[i] - sy[i]) / 2;
            margin_applied[i] = true;
          }
        }
      }
      detail::density_map(d, o.bins_x, o.bins_y, o.num_threads, sx, sy, ox, oy,
                          ratio, map);
      if (reservation_accounting) {
        if (reservation_map_dirty) {
          detail::reservation_density_map(d, o.bins_x, o.bins_y,
                                          o.exact_cell_density, o.num_threads,
                                          reserved_map);
          reservation_map_dirty = false;
        }
        for (size_t k = 0; k < map.size(); ++k)
          map[k] += reserved_map[k];
      }
      for (auto &v : map) {
        v = v / (dx * dy) - target;
        if (o.density_upper_bound) {
          v = std::max(0., v);
        }
      }
      const auto poisson_start = std::chrono::steady_clock::now();
      solver.solve(map, fx, fy);
      r.poisson_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - poisson_start)
                               .count();
      auto dg = detail::density_force(d, o.bins_x, o.bins_y, o.num_threads, sx,
                                      sy, ox, oy, ratio, fx, fy);
      if ((!o.density_upper_bound &&
           ((!global_iter && !o.density_weight_seed) ||
            (warm && !density_initialized))) ||
          (o.density_upper_bound && !density_initialized)) {
        double wsum = 0, dsum = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          wsum += std::abs(wg.x[i]) + std::abs(wg.y[i]);
          dsum += std::abs(dg.x[i]) + std::abs(dg.y[i]);
        }
        if (!o.density_upper_bound || dsum > 1e-12) {
          density_weight *= std::max(wsum, 1.) / std::max(dsum, 1e-12);
          density_initialized = true;
        }
      }
      std::vector<double> cell_density;
      // Calibrate against ordinary, already preconditioned motion before
      // adding independent local-density/routing/alignment objectives.
      const auto macro_pull_forces =
          detail::macro_pull_forces(d, macro_pulls, wg, dg, density_weight);
      double ordinary_macro_force = 0;
      if (local_density &&
          (local_weight > 0 || o.macro_cell_density_weight > 0 ||
           o.macro_density_pull_weight > 0)) {
        const auto begin = std::chrono::steady_clock::now();
        cell_density = local_density->cell_density(d);
        r.local_density_grid_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          begin)
                .count();
        if (o.macro_density_pull_weight > 0 ||
            o.macro_cell_density_weight > 0) {
          for (int i = 0; i < d.num_movable; ++i) {
            if (!d.node_macro.empty() && d.node_macro[i]) {
              ordinary_macro_force +=
                  std::abs(wg.x[i] + density_weight * dg.x[i]) +
                  std::abs(wg.y[i] + density_weight * dg.y[i]);
            }
          }
        }
      }
      if (local_density && local_weight > 0) {
        const auto begin = std::chrono::steady_clock::now();
        const auto lg = local_density->gradient(d, false, cell_density,
                                                transparent, exclusion_scale);
        double base = 0, force = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            base += std::abs(wg.x[i] + density_weight * dg.x[i]) +
                    std::abs(wg.y[i] + density_weight * dg.y[i]);
            force += std::abs(lg.x[i]) + std::abs(lg.y[i]);
          }
        }
        // Calibrate to a physical reference at target density, not the
        // current field. An initially sparse design must not turn tiny noise
        // into wirelength-sized force. Cap aggregate pressure on dense cases.
        double cell_area = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (d.node_macro.empty() || !d.node_macro[i]) {
            cell_area += d.node_size_x[i] * d.node_size_y[i];
          }
        }
        const double pitch = std::sqrt(width * height) / o.local_density_bins;
        const double reference =
            cell_area * local_target * pitch / (2 * std::acos(-1.));
        const double scale =
            local_weight * base / std::max({reference, force, 1e-12});
        double applied_force = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          // Calibrate before attenuation; otherwise a uniformly critical
          // region would have its protection normalized away.
          const double cell_scale =
              spread_mobility.empty() ? scale : scale * spread_mobility[i];
          wg.x[i] += cell_scale * lg.x[i];
          wg.y[i] += cell_scale * lg.y[i];
          if (!spread_mobility.empty()) {
            applied_force +=
                cell_scale * (std::abs(lg.x[i]) + std::abs(lg.y[i]));
          }
        }
        r.local_density_force =
            std::max(r.local_density_force,
                     spread_mobility.empty() ? scale * force : applied_force);
        r.local_density_seconds += std::chrono::duration<double>(
                                       std::chrono::steady_clock::now() - begin)
                                       .count();
      }
      if (o.cell_repulsion_weight > 0 && cell_repulsion_scale >= 0) {
        const auto begin = std::chrono::steady_clock::now();
        std::vector<double> rx, ry;
        const double force = cell_repulsion_gradient(d, o.cell_repulsion_reach, rx, ry);
        if (cell_repulsion_scale == 0 && force > 0) {
          double base = 0;
          for (int i = 0; i < d.num_movable; ++i) {
            if (d.node_macro.empty() || !d.node_macro[i]) {
              base += std::abs(wg.x[i] + density_weight * dg.x[i]) + std::abs(wg.y[i] + density_weight * dg.y[i]);
            }
          }
          // Against a physical reference, not the current overlap (still huge while the cells spread): a cell
          // overlapping one neighbour by its own radius feels weight times the average ordinary force per cell.
          double reference = 0;
          for (int i = 0; i < d.num_movable; ++i) {
            if (d.node_macro.empty() || !d.node_macro[i]) {
              reference += 2 * o.cell_repulsion_reach *
                           std::sqrt(d.node_size_x[i] * d.node_size_y[i] / std::numbers::pi);
            }
          }
          cell_repulsion_scale = o.cell_repulsion_weight * base / std::max(reference, 1e-12);
          std::fprintf(stderr, "cell repulsion: step %d coefficient %.4g force %.4g base %.4g reference %.4g\n",
                       global_iter, cell_repulsion_scale, force, base, reference);
        }
        const double scale = cell_repulsion_scale;
        if (scale > 0 && r.cell_repulsion_start < 0) {
          r.cell_repulsion_start = global_iter;
          r.cell_repulsion_coefficient = scale;
        }
        for (int i = 0; i < d.num_movable; ++i) {
          wg.x[i] += scale * rx[i];
          wg.y[i] += scale * ry[i];
        }
        r.cell_repulsion_force = std::max(r.cell_repulsion_force, scale * force);
        r.cell_repulsion_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
      }
      if (macro_cell_density) {
        const auto begin = std::chrono::steady_clock::now();
        const auto mg = macro_cell_density->gradient(d, true, cell_density);
        double force = 0, movable_macro_area = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (!d.node_macro.empty() && d.node_macro[i]) {
            force += std::abs(mg.x[i]) + std::abs(mg.y[i]);
            movable_macro_area += d.node_size_x[i] * d.node_size_y[i];
          }
        }
        const double pitch = std::sqrt(width * height) / o.local_density_bins;
        const double reference = movable_macro_area * o.target_density * pitch /
                                 (2 * std::acos(-1.));
        // Calibrate once per netlist, before other optional forces. Freezing
        // the coefficient lets weak cell contributions accumulate linearly;
        // renormalizing by the current field would cap away that accumulation.
        // A physical floor avoids amplifying an initially tiny sparse field.
        if (macro_cell_scale < 0 && ordinary_macro_force > 0) {
          macro_cell_scale = o.macro_cell_density_weight *
                             ordinary_macro_force /
                             std::max({reference, force, 1e-12});
          r.macro_cell_density_coefficient = macro_cell_scale;
        }
        const double scale = std::max(0., macro_cell_scale);
        r.macro_cell_density_force =
            std::max(r.macro_cell_density_force, scale * force);
        for (int i = 0; i < d.num_movable; ++i) {
          wg.x[i] += scale * mg.x[i];
          wg.y[i] += scale * mg.y[i];
        }
        r.macro_cell_density_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          begin)
                .count();
      }
      if (r.centroid.started &&
          (o.centroid_distance_attraction || parent_centroids) &&
          r.centroid.attraction_calibration_iteration < 0) {
        // Calibrate once against ordinary WL+density, before extra penalties.
        // At one circle radius the spring has the requested relative strength;
        // later displacement must increase it, not normalize it away.
        const auto reference =
            detail::centroid_attraction_reference(d, o.target_density);
        double base = 0, norm = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (reference[i] == 0) {
            continue;
          }
          base += std::pow(wg.x[i] + density_weight * dg.x[i], 2) +
                  std::pow(wg.y[i] + density_weight * dg.y[i], 2);
          norm += reference[i] * reference[i];
        }
        if (base > 0 && norm > 0) {
          r.centroid.attraction_coefficient =
              o.centroid_weight * std::sqrt(base / norm);
          r.centroid.attraction_calibration_iteration = global_iter;
        }
      }
      for (const auto &force : macro_pull_forces) {
        wg.x[force.node] += force.x;
        wg.y[force.node] += force.y;
      }
      if (local_density && o.macro_density_pull_weight > 0) {
        const auto begin = std::chrono::steady_clock::now();
        auto pg = local_density->density_pull(d, cell_density,
                                              o.macro_density_pull_range);
        double norm = 0, reference = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (!d.node_macro.empty() && d.node_macro[i]) {
            norm += std::abs(pg.x[i]) + std::abs(pg.y[i]);
            reference +=
                d.node_size_x[i] * d.node_size_y[i] * o.target_density /
                std::max(1e-12, std::min(d.node_size_x[i], d.node_size_y[i]));
          }
        }
        const double scale = (centroids && !r.centroid.started)
                                 ? 0
                                 : o.macro_density_pull_weight *
                                       ordinary_macro_force /
                                       std::max({reference, norm, 1e-12});
        const double anchor_ramp =
            d.centroid_targets.empty()
                ? std::pow(std::clamp(double(global_iter + 1 -
                                             r.centroid.start_iteration) /
                                          o.centroid_ramp,
                                      0., 1.),
                           2)
                : 1;
        std::vector<double> anchor;
        if (r.centroid.attraction_coefficient > 0) {
          anchor = detail::centroid_attraction_reference(d, o.target_density);
        }
        double applied = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          double gx = scale * pg.x[i], gy = scale * pg.y[i];
          // Compare with the spring at one circle radius, not its current
          // force (zero at the centroid). This keeps the slope weaker without
          // disabling small shifts around an exactly centered macro.
          const double magnitude = std::hypot(gx, gy);
          if (!anchor.empty() && anchor[i] > 0 && magnitude > 0) {
            const double anchor_force =
                r.centroid.attraction_coefficient * anchor[i] * anchor_ramp;
            const double cap = o.macro_density_pull_weight * anchor_force;
            const double fraction = std::min(1., cap / magnitude);
            gx *= fraction;
            gy *= fraction;
            if (anchor_force > 0) {
              r.macro_density_pull_anchor_ratio =
                  std::max(r.macro_density_pull_anchor_ratio,
                           std::hypot(gx, gy) / anchor_force);
            }
          }
          wg.x[i] += gx;
          wg.y[i] += gy;
          applied += std::abs(gx) + std::abs(gy);
        }
        r.macro_density_pull_force =
            std::max(r.macro_density_pull_force, applied);
        r.macro_density_pull_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          begin)
                .count();
      }
      macro_routing_force = 0;
      macro_routing_channels = 0;
      if (macro_routing && !routing_utilization.empty()) {
        const auto routing_start = std::chrono::steady_clock::now();
        const auto pressure = detail::macro_routing_pressure(
            d, aux_x, aux_y, routing_utilization, o.routability_macro_range);
        double base = 0;
        int macros = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (!d.node_macro[i]) {
            continue;
          }
          base += std::abs(wg.x[i] + density_weight * dg.x[i]) +
                  std::abs(wg.y[i] + density_weight * dg.y[i]);
          ++macros;
        }
        // Keep pressure magnitude: normalization by pressure itself would make
        // an empty channel as strong as a congested one. The unit-force floor
        // also lets an otherwise unconnected macro move out of a routing lane.
        const double scale =
            o.routability_macro_weight * std::max(1., base / macros);
        for (int i = 0; i < d.num_movable; ++i) {
          wg.x[i] += scale * pressure.x[i];
          wg.y[i] += scale * pressure.y[i];
          macro_routing_force +=
              scale * (std::abs(pressure.x[i]) + std::abs(pressure.y[i]));
        }
        r.macro_routing_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          routing_start)
                .count();
        macro_routing_channels = pressure.channels;
        macro_routing_force_peak =
            std::max(macro_routing_force_peak, macro_routing_force);
        macro_routing_channels_peak =
            std::max(macro_routing_channels_peak, macro_routing_channels);
      }
      if (fixed_macro_weight > 0 && !transparent) {
        const auto og = detail::fixed_macro_overlap(
            d, o.bins_x, o.bins_y, fixed_macro_weight * progress * progress,
            exclusion_scale);
        for (int i = 0; i < d.num_movable; ++i) {
          wg.x[i] += og.x[i];
          wg.y[i] += og.y[i];
        }
      }
      if (o.macro_align_weight > 0) {
        const auto align_start = std::chrono::steady_clock::now();
        if (o.macro_align_global || global_iter % 20 == 0) {
          align_pairs = alignment_pairs(d);
        }
        align_ramp = detail::macro_align_ramp(o, global_iter);
        double mean_x = 0, mean_y = 0;
        int macros = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          if (!d.node_align_class.empty() && d.node_align_class[i] >= 0 &&
              !d.node_macro.empty() && d.node_macro[i]) {
            mean_x += std::abs(wg.x[i] + density_weight * dg.x[i]);
            mean_y += std::abs(wg.y[i] + density_weight * dg.y[i]);
            ++macros;
          }
        }
        const double scale =
            macros ? o.macro_align_weight * align_ramp / macros : 0;
        const auto ag = detail::macro_alignment(
            d, align_pairs, scale * mean_x, scale * mean_y, o.macro_align_sigma,
            &align_residual, o.macro_align_global);
        double align_force = 0;
        for (int i = 0; i < original; ++i) {
          wg.x[i] += ag.x[i];
          wg.y[i] += ag.y[i];
          align_force += std::abs(ag.x[i]) + std::abs(ag.y[i]);
        }
        align_force_peak = std::max(align_force_peak, align_force);
        r.macro_alignment_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          align_start)
                .count();
      }
      // Derivative of the smoothed two-pin Manhattan distance. These pairs
      // affect optimization only; reported HPWL and routing use the real nets.
      if (!d.pair_anchors.empty()) {
        const double ramp = std::clamp(1.0 - previous_overflow, 0.0, 1.0);
        const double smooth = std::max(d.layout.row_height, d.layout.site_width);
        for (const auto &a : d.pair_anchors) {
          const int i = a.first, j = a.second;
          const double delta_x = d.node_x[i] - d.node_x[j] +
                                 .5 * (d.node_size_x[i] - d.node_size_x[j]);
          const double delta_y = d.node_y[i] - d.node_y[j] +
                                 .5 * (d.node_size_y[i] - d.node_size_y[j]);
          const double gx =
              ramp * a.weight * delta_x / std::hypot(delta_x, smooth);
          const double gy =
              ramp * a.weight * delta_y / std::hypot(delta_y, smooth);
          wg.x[i] += gx;
          wg.x[j] -= gx;
          wg.y[i] += gy;
          wg.y[j] -= gy;
        }
      }
      if (o.cohesion_weight > 0 && progress > 0 && !d.cohesion_groups.empty()) {
        const auto cg = detail::cohesion(d, o.cohesion_weight * progress);
        for (int i = 0; i < original; ++i) {
          wg.x[i] += cg.x[i];
          wg.y[i] += cg.y[i];
        }
      }
      if (o.macro_overlap_weight > 0) {
        const auto mg = detail::macro_overlap(
            d, o.macro_overlap_weight *
                   (1 + o.macro_align_overlap_boost * align_ramp));
        for (int i = 0; i < original; ++i) {
          wg.x[i] += mg.x[i];
          wg.y[i] += mg.y[i];
        }
      }
      if (r.centroid.started) {
        const auto begin = std::chrono::steady_clock::now();
        const auto cg = detail::centroid_attraction(d, 1);
        detail::Gradient rg;
        if (o.centroid_repulsion_weight > 0) {
          rg = detail::centroid_repulsion(d, 1, o.target_density);
        }
        double base = 0, attraction = 0, repulsion = 0;
        for (int i = 0; i < d.num_movable; ++i) {
          const bool repels =
              o.centroid_repulsion_weight > 0 && (rg.x[i] != 0 || rg.y[i] != 0);
          if (cg.x[i] != 0 || cg.y[i] != 0 || repels) {
            if (repels) {
              repulsion += rg.x[i] * rg.x[i] + rg.y[i] * rg.y[i];
            }
            base += std::pow(wg.x[i] + density_weight * dg.x[i], 2) +
                    std::pow(wg.y[i] + density_weight * dg.y[i], 2);
            attraction += cg.x[i] * cg.x[i] + cg.y[i] * cg.y[i];
          }
        }
        const double ramp =
            std::clamp(double(global_iter + 1 - r.centroid.start_iteration) /
                           o.centroid_ramp,
                       0., 1.);
        // Preserve the existing attraction normalization. A perfectly compact
        // group still needs repulsion, so use its norm only in that zero case.
        const double norm = attraction > 0 ? attraction : repulsion;
        const double scale =
            norm > 0 ? o.centroid_weight * ramp * ramp * std::sqrt(base / norm)
                     : 0;
        detail::Gradient alignment_gradient;
        if (align_centroids) {
          const auto alignment_start = std::chrono::steady_clock::now();
          centroid_align_ramp = detail::macro_align_ramp(
              centroid_alignment_schedule, global_iter);
          const auto [ref_x, ref_y] =
              detail::centroid_force_reference(d, wg, dg, density_weight);
          const double weight = o.centroid_align_weight * centroid_align_ramp;
          alignment_gradient = detail::centroid_alignment(
              d, weight * ref_x, weight * ref_y, o.centroid_align_sigma,
              o.target_density, &centroid_align_pairs,
              &centroid_align_residual);
          r.centroid.alignment_seconds +=
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            alignment_start)
                  .count();
        }
        detail::Gradient parent_gradient;
        if (parent_centroids) {
          const auto parent_start = std::chrono::steady_clock::now();
          parent_gradient = detail::centroid_parent_attraction(
              d,
              r.centroid.attraction_coefficient * ramp * ramp *
                  o.centroid_parent_weight,
              o.target_density, o.centroid_parent_outside);
          r.centroid.parent_seconds +=
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            parent_start)
                  .count();
        }
        detail::Gradient distance_gradient;
        if (o.centroid_distance_attraction) {
          // Frozen targets take effect immediately in the second GP. Only the
          // moving-centroid first phase ramps from scratch.
          const double spring_ramp =
              d.centroid_targets.empty() ? ramp * ramp : 1;
          distance_gradient = detail::centroid_circle_attraction(
              d, r.centroid.attraction_coefficient * spring_ramp,
              o.target_density, o.centroid_attraction_outside,
              o.centroid_anchor_macros_only);
        }
        for (int i = 0; i < original; ++i) {
          const bool anchor_active =
              !o.centroid_anchor_macros_only ||
              (i < d.num_movable && !d.node_macro.empty() && d.node_macro[i]);
          if (anchor_active) {
            wg.x[i] += o.centroid_distance_attraction ? distance_gradient.x[i]
                                                      : scale * cg.x[i];
            wg.y[i] += o.centroid_distance_attraction ? distance_gradient.y[i]
                                                      : scale * cg.y[i];
          }
          // Keep circle repulsion on its existing independent schedule/scale.
          if (o.centroid_repulsion_weight > 0) {
            wg.x[i] += scale * centroid_repulsion_weight * rg.x[i];
            wg.y[i] += scale * centroid_repulsion_weight * rg.y[i];
          }
        }
        if (align_centroids) {
          double force = 0;
          for (int i = 0; i < original; ++i) {
            wg.x[i] += alignment_gradient.x[i];
            wg.y[i] += alignment_gradient.y[i];
            if (i < d.num_movable) {
              force += std::abs(alignment_gradient.x[i]) +
                       std::abs(alignment_gradient.y[i]);
            }
          }
          centroid_align_force = std::max(centroid_align_force, force);
        }
        if (parent_centroids) {
          double force = 0;
          for (int i = 0; i < original; ++i) {
            wg.x[i] += parent_gradient.x[i];
            wg.y[i] += parent_gradient.y[i];
            if (i < d.num_movable) {
              force += std::abs(parent_gradient.x[i]) +
                       std::abs(parent_gradient.y[i]);
            }
          }
          centroid_parent_force = std::max(centroid_parent_force, force);
        }
        r.centroid.force_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          begin)
                .count();
        r.centroid.effective_repulsion_weight = centroid_repulsion_weight;
        ++r.centroid.iterations;
      }
      double max_grad = 0, ss = 0, yy = 0;
      std::vector<double> gx(n), gy(n);
      const auto pin_pull = detail::pin_timing_strength(d);
      for (int i = 0; i < n; ++i) {
        if (can_move(i)) {
          const double pre =
              placement_preconditioner(d, i, density_weight, pin_pull);
          double cell_density_weight = density_weight;
          if (o.routability && !spread_mobility.empty() && inflation[i] > 1) {
            // Keep the full inflated source in the field so neighbors still
            // see the hotspot. Attenuate only this receiver's extra charge:
            // unit-area response + mobility * virtual inflation response,
            // both integrated over the same inflated footprint.
            cell_density_weight *=
                (1 + (inflation[i] - 1) * spread_mobility[i]) / inflation[i];
          }
          gx[i] = (wg.x[i] + cell_density_weight * dg.x[i]) / pre;
          gy[i] = (wg.y[i] + cell_density_weight * dg.y[i]) / pre;
          if (!finite(gx[i]) || !finite(gy[i])) {
            throw std::runtime_error("nonfinite placement gradient");
          }
          max_grad =
              std::max({max_grad, std::abs(gx[i]) / dx, std::abs(gy[i]) / dy});
          ss += std::pow(d.node_x[i] - old_ex[i], 2) +
                std::pow(d.node_y[i] - old_ey[i], 2);
          yy += std::pow(gx[i] - old_gx[i], 2) + std::pow(gy[i] - old_gy[i], 2);
        }
      }
      double cap = o.max_step / std::max(max_grad, 1e-12);
      alpha = global_iter && !restart && yy > 1e-20
                  ? std::clamp(std::sqrt(ss / yy), cap * 0.01, cap)
                  : cap;
      restart = false;
      old_ex = d.node_x;
      old_ey = d.node_y;
      old_gx = gx;
      old_gy = gy;
      prev_x = x;
      prev_y = y;
      double macro_momentum_work = 0;
      for (int i = 0; i < n; ++i) {
        if (can_move(i)) {
          x[i] = d.node_x[i] - alpha * gx[i];
          y[i] = d.node_y[i] - alpha * gy[i];
          project(i, x[i], y[i]);
          if (o.magnet_runtime && i < original && !d.node_macro.empty() &&
              d.node_macro[i]) {
            macro_momentum_work +=
                gx[i] * (x[i] - prev_x[i]) + gy[i] * (y[i] - prev_y[i]);
          }
        }
      }
      // Adaptive gradient restart: channel pressure changes with the macro
      // geometry and routing map. Retaining near-unit Nesterov momentum when
      // its proposed macro displacement goes uphill causes repeated channel
      // overshoot. Drop extrapolation on the next step without removing any
      // routing force or changing the step/curvature estimate.
      t = o.magnet_runtime && macro_momentum_work > 0 ? 1 : nt;
      r.iterations = iter + 1;
      // Decrement after this step, before installing newly requested holds.
      // A hold changes only motion, never net forces or density accounting.
      for (auto &remaining : movable_holds) {
        if (remaining > 0) {
          --remaining;
        }
      }
      if (movable_updates_active &&
          (global_iter + 1) % o.movable_interval == 0) {
        Design snapshot = model;
        std::copy_n(x.begin(), original, snapshot.node_x.begin());
        std::copy_n(y.begin(), original, snapshot.node_y.begin());
        const auto updates = o.movable_update(snapshot, global_iter + 1);
        std::vector<bool> seen(original);
        bool changed = false;
        for (const auto &position : updates) {
          const int i = position.node;
          require(i >= 0 && i < d.num_movable &&
                      (d.node_macro.empty() || !d.node_macro[i]) && !seen[i] &&
                      finite(position.x) && finite(position.y) &&
                      position.fix_iterations >= 0,
                  "invalid movable standard-cell update");
          double px = position.x, py = position.y;
          project(i, px, py);
          require(std::abs(px - position.x) <= 1e-6 &&
                      std::abs(py - position.y) <= 1e-6,
                  "movable update outside legal origin bounds");
          seen[i] = true;
          changed |= x[i] != px || y[i] != py;
          changed |= position.fix_iterations > 0;
        }
        for (const auto &position : updates) {
          const int i = position.node;
          x[i] = d.node_x[i] = model.node_x[i] = position.x;
          y[i] = d.node_y[i] = model.node_y[i] = position.y;
          movable_holds[i] = position.fix_iterations;
        }
        if (changed) {
          invalidate_external_route();
          t = 1;
          prev_x = x;
          prev_y = y;
          restart = true;
          last_checkpoint = global_iter + 1;
          convergence.previous_hpwl = -1;
          convergence.previous_inflation = -1;
          convergence.stable_samples = 0;
          previous_hpwl = -1;
          forget_feasible();
        }
      }
      if (o.interact && o.interact_interval > 0 &&
          (iter == 0 || (global_iter + 1) % o.interact_interval == 0)) {
        interact_apply(global_iter + 1, iter == 0, false);
      }
      if (o.terminal_update && o.terminal_interval > 0 &&
          (global_iter + 1) % o.terminal_interval == 0) {
        Design snapshot = model;
        std::copy_n(x.begin(), original, snapshot.node_x.begin());
        std::copy_n(y.begin(), original, snapshot.node_y.begin());
        const auto updates = o.terminal_update(snapshot, global_iter + 1);
        std::vector<bool> seen(original);
        bool changed = false;
        for (const auto &pin : updates) {
          require(pin.node >= d.num_movable && pin.node < original &&
                      d.node_size_x[pin.node] == 0 &&
                      d.node_size_y[pin.node] == 0 && !seen[pin.node] &&
                      finite(pin.x) && finite(pin.y),
                  "invalid fixed zero-area terminal update");
          seen[pin.node] = true;
          changed |= x[pin.node] != pin.x || y[pin.node] != pin.y;
        }
        for (const auto &pin : updates) {
          x[pin.node] = d.node_x[pin.node] = model.node_x[pin.node] = pin.x;
          y[pin.node] = d.node_y[pin.node] = model.node_y[pin.node] = pin.y;
        }
        if (changed) {
          invalidate_external_route();
          trade = {}; // the saved wirelength used the old terminal positions
          if (o.magnet_runtime) {
            o.magnet_runtime->event(global_iter + 1, MagnetEvent::terminal);
          }
          t = 1;
          prev_x = x;
          prev_y = y;
          restart = true;
          last_checkpoint = global_iter + 1;
          convergence.previous_hpwl = -1;
          convergence.previous_inflation = -1;
          convergence.stable_samples = 0;
          previous_hpwl = -1;
          forget_feasible();
        }
      }
      if (o.macro_pull_update && o.macro_pull_interval > 0 &&
          (global_iter + 1) % o.macro_pull_interval == 0) {
        Design snapshot = model;
        std::copy_n(x.begin(), original, snapshot.node_x.begin());
        std::copy_n(y.begin(), original, snapshot.node_y.begin());
        std::optional<std::vector<MacroPull>> replacement;
        if (!o.macro_pull_after_density ||
            overflow(snapshot, o.bins_x, o.bins_y, o.target_density,
                     o.scale_macro_density,
                     o.macro_transparency.always) <= o.stop_overflow) {
          replacement = o.macro_pull_update(snapshot, global_iter + 1);
        }
        if (replacement) {
          std::vector<bool> seen(original);
          for (const auto &pull : *replacement) {
            require(pull.node >= 0 && pull.node < d.num_movable &&
                        !d.node_macro.empty() && d.node_macro[pull.node] &&
                        !seen[pull.node] && finite(pull.x) && finite(pull.y) &&
                        finite(pull.weight) && pull.weight >= 0 &&
                        pull.weight <= o.macro_pull_max_weight &&
                        finite(pull.length) && pull.length >= 0,
                    "invalid virtual macro pull");
            seen[pull.node] = true;
          }
          macro_pulls = std::move(*replacement);
          bool jumped = false;
          for (auto &pull : macro_pulls) {
            if (!pull.jump) {
              continue;
            }
            const int i = pull.node;
            double px = pull.x - d.node_size_x[i] / 2;
            double py = pull.y - d.node_size_y[i] / 2;
            project(i, px, py);
            jumped |= x[i] != px || y[i] != py;
            x[i] = d.node_x[i] = model.node_x[i] = px;
            y[i] = d.node_y[i] = model.node_y[i] = py;
            pull.jump = false;
          }
          if (jumped) {
            invalidate_external_route();
          }
          if (o.magnet_runtime) {
            o.magnet_runtime->event(global_iter + 1, MagnetEvent::pull);
          }
          macro_pull_changed = global_iter + 1;
          t = 1;
          prev_x = x;
          prev_y = y;
          restart = true;
          convergence.previous_hpwl = -1;
          convergence.previous_inflation = -1;
          convergence.stable_samples = 0;
          previous_hpwl = -1;
          forget_feasible();
        }
      }
      const bool forced_checkpoint =
          density_gated_checkpoints &&
          (iter + 1 == o.max_iterations ||
           (convergence.deadline && global_iter + 1 == convergence.deadline));
      const bool milestone_checkpoints =
          !o.checkpoint_overflow_milestones.empty();
      if (o.checkpoint && o.checkpoint_interval > 0 &&
          (!milestone_checkpoints ||
           convergence.checkpoint_milestone <
               o.checkpoint_overflow_milestones.size()) &&
          global_iter + 1 >= o.checkpoint_start &&
          ((global_iter + 1) % o.checkpoint_interval == 0 ||
           forced_checkpoint ||
           (o.checkpoint_final && iter + 1 == o.max_iterations))) {
        Design snapshot = model;
        std::copy_n(x.begin(), original, snapshot.node_x.begin());
        std::copy_n(y.begin(), original, snapshot.node_y.begin());
        bool invoke = true;
        if (density_gated_checkpoints || milestone_checkpoints) {
          double floor = 0;
          const double measured =
              overflow(snapshot, o.bins_x, o.bins_y, o.target_density,
                       o.scale_macro_density, o.macro_transparency.always,
                       exclusion_scale, true, &floor);
          const double excess = excess_overflow(measured, floor);
          invoke = forced_checkpoint || excess <= o.stop_overflow;
          if (milestone_checkpoints) {
            invoke = false;
            // Coalesce thresholds crossed since the last sample into one STA.
            while (convergence.checkpoint_milestone <
                       o.checkpoint_overflow_milestones.size() &&
                   excess <= o.checkpoint_overflow_milestones
                                 [convergence.checkpoint_milestone]) {
              ++convergence.checkpoint_milestone;
              invoke = true;
            }
          }
          r.checkpoint_history.push_back(
              {global_iter + 1, measured, invoke, forced_checkpoint});
          if (o.checkpoint_observer) {
            o.checkpoint_observer(r.checkpoint_history.back());
          }
        }
        GpUpdate update;
        if (invoke) {
          checkpoint_invoked = true;
          update = o.checkpoint(snapshot, global_iter + 1);
          if (o.magnet_runtime) {
            o.magnet_runtime->event(global_iter + 1, MagnetEvent::timing);
          }
        }
        require(update.action == GpCheckpointAction::update ||
                    o.checkpoint_rollback,
                "GP checkpoint transaction requires checkpoint_rollback");
        if (o.checkpoint_rollback) {
          require(
              !update.replacement && update.previous_node.empty() &&
                  update.node_size_x.empty() && update.node_size_y.empty() &&
                  update.pin_offset_x.empty() && update.pin_offset_y.empty(),
              "GP rollback requires unchanged topology and footprint");
        }
        if (update.action == GpCheckpointAction::restore) {
          require(retained_checkpoint.has_value(),
                  "GP rollback has no retained checkpoint");
          require(!update.stop_movable_updates && !update.timing_violation &&
                      update.net_weights.empty() && !update.pin_timing &&
                      !update.density_reservations && !update.pair_anchors &&
                      !update.cohesion_groups,
                  "GP restore cannot carry objective updates");
          const auto &saved = *retained_checkpoint;
          const auto &s = saved.state;
          d = saved.design;
          model = saved.model;
          reservation_accounting = s.reservation_accounting;
          reservation_map_dirty = true;
          sx = saved.sx;
          sy = saved.sy;
          ox = saved.ox;
          oy = saved.oy;
          ratio = saved.ratio;
          r.effective_filler_area = saved.effective_filler_area;
          // Rollback excludes routability: its saved route decisions are inert.
          restore_state(s);
          restart = saved.restart;
          spread_mobility = make_spread_mobility();
          r.overflow = saved.overflow;
          r.objective_converged = r.converged = false;
          restored_selection = s.iteration;
          r.rollback_history.push_back({global_iter + 1, s.iteration});
          forget_feasible();
          // Policy clocks and the iteration cap are monotonic. Suppress
          // convergence on this rejected observation without changing the
          // restored optimizer, fillers, weights or density normalization.
          last_checkpoint = global_iter + 1;
          continue;
        }
        retain_checkpoint =
            invoke && update.action == GpCheckpointAction::retain;
        if (update.stop_movable_updates) {
          movable_updates_retired = true;
          movable_updates_active = false;
        }
        if (update.timing_violation) {
          require(finite(*update.timing_violation) &&
                      *update.timing_violation >= 0,
                  "invalid checkpoint timing violation");
          convergence.timing_observed = true;
          convergence.timing_satisfied = *update.timing_violation == 0;
        }
        // External continuation reconstructs private filler geometry from the
        // unchanged physical model. Reject changes that invalidate that model
        // before committing either the caller's design or optimizer state.
        if (state && !rebind) {
          require(
              !update.replacement && update.previous_node.empty() &&
                  (update.node_size_x.empty() ||
                   update.node_size_x == model.node_size_x) &&
                  (update.node_size_y.empty() ||
                   update.node_size_y == model.node_size_y) &&
                  (!update.density_reservations ||
                   *update.density_reservations == model.density_reservations),
              "GP continuation checkpoints require fixed topology, "
              "footprints and density reservations");
        }
        bool objective_changed = update.replacement.has_value();
        if (update.replacement) {
          require(!o.gp_search.enabled,
                  "GP A/B search requires fixed topology checkpoints");
          require(!movable_updates_active,
                  "retire movable updates before topology checkpoints");
          macro_pulls.clear();
          macro_pull_changed = -1;
          require(update.net_weights.empty() && update.node_size_x.empty() &&
                      update.node_size_y.empty() &&
                      update.pin_offset_x.empty() &&
                      update.pin_offset_y.empty() && !update.pin_timing &&
                      !update.density_reservations && !update.pair_anchors &&
                      !update.cohesion_groups,
                  "GP replacement cannot be combined with field updates");
          Design candidate = std::move(*update.replacement);
          candidate.pin_timing.reset();
          candidate.validate();
          std::vector<char> new_pins(candidate.num_movable);
          const auto &a = d.layout;
          const auto &b = candidate.layout;
          require(a.xl == b.xl && a.yl == b.yl && a.xh == b.xh &&
                      a.yh == b.yh && a.site_width == b.site_width &&
                      a.row_height == b.row_height,
                  "GP replacement changed layout");
          const int size = count(candidate.node_x.size());
          require(update.previous_node.size() == candidate.node_x.size(),
                  "GP replacement missing node mapping");
          require(candidate.centroid_groups.size() == d.centroid_groups.size(),
                  "GP replacement changed centroid candidates");
          for (size_t g = 0; g < d.centroid_groups.size(); ++g) {
            require(candidate.centroid_groups[g].name ==
                            d.centroid_groups[g].name &&
                        candidate.centroid_groups[g].parent ==
                            d.centroid_groups[g].parent,
                    "GP replacement changed centroid identity");
          }
          std::vector<bool> seen(original);
          std::vector<double> next_inflation(size, 1);
          const auto is_macro = [](const Design &v, int i) {
            return !v.node_macro.empty() && v.node_macro[i];
          };
          const auto pin_geometry = [](const Design &v, int i) {
            std::vector<std::pair<double, double>> pins;
            for (int k = v.flat_node2pin_start[i];
                 k < v.flat_node2pin_start[i + 1]; ++k) {
              const int p = v.flat_node2pin[k];
              pins.emplace_back(v.pin_offset_x[p], v.pin_offset_y[p]);
            }
            std::sort(pins.begin(), pins.end());
            return pins;
          };
          for (int i = 0; i < size; ++i) {
            const int old = update.previous_node[i];
            require(old >= -1 && old < original,
                    "invalid GP replacement node mapping");
            require(candidate.node_size_x[i] <= width &&
                        candidate.node_size_y[i] <= height,
                    "GP replacement cell does not fit layout");
            if (old < 0) {
              require(i < candidate.num_movable && !is_macro(candidate, i) &&
                          !candidate.node_macro.empty(),
                      "GP replacement inserted a macro or fixed node");
              continue;
            }
            require(candidate.placement_mask(i) == d.placement_mask(old),
                    "GP replacement changed placement-mask semantics");
            require(!seen[old], "duplicate GP replacement node mapping");
            seen[old] = true;
            require((i < candidate.num_movable) == (old < d.num_movable) &&
                        is_macro(candidate, i) == is_macro(d, old),
                    "GP replacement changed node mobility/type");
            if (old >= d.num_movable || is_macro(d, old)) {
              require(candidate.node_size_x[i] == d.node_size_x[old] &&
                          candidate.node_size_y[i] == d.node_size_y[old] &&
                          pin_geometry(candidate, i) == pin_geometry(d, old),
                      "GP replacement changed macro/fixed geometry");
              if (old >= d.num_movable) {
                require(candidate.node_x[i] == x[old] &&
                            candidate.node_y[i] == y[old],
                        "GP replacement moved a fixed node");
              }
            }
            if (i < candidate.num_movable)
              new_pins[i] = interact_pins.at(old);
            candidate.node_x[i] = x[old];
            candidate.node_y[i] = y[old];
            next_inflation[i] = inflation[old];
          }
          for (int i = 0; i < original; ++i) {
            require(seen[i] || (i < d.num_movable && !is_macro(d, i) &&
                                !d.node_macro.empty()),
                    "GP replacement removed a macro or fixed node");
          }
          for (int i = original; i < n; ++i) {
            candidate.node_x.push_back(x[i]);
            candidate.node_y.push_back(y[i]);
            candidate.node_size_x.push_back(d.node_size_x[i]);
            candidate.node_size_y.push_back(d.node_size_y[i]);
            next_inflation.push_back(inflation[i]);
          }
          candidate.build_maps();
          d = std::move(candidate);
          fixed_reservation_charge.reset();
          original = size;
          movable_holds.assign(d.num_movable, 0);
          interact_pins = std::move(new_pins);
          n = count(d.node_x.size());
          inflation = std::move(next_inflation);
          x = d.node_x;
          y = d.node_y;
          sx.resize(n);
          sy.resize(n);
          ox.resize(n);
          oy.resize(n);
          ratio.resize(n);
          old_gx.assign(n, 0);
          old_gy.assign(n, 0);
          old_ex = x;
          old_ey = y;
          align_pairs = alignment_pairs(d);
          // A saved feasible point belongs to the old netlist and dimensions.
          forget_feasible();
          // So does the runaway guard's sample: its coordinates are indexed by
          // the graph that was just replaced.
          least_x.clear();
          least_y.clear();
          least_overflow = std::numeric_limits<double>::infinity();
          least_iteration = 0;
          trade = {};
          // Recompute density-step scaling for the new graph. Memory geometry
          // remains fixed; the next iteration reapplies its current schedule.
          density_initialized = false;
          alpha = 0;
        } else {
          Design candidate = model;
          auto assign = [](auto &to, const auto &from) {
            if (!from.empty()) {
              require(from.size() == to.size(),
                      "GP checkpoint array size changed");
              to = from;
            }
          };
          assign(candidate.net_weights, update.net_weights);
          if (update.pin_timing)
            candidate.pin_timing = update.pin_timing;
          if (update.pair_anchors)
            candidate.pair_anchors = std::move(*update.pair_anchors);
          if (update.cohesion_groups) {
            candidate.cohesion_groups = std::move(*update.cohesion_groups);
            for (auto &group : candidate.cohesion_groups) {
              if (group.areas.empty()) {
                for (int i : group.nodes) {
                  require(i >= 0 && i < original,
                          "GP checkpoint cohesion member out of range");
                  group.areas.push_back(physical_area(i));
                }
              }
            }
          }
          if (update.density_reservations)
            candidate.density_reservations = *update.density_reservations;
          assign(candidate.node_size_x, update.node_size_x);
          assign(candidate.node_size_y, update.node_size_y);
          assign(candidate.pin_offset_x, update.pin_offset_x);
          assign(candidate.pin_offset_y, update.pin_offset_y);
          candidate.validate();
          for (int i = 0; i < original; ++i) {
            const bool resizable =
                i < d.num_movable && !d.node_macro.empty() && !d.node_macro[i];
            if (!resizable) {
              require(candidate.node_size_x[i] == d.node_size_x[i] &&
                          candidate.node_size_y[i] == d.node_size_y[i],
                      "GP checkpoint resized a macro or fixed node");
              for (int k = d.flat_node2pin_start[i];
                   k < d.flat_node2pin_start[i + 1]; ++k) {
                const int pin = d.flat_node2pin[k];
                require(candidate.pin_offset_x[pin] == d.pin_offset_x[pin] &&
                            candidate.pin_offset_y[pin] == d.pin_offset_y[pin],
                        "GP checkpoint changed a macro or fixed pin");
              }
            }
            require(candidate.node_size_x[i] <= width &&
                        candidate.node_size_y[i] <= height,
                    "GP checkpoint cell does not fit layout");
          }
          const bool pin_timing_changed = candidate.pin_timing != d.pin_timing;
          const bool reservations_changed =
              candidate.density_reservations != d.density_reservations;
          const bool anchors_changed = candidate.pair_anchors != d.pair_anchors;
          const bool cohesion_changed =
              candidate.cohesion_groups != d.cohesion_groups;
          // Regrouping an auxiliary guide preserves the optimizer history. An authored objective
          // changes the cost against which retained feasible samples were evaluated.
          const bool weights_changed =
              candidate.net_weights != d.net_weights || anchors_changed ||
              (cohesion_changed && !o.cohesion_auxiliary);
          if (anchors_changed) {
            d.pair_anchors = candidate.pair_anchors;
            model.pair_anchors = candidate.pair_anchors;
            forget_feasible();
          }
          if (cohesion_changed) {
            d.cohesion_groups = candidate.cohesion_groups;
            model.cohesion_groups = candidate.cohesion_groups;
            if (!o.cohesion_auxiliary)
              forget_feasible();
          }
          const bool geometry_changed =
              reservations_changed || pin_timing_changed ||
              candidate.node_size_x != model.node_size_x ||
              candidate.node_size_y != model.node_size_y ||
              candidate.pin_offset_x != d.pin_offset_x ||
              candidate.pin_offset_y != d.pin_offset_y;
          if (geometry_changed || weights_changed) {
            d.net_weights = candidate.net_weights;
            d.pin_timing = candidate.pin_timing;
            d.density_reservations = candidate.density_reservations;
            if (reservations_changed)
              fixed_reservation_charge.reset();
            if (pin_timing_changed || reservations_changed) {
              forget_feasible();
            }
            std::copy_n(candidate.node_size_x.begin(), original,
                        d.node_size_x.begin());
            std::copy_n(candidate.node_size_y.begin(), original,
                        d.node_size_y.begin());
            d.pin_offset_x = candidate.pin_offset_x;
            d.pin_offset_y = candidate.pin_offset_y;
          }
          objective_changed = geometry_changed;
          if (weights_changed && !geometry_changed) {
            // A new gradient needs a fresh BB step estimate, but neither the
            // density normalization nor Nesterov momentum should restart.
            model.net_weights = d.net_weights;
            if (trade.iteration) { // the same pose under the new weights
              Design pose = model;
              std::copy_n(trade.x.begin(), original, pose.node_x.begin());
              std::copy_n(trade.y.begin(), original, pose.node_y.begin());
              trade.price = detail::density_price(hpwl(pose), trade.excess,
                                                  o.stop_overflow);
            }
            spread_mobility = make_spread_mobility();
            restart = true;
            convergence.previous_hpwl = -1;
            convergence.stable_samples = 0;
            previous_hpwl = -1;
            forget_feasible();
          }
        }
        if (objective_changed) {
          // A resized cell may no longer fit at the saved coordinates. The
          // old overflow and wirelength also belong to the previous geometry.
          trade = {};
          reservation_accounting =
              reservation_accounting || !d.density_reservations.empty();
          reservation_map_dirty = true;
          spread_mobility = make_spread_mobility();
          area = 0;
          double inflated = 0;
          for (int i = 0; i < original; ++i) {
            const double a = d.node_size_x[i] * d.node_size_y[i];
            if (i < d.num_movable) {
              area += a;
              inflated += a * inflation[i];
            }
            if (!d.centroid_node_area.empty() &&
                (d.node_macro.empty() || !d.node_macro[i])) {
              d.centroid_node_area[i] = physical_area(i);
            }
            if (active(i)) {
              project(i, x[i], y[i]);
            }
          }
          inflated_ratio = area ? inflated / area : 1;
          const double capacity =
              o.target_density / (o.improved_routability ? inflated_ratio : 1);
          for (int i = 0; i < n; ++i) {
            const double factor = o.routability ? std::sqrt(inflation[i]) : 1;
            sx[i] = std::max(d.node_size_x[i] * factor,
                             active(i) && !sharp(i) ? std::sqrt(2.) * dx : 0.);
            sy[i] = std::max(d.node_size_y[i] * factor,
                             active(i) && !sharp(i) ? std::sqrt(2.) * dy : 0.);
            ox[i] = (d.node_size_x[i] - sx[i]) / 2;
            oy[i] = (d.node_size_y[i] - sy[i]) / 2;
            ratio[i] = sx[i] * sy[i] != 0
                           ? d.node_size_x[i] * d.node_size_y[i] *
                                 inflation[i] / (sx[i] * sy[i])
                           : 0;
            // Fixed obstacles keep target_density, as in the no-checkpoint
            // path; only scaled movable macros follow the compensation.
            if (!active(i)) {
              ratio[i] *= o.target_density;
            } else if (o.scale_macro_density && i < original &&
                       !d.node_macro.empty() && d.node_macro[i]) {
              ratio[i] *= o.routability_charge_compensation ? capacity
                                                            : o.target_density;
            }
          }
          // Rebuilding may also have replaced/reindexed the movable graph.
          // None of these new footprints carries the previous margin.
          margin_applied.clear();
          for (auto &g : d.cohesion_groups) {
            if (!g.areas.empty()) {
              for (size_t k = 0; k < g.nodes.size(); ++k) {
                const int i = g.nodes[k];
                if (d.node_macro.empty() || !d.node_macro[i]) {
                  g.areas[k] = physical_area(i);
                }
              }
            }
          }
          if (reservation_accounting)
            apply_reservation_fillers(capacity);
          model = d;
          model.node_x.assign(x.begin(), x.begin() + original);
          model.node_y.assign(y.begin(), y.begin() + original);
          model.node_size_x.resize(original);
          model.node_size_y.resize(original);
          model.build_maps();
          if (local_density) {
            local_density = std::make_unique<detail::LocalDensity>(
                model, o.local_density_bins, o.local_density_range,
                local_target, o.num_threads);
          }
          rebuild_macro_cell_density();
          t = 1;
          prev_x = x;
          prev_y = y;
          restart = true;
          last_checkpoint = global_iter + 1;
          // New weights/netlist make successive objective values incomparable.
          invalidate_external_route();
          // Do not restart the hard continuation deadline after an ECO.
          convergence.previous_hpwl = -1;
          convergence.previous_inflation = -1;
          convergence.stable_samples = 0;
          previous_overflow = -1;
          previous_hpwl = hpwl(model);
        }
      }
      if (step_recorder) {
        step_recorder->observe(model, x, y, global_iter + 1);
      }
      if (o.magnet_runtime) {
        o.magnet_runtime->observe(model, x, y, global_iter + 1);
      }
      if (o.macro_motion_observer) {
        o.macro_motion_observer(model, x, y, global_iter + 1);
      }
      if (o.observer && r.iterations % o.observer_interval == 0) {
        Design physical = model;
        std::copy_n(x.begin(), original, physical.node_x.begin());
        std::copy_n(y.begin(), original, physical.node_y.begin());
        o.observer(physical, PlacementStage::global_placement,
                   offset + r.iterations);
      }
      if (o.hold_overflow && (global_iter + 1) % 5 == 0) {
        Design physical = model;
        std::copy_n(x.begin(), original, physical.node_x.begin());
        std::copy_n(y.begin(), original, physical.node_y.begin());
        double floor = 0;
        const double now =
            overflow(physical, o.bins_x, o.bins_y, o.target_density,
                     o.scale_macro_density, o.macro_transparency.always,
                     exclusion_scale, true, &floor);
        if (held_overflow < 0) {
          held_overflow = std::max(now, 1e-6);
        } else {
          density_weight *=
              std::clamp(std::pow(now / held_overflow, 2), .7, 1.4);
          // Feedback changes the objective. Momentum and the BB gradient
          // history from its previous weight cannot extrapolate the new one.
          t = 1;
          prev_x = x;
          prev_y = y;
          restart = true;
        }
      }
      if ((global_iter + 1) % 20 == 0 ||
          (convergence.deadline && global_iter + 1 == convergence.deadline)) {
        Design physical = model;
        std::copy_n(x.begin(), original, physical.node_x.begin());
        std::copy_n(y.begin(), original, physical.node_y.begin());
        r.overflow =
            overflow(physical, o.bins_x, o.bins_y, o.target_density,
                     o.scale_macro_density, o.macro_transparency.always,
                     exclusion_scale, true, &r.overflow_floor);
        const double excess = excess_overflow(r.overflow, r.overflow_floor);
        if (cell_repulsion_scale < 0 && excess <= o.cell_repulsion_overflow) {
          cell_repulsion_scale = 0;
        }
        const double current_hpwl = hpwl(physical);
        const double selection_cost = selection_cost_of(physical, current_hpwl);
        if (guard_runaway && global_iter >= 39) {
          if (r.overflow < least_overflow - 1e-4) {
            least_overflow = r.overflow;
            least_hpwl = current_hpwl;
            least_weight = density_weight;
            least_x = x;
            least_y = y;
            least_iteration = global_iter + 1;
          } else if (least_iteration && best_feasible_x.empty() &&
                     excess > o.stop_overflow &&
                     r.overflow > least_overflow + .05 &&
                     current_hpwl > 4 * least_hpwl &&
                     density_weight > 100 * std::max(least_weight, 1e-12)) {
            runaway = true;
          }
          if (opacity_settled && (!fixed_macro_weight || progress >= 1)) {
            const double price =
                detail::density_price(current_hpwl, excess, o.stop_overflow);
            if (price < trade.price &&
                excess <= o.stop_overflow + std::min(o.stop_overflow, .1)) {
              trade = {x,          y,
                       price,      excess,
                       r.overflow, density_weight,
                       global_iter + 1};
            } else if (trade.excess > o.stop_overflow &&
                       price > overpriced_ratio * trade.price &&
                       density_weight >
                           overpriced_weight *
                               std::max(trade.density_weight, 1e-12)) {
              overpriced = true;
            }
          }
          // A plateau: the overflow has not fallen by 1% for this many
          // samples while the density weight grew 8x past the least-overflow
          // sample. More weight only spreads the cells further.
          if (o.runaway_plateau_samples > 0) {
            if (r.overflow < .99 * plateau_overflow) {
              plateau_overflow = r.overflow;
              plateau_samples = 0;
            } else if (++plateau_samples >= o.runaway_plateau_samples &&
                       least_iteration && best_feasible_x.empty() &&
                       excess > o.stop_overflow &&
                       density_weight > 8 * std::max(least_weight, 1e-12)) {
              runaway = true;
            }
          }
        }
        if (keep_feasible && opacity_settled &&
            global_iter >= 39 && inflated_ratio == 1 &&
            (!fixed_macro_weight || progress >= 1) &&
            excess <= o.stop_overflow && selection_cost < best_feasible_hpwl) {
          best_feasible_hpwl = selection_cost;
          best_feasible_x = x;
          best_feasible_y = y;
          best_feasible_iteration = global_iter + 1;
        }
        const auto overlaps = detail::macro_overlap_counts(physical);
        if (o.macro_align_weight > 0) {
          // Report the current legal-geometry candidates, not stale pairs from
          // before this iteration's move. The next force refreshes
          // independently.
          if (o.macro_align_global) {
            align_pairs = alignment_pairs(physical);
          }
          detail::macro_alignment(physical, align_pairs, 0, 0,
                                  o.macro_align_sigma, &align_residual,
                                  o.macro_align_global);
        }
        r.history.push_back(
            {global_iter + 1, r.overflow, current_hpwl, density_weight,
             route_overflow, inflated_ratio, overlaps.first, overlaps.second,
             overflow(physical, o.bins_x, o.bins_y, o.target_density), target,
             filler_scale, align_pairs.size(), align_residual, align_ramp});
        r.history.back().overflow_floor = r.overflow_floor;
        r.history.back().macro_opacity = transparent ? 0 : 1;
        r.history.back().macro_exclusion_scale =
            transparent ? 0 : exclusion_scale;
        r.history.back().local_density_weight = local_weight;
        r.history.back().pin_timing_cost = pin_timing_cost;
        const auto sampled_charge = current_reservation_charge(inflation);
        r.history.back().reserved_area = sampled_charge.virtual_area;
        r.history.back().materialized_reserved_area =
            sampled_charge.materialized_area;
        r.history.back().effective_filler_area = r.effective_filler_area;
        r.history.back().filler_count = r.filler_count;
        r.history.back().filler_area = r.filler_area;
        r.history.back().filler_size_x = r.filler_size_x;
        r.history.back().filler_size_y = r.filler_size_y;
        if (align_centroids) {
          detail::centroid_alignment(physical, 0, 0, o.centroid_align_sigma,
                                     o.target_density, &centroid_align_pairs,
                                     &centroid_align_residual);
          auto &sample = r.history.back();
          sample.centroid_align_pairs = centroid_align_pairs;
          sample.centroid_align_residual = centroid_align_residual;
          sample.centroid_align_ramp = centroid_align_ramp;
          sample.centroid_align_force = centroid_align_force;
          centroid_align_force = 0;
        }
        if (parent_centroids) {
          detail::centroid_parent_attraction(
              physical, 0, o.target_density, o.centroid_parent_outside,
              &centroid_parent_edges, &centroid_parent_distance);
          auto &sample = r.history.back();
          sample.centroid_parent_edges = centroid_parent_edges;
          sample.centroid_parent_max_distance = centroid_parent_distance;
          sample.centroid_parent_force = centroid_parent_force;
          centroid_parent_force = 0;
        }
        r.history.back().align_force = align_force_peak;
        align_force_peak = 0;
        r.history.back().macro_routing_force = macro_routing_force_peak;
        r.history.back().macro_routing_channels = macro_routing_channels_peak;
        macro_routing_force_peak = 0;
        macro_routing_channels_peak = 0;
        if (separate_circles) {
          const auto circles =
              detail::centroid_circle_overlaps(physical, o.target_density);
          auto &sample = r.history.back();
          sample.centroid_overlaps = circles.overlaps;
          sample.centroid_max_overlap = circles.maximum;
          sample.centroid_repulsion_weight = centroid_repulsion_weight;
          r.centroid.circle_overlaps = circles.overlaps;
          r.centroid.max_circle_overlap = circles.maximum;
          r.centroid.circles_converged =
              circles.maximum <= o.centroid_stop_overlap;
          r.centroid.effective_repulsion_weight = centroid_repulsion_weight;
        }
        const bool settled =
            opacity_settled && global_iter + 1 >= o.min_iterations &&
            iter + 1 >= o.min_slice_iterations && excess <= o.stop_overflow &&
            (!o.macro_align_weight || global_iter >= o.macro_align_full) &&
            (!align_centroids || global_iter >= o.centroid_align_full) &&
            (!fixed_macro_weight || progress >= 1);
        const bool geometry_feasible =
            settled && (!centroids || global_iter + 1 >= o.centroid_ramp) &&
            (!separate_circles || r.centroid.circles_converged);
        const bool macro_pulls_ready =
            macro_pull_changed < 0 || global_iter + 1 - macro_pull_changed >=
                                          o.macro_pull_settle_iterations;
        const bool geometry_ready =
            geometry_feasible && global_iter + 1 > last_checkpoint &&
            std::none_of(movable_holds.begin(), movable_holds.end(),
                         [](int hold) { return hold > 0; }) &&
            macro_pulls_ready &&
            (!density_gated_checkpoints || checkpoint_invoked);
        if (o.post_density_factor) {
          const int iteration = global_iter + 1;
          if (geometry_feasible && !convergence.density_iteration) {
            convergence.density_iteration = iteration;
            convergence.deadline = static_cast<int>(std::min<double>(
                std::numeric_limits<int>::max(),
                std::floor(iteration * (1 + o.post_density_factor))));
            convergence.previous_hpwl = -1;
            convergence.previous_inflation = -1;
            convergence.stable_samples = 0;
          }
          const auto close = [&](double previous, double current) {
            return previous >= 0 &&
                   std::abs(current - previous) <=
                       o.convergence_tolerance *
                           std::max(
                               {std::abs(previous), std::abs(current), 1e-12});
          };
          const bool stable =
              settled && close(convergence.previous_hpwl, current_hpwl) &&
              close(convergence.previous_inflation, inflated_ratio);
          convergence.stable_samples =
              stable ? convergence.stable_samples + 1 : 0;
          convergence.previous_hpwl = current_hpwl;
          convergence.previous_inflation = inflated_ratio;
        }
        const bool route_candidate =
            active_route == RouteModel::external
                ? (geometry_ready && external_last >= 0 &&
                   route_hold >= o.route.hold &&
                   (!o.post_density_factor || convergence.stable_samples >= 2))
            : o.post_density_factor
                ? convergence.stable_samples >= 2
                : (geometry_ready && o.route.probe);
        bool route_measured = false;
        if (route_candidate && o.routability) {
          // External samples are expensive host router invocations. Consume
          // their retained result here; convergence checks must not silently
          // replace the requested cadence with the history-sample interval.
          RudyResult route;
          if (active_route == RouteModel::external) {
            route.overflow = route_overflow;
            route.max_utilization = route_peak_utilization;
          } else {
            route = estimate_route(physical, global_iter + 1);
          }
          if (o.route.probe && !r.route_probed && geometry_ready &&
              active_route == RouteModel::rudy) {
            r.route_probed = true;
            auto probe = measure_route(physical, RouteModel::rsmt);
            r.route_probe_overflow = probe.overflow;
            r.route_switch_rudy = route.overflow;
            r.route_switch_rsmt = probe.overflow;
            if (probe.overflow > o.route.target_overflow) {
              active_route = r.route_model = RouteModel::rsmt;
              r.route_switch_iteration = global_iter + 1;
              probe_deadline =
                  std::min(o.max_iterations + offset,
                           global_iter + 1 + o.route.probe_iterations);
              convergence.stable_samples = 0;
              route = std::move(probe);
            }
          }
          route_peak_utilization = route.max_utilization;
          route_overflow = route.overflow;
          r.history.back().route_overflow = route_overflow;
          route_measured = true;
        }
        if (o.post_density_factor || probe_deadline ||
            active_route == RouteModel::external) {
          r.objective_converged =
              (!density_gated_checkpoints || checkpoint_invoked) &&
              route_candidate &&
              convergence.stable_samples >= (o.post_density_factor ? 2 : 0) &&
              (!o.routability || route_overflow <= o.route.target_overflow ||
               (r.route_probed && r.route_probe_overflow >= 0 &&
                r.route_probe_overflow <= o.route.target_overflow));
          r.continuation_limit =
              probe_deadline ? global_iter + 1 >= probe_deadline
                             : (convergence.deadline &&
                                global_iter + 1 >= convergence.deadline);
          r.density_iteration = convergence.density_iteration;
          r.continuation_deadline =
              probe_deadline ? probe_deadline : convergence.deadline;
          r.timing_observed = convergence.timing_observed;
          r.timing_satisfied = convergence.timing_satisfied;
        }
        route_history(r.history.back());
        if (o.magnet_runtime) {
          o.magnet_runtime->sample(physical, r.history.back());
        }
        if (o.progress_observer) {
          o.progress_observer(r.history.back());
        }
        if (o.magnet_runtime && !o.magnet_runtime->pending.empty()) {
          break;
        }
        const bool magnet_ready =
            !o.magnet_runtime || o.magnet_runtime->ready(global_iter + 1);
        if (!o.trial_tuning && magnet_ready && geometry_ready &&
            iter + 1 >= forced_until &&
            ((!o.post_density_factor && !probe_deadline &&
              active_route != RouteModel::external) ||
             r.objective_converged)) {
          r.density_stalled = r.overflow > o.stop_overflow;
          r.converged = !r.density_stalled;
          if (try_extend(iter + 1, global_iter + 1)) {
            continue;
          }
          break;
        }
        if (iter + 1 >= o.min_slice_iterations && !o.trial_tuning &&
            iter + 1 >= forced_until && r.continuation_limit &&
            macro_pulls_ready && magnet_ready) {
          if (try_extend(iter + 1, global_iter + 1)) {
            continue;
          }
          break;
        }
        const bool post_sample =
            track_post_density && (geometry_ready || !post_best.empty());
        double post_violation = 0;
        if (post_sample && o.routability) {
          // Score this sample on the current geometry. The inflation
          // estimate behind route_overflow is up to 19 steps old.
          const double measured =
              route_measured || active_route == RouteModel::external
                  ? route_overflow
                  : measure_route(physical, active_route, false).overflow;
          post_violation = std::max(0., measured - o.route.target_overflow);
        }
        if (post_sample && !post_best.empty() &&
            post_best.model != active_route) {
          post_best = {}; // a new routing model rescales the violation
        }
        if (post_sample && geometry_ready) {
          const auto keep = [&](PostDensitySample &slot) {
            slot.x = x;
            slot.y = y;
            slot.cost = selection_cost;
            slot.violation = post_violation;
            slot.density_weight = density_weight;
            slot.excess = excess;
            slot.iteration = global_iter + 1;
          };
          const bool first = post_best.empty();
          auto &shortest = post_best.shortest;
          auto &least = post_best.least_violation;
          if (first || selection_cost < shortest.cost) {
            keep(shortest);
          }
          if (first || post_violation < least.violation ||
              (post_violation == least.violation &&
               selection_cost < least.cost)) {
            keep(least);
          }
          post_best.model = active_route;
          // Progress is a wirelength gain beyond the convergence tolerance or
          // a routing gain beyond the noise band. A slow creep within either
          // cannot extend the continuation.
          if (first || selection_cost < post_best.anchor_cost *
                                            (1 - o.convergence_tolerance)) {
            post_best.anchor_cost = selection_cost;
            post_best.improved = global_iter + 1;
          }
          if (first ||
              post_violation < post_best.anchor_violation -
                                   route_band(post_best.anchor_violation)) {
            post_best.anchor_violation = post_violation;
            post_best.improved = global_iter + 1;
          }
        }
        // Density was feasible, nothing improved for the patience window and
        // the current iterate drifted materially away from a retained sample
        // (feasible or not): further steps only trade wirelength for the
        // density weight's overshoot or an unreachable route target. Without
        // drift the continuation runs on unchanged. Pending model switches,
        // probes and gated checkpoints finish first.
        if (post_sample && !post_best.empty() &&
            global_iter + 1 - post_best.improved >= o.post_density_patience &&
            global_iter + 1 >= o.min_iterations &&
            iter + 1 >= o.min_slice_iterations && macro_pulls_ready &&
            (!o.route.probe || r.route_probed) &&
            (!density_gated_checkpoints || checkpoint_invoked) &&
            std::none_of(movable_holds.begin(), movable_holds.end(),
                         [](int hold) { return hold > 0; }) &&
            drifted_from(selection_cost, post_violation,
                         excess <= o.stop_overflow, global_iter + 1)) {
          r.post_density_plateau = true;
          break;
        }
        // A routing estimate can retain irreducible congestion around fixed
        // macros/IO even after cell density and wirelength have settled. A
        // complete, unchanged window without meaningful route improvement
        // is a phase handoff, never evidence that the route target was met.
        if (o.routability && o.post_density_factor && geometry_ready &&
            !state && !o.magnet_runtime && !o.trial_tuning && !centroids &&
            !o.movable_update && !o.macro_pull_update &&
            !o.macro_align_weight && !fixed_macro_weight &&
            !(o.cohesion_weight && !o.cohesion_auxiliary) && !o.order_weight && !macro_routing &&
            !o.route.probe && global_iter + 1 < offset + o.max_iterations &&
            route_overflow > o.route.target_overflow && r.history.size() >= 6 &&
            std::none_of(d.node_macro.begin(),
                         d.node_macro.begin() + std::min(d.node_macro.size(),
                                                         size_t(d.num_movable)),
                         [](auto macro) { return macro != 0; })) {
          const auto first = r.history.end() - 6;
          double min_cost = first->wire_cost(), max_cost = min_cost;
          double min_inflation = first->inflation_area_ratio;
          double max_inflation = min_inflation;
          double early_route = std::numeric_limits<double>::infinity();
          double late_route = early_route;
          bool unchanged = first->iteration > last_checkpoint;
          for (auto sample = first; sample != r.history.end(); ++sample) {
            min_cost = std::min(min_cost, sample->wire_cost());
            max_cost = std::max(max_cost, sample->wire_cost());
            min_inflation =
                std::min(min_inflation, sample->inflation_area_ratio);
            max_inflation =
                std::max(max_inflation, sample->inflation_area_ratio);
            unchanged &=
                excess_overflow(sample->overflow, sample->overflow_floor) <=
                    o.stop_overflow &&
                sample->route_sampled && sample->route_model == active_route &&
                std::isfinite(sample->route_overflow) &&
                sample->route_overflow > o.route.target_overflow;
            auto &best = sample - first < 3 ? early_route : late_route;
            best = std::min(best, sample->route_overflow);
          }
          if (unchanged && first->iteration + 100 <= global_iter + 1 &&
              max_cost - min_cost <= .01 * std::max(max_cost, 1e-12) &&
              max_inflation - min_inflation <= .01 * max_inflation &&
              late_route >= .99 * early_route) {
            r.route_stalled = true;
            break;
          }
        }
        // A fixed grid can impose a residual overflow floor on small cells.
        // Once both geometry metrics plateau despite substantially stronger
        // density pressure, more GP steps only amplify that penalty. Hand the
        // current cell placement to legalization without calling it converged.
        // Restrict this to static cell solves: continuation, moving macros and
        // scheduled objectives must finish their own transitions first.
        if (o.adaptive_density && o.post_density_factor && !state &&
            !o.magnet_runtime && !o.trial_tuning && !centroids &&
            !o.movable_update && !o.macro_pull_update &&
            !o.macro_align_weight && !fixed_macro_weight &&
            !(o.cohesion_weight && !o.cohesion_auxiliary) && !o.order_weight && !macro_routing &&
            !o.route.probe && opacity_settled &&
            macro_pulls_ready &&
            std::none_of(movable_holds.begin(), movable_holds.end(),
                         [](int hold) { return hold > 0; }) &&
            global_iter + 1 >= o.min_iterations &&
            r.overflow > o.stop_overflow && r.history.size() >= 6 &&
            (!o.routability || route_overflow <= o.route.target_overflow) &&
            std::none_of(d.node_macro.begin(),
                         d.node_macro.begin() + std::min(d.node_macro.size(),
                                                         size_t(d.num_movable)),
                         [](auto macro) { return macro != 0; })) {
          const auto first = r.history.end() - 6;
          double min_cost = first->wire_cost(), max_cost = min_cost;
          double min_overflow = first->overflow, max_overflow = first->overflow;
          bool unchanged = first->iteration > last_checkpoint;
          for (auto sample = first; sample != r.history.end(); ++sample) {
            min_cost = std::min(min_cost, sample->wire_cost());
            max_cost = std::max(max_cost, sample->wire_cost());
            min_overflow = std::min(min_overflow, sample->overflow);
            max_overflow = std::max(max_overflow, sample->overflow);
            unchanged &= sample->inflation_area_ratio == 1;
          }
          // Use the whole window's range, not adjacent deltas: slow drift and
          // oscillation must not masquerade as convergence. One percent is an
          // internal stagnation threshold, independent of requested accuracy.
          if (unchanged && first->iteration + 100 <= global_iter + 1 &&
              first->density_weight > 0 &&
              density_weight >= 4 * first->density_weight &&
              max_cost - min_cost <= .01 * std::max(max_cost, 1e-12) &&
              max_overflow - min_overflow <= .01 * max_overflow) {
            r.density_stalled = true;
            break;
          }
        }
        // See guard_runaway and trade: stop pushing the spread.
        if (runaway || overpriced) {
          r.density_stalled = true;
          break;
        }
        if (separate_circles && global_iter + 1 >= o.centroid_ramp &&
            !r.centroid.circles_converged) {
          const double improvement =
              (previous_circle_overlap - r.centroid.max_circle_overlap) /
              std::max(previous_circle_overlap, 1e-12);
          if (improvement < .1) {
            centroid_repulsion_weight =
                std::min(centroid_repulsion_weight * 2,
                         o.centroid_repulsion_weight * 10000);
          }
          previous_circle_overlap = r.centroid.max_circle_overlap;
        }
        double growth = 1.15;
        if (o.adaptive_density) {
          const double improvement =
              previous_overflow > 0
                  ? (previous_overflow - r.overflow) / previous_overflow
                  : 1;
          // This update runs once per twenty solver iterations. A compact
          // quadratic seed can normalize the first density weight orders of
          // magnitude below a dispersed seed; weak updates then spend most
          // of the iteration budget waiting for density to matter. Double
          // the penalty while stalled and continue a gentler ramp while
          // spreading, retaining the wirelength-growth brake below.
          growth = o.density_upper_bound ? (improvement < .05 ? 1.4 : 1.05)
                                         : (improvement < .05 ? 2.0 : 1.2);
          if (previous_hpwl > 0 && current_hpwl > previous_hpwl * 1.2) {
            growth = std::min(growth, 1.05);
          }
        }
        previous_overflow = r.overflow;
        previous_hpwl = current_hpwl;
        // Adaptive recovery may deliberately continue after reaching density
        // feasibility to improve wirelength or collect timing feedback. A
        // feasible sample is not stagnation: escalating its penalty would
        // overwhelm wirelength throughout the rest of the slice. Resume the
        // ramp only if density violates its target again. Preserve the legacy
        // non-adaptive schedule for callers that request it explicitly.
        if (!o.hold_overflow &&
            ((!o.adaptive_density && !separate_circles &&
              !o.density_upper_bound && !o.post_density_factor) ||
             excess > o.stop_overflow)) {
          density_weight = std::min(density_weight * growth, 1e12);
        }
      }
      if (retain_checkpoint) {
        retained_checkpoint = RetainedCheckpoint{d,
                                                 model,
                                                 save_state(global_iter + 1),
                                                 restart,
                                                 r.overflow,
                                                 sx,
                                                 sy,
                                                 ox,
                                                 oy,
                                                 ratio,
                                                 r.effective_filler_area};
      }
    }
    r.density_weight = density_weight;
    r.centroid.completed = r.centroid.started;
    if (o.magnet_runtime) {
      o.magnet_runtime->density_initialized = density_initialized;
      auto &routing = o.magnet_runtime->routing.emplace();
      routing.model = active_route;
      routing.probe_deadline = probe_deadline;
      copy_route_switch(routing, r);
      o.magnet_runtime->convergence = convergence;
      o.magnet_runtime->checkpoint_invoked = checkpoint_invoked;
      o.magnet_runtime->macro_pulls = std::move(macro_pulls);
      o.magnet_runtime->macro_pull_changed = macro_pull_changed;
    }
    if (density_gated_checkpoints || o.magnet_runtime) {
      // A forced cap need not coincide with a 20-iteration history sample.
      r.timing_observed = convergence.timing_observed;
      r.timing_satisfied = convergence.timing_satisfied;
      r.density_iteration = convergence.density_iteration;
      r.continuation_deadline =
          probe_deadline ? probe_deadline : convergence.deadline;
    }
    if (state) {
      next = save_state(offset + r.iterations);
    }
    // An earlier objective sample can win selection. Its pose may predate a
    // still-active pin, so retain the actual anchors across that selection.
    std::vector<MovablePosition> final_pins;
    if (o.interact) {
      for (int i = 0; i < d.num_movable; ++i)
        if (interact_pins[i])
          final_pins.push_back({i, x[i], y[i], 0});
    }
    r.selected_iteration =
        restored_selection ? restored_selection : offset + r.iterations;
    if (guard_runaway && least_iteration && !restored_selection &&
        best_feasible_x.empty() && !r.history.empty() &&
        least_x.size() == x.size() && least_y.size() == y.size() &&
        (runaway || (r.history.back().overflow >= least_overflow &&
                     r.history.back().hpwl > 4 * least_hpwl))) {
      std::fprintf(stderr,
                   "[WARNING] GP runaway: overflow %.3f at %.4g HPWL (weight "
                   "%.3g) after the least-overflow sample %.3f at %.4g "
                   "(iteration %d); returning that sample\n",
                   r.history.back().overflow, r.history.back().hpwl,
                   density_weight, least_overflow, least_hpwl,
                   least_iteration);
      // The sample is a pose of the movable cells. Fixed nodes stay where
      // they are now: a terminal update after the sample moved zero-area
      // terminals (boundary pins of the macro stage), and returning their
      // older coordinates moved fixed nodes (NVDLA O at density 0.5: "kernel
      // moved a fixed node").
      std::copy(x.begin() + d.num_movable, x.begin() + original,
                least_x.begin() + d.num_movable);
      std::copy(y.begin() + d.num_movable, y.begin() + original,
                least_y.begin() + d.num_movable);
      x = std::move(least_x);
      y = std::move(least_y);
      r.density_weight = least_weight;
      r.selected_iteration = least_iteration;
      r.density_stalled = true;
      r.converged = false;
    } else
    if (keep_feasible && inflated_ratio == 1 &&
        !best_feasible_x.empty()) {
      x = std::move(best_feasible_x);
      y = std::move(best_feasible_y);
      r.selected_iteration = best_feasible_iteration;
    } else if (track_post_density && !post_best.empty() &&
               !r.objective_converged && !restored_selection) {
      // Unconverged exits (plateau, stall, budget, cap) return the retained
      // sample the last iterate drifted from (see drifted_from); otherwise
      // the last iterate stands, as before. Inflation is a GP-only charge, so
      // the coordinates stand on their own.
      Design physical = model;
      std::copy_n(x.begin(), original, physical.node_x.begin());
      std::copy_n(y.begin(), original, physical.node_y.begin());
      double floor = 0;
      const double last_overflow = overflow(
          physical, o.bins_x, o.bins_y, o.target_density, o.scale_macro_density,
          o.macro_transparency.always, exclusion_scale, true, &floor);
      const double last_excess = excess_overflow(last_overflow, floor);
      const bool last_feasible = last_excess <= o.stop_overflow;
      const double last_cost = selection_cost_of(physical, hpwl(physical));
      double last_violation = 0;
      if (o.routability) {
        last_violation = std::max(
            0., (active_route == RouteModel::external
                     ? route_overflow
                     : measure_route(physical, active_route, false).overflow) -
                    o.route.target_overflow);
      }
      auto *chosen = drifted_from(last_cost, last_violation, last_feasible,
                                  offset + r.iterations, last_excess);
      if (chosen) {
        x = std::move(chosen->x);
        y = std::move(chosen->y);
        r.density_weight = chosen->density_weight;
        r.selected_iteration = chosen->iteration;
        r.post_density_best_iteration = chosen->iteration;
      }
    }
    if (trade.excess > o.stop_overflow && !restored_selection &&
        trade.x.size() == x.size() && trade.y.size() == y.size()) {
      Design physical = model;
      std::copy_n(x.begin(), original, physical.node_x.begin());
      std::copy_n(y.begin(), original, physical.node_y.begin());
      double floor = 0;
      const double last_overflow = overflow(
          physical, o.bins_x, o.bins_y, o.target_density, o.scale_macro_density,
          o.macro_transparency.always, exclusion_scale, true, &floor);
      const double last_hpwl = hpwl(physical);
      // Also after an early stop: a restored sample may be worth its price.
      if (detail::density_price(last_hpwl, excess_overflow(last_overflow, floor),
                                o.stop_overflow) >
          overpriced_ratio * trade.price) {
        std::fprintf(stderr,
                     "[WARNING] GP runaway: overflow %.3f at %.4g HPWL after a "
                     "sample with %.3f at %.4g (iteration %d); returning that "
                     "sample\n",
                     last_overflow, last_hpwl, trade.overflow,
                     trade.price * o.stop_overflow /
                         std::max(trade.excess, o.stop_overflow),
                     trade.iteration);
        // Fixed nodes stay where they are now, as above.
        std::copy(x.begin() + d.num_movable, x.begin() + original,
                  trade.x.begin() + d.num_movable);
        std::copy(y.begin() + d.num_movable, y.begin() + original,
                  trade.y.begin() + d.num_movable);
        x = std::move(trade.x);
        y = std::move(trade.y);
        r.density_weight = trade.density_weight;
        r.selected_iteration = trade.iteration;
        r.density_stalled = true;
        r.converged = false;
      }
    }
    if (!final_pins.empty() && o.legalize && d.node_legalize_fixed.empty())
      d.node_legalize_fixed.resize(original);
    for (const auto &pin : final_pins) {
      x[pin.node] = pin.x;
      y[pin.node] = pin.y;
      if (o.legalize)
        d.node_legalize_fixed[pin.node] = 1;
    }
    d.node_x = std::move(x);
    d.node_y = std::move(y);
    d.node_x.resize(original);
    d.node_y.resize(original);
    d.node_size_x.resize(original);
    d.node_size_y.resize(original);
    d.build_maps();
    if (o.observer && (r.iterations % o.observer_interval != 0 ||
                       r.selected_iteration != offset + r.iterations)) {
      o.observer(d, PlacementStage::global_placement, offset + r.iterations);
    }
  }
  r.global_placement_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - gp_start)
          .count();
  r.overflow =
      overflow(d, o.bins_x, o.bins_y, o.target_density, o.scale_macro_density,
               o.macro_transparency.always, 1, true, &r.overflow_floor);
  if (separate_circles) {
    const auto circles = detail::centroid_circle_overlaps(d, o.target_density);
    r.centroid.circle_overlaps = circles.overlaps;
    r.centroid.max_circle_overlap = circles.maximum;
    r.centroid.circles_converged = circles.maximum <= o.centroid_stop_overlap;
  }
  // The checkpoint and objective criteria only exist once the GP loop ran;
  // otherwise only the overflow test applies.
  const bool gp_ran = d.num_movable && o.max_iterations;
  r.converged =
      !r.density_stalled && !r.route_stalled &&
      (!gp_ran || !o.checkpoint_after_density || !o.checkpoint ||
       !o.checkpoint_interval || (state && next.checkpoint_invoked) ||
       (o.magnet_runtime && o.magnet_runtime->checkpoint_invoked) ||
       std::any_of(r.checkpoint_history.begin(), r.checkpoint_history.end(),
                   [](const auto &sample) { return sample.invoked; })) &&
      (!gp_ran ||
       (!o.post_density_factor && r.route_model != RouteModel::external) ||
       r.objective_converged) &&
      r.overflow <= o.stop_overflow &&
      (!separate_circles || r.centroid.circles_converged) &&
      (!align_centroids || r.iterations > o.centroid_align_full) &&
      (!o.macro_align_weight ||
       (warm ? state->iteration : o.iteration_offset) + r.iterations >
           o.macro_align_full) &&
      (!o.magnet_runtime ||
       o.magnet_runtime->ready(o.iteration_offset + r.iterations));
  const int completed_iteration =
      (warm ? state->iteration : o.iteration_offset) + r.iterations;
  if (o.legalize && d.num_movable) {
    if (o.before_legalize) {
      o.before_legalize(d);
      d.validate();
    }
    if (o.macro_snap) {
      const auto before = d;
      const auto snap =
          o.macro_snap_regular
              ? detail::macro_regular_snap(d, o.macro_snap_options,
                                           o.macro_snap_weight)
              : detail::macro_align_snap(d, o.macro_snap_tolerance,
                                         o.macro_snap_weight);
      AlignmentReport times;
      detail::legalize(d, aux_x, aux_y, &snap, &times, o.after_macro_legalize,
                       o.macro_only_legalize);
      r.alignment = detail::macro_alignment_report(before, d, snap);
      r.alignment.macro_legalization_seconds = times.macro_legalization_seconds;
      r.alignment.cell_legalization_seconds = times.cell_legalization_seconds;
    } else {
      detail::legalize(d, aux_x, aux_y, nullptr, &r.alignment,
                       o.after_macro_legalize, o.macro_only_legalize);
    }
    std::string legality_reason;
    const bool legal =
        o.macro_only_legalize
            ? macros_are_legal(d, &legality_reason)
            : is_legal(d, &legality_reason) && detail::kernel_is_legal(d);
    if (!legal) {
      throw std::runtime_error("DREAMPlace legalization failed: insufficient "
                               "row space or unsupported geometry: " +
                               legality_reason);
    }
    if (o.observer) {
      o.observer(d, PlacementStage::legalization, completed_iteration);
    }
    if (o.detailed_place && !d.net_weights.empty()) {
      const auto detail_start = std::chrono::steady_clock::now();
      detail::detailed_place(d, aux_x, aux_y, o.num_threads,
                             o.macro_snap || bool(o.after_macro_legalize),
                             o.detailed_iterations, &r.detailed_history);
      r.detailed_placement_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        detail_start)
              .count();
      if (o.observer) {
        o.observer(d, PlacementStage::detailed_placement, completed_iteration);
      }
    }
  }
  r.legal = is_legal(d);
  r.hpwl = hpwl(d);
  const auto final_charge = reservation_charge(d);
  r.reserved_area = final_charge.virtual_area;
  r.materialized_reserved_area = final_charge.materialized_area;
  r.physical_overflow = reservation_accounting
                            ? overflow(d, o.bins_x, o.bins_y, o.target_density,
                                       o.scale_macro_density, false, 1, false)
                            : r.overflow;
  for (int i = d.num_movable; i < original; ++i) {
    if (d.node_x[i] != model.node_x[i] || d.node_y[i] != model.node_y[i]) {
      throw std::runtime_error("kernel moved a fixed node");
    }
  }
  d.node_legalize_fixed.clear();
  if (o.observer) {
    o.observer(d, PlacementStage::finished, completed_iteration);
  }
  if (state && next.signature) {
    *destination = std::move(next);
  }
  if ((o.checkpoint && o.checkpoint_interval > 0) || o.before_legalize ||
      o.after_macro_legalize) {
    design = std::move(d);
    return r;
  }
  design.node_x = std::move(d.node_x);
  design.node_y = std::move(d.node_y);
  return r;
}
} // namespace DreamPlace::native
