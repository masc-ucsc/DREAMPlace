// BSD-3-Clause. See LICENSE.
#include "dreamplace/native/rudy.hpp"
#include "dreamplace/native/rudy_tree.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "rudy/src/parameters.h"

namespace DreamPlace::native {
namespace {
template <typename T> inline DEFINE_NET_WIRING_DISTRIBUTION_MAP_WEIGHT;
struct Rect {
  double xl, yl, xh, yh;
  double area() const { return std::max(0., xh - xl) * std::max(0., yh - yl); }
};
Rect intersect(Rect a, Rect b) {
  return {std::max(a.xl, b.xl), std::max(a.yl, b.yl), std::min(a.xh, b.xh),
          std::min(a.yh, b.yh)};
}
// Non-overlapping free rectangles: subtract the UNION of macro footprints,
// including overlapping macros during GP, without subtracting capacity twice.
void subtract(std::vector<Rect> &free, Rect obstacle) {
  std::vector<Rect> next;
  for (auto a : free) {
    auto b = intersect(a, obstacle);
    if (b.area() <= 0) {
      next.push_back(a);
      continue;
    }
    for (auto piece :
         {Rect{a.xl, a.yl, b.xl, a.yh}, Rect{b.xh, a.yl, a.xh, a.yh},
          Rect{b.xl, a.yl, b.xh, b.yl}, Rect{b.xl, b.yh, b.xh, a.yh}})
      if (piece.area() > 0)
        next.push_back(piece);
  }
  free = std::move(next);
}
} // namespace

struct RudyMaskSnapshot::Data {
  struct Deposit {
    int bin;
    double horizontal, vertical;
  };
  struct Net {
    std::vector<Deposit> deposits;
    int measured = 0, degenerate = 0, unroutable = 0;
    double detour = 0;
  };
  struct Pin {
    int net, bin;
    bool blocked;
    double access;
  };
  size_t remaining = 0;
  void reserve_event() {
    if (remaining == 0)
      throw std::invalid_argument("RUDY snapshot contribution budget exceeded");
    --remaining;
  }
  std::vector<std::uint8_t> enabled;
  std::vector<double> blocked_fraction;
  std::vector<Net> nets;
  std::vector<Pin> pins;
};
// Replay cached events exactly as obstacle_rudy_impl applied them.
static void replay(RudyResult &r, const RudyMaskSnapshot::Data::Pin &pin) {
  if (pin.blocked)
    r.pin_utilization[pin.bin] = std::max(r.pin_utilization[pin.bin], 2.);
  r.pin_utilization[pin.bin] += pin.access;
}
static void replay(RudyResult &r,
                   const RudyMaskSnapshot::Data::Deposit &deposit) {
  r.horizontal[deposit.bin] += deposit.horizontal;
  r.vertical[deposit.bin] += deposit.vertical;
}
static void finish_obstacle_result(RudyResult &r) {
  const auto count = r.horizontal.size();
  detail::accumulate_overflow(r);
  r.overflow += double(r.unroutable_nets + r.blocked_pins) / count;
  if (r.unroutable_nets || r.blocked_pins)
    r.max_utilization = std::max(r.max_utilization, 2.);
  if (!std::isfinite(r.overflow) || !std::isfinite(r.max_utilization))
    throw std::invalid_argument("obstacle RUDY overflow");
}
// Obstacle-aware RUDY remains a demand estimator, not a detailed router. It
// spreads wire demand only over the exact free area of each bin. A macro that
// cuts the whole projected corridor forces that corridor around a macro edge;
// the extra Manhattan excursion contributes demand too. Full-core barriers and
// boxes with no free area are reported, never given artificial routing
// capacity.
static RudyResult obstacle_rudy_impl(const Design &d, const RudyOptions &o,
                                     RudyMaskSnapshot::Data *snapshot) {
  const auto &l = d.layout;
  const Rect core{l.xl, l.yl, l.xh, l.yh};
  const double dx = (l.xh - l.xl) / o.bins_x, dy = (l.yh - l.yl) / o.bins_y;
  const double gx = std::min(dx, l.site_width), gy = std::min(dy, l.row_height);
  const int count = o.bins_x * o.bins_y;
  auto bx = [&](double x) {
    return detail::clamped_bin(x, l.xl, dx, o.bins_x);
  };
  auto by = [&](double y) {
    return detail::clamped_bin(y, l.yl, dy, o.bins_y);
  };
  auto bins = [&](Rect a, const auto &visit) {
    for (int x = bx(a.xl); x <= bx(a.xh); ++x)
      for (int y = by(a.yl); y <= by(a.yh); ++y)
        visit(x * o.bins_y + y);
  };
  std::vector<Rect> obstacles;
  std::vector<int> macro(d.node_x.size(), -1);
  std::vector<std::vector<int>> blockers(count);
  std::vector<std::vector<Rect>> free(count);
  for (int x = 0; x < o.bins_x; ++x)
    for (int y = 0; y < o.bins_y; ++y)
      free[x * o.bins_y + y].push_back({l.xl + x * dx, l.yl + y * dy,
                                        l.xl + (x + 1) * dx,
                                        l.yl + (y + 1) * dy});
  const auto add_obstacle = [&](Rect b) {
    const int id = int(obstacles.size());
    obstacles.push_back(b);
    bins(b, [&](int k) {
      blockers[k].push_back(id);
      subtract(free[k], b);
    });
    return id;
  };
  for (const auto &r : d.routing_exclusions) {
    auto b = intersect(core, {r[0], r[1], r[2], r[3]});
    if (b.area() > 0)
      add_obstacle(b);
  }
  for (int i = 0; o.macro_blockages && i < int(d.node_macro.size()); ++i) {
    if (!d.node_macro[i] || d.placement_mask(i) != PlacementMask::none)
      continue;
    // GP occupancy envelopes include halos; those halos are routing whitespace,
    // not SRAM body. Recover the physical footprint in the native padded solve.
    const double px = d.node_pad_x.empty() ? 0 : d.node_pad_x[i];
    const double py = d.node_pad_y.empty() ? 0 : d.node_pad_y[i];
    const double scale = i >= d.num_movable ? o.fixed_macro_scale : 1;
    const double inset_x = (d.node_size_x[i] - 2 * px) * (1 - scale) / 2;
    const double inset_y = (d.node_size_y[i] - 2 * py) * (1 - scale) / 2;
    Rect b =
        intersect(core, {d.node_x[i] + px + inset_x, d.node_y[i] + py + inset_y,
                         d.node_x[i] + d.node_size_x[i] - px - inset_x,
                         d.node_y[i] + d.node_size_y[i] - py - inset_y});
    if (b.area() <= 0)
      continue;
    macro[i] = add_obstacle(b);
  }
  RudyResult r;
  if (snapshot) {
    snapshot->enabled = d.net_mask;
    snapshot->nets.resize(d.net_mask.size());
  }
  const auto mark = [&](int net, int kind) {
    if (kind == 0) {
      ++r.measured_nets;
      if (snapshot)
        ++snapshot->nets[net].measured;
    }
    if (kind == 1) {
      ++r.degenerate_nets;
      if (snapshot)
        ++snapshot->nets[net].degenerate;
    }
    if (kind == 2) {
      ++r.unroutable_nets;
      if (snapshot)
        ++snapshot->nets[net].unroutable;
    }
  };
  r.horizontal.resize(count);
  r.vertical.resize(count);
  r.pin_utilization.resize(count);
  r.blocked_fraction.resize(count);
  std::vector<double> available(count);
  for (int k = 0; k < count; ++k) {
    for (auto a : free[k])
      available[k] += a.area();
    r.blocked_fraction[k] = std::clamp(1 - available[k] / (dx * dy), 0., 1.);
  }
  // Exact free-space connectivity, including sub-bin channels. Bins alone can
  // miss a thin full-height wall or incorrectly close a narrow legal channel.
  std::vector<int> starts(count + 1);
  for (int k = 0; k < count; ++k)
    starts[k + 1] = starts[k] + int(free[k].size());
  std::vector<int> parent(starts.back());
  std::iota(parent.begin(), parent.end(), 0);
  auto root = [&](int i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  const double epsilon = 1e-12 * std::max(dx, dy);
  auto touches = [&](Rect a, Rect b) {
    return ((std::abs(a.xh - b.xl) <= epsilon ||
             std::abs(b.xh - a.xl) <= epsilon) &&
            std::min(a.yh, b.yh) - std::max(a.yl, b.yl) > epsilon) ||
           ((std::abs(a.yh - b.yl) <= epsilon ||
             std::abs(b.yh - a.yl) <= epsilon) &&
            std::min(a.xh, b.xh) - std::max(a.xl, b.xl) > epsilon);
  };
  auto connect = [&](int a, int b) {
    for (int i = 0; i < int(free[a].size()); ++i)
      for (int j = (a == b ? i + 1 : 0); j < int(free[b].size()); ++j)
        if (touches(free[a][i], free[b][j]))
          parent[root(starts[a] + i)] = root(starts[b] + j);
  };
  for (int x = 0; x < o.bins_x; ++x)
    for (int y = 0; y < o.bins_y; ++y) {
      const int k = x * o.bins_y + y;
      connect(k, k);
      if (x + 1 < o.bins_x)
        connect(k, k + o.bins_y);
      if (y + 1 < o.bins_y)
        connect(k, k + 1);
    }
  std::vector<std::array<double, 2>> pins(d.pin2node.size());
  std::vector<int> pin_component(d.pin2node.size(), -1);
  for (int p = 0; p < int(d.pin2node.size()); ++p) {
    const int node = d.pin2node[p];
    auto &q = pins[p];
    const double x = d.node_x[node] + d.pin_offset_x[p];
    const double y = d.node_y[node] + d.pin_offset_y[p];
    if (!std::isfinite(x) || !std::isfinite(y))
      throw std::invalid_argument("RUDY pin position overflow");
    q = {std::clamp(x, l.xl, l.xh), std::clamp(y, l.yl, l.yh)};
    if (macro[node] >= 0) {
      const auto a = obstacles[macro[node]];
      // A terminal belongs at an access edge, not inside an opaque SRAM/halo.
      if (q[0] >= a.xl && q[0] <= a.xh && q[1] >= a.yl && q[1] <= a.yh) {
        std::array<double, 4> dist{q[0] - a.xl, a.xh - q[0], q[1] - a.yl,
                                   a.yh - q[1]};
        if (a.xl <= l.xl)
          dist[0] = std::numeric_limits<double>::infinity();
        if (a.xh >= l.xh)
          dist[1] = std::numeric_limits<double>::infinity();
        if (a.yl <= l.yl)
          dist[2] = std::numeric_limits<double>::infinity();
        if (a.yh >= l.yh)
          dist[3] = std::numeric_limits<double>::infinity();
        const int side =
            int(std::min_element(dist.begin(), dist.end()) - dist.begin());
        if (std::isfinite(dist[side])) {
          if (side == 0)
            q[0] = std::nextafter(a.xl, l.xl);
          if (side == 1)
            q[0] = std::nextafter(a.xh, l.xh);
          if (side == 2)
            q[1] = std::nextafter(a.yl, l.yl);
          if (side == 3)
            q[1] = std::nextafter(a.yh, l.yh);
        }
      }
    }
    const int k = bx(q[0]) * o.bins_y + by(q[1]);
    for (int i = 0; i < int(free[k].size()); ++i) {
      const auto a = free[k][i];
      if (q[0] >= a.xl && q[0] <= a.xh && q[1] >= a.yl && q[1] <= a.yh) {
        pin_component[p] = root(starts[k] + i);
        break;
      }
    }
    const bool active =
        d.net_mask[d.pin2net[p]] && d.net_weights[d.pin2net[p]] != 0;
    if (active && pin_component[p] < 0) {
      ++r.blocked_pins;
      // This is an invalid access point, not capacity inside the macro. Keep
      // the violation local so GP can inflate/expel overlapping standard cells.
      r.pin_utilization[k] = std::max(r.pin_utilization[k], 2.);
    }
    double access = 0;
    if (macro[node] >= 0 && o.pin_access && active && available[k] > 0) {
      access = 1 / ((dx + dy) *
                    std::sqrt(o.horizontal_capacity * o.vertical_capacity) *
                    available[k] / (dx * dy));
      r.pin_utilization[k] += access;
    }
    if (snapshot && active && (pin_component[p] < 0 || access != 0)) {
      snapshot->reserve_event();
      snapshot->pins.push_back({d.pin2net[p], k, pin_component[p] < 0, access});
    }
  }
  std::vector<std::uint64_t> seen(obstacles.size());
  std::uint64_t epoch = 0;
  std::vector<double> overlap(count), component_area(count);
  for (int n = 0; n < int(d.net_weights.size()); ++n) {
    if (!d.net_mask[n] || d.net_weights[n] == 0)
      continue;
    Rect box{l.xh, l.yh, l.xl, l.yl};
    int component = -1;
    bool disconnected = false;
    for (int k = d.flat_net2pin_start[n]; k < d.flat_net2pin_start[n + 1];
         ++k) {
      const int pin = d.flat_net2pin[k];
      const auto p = pins[pin];
      if (pin_component[pin] < 0 ||
          (component >= 0 && component != pin_component[pin]))
        disconnected = true;
      component = pin_component[pin];
      box.xl = std::min(box.xl, p[0]);
      box.xh = std::max(box.xh, p[0]);
      box.yl = std::min(box.yl, p[1]);
      box.yh = std::max(box.yh, p[1]);
    }
    const double width = box.xh - box.xl, height = box.yh - box.yl;
    if (width == 0 && height == 0) {
      mark(n, 1);
      continue;
    }
    mark(n, 0);
    if (disconnected) {
      mark(n, 2);
      continue;
    }
    // A straight net still consumes tracks. Give its zero-width projection a
    // site/row-wide corridor instead of silently dropping all its demand.
    if (width == 0) {
      box.xl = std::max(l.xl, box.xl - gx / 2);
      box.xh = std::min(l.xh, box.xh + gx / 2);
    }
    if (height == 0) {
      box.yl = std::max(l.yl, box.yl - gy / 2);
      box.yh = std::min(l.yh, box.yh + gy / 2);
    }
    const Rect initial = box;
    auto free_area = [&](Rect region) {
      double area = 0;
      bins(region, [&](int k) {
        overlap[k] = component_area[k] = 0;
        for (int i = 0; i < int(free[k].size()); ++i)
          if (root(starts[k] + i) == component) {
            overlap[k] += intersect(free[k][i], region).area();
            component_area[k] += free[k][i].area();
          }
        area += overlap[k];
      });
      return area;
    };

    struct Channel {
      Rect region;
      double horizontal, vertical;
    };
    std::vector<Channel> channels;
    bool impossible = false, changed = true;
    // Every expansion reaches a new macro edge. Iterations are bounded by the
    // obstacle count; the fallback is explicit, not a route through a macro.
    for (size_t step = 0; changed && step <= obstacles.size(); ++step) {
      changed = false;
      ++epoch;
      std::vector<int> candidates;
      bins(box, [&](int k) {
        for (int id : blockers[k])
          if (seen[id] != epoch) {
            seen[id] = epoch;
            candidates.push_back(id);
          }
      });
      for (int id : candidates) {
        const auto a = obstacles[id];
        if (intersect(a, box).area() <= 0)
          continue;
        if (a.yl <= box.yl && a.yh >= box.yh && a.xl > box.xl &&
            a.xh < box.xh) {
          const double up =
              a.yh < l.yh && free_area({a.xl, a.yh, a.xh, l.yh}) > 0
                  ? std::min(l.yh, a.yh + gy) - box.yh
                  : std::numeric_limits<double>::infinity();
          const double down =
              a.yl > l.yl && free_area({a.xl, l.yl, a.xh, a.yl}) > 0
                  ? box.yl - std::max(l.yl, a.yl - gy)
                  : std::numeric_limits<double>::infinity();
          if (!std::isfinite(std::min(up, down))) {
            impossible = true;
            break;
          }
          if (up < down) {
            channels.push_back({{a.xl, a.yh, a.xh, l.yh}, a.xh - a.xl, 0});
            box.yh += up;
          } else {
            channels.push_back({{a.xl, l.yl, a.xh, a.yl}, a.xh - a.xl, 0});
            box.yl -= down;
          }
          changed = true;
        }
        if (a.xl <= box.xl && a.xh >= box.xh && a.yl > box.yl &&
            a.yh < box.yh) {
          const double right =
              a.xh < l.xh && free_area({a.xh, a.yl, l.xh, a.yh}) > 0
                  ? std::min(l.xh, a.xh + gx) - box.xh
                  : std::numeric_limits<double>::infinity();
          const double left =
              a.xl > l.xl && free_area({l.xl, a.yl, a.xl, a.yh}) > 0
                  ? box.xl - std::max(l.xl, a.xl - gx)
                  : std::numeric_limits<double>::infinity();
          if (!std::isfinite(std::min(left, right))) {
            impossible = true;
            break;
          }
          if (right < left) {
            channels.push_back({{a.xh, a.yl, l.xh, a.yh}, 0, a.yh - a.yl});
            box.xh += right;
          } else {
            channels.push_back({{l.xl, a.yl, a.xl, a.yh}, 0, a.yh - a.yl});
            box.xl -= left;
          }
          changed = true;
        }
      }
      if (impossible)
        break;
    }
    // free_area(box) fills overlap/component_area for the box's bins; the final deposit on the box reuses them when no
    // channel deposit overwrote them in between (the same values a second call computes).
    double box_area = 0;
    if (impossible || (box_area = free_area(box)) <= 0) {
      mark(n, 2);
      continue;
    }
    const double extra_x =
        std::max(0., box.xh - box.xl - (initial.xh - initial.xl));
    const double extra_y =
        std::max(0., box.yh - box.yl - (initial.yh - initial.yl));
    double tree_h = width, tree_v = height;
    const int degree = d.flat_net2pin_start[n + 1] - d.flat_net2pin_start[n];
    const bool steiner = o.model == RudyModel::rsmt && degree <= o.degree;
    if (steiner) {
      std::vector<std::pair<double, double>> terminals;
      for (int k = d.flat_net2pin_start[n]; k < d.flat_net2pin_start[n + 1];
           ++k) {
        const auto q = pins[d.flat_net2pin[k]];
        terminals.emplace_back(q[0], q[1]);
      }
      tree_h = tree_v = 0;
      for (auto e : detail::route_tree(terminals, o)) {
        tree_h += e.xh - e.xl;
        tree_v += e.yh - e.yl;
      }
    }
    const double weight =
        d.net_weights[n] *
        (steiner ? 1. : netWiringDistributionMapWeight<double>(degree));
    r.detour_wirelength += weight * 2 * (extra_x + extra_y);
    if (snapshot)
      snapshot->nets[n].detour = weight * 2 * (extra_x + extra_y);
    auto deposit = [&](Rect region, double horizontal, double vertical, double known_area = -1) {
      const double area = known_area >= 0 ? known_area : free_area(region);
      if (area <= 0)
        return false;
      bins(region, [&](int k) {
        if (overlap[k] <= 0 || component_area[k] <= 0)
          return;
        // A disconnected pocket in the same bin cannot supply this net with
        // capacity. Use only the free component reachable by its terminals.
        const double h = weight * horizontal * overlap[k] / area /
                         (component_area[k] * o.horizontal_capacity);
        const double v = weight * vertical * overlap[k] / area /
                         (component_area[k] * o.vertical_capacity);
        r.horizontal[k] += h;
        r.vertical[k] += v;
        if (snapshot) {
          snapshot->reserve_event();
          snapshot->nets[n].deposits.push_back({k, h, v});
        }
      });
      return true;
    };
    double horizontal = tree_h + 2 * extra_x, vertical = tree_v + 2 * extra_y;
    // The crossing portion must use a channel beside the blocking macro. Do
    // not dilute it across the whole expanded box: that would make a narrow
    // passage look cheaper simply because the detour made the box larger.
    for (auto channel : channels) {
      const double h = std::min(horizontal, channel.horizontal);
      const double v = std::min(vertical, channel.vertical);
      if (deposit(channel.region, h, v)) {
        horizontal -= h;
        vertical -= v;
      } else
        impossible = true;
    }
    deposit(box, horizontal, vertical, channels.empty() ? box_area : -1);
    if (impossible)
      mark(n, 2);
  }
  if (snapshot)
    snapshot->blocked_fraction = r.blocked_fraction;
  finish_obstacle_result(r);
  return r;
}
RudyResult obstacle_rudy(const Design &d, const RudyOptions &o) {
  return obstacle_rudy_impl(d, o, nullptr);
}
RudyMaskSnapshot::RudyMaskSnapshot(const Design &d, const RudyOptions &o,
                                   size_t max_contributions) {
  detail::validate_rudy(d, o);
  if (!o.macro_blockages && d.routing_exclusions.empty())
    throw std::invalid_argument("RUDY snapshot requires obstacle-aware demand");
  auto data = std::make_shared<Data>();
  data->remaining = max_contributions;
  (void)obstacle_rudy_impl(d, o, data.get());
  data_ = std::move(data);
}
RudyResult RudyMaskSnapshot::measure(std::span<const std::uint8_t> mask) const {
  if (mask.size() != data_->enabled.size())
    throw std::invalid_argument("RUDY snapshot mask size mismatch");
  for (size_t n = 0; n < mask.size(); ++n)
    if (mask[n] && !data_->enabled[n])
      throw std::invalid_argument(
          "RUDY snapshot cannot enable an excluded net");
  RudyResult r;
  const auto count = data_->blocked_fraction.size();
  r.horizontal.resize(count);
  r.vertical.resize(count);
  r.pin_utilization.resize(count);
  r.blocked_fraction = data_->blocked_fraction;
  for (const auto &pin : data_->pins) {
    if (!mask[pin.net])
      continue;
    r.blocked_pins += pin.blocked;
    replay(r, pin);
  }
  for (size_t n = 0; n < mask.size(); ++n) {
    if (!mask[n])
      continue;
    const auto &net = data_->nets[n];
    r.measured_nets += net.measured;
    r.degenerate_nets += net.degenerate;
    r.unroutable_nets += net.unroutable;
    r.detour_wirelength += net.detour;
    for (const auto &deposit : net.deposits)
      replay(r, deposit);
  }
  finish_obstacle_result(r);
  return r;
}
struct RudyMaskCursor::State {
  std::shared_ptr<const RudyMaskSnapshot::Data> data;
  std::vector<std::uint8_t> mask;
  RudyResult current;
  struct DepositRef {
    size_t net, deposit;
  };
  std::vector<std::vector<DepositRef>> deposits;
  std::vector<std::vector<size_t>> pins;
  std::vector<std::vector<int>> affected;
  std::vector<int> blocked;
  std::vector<size_t> detours;
};
RudyMaskCursor::RudyMaskCursor(const RudyMaskSnapshot &snapshot)
    : state_(std::make_shared<State>()) {
  auto &s = *state_;
  s.data = snapshot.data_;
  s.mask = s.data->enabled;
  s.current = snapshot.measure(s.mask);
  const auto bins = s.current.horizontal.size();
  s.deposits.resize(bins);
  s.pins.resize(bins);
  s.affected.resize(s.mask.size());
  s.blocked.resize(s.mask.size());
  for (size_t n = 0; n < s.data->nets.size(); ++n) {
    const auto &net = s.data->nets[n];
    if (net.detour != 0)
      s.detours.push_back(n);
    for (size_t i = 0; i < net.deposits.size(); ++i) {
      const auto bin = net.deposits[i].bin;
      s.deposits[bin].push_back({n, i});
      s.affected[n].push_back(bin);
    }
  }
  for (size_t i = 0; i < s.data->pins.size(); ++i) {
    const auto &pin = s.data->pins[i];
    s.pins[pin.bin].push_back(i);
    s.affected[pin.net].push_back(pin.bin);
    s.blocked[pin.net] += pin.blocked;
  }
  for (auto &bins_for_net : s.affected) {
    std::sort(bins_for_net.begin(), bins_for_net.end());
    bins_for_net.erase(std::unique(bins_for_net.begin(), bins_for_net.end()),
                       bins_for_net.end());
  }
}
RudyResult RudyMaskCursor::without(size_t net) const {
  const auto &s = *state_;
  if (net >= s.mask.size() || !s.mask[net])
    throw std::invalid_argument("RUDY cursor exclusion is not an active net");
  auto r = s.current;
  const auto &removed = s.data->nets[net];
  r.measured_nets -= removed.measured;
  r.degenerate_nets -= removed.degenerate;
  r.unroutable_nets -= removed.unroutable;
  r.blocked_pins -= s.blocked[net];
  // Preserve the original accumulation order even for the scalar detour sum.
  r.detour_wirelength = 0;
  for (auto n : s.detours)
    if (n != net && s.mask[n])
      r.detour_wirelength += s.data->nets[n].detour;
  for (auto bin : s.affected[net]) {
    r.horizontal[bin] = r.vertical[bin] = r.pin_utilization[bin] = 0;
    for (auto i : s.pins[bin]) {
      const auto &pin = s.data->pins[i];
      if (size_t(pin.net) == net || !s.mask[pin.net])
        continue;
      replay(r, pin);
    }
    for (auto ref : s.deposits[bin]) {
      if (ref.net == net || !s.mask[ref.net])
        continue;
      replay(r, s.data->nets[ref.net].deposits[ref.deposit]);
    }
  }
  r.overflow = r.max_utilization = 0;
  finish_obstacle_result(r);
  return r;
}
void RudyMaskCursor::exclude(size_t net) {
  auto next = without(net);
  state_->current = std::move(next);
  state_->mask[net] = 0;
}
} // namespace DreamPlace::native
