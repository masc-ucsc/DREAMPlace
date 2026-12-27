// BSD-3-Clause. See LICENSE.
#include "dreamplace/native/placement.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace DreamPlace::native {
bool PinTiming::enabled() const {
  return coefficient > 0 && std::any_of(weight.begin(), weight.end(),
                                        [](double w) { return w > 0; });
}
double PinTiming::pull(double distance) const {
  return growth_distance > 0
             ? 1 + std::min(distance, growth_limit) / growth_distance
             : 1;
}
namespace {
void require(bool ok, const char *message) {
  if (!ok)
    throw std::invalid_argument(message);
}
// The integral of what a pair pulls beyond its weight, up to `distance`.
double grown_length(const PinTiming &timing, double distance) {
  if (!(timing.growth_distance > 0))
    return 0;
  const double grown = std::min(distance, timing.growth_limit);
  return grown * (distance - grown / 2) / timing.growth_distance;
}
// A critical gap redirects selected straight pairs. Its driver still gets
// the gap fraction of the original mass, including those pairs.
struct GapWeights {
  std::vector<bool> suppressed;
  std::vector<double> mass;
  explicit GapWeights(const PinTiming &timing) {
    if (timing.gap_pulls.empty())
      return;
    suppressed.resize(timing.weight.size());
    mass.resize(timing.weight.size());
    for (size_t p = 0; p < timing.weight.size(); ++p)
      if (timing.weight[p] > 0)
        mass[timing.driver[p]] += timing.weight[p];
    for (const auto &pull : timing.gap_pulls)
      for (int p : pull.suppressed_sinks)
        suppressed[p] = true;
  }
  bool redirects(size_t p) const {
    return !suppressed.empty() && suppressed[p];
  }
};
} // namespace
double PinTiming::length(double distance) const {
  return distance + grown_length(*this, distance);
}
namespace detail {
void validate_pin_timing(const Design &d) {
  if (!d.pin_timing)
    return;
  const auto &timing = *d.pin_timing;
  require(std::isfinite(timing.coefficient) && timing.coefficient >= 0,
          "invalid pin timing coefficient");
  require(std::isfinite(timing.maximum_gap_fraction) &&
              timing.maximum_gap_fraction >= 0 &&
              timing.maximum_gap_fraction <= 1,
          "invalid maximum gap-pull fraction");
  require(std::isfinite(timing.growth_distance) && timing.growth_distance >= 0 &&
              std::isfinite(timing.growth_limit) && timing.growth_limit >= 0,
          "invalid growth of the pin pull");
  if (timing.driver.empty() && timing.weight.empty()) {
    require(timing.gap_pulls.empty(), "gap pulls lack physical pin weights");
    return;
  }
  const size_t pins = d.pin2node.size();
  require(timing.driver.size() == pins && timing.weight.size() == pins &&
              d.pin2net.size() == pins,
          "pin timing array size mismatch");
  require(d.pin_offset_x.size() == pins && d.pin_offset_y.size() == pins &&
              d.node_y.size() == d.node_x.size() &&
              d.net_mask.size() == d.net_weights.size(),
          "invalid pin timing geometry arrays");
  std::vector<int> drivers(d.net_weights.size(), -1);
  for (size_t p = 0; p < pins; ++p) {
    require(d.pin2node[p] >= 0 &&
                static_cast<size_t>(d.pin2node[p]) < d.node_x.size() &&
                d.pin2net[p] >= 0 &&
                static_cast<size_t>(d.pin2net[p]) < drivers.size(),
            "invalid pin timing mapping");
    const double weight = timing.weight[p];
    const int driver = timing.driver[p];
    require(std::isfinite(weight) && weight >= 0, "invalid pin timing weight");
    require(driver >= -1 && (driver < 0 || static_cast<size_t>(driver) < pins),
            "invalid timing driver pin");
    if (driver >= 0) {
      require(static_cast<size_t>(driver) != p &&
                  d.pin2net[p] == d.pin2net[driver],
              "timing driver outside sink net or self driven");
    }
    if (weight > 0) {
      require(driver >= 0, "positive timing weight without a driver");
      const int net = d.pin2net[p];
      require(net >= 0 && static_cast<size_t>(net) < drivers.size() &&
                  d.net_mask[net],
              "timing pin on an inactive net");
      require(drivers[net] < 0 || drivers[net] == driver,
              "conflicting timing drivers on one net");
      require(timing.weight[driver] == 0,
              "timing driver cannot also be a weighted sink");
      drivers[net] = driver;
    }
  }
  if (!timing.gap_pulls.empty()) {
    std::vector<long double> mass(pins), fractions(pins);
    for (size_t p = 0; p < pins; ++p)
      if (timing.weight[p] > 0) {
        mass[timing.driver[p]] += timing.weight[p];
        require(mass[timing.driver[p]] <= std::numeric_limits<double>::max(),
                "gap-pull source weight overflow");
      }
    for (const auto &pull : timing.gap_pulls) {
      require(pull.driver >= 0 && static_cast<size_t>(pull.driver) < pins &&
                  mass[pull.driver] > 0,
              "gap pull lacks an active weighted physical driver");
      require(std::isfinite(pull.x) && std::isfinite(pull.y) &&
                  std::isfinite(pull.fraction) && pull.fraction > 0,
              "invalid gap-pull target/fraction");
      fractions[pull.driver] += pull.fraction;
      require(fractions[pull.driver] <=
                  timing.maximum_gap_fraction *
                      (1 + 16 * std::numeric_limits<double>::epsilon()),
              "gap pulls exceed the per-driver fraction bound");
      require(pull.critical || pull.suppressed_sinks.empty(),
              "outside-window gap cannot suppress straight timing pairs");
      std::set<int> unique;
      for (int p : pull.suppressed_sinks)
        require(p >= 0 && static_cast<size_t>(p) < pins &&
                    timing.weight[p] > 0 && timing.driver[p] == pull.driver &&
                    unique.insert(p).second,
                "gap suppression has stale/duplicate/foreign sink identity");
    }
  }
}
double pin_timing_length(const Design &d) {
  if (!d.pin_timing || !d.pin_timing->enabled())
    return 0;
  const auto &timing = *d.pin_timing;
  const auto x = [&](size_t p) {
    return d.node_x[d.pin2node[p]] + d.pin_offset_x[p];
  };
  const auto y = [&](size_t p) {
    return d.node_y[d.pin2node[p]] + d.pin_offset_y[p];
  };
  const GapWeights gaps(timing);
  double length = 0;
  for (size_t p = 0; p < timing.weight.size(); ++p) {
    if (timing.weight[p] == 0)
      continue;
    const size_t driver = timing.driver[p];
    if (!gaps.redirects(p)) {
      const double dx = std::abs(x(p) - x(driver));
      const double dy = std::abs(y(p) - y(driver));
      length += timing.weight[p] * (timing.length(dx) + timing.length(dy));
    }
  }
  for (const auto &pull : timing.gap_pulls)
    length += gaps.mass[pull.driver] * pull.fraction *
              (std::abs(x(pull.driver) - pull.x) +
               std::abs(y(pull.driver) - pull.y));
  return timing.coefficient * length;
}
std::vector<double> pin_timing_strength(const Design &d) {
  if (!d.pin_timing || !d.pin_timing->enabled())
    return {};
  const auto &timing = *d.pin_timing;
  const GapWeights gaps(timing);
  std::vector<double> strength(d.node_x.size());
  for (size_t p = 0; p < timing.weight.size(); ++p) {
    if (timing.weight[p] == 0 || gaps.redirects(p))
      continue;
    const size_t driver = timing.driver[p];
    const int from = d.pin2node[driver], to = d.pin2node[p];
    if (from == to)
      continue;
    const double dx = std::abs(d.node_x[to] + d.pin_offset_x[p] -
                               d.node_x[from] - d.pin_offset_x[driver]);
    const double dy = std::abs(d.node_y[to] + d.pin_offset_y[p] -
                               d.node_y[from] - d.pin_offset_y[driver]);
    const double pull = timing.coefficient * timing.weight[p] *
                        timing.pull(std::max(dx, dy));
    strength[from] += pull;
    strength[to] += pull;
  }
  for (const auto &pull : timing.gap_pulls)
    strength[d.pin2node[pull.driver]] +=
        timing.coefficient * (gaps.mass[pull.driver] * pull.fraction);
  return strength;
}
Gradient pin_timing_force(const Design &d, double gamma) {
  require(std::isfinite(gamma) && gamma > 0, "invalid pin timing smoothing");
  validate_pin_timing(d);
  Gradient g;
  g.x.resize(d.node_x.size());
  g.y.resize(d.node_y.size());
  if (!d.pin_timing || !d.pin_timing->enabled())
    return g;
  const auto &timing = *d.pin_timing;
  const auto coordinate = [&](size_t p, bool horizontal) {
    const int node = d.pin2node[p];
    const double value = horizontal ? d.node_x[node] + d.pin_offset_x[p]
                                    : d.node_y[node] + d.pin_offset_y[p];
    require(std::isfinite(value), "nonfinite timing pin coordinate");
    return value;
  };
  const GapWeights gaps(timing);
  for (size_t p = 0; p < timing.weight.size(); ++p) {
    if (timing.weight[p] == 0 || gaps.redirects(p))
      continue;
    const size_t driver = timing.driver[p];
    const double scale = timing.coefficient * timing.weight[p];
    require(std::isfinite(scale), "pin timing scale overflow");
    for (bool horizontal : {true, false}) {
      const double delta =
          coordinate(p, horizontal) - coordinate(driver, horizontal);
      require(std::isfinite(delta), "pin timing distance overflow");
      const double z = (delta / gamma) * .5;
      const double t = std::tanh(z);
      // WA(max)-WA(min) for two pins, expressed in translation-invariant
      // differences. Saturated z is the finite L1 limit, never inf*0.
      const double distance = std::abs(delta);
      const double cost = delta * t + grown_length(timing, distance);
      const double force =
          scale * (t + (std::isfinite(z) ? z * (1 - t * t) : 0) +
                   std::copysign(timing.pull(distance) - 1, delta));
      g.value += scale * cost;
      auto &values = horizontal ? g.x : g.y;
      if (d.pin2node[p] != d.pin2node[driver]) {
        values[d.pin2node[p]] += force;
        values[d.pin2node[driver]] -= force;
      }
      require(std::isfinite(g.value) && std::isfinite(values[d.pin2node[p]]) &&
                  std::isfinite(values[d.pin2node[driver]]),
              "pin timing force overflow");
    }
  }
  for (const auto &pull : timing.gap_pulls) {
    const double scale =
        timing.coefficient * (gaps.mass[pull.driver] * pull.fraction);
    require(std::isfinite(scale), "gap-pull scale overflow");
    for (bool horizontal : {true, false}) {
      const double delta =
          coordinate(pull.driver, horizontal) - (horizontal ? pull.x : pull.y);
      require(std::isfinite(delta), "gap-pull distance overflow");
      const double z = (delta / gamma) * .5, t = std::tanh(z);
      const double force =
          scale * (t + (std::isfinite(z) ? z * (1 - t * t) : 0));
      g.value += scale * delta * t;
      auto &values = horizontal ? g.x : g.y;
      values[d.pin2node[pull.driver]] += force;
      require(std::isfinite(g.value) &&
                  std::isfinite(values[d.pin2node[pull.driver]]),
              "gap-pull force overflow");
    }
  }
  return g;
}
} // namespace detail
} // namespace DreamPlace::native
