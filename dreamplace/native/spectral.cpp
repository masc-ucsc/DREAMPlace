// BSD-3-Clause. See LICENSE.
#include "dreamplace/native/spectral.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <thread>

namespace DreamPlace::native {
namespace {
bool power_two(int n) { return n > 0 && (n & (n - 1)) == 0; }
// Fast transforms for power-of-two grids.
//
// A complex transform carries two real lines, one in its real and one in its
// imaginary part, and a DCT of n values needs a transform of the same length
// (Makhoul's reordering). Lines go through in blocks of a fixed size whose
// members are adjacent in memory, so the butterflies run over whole vectors.
// A block never depends on the thread that computes it.
constexpr int kLanes = 8;
constexpr int kBlock = 2 * kLanes;
} // namespace

struct PoissonSolver::Transform {
  int n;
  // Three factors per butterfly, pass by pass, real and imaginary part.
  std::vector<double> twiddles;
  // cos and sin of pi k / 2n.
  std::vector<double> cosine, sine;
  // From the reordered sums to orthonormal coefficients and back.
  double first, rest, first_back, rest_back;

  explicit Transform(int size) : n(size), cosine(size), sine(size) {
    for (int length = n; length >= 4; length /= 4) {
      for (int p = 0; p < length / 4; ++p) {
        for (int k = 1; k < 4; ++k) {
          const double angle = -2 * std::numbers::pi * k * p / length;
          twiddles.push_back(std::cos(angle));
          twiddles.push_back(std::sin(angle));
        }
      }
    }
    for (int k = 0; k < n; ++k) {
      cosine[k] = std::cos(std::numbers::pi * k / (2 * n));
      sine[k] = std::sin(std::numbers::pi * k / (2 * n));
    }
    first = std::sqrt(1. / n);
    rest = std::sqrt(2. / n);
    first_back = std::sqrt(1. / n);
    rest_back = std::sqrt(.5 / n);
  }
};

namespace {
// The rows of one block: row k holds element k of every lane.
struct Rows {
  std::vector<double> store;
  double *re, *im, *re_next, *im_next;
  explicit Rows(int n) : store(size_t(4) * n * kLanes) {
    const size_t part = size_t(n) * kLanes;
    re = store.data();
    im = re + part;
    re_next = im + part;
    im_next = re_next + part;
  }
  Rows(const Rows &) = delete;
};

// Forward transform of all lanes (Stockham: no reordering pass). Swapping the
// roles of the two parts before and after gives the inverse, unscaled.
void butterflies(const PoissonSolver::Transform &plan, double *&re, double *&im,
                 double *&re_next, double *&im_next) {
  const double *w = plan.twiddles.data();
  int stride = kLanes, length = plan.n;
  for (; length >= 4; length /= 4, stride *= 4) {
    const int quarter = length / 4;
    for (int p = 0; p < quarter; ++p, w += 6) {
      const double w1r = w[0], w1i = w[1], w2r = w[2], w2i = w[3], w3r = w[4],
                   w3i = w[5];
      const double *__restrict ar = re + size_t(stride) * p;
      const double *__restrict ai = im + size_t(stride) * p;
      const double *__restrict br = ar + size_t(stride) * quarter;
      const double *__restrict bi = ai + size_t(stride) * quarter;
      const double *__restrict cr = br + size_t(stride) * quarter;
      const double *__restrict ci = bi + size_t(stride) * quarter;
      const double *__restrict dr = cr + size_t(stride) * quarter;
      const double *__restrict di = ci + size_t(stride) * quarter;
      double *__restrict o0r = re_next + size_t(stride) * 4 * p;
      double *__restrict o0i = im_next + size_t(stride) * 4 * p;
      double *__restrict o1r = o0r + stride;
      double *__restrict o1i = o0i + stride;
      double *__restrict o2r = o1r + stride;
      double *__restrict o2i = o1i + stride;
      double *__restrict o3r = o2r + stride;
      double *__restrict o3i = o2i + stride;
      for (int q = 0; q < stride; ++q) {
        const double sr = ar[q] + cr[q], si = ai[q] + ci[q];
        const double ur = ar[q] - cr[q], ui = ai[q] - ci[q];
        const double tr = br[q] + dr[q], ti = bi[q] + di[q];
        // i (b - d)
        const double vr = di[q] - bi[q], vi = br[q] - dr[q];
        o0r[q] = sr + tr;
        o0i[q] = si + ti;
        const double xr = ur - vr, xi = ui - vi;
        const double yr = sr - tr, yi = si - ti;
        const double zr = ur + vr, zi = ui + vi;
        o1r[q] = xr * w1r - xi * w1i;
        o1i[q] = xr * w1i + xi * w1r;
        o2r[q] = yr * w2r - yi * w2i;
        o2i[q] = yr * w2i + yi * w2r;
        o3r[q] = zr * w3r - zi * w3i;
        o3i[q] = zr * w3i + zi * w3r;
      }
    }
    std::swap(re, re_next);
    std::swap(im, im_next);
  }
  if (length == 2) {
    const double *__restrict ar = re;
    const double *__restrict ai = im;
    const double *__restrict br = re + stride;
    const double *__restrict bi = im + stride;
    double *__restrict o0r = re_next;
    double *__restrict o0i = im_next;
    double *__restrict o1r = re_next + stride;
    double *__restrict o1i = im_next + stride;
    for (int q = 0; q < stride; ++q) {
      o0r[q] = ar[q] + br[q];
      o0i[q] = ai[q] + bi[q];
      o1r[q] = ar[q] - br[q];
      o1i[q] = ai[q] - bi[q];
    }
    std::swap(re, re_next);
    std::swap(im, im_next);
  }
}

// Row of the reordered line that element j goes to: the even elements up, the
// odd ones back down.
int reordered(int j, int n) { return j & 1 ? n - 1 - j / 2 : j / 2; }

// Orthonormal cosine coefficients (DCT-II) of the lines in `r`, which were
// stored at their reordered rows: first and second line of each lane.
void analyze(const PoissonSolver::Transform &plan, Rows &r, double *first,
             double *second) {
  const int n = plan.n;
  butterflies(plan, r.re, r.im, r.re_next, r.im_next);
  for (int k = 0; k < n; ++k) {
    const double scale = .5 * (k ? plan.rest : plan.first);
    const double c = scale * plan.cosine[k], s = scale * plan.sine[k];
    const size_t at = size_t(k) * kLanes,
                 mirror = size_t(k ? n - k : 0) * kLanes;
    const double *__restrict zr = r.re + at;
    const double *__restrict zi = r.im + at;
    const double *__restrict mr = r.re + mirror;
    const double *__restrict mi = r.im + mirror;
    double *__restrict a = first + at;
    double *__restrict b = second + at;
    for (int l = 0; l < kLanes; ++l) {
      a[l] = c * (zr[l] + mr[l]) + s * (zi[l] - mi[l]);
      b[l] = c * (zi[l] + mi[l]) - s * (zr[l] - mr[l]);
    }
  }
}

// The lines with the cosine coefficients `first` and `second`, at their
// reordered rows of r.re and r.im. With `odd`, `second` belongs to a sine
// series: that is the cosine series of the reversed coefficients, and the
// caller negates the odd elements.
void synthesize(const PoissonSolver::Transform &plan, Rows &r,
                const double *first, const double *second, bool odd) {
  const int n = plan.n;
  for (int k = 0; k < n; ++k) {
    const double scale = k ? plan.rest_back : plan.first_back;
    const double c = scale * plan.cosine[k], s = scale * plan.sine[k];
    const size_t at = size_t(k) * kLanes,
                 mirror = size_t(k ? n - k : 0) * kLanes;
    double *__restrict zr = r.re + at;
    double *__restrict zi = r.im + at;
    if (!k) {
      for (int l = 0; l < kLanes; ++l) {
        zr[l] = c * first[l];
        zi[l] = odd ? 0 : c * second[l];
      }
      continue;
    }
    const double *__restrict p = first + at;
    const double *__restrict q = first + mirror;
    const double *__restrict u = second + (odd ? mirror : at);
    const double *__restrict v = second + (odd ? at : mirror);
    for (int l = 0; l < kLanes; ++l) {
      zr[l] = c * (p[l] + v[l]) + s * (q[l] - u[l]);
      zi[l] = c * (u[l] - q[l]) + s * (p[l] + v[l]);
    }
  }
  butterflies(plan, r.im, r.re, r.im_next, r.re_next);
}

// Each block of lines owns its scratch and writes disjoint elements.
// Parallelism uses the placement thread budget without changing any result.
// Join every worker before returning or propagating a worker exception.
void parallel_blocks(int count, int threads, const auto &fn) {
  threads = std::min(count, threads);
  if (threads == 1) {
    fn(0, count);
    return;
  }
  std::vector<std::exception_ptr> errors(threads);
  std::vector<std::jthread> workers;
  workers.reserve(threads - 1);
  const auto run = [&](int thread) {
    try {
      fn(count * thread / threads, count * (thread + 1) / threads);
    } catch (...) {
      errors[thread] = std::current_exception();
    }
  };
  for (int i = 1; i < threads; ++i)
    workers.emplace_back(run, i);
  run(0);
  workers.clear();
  for (const auto &error : errors)
    if (error)
      std::rethrow_exception(error);
}

void parallel_lines(int count, int threads, const auto &fn) {
  parallel_blocks(count, threads, [&](int begin, int end) {
    for (int i = begin; i < end; ++i)
      fn(i);
  });
}
} // namespace

void PoissonSolver::solve_fast(const std::vector<double> &rho,
                               std::vector<double> *phi,
                               std::vector<double> &fx,
                               std::vector<double> &fy) const {
  const int nx = nx_, ny = ny_;
  const int threads = nx * ny < 16384 ? 1 : threads_;
  const Transform &along_x = *transform_x_, &along_y = *transform_y_;
  const double mass = screening_ > 0 ? 1 / (screening_ * screening_) : 0;
  const auto frequency = [](int k, double length) {
    return std::numbers::pi * k / length;
  };
  // First the charge, then the potential and its slope along y, all as
  // coefficients along x.
  std::vector<double> mixed(size_t(nx) * ny), slope(mixed.size());
  parallel_blocks((ny + kBlock - 1) / kBlock, threads, [&](int begin, int end) {
    Rows r(nx);
    std::vector<double> first(size_t(nx) * kLanes), second(first.size());
    for (int block = begin; block < end; ++block) {
      const int y0 = block * kBlock, lanes = std::min(kBlock, ny - y0);
      const int low = std::min(lanes, kLanes), high = lanes - low;
      for (int x = 0; x < nx; ++x) {
        const double *from = rho.data() + size_t(x) * ny + y0;
        const size_t row = size_t(reordered(x, nx)) * kLanes;
        std::copy_n(from, low, r.re + row);
        std::fill(r.re + row + low, r.re + row + kLanes, 0);
        std::copy_n(from + low, high, r.im + row);
        std::fill(r.im + row + high, r.im + row + kLanes, 0);
      }
      analyze(along_x, r, first.data(), second.data());
      for (int x = 0; x < nx; ++x) {
        double *to = mixed.data() + size_t(x) * ny + y0;
        std::copy_n(first.data() + size_t(x) * kLanes, low, to);
        std::copy_n(second.data() + size_t(x) * kLanes, high, to + low);
      }
    }
  });
  parallel_blocks((nx + kBlock - 1) / kBlock, threads, [&](int begin, int end) {
    Rows r(ny);
    std::vector<double> half[2], sloped(size_t(ny) * kLanes);
    for (auto &v : half)
      v.resize(sloped.size());
    for (int block = begin; block < end; ++block) {
      const int x0 = block * kBlock, lines = std::min(kBlock, nx - x0);
      std::fill_n(r.re, sloped.size(), 0);
      std::fill_n(r.im, sloped.size(), 0);
      for (int i = 0; i < lines; ++i) {
        const double *from = mixed.data() + size_t(x0 + i) * ny;
        double *to = (i < kLanes ? r.re : r.im) + i % kLanes;
        for (int y = 0; y < ny; ++y)
          to[size_t(reordered(y, ny)) * kLanes] = from[y];
      }
      analyze(along_y, r, half[0].data(), half[1].data());
      for (int part = 0; part * kLanes < lines; ++part) {
        double square[kLanes];
        for (int l = 0; l < kLanes; ++l) {
          const double wx = frequency(x0 + part * kLanes + l, width_);
          square[l] = wx * wx + mass;
        }
        for (int y = 0; y < ny; ++y) {
          const double wy = frequency(y, height_);
          double *__restrict c = half[part].data() + size_t(y) * kLanes;
          double *__restrict s = sloped.data() + size_t(y) * kLanes;
          for (int l = 0; l < kLanes; ++l)
            c[l] /= square[l] + wy * wy;
          if (!y && !block && !part)
            c[0] = 0; // the mean has no field
          for (int l = 0; l < kLanes; ++l)
            s[l] = c[l] * wy;
        }
        synthesize(along_y, r, half[part].data(), sloped.data(), true);
        for (int l = 0; l < std::min(kLanes, lines - part * kLanes); ++l) {
          const size_t line = size_t(x0 + part * kLanes + l) * ny;
          for (int y = 0; y < ny; ++y) {
            const size_t row = size_t(reordered(y, ny)) * kLanes + l;
            mixed[line + y] = r.re[row];
            slope[line + y] = y & 1 ? -r.im[row] : r.im[row];
          }
        }
      }
    }
  });
  fx.resize(mixed.size());
  fy.resize(mixed.size());
  parallel_blocks((ny + kLanes - 1) / kLanes, threads, [&](int begin, int end) {
    Rows r(nx);
    std::vector<double> first(size_t(nx) * kLanes), second(first.size());
    for (int block = begin; block < end; ++block) {
      const int y0 = block * kLanes, lanes = std::min(kLanes, ny - y0);
      for (int x = 0; x < nx; ++x) {
        const double wx = frequency(x, width_);
        const size_t row = size_t(x) * kLanes, from = size_t(x) * ny + y0;
        for (int l = 0; l < lanes; ++l) {
          first[row + l] = slope[from + l];
          second[row + l] = mixed[from + l] * wx;
        }
      }
      synthesize(along_x, r, first.data(), second.data(), true);
      for (int x = 0; x < nx; ++x) {
        const size_t row = size_t(reordered(x, nx)) * kLanes;
        const size_t to = size_t(x) * ny + y0;
        for (int l = 0; l < lanes; ++l) {
          fy[to + l] = r.re[row + l];
          fx[to + l] = x & 1 ? -r.im[row + l] : r.im[row + l];
        }
      }
    }
  });
  if (!phi)
    return;
  phi->resize(mixed.size());
  parallel_blocks((ny + kLanes - 1) / kLanes, threads, [&](int begin, int end) {
    Rows r(nx);
    std::vector<double> first(size_t(nx) * kLanes), none(first.size());
    for (int block = begin; block < end; ++block) {
      const int y0 = block * kLanes, lanes = std::min(kLanes, ny - y0);
      for (int x = 0; x < nx; ++x)
        std::copy_n(mixed.data() + size_t(x) * ny + y0, lanes,
                    first.data() + size_t(x) * kLanes);
      synthesize(along_x, r, first.data(), none.data(), false);
      for (int x = 0; x < nx; ++x)
        std::copy_n(r.re + size_t(reordered(x, nx)) * kLanes, lanes,
                    phi->data() + size_t(x) * ny + y0);
    }
  });
}
PoissonSolver::PoissonSolver(int nx, int ny, double width, double height,
                             bool fast, double screening_length,
                             int num_threads)
    : nx_(nx), ny_(ny), width_(width), height_(height),
      fast_(fast && power_two(nx) && power_two(ny)),
      screening_(screening_length), threads_(num_threads) {
  if (threads_ < 1 || threads_ > 128) {
    throw std::invalid_argument("invalid Poisson thread count");
  }
  if (nx < 2 || ny < 2 || nx > 1024 || ny > 1024 || !std::isfinite(width) ||
      !std::isfinite(height) || width <= 0 || height <= 0) {
    throw std::invalid_argument("invalid Poisson grid");
  }
  if (fast_) {
    transform_x_ = std::make_shared<const Transform>(nx);
    transform_y_ =
        nx == ny ? transform_x_ : std::make_shared<const Transform>(ny);
    return;
  }
  auto basis = [](int n, auto &c, auto &s) {
    c.resize(n * n);
    s.resize(n * n);
    for (int k = 0; k < n; ++k) {
      double norm = std::sqrt((k ? 2.0 : 1.0) / n);
      for (int x = 0; x < n; ++x) {
        double a = std::numbers::pi * k * (x + 0.5) / n;
        c[k * n + x] = norm * std::cos(a);
        s[k * n + x] = norm * std::sin(a);
      }
    }
  };
  basis(nx, cx_, sx_);
  basis(ny, cy_, sy_);
}

void PoissonSolver::solve(const std::vector<double> &rho,
                          std::vector<double> &phi, std::vector<double> &fx,
                          std::vector<double> &fy) const {
  if (rho.size() != static_cast<size_t>(nx_ * ny_)) {
    throw std::invalid_argument("density grid size");
  }
  if (fast_) {
    solve_fast(rho, &phi, fx, fy);
    return;
  }
  // Keep the small-grid/one-thread implementation intact: wrapping its loops
  // in thread callbacks inhibits vectorization on some compilers.
  if (nx_ * ny_ >= 16384 && threads_ > 1) {
    solve_dense_parallel(rho, phi, fx, fy);
    return;
  }
  const int nx = nx_, ny = ny_;
  std::vector<double> temp(nx * ny), coeff(nx * ny);
  // Accumulate each output in the original x order, with contiguous y lanes
  // in the inner loop. This exposes independent outputs to SIMD without
  // reassociating a floating-point reduction.
  for (int k = 0; k < nx; ++k) {
    for (int x = 0; x < nx; ++x) {
      for (int y = 0; y < ny; ++y) {
        temp[k * ny + y] += cx_[k * nx + x] * rho[x * ny + y];
      }
    }
  }
  for (int k = 0; k < nx; ++k) {
    for (int l = 0; l < ny; ++l) {
      double v = 0;
      for (int y = 0; y < ny; ++y) {
        v += cy_[l * ny + y] * temp[k * ny + y];
      }
      double wx = std::numbers::pi * k / width_,
             wy = std::numbers::pi * l / height_;
      coeff[k * ny + l] =
          (k || l) ? v / (wx * wx + wy * wy +
                          (screening_ > 0 ? 1 / (screening_ * screening_) : 0))
                   : 0;
    }
  }
  // Inverse mixed cosine/sine transforms. E = -grad(phi).
  std::vector<double> vy(nx * ny);
  std::fill(temp.begin(), temp.end(), 0);
  for (int k = 0; k < nx; ++k) {
    for (int l = 0; l < ny; ++l) {
      for (int y = 0; y < ny; ++y) {
        double v = coeff[k * ny + l];
        temp[k * ny + y] += cy_[l * ny + y] * v;
        vy[k * ny + y] += sy_[l * ny + y] * v * std::numbers::pi * l / height_;
      }
    }
  }
  phi.assign(nx * ny, 0);
  fx.assign(nx * ny, 0);
  fy.assign(nx * ny, 0);
  for (int x = 0; x < nx; ++x) {
    for (int k = 0; k < nx; ++k) {
      for (int y = 0; y < ny; ++y) {
        int i = x * ny + y, j = k * ny + y;
        phi[i] += cx_[k * nx + x] * temp[j];
        fx[i] += sx_[k * nx + x] * temp[j] * std::numbers::pi * k / width_;
        fy[i] += cx_[k * nx + x] * vy[j];
      }
    }
  }
}

void PoissonSolver::solve(const std::vector<double> &rho,
                          std::vector<double> &fx,
                          std::vector<double> &fy) const {
  if (fast_ && rho.size() == static_cast<size_t>(nx_ * ny_)) {
    solve_fast(rho, nullptr, fx, fy);
    return;
  }
  std::vector<double> phi;
  solve(rho, phi, fx, fy);
}

void PoissonSolver::solve_dense_parallel(const std::vector<double> &rho,
                                         std::vector<double> &phi,
                                         std::vector<double> &fx,
                                         std::vector<double> &fy) const {
  const int nx = nx_, ny = ny_;
  const int threads = threads_;
  std::vector<double> temp(nx * ny), coeff(nx * ny);
  // Accumulate each output in the original x order, with contiguous y lanes
  // in the inner loop. This exposes independent outputs to SIMD without
  // reassociating a floating-point reduction.
  parallel_lines(nx, threads, [&](int k) {
    for (int x = 0; x < nx; ++x) {
      for (int y = 0; y < ny; ++y) {
        temp[k * ny + y] += cx_[k * nx + x] * rho[x * ny + y];
      }
    }
  });
  parallel_lines(nx, threads, [&](int k) {
    for (int l = 0; l < ny; ++l) {
      double v = 0;
      for (int y = 0; y < ny; ++y) {
        v += cy_[l * ny + y] * temp[k * ny + y];
      }
      double wx = std::numbers::pi * k / width_,
             wy = std::numbers::pi * l / height_;
      coeff[k * ny + l] =
          (k || l) ? v / (wx * wx + wy * wy +
                          (screening_ > 0 ? 1 / (screening_ * screening_) : 0))
                   : 0;
    }
  });
  // Inverse mixed cosine/sine transforms. E = -grad(phi).
  std::vector<double> vy(nx * ny);
  std::fill(temp.begin(), temp.end(), 0);
  parallel_lines(nx, threads, [&](int k) {
    for (int l = 0; l < ny; ++l) {
      for (int y = 0; y < ny; ++y) {
        double v = coeff[k * ny + l];
        temp[k * ny + y] += cy_[l * ny + y] * v;
        vy[k * ny + y] += sy_[l * ny + y] * v * std::numbers::pi * l / height_;
      }
    }
  });
  phi.assign(nx * ny, 0);
  fx.assign(nx * ny, 0);
  fy.assign(nx * ny, 0);
  parallel_lines(nx, threads, [&](int x) {
    for (int k = 0; k < nx; ++k) {
      for (int y = 0; y < ny; ++y) {
        int i = x * ny + y, j = k * ny + y;
        phi[i] += cx_[k * nx + x] * temp[j];
        fx[i] += sx_[k * nx + x] * temp[j] * std::numbers::pi * k / width_;
        fy[i] += cx_[k * nx + x] * vy[j];
      }
    }
  });
}
} // namespace DreamPlace::native
