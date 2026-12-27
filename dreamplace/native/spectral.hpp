// BSD-3-Clause. See LICENSE.
#pragma once
#include <memory>
#include <vector>

namespace DreamPlace::native {
// Separable orthonormal DCT-II / DCT-III Poisson solve with Neumann boundaries.
// Default: dense CPU transform O(nx*ny*(nx+ny)), preserving reduction order.
// Opt-in fast DCT (radix 4, power-of-two grids) uses O(nx*ny*log(nx*ny)); no
// external FFT dependency. Its result does not depend on the thread count.
class PoissonSolver {
public:
  PoissonSolver(int nx, int ny, double width, double height, bool fast = false,
                double screening_length = 0, int num_threads = 1);
  void solve(const std::vector<double> &density, std::vector<double> &potential,
             std::vector<double> &field_x, std::vector<double> &field_y) const;
  // Without the potential.
  void solve(const std::vector<double> &density, std::vector<double> &field_x,
             std::vector<double> &field_y) const;

  struct Transform; // the factors of one length

private:
  void solve_fast(const std::vector<double> &density,
                  std::vector<double> *potential, std::vector<double> &field_x,
                  std::vector<double> &field_y) const;
  void solve_dense_parallel(const std::vector<double> &density,
                            std::vector<double> &potential,
                            std::vector<double> &field_x,
                            std::vector<double> &field_y) const;
  int nx_, ny_;
  double width_, height_;
  bool fast_;
  double screening_;
  int threads_;
  std::vector<double> cx_, cy_, sx_, sy_;
  std::shared_ptr<const Transform> transform_x_, transform_y_;
};
} // namespace DreamPlace::native
