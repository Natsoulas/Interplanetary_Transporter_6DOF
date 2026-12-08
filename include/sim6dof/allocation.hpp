// Thruster allocation: the voting scheme of simplexrunner.m feeding the
// SIMPS "strategy simplex" constrained minimiser (simps.m, Bajzer & Penzar)
// with the cost function of T_CONSTRAINT.m.
#pragma once

#include <functional>
#include <vector>

#include "sim6dof/linalg.hpp"
#include "sim6dof/model.hpp"

namespace sim6dof {

/// simps.m. Minimises fun(x) over x(ix) subject to vlb <= x <= vub (bounds
/// are enforced by clamping inside the wrapper plus penalty terms).
struct SimpsOptions {
  double tol_x = 1e-4;  ///< options(2)
  double tol_f = 1e-4;  ///< options(3)
  int max_fcalls = 0;   ///< options(14); 0 -> 50 * lx
};

struct SimpsResult {
  std::vector<double> x;
  double fmin = 0.0;
  long fcalls = 0;
};

/// `wrapped_cost` receives the *unclamped* full vector x1 and the clamped
/// vector x0 and must return the penalised cost (simps.m 'wrapper').
using SimpsCost = std::function<double(const std::vector<double>& x1, const std::vector<double>& x0,
                                       const std::vector<double>& x_sub)>;

SimpsResult simps(const SimpsCost& cost, std::vector<double> x, std::vector<int> ix,
                  const std::vector<double>& vlb, const std::vector<double>& vub,
                  const SimpsOptions& opt);

struct AllocationResult {
  std::vector<double> x;        ///< per-thruster burn fraction of the control period in [0, 1]
  std::vector<int> votes;       ///< T_vote
  std::vector<double> isp_cost; ///< ISP (prop cost weight)
  Vec3 torque;                  ///< torque produced by x (body) [N m]
  Vec3 force;                   ///< force produced by x (body) [N]
  long fcalls = 0;
};

/// simplexrunner.m. L_ref / F_ref in body frame. Thruster positions are
/// already relative to the centre of mass.
AllocationResult allocateThrusters(const std::vector<Thruster>& thrusters, const Vec3& L_ref,
                                   const Vec3& F_ref, const SimConfig& cfg);

}  // namespace sim6dof
