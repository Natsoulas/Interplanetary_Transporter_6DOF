#include "sim6dof/allocation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace sim6dof {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

/// simps.m internal 'tol': relative distance between a and b.
double relTol(double a, double b) {
  double c = (std::fabs(a) + std::fabs(b)) / 2.0;
  if (c < kEps) c = 1.0;
  return std::fabs(b - a) / c;
}

/// Evaluates the user cost for a sub-vector of free coordinates.
class Wrapper {
 public:
  Wrapper(const SimpsCost& cost, const std::vector<double>& vlb, const std::vector<double>& vub)
      : cost_(cost), vlb_(vlb), vub_(vub) {}

  /// x_full: the full vector the sub-vector is embedded into; idx: which coordinates.
  double operator()(const std::vector<double>& xs, const std::vector<double>& x_full,
                    const std::vector<int>& idx) {
    x1_ = x_full;
    for (std::size_t k = 0; k < idx.size(); ++k) x1_[static_cast<std::size_t>(idx[k])] = xs[k];
    x0_.resize(x1_.size());
    for (std::size_t k = 0; k < x1_.size(); ++k) x0_[k] = std::max(std::min(x1_[k], vub_[k]), vlb_[k]);
    return cost_(x1_, x0_, xs);
  }

 private:
  const SimpsCost& cost_;
  const std::vector<double>& vlb_;
  const std::vector<double>& vub_;
  std::vector<double> x1_, x0_;
};

/// simps.m internal 'amoeba' (Nelder-Mead, FMINS coefficients).
/// v: n x (n+1) simplex stored as n+1 column vectors of length n.
std::vector<double> amoeba(std::vector<std::vector<double>> v, double tolf, long maxfcalls,
                           const std::vector<double>& x_full, const std::vector<int>& idx,
                           Wrapper& wrap, double& fmin, long& fcalls) {
  const double rho = 1.0, chi = 2.0, psi = 0.5, sigma = 0.5;
  const std::size_t n = v[0].size();
  std::vector<double> fv(n + 1);
  for (std::size_t j = 0; j <= n; ++j) fv[j] = wrap(v[j], x_full, idx);

  std::vector<std::size_t> order(n + 1);
  auto sortSimplex = [&]() {
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return fv[a] < fv[b]; });
    std::vector<std::vector<double>> v2(n + 1);
    std::vector<double> f2(n + 1);
    for (std::size_t j = 0; j <= n; ++j) {
      v2[j] = std::move(v[order[j]]);
      f2[j] = fv[order[j]];
    }
    v = std::move(v2);
    fv = std::move(f2);
  };
  sortSimplex();
  fmin = fv[0];
  fcalls = static_cast<long>(n) + 1;

  std::vector<double> xbar(n), xr(n), xe(n), xc(n);
  while (fcalls < maxfcalls && relTol(fmin, fv[n]) > tolf) {
    std::fill(xbar.begin(), xbar.end(), 0.0);
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t k = 0; k < n; ++k) xbar[k] += v[j][k];
    for (double& b : xbar) b /= static_cast<double>(n);

    for (std::size_t k = 0; k < n; ++k) xr[k] = (1 + rho) * xbar[k] - rho * v[n][k];
    const double fxr = wrap(xr, x_full, idx);
    ++fcalls;

    if (fxr < fv[0]) {
      for (std::size_t k = 0; k < n; ++k) xe[k] = (1 + rho * chi) * xbar[k] - rho * chi * v[n][k];
      const double fxe = wrap(xe, x_full, idx);
      ++fcalls;
      if (fxe < fxr) {
        v[n] = xe;
        fv[n] = fxe;
      } else {
        v[n] = xr;
        fv[n] = fxr;
      }
    } else if (fxr < fv[n - 1]) {
      v[n] = xr;
      fv[n] = fxr;
    } else {
      bool shrink = false;
      if (fxr < fv[n]) {  // outside contraction
        for (std::size_t k = 0; k < n; ++k) xc[k] = (1 + psi * rho) * xbar[k] - psi * rho * v[n][k];
        const double fxc = wrap(xc, x_full, idx);
        ++fcalls;
        if (fxc <= fxr) {
          v[n] = xc;
          fv[n] = fxc;
        } else {
          shrink = true;
        }
      } else {  // inside contraction
        for (std::size_t k = 0; k < n; ++k) xc[k] = (1 - psi) * xbar[k] + psi * v[n][k];
        const double fxcc = wrap(xc, x_full, idx);
        ++fcalls;
        if (fxcc < fv[n]) {
          v[n] = xc;
          fv[n] = fxcc;
        } else {
          shrink = true;
        }
      }
      if (shrink) {
        for (std::size_t j = 1; j <= n; ++j) {
          for (std::size_t k = 0; k < n; ++k) v[j][k] = v[0][k] + sigma * (v[j][k] - v[0][k]);
          // simps.m evaluated the shrunk vertices but never stored the values,
          // leaving stale costs in the simplex ordering; store them as FMINS does.
          fv[j] = wrap(v[j], x_full, idx);
        }
        fcalls += static_cast<long>(n);
      }
    }
    sortSimplex();
    fmin = fv[0];
  }
  return v[0];
}

}  // namespace

SimpsResult simps(const SimpsCost& cost, std::vector<double> x, std::vector<int> ix,
                  const std::vector<double>& vlb, const std::vector<double>& vub,
                  const SimpsOptions& opt) {
  std::sort(ix.begin(), ix.end());
  ix.erase(std::unique(ix.begin(), ix.end()), ix.end());
  const std::size_t lx = ix.size();
  SimpsResult res;
  if (lx == 0) {
    res.x = x;
    return res;
  }
  const long maxfcalls = opt.max_fcalls > 0 ? opt.max_fcalls : static_cast<long>(50 * lx);
  Wrapper wrap(cost, vlb, vub);

  std::vector<double> xx(lx);
  for (std::size_t k = 0; k < lx; ++k) xx[k] = x[static_cast<std::size_t>(ix[k])];
  if (std::all_of(xx.begin(), xx.end(), [](double a) { return std::fabs(a) < kEps; }))
    for (double& a : xx) a += kEps;

  // Guess goes to a corner: v = repmat(xx,1,lx+1) + [diag(d*xx) zeros(lx,1)]
  const double d = 0.5;
  std::vector<std::vector<double>> v(lx + 1, xx);
  for (std::size_t j = 0; j < lx; ++j) v[j][j] += d * xx[j];

  long fcalls = 0;
  double dv = std::numeric_limits<double>::infinity();
  double fmin = 0.0;
  std::vector<double> y(lx);

  auto setX = [&]() {
    for (std::size_t k = 0; k < lx; ++k) x[static_cast<std::size_t>(ix[k])] = y[k];
  };
  // 2-D sub-simplex call on coordinates (j1a, j1b) of the free set.
  auto twoDim = [&](std::size_t a, std::size_t b, bool third_uses_xx_first) {
    std::vector<std::vector<double>> v2(3, std::vector<double>(2));
    v2[0] = {xx[a], xx[b]};
    v2[1] = {y[a], y[b]};
    v2[2] = third_uses_xx_first ? std::vector<double>{xx[a], y[b]} : std::vector<double>{y[a], xx[b]};
    const std::vector<int> sub = {ix[a], ix[b]};
    long fc = 0;
    const auto r = amoeba(v2, opt.tol_f, maxfcalls, x, sub, wrap, fmin, fc);
    y[a] = r[0];
    y[b] = r[1];
    fcalls += fc;
    setX();
  };

  std::size_t i = 0;
  while (i < lx && dv >= opt.tol_x) {
    long fc = 0;
    y = amoeba(v, opt.tol_f, maxfcalls, x, ix, wrap, fmin, fc);
    setX();
    fcalls += fc;
    if (lx == 1) break;
    if (lx == 2) {
      v[0] = y;
    } else {
      for (std::size_t j = 0; j + 1 < lx; ++j) {
        twoDim(j, j + 1, true);
        v[j] = y;
      }
    }
    twoDim(0, lx - 1, true);
    v[lx - 1] = y;
    if (lx > 3)
      twoDim(1, lx - 2, false);
    else
      twoDim(0, lx - 1, false);
    v[lx] = y;

    dv = 0.0;
    for (std::size_t k = 0; k < lx; ++k) {
      double mn = v[0][k], mx = v[0][k];
      for (std::size_t j = 1; j <= lx; ++j) {
        mn = std::min(mn, v[j][k]);
        mx = std::max(mx, v[j][k]);
      }
      dv = std::max(dv, relTol(mn, mx));
    }
    ++i;
  }
  res.x = x;
  res.fmin = fmin;
  res.fcalls = fcalls;
  return res;
}

AllocationResult allocateThrusters(const std::vector<Thruster>& th, const Vec3& L_ref,
                                   const Vec3& F_ref, const SimConfig& cfg) {
  const std::size_t N = th.size();
  AllocationResult out;
  out.x.assign(N, 0.0);
  out.votes.assign(N, 0);
  out.isp_cost.assign(N, 1.0);
  if (norm(L_ref) == 0.0 && norm(F_ref) == 0.0) return out;

  // Per-thruster torque (d) and force (g) per unit thrust, and at full thrust.
  std::vector<Vec3> d(N), g(N), Lvec(N), Fvec(N);
  for (std::size_t k = 0; k < N; ++k) {
    g[k] = th[k].direction;
    d[k] = cross(th[k].position, th[k].direction);
    Fvec[k] = th[k].forceVector();
    Lvec[k] = th[k].torqueVector();
  }

  // Minimum-norm single-axis solutions used for voting: thruster k "helps"
  // axis a if (proj_k / sum(proj^2)) * cmd_a exceeds the threshold.
  auto axisVote = [&](const std::vector<Vec3>& proj, const Vec3& cmd, double threshold,
                      std::size_t axis, std::vector<int>& votes) {
    double ss = 0.0;
    for (std::size_t k = 0; k < N; ++k) ss += proj[k][axis] * proj[k][axis];
    if (ss == 0.0) return;
    for (std::size_t k = 0; k < N; ++k)
      if (proj[k][axis] / ss * cmd[axis] > threshold) ++votes[k];
  };

  const bool slew = cfg.mode == ControlMode::Slew;
  for (std::size_t a = 0; a < 3; ++a) {
    if (slew)
      axisVote(d, L_ref, 1.0, a, out.votes);   // IIx/IIy/IIz (FFx = -1: no force votes)
    else
      axisVote(g, F_ref, 0.0, a, out.votes);   // IIfx/IIfy/IIfz (Fx = -1: no torque votes)
  }

  const std::vector<Vec3>& A = slew ? Lvec : Fvec;
  const Vec3 b = slew ? L_ref : F_ref;
  const std::vector<Vec3>& A_alt = slew ? Fvec : Lvec;
  const Vec3 b_alt = slew ? F_ref : L_ref;

  std::vector<int> XI;
  for (std::size_t k = 0; k < N; ++k)
    if (out.votes[k] > 0) XI.push_back(static_cast<int>(k));
  if (XI.empty()) return out;

  std::vector<double> X_LB(N, 0.0), X_UB(N, 1.0), X_init(N, 0.05);
  for (std::size_t k = 0; k < N; ++k) {
    if (out.votes[k] > 1) out.isp_cost[k] = 1.0 / (out.votes[k] * out.votes[k]);
    if (out.votes[k] == 0) X_init[k] = 0.0;
  }

  const std::vector<double>& ISP = out.isp_cost;
  const double TRGT_PEN = cfg.trgt_pen, ALT_PEN = cfg.alt_pen, BND_PEN = cfg.bnd_pen,
               PROP_PEN = cfg.prop_pen, TNUM_PEN = cfg.tnum_pen;
  const int TNUM_LIM = cfg.tnum_lim;

  // T_CONSTRAINT.m + the penalty augmentation in simps.m 'wrapper'.
  SimpsCost cost = [&](const std::vector<double>& x1, const std::vector<double>& x0,
                       const std::vector<double>& xs) {
    double F = 0.0;
    Vec3 Ax{}, Aalt{};
    for (std::size_t k = 0; k < N; ++k) {
      F += x0[k] * ISP[k];
      Ax += A[k] * x0[k];
      Aalt += A_alt[k] * x0[k];
    }
    const Vec3 G = (Ax - b) * TRGT_PEN;
    const Vec3 G_alt = (Aalt - b_alt) * ALT_PEN;

    const long used = std::count_if(xs.begin(), xs.end(), [](double v) { return v > 0.00001; });
    if (used > TNUM_LIM) F = F * TNUM_PEN * static_cast<double>(used - TNUM_LIM);

    double lb = 0.0, ub = 0.0;
    for (std::size_t k = 0; k < N; ++k) {
      const double l = X_LB[k] - x1[k];
      if (l > -1e-10) lb += std::fabs(l);
      const double u = x1[k] - X_UB[k];
      if (u > 0.0) ub += u;
    }
    return PROP_PEN * F + 1e8 * lb + BND_PEN * ub +
           (std::fabs(G.x) + std::fabs(G.y) + std::fabs(G.z)) +
           (std::fabs(G_alt.x) + std::fabs(G_alt.y) + std::fabs(G_alt.z));
  };

  SimpsOptions opt;
  opt.tol_x = cfg.simplex_tol_x;
  opt.tol_f = cfg.simplex_tol_f;
  opt.max_fcalls = cfg.simplex_max_fcalls_per_thruster * static_cast<int>(N);
  const SimpsResult r = simps(cost, X_init, XI, X_LB, X_UB, opt);
  out.fcalls = r.fcalls;

  // The burn fraction is physically limited to [0, 1] of the control period
  // (the main loop capped t_s at 1 s and skipped t_s <= 0).
  for (std::size_t k = 0; k < N; ++k) {
    out.x[k] = std::max(X_LB[k], std::min(X_UB[k], r.x[k]));
    out.torque += Lvec[k] * out.x[k];
    out.force += Fvec[k] * out.x[k];
  }
  return out;
}

}  // namespace sim6dof
