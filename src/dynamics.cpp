#include "sim6dof/dynamics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "sim6dof/attitude.hpp"

namespace sim6dof {

GravityEnvironment GravityEnvironment::fromConfig(const SimConfig& cfg, double epoch_jd) {
  GravityEnvironment env;
  env.eph = Ephemeris::defaultSolarSystem(epoch_jd);
  env.eph.mu_sun = cfg.mu_sun;
  auto& b = env.eph.bodies;
  b[kEarth].mu = cfg.mu_earth;
  b[kEarth].mu_primary = cfg.mu_sun;
  b[kMoon].mu = cfg.mu_moon;
  b[kMoon].mu_primary = cfg.mu_earth;
  b[kMars].mu = cfg.mu_mars;
  b[kMars].mu_primary = cfg.mu_sun;
  for (auto& body : b) body.finalize();
  env.r_soi_earth = sphereOfInfluence(b[kEarth].a, cfg.mu_earth, cfg.mu_sun);
  // The Moon orbits the Earth, so its sphere of influence is taken w.r.t. the
  // Earth (the MATLAB code used the Sun's mu, giving an SOI of only ~400 km).
  env.r_soi_moon = sphereOfInfluence(b[kMoon].a, cfg.mu_moon, cfg.mu_earth);
  env.r_soi_mars = sphereOfInfluence(b[kMars].a, cfg.mu_mars, cfg.mu_sun);
  return env;
}

Dynamics::Dynamics(const SimConfig& cfg, const GravityEnvironment& env)
    : cfg_(cfg), env_(env), I_(cfg.inertia()), Iinv_(inverse(cfg.inertia())) {}

Vec3 Dynamics::burnForce(double t) const {
  const double tr = std::round(t);
  if (tr >= cfg_.burn_start && tr <= cfg_.burn_end) return cfg_.burn_force_body;
  return {};
}

namespace {
inline Vec3 pointMass(double mu, const Vec3& r) {
  const double n = norm(r);
  return (-mu / (n * n * n)) * r;
}
}  // namespace

Vec3 Dynamics::gravityGradient(double t, const State& z) const {
  const Vec3 r = stateVec(z, 7);
  const double mus[3] = {cfg_.mu_earth, cfg_.mu_moon, cfg_.mu_mars};
  Vec3 rel[3];
  double best = 0.0;
  int idx = 0;
  for (int k = 0; k < 3; ++k) {
    rel[k] = r - env_.eph.helioPosition(k, t);
    const double d = norm(rel[k]);
    if (k == 0 || d < best) {
      best = d;
      idx = k;
    }
  }
  const Mat3 BN = quat2dcm(stateQuat(z));
  const Vec3 nadir_B = BN * (-1.0 * rel[idx] / best);
  return cross((3.0 * mus[idx] / (best * best * best)) * nadir_B, I_ * nadir_B);
}

State Dynamics::derivative(double t, const State& z, const Actuation& act) const {
  const Quat q = normalized(stateQuat(z));
  const Vec3 w = stateVec(z, 4);
  const Vec3 r = stateVec(z, 7);
  const Vec3 v = stateVec(z, 10);
  const Vec3 r_d = stateVec(z, 13);
  const Vec3 v_d = stateVec(z, 16);

  const Vec3 rE = env_.eph.helioPosition(kEarth, t);
  const Vec3 rM = env_.eph.helioPosition(kMoon, t);
  const Vec3 rMa = env_.eph.helioPosition(kMars, t);

  const Vec3 r23 = r - rE, r23_d = r_d - rE, r24 = r - rM, r25 = r - rMa;
  const bool earth_on = norm(r23) <= env_.r_soi_earth;
  const bool moon_on = norm(r24) <= env_.r_soi_moon;
  const bool mars_on = norm(r25) <= env_.r_soi_mars;

  const Mat3 BN = quat2dcm(q);
  const Mat3 NB = BN.transpose();
  const Vec3 burn = burnForce(t);

  Vec3 a = pointMass(cfg_.mu_sun, r);
  if (earth_on) a += pointMass(cfg_.mu_earth, r23);
  if (moon_on) a += pointMass(cfg_.mu_moon, r24);
  if (mars_on) a += pointMass(cfg_.mu_mars, r25);
  // Thruster and engine forces are body-frame quantities: rotate to N.
  a += NB * (act.force_body + burn) / cfg_.mass;

  Vec3 ad = pointMass(cfg_.mu_sun, r_d);
  if (earth_on) ad += pointMass(cfg_.mu_earth, r23_d);
  const double burn_mag = norm(burn);
  if (burn_mag > 0.0) ad += normalized(v_d) * (burn_mag / cfg_.mass);

  Vec3 torque = act.torque_body;
  if (cfg_.gravity_gradient) torque += gravityGradient(t, z);
  const Vec3 wdot = Iinv_ * (torque - cross(w, I_ * w));
  const Quat qdot = quatDerivative(q, w);

  State dz{};
  for (std::size_t i = 0; i < 4; ++i) dz[i] = qdot[i];
  setVec(dz, 4, wdot);
  setVec(dz, 7, v);
  setVec(dz, 10, a);
  setVec(dz, 13, v_d);
  setVec(dz, 16, ad);
  return dz;
}

void integrateDP45(const std::function<State(double, const State&)>& f, double t0, double t1,
                   State& z, const State& atol, const State& rtol, double& h_guess,
                   IntegratorStats* stats, bool normalize_quaternion) {
  // Dormand-Prince coefficients.
  static constexpr double c2 = 1.0 / 5, c3 = 3.0 / 10, c4 = 4.0 / 5, c5 = 8.0 / 9;
  static constexpr double a21 = 1.0 / 5;
  static constexpr double a31 = 3.0 / 40, a32 = 9.0 / 40;
  static constexpr double a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9;
  static constexpr double a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561,
                          a54 = -212.0 / 729;
  static constexpr double a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247,
                          a64 = 49.0 / 176, a65 = -5103.0 / 18656;
  static constexpr double b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784,
                          b6 = 11.0 / 84;
  static constexpr double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920,
                          e5 = -17253.0 / 339200, e6 = 22.0 / 525, e7 = -1.0 / 40;

  const double span = t1 - t0;
  if (span <= 0.0) return;
  double t = t0;
  double h = std::min(h_guess > 0 ? h_guess : span, span);
  const double hmin = 1e-12 * std::max(1.0, std::fabs(t1));

  State k1 = f(t, z), k2, k3, k4, k5, k6, k7, y, ynew;
  if (stats) ++stats->fevals;
  while (t < t1) {
    const bool last = (t + h >= t1 - 1e-12 * std::max(1.0, std::fabs(t1)));
    if (last) h = t1 - t;
    for (std::size_t i = 0; i < kStateSize; ++i) y[i] = z[i] + h * a21 * k1[i];
    k2 = f(t + c2 * h, y);
    for (std::size_t i = 0; i < kStateSize; ++i) y[i] = z[i] + h * (a31 * k1[i] + a32 * k2[i]);
    k3 = f(t + c3 * h, y);
    for (std::size_t i = 0; i < kStateSize; ++i)
      y[i] = z[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    k4 = f(t + c4 * h, y);
    for (std::size_t i = 0; i < kStateSize; ++i)
      y[i] = z[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    k5 = f(t + c5 * h, y);
    for (std::size_t i = 0; i < kStateSize; ++i)
      y[i] = z[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
    k6 = f(t + h, y);
    for (std::size_t i = 0; i < kStateSize; ++i)
      ynew[i] = z[i] + h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
    const double tnew = last ? t1 : t + h;
    k7 = f(tnew, ynew);
    if (stats) stats->fevals += 6;

    double err = 0.0;
    for (std::size_t i = 0; i < kStateSize; ++i) {
      const double ei = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
      const double sc = atol[i] + rtol[i] * std::max(std::fabs(z[i]), std::fabs(ynew[i]));
      err = std::max(err, std::fabs(ei) / sc);
    }

    if (err <= 1.0) {
      t = tnew;
      z = ynew;
      // Keep the quaternion on the unit sphere.
      double qn = 1.0;
      if (normalize_quaternion) {
        qn = std::sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2] + z[3] * z[3]);
        for (std::size_t i = 0; i < 4; ++i) z[i] /= qn;
      }
      k1 = (qn == 1.0) ? k7 : f(t, z);
      if (qn != 1.0 && stats) ++stats->fevals;
      if (stats) ++stats->steps;
      const double fac = err == 0.0 ? 5.0 : std::min(5.0, std::max(0.2, 0.9 * std::pow(err, -0.2)));
      const double hnext = h * fac;
      if (!last) h_guess = hnext;
      h = hnext;
    } else {
      if (stats) ++stats->rejected;
      h *= std::max(0.1, 0.9 * std::pow(err, -0.2));
      if (h < hmin) throw std::runtime_error("integrateDP45: step size underflow");
    }
  }
}

}  // namespace sim6dof
