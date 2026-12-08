#include "sim6dof/control.hpp"

#include <algorithm>
#include <cmath>

#include "sim6dof/attitude.hpp"
#include "sim6dof/orbit.hpp"

namespace sim6dof {

AttitudeReference velocityTrackingReference(const Vec3& radial, const Vec3& velly, double mu) {
  AttitudeReference ref;
  const Vec3 vhat = normalized(velly);
  const Vec3 h = cross(radial, velly);
  const Vec3 hhat = normalized(h);
  const Vec3 thehat = -1.0 * cross(vhat, hhat);
  ref.N_C_R = Mat3::fromColumns(thehat, hhat, vhat);

  const OrbitalElements el = cartesianToElements(radial, velly, mu);
  ref.e = el.e;
  ref.nu = el.nu;

  const double e = el.e;
  const double c = std::cos(el.nu), s = std::sin(el.nu);
  const double r = norm(radial);
  const double rdot = dot(radial, velly) / r;          // radial velocity
  const double nud = norm(h) / (r * r);                // true-anomaly rate
  const double nudd = -2.0 * (rdot / r) * nud;         // d/dt of h/r^2 (h const)

  // The velocity vector turns at d(nu - gamma)/dt = f(nu) * nudot with
  // f(nu) = (1 + e cos nu) / (1 + e^2 + 2 e cos nu), f'(nu) = e (1-e^2) sin nu / D^2.
  const double D = 1.0 + e * e + 2.0 * e * c;
  const double f = (1.0 + e * c) / D;
  const double fprime = e * (1.0 - e * e) * s / (D * D);
  ref.w_RN_N = (f * nud) * hhat;
  ref.wdot_RN_N = (f * nudd + fprime * nud * nud) * hhat;
  return ref;
}

AttitudeCommand attitudeController(const Quat& q_BN, const Vec3& w, const AttitudeReference& ref,
                                   const SimConfig& cfg) {
  AttitudeCommand out;
  const Mat3 BN = quat2dcm(q_BN);
  const Mat3 BR = BN * ref.N_C_R;  // [BR] = [BN][NR]
  out.q_BR = dcm2quat(BR);
  out.sigma_BR = quat2mrp(out.q_BR);

  const Mat3 RN = ref.N_C_R.transpose();
  const Vec3 w_RN_R = RN * ref.w_RN_N;
  const Vec3 wdot_RN_R = RN * ref.wdot_RN_N;  // identical in R and N (w x w = 0)
  const Vec3 w_r_B = BR * w_RN_R;
  const Vec3 wdot_r_B = BR * wdot_RN_R;
  out.delta_w = w - w_r_B;

  const Mat3 I = cfg.inertia();
  out.L = -1.0 * cfg.K * out.sigma_BR - cfg.P() * out.delta_w +
          I * (wdot_r_B - cross(w, w_r_B)) + cross(w, I * w) - cfg.L_external;
  return out;
}

OrbitCommand orbitController(const Vec3& r, const Vec3& v, const Vec3& r_des, const Vec3& v_des,
                             double mu, const SimConfig& cfg) {
  auto f_kep = [mu](const Vec3& x) {
    const double n = norm(x);
    return (-mu / (n * n * n)) * x;
  };
  OrbitCommand out;
  out.delta_r = r - r_des;
  out.delta_v = v - v_des;
  out.A = f_kep(r);
  out.B = f_kep(r_des);
  const Vec3 F_com = -1.0 * (out.A - out.B) - cfg.K1 * out.delta_r - cfg.K2 * out.delta_v;
  out.F = F_com * cfg.mass;
  return out;
}

Vec3 saturate(const Vec3& x, const Vec3& cap) {
  Vec3 r;
  for (std::size_t i = 0; i < 3; ++i) r[i] = std::copysign(std::min(std::fabs(x[i]), cap[i]), x[i]);
  return r;
}

}  // namespace sim6dof
