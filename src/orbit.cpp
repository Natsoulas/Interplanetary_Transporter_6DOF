#include "sim6dof/orbit.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace sim6dof {

void thieleInnes(double a, double e, double I, double w, double O, Vec3& A, Vec3& B) {
  const double cO = std::cos(O), sO = std::sin(O);
  const double cw = std::cos(w), sw = std::sin(w);
  const double cI = std::cos(I), sI = std::sin(I);
  const double b = a * std::sqrt(1.0 - e * e);
  A = {a * (cO * cw - sO * cI * sw), a * (sO * cw + cO * cI * sw), a * sI * sw};
  B = {-b * (cO * sw + sO * cI * cw), b * (-sO * sw + cO * cI * cw), b * sI * cw};
}

double meanAnomaly(double n, double dt) { return wrapTo2Pi(n * dt); }

double invertKepler(double M, double e, double E0, int* iterations) {
  if (e == 0.0) {
    if (iterations) *iterations = 1;
    return M;
  }
  // Same tolerance as invertKepler.m: eps(2*pi).
  const double tol = std::nextafter(kTwoPi, 10.0) - kTwoPi;
  double E = E0;
  double del = 1.0;
  int counter = 1;
  const int maxcounter = 1000;
  while (del > tol && counter < maxcounter) {
    E = E - (M - E + e * std::sin(E)) / (e * std::cos(E) - 1.0);
    del = std::fabs(M - (E - e * std::sin(E)));
    ++counter;
  }
  if (iterations) *iterations = counter;
  return E;
}

Vec3 keplerPosition(const Vec3& A, const Vec3& B, double E, double e) {
  return A * (std::cos(E) - e) + B * std::sin(E);
}

Vec3 keplerVelocity(const Vec3& A, const Vec3& B, double E, double e, double n) {
  return (n / (1.0 - e * std::cos(E))) * (-1.0 * A * std::sin(E) + B * std::cos(E));
}

OrbitalElements cartesianToElements(const Vec3& r_vec, const Vec3& v_vec, double mu) {
  const Vec3 h_vec = cross(r_vec, v_vec);
  const double r_mag = norm(r_vec);
  const double v_mag = norm(v_vec);
  const double h_mag = norm(h_vec);

  const Vec3 r_hat = r_vec / r_mag;
  const Vec3 e_vec = cross(v_vec, h_vec) / mu - r_hat;
  OrbitalElements el;
  el.e = norm(e_vec);

  const Vec3 h_hat = h_vec / h_mag;
  const Vec3 e_hat = e_vec / el.e;
  const Vec3 p_hat = cross(h_hat, e_hat);
  // DCM_PN = [e_hat, p_hat, h_hat]' (3-1-3 sequence); row 3 = h_hat, column 3 = z-components.
  el.raan = wrapTo2Pi(std::atan2(h_hat.x, -h_hat.y));
  el.i = std::acos(std::fmax(-1.0, std::fmin(1.0, h_hat.z)));
  el.argp = wrapTo2Pi(std::atan2(e_hat.z, p_hat.z));
  el.nu = std::atan2(dot(cross(e_hat, r_hat), h_hat), dot(e_hat, r_hat));
  el.a = mu * r_mag / (2.0 * mu - v_mag * v_mag * r_mag);

  const double E_tot = v_mag * v_mag / 2.0 - mu / r_mag;
  if (E_tot == 0.0) throw std::runtime_error("Code cannot convert parabolic orbit sets");
  return el;
}

OrbitalElements cartesianToMeanElements(const Vec3& r, const Vec3& v, double mu, double dt) {
  OrbitalElements el = cartesianToElements(r, v, mu);
  const double E_tot = dot(v, v) / 2.0 - mu / norm(r);
  const double TA = el.nu;
  if (E_tot < 0) {
    const double E = 2.0 * std::atan(std::sqrt((1 - el.e) / (1 + el.e)) * std::tan(TA / 2.0));
    const double M = E - el.e * std::sin(E);
    el.nu = wrapTo2Pi(M - std::sqrt(mu / (el.a * el.a * el.a)) * dt);
  } else {
    const double H = 2.0 * std::atanh(std::sqrt((el.e - 1) / (el.e + 1)) * std::tan(TA / 2.0));
    const double N = el.e * std::sinh(H) - H;
    // The MATLAB copy also wrapped N0 to [0, 2*pi), but the hyperbolic mean
    // anomaly is not periodic, so it is returned unwrapped.
    el.nu = N - std::sqrt(mu / std::pow(-el.a, 3)) * dt;
  }
  return el;
}

StateRV meanElementsToCartesian(const OrbitalElements& el, double dt, double mu) {
  const double alpha = 1.0 / el.a;
  double TA = 0.0;
  if (alpha > 0) {
    const double M = el.nu + std::sqrt(mu / (el.a * el.a * el.a)) * dt;
    const double E = invertKepler(M, el.e, M);
    TA = 2.0 * std::atan(std::sqrt((1 + el.e) / (1 - el.e)) * std::tan(E / 2.0));
  } else if (alpha < 0) {
    const double N = el.nu + std::sqrt(mu / std::pow(-el.a, 3)) * dt;
    double H = std::asinh(N / el.e);
    for (int k = 0; k < 100; ++k) {
      const double f = el.e * std::sinh(H) - H - N;
      const double step = f / (el.e * std::cosh(H) - 1.0);
      H -= step;
      if (std::fabs(step) < 1e-15 * std::fmax(1.0, std::fabs(H))) break;
    }
    TA = 2.0 * std::atan(std::sqrt((el.e + 1) / (el.e - 1)) * std::tanh(H / 2.0));
  } else {
    throw std::runtime_error("Code cannot convert parabolic orbit sets");
  }
  OrbitalElements el_true = el;
  el_true.nu = TA;
  return elementsToCartesian(el_true, mu);
}

StateRV elementsToCartesian(const OrbitalElements& el, double mu) {
  const double theta = el.argp + el.nu;
  const double p = el.a * (1.0 - el.e * el.e);
  const double r_mag = p / (1.0 + el.e * std::cos(el.nu));
  const double h_mag = std::sqrt(mu * p);
  const double cO = std::cos(el.raan), sO = std::sin(el.raan);
  const double ct = std::cos(theta), st = std::sin(theta);
  const double ci = std::cos(el.i), si = std::sin(el.i);
  const double cw = std::cos(el.argp), sw = std::sin(el.argp);
  StateRV s;
  s.r = r_mag * Vec3{cO * ct - sO * st * ci, sO * ct + cO * st * ci, st * si};
  s.v = (-mu / h_mag) * Vec3{cO * (st + el.e * sw) + sO * (ct + el.e * cw) * ci,
                             sO * (st + el.e * sw) - cO * (ct + el.e * cw) * ci,
                             -(ct + el.e * cw) * si};
  return s;
}

double julianDate(int Y, int M, int D, int hh, int mm, double ss) {
  // Fliegel & Van Flandern integer algorithm for the JDN, then add day fraction.
  const long a = (14 - M) / 12;
  const long y = Y + 4800 - a;
  const long m = M + 12 * a - 3;
  const long jdn = D + (153 * m + 2) / 5 + 365 * y + y / 4 - y / 100 + y / 400 - 32045;
  return static_cast<double>(jdn) - 0.5 + (hh + (mm + ss / 60.0) / 60.0) / 24.0;
}

double sphereOfInfluence(double a, double mu_body, double mu_primary) {
  return a * std::pow(mu_body / mu_primary, 2.0 / 5.0);
}

void KeplerBody::finalize() {
  thieleInnes(a, e, I, argp, raan, A, B);
  n = std::sqrt(mu_primary / (a * a * a));
}

StateRV KeplerBody::stateRelPrimary(double epoch_jd, double seconds) const {
  const double dt = (epoch_jd - t_p_jd) * 86400.0 + seconds;
  const double M = meanAnomaly(n, dt);
  const double E = invertKepler(M, e, M);
  return {keplerPosition(A, B, E, e), keplerVelocity(A, B, E, e, n)};
}

}  // namespace sim6dof
