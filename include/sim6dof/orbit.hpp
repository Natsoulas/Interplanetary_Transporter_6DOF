// Two-body orbit math: Thiele-Innes ephemerides (ABfunc/Mfunc/invertKepler/
// rfunc/vfunc), Cartesian <-> classical orbital element conversions
// (coord_set_convert.m, keplerian2ijk / ijk2keplerian) and Julian dates.
#pragma once

#include <array>
#include <string>

#include "sim6dof/linalg.hpp"

namespace sim6dof {

/// Classical orbital elements. Angles in radians unless stated otherwise.
struct OrbitalElements {
  double a = 0.0;     ///< semi-major axis [m] (negative for hyperbolae)
  double e = 0.0;     ///< eccentricity
  double i = 0.0;     ///< inclination
  double raan = 0.0;  ///< right ascension of ascending node
  double argp = 0.0;  ///< argument of periapsis
  double nu = 0.0;    ///< true anomaly (coord_set_convert range: (-pi, pi])
};

struct StateRV {
  Vec3 r;
  Vec3 v;
};

/// ABfunc.m: Thiele-Innes vectors A and B (scaled by a and a*sqrt(1-e^2)).
void thieleInnes(double a, double e, double I, double argp, double raan, Vec3& A, Vec3& B);

/// Mfunc.m: mean anomaly mod 2*pi. n and (t - t_p) in consistent units.
double meanAnomaly(double n, double dt);

/// invertKepler.m: Newton-Raphson solution of M = E - e sin(E).
double invertKepler(double M, double e, double E0, int* iterations = nullptr);

/// rfunc.m / vfunc.m (n in rad/s gives v in m/s).
Vec3 keplerPosition(const Vec3& A, const Vec3& B, double E, double e);
Vec3 keplerVelocity(const Vec3& A, const Vec3& B, double E, double e, double n);

/// coord_set_convert(..., 'cart', ...): Cartesian state -> elements.
OrbitalElements cartesianToElements(const Vec3& r, const Vec3& v, double mu);

/// The second copy of coord_set_convert.m ("coord_set_convert (1).m"):
/// Cartesian -> elements whose 6th element (returned in `nu`) is the mean
/// anomaly M0 at a time dt seconds *before* the state, wrapped to [0, 2*pi)
/// (hyperbolic: N0, not wrapped). Inverse of meanElementsToCartesian(el, dt, mu).
OrbitalElements cartesianToMeanElements(const Vec3& r, const Vec3& v, double mu, double dt);

/// coord_set_convert(..., 'orb el', ...) with element 6 = mean anomaly M0
/// (or hyperbolic N0) at epoch, propagated by dt seconds.
StateRV meanElementsToCartesian(const OrbitalElements& el_with_M0, double dt, double mu);

/// keplerian2ijk equivalent (elements with true anomaly) -> r, v.
StateRV elementsToCartesian(const OrbitalElements& el, double mu);

/// MATLAB juliandate(datetime(Y, M, D, h, m, s)) for Gregorian dates.
double julianDate(int year, int month, int day, int hour = 0, int minute = 0, double second = 0.0);

/// Laplace sphere-of-influence radius r_soi = a * (mu_body / mu_primary)^(2/5).
double sphereOfInfluence(double a, double mu_body, double mu_primary);

/// One body on a fixed Keplerian orbit about a primary (Earthrfunc.m etc.).
/// Elements are referred to the heliocentric ecliptic J2000 frame.
struct KeplerBody {
  std::string name;
  double a = 0.0;         ///< [m]
  double e = 0.0;
  double I = 0.0;         ///< [rad]
  double argp = 0.0;      ///< [rad]
  double raan = 0.0;      ///< [rad]
  double t_p_jd = 0.0;    ///< time of periapsis passage [JD]
  double mu_primary = 0;  ///< gravitational parameter of the body it orbits [m^3/s^2]
  double mu = 0.0;        ///< gravitational parameter of the body itself [m^3/s^2]
  int primary = -1;       ///< index of the primary body in the ephemeris, -1 = Sun

  // Pre-computed quantities.
  Vec3 A, B;
  double n = 0.0;  ///< mean motion [rad/s]

  void finalize();
  /// Position/velocity relative to its primary at
  /// t = epoch_jd + seconds/86400.  The split keeps full precision.
  StateRV stateRelPrimary(double epoch_jd, double seconds) const;
};

}  // namespace sim6dof
