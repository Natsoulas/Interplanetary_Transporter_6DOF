// Coupled orbit/attitude equations of motion (orbit_attitude_numint_VEL_FIRE.m)
// and a Dormand-Prince RK5(4) integrator (the algorithm behind ode45).
//
// State vector z (19):
//   z[0..3]   q_BN   scalar-first quaternion, quat2dcm(q_BN) = [BN]
//   z[4..6]   w_BN   body angular velocity, body frame [rad/s]
//   z[7..9]   r      spacecraft heliocentric position (ecliptic J2000) [m]
//   z[10..12] v      spacecraft heliocentric velocity [m/s]
//   z[13..15] r_des  desired ("reference deputy") heliocentric position [m]
//   z[16..18] v_des  desired heliocentric velocity [m/s]
#pragma once

#include <array>
#include <functional>

#include "sim6dof/linalg.hpp"
#include "sim6dof/model.hpp"

namespace sim6dof {

constexpr std::size_t kStateSize = 19;
using State = std::array<double, kStateSize>;

inline Quat stateQuat(const State& z) { return {z[0], z[1], z[2], z[3]}; }
inline Vec3 stateVec(const State& z, std::size_t i) { return {z[i], z[i + 1], z[i + 2]}; }
inline void setVec(State& z, std::size_t i, const Vec3& v) {
  z[i] = v.x;
  z[i + 1] = v.y;
  z[i + 2] = v.z;
}

struct GravityEnvironment {
  Ephemeris eph;
  double r_soi_earth = 0, r_soi_moon = 0, r_soi_mars = 0;

  /// Builds Earth/Moon/Mars from SimConfig gravitational parameters.
  static GravityEnvironment fromConfig(const SimConfig& cfg, double epoch_jd);
};

/// Thruster/engine actuation held constant over an integration segment.
struct Actuation {
  Vec3 torque_body;  ///< [N m]
  Vec3 force_body;   ///< [N]
};

class Dynamics {
 public:
  Dynamics(const SimConfig& cfg, const GravityEnvironment& env);

  /// dz/dt at absolute simulation time t (seconds past epoch).
  State derivative(double t, const State& z, const Actuation& act) const;

  /// Main-engine burn force in the body frame at time t (timedburn.m).
  Vec3 burnForce(double t) const;

  /// Gravity-gradient torque from the nearest body (body frame).
  Vec3 gravityGradient(double t, const State& z) const;

 private:
  const SimConfig& cfg_;
  const GravityEnvironment& env_;
  Mat3 I_, Iinv_;
};

struct IntegratorStats {
  long steps = 0;
  long rejected = 0;
  long fevals = 0;
};

/// Adaptive Dormand-Prince 5(4) integration of z from t0 to t1.
/// Error is controlled per component with atol[i] + rtol[i] * |z_i|.
/// When normalize_quaternion is set, z[0..3] is renormalised after every
/// accepted step (the 6-DOF state layout above).
void integrateDP45(const std::function<State(double, const State&)>& f, double t0, double t1,
                   State& z, const State& atol, const State& rtol, double& h_guess,
                   IntegratorStats* stats = nullptr, bool normalize_quaternion = true);

}  // namespace sim6dof
