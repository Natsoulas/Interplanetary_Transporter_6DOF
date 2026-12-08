// Guidance & control laws:
//   * attitude_controller_rntref.m - Lyapunov MRP tracking law (Schaub &
//     Junkins) that points body +z along the orbital velocity and body +y along
//     the orbit normal.
//   * orbit_controller.m - Lyapunov Cartesian tracking law with Keplerian
//     feed-forward.
#pragma once

#include "sim6dof/linalg.hpp"
#include "sim6dof/model.hpp"

namespace sim6dof {

/// Velocity-tracking reference frame R expressed in N.
struct AttitudeReference {
  Mat3 N_C_R;       ///< [NR] = [theta_hat, h_hat, v_hat] as columns
  Vec3 w_RN_N;      ///< reference angular velocity, N components [rad/s]
  Vec3 wdot_RN_N;   ///< its inertial time derivative, N components [rad/s^2]
  double e = 0.0;   ///< osculating eccentricity of the desired orbit
  double nu = 0.0;  ///< osculating true anomaly [rad]
};

/// Build the reference from the desired state relative to the central body.
AttitudeReference velocityTrackingReference(const Vec3& r_rel, const Vec3& v_rel, double mu);

struct AttitudeCommand {
  Vec3 L;          ///< commanded body torque, before saturation [N m]
  Vec3 sigma_BR;   ///< MRP attitude error of B relative to R
  Quat q_BR;       ///< quaternion attitude error of B relative to R
  Vec3 delta_w;    ///< angular-velocity tracking error, body frame [rad/s]
};

/// attitude_controller_rntref.m.
AttitudeCommand attitudeController(const Quat& q_BN, const Vec3& w_BN_B,
                                   const AttitudeReference& ref, const SimConfig& cfg);

struct OrbitCommand {
  Vec3 F;        ///< commanded inertial force, before saturation [N]
  Vec3 delta_r;  ///< position tracking error [m]
  Vec3 delta_v;  ///< velocity tracking error [m/s]
  Vec3 A, B;     ///< Keplerian accelerations of actual and desired states
};

/// orbit_controller.m. Positions/velocities are relative to the central body.
OrbitCommand orbitController(const Vec3& r, const Vec3& v, const Vec3& r_des, const Vec3& v_des,
                             double mu, const SimConfig& cfg);

/// Per-axis symmetric saturation (the sign(x).*min(abs(x),cap) lines in the main loop).
Vec3 saturate(const Vec3& x, const Vec3& cap);

}  // namespace sim6dof
