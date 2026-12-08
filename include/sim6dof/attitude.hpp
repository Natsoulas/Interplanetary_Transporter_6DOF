// Attitude kinematics and parameterisations.
//
// Convention used everywhere in this code base (Schaub & Junkins / MATLAB
// Aerospace Toolbox):
//   * Quaternions are scalar-first Euler parameters  q = [q0, q1, q2, q3].
//   * quat2dcm(q_BN) returns [BN], the DCM that maps inertial (N) frame
//     components into body (B) frame components:  v_B = [BN] v_N.
//   * The spacecraft attitude state is q_BN, propagated with
//         qdot = 0.5 * Omega(w_B) * q
//     where w_B is the body angular velocity w.r.t. N in body components.
#pragma once

#include "sim6dof/linalg.hpp"

namespace sim6dof {

/// MATLAB quat2dcm: Euler parameters -> [BN].
Mat3 quat2dcm(const Quat& q);

/// MATLAB dcm2quat (Sheppard's method). Returns q with q0 >= 0.
Quat dcm2quat(const Mat3& C);

/// quat2mrp.m: Euler parameters -> modified Rodrigues parameters, switching
/// to the shadow set whenever |sigma| > 1.
Vec3 quat2mrp(const Quat& q);

/// MRP -> DCM [BN] (used for tests / diagnostics).
Mat3 mrp2dcm(const Vec3& s);

/// Euler3212EP.m: (yaw, pitch, roll) 3-2-1 Euler angles [rad] -> quaternion.
Quat euler3212ep(const Vec3& e321);

/// 3-2-1 Euler angles [yaw, pitch, roll] in rad from a DCM [BN].
Vec3 dcm2euler321(const Mat3& C);

/// quat2eul.m (Robotics System Toolbox convention): Euler angles [rad] of
/// the rotation matrix R = quat2rotm(q) = quat2dcm(q)^T, so that
///   ZYX: R = Rz(e.x) * Ry(e.y) * Rx(e.z)   (identical to dcm2euler321(quat2dcm(q)))
///   ZYZ: R = Rz(e.x) * Ry(e.y) * Rz(e.z)   with e.y in [0, pi]
enum class EulerSequence { ZYX, ZYZ };
Vec3 quat2eul(const Quat& q, EulerSequence seq = EulerSequence::ZYX);

/// Quaternion kinematic differential equation (orbit_attitude_numint_*.m).
Quat quatDerivative(const Quat& q, const Vec3& w);

}  // namespace sim6dof
