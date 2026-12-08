#include "sim6dof/attitude.hpp"

#include <algorithm>
#include <cmath>

namespace sim6dof {

Mat3 quat2dcm(const Quat& qin) {
  const Quat q = normalized(qin);
  const double q0 = q[0], q1 = q[1], q2 = q[2], q3 = q[3];
  Mat3 C;
  C(0, 0) = q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3;
  C(0, 1) = 2.0 * (q1 * q2 + q0 * q3);
  C(0, 2) = 2.0 * (q1 * q3 - q0 * q2);
  C(1, 0) = 2.0 * (q1 * q2 - q0 * q3);
  C(1, 1) = q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3;
  C(1, 2) = 2.0 * (q2 * q3 + q0 * q1);
  C(2, 0) = 2.0 * (q1 * q3 + q0 * q2);
  C(2, 1) = 2.0 * (q2 * q3 - q0 * q1);
  C(2, 2) = q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3;
  return C;
}

Quat dcm2quat(const Mat3& C) {
  // Sheppard's method: pick the numerically largest component first.
  const double tr = C(0, 0) + C(1, 1) + C(2, 2);
  const double b2[4] = {0.25 * (1.0 + tr), 0.25 * (1.0 + 2.0 * C(0, 0) - tr),
                        0.25 * (1.0 + 2.0 * C(1, 1) - tr), 0.25 * (1.0 + 2.0 * C(2, 2) - tr)};
  const int i = static_cast<int>(std::max_element(b2, b2 + 4) - b2);
  Quat q{};
  switch (i) {
    case 0:
      q[0] = std::sqrt(b2[0]);
      q[1] = (C(1, 2) - C(2, 1)) / (4.0 * q[0]);
      q[2] = (C(2, 0) - C(0, 2)) / (4.0 * q[0]);
      q[3] = (C(0, 1) - C(1, 0)) / (4.0 * q[0]);
      break;
    case 1:
      q[1] = std::sqrt(b2[1]);
      q[0] = (C(1, 2) - C(2, 1)) / (4.0 * q[1]);
      q[2] = (C(0, 1) + C(1, 0)) / (4.0 * q[1]);
      q[3] = (C(2, 0) + C(0, 2)) / (4.0 * q[1]);
      break;
    case 2:
      q[2] = std::sqrt(b2[2]);
      q[0] = (C(2, 0) - C(0, 2)) / (4.0 * q[2]);
      q[1] = (C(0, 1) + C(1, 0)) / (4.0 * q[2]);
      q[3] = (C(1, 2) + C(2, 1)) / (4.0 * q[2]);
      break;
    default:
      q[3] = std::sqrt(b2[3]);
      q[0] = (C(0, 1) - C(1, 0)) / (4.0 * q[3]);
      q[1] = (C(2, 0) + C(0, 2)) / (4.0 * q[3]);
      q[2] = (C(1, 2) + C(2, 1)) / (4.0 * q[3]);
      break;
  }
  if (q[0] < 0.0)
    for (double& c : q) c = -c;
  return normalized(q);
}

Vec3 quat2mrp(const Quat& q) {
  Vec3 s{q[1] / (1.0 + q[0]), q[2] / (1.0 + q[0]), q[3] / (1.0 + q[0])};
  if (dot(s, s) > 1.0) s = Vec3{-q[1], -q[2], -q[3]} / (1.0 - q[0]);
  return s;
}

Mat3 mrp2dcm(const Vec3& s) {
  const double s2 = dot(s, s);
  const Mat3 st = Mat3::tilde(s);
  return Mat3::identity() + (st * st) * (8.0 / ((1 + s2) * (1 + s2))) -
         st * (4.0 * (1.0 - s2) / ((1 + s2) * (1 + s2)));
}

Quat euler3212ep(const Vec3& e) {
  const double c1 = std::cos(e.x / 2), s1 = std::sin(e.x / 2);
  const double c2 = std::cos(e.y / 2), s2 = std::sin(e.y / 2);
  const double c3 = std::cos(e.z / 2), s3 = std::sin(e.z / 2);
  return {c1 * c2 * c3 + s1 * s2 * s3, c1 * c2 * s3 - s1 * s2 * c3, c1 * s2 * c3 + s1 * c2 * s3,
          s1 * c2 * c3 - c1 * s2 * s3};
}

Vec3 dcm2euler321(const Mat3& C) {
  return {std::atan2(C(0, 1), C(0, 0)), -std::asin(std::clamp(C(0, 2), -1.0, 1.0)),
          std::atan2(C(1, 2), C(2, 2))};
}

Vec3 quat2eul(const Quat& qin, EulerSequence seq) {
  Quat q = normalized(qin);
  if (q[0] < 0)
    for (double& c : q) c = -c;
  const Mat3 C = quat2dcm(q);
  if (seq == EulerSequence::ZYX) return dcm2euler321(C);
  // R = C^T, i.e. R(i,j) = C(j,i). rotm2eul(R, 'ZYZ').
  auto R = [&C](int i, int j) { return C(j - 1, i - 1); };
  const double sb = std::hypot(R(1, 3), R(2, 3));
  if (sb > 1e-12) {
    return {std::atan2(R(2, 3), R(1, 3)), std::atan2(sb, R(3, 3)), std::atan2(R(3, 2), -R(3, 1))};
  }
  // Gimbal lock: only alpha +/- gamma is defined; put it all in alpha.
  if (R(3, 3) > 0) return {std::atan2(R(2, 1), R(1, 1)), 0.0, 0.0};
  return {std::atan2(-R(1, 2), R(2, 2)), kPi, 0.0};
}

Quat quatDerivative(const Quat& q, const Vec3& w) {
  return {0.5 * (-w.x * q[1] - w.y * q[2] - w.z * q[3]),
          0.5 * (w.x * q[0] + w.z * q[2] - w.y * q[3]),
          0.5 * (w.y * q[0] - w.z * q[1] + w.x * q[3]),
          0.5 * (w.z * q[0] + w.y * q[1] - w.x * q[2])};
}

}  // namespace sim6dof
