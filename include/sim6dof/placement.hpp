// RCS thruster placement tool (thrusterplacement.m).
//
// Thrusters are arranged in rings on a cylinder of radius R around the body
// z-axis. A ring is built from a template (azimuth + firing direction for
// each thruster) at a given height; rings can then be moved, duplicated,
// their thrusters' forces edited, and custom thrusters added. The result is
// a "ring" format thruster table that the simulation loads directly.
//
// The analysis part sums the torque of every combination of k thrusters and
// keeps, for every torque direction (azimuth/elevation), the largest torque
// magnitude and the body rate it produces after a 10 ms and a 1 s burn.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "sim6dof/linalg.hpp"
#include "sim6dof/model.hpp"

namespace sim6dof {

/// One row of a ring-format thruster table.
struct PlacedThruster {
  std::string label;        ///< "ring 1", "ring 2", ... or a custom thruster id
  int number = 1;           ///< thruster number within its ring
  double azimuth_deg = 0.0; ///< position angle on the cylinder, from body +x
  double height = 0.0;      ///< height above the vehicle origin [m]
  Vec3 direction;           ///< firing direction, body frame
  double force = 0.0;       ///< [N]
};

/// One thruster of a ring template (the `config` rows of thrusterplacement.m:
/// [thrustno, angle, Xpoint, Ypoint, Zpoint]).
struct RingTemplateEntry {
  double azimuth_deg = 0.0;
  Vec3 direction;
};
using RingTemplate = std::vector<RingTemplateEntry>;

class ThrusterPlacement {
 public:
  /// makeRing: append a ring "ring N" (N = next unused number). Returns its label.
  std::string addRing(const RingTemplate& tmpl, double height, double force);
  /// moveRing: move every thruster of `label` to a new height.
  void moveRing(const std::string& label, double height);
  /// dupRing: copy ring `label` to a new height as a new ring. Returns the new label.
  std::string duplicateRing(const std::string& label, double height);
  /// editThrusterForce.
  void editForce(const std::string& label, int number, double force);
  /// makecustomThruster: a single thruster on the cylinder (number 1).
  void addCustom(const std::string& label, double azimuth_deg, double height, const Vec3& direction,
                 double force);
  /// Remove one thruster.
  void remove(const std::string& label, int number);

  const std::vector<PlacedThruster>& thrusters() const { return thrusters_; }

  /// Read / write a ring-format CSV table (see ThrusterTableFormat).
  void load(const std::string& path);
  void save(const std::string& path, const std::vector<std::string>& notes = {}) const;

  /// Positions relative to the CG, as the simulation sees them.
  std::vector<Thruster> toBody(const Vec3& com, double radius) const;

 private:
  std::vector<std::size_t> rows(const std::string& label) const;
  int nextRingNumber() const;
  std::vector<PlacedThruster> thrusters_;
};

/// Largest torque found in one torque direction.
struct TorqueDirection {
  double azimuth_deg = 0.0;    ///< [0, 360)
  double elevation_deg = 0.0;  ///< [-90, 90]
  Vec3 torque;                 ///< body frame [N m]
  double magnitude = 0.0;      ///< [N m]
  double rate_10ms_deg_s = 0;  ///< |I^-1 T| * 0.01 s  [deg/s]
  double rate_1s_deg_s = 0;    ///< |I^-1 T| * 1 s     [deg/s]
};

struct PlacementAnalysis {
  long long combinations = 0;
  std::vector<TorqueDirection> envelope;  ///< sorted by azimuth then elevation
  Vec3 max_positive;  ///< largest torque component reachable about +x, +y, +z [N m]
  Vec3 max_negative;  ///< most negative component about each axis [N m]
  double max_magnitude = 0.0;
};

/// Torque envelope over all combinations of `combo_size` thrusters firing together.
/// Throws if there are more than `max_combinations` combinations.
PlacementAnalysis analyzePlacement(const std::vector<Thruster>& thrusters, int combo_size,
                                   const Mat3& inertia, long long max_combinations = 200000000LL);

/// Number of combinations n choose k (saturating at LLONG_MAX).
long long nChooseK(int n, int k);

/// A placement "script": settings plus an ordered list of operations, read
/// from key = value lines (see config/placement_*.cfg).
///
///   radius, com, inertia_diag, default_force, combo_size, analyze,
///   output_table, output_dir                         settings
///   thruster = az dx dy dz              add a thruster to the default ring template
///   thruster.NAME = az dx dy dz         ... to the template NAME
///   ring_heights = h1, h2, ...          one default-template ring per height
///   ring = h [NAME] [force]             one ring
///   input_table = path                  start from an existing ring table
///   move = LABEL h                      e.g. "move = ring 2 9.5"
///   duplicate = LABEL h
///   edit_force = LABEL NUMBER FORCE
///   custom = ID az h dx dy dz [force]   ID without spaces
///   remove = LABEL NUMBER
///
/// Operations run in order, so later lines see the result of earlier ones.
struct PlacementScript {
  ThrusterPlacement placement;
  double radius = 4.0;
  Vec3 com{0.0, 0.0, 5.5};
  Vec3 inertia_diag{1.34e5, 7.6e4, 2.82e4};
  double default_force = 200.0;
  int combo_size = 4;
  bool analyze = true;
  std::string output_table;
  std::string output_dir = "placement_output";

  void applyLine(const std::string& line);
  void applyFile(const std::string& path);

 private:
  std::map<std::string, RingTemplate> templates_;
};

}  // namespace sim6dof
