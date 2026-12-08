// Physical model: celestial ephemeris, spacecraft and thruster geometry,
// plus every tunable parameter that the MATLAB "IC" struct held.
#pragma once

#include <string>
#include <vector>

#include "sim6dof/linalg.hpp"
#include "sim6dof/orbit.hpp"

namespace sim6dof {

/// Index of each body in Ephemeris::bodies.
enum BodyIndex { kEarth = 0, kMoon = 1, kMars = 2 };

/// Earth / Moon / Mars on fixed Keplerian orbits (Earthrfunc.m, Moonrfunc.m,
/// Marsrfunc.m and their velocity counterparts).  The Moon's elements are
/// geocentric; Earth and Mars are heliocentric (ecliptic J2000).
struct Ephemeris {
  double mu_sun = 1.32712440042e20;
  double epoch_jd = 0.0;  ///< JD at simulation time t = 0
  std::vector<KeplerBody> bodies;

  /// The default bodies used by Control_Loop_ODE45_Orbit.m.
  static Ephemeris defaultSolarSystem(double epoch_jd);

  /// Heliocentric position and velocity of body `idx` at t seconds past epoch.
  StateRV helio(int idx, double t_seconds) const;
  Vec3 helioPosition(int idx, double t_seconds) const { return helio(idx, t_seconds).r; }
};

/// One reaction-control thruster.
struct Thruster {
  int id = 0;           ///< 1-based row number in the table
  std::string label;    ///< first column of the table (ring id / thruster id)
  Vec3 position;   ///< location relative to the centre of mass, body frame [m]
  Vec3 direction;  ///< unit thrust direction, body frame
  double force = 0.0;  ///< thrust magnitude [N]

  Vec3 forceVector() const { return direction * force; }
  Vec3 torqueVector() const { return cross(position, forceVector()); }
};

/// azim2cartbody.m: azimuth on a cylinder of radius R -> (X, Y) relative to CoM.
void azimuthToBody(double azimuth_deg, const Vec3& com, double R, double& X, double& Y);

/// Thruster table layouts (all CSV with 8 columns, '#' comment lines):
///   Ring   - label, number, azimuth_deg, height_m, dir_x, dir_y, dir_z, force_N.
///            Thrusters sit on a cylinder of radius R around the body z-axis
///            (MTAS / thrusterplacement.m layout, e.g. sc_thrusterdatagood.mat).
///   Body   - id, x, y, z, dir_x, dir_y, dir_z, force_N with the position in
///            the body frame measured from the vehicle origin (T_table.csv).
///   BodyCG - same, but the position is already relative to the CG
///            (thrusterin4simplex / double_thruster4simplex.mat).
/// Auto reads a "# format: ring|body|body_cg" comment line and defaults to Ring.
enum class ThrusterTableFormat { Auto, Ring, Body, BodyCG };
ThrusterTableFormat parseThrusterTableFormat(const std::string& name);

/// Load a thruster table and return thrusters with positions relative to the
/// centre of mass, exactly as the main loop of Control_Loop_ODE45_Orbit.m
/// builds thrusterin4simplex. A leading column-title row is skipped.
std::vector<Thruster> loadThrusterTable(const std::string& path, const Vec3& com, double radius,
                                        ThrusterTableFormat format = ThrusterTableFormat::Auto);

enum class ControlMode { Slew, Translate };

/// All the parameters that lived in the MATLAB IC struct.
struct SimConfig {
  // --- spacecraft -----------------------------------------------------------
  double mass = 90000.0;                         ///< m_sc [kg]
  Vec3 inertia_diag{1.34e5, 7.6e4, 2.82e4};      ///< MOI [kg m^2]
  Vec3 cg{0.0, 0.0, 5.5};                        ///< centre of gravity [m]
  double thruster_radius = 4.0;                  ///< IC.R [m]
  std::string thruster_file = "data/sc_thrusterdatagood.csv";
  ThrusterTableFormat thruster_format = ThrusterTableFormat::Auto;
  double mdot = 200.0 / (295.0 * 9.8);           ///< per-thruster mass flow [kg/s]

  // --- actuator caps ---------------------------------------------------------
  Vec3 torque_cap{16000.0, 16000.0, 3500.0};     ///< torcapx/y/z [N m]
  double force_cap = 800.0;                      ///< fcap [N]

  // --- main engine burn (timedburn.m) ---------------------------------------
  double burn_start = 0.0;                       ///< [s]
  double burn_end = 60.0 * 30.0;                 ///< [s]
  Vec3 burn_force_body{0.0, 0.0, 0.0};           ///< [N]

  // --- attitude controller (attitude_controller_rntref.m) --------------------
  // MATLAB used K = 5000 and P = 2e6*diag(1,4,4). That rate gain is ~100x too
  // high for a 1 Hz zero-order-hold loop (P*dt/I = 15..280, needs < ~1) and
  // the loop chatters into divergence as soon as the thrusters fire. These
  // values give ~critical damping on every axis (P_i = 2*sqrt(K*I_i/4)) and a
  // pointing dead-band of ~1 deg set by the RCS minimum impulse bit.
  double K = 30000.0;
  Vec3 P_diag{63000.0, 48000.0, 29000.0};
  Vec3 L_external{0.0, 0.0, 0.0};

  // --- orbit controller (orbit_controller.m) ---------------------------------
  // K1 is the MATLAB value (natural frequency sqrt(K1) = 2.4e-3 rad/s).
  // MATLAB's K2 = 22/2.5e6 gives a damping ratio of 0.002 (an undamped
  // oscillator); K2 = 2*0.7*sqrt(K1) gives zeta = 0.7.
  double K1 = 15.0 / 2500000.0;
  double K2 = 3.4e-3;

  // --- thruster allocation (simplexrunner.m) ---------------------------------
  ControlMode mode = ControlMode::Slew;
  double trgt_pen = 1e6;
  double bnd_pen = 1.0;
  double prop_pen = 1.0;
  /// Penalty on the "other" command (force in slew mode, torque in translate
  /// mode). MATLAB had ALT_PEN = 1e3*zeros(...), i.e. 0. ~1e5 makes translate
  /// mode hold attitude while it translates.
  double alt_pen = 0.0;
  double tnum_pen = 1e5;
  int tnum_lim = 8;
  double simplex_tol_x = 1e-4;
  double simplex_tol_f = 1e-4;
  int simplex_max_fcalls_per_thruster = 100;

  // --- PWPF modulator (PWPF_Run.m) -------------------------------------------
  double pwpf_C = 1.0;
  double pwpf_Kp = 3.0;
  double pwpf_Km = 2.5;
  double pwpf_Tm = 0.28;
  double pwpf_Uon = 0.9;
  double pwpf_Uoff = 0.9 / 7.0;

  // --- environment -----------------------------------------------------------
  double mu_sun = 1.32712440042e20;
  double mu_earth = 398600.435436e9;
  double mu_moon = 4902.800066e9;
  double mu_mars = 42828.375214e9;
  bool gravity_gradient = false;   ///< MATLAB computed Tgg and then zeroed it

  // --- scenario / initial conditions ----------------------------------------
  int epoch_year = 2039, epoch_month = 7, epoch_day = 1;
  Vec3 r0_eci_km{-6809.0233, -18634.711, -1650.2238};  ///< used for the orbit shape
  Vec3 v0_eci_kms{5.13918442, 3.40251526, 0.30131465};
  double nu_start_deg = 330.0;   ///< spacecraft placed at this true anomaly
  double nu_stop_deg = 30.0;     ///< loop ends when round(nu) == this
  Vec3 att_error0_321_deg{0.0, 0.0, 0.0};  ///< initial 3-2-1 attitude offset from the reference [deg]
  Vec3 rate_error0{0.0, 0.0, 0.0};         ///< initial body-rate offset from the reference [rad/s]
  Vec3 pos_error0{0.0, 0.0, 0.0};          ///< initial spacecraft position offset from desired, inertial [m]
  Vec3 vel_error0{0.0, 0.0, 0.0};          ///< initial spacecraft velocity offset from desired, inertial [m/s]

  // --- loop / integration ----------------------------------------------------
  double control_dt = 1.0;       ///< controller period [s]
  int pwm_steps = 1000;          ///< actuation resolution per control period
  double max_time = 200000.0;    ///< safety stop [s]
  double rtol = 1e-10;           ///< attitude-state relative tolerance
  double atol_att = 1e-12;
  double atol_pos = 1e-4;        ///< [m]
  double atol_vel = 1e-7;        ///< [m/s]
  int print_every = 100;         ///< progress print interval [s]

  // --- output ----------------------------------------------------------------
  std::string output_dir = "output";
  bool log_thruster_ms = false;  ///< also dump the per-ms thruster on/off matrix

  Mat3 inertia() const { return Mat3::diag(inertia_diag); }
  Mat3 P() const { return Mat3::diag(P_diag); }
};

/// Read "key = value" lines (vectors as comma/space separated lists) and
/// override the matching SimConfig fields. Unknown keys throw.
void applyConfigFile(const std::string& path, SimConfig& cfg);
void applyConfigLine(const std::string& line, SimConfig& cfg);

}  // namespace sim6dof
