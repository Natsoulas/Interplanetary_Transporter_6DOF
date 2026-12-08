// Closed-loop 6-DOF simulation (Control_Loop_ODE45_Orbit.m):
//
//   every control period:
//     attitude controller  -> torque command  (saturated)
//     orbit controller     -> force command   (saturated, inertial -> body)
//     simplex allocation   -> per-thruster burn fraction
//     PWPF modulation      -> per-millisecond on/off pulse trains
//     6-DOF dynamics       -> integrate one control period
#pragma once

#include <cstdint>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "sim6dof/allocation.hpp"
#include "sim6dof/control.hpp"
#include "sim6dof/dynamics.hpp"
#include "sim6dof/model.hpp"

namespace sim6dof {

/// Everything recorded for one control period.
struct StepRecord {
  double t = 0.0;                  ///< time at the *end* of the period [s]
  State z{};                       ///< state at the end of the period
  AttitudeCommand att;             ///< controller output at the start of the period
  Vec3 L_cmd;                      ///< saturated torque command [N m]
  Vec3 F_cmd_N;                    ///< saturated force command, inertial [N]
  Vec3 F_cmd_B;                    ///< same, body frame [N]
  OrbitCommand orb;                ///< orbit controller output
  Vec3 L_applied;                  ///< mean thruster torque over the period, body [N m]
  Vec3 F_applied;                  ///< mean thruster force over the period, body [N]
  std::vector<int> on_ms;          ///< per-thruster on-time [samples]
  std::vector<double> alloc_x;     ///< simplex burn fractions
  long simplex_fcalls = 0;
  OrbitalElements kep;             ///< osculating geocentric elements at the end
  double att_err_deg = 0.0;        ///< principal angle of q_BR at the start [deg]
  double propellant = 0.0;         ///< cumulative propellant used [kg]
};

class Simulation {
 public:
  explicit Simulation(SimConfig cfg);

  /// Advance one control period. Returns the record of that period.
  const StepRecord& step();

  /// Run until round(nu) == nu_stop_deg or max_time; writes CSV logs to
  /// cfg.output_dir when write_logs is true.
  void run(bool write_logs = true, bool verbose = true);

  double time() const { return t_; }
  const State& state() const { return z_; }
  const SimConfig& config() const { return cfg_; }
  const std::vector<Thruster>& thrusters() const { return thrusters_; }
  const GravityEnvironment& environment() const { return env_; }
  double propellantUsed() const { return propellant_; }
  double epochJD() const { return epoch_jd_; }
  const IntegratorStats& integratorStats() const { return istats_; }

  /// Geocentric true anomaly of the spacecraft [deg, (-180, 180]].
  double trueAnomalyDeg() const;
  /// Spacecraft and desired states relative to the Earth.
  StateRV relSpacecraft() const;
  StateRV relDesired() const;

 private:
  void openLogs();
  void writeLogs(const StepRecord& rec);

  SimConfig cfg_;
  double epoch_jd_ = 0.0;
  GravityEnvironment env_;
  std::unique_ptr<Dynamics> dyn_;
  std::vector<Thruster> thrusters_;
  State z_{};
  double t_ = 0.0;
  double h_guess_ = 0.0;
  double propellant_ = 0.0;
  IntegratorStats istats_;
  StepRecord rec_;

  std::ofstream tel_, thr_, thr_ms_;
};

}  // namespace sim6dof
