#include "sim6dof/simulation.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <stdexcept>

#include "sim6dof/attitude.hpp"
#include "sim6dof/pwpf.hpp"

namespace sim6dof {

Simulation::Simulation(SimConfig cfg) : cfg_(std::move(cfg)) {
  if (cfg_.pwm_steps <= 0 || cfg_.control_dt <= 0.0)
    throw std::runtime_error("control_dt and pwm_steps must be positive");
  epoch_jd_ = julianDate(cfg_.epoch_year, cfg_.epoch_month, cfg_.epoch_day);
  env_ = GravityEnvironment::fromConfig(cfg_, epoch_jd_);
  dyn_ = std::make_unique<Dynamics>(cfg_, env_);
  thrusters_ = loadThrusterTable(cfg_.thruster_file, cfg_.cg, cfg_.thruster_radius, cfg_.thruster_format);

  // --- initial orbit: shape from (r0, v0), spacecraft placed at nu_start ------
  const Vec3 r_chief = cfg_.r0_eci_km * 1000.0;
  const Vec3 v_chief = cfg_.v0_eci_kms * 1000.0;
  OrbitalElements el = cartesianToElements(r_chief, v_chief, cfg_.mu_earth);
  el.nu = deg2rad(cfg_.nu_start_deg);
  const StateRV rel = elementsToCartesian(el, cfg_.mu_earth);
  const StateRV earth = env_.eph.helio(kEarth, 0.0);
  const Vec3 r_sc = rel.r + earth.r;
  const Vec3 v_sc = rel.v + earth.v;

  // --- initial attitude: body frame aligned with the velocity-tracking frame,
  //     spinning with the reference angular velocity -------------------------
  const AttitudeReference ref = velocityTrackingReference(rel.r, rel.v, cfg_.mu_earth);
  const Vec3 e321 = cfg_.att_error0_321_deg * (kPi / 180.0);
  const Mat3 BR = quat2dcm(euler3212ep(e321));
  const Mat3 BN = BR * ref.N_C_R.transpose();
  const Quat q0 = dcm2quat(BN);
  const Vec3 w0 = BN * ref.w_RN_N + cfg_.rate_error0;

  for (std::size_t i = 0; i < 4; ++i) z_[i] = q0[i];
  setVec(z_, 4, w0);
  setVec(z_, 7, r_sc + cfg_.pos_error0);
  setVec(z_, 10, v_sc + cfg_.vel_error0);
  setVec(z_, 13, r_sc);
  setVec(z_, 16, v_sc);
  t_ = 0.0;
  h_guess_ = cfg_.control_dt;
}

StateRV Simulation::relSpacecraft() const {
  const StateRV e = env_.eph.helio(kEarth, t_);
  return {stateVec(z_, 7) - e.r, stateVec(z_, 10) - e.v};
}

StateRV Simulation::relDesired() const {
  const StateRV e = env_.eph.helio(kEarth, t_);
  return {stateVec(z_, 13) - e.r, stateVec(z_, 16) - e.v};
}

double Simulation::trueAnomalyDeg() const {
  const StateRV s = relSpacecraft();
  return rad2deg(cartesianToElements(s.r, s.v, cfg_.mu_earth).nu);
}

const StepRecord& Simulation::step() {
  StepRecord& rec = rec_;
  const std::size_t N = thrusters_.size();

  // ---- guidance & control --------------------------------------------------
  const StateRV sc = relSpacecraft();
  const StateRV des = relDesired();
  const AttitudeReference ref = velocityTrackingReference(des.r, des.v, cfg_.mu_earth);
  rec.att = attitudeController(stateQuat(z_), stateVec(z_, 4), ref, cfg_);
  rec.L_cmd = saturate(rec.att.L, cfg_.torque_cap);
  rec.att_err_deg = rad2deg(2.0 * std::acos(std::min(1.0, std::fabs(rec.att.q_BR[0]))));

  rec.orb = orbitController(sc.r, sc.v, des.r, des.v, cfg_.mu_earth, cfg_);
  rec.F_cmd_N = saturate(rec.orb.F, {cfg_.force_cap, cfg_.force_cap, cfg_.force_cap});
  const Mat3 BN = quat2dcm(stateQuat(z_));
  rec.F_cmd_B = BN * rec.F_cmd_N;

  // ---- thruster allocation (simplex) ---------------------------------------
  const AllocationResult alloc = allocateThrusters(thrusters_, rec.L_cmd, rec.F_cmd_B, cfg_);
  rec.alloc_x = alloc.x;
  rec.simplex_fcalls = alloc.fcalls;

  // ---- PWPF modulation: burn fraction -> on/off pulse train ----------------
  const int S = cfg_.pwm_steps;
  const double dt_pwm = cfg_.control_dt / S;
  PwpfParams pp{cfg_.pwpf_C, cfg_.pwpf_Kp, cfg_.pwpf_Km, cfg_.pwpf_Tm, cfg_.pwpf_Uon, cfg_.pwpf_Uoff};
  std::vector<std::vector<std::uint8_t>> U(N, std::vector<std::uint8_t>(static_cast<std::size_t>(S), 0));
  rec.on_ms.assign(N, 0);
  for (std::size_t k = 0; k < N; ++k) {
    // Burn duration rounded to the PWM resolution and capped at one period.
    const int samples = std::min(S, static_cast<int>(std::lround(alloc.x[k] * S)));
    if (samples <= 0) continue;
    const auto u = pwpfRun(pp, samples, dt_pwm);
    for (int j = 0; j < samples; ++j) U[k][static_cast<std::size_t>(j)] = u[static_cast<std::size_t>(j)];
  }

  // ---- propagate the period in segments of constant actuation -------------
  const State atol = [&] {
    State a{};
    for (std::size_t i = 0; i < 7; ++i) a[i] = cfg_.atol_att;
    for (std::size_t i : {7u, 13u})
      for (std::size_t j = 0; j < 3; ++j) a[i + j] = cfg_.atol_pos;
    for (std::size_t i : {10u, 16u})
      for (std::size_t j = 0; j < 3; ++j) a[i + j] = cfg_.atol_vel;
    return a;
  }();
  State rtol{};
  for (std::size_t i = 0; i < 7; ++i) rtol[i] = cfg_.rtol;

  Vec3 impulseT{}, impulseF{};
  int j = 0;
  const double t0 = t_;
  while (j < S) {
    int jend = j + 1;
    auto same = [&](int a, int b) {
      for (std::size_t k = 0; k < N; ++k)
        if (U[k][static_cast<std::size_t>(a)] != U[k][static_cast<std::size_t>(b)]) return false;
      return true;
    };
    while (jend < S && same(j, jend)) ++jend;

    Actuation act;
    for (std::size_t k = 0; k < N; ++k) {
      if (!U[k][static_cast<std::size_t>(j)]) continue;
      act.torque_body += thrusters_[k].torqueVector();
      act.force_body += thrusters_[k].forceVector();
      rec.on_ms[k] += jend - j;
      propellant_ += cfg_.mdot * dt_pwm * (jend - j);
    }
    const double ta = t0 + j * dt_pwm;
    const double tb = (jend == S) ? t0 + cfg_.control_dt : t0 + jend * dt_pwm;
    impulseT += act.torque_body * (tb - ta);
    impulseF += act.force_body * (tb - ta);
    auto f = [&](double t, const State& z) { return dyn_->derivative(t, z, act); };
    integrateDP45(f, ta, tb, z_, atol, rtol, h_guess_, &istats_);
    j = jend;
  }
  t_ = t0 + cfg_.control_dt;

  if (cfg_.log_thruster_ms && thr_ms_.is_open()) {
    for (int s = 0; s < S; ++s) {
      thr_ms_ << std::setprecision(10) << t0 + s * dt_pwm;
      for (std::size_t k = 0; k < N; ++k) thr_ms_ << ',' << int(U[k][static_cast<std::size_t>(s)]);
      thr_ms_ << '\n';
    }
  }

  rec.t = t_;
  rec.z = z_;
  rec.L_applied = impulseT / cfg_.control_dt;
  rec.F_applied = impulseF / cfg_.control_dt;
  const StateRV sc1 = relSpacecraft();
  rec.kep = cartesianToElements(sc1.r, sc1.v, cfg_.mu_earth);
  rec.propellant = propellant_;
  return rec;
}

void Simulation::openLogs() {
  std::filesystem::create_directories(cfg_.output_dir);
  tel_.open(cfg_.output_dir + "/telemetry.csv");
  thr_.open(cfg_.output_dir + "/thrusters.csv");
  if (!tel_ || !thr_) throw std::runtime_error("cannot open log files in " + cfg_.output_dir);
  tel_ << "t,q0,q1,q2,q3,w1,w2,w3,"
          "qbr0,qbr1,qbr2,qbr3,sig1,sig2,sig3,att_err_deg,dw1,dw2,dw3,"
          "Lcmd_raw1,Lcmd_raw2,Lcmd_raw3,Lcmd1,Lcmd2,Lcmd3,Lapp1,Lapp2,Lapp3,"
          "Fcmd_N1,Fcmd_N2,Fcmd_N3,Fcmd_B1,Fcmd_B2,Fcmd_B3,Fapp_B1,Fapp_B2,Fapp_B3,"
          "dr1,dr2,dr3,dv1,dv2,dv3,dr_norm,dv_norm,"
          "r_sc1,r_sc2,r_sc3,r_des1,r_des2,r_des3,"
          "a,e,inc_deg,raan_deg,argp_deg,nu_deg,propellant_kg,simplex_fcalls\n";
  thr_ << "t";
  for (std::size_t k = 0; k < thrusters_.size(); ++k) thr_ << ",on_ms_" << k + 1;
  thr_ << '\n';
  if (cfg_.log_thruster_ms) {
    thr_ms_.open(cfg_.output_dir + "/thrusters_ms.csv");
    thr_ms_ << "t";
    for (std::size_t k = 0; k < thrusters_.size(); ++k) thr_ms_ << ",u" << k + 1;
    thr_ms_ << '\n';
  }
}

void Simulation::writeLogs(const StepRecord& r) {
  auto v3 = [this](const Vec3& v) { tel_ << ',' << v.x << ',' << v.y << ',' << v.z; };
  tel_ << std::setprecision(12) << r.t;
  for (std::size_t i = 0; i < 7; ++i) tel_ << ',' << r.z[i];
  for (double c : r.att.q_BR) tel_ << ',' << c;
  v3(r.att.sigma_BR);
  tel_ << ',' << r.att_err_deg;
  v3(r.att.delta_w);
  v3(r.att.L);
  v3(r.L_cmd);
  v3(r.L_applied);
  v3(r.F_cmd_N);
  v3(r.F_cmd_B);
  v3(r.F_applied);
  v3(r.orb.delta_r);
  v3(r.orb.delta_v);
  tel_ << ',' << norm(r.orb.delta_r) << ',' << norm(r.orb.delta_v);
  const StateRV s = relSpacecraft(), d = relDesired();
  v3(s.r);
  v3(d.r);
  tel_ << ',' << r.kep.a << ',' << r.kep.e << ',' << rad2deg(r.kep.i) << ',' << rad2deg(r.kep.raan)
       << ',' << rad2deg(r.kep.argp) << ',' << rad2deg(r.kep.nu) << ',' << r.propellant << ','
       << r.simplex_fcalls << '\n';
  thr_ << std::setprecision(12) << r.t;
  for (int c : r.on_ms) thr_ << ',' << c;
  thr_ << '\n';
}

void Simulation::run(bool write_logs, bool verbose) {
  if (write_logs) openLogs();
  // Stop condition of the MATLAB loop: while round(nu_current) ~= 30.
  double stop = std::fmod(cfg_.nu_stop_deg, 360.0);
  if (stop > 180.0) stop -= 360.0;
  if (stop <= -180.0) stop += 360.0;
  double nu = cfg_.nu_start_deg;
  auto reached = [&](double n) { return std::lround(n) == std::lround(stop); };
  long iter = 0;
  while (!reached(nu) && t_ < cfg_.max_time) {
    const StepRecord& r = step();
    nu = rad2deg(r.kep.nu);
    if (write_logs) writeLogs(r);
    if (verbose && cfg_.print_every > 0 && iter % cfg_.print_every == 0) {
      std::printf(
          "t=%7.0f s  nu=%8.3f deg  att_err=%9.5f deg  |dw|=%.2e rad/s  |dr|=%9.3f m  |dv|=%.2e m/s  "
          "L_cmd=[%9.1f %9.1f %9.1f]  prop=%8.2f kg\n",
          r.t, nu, r.att_err_deg, norm(r.att.delta_w), norm(r.orb.delta_r), norm(r.orb.delta_v),
          r.L_cmd.x, r.L_cmd.y, r.L_cmd.z, r.propellant);
      std::fflush(stdout);
    }
    ++iter;
  }
  if (verbose)
    std::printf("Finished at t=%.0f s, nu=%.3f deg, propellant used %.2f kg (%ld integrator steps, %ld rejected)\n",
                t_, nu, propellant_, istats_.steps, istats_.rejected);
}

}  // namespace sim6dof
