// Self-contained unit / integration tests (no external framework).
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "sim6dof/allocation.hpp"
#include "sim6dof/attitude.hpp"
#include "sim6dof/control.hpp"
#include "sim6dof/dynamics.hpp"
#include "sim6dof/orbit.hpp"
#include "sim6dof/pwpf.hpp"
#include "sim6dof/simulation.hpp"

using namespace sim6dof;

static int g_failures = 0;
static int g_checks = 0;

#define CHECK(cond)                                                              \
  do {                                                                           \
    ++g_checks;                                                                  \
    if (!(cond)) {                                                               \
      ++g_failures;                                                              \
      std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);              \
    }                                                                            \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                    \
  do {                                                                           \
    ++g_checks;                                                                  \
    const double _a = (a), _b = (b);                                             \
    if (!(std::fabs(_a - _b) <= (tol))) {                                        \
      ++g_failures;                                                              \
      std::printf("  FAIL %s:%d: %s = %.15g, %s = %.15g (tol %g)\n", __FILE__,   \
                  __LINE__, #a, _a, #b, _b, static_cast<double>(tol));           \
    }                                                                            \
  } while (0)

static double matDiff(const Mat3& a, const Mat3& b) {
  double m = 0.0;
  for (int i = 0; i < 9; ++i) m = std::max(m, std::fabs(a.m[i] - b.m[i]));
  return m;
}

static Quat randomQuat(std::mt19937& g) {
  std::normal_distribution<double> n(0.0, 1.0);
  return normalized(Quat{n(g), n(g), n(g), n(g)});
}

static SimConfig testConfig() {
  SimConfig c;
  c.thruster_file = std::string(SIM6DOF_SOURCE_DIR) + "/data/sc_thrusterdatagood.csv";
  return c;
}

// ---------------------------------------------------------------------------
static void testAttitudeParameterisations() {
  std::mt19937 g(42);
  for (int k = 0; k < 200; ++k) {
    Quat q = randomQuat(g);
    if (q[0] < 0)
      for (double& c : q) c = -c;
    const Mat3 C = quat2dcm(q);
    CHECK(matDiff(C * C.transpose(), Mat3::identity()) < 1e-13);
    CHECK_NEAR(det(C), 1.0, 1e-13);
    const Quat q2 = dcm2quat(C);
    for (int i = 0; i < 4; ++i) CHECK_NEAR(q2[i], q[i], 1e-12);
    const Vec3 s = quat2mrp(q);
    CHECK(dot(s, s) <= 1.0 + 1e-12);
    CHECK(matDiff(mrp2dcm(s), C) < 1e-12);
  }
  // MATLAB quat2dcm reference value: q = [cos(15deg), 0, 0, sin(15deg)] is a
  // +30 deg rotation about z, [BN] = [c s 0; -s c 0; 0 0 1].
  const double a = deg2rad(30.0);
  const Mat3 C = quat2dcm({std::cos(a / 2), 0, 0, std::sin(a / 2)});
  CHECK_NEAR(C(0, 0), std::cos(a), 1e-15);
  CHECK_NEAR(C(0, 1), std::sin(a), 1e-15);
  CHECK_NEAR(C(1, 0), -std::sin(a), 1e-15);
  // Euler 3-2-1 round trip.
  const Vec3 e{0.3, -0.4, 1.1};
  const Vec3 e2 = dcm2euler321(quat2dcm(euler3212ep(e)));
  CHECK_NEAR(e2.x, e.x, 1e-13);
  CHECK_NEAR(e2.y, e.y, 1e-13);
  CHECK_NEAR(e2.z, e.z, 1e-13);
}

static void testQuaternionKinematics() {
  // Constant body rate: [BN](t) = exp(-tilde(w) t) [BN](0).
  std::mt19937 g(7);
  const Quat q0 = randomQuat(g);
  const Vec3 w{0.02, -0.05, 0.11};
  State z{};
  for (int i = 0; i < 4; ++i) z[i] = q0[i];
  auto f = [&](double, const State& s) {
    State d{};
    const Quat qd = quatDerivative({s[0], s[1], s[2], s[3]}, w);
    for (int i = 0; i < 4; ++i) d[i] = qd[i];
    return d;
  };
  State atol{}, rtol{};
  atol.fill(1e-14);
  rtol.fill(1e-12);
  double h = 1.0;
  const double T = 37.0;
  integrateDP45(f, 0.0, T, z, atol, rtol, h);
  const double th = norm(w) * T;
  const Mat3 et = Mat3::tilde(w / norm(w));
  const Mat3 R = Mat3::identity() - et * std::sin(th) + (et * et) * (1 - std::cos(th));
  CHECK(matDiff(quat2dcm({z[0], z[1], z[2], z[3]}), R * quat2dcm(q0)) < 1e-9);
}

static void testKeplerAndElements() {
  for (double e : {0.0, 0.1, 0.5, 0.9, 0.99})
    for (double M = 0.05; M < kTwoPi; M += 0.37) {
      const double E = invertKepler(M, e, M);
      CHECK_NEAR(E - e * std::sin(E), M, 1e-12);
    }
  const double mu = 398600.435436e9;
  std::mt19937 g(3);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int k = 0; k < 100; ++k) {
    OrbitalElements el;
    el.a = 7e6 + 4e7 * u(g);
    el.e = 0.9 * u(g) + 0.01;
    el.i = 0.05 + 3.0 * u(g);
    el.raan = kTwoPi * u(g);
    el.argp = kTwoPi * u(g);
    el.nu = -kPi + kTwoPi * u(g);
    const StateRV s = elementsToCartesian(el, mu);
    const OrbitalElements b = cartesianToElements(s.r, s.v, mu);
    CHECK_NEAR(b.a / el.a, 1.0, 1e-10);
    CHECK_NEAR(b.e, el.e, 1e-10);
    CHECK_NEAR(b.i, el.i, 1e-10);
    CHECK_NEAR(std::remainder(b.raan - el.raan, kTwoPi), 0.0, 1e-9);
    CHECK_NEAR(std::remainder(b.argp - el.argp, kTwoPi), 0.0, 1e-8);
    CHECK_NEAR(std::remainder(b.nu - el.nu, kTwoPi), 0.0, 1e-8);
    // Energy / angular momentum consistency.
    CHECK_NEAR(norm(cross(s.r, s.v)), std::sqrt(mu * el.a * (1 - el.e * el.e)), 1e-6 * norm(cross(s.r, s.v)));
  }
  // Mean-element conversion: M0 = 0 at dt = 0 is periapsis.
  OrbitalElements m{2e7, 0.3, 0.4, 1.0, 2.0, 0.0};
  const StateRV p = meanElementsToCartesian(m, 0.0, mu);
  CHECK_NEAR(norm(p.r), 2e7 * 0.7, 1e-3);
  // Hyperbolic round trip.
  OrbitalElements h{-3e7, 1.4, 0.3, 0.2, 0.1, 0.5};
  const StateRV hs = elementsToCartesian(h, mu);
  const OrbitalElements hb = cartesianToElements(hs.r, hs.v, mu);
  CHECK_NEAR(hb.a / h.a, 1.0, 1e-10);
  CHECK_NEAR(hb.e, 1.4, 1e-10);
}

static void testJulianDateAndEphemeris() {
  CHECK_NEAR(julianDate(2000, 1, 1, 12), 2451545.0, 1e-9);
  CHECK_NEAR(julianDate(2024, 1, 1), 2460310.5, 1e-9);
  CHECK_NEAR(julianDate(2039, 7, 1), 2465970.5, 1e-9);

  SimConfig cfg = testConfig();
  const GravityEnvironment env = GravityEnvironment::fromConfig(cfg, julianDate(2039, 7, 1));
  for (double t : {0.0, 3600.0, 86400.0 * 40}) {
    const double au = 1.495978707e11;
    CHECK(std::fabs(norm(env.eph.helioPosition(kEarth, t)) / au - 1.0) < 0.02);
    const Vec3 moon_rel = env.eph.helioPosition(kMoon, t) - env.eph.helioPosition(kEarth, t);
    CHECK(norm(moon_rel) > 3.5e8 && norm(moon_rel) < 4.1e8);
    // Velocities agree with finite differences of positions (Earth, Moon, Mars).
    for (int b : {kEarth, kMoon, kMars}) {
      const double dt = 10.0;
      const Vec3 fd = (env.eph.helioPosition(b, t + dt) - env.eph.helioPosition(b, t - dt)) / (2 * dt);
      const Vec3 v = env.eph.helio(b, t).v;
      CHECK(norm(fd - v) < 1e-4 * norm(v));
    }
  }
  CHECK(env.r_soi_earth > 9e8 && env.r_soi_earth < 9.5e8);
  CHECK(env.r_soi_moon > 6.0e7 && env.r_soi_moon < 7.0e7);
}

static void testReferenceFrame() {
  // w_RN and wdot_RN must match finite differences of the reference frame
  // along a Keplerian orbit (checks the corrected wdot expression).
  const double mu = 398600.435436e9;
  OrbitalElements el{1.9e8, 0.85, 0.5, 0.3, 1.2, 0.0};
  for (double nu_deg : {-40.0, -10.0, 0.0, 15.0, 33.0, 120.0}) {
    el.nu = deg2rad(nu_deg);
    const StateRV s0 = elementsToCartesian(el, mu);
    const double dt = 0.5;
    auto at = [&](double t) {
      State z{};
      setVec(z, 7, s0.r);
      setVec(z, 10, s0.v);
      auto f = [&](double, const State& y) {
        State d{};
        const Vec3 r = stateVec(y, 7);
        setVec(d, 7, stateVec(y, 10));
        setVec(d, 10, (-mu / std::pow(norm(r), 3)) * r);
        return d;
      };
      State atol{}, rtol{};
      atol.fill(1e-9);
      rtol.fill(1e-13);
      double h = 0.1;
      if (t != 0.0) integrateDP45(f, 0.0, t, z, atol, rtol, h);
      return velocityTrackingReference(stateVec(z, 7), stateVec(z, 10), mu);
    };
    // Integrate backwards by integrating the time-reversed velocity.
    auto atBack = [&](double t) {
      State z{};
      setVec(z, 7, s0.r);
      setVec(z, 10, -1.0 * s0.v);
      auto f = [&](double, const State& y) {
        State d{};
        const Vec3 r = stateVec(y, 7);
        setVec(d, 7, stateVec(y, 10));
        setVec(d, 10, (-mu / std::pow(norm(r), 3)) * r);
        return d;
      };
      State atol{}, rtol{};
      atol.fill(1e-9);
      rtol.fill(1e-13);
      double h = 0.1;
      integrateDP45(f, 0.0, t, z, atol, rtol, h);
      return velocityTrackingReference(stateVec(z, 7), -1.0 * stateVec(z, 10), mu);
    };
    const AttitudeReference r0 = at(0.0), rp = at(dt), rm = atBack(dt);
    // d[NR]/dt = tilde(w_RN_N) [NR]
    const Mat3 dNR = (rp.N_C_R - rm.N_C_R) * (1.0 / (2 * dt));
    const Mat3 W = dNR * r0.N_C_R.transpose();
    const Vec3 w_fd{W(2, 1), W(0, 2), W(1, 0)};
    const double wn = norm(r0.w_RN_N);
    CHECK(norm(w_fd - r0.w_RN_N) < 1e-5 * wn);
    const Vec3 wdot_fd = (rp.w_RN_N - rm.w_RN_N) / (2 * dt);
    CHECK(norm(wdot_fd - r0.wdot_RN_N) < 1e-4 * norm(r0.wdot_RN_N) + 1e-15);
  }
}

static void testAttitudeControllerClosedLoop() {
  // Continuous-time Lyapunov MRP tracking law with ideal torques converges
  // from a large error (checks frame/sign conventions of the controller).
  SimConfig cfg = testConfig();
  cfg.P_diag = {2e4, 2e4, 2e4};
  cfg.K = 2e3;
  const double mu = 398600.435436e9;
  OrbitalElements el{1.9e8, 0.85, 0.5, 0.3, 1.2, deg2rad(-20.0)};
  const StateRV s0 = elementsToCartesian(el, mu);
  const Mat3 I = cfg.inertia();
  const Mat3 Iinv = inverse(I);
  // State: q(4), w(3), r(3), v(3)
  State z{};
  const AttitudeReference ref0 = velocityTrackingReference(s0.r, s0.v, mu);
  const Quat qerr = euler3212ep({deg2rad(40.0), deg2rad(-25.0), deg2rad(60.0)});
  const Quat q0 = dcm2quat(quat2dcm(qerr) * ref0.N_C_R.transpose());
  for (int i = 0; i < 4; ++i) z[i] = q0[i];
  setVec(z, 4, {0.01, -0.02, 0.005});
  setVec(z, 7, s0.r);
  setVec(z, 10, s0.v);
  auto f = [&](double, const State& y) {
    State d{};
    const Quat q = normalized(stateQuat(y));
    const Vec3 w = stateVec(y, 4), r = stateVec(y, 7), v = stateVec(y, 10);
    const AttitudeReference ref = velocityTrackingReference(r, v, mu);
    const AttitudeCommand c = attitudeController(q, w, ref, cfg);
    const Quat qd = quatDerivative(q, w);
    for (int i = 0; i < 4; ++i) d[i] = qd[i];
    setVec(d, 4, Iinv * (c.L - cross(w, I * w)));
    setVec(d, 7, v);
    setVec(d, 10, (-mu / std::pow(norm(r), 3)) * r);
    return d;
  };
  State atol{}, rtol{};
  atol.fill(1e-10);
  for (int i = 7; i < 13; ++i) atol[i] = 1e-4;
  rtol.fill(1e-10);
  double h = 1.0;
  integrateDP45(f, 0.0, 600.0, z, atol, rtol, h);
  const AttitudeReference ref = velocityTrackingReference(stateVec(z, 7), stateVec(z, 10), mu);
  const AttitudeCommand c = attitudeController(stateQuat(z), stateVec(z, 4), ref, cfg);
  CHECK(norm(c.sigma_BR) < 1e-6);
  CHECK(norm(c.delta_w) < 1e-8);
  // At zero error the law reduces to the feed-forward terms.
  CHECK(norm(c.L - (I * (quat2dcm(stateQuat(z)) * ref.wdot_RN_N) + cross(stateVec(z, 4), I * stateVec(z, 4)))) <
        1e-3);
}

static void testOrbitControllerClosedLoop() {
  SimConfig cfg = testConfig();
  const double mu = cfg.mu_earth;
  OrbitalElements el{1.9e8, 0.85, 0.5, 0.3, 1.2, deg2rad(-30.0)};
  const StateRV d0 = elementsToCartesian(el, mu);
  State z{};  // r(0..2) v(3..5) rd(6..8) vd(9..11) packed into 19-state
  setVec(z, 0, d0.r + Vec3{120.0, -80.0, 40.0});
  setVec(z, 3, d0.v + Vec3{0.05, 0.02, -0.03});
  setVec(z, 6, d0.r);
  setVec(z, 9, d0.v);
  const OrbitCommand c0 = orbitController(stateVec(z, 0), stateVec(z, 3), d0.r, d0.v, mu, cfg);
  auto f = [&](double, const State& y) {
    State dz{};
    const Vec3 r = stateVec(y, 0), v = stateVec(y, 3), rd = stateVec(y, 6), vd = stateVec(y, 9);
    const OrbitCommand c = orbitController(r, v, rd, vd, mu, cfg);
    setVec(dz, 0, v);
    setVec(dz, 3, (-mu / std::pow(norm(r), 3)) * r + c.F / cfg.mass);
    setVec(dz, 6, vd);
    setVec(dz, 9, (-mu / std::pow(norm(rd), 3)) * rd);
    return dz;
  };
  State atol{}, rtol{};
  for (std::size_t i = 0; i < 12; ++i) atol[i] = (i % 6 < 3) ? 1e-4 : 1e-7;
  double h = 1.0;
  integrateDP45(f, 0.0, 6000.0, z, atol, rtol, h, nullptr, false);
  const OrbitCommand c1 = orbitController(stateVec(z, 0), stateVec(z, 3), stateVec(z, 6), stateVec(z, 9), mu, cfg);
  std::printf("    |dr| %.3f m -> %.3f m, |dv| %.4f -> %.6f m/s after 6000 s\n", norm(c0.delta_r),
              norm(c1.delta_r), norm(c0.delta_v), norm(c1.delta_v));
  CHECK(norm(c1.delta_r) < 0.05 * norm(c0.delta_r));
  // Zero error -> zero force.
  const OrbitCommand cz = orbitController(d0.r, d0.v, d0.r, d0.v, mu, cfg);
  CHECK(norm(cz.F) == 0.0);
}

static void testAllocation() {
  SimConfig cfg = testConfig();
  const auto th = loadThrusterTable(cfg.thruster_file, cfg.cg, cfg.thruster_radius);
  CHECK(th.size() == 24);
  CHECK_NEAR(th[0].position.x, 4.0 * std::cos(deg2rad(45.0)), 1e-12);
  CHECK_NEAR(th[0].position.z, 0.5 - 5.5, 1e-12);
  CHECK_NEAR(th[12].position.z, 18.2 - 5.5, 1e-12);

  const AllocationResult zero = allocateThrusters(th, {}, {}, cfg);
  for (double x : zero.x) CHECK(x == 0.0);

  const Vec3 cmds[] = {{1500.0, 0.0, 0.0}, {0.0, -2000.0, 0.0}, {0.0, 0.0, 600.0}, {900.0, -700.0, 300.0}};
  for (const Vec3& L : cmds) {
    const AllocationResult r = allocateThrusters(th, L, {}, cfg);
    for (double x : r.x) CHECK(x >= 0.0 && x <= 1.0);
    CHECK(norm(r.torque - L) < 0.02 * norm(L));
    CHECK(dot(r.torque, L) > 0.0);
    std::printf("    L_ref=[%7.1f %7.1f %7.1f] -> L=[%8.2f %8.2f %8.2f]  fcalls=%ld\n", L.x, L.y, L.z,
                r.torque.x, r.torque.y, r.torque.z, r.fcalls);
  }
  // Translate mode tracks a force command.
  cfg.mode = ControlMode::Translate;
  const Vec3 F{150.0, -100.0, 250.0};
  const AllocationResult rf = allocateThrusters(th, {}, F, cfg);
  CHECK(norm(rf.force - F) < 0.02 * norm(F));

  // Simps on a plain quadratic.
  SimpsCost quad = [](const std::vector<double>&, const std::vector<double>& x0, const std::vector<double>&) {
    return (x0[0] - 0.3) * (x0[0] - 0.3) + 2 * (x0[1] - 0.7) * (x0[1] - 0.7) + (x0[2] - 0.1) * (x0[2] - 0.1);
  };
  SimpsOptions o;
  o.tol_x = 1e-8;
  o.tol_f = 1e-12;
  o.max_fcalls = 5000;
  const SimpsResult sr = simps(quad, {0.5, 0.5, 0.5}, {0, 1, 2}, {0, 0, 0}, {1, 1, 1}, o);
  CHECK_NEAR(sr.x[0], 0.3, 1e-4);
  CHECK_NEAR(sr.x[1], 0.7, 1e-4);
  CHECK_NEAR(sr.x[2], 0.1, 1e-4);
}

static void testPwpf() {
  PwpfParams p;
  const auto u = pwpfRun(p, 1000, 0.001);
  int first_on = -1;
  for (int k = 0; k < 1000; ++k)
    if (u[static_cast<std::size_t>(k)]) {
      first_on = k;
      break;
    }
  // f(t) = Km*Kp*C*(1-exp(-t/Tm)) reaches U_on after ~35.8 ms.
  const double t_on = -p.T_m * std::log(1.0 - p.U_on / (p.K_m * p.K_p * p.C));
  CHECK(first_on >= 0);
  CHECK(std::fabs(first_on * 0.001 - t_on) <= 0.0015);
  CHECK(u.back() == 1);  // with C=1 the filter settles above U_on: stays on
  CHECK(pwpfRun(p, 0, 0.001).empty());
  double dc, fo;
  p.C = 0.5;
  pwpfStatic(p, dc, fo);
  CHECK(dc > 0.0 && dc < 1.0 && fo > 0.0);
}

static void testConfigParsing() {
  SimConfig c;
  applyConfigLine("K = 1234   # comment", c);
  applyConfigLine("P_diag = [1, 2, 3]", c);
  applyConfigLine("mode = translate", c);
  applyConfigLine("gravity_gradient = true", c);
  CHECK(c.K == 1234);
  CHECK(c.P_diag.y == 2 && c.P_diag.z == 3);
  CHECK(c.mode == ControlMode::Translate);
  CHECK(c.gravity_gradient);
  bool threw = false;
  try {
    applyConfigLine("no_such_key = 1", c);
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
}

struct RunSummary {
  double max_err = 0.0, max_err_late = 0.0, max_dr = 0.0, max_dr_late = 0.0, final_nu = 0.0, t = 0.0;
};

static RunSummary runScenario(SimConfig cfg, double late_after, double t_max = 1e9) {
  cfg.max_time = t_max;
  Simulation sim(cfg);
  RunSummary s;
  double nu = cfg.nu_start_deg;
  while (std::lround(nu) != std::lround(cfg.nu_stop_deg) && sim.time() < cfg.max_time) {
    const StepRecord& r = sim.step();
    nu = rad2deg(r.kep.nu);
    s.max_err = std::max(s.max_err, r.att_err_deg);
    s.max_dr = std::max(s.max_dr, norm(r.orb.delta_r));
    if (r.t > late_after) {
      s.max_err_late = std::max(s.max_err_late, r.att_err_deg);
      s.max_dr_late = std::max(s.max_dr_late, norm(r.orb.delta_r));
    }
  }
  s.final_nu = nu;
  s.t = sim.time();
  return s;
}

static void testFullScenarios() {
  // Default scenario (Control_Loop_ODE45_Orbit.m): perigee pass from
  // nu = -30 to +30 deg while tracking the velocity direction.
  {
    const RunSummary s = runScenario(testConfig(), 0.0);
    std::printf("    default perigee pass: %.0f s, max att err %.3f deg, max |dr| %.3f m, end nu %.2f\n", s.t,
                s.max_err, s.max_dr, s.final_nu);
    CHECK(std::lround(s.final_nu) == 30);
    CHECK(s.max_err < 2.0);
    CHECK(s.max_dr < 5.0);
  }
  // Large initial attitude and rate error: the slew converges into the dead-band.
  {
    SimConfig c = testConfig();
    c.att_error0_321_deg = {40.0, -25.0, 60.0};
    c.rate_error0 = {0.01, -0.02, 0.005};
    const RunSummary s = runScenario(c, 300.0);
    std::printf("    81 deg initial error: max att err after 300 s %.3f deg, max |dr| %.2f m\n", s.max_err_late,
                s.max_dr);
    CHECK(s.max_err > 60.0);
    CHECK(s.max_err_late < 2.0);
  }
  // Translate mode with a torque secondary objective: the orbit controller
  // removes a 270 m / 0.11 m/s offset while attitude is held.
  {
    SimConfig c = testConfig();
    c.mode = ControlMode::Translate;
    c.alt_pen = 1e5;
    c.pos_error0 = {200.0, -150.0, 100.0};
    c.vel_error0 = {0.1, 0.0, -0.05};
    c.nu_stop_deg = 1000.0;  // never reached: run to max_time
    const RunSummary s = runScenario(c, 3000.0, 4000.0);
    std::printf("    translate mode: max |dr| after 3000 s %.2f m (from 269 m), max att err %.2f deg\n", s.max_dr_late,
                s.max_err_late);
    CHECK(s.max_dr_late < 60.0);
  }
}

static void testShortClosedLoop() {
  SimConfig cfg = testConfig();
  Simulation sim(cfg);
  // Initial condition: body aligned with reference, at nu = 330 deg.
  CHECK_NEAR(sim.trueAnomalyDeg(), -30.0, 1e-6);
  double max_err = 0.0, max_dr = 0.0;
  for (int k = 0; k < 120; ++k) {
    const StepRecord& r = sim.step();
    max_err = std::max(max_err, r.att_err_deg);
    max_dr = std::max(max_dr, norm(r.orb.delta_r));
    CHECK(std::isfinite(r.z[7]) && std::isfinite(r.z[4]));
  }
  std::printf("    120 s closed loop: max attitude error %.4f deg, max |dr| %.3f m, propellant %.2f kg\n",
              max_err, max_dr, sim.propellantUsed());
  CHECK(max_err < 1.0);
  CHECK(max_dr < 50.0);
  const double qn = norm(stateQuat(sim.state()));
  CHECK_NEAR(qn, 1.0, 1e-12);
}

int main() {
  struct T {
    const char* name;
    void (*fn)();
  } tests[] = {
      {"attitude parameterisations", testAttitudeParameterisations},
      {"quaternion kinematics", testQuaternionKinematics},
      {"Kepler / orbital elements", testKeplerAndElements},
      {"Julian date / ephemeris", testJulianDateAndEphemeris},
      {"velocity-tracking reference rates", testReferenceFrame},
      {"attitude controller closed loop", testAttitudeControllerClosedLoop},
      {"orbit controller closed loop", testOrbitControllerClosedLoop},
      {"simplex thruster allocation", testAllocation},
      {"PWPF modulator", testPwpf},
      {"config parsing", testConfigParsing},
      {"short 6-DOF closed loop", testShortClosedLoop},
      {"full closed-loop scenarios", testFullScenarios},
  };
  for (const auto& t : tests) {
    const int before = g_failures;
    std::printf("[ RUN  ] %s\n", t.name);
    t.fn();
    std::printf("[ %s ] %s\n", g_failures == before ? " OK " : "FAIL", t.name);
  }
  std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
