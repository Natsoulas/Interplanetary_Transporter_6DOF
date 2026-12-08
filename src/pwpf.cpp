#include "sim6dof/pwpf.hpp"

#include <cmath>

namespace sim6dof {

std::vector<std::uint8_t> pwpfRun(const PwpfParams& p, int samples, double dt) {
  std::vector<std::uint8_t> u(samples > 0 ? static_cast<std::size_t>(samples) : 0u, 0);
  const double decay = 1.0 - std::exp(-dt / p.T_m);
  double f = 0.0;   // filter output
  int out = 0;      // trigger output
  for (int k = 0; k < samples; ++k) {
    // Filter state at the start of sample k (exact for piecewise-constant input).
    // Schmitt trigger. PWPF_Run.m only switched when f landed inside a +/-tol
    // window around the threshold, which a sampled signal can step straight
    // over (the thruster then never fires); a proper hysteresis switch is used.
    if (out == 0 && f >= p.U_on) out = 1;
    else if (out == 1 && f <= p.U_off) out = 0;
    u[static_cast<std::size_t>(k)] = static_cast<std::uint8_t>(out);
    const double target = p.K_m * (p.K_p * p.C - out);
    f += (target - f) * decay;
  }
  return u;
}

void pwpfStatic(const PwpfParams& p, double& duty_cycle, double& frequency) {
  const double h = p.U_on - p.U_off;
  const double Ton = -p.T_m * std::log(1.0 - h / (p.U_on - p.K_m * (p.C - 1.0)));
  const double Toff = -p.T_m * std::log(1.0 - h / (p.K_m * p.C - p.U_off));
  duty_cycle = Ton / (Ton + Toff);
  frequency = 1.0 / (Ton + Toff);
}

}  // namespace sim6dof
