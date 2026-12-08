// Pulse-Width Pulse-Frequency modulator (PWPF_Run.m, after T. D. Krovel,
// "Optimal Selection of PWPF Parameters"): a first-order lag filter
// K_m / (T_m s + 1) on the error (K_p * r - u) followed by a Schmitt trigger
// with thresholds U_on / U_off.
#pragma once

#include <cstdint>
#include <vector>

namespace sim6dof {

struct PwpfParams {
  double C = 1.0;    ///< command signal
  double K_p = 3.0;  ///< pre-filter gain
  double K_m = 2.5;  ///< filter gain
  double T_m = 0.28; ///< filter time constant [s]
  double U_on = 0.9;
  double U_off = 0.9 / 7.0;
};

/// Run the modulator from rest for `samples` samples of length dt and
/// return the on/off pulse train (one entry per sample).
std::vector<std::uint8_t> pwpfRun(const PwpfParams& p, int samples, double dt);

/// Static duty cycle and pulse frequency of the modulator for the constant
/// command p.C (the DC and f_o outputs of PWPF_Run.m).
void pwpfStatic(const PwpfParams& p, double& duty_cycle, double& frequency);

}  // namespace sim6dof
