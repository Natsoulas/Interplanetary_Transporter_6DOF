// Command-line driver for the 6-DOF orbit/attitude RCS simulation.
//
//   sim6dof [config_file] [key=value ...]
//
// The defaults reproduce Control_Loop_ODE45_Orbit.m; a config file and/or
// key=value overrides change any parameter (see config/default.cfg).
#include <cstdio>
#include <exception>
#include <string>

#include "sim6dof/simulation.hpp"

int main(int argc, char** argv) {
  try {
    sim6dof::SimConfig cfg;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if (arg == "-h" || arg == "--help") {
        std::printf("usage: %s [config_file] [key=value ...]\n", argv[0]);
        return 0;
      }
      if (arg.find('=') != std::string::npos)
        sim6dof::applyConfigLine(arg, cfg);
      else
        sim6dof::applyConfigFile(arg, cfg);
    }
    sim6dof::Simulation sim(cfg);
    std::printf("Loaded %zu thrusters; epoch JD %.1f; writing logs to %s/\n", sim.thrusters().size(),
                sim.epochJD(), cfg.output_dir.c_str());
    sim.run(true, true);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  return 0;
}
