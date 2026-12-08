// Writes the Keplerian orbits of the Earth, Moon and Mars used by the
// simulation (the commented-out orbit plot of Control_Loop_ODE45_Orbit.m).
//
//   planet_orbits [config_file] [key=value ...] [days=N] [step_days=S]
//
// Output: <output_dir>/planet_orbits.csv, heliocentric ecliptic J2000 [m].
// Plot with tools/plot_orbits.py.
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <string>

#include "sim6dof/dynamics.hpp"

using namespace sim6dof;

int main(int argc, char** argv) {
  try {
    SimConfig cfg;
    double days = -1.0, step = 0.25;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if (arg == "-h" || arg == "--help") {
        std::printf("usage: %s [config_file] [key=value ...] [days=N] [step_days=S]\n", argv[0]);
        return 0;
      }
      if (arg.rfind("days=", 0) == 0) days = std::stod(arg.substr(5));
      else if (arg.rfind("step_days=", 0) == 0) step = std::stod(arg.substr(10));
      else if (arg.find('=') != std::string::npos) applyConfigLine(arg, cfg);
      else applyConfigFile(arg, cfg);
    }
    const double jd = julianDate(cfg.epoch_year, cfg.epoch_month, cfg.epoch_day);
    const GravityEnvironment env = GravityEnvironment::fromConfig(cfg, jd);
    if (days <= 0) days = kTwoPi / env.eph.bodies[kMars].n / 86400.0;  // one Mars year
    if (step <= 0) throw std::runtime_error("step_days must be positive");
    std::filesystem::create_directories(cfg.output_dir);
    const std::string path = cfg.output_dir + "/planet_orbits.csv";
    std::ofstream f(path);
    f << std::setprecision(12);
    f << "t_days,jd,earth_x,earth_y,earth_z,moon_x,moon_y,moon_z,moon_geo_x,moon_geo_y,moon_geo_z,"
         "mars_x,mars_y,mars_z\n";
    const long n = static_cast<long>(std::floor(days / step));
    for (long k = 0; k <= n; ++k) {
      const double td = k * step, t = td * 86400.0;
      const Vec3 e = env.eph.helioPosition(kEarth, t), m = env.eph.helioPosition(kMoon, t),
                 ma = env.eph.helioPosition(kMars, t), mg = m - e;
      f << td << ',' << jd + td << ',' << e.x << ',' << e.y << ',' << e.z << ',' << m.x << ',' << m.y << ','
        << m.z << ',' << mg.x << ',' << mg.y << ',' << mg.z << ',' << ma.x << ',' << ma.y << ',' << ma.z
        << '\n';
    }
    std::printf("%ld samples over %.1f days from JD %.1f -> %s\n", n + 1, days, jd, path.c_str());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  return 0;
}
