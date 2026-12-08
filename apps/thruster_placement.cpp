// RCS thruster placement tool (thrusterplacement.m).
//
//   thruster_placement [placement_file] [key=value ...]
//
// Builds a thruster layout from ring templates and edits, writes it as a
// thruster table the simulation can load, and (with analyze = true) the
// torque / body-rate envelope over all combinations of combo_size thrusters.
// See config/placement_*.cfg and tools/plot_placement.py.
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <string>

#include "sim6dof/placement.hpp"

using namespace sim6dof;

int main(int argc, char** argv) {
  try {
    PlacementScript ps;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if (arg == "-h" || arg == "--help") {
        std::printf("usage: %s [placement_file] [key=value ...]\n", argv[0]);
        return 0;
      }
      if (arg.find('=') != std::string::npos) ps.applyLine(arg);
      else ps.applyFile(arg);
    }
    const auto& placed = ps.placement.thrusters();
    if (placed.empty()) throw std::runtime_error("no thrusters defined");
    std::filesystem::create_directories(ps.output_dir);
    const std::string table = ps.output_table.empty() ? ps.output_dir + "/thruster_table.csv" : ps.output_table;
    char note[200];
    std::snprintf(note, sizeof note, "Made by thruster_placement. Use with thruster_radius = %g, cg = %g,%g,%g.",
                  ps.radius, ps.com.x, ps.com.y, ps.com.z);
    ps.placement.save(table, {note});
    std::printf("%zu thrusters -> %s\n", placed.size(), table.c_str());

    // Thruster positions relative to the CG (for plotting the layout).
    const auto body = ps.placement.toBody(ps.com, ps.radius);
    {
      std::ofstream f(ps.output_dir + "/thrusters_body.csv");
      f << std::setprecision(12);
      f << "# radius = " << ps.radius << ", com = " << ps.com.x << "," << ps.com.y << "," << ps.com.z << "\n";
      f << "label,number,x,y,z,dir_x,dir_y,dir_z,force_N,Lx,Ly,Lz\n";
      for (std::size_t i = 0; i < body.size(); ++i) {
        const auto& b = body[i];
        const Vec3 L = b.torqueVector();
        f << '"' << b.label << "\"," << placed[i].number << ',' << b.position.x << ',' << b.position.y << ','
          << b.position.z << ',' << b.direction.x << ',' << b.direction.y << ',' << b.direction.z << ','
          << b.force << ',' << L.x << ',' << L.y << ',' << L.z << '\n';
      }
    }

    if (ps.analyze) {
      const PlacementAnalysis a = analyzePlacement(body, ps.combo_size, Mat3::diag(ps.inertia_diag));
      std::ofstream f(ps.output_dir + "/torque_envelope.csv");
      f << std::setprecision(12);
      f << "azimuth_deg,elevation_deg,Lx,Ly,Lz,torque_Nm,rate_10ms_deg_s,rate_1s_deg_s\n";
      for (const auto& d : a.envelope)
        f << d.azimuth_deg << ',' << d.elevation_deg << ',' << d.torque.x << ',' << d.torque.y << ',' << d.torque.z
          << ',' << d.magnitude << ',' << d.rate_10ms_deg_s << ',' << d.rate_1s_deg_s << '\n';
      std::printf("%lld combinations of %d thrusters, %zu distinct torque directions\n", a.combinations,
                  ps.combo_size, a.envelope.size());
      std::printf("max |torque| %.1f N m\n", a.max_magnitude);
      std::printf("torque range  x: [%.1f, %.1f]  y: [%.1f, %.1f]  z: [%.1f, %.1f] N m\n", a.max_negative.x,
                  a.max_positive.x, a.max_negative.y, a.max_positive.y, a.max_negative.z, a.max_positive.z);
      std::printf("envelope -> %s/torque_envelope.csv\n", ps.output_dir.c_str());
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  return 0;
}
