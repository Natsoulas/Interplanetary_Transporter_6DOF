#include "sim6dof/model.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <stdexcept>

namespace sim6dof {

Ephemeris Ephemeris::defaultSolarSystem(double epoch_jd) {
  Ephemeris eph;
  eph.epoch_jd = epoch_jd;

  KeplerBody earth;
  earth.name = "Earth";
  earth.a = 1.495468303960526e+08 * 1000.0;
  earth.e = 1.699803590732099e-02;
  earth.I = deg2rad(4.787963974336582e-03);
  earth.argp = deg2rad(2.700238217175390e+02);
  earth.raan = deg2rad(1.917131048127610e+02);
  earth.t_p_jd = 2465791.336754327174;
  earth.mu_primary = eph.mu_sun;
  earth.mu = 398600.435436e9;
  earth.primary = -1;

  KeplerBody moon;
  moon.name = "Moon";
  moon.a = 3.810068005390199e+05 * 1000.0;
  moon.e = 5.875998505883045e-02;
  moon.I = deg2rad(5.273587333467154e+00);
  moon.argp = deg2rad(1.909718909133165e+02);
  moon.raan = deg2rad(8.143902414246456e+01);
  moon.t_p_jd = 2465974.859928430058;
  moon.mu_primary = earth.mu;
  moon.mu = 4902.800066e9;
  moon.primary = kEarth;

  KeplerBody mars;
  mars.name = "Mars";
  mars.a = 2.279419507091813e+08 * 1000.0;
  mars.e = 9.358077935297598e-02;
  mars.I = deg2rad(1.846477690234122e+00);
  mars.argp = deg2rad(2.867965399000748e+02);
  mars.raan = deg2rad(4.943608223489434e+01);
  mars.t_p_jd = 2465934.922529480420;
  mars.mu_primary = eph.mu_sun;
  mars.mu = 42828.375214e9;
  mars.primary = -1;

  eph.bodies = {earth, moon, mars};
  for (auto& b : eph.bodies) b.finalize();
  return eph;
}

StateRV Ephemeris::helio(int idx, double t) const {
  const KeplerBody& b = bodies.at(static_cast<std::size_t>(idx));
  StateRV s = b.stateRelPrimary(epoch_jd, t);
  if (b.primary >= 0) {
    const StateRV p = helio(b.primary, t);
    s.r += p.r;
    s.v += p.v;
  }
  return s;
}

void azimuthToBody(double azimuth_deg, const Vec3& com, double R, double& X, double& Y) {
  X = -com.x + R * std::cos(deg2rad(azimuth_deg));
  Y = -com.y + R * std::sin(deg2rad(azimuth_deg));
}

static std::vector<double> parseNumbers(const std::string& s) {
  std::string t = s;
  for (char& c : t)
    if (c == ',' || c == ';' || c == '[' || c == ']' || c == '\t') c = ' ';
  std::istringstream is(t);
  std::vector<double> out;
  double d;
  while (is >> d) out.push_back(d);
  if (!is.eof()) throw std::runtime_error("cannot parse numbers from '" + s + "'");
  return out;
}

std::vector<Thruster> loadThrusterTable(const std::string& path, const Vec3& com, double R) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open thruster table '" + path + "'");
  std::vector<Thruster> out;
  std::string line;
  while (std::getline(in, line)) {
    const auto first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') continue;
    const auto v = parseNumbers(line);
    if (v.size() != 8)
      throw std::runtime_error("thruster table rows need 8 columns: '" + line + "'");
    Thruster th;
    th.id = static_cast<int>(out.size()) + 1;
    double X, Y;
    azimuthToBody(v[2], com, R, X, Y);
    th.position = {X, Y, v[3] - com.z};
    th.direction = {v[4], v[5], v[6]};
    th.force = v[7];
    out.push_back(th);
  }
  if (out.empty()) throw std::runtime_error("thruster table '" + path + "' is empty");
  return out;
}

namespace {

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  const auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

double scalar(const std::string& key, const std::string& v) {
  const auto n = parseNumbers(v);
  if (n.size() != 1) throw std::runtime_error("config key '" + key + "' expects one number");
  return n[0];
}

Vec3 vec3(const std::string& key, const std::string& v) {
  const auto n = parseNumbers(v);
  if (n.size() != 3) throw std::runtime_error("config key '" + key + "' expects three numbers");
  return {n[0], n[1], n[2]};
}

bool boolean(const std::string& key, const std::string& v) {
  std::string l = v;
  std::transform(l.begin(), l.end(), l.begin(), [](unsigned char c) { return std::tolower(c); });
  if (l == "1" || l == "true" || l == "yes" || l == "on") return true;
  if (l == "0" || l == "false" || l == "no" || l == "off") return false;
  throw std::runtime_error("config key '" + key + "' expects true/false");
}

}  // namespace

void applyConfigLine(const std::string& raw, SimConfig& c) {
  std::string line = raw;
  const auto hash = line.find_first_of("#%");
  if (hash != std::string::npos) line = line.substr(0, hash);
  line = trim(line);
  if (line.empty()) return;
  const auto eq = line.find('=');
  if (eq == std::string::npos) throw std::runtime_error("config line without '=': " + raw);
  const std::string k = trim(line.substr(0, eq));
  const std::string v = trim(line.substr(eq + 1));

  using Setter = std::function<void(const std::string&)>;
  auto D = [&](double& f) -> Setter { return [&f, k](const std::string& s) { f = scalar(k, s); }; };
  auto I = [&](int& f) -> Setter {
    return [&f, k](const std::string& s) { f = static_cast<int>(scalar(k, s)); };
  };
  auto V = [&](Vec3& f) -> Setter { return [&f, k](const std::string& s) { f = vec3(k, s); }; };
  auto B = [&](bool& f) -> Setter { return [&f, k](const std::string& s) { f = boolean(k, s); }; };
  auto S = [&](std::string& f) -> Setter { return [&f](const std::string& s) { f = s; }; };

  const std::map<std::string, Setter> table = {
      {"mass", D(c.mass)},
      {"inertia_diag", V(c.inertia_diag)},
      {"cg", V(c.cg)},
      {"thruster_radius", D(c.thruster_radius)},
      {"thruster_file", S(c.thruster_file)},
      {"mdot", D(c.mdot)},
      {"torque_cap", V(c.torque_cap)},
      {"force_cap", D(c.force_cap)},
      {"burn_start", D(c.burn_start)},
      {"burn_end", D(c.burn_end)},
      {"burn_force_body", V(c.burn_force_body)},
      {"K", D(c.K)},
      {"P_diag", V(c.P_diag)},
      {"L_external", V(c.L_external)},
      {"K1", D(c.K1)},
      {"K2", D(c.K2)},
      {"mode",
       [&c, k](const std::string& s) {
         std::string l = s;
         std::transform(l.begin(), l.end(), l.begin(), [](unsigned char ch) { return std::tolower(ch); });
         if (l == "slew") c.mode = ControlMode::Slew;
         else if (l == "translate") c.mode = ControlMode::Translate;
         else throw std::runtime_error("mode must be slew or translate");
       }},
      {"trgt_pen", D(c.trgt_pen)},
      {"bnd_pen", D(c.bnd_pen)},
      {"prop_pen", D(c.prop_pen)},
      {"alt_pen", D(c.alt_pen)},
      {"tnum_pen", D(c.tnum_pen)},
      {"tnum_lim", I(c.tnum_lim)},
      {"simplex_tol_x", D(c.simplex_tol_x)},
      {"simplex_tol_f", D(c.simplex_tol_f)},
      {"simplex_max_fcalls_per_thruster", I(c.simplex_max_fcalls_per_thruster)},
      {"pwpf_C", D(c.pwpf_C)},
      {"pwpf_Kp", D(c.pwpf_Kp)},
      {"pwpf_Km", D(c.pwpf_Km)},
      {"pwpf_Tm", D(c.pwpf_Tm)},
      {"pwpf_Uon", D(c.pwpf_Uon)},
      {"pwpf_Uoff", D(c.pwpf_Uoff)},
      {"mu_sun", D(c.mu_sun)},
      {"mu_earth", D(c.mu_earth)},
      {"mu_moon", D(c.mu_moon)},
      {"mu_mars", D(c.mu_mars)},
      {"gravity_gradient", B(c.gravity_gradient)},
      {"epoch_year", I(c.epoch_year)},
      {"epoch_month", I(c.epoch_month)},
      {"epoch_day", I(c.epoch_day)},
      {"r0_eci_km", V(c.r0_eci_km)},
      {"v0_eci_kms", V(c.v0_eci_kms)},
      {"nu_start_deg", D(c.nu_start_deg)},
      {"nu_stop_deg", D(c.nu_stop_deg)},
      {"att_error0_321_deg", V(c.att_error0_321_deg)},
      {"rate_error0", V(c.rate_error0)},
      {"pos_error0", V(c.pos_error0)},
      {"vel_error0", V(c.vel_error0)},
      {"control_dt", D(c.control_dt)},
      {"pwm_steps", I(c.pwm_steps)},
      {"max_time", D(c.max_time)},
      {"rtol", D(c.rtol)},
      {"atol_att", D(c.atol_att)},
      {"atol_pos", D(c.atol_pos)},
      {"atol_vel", D(c.atol_vel)},
      {"print_every", I(c.print_every)},
      {"output_dir", S(c.output_dir)},
      {"log_thruster_ms", B(c.log_thruster_ms)},
  };
  const auto it = table.find(k);
  if (it == table.end()) throw std::runtime_error("unknown config key '" + k + "'");
  it->second(v);
}

void applyConfigFile(const std::string& path, SimConfig& cfg) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open config file '" + path + "'");
  std::string line;
  while (std::getline(in, line)) applyConfigLine(line, cfg);
}

}  // namespace sim6dof
