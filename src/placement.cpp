#include "sim6dof/placement.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace sim6dof {

std::vector<std::size_t> ThrusterPlacement::rows(const std::string& label) const {
  std::vector<std::size_t> r;
  for (std::size_t i = 0; i < thrusters_.size(); ++i)
    if (thrusters_[i].label == label) r.push_back(i);
  if (r.empty()) throw std::runtime_error("no thrusters labelled '" + label + "'");
  return r;
}

int ThrusterPlacement::nextRingNumber() const {
  int n = 0;
  for (const auto& t : thrusters_) {
    if (t.label.rfind("ring ", 0) == 0) {
      try {
        n = std::max(n, std::stoi(t.label.substr(5)));
      } catch (const std::exception&) {
      }
    }
  }
  return n + 1;
}

std::string ThrusterPlacement::addRing(const RingTemplate& tmpl, double height, double force) {
  if (tmpl.empty()) throw std::runtime_error("ring template is empty");
  const std::string label = "ring " + std::to_string(nextRingNumber());
  int k = 1;
  for (const auto& e : tmpl) thrusters_.push_back({label, k++, e.azimuth_deg, height, e.direction, force});
  return label;
}

void ThrusterPlacement::moveRing(const std::string& label, double height) {
  for (std::size_t i : rows(label)) thrusters_[i].height = height;
}

std::string ThrusterPlacement::duplicateRing(const std::string& label, double height) {
  const auto idx = rows(label);
  // dupRing used noRings+1, which collides on a second duplicate; take the
  // next unused ring number instead.
  const std::string nl = "ring " + std::to_string(nextRingNumber());
  for (std::size_t i : idx) {
    PlacedThruster t = thrusters_[i];
    t.label = nl;
    t.height = height;
    thrusters_.push_back(t);
  }
  return nl;
}

void ThrusterPlacement::editForce(const std::string& label, int number, double force) {
  bool found = false;
  for (std::size_t i : rows(label))
    if (thrusters_[i].number == number) {
      thrusters_[i].force = force;
      found = true;
    }
  if (!found) throw std::runtime_error("no thruster " + std::to_string(number) + " in '" + label + "'");
}

void ThrusterPlacement::addCustom(const std::string& label, double azimuth_deg, double height,
                                  const Vec3& direction, double force) {
  for (const auto& t : thrusters_)
    if (t.label == label) throw std::runtime_error("label '" + label + "' already exists");
  thrusters_.push_back({label, 1, azimuth_deg, height, direction, force});
}

void ThrusterPlacement::remove(const std::string& label, int number) {
  const auto before = thrusters_.size();
  thrusters_.erase(std::remove_if(thrusters_.begin(), thrusters_.end(),
                                  [&](const PlacedThruster& t) { return t.label == label && t.number == number; }),
                   thrusters_.end());
  if (thrusters_.size() == before)
    throw std::runtime_error("no thruster " + std::to_string(number) + " in '" + label + "'");
}

void ThrusterPlacement::load(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open thruster table '" + path + "'");
  std::vector<PlacedThruster> out;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const auto b = line.find_first_not_of(" \t");
    if (b == std::string::npos || line[b] == '#') continue;
    std::vector<std::string> f;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) {
      const auto s = cell.find_first_not_of(" \t\"");
      const auto e = cell.find_last_not_of(" \t\"");
      f.push_back(s == std::string::npos ? "" : cell.substr(s, e - s + 1));
    }
    if (f.size() != 8) throw std::runtime_error("thruster table rows need 8 columns: '" + line + "'");
    double v[8] = {0};
    bool ok = true;
    for (int i = 1; i < 8; ++i) {
      char* end = nullptr;
      v[i] = std::strtod(f[static_cast<std::size_t>(i)].c_str(), &end);
      ok = ok && !f[static_cast<std::size_t>(i)].empty() && *end == '\0';
    }
    if (!ok) {
      if (out.empty()) continue;  // column titles
      throw std::runtime_error("non-numeric thruster table row: '" + line + "'");
    }
    out.push_back({f[0], static_cast<int>(v[1]), v[2], v[3], {v[4], v[5], v[6]}, v[7]});
  }
  if (out.empty()) throw std::runtime_error("thruster table '" + path + "' is empty");
  thrusters_ = std::move(out);
}

void ThrusterPlacement::save(const std::string& path, const std::vector<std::string>& notes) const {
  std::ofstream out(path);
  if (!out) throw std::runtime_error("cannot write '" + path + "'");
  auto num = [](double x) {
    std::ostringstream s;
    s << std::setprecision(10) << (x == 0.0 ? 0.0 : x);
    return s.str();
  };
  out << "# format: ring\n";
  for (const auto& n : notes) out << "# " << n << '\n';
  out << "label,number,azimuth_deg,height_m,dir_x,dir_y,dir_z,force_N\n";
  for (const auto& t : thrusters_)
    out << t.label << ',' << t.number << ',' << num(t.azimuth_deg) << ',' << num(t.height) << ','
        << num(t.direction.x) << ',' << num(t.direction.y) << ',' << num(t.direction.z) << ',' << num(t.force)
        << '\n';
}

std::vector<Thruster> ThrusterPlacement::toBody(const Vec3& com, double radius) const {
  std::vector<Thruster> out;
  int id = 1;
  for (const auto& t : thrusters_) {
    Thruster th;
    th.id = id++;
    th.label = t.label;
    double X, Y;
    azimuthToBody(t.azimuth_deg, com, radius, X, Y);
    th.position = {X, Y, t.height - com.z};
    th.direction = t.direction;
    th.force = t.force;
    out.push_back(th);
  }
  return out;
}

long long nChooseK(int n, int k) {
  if (k < 0 || k > n) return 0;
  k = std::min(k, n - k);
  long double r = 1;
  for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
  if (r > static_cast<long double>(LLONG_MAX)) return LLONG_MAX;
  return static_cast<long long>(std::llround(r));
}

PlacementAnalysis analyzePlacement(const std::vector<Thruster>& th, int k, const Mat3& inertia,
                                   long long max_combinations) {
  const int n = static_cast<int>(th.size());
  if (k < 1 || k > n)
    throw std::runtime_error("combo_size must be between 1 and the number of thrusters (" + std::to_string(n) + ")");
  PlacementAnalysis res;
  res.combinations = nChooseK(n, k);
  if (res.combinations > max_combinations)
    throw std::runtime_error("C(" + std::to_string(n) + "," + std::to_string(k) + ") = " +
                             std::to_string(res.combinations) + " combinations is too many; lower combo_size");

  const double inf = std::numeric_limits<double>::infinity();
  res.max_positive = {-inf, -inf, -inf};
  res.max_negative = {inf, inf, inf};
  std::vector<Vec3> L(th.size());
  for (std::size_t i = 0; i < th.size(); ++i) L[i] = th[i].torqueVector();

  // Largest torque per direction. Directions are keyed on azimuth/elevation
  // rounded to 1e-6 deg (thrusterplacement.m compared the angles exactly).
  using Key = std::pair<long long, long long>;
  std::map<Key, Vec3> best;
  auto consider = [&](const Vec3& T_raw) {
    // Snap to 1e-9 N m so floating-point summation noise cannot split one
    // direction into several.
    // Adding +0.0 turns -0.0 into +0.0, so atan2 gives one azimuth for
    // purely vertical torques.
    const Vec3 T{std::round(T_raw.x * 1e9) / 1e9 + 0.0, std::round(T_raw.y * 1e9) / 1e9 + 0.0,
                 std::round(T_raw.z * 1e9) / 1e9 + 0.0};
    const double mag = norm(T);
    for (std::size_t a = 0; a < 3; ++a) {
      res.max_positive[a] = std::max(res.max_positive[a], T[a]);
      res.max_negative[a] = std::min(res.max_negative[a], T[a]);
    }
    res.max_magnitude = std::max(res.max_magnitude, mag);
    if (mag < 1e-9) return;  // no torque: direction undefined
    const double az = rad2deg(wrapTo2Pi(std::atan2(T.y, T.x)));
    const double el = rad2deg(std::atan2(T.z, std::hypot(T.x, T.y)));
    Key key{std::llround(az * 1e6), std::llround(el * 1e6)};
    if (key.first == 360000000LL) key.first = 0;
    auto it = best.find(key);
    if (it == best.end() || norm(it->second) < mag) best[key] = T;
  };

  std::vector<int> idx(static_cast<std::size_t>(k));
  for (int i = 0; i < k; ++i) idx[static_cast<std::size_t>(i)] = i;
  while (true) {
    Vec3 T{};
    for (int i : idx) T += L[static_cast<std::size_t>(i)];
    consider(T);
    int i = k - 1;
    while (i >= 0 && idx[static_cast<std::size_t>(i)] == n - k + i) --i;
    if (i < 0) break;
    ++idx[static_cast<std::size_t>(i)];
    for (int j = i + 1; j < k; ++j) idx[static_cast<std::size_t>(j)] = idx[static_cast<std::size_t>(j - 1)] + 1;
  }

  const Mat3 Iinv = inverse(inertia);
  for (const auto& kv : best) {
    TorqueDirection d;
    d.azimuth_deg = kv.first.first * 1e-6;
    d.elevation_deg = kv.first.second * 1e-6;
    d.torque = kv.second;
    d.magnitude = norm(kv.second);
    const double alpha = rad2deg(norm(Iinv * kv.second));  // deg/s^2
    d.rate_10ms_deg_s = alpha * 0.01;
    d.rate_1s_deg_s = alpha * 1.0;
    res.envelope.push_back(d);
  }
  return res;
}

namespace {

std::string trimS(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  const auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

std::vector<std::string> tokens(const std::string& s) {
  std::string t = s;
  for (char& c : t)
    if (c == ',' || c == ';' || c == '[' || c == ']' || c == '\t') c = ' ';
  std::istringstream is(t);
  std::vector<std::string> out;
  std::string w;
  while (is >> w) out.push_back(w);
  return out;
}

double toNum(const std::string& key, const std::string& s) {
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (s.empty() || *end != '\0') throw std::runtime_error("'" + key + "': '" + s + "' is not a number");
  return v;
}

std::vector<double> nums(const std::string& key, const std::string& s) {
  std::vector<double> out;
  for (const auto& t : tokens(s)) out.push_back(toNum(key, t));
  return out;
}

std::vector<double> numsN(const std::string& key, const std::string& s, std::size_t n) {
  auto v = nums(key, s);
  if (v.size() != n)
    throw std::runtime_error("'" + key + "' expects " + std::to_string(n) + " numbers, got '" + s + "'");
  return v;
}

/// Split "LABEL WITH SPACES n1 n2" into the label and the trailing `count` numbers.
std::string splitTrailing(const std::string& key, const std::string& s, std::size_t count,
                          std::vector<double>& out) {
  const auto t = tokens(s);
  if (t.size() < count + 1) throw std::runtime_error("'" + key + "' needs a label and " + std::to_string(count) + " numbers");
  std::string label;
  for (std::size_t i = 0; i + count < t.size(); ++i) label += (i ? " " : "") + t[i];
  out.clear();
  for (std::size_t i = t.size() - count; i < t.size(); ++i) out.push_back(toNum(key, t[i]));
  return label;
}

}  // namespace

void PlacementScript::applyLine(const std::string& raw) {
  std::string line = raw;
  const auto hash = line.find_first_of("#%");
  if (hash != std::string::npos) line = line.substr(0, hash);
  line = trimS(line);
  if (line.empty()) return;
  const auto eq = line.find('=');
  if (eq == std::string::npos) throw std::runtime_error("placement line without '=': " + raw);
  const std::string k = trimS(line.substr(0, eq));
  const std::string v = trimS(line.substr(eq + 1));

  if (k == "radius") radius = numsN(k, v, 1)[0];
  else if (k == "com" || k == "cg") { auto n = numsN(k, v, 3); com = {n[0], n[1], n[2]}; }
  else if (k == "inertia_diag") { auto n = numsN(k, v, 3); inertia_diag = {n[0], n[1], n[2]}; }
  else if (k == "default_force") default_force = numsN(k, v, 1)[0];
  else if (k == "combo_size") combo_size = static_cast<int>(numsN(k, v, 1)[0]);
  else if (k == "analyze") {
    analyze = (v == "1" || v == "true" || v == "yes" || v == "on");
    if (!analyze && !(v == "0" || v == "false" || v == "no" || v == "off"))
      throw std::runtime_error("analyze expects true/false");
  }
  else if (k == "output_table") output_table = v;
  else if (k == "output_dir") output_dir = v;
  else if (k == "thruster" || k.rfind("thruster.", 0) == 0) {
    const std::string name = k == "thruster" ? "" : k.substr(9);
    const auto n = numsN(k, v, 4);
    templates_[name].push_back({n[0], {n[1], n[2], n[3]}});
  } else if (k == "ring_heights") {
    for (double h : nums(k, v)) placement.addRing(templates_[""], h, default_force);
  } else if (k == "ring") {
    const auto t = tokens(v);
    if (t.empty() || t.size() > 3) throw std::runtime_error("ring = height [template] [force]");
    const double h = toNum(k, t[0]);
    std::string name;
    double force = default_force;
    if (t.size() >= 2) {
      char* end = nullptr;
      const double f = std::strtod(t[1].c_str(), &end);
      if (t.size() == 2 && *end == '\0') force = f;
      else name = t[1];
    }
    if (t.size() == 3) force = toNum(k, t[2]);
    const auto it = templates_.find(name);
    if (it == templates_.end()) throw std::runtime_error("no ring template '" + name + "'");
    placement.addRing(it->second, h, force);
  } else if (k == "input_table") {
    placement.load(v);
  } else if (k == "move") {
    std::vector<double> n;
    const auto label = splitTrailing(k, v, 1, n);
    placement.moveRing(label, n[0]);
  } else if (k == "duplicate") {
    std::vector<double> n;
    const auto label = splitTrailing(k, v, 1, n);
    placement.duplicateRing(label, n[0]);
  } else if (k == "edit_force") {
    std::vector<double> n;
    const auto label = splitTrailing(k, v, 2, n);
    placement.editForce(label, static_cast<int>(n[0]), n[1]);
  } else if (k == "remove") {
    std::vector<double> n;
    const auto label = splitTrailing(k, v, 1, n);
    placement.remove(label, static_cast<int>(n[0]));
  } else if (k == "custom") {
    const auto t = tokens(v);
    if (t.size() != 6 && t.size() != 7) throw std::runtime_error("custom = ID az h dx dy dz [force]");
    std::vector<double> n;
    for (std::size_t i = 1; i < t.size(); ++i) n.push_back(toNum(k, t[i]));
    placement.addCustom(t[0], n[0], n[1], {n[2], n[3], n[4]}, t.size() == 7 ? n[5] : default_force);
  } else {
    throw std::runtime_error("unknown placement key '" + k + "'");
  }
}

void PlacementScript::applyFile(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open placement file '" + path + "'");
  std::string line;
  while (std::getline(in, line)) applyLine(line);
}

}  // namespace sim6dof
