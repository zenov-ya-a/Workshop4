#include <algorithm>
#include <boost/math/distributions/students_t.hpp>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <map>
#include <numeric>
#include <ostream>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

static double student_coef(size_t n, double alpha) {
  if (n <= 1) {
    return 0.0;
  }
  boost::math::students_t dist(n - 1);
  /*
   *                     alpha
   <----|--------------------------------------|---->
      -t_stat              0                 +t_stat
  */
  auto t_stat = boost::math::quantile(dist, 0.5 + alpha / 2.0);
  return t_stat;
}

auto from_file(const std::string &file_name,
               const std::vector<std::string_view> &names) {
  std::map<std::string, std::vector<double>> res;
  std::ifstream in(file_name);
  if (in.is_open()) {
    std::vector<std::map<std::string, std::vector<double>>::iterator> active;
    std::string buf;

    std::getline(in, buf);
    for (auto part : std::views::split(buf, ';')) {
      std::string new_name{std::string_view(part)};
      if (std::find(names.begin(), names.end(), new_name) != names.end()) {
        auto it = res.find(new_name);
        if (it != res.end()) {
          std::runtime_error("error in input file, 2 same keys");
        } else {
          res[new_name] = {};
          active.push_back(res.find(new_name));
        }
      } else {
        active.push_back(res.end());
      }
    }

    while (std::getline(in, buf)) {
      auto splitted = std::views::zip(active, std::views::split(buf, ';'));
      for (auto [it, split] : splitted) {
        auto measure = std::stod(std::string(std::string_view(split)));
        if (it != res.end()) {
          (*it).second.push_back(measure);
        }
      }
    }
  }
  return res;
}

template <typename D, typename... Ts>
void printer(std::ostream &out, D delimer, const std::tuple<Ts...> &t) {
  [&]<size_t... Is>(std::index_sequence<Is...>) {
    ((out << (Is == 0 ? "" : delimer) << std::get<Is>(t)), ...);
  }(std::make_index_sequence<sizeof...(Ts)>{});
}
template <typename T, typename S>
S &&to_file(const std::string &description, const T &data, S &&out) {
  out << description << std::endl;
  size_t i = 0;
  const char *delimer = ";";

  for (const auto &t : data) {
    printer(out, delimer, t);
    out << std::endl;
    ++i;
  }
  return std::forward<S>(out);
}

template <typename T> double mean(const T &v) {
  double mean = 0;
  for (auto &e : v) {
    mean += e;
  }
  return mean / v.size();
}
template <typename T> double delta(const T &v, double mean) {
  double square_delta_mean = 0;
  for (auto &e : v) {
    square_delta_mean += (e - mean) * (e - mean);
  }
  return std::sqrt(square_delta_mean / v.size() / (v.size() - 1)) *
         student_coef(v.size(), 0.98);
}

double compute_g(double t) {
  constexpr double h = 0.272;
  constexpr double v0 = 1.050;

  return 2. * (h - v0 * t) / (t * t);
}
double compute_delta_g(double t, double dt) {
  constexpr double h = 0.272;
  constexpr double dh = 0.001;
  constexpr double v0 = 1.050;
  constexpr double dv0 = 0.005;

  const double dg_dh = 2. / (t * t) * dh / 3.;
  const double dg_dv0 = -1. / t * dv0 / 3.;
  const double dg_dt = 2 * (v0 * t - 2. * h) / (t * t * t) * dt;
  return std::sqrt(dg_dh * dg_dh + dg_dv0 * dg_dv0 + dg_dt * dg_dt);
}

int main() {
  auto data = from_file("data_raw.csv", {"Al", "Lat", "St", "Tr", "Pl", "Sv"});

  for (auto &[name, measure] : data) {
    std::cout << name << " : ";
    for (auto &m : measure) {
      m /= 1000.;
      std::cout << m << " ";
    }
    std::cout << std::endl;
  }

  std::map<std::string, std::tuple<double, double, double, double>> calculated =
      {};
  for (auto &[name, measure] : data) {
    double t = mean(measure);
    double dt = delta(measure, t);
    double g = compute_g(t);
    double dg = compute_delta_g(t, dt);
    calculated[name] = {t * 1000, dt * 1000, g, dg};
  }
  for (auto &[name, measure] : data) {
    for (auto &m : measure) {
      m *= 1000.;
    }
    measure.push_back(std::get<0>(calculated[name]));
  }
  for (auto &[name, data] : calculated) {
    auto &[t, dt, g, dg] = data;
    std::cout << name << "\n\tt: " << t << "\n\tdt: " << dt << "\n\tg: " << g
              << "\n\tdg: " << dg << std::endl;
  }
  for (auto &[name, data] : calculated) {
    auto &[t, dt, g, dg] = data;
    std::cout << name << " t: (" << t << " +- " << dt << ") g: (" << g
              << "  << "
              << " "
                 "+- "
              << dg << ")" << std::endl;
  }
  auto zipped = std::ranges::views::zip(
      std::views::iota(1) | std::views::transform([](size_t i) {
        if (i == 31) {
          return std::string("mean");
        }
        return std::to_string(i);
      }),
      data["Al"], data["Lat"], data["St"], data["Tr"], data["Pl"], data["Sv"]);
  to_file("N;Al;Lat;St;Tr;Pl;Sv", zipped, std::ofstream("lab_table_1.csv"));

  return 0;
}
