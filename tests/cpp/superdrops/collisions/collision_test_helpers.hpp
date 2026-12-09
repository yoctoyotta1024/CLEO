/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: collision_test_helpers.hpp
 * Project: collisions
 * Created Date: Wednesday 9th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * helper functions shared by the unit tests of the collision(-coalescence) probabilities, e.g.
 * to make droplets of a given radius, to evaluate a probability's kernel in SI or cgs units and
 * to write the collision probability of pairs of droplets to a .csv file for plotting
 */

#ifndef TESTS_CPP_SUPERDROPS_COLLISIONS_COLLISION_TEST_HELPERS_HPP_
#define TESTS_CPP_SUPERDROPS_COLLISIONS_COLLISION_TEST_HELPERS_HPP_

#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>

#include "cleoconstants.hpp"
#include "superdrops/superdrop.hpp"

namespace collision_test_helpers {

namespace dlc = dimless_constants;

/* returns a (pure water) super-droplet with radius [micro-m] */
inline Superdrop make_drop(const double radius_microns) {
  const auto radius = radius_microns * 1e-6 / dlc::R0;  // dimensionless radius
  const auto attrs = SuperdropAttrs(SoluteProperties{}, 1, radius, 0.0);
  return Superdrop(0, 0.0, 0.0, 0.0, attrs, Superdrop::IDType{0});
}

/* returns kernel [m^3 s^-1] of a probability for two droplets with radii [micro-m]. Since
prob_jk = K * delta_t/delta_vol, K = prob_jk for delta_t = 1 s and delta_vol = 1 m^3 */
template <typename Prob>
double kernel_si(const Prob& prob, const double radius1_microns, const double radius2_microns) {
  const auto drop1 = make_drop(radius1_microns);
  const auto drop2 = make_drop(radius2_microns);
  return prob(drop1, drop2, 1.0, 1.0);  // [m^3 s^-1]
}

/* returns kernel [cm^3 s^-1] of a probability for two droplets with radii [micro-m] */
template <typename Prob>
double kernel_cgs(const Prob& prob, const double radius1_microns, const double radius2_microns) {
  return kernel_si(prob, radius1_microns, radius2_microns) * 1e6;  // [cm^3 s^-1]
}

/* returns terminal velocity [m/s] of a droplet with radius [micro-m] */
template <typename TerminalVelocity>
double terminal_velocity_si(const TerminalVelocity& terminalv, const double radius_microns) {
  return terminalv(make_drop(radius_microns)) * dlc::W0;
}

/* relative difference of a from b */
inline double reldiff(const double a, const double b) { return std::abs(a - b) / std::abs(b); }

/* writes the collision probability, prob_jk, of pairs of droplets with radii 1 <= r1, r2 <= 1000
micro-m for delta_t = 1 s and delta_vol = 1 m^3 (i.e. the kernel [m^3 s^-1]) to a .csv file
for plotting as a colourmap. Returns true if file was written successfully. */
template <typename Prob>
bool write_collision_probability_csv(const Prob& prob, const std::string& filename) {
  auto file = std::ofstream(filename);
  if (!file.is_open()) {
    return false;
  }

  file << std::setprecision(12);
  file << "r1_microns,r2_microns,prob_jk\n";
  constexpr auto npoints = int{121};
  for (auto i = int{0}; i < npoints; ++i) {
    const auto r1 = std::pow(10.0, 3.0 * i / (npoints - 1));  // 1 to 1000 micro-m
    for (auto j = int{0}; j < npoints; ++j) {
      const auto r2 = std::pow(10.0, 3.0 * j / (npoints - 1));  // 1 to 1000 micro-m
      file << r1 << "," << r2 << "," << kernel_si(prob, r1, r2) << "\n";
    }
  }
  return file.good();
}

}  // namespace collision_test_helpers

#endif  // TESTS_CPP_SUPERDROPS_COLLISIONS_COLLISION_TEST_HELPERS_HPP_
