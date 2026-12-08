/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_long1974prob.cpp
 * Project: collisions
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * unit tests of the collision-coalescence probability according to Long 1974's piecewise
 * polynomial approximation to the hydrodynamic kernel (Long1974Prob). Expected values are
 * Long 1974 eqn (11a,b) evaluated independently in the paper's (cgs) units. One test also writes
 * the kernel for r/R = 0.5 to "long1974_fig9.csv" which tests/test_long1974_fig9.py plots to
 * reproduce Fig. 9 of Long 1974.
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>

#include "cleoconstants.hpp"
#include "superdrops/collisions/long1974prob.hpp"
#include "superdrops/collisions/simmelhydroprob.hpp"
#include "superdrops/superdrop.hpp"

namespace dlc = dimless_constants;

/* returns a (pure water) super-droplet with radius [micro-m] */
Superdrop make_drop(const double radius_microns) {
  const auto radius = radius_microns * 1e-6 / dlc::R0;  // dimensionless radius
  const auto attrs = SuperdropAttrs(SoluteProperties{}, 1, radius, 0.0);
  return Superdrop(0, 0.0, 0.0, 0.0, attrs, Superdrop::IDType{0});
}

/* returns kernel [cm^3 s^-1] of a probability for two droplets with radii [micro-m]. Since
prob_jk = K * delta_t/delta_vol, K = prob_jk for delta_t = 1 s and delta_vol = 1 m^3 */
template <typename Prob>
double kernel_cgs(const Prob& prob, const double radius1_microns, const double radius2_microns) {
  const auto drop1 = make_drop(radius1_microns);
  const auto drop2 = make_drop(radius2_microns);
  const auto kernel = prob(drop1, drop2, 1.0, 1.0);  // [m^3 s^-1]
  return kernel * 1e6;                               // [cm^3 s^-1]
}

/* Long 1974 eqn (11a,b): kernel [cm^3 s^-1] for droplets of volumes x, y [cm^3] where x is the
volume of the larger droplet, which has radius R [micro-m] */
double long1974_eqn11(const double radius1_microns, const double radius2_microns) {
  constexpr double pi = 3.14159265358979323846;
  const auto volume = [](const double r_microns) {
    const auto r_cm = r_microns * 1e-4;
    return 4.0 / 3.0 * pi * r_cm * r_cm * r_cm;
  };
  const auto R = std::fmax(radius1_microns, radius2_microns);
  const auto x = volume(radius1_microns);
  const auto y = volume(radius2_microns);
  if (R <= 50.0) {
    return 9.44e9 * (x * x + y * y);  // eqn (11a), for R <= 50 micro-m
  }
  return 5.78e3 * (x + y);  // eqn (11b), for R > 50 micro-m
}

/* relative difference of a from b */
double reldiff(const double a, const double b) { return std::abs(a - b) / std::abs(b); }

TEST(Long1974Prob, MatchesEquation11) {
  const auto prob = Long1974Prob();
  const double radii[][2] = {{10.0, 5.0},  {20.0, 10.0},  {30.0, 3.0},   {50.0, 25.0},
                             {60.0, 30.0}, {100.0, 50.0}, {400.0, 20.0}, {1000.0, 500.0}};
  for (const auto& [R, r] : radii) {
    EXPECT_LT(reldiff(kernel_cgs(prob, R, r), long1974_eqn11(R, r)), 1e-10)
        << "R = " << R << " micro-m, r = " << r << " micro-m";
  }
}

/* values of Long 1974 eqn (11a,b) for r/R = 0.5, as plotted in Fig. 9 of Long 1974, written
out here (rather than computed) as an independent check of the coefficients and units */
TEST(Long1974Prob, Figure9Values) {
  const auto prob = Long1974Prob();
  EXPECT_LT(reldiff(kernel_cgs(prob, 10.0, 5.0), 1.682219e-07), 1e-6);      // log10(K) = -6.77
  EXPECT_LT(reldiff(kernel_cgs(prob, 20.0, 10.0), 1.076620e-05), 1e-6);     // log10(K) = -4.97
  EXPECT_LT(reldiff(kernel_cgs(prob, 50.0, 25.0), 2.628468e-03), 1e-6);     // log10(K) = -2.58
  EXPECT_LT(reldiff(kernel_cgs(prob, 100.0, 50.0), 2.723761e-02), 1e-6);    // log10(K) = -1.56
  EXPECT_LT(reldiff(kernel_cgs(prob, 1000.0, 500.0), 2.723761e+01), 1e-6);  // log10(K) = 1.44
}

TEST(Long1974Prob, SymmetricInDroplets) {
  const auto prob = Long1974Prob();
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 30.0, 7.0), kernel_cgs(prob, 7.0, 30.0));
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 300.0, 70.0), kernel_cgs(prob, 70.0, 300.0));
}

TEST(Long1974Prob, ScalesWithCoalescenceEfficiencyTimestepAndVolume) {
  const auto drop1 = make_drop(80.0);
  const auto drop2 = make_drop(20.0);
  const auto prob = Long1974Prob()(drop1, drop2, 1.0, 1.0);
  EXPECT_DOUBLE_EQ(Long1974Prob(0.5)(drop1, drop2, 1.0, 1.0), 0.5 * prob);
  EXPECT_DOUBLE_EQ(Long1974Prob()(drop1, drop2, 2.0, 4.0), 0.5 * prob);
}

/* writes kernel for r/R = 0.5 and 10 <= R <= 1000 micro-m to "long1974_fig9.csv" for
tests/test_long1974_fig9.py to plot Fig. 9 of Long 1974. Long's "actual" kernel isn't available,
so Long's hydrodynamic kernel as approximated by Simmel et al. 2002 (SimmelHydroProb) is also
written as a stand-in for it */
TEST(Long1974Prob, WriteFigure9Data) {
  const auto long1974 = Long1974Prob();
  const auto simmel = SimmelHydroProb();
  const auto filename = std::string{"long1974_fig9.csv"};
  auto file = std::ofstream(filename);
  ASSERT_TRUE(file.is_open()) << "could not open " << filename;

  file << std::setprecision(12);
  file << "R_microns,r_microns,K_long1974_cm3_per_s,K_simmel_cm3_per_s\n";
  constexpr auto npoints = int{201};
  for (auto i = int{0}; i < npoints; ++i) {
    const auto R = std::pow(10.0, 1.0 + 2.0 * i / (npoints - 1));  // 10 to 1000 micro-m
    const auto r = 0.5 * R;
    file << R << "," << r << "," << kernel_cgs(long1974, R, r) << "," << kernel_cgs(simmel, R, r)
         << "\n";
  }
  EXPECT_TRUE(file.good());
}
