/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_consteffhydroprob.cpp
 * Project: collisions
 * Created Date: Wednesday 9th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * unit tests of the collision probability according to the hydrodynamic kernel with a constant
 * collision efficiency (ConstEffHydroProb). With an efficiency of 1 this kernel is the
 * "geometric sweep-out" kernel of Berry 1967 (E_c = 1). Two tests also write data to
 * "consteffhydro_berry1967_fig4.csv" and "consteffhydro_collprob.csv" which
 * tests/test_consteffhydro.py plots to reproduce Fig. 4 of Berry 1967 and a colourmap of the
 * collision probability for pairs of droplets.
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <string>

#include "./collision_test_helpers.hpp"
#include "superdrops/collisions/consteffhydroprob.hpp"
#include "superdrops/terminalvelocity.hpp"

using collision_test_helpers::kernel_cgs;
using collision_test_helpers::kernel_si;
using collision_test_helpers::make_drop;
using collision_test_helpers::reldiff;
using collision_test_helpers::terminal_velocity_si;

/* kernel is K = eff * pi * (R + r)^2 * |v1 - v2| (e.g. Berry 1967 eqn (9b) with E_c = eff) */
TEST(ConstEffHydroProb, KernelIsHydrodynamicKernelWithConstantEfficiency) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const double radii[][2] = {{10.0, 5.0}, {50.0, 5.0}, {100.0, 50.0}, {1000.0, 100.0}};
  for (const auto eff : {1.0, 0.5, 0.01}) {
    const auto prob = ConstEffHydroProb(terminalv, eff);
    for (const auto& [R, r] : radii) {
      const auto sumr = (R + r) * 1e-6;  // [m]
      const auto vdiff =
          std::abs(terminal_velocity_si(terminalv, R) - terminal_velocity_si(terminalv, r));
      const auto expected = eff * std::numbers::pi * sumr * sumr * vdiff;  // [m^3 s^-1]
      EXPECT_LT(reldiff(kernel_si(prob, R, r), expected), 1e-10)
          << "eff = " << eff << ", R = " << R << " micro-m, r = " << r << " micro-m";
    }
  }
}

/* kernel is zero for droplets of equal size (since |v1 - v2| = 0) */
TEST(ConstEffHydroProb, ZeroForEqualRadii) {
  const auto prob = ConstEffHydroProb(RogersGKTerminalVelocity{}, 1.0);
  EXPECT_EQ(kernel_si(prob, 10.0, 10.0), 0.0);
  EXPECT_EQ(kernel_si(prob, 1000.0, 1000.0), 0.0);
}

TEST(ConstEffHydroProb, SymmetricInDroplets) {
  const auto prob = ConstEffHydroProb(RogersGKTerminalVelocity{}, 0.5);
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 30.0, 7.0), kernel_cgs(prob, 7.0, 30.0));
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 300.0, 70.0), kernel_cgs(prob, 70.0, 300.0));
}

TEST(ConstEffHydroProb, ScalesWithCollisionEfficiencyTimestepAndVolume) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const auto drop1 = make_drop(80.0);
  const auto drop2 = make_drop(20.0);
  const auto prob = ConstEffHydroProb(terminalv, 1.0)(drop1, drop2, 1.0, 1.0);
  EXPECT_GT(prob, 0.0);
  EXPECT_DOUBLE_EQ(ConstEffHydroProb(terminalv, 0.5)(drop1, drop2, 1.0, 1.0), 0.5 * prob);
  EXPECT_DOUBLE_EQ(ConstEffHydroProb(terminalv, 1.0)(drop1, drop2, 2.0, 4.0), 0.5 * prob);
  EXPECT_EQ(ConstEffHydroProb(terminalv, 0.0)(drop1, drop2, 1.0, 1.0), 0.0);
}

/* writes kernel with efficiency = 1 for collector radii, r = 12.5, 25, 50, 100 and 200 micro-m and
collected radii, 4 micro-m <= rs <= r, to "consteffhydro_berry1967_fig4.csv" for
tests/test_consteffhydro.py to plot Fig. 4 of Berry 1967 (geometric sweep-out, E_c = 1).
Terminal velocities are also written so that the kernel can be checked independently */
TEST(ConstEffHydroProb, WriteBerry1967Figure4Data) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const auto prob = ConstEffHydroProb(terminalv, 1.0);
  const auto filename = std::string{"consteffhydro_berry1967_fig4.csv"};
  auto file = std::ofstream(filename);
  ASSERT_TRUE(file.is_open()) << "could not open " << filename;

  file << std::setprecision(12);
  file << "r_microns,rs_microns,v_r_m_per_s,v_rs_m_per_s,K_cm3_per_s\n";
  constexpr auto npoints = int{201};
  for (const auto r : {12.5, 25.0, 50.0, 100.0, 200.0}) {
    for (auto i = int{0}; i < npoints; ++i) {
      const auto rs = 4.0 * std::pow(r / 4.0, static_cast<double>(i) / (npoints - 1));
      file << r << "," << rs << "," << terminal_velocity_si(terminalv, r) << ","
           << terminal_velocity_si(terminalv, rs) << "," << kernel_cgs(prob, r, rs) << "\n";
    }
  }
  EXPECT_TRUE(file.good());
}

/* writes collision probability of pairs of droplets with efficiency = 1 to
"consteffhydro_collprob.csv" for tests/test_consteffhydro.py to plot as a colourmap */
TEST(ConstEffHydroProb, WriteCollisionProbabilityData) {
  const auto prob = ConstEffHydroProb(RogersGKTerminalVelocity{}, 1.0);
  EXPECT_TRUE(
      collision_test_helpers::write_collision_probability_csv(prob, "consteffhydro_collprob.csv"));
}
