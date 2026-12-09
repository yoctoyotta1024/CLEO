/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_berryhydroprob.cpp
 * Project: collisions
 * Created Date: Wednesday 9th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * unit tests of the collision-coalescence probability according to the hydrodynamic kernel with
 * Berry 1967's parameterisation of the collision efficiency (BerryHydroProb). Expected values of
 * the collision efficiency are Berry 1967's Appendix formula evaluated independently. Two tests
 * also write data to "berry1967_fig9.csv" and "berry1967_collprob.csv" which
 * tests/test_berry1967.py plots to reproduce Fig. 9 of Berry 1967 and a colourmap of the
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
#include "superdrops/collisions/berryhydroprob.hpp"
#include "superdrops/terminalvelocity.hpp"

using collision_test_helpers::kernel_cgs;
using collision_test_helpers::kernel_si;
using collision_test_helpers::make_drop;
using collision_test_helpers::reldiff;
using collision_test_helpers::terminal_velocity_si;

/* returns Berry 1967's collision efficiency, E_c, for droplets with radii [micro-m] */
double berry_collision_efficiency(const double radius1_microns, const double radius2_microns) {
  const auto prob = BerryHydroProb(RogersGKTerminalVelocity{});
  return prob.collision_efficiency(make_drop(radius1_microns), make_drop(radius2_microns));
}

/* values of Berry 1967's collision efficiency, E_c = Y_c^2 * (R/(R+r))^2, from the Appendix
formula with the constants for Shafrir and Neiburger 1963, written out here (rather than computed)
as an independent check of the formula and its constants */
TEST(BerryHydroProb, CollisionEfficiencyValues) {
  const double values[][3] = {
      // {R [micro-m], r [micro-m], E_c}
      {20.0, 10.0, 1.057918744e-01},  {30.0, 15.0, 5.150020035e-01},
      {50.0, 25.0, 7.834678568e-01},  {100.0, 10.0, 6.792626012e-01},
      {100.0, 50.0, 9.294433978e-01}, {100.0, 95.0, 4.626123964e-01},
      {200.0, 20.0, 8.919137522e-01}, {1000.0, 100.0, 9.922286166e-01},
  };
  for (const auto& [R, r, eff] : values) {
    EXPECT_LT(reldiff(berry_collision_efficiency(R, r), eff), 1e-8)
        << "R = " << R << " micro-m, r = " << r << " micro-m";
  }
}

/* Y_c < 0 is set to zero (Berry 1967 Appendix), e.g. for small collectors and for droplets of
equal size (p = r/R = 1) */
TEST(BerryHydroProb, ZeroCollisionEfficiency) {
  EXPECT_EQ(berry_collision_efficiency(10.0, 5.0), 0.0);
  EXPECT_EQ(berry_collision_efficiency(15.0, 5.0), 0.0);
  EXPECT_EQ(berry_collision_efficiency(50.0, 50.0), 0.0);
  EXPECT_EQ(berry_collision_efficiency(1000.0, 1000.0), 0.0);
  EXPECT_EQ(berry_collision_efficiency(1000.0, 999.0), 0.0);
}

/* kernel is Berry 1967 eqn (9b): K = E_c * pi * (R + r)^2 * |v1 - v2| */
TEST(BerryHydroProb, KernelIsHydrodynamicKernelWithBerryEfficiency) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const auto prob = BerryHydroProb(terminalv);
  const double radii[][2] = {{20.0, 10.0}, {50.0, 5.0}, {100.0, 50.0}, {1000.0, 100.0}};
  for (const auto& [R, r] : radii) {
    const auto sumr = (R + r) * 1e-6;  // [m]
    const auto vdiff =
        std::abs(terminal_velocity_si(terminalv, R) - terminal_velocity_si(terminalv, r));
    const auto expected =
        berry_collision_efficiency(R, r) * std::numbers::pi * sumr * sumr * vdiff;  // [m^3 s^-1]
    EXPECT_LT(reldiff(kernel_si(prob, R, r), expected), 1e-10)
        << "R = " << R << " micro-m, r = " << r << " micro-m";
  }
}

TEST(BerryHydroProb, SymmetricInDroplets) {
  const auto prob = BerryHydroProb(RogersGKTerminalVelocity{});
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 30.0, 7.0), kernel_cgs(prob, 7.0, 30.0));
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 300.0, 70.0), kernel_cgs(prob, 70.0, 300.0));
}

TEST(BerryHydroProb, ScalesWithCoalescenceEfficiencyTimestepAndVolume) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const auto drop1 = make_drop(80.0);
  const auto drop2 = make_drop(20.0);
  const auto prob = BerryHydroProb(terminalv)(drop1, drop2, 1.0, 1.0);
  EXPECT_GT(prob, 0.0);
  EXPECT_DOUBLE_EQ(BerryHydroProb(terminalv, 1.0)(drop1, drop2, 1.0, 1.0), prob);
  EXPECT_DOUBLE_EQ(BerryHydroProb(terminalv, 0.5)(drop1, drop2, 1.0, 1.0), 0.5 * prob);
  EXPECT_DOUBLE_EQ(BerryHydroProb(terminalv)(drop1, drop2, 2.0, 4.0), 0.5 * prob);
}

/* writes kernel and collision efficiency for collector radii, r = 20, 25, 50, 100 and 200 micro-m
and collected radii, 4 micro-m <= rs <= r, to "berry1967_fig9.csv" for tests/test_berry1967.py
to plot Fig. 9 of Berry 1967. Terminal velocities are also written so that the kernel can be
checked independently */
TEST(BerryHydroProb, WriteFigure9Data) {
  const auto terminalv = RogersGKTerminalVelocity{};
  const auto prob = BerryHydroProb(terminalv);
  const auto filename = std::string{"berry1967_fig9.csv"};
  auto file = std::ofstream(filename);
  ASSERT_TRUE(file.is_open()) << "could not open " << filename;

  file << std::setprecision(12);
  file << "r_microns,rs_microns,Ec,v_r_m_per_s,v_rs_m_per_s,K_cm3_per_s\n";
  constexpr auto npoints = int{201};
  for (const auto r : {20.0, 25.0, 50.0, 100.0, 200.0}) {
    for (auto i = int{0}; i < npoints; ++i) {
      const auto rs = 4.0 * std::pow(r / 4.0, static_cast<double>(i) / (npoints - 1));
      file << r << "," << rs << "," << berry_collision_efficiency(r, rs) << ","
           << terminal_velocity_si(terminalv, r) << "," << terminal_velocity_si(terminalv, rs)
           << "," << kernel_cgs(prob, r, rs) << "\n";
    }
  }
  EXPECT_TRUE(file.good());
}

/* writes collision probability of pairs of droplets to "berry1967_collprob.csv" for
tests/test_berry1967.py to plot as a colourmap */
TEST(BerryHydroProb, WriteCollisionProbabilityData) {
  const auto prob = BerryHydroProb(RogersGKTerminalVelocity{});
  EXPECT_TRUE(
      collision_test_helpers::write_collision_probability_csv(prob, "berry1967_collprob.csv"));
}
