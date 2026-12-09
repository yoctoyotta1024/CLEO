/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_simmelhydroprob.cpp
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
 * Long's collision efficiency and terminal velocities as given by Simmel et al. 2002 (eqns (12),
 * (13) and (14) and Table 2) (SimmelHydroProb). Expected values are Simmel et al. 2002's formulae
 * evaluated independently. Three tests also write data to "simmel2002_terminalvelocity.csv",
 * "simmel2002_kernel.csv" and "simmel2002_collprob.csv" which tests/test_simmel2002.py plots,
 * i.e. the terminal velocity, the kernel for the same collectors as Fig. 9 of Berry 1967 and a
 * colourmap of the collision probability for pairs of droplets.
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <string>

#include "./collision_test_helpers.hpp"
#include "superdrops/collisions/simmelhydroprob.hpp"
#include "superdrops/terminalvelocity.hpp"

using collision_test_helpers::kernel_cgs;
using collision_test_helpers::kernel_si;
using collision_test_helpers::make_drop;
using collision_test_helpers::reldiff;
using collision_test_helpers::terminal_velocity_si;

/* returns the collision efficiency of SimmelHydroProb (with coaleff = 1) for droplets with radii
[micro-m], i.e. K / (pi * (R + r)^2 * |v1 - v2|) using Simmel et al. 2002's terminal velocities */
double simmel_collision_efficiency(const double radius1_microns, const double radius2_microns) {
  const auto terminalv = SimmelTerminalVelocity{};
  const auto sumr = (radius1_microns + radius2_microns) * 1e-6;  // [m]
  const auto vdiff = std::abs(terminal_velocity_si(terminalv, radius1_microns) -
                              terminal_velocity_si(terminalv, radius2_microns));
  const auto kernel = kernel_si(SimmelHydroProb(), radius1_microns, radius2_microns);
  return kernel / (std::numbers::pi * sumr * sumr * vdiff);
}

/* values of the terminal velocity from Simmel et al. 2002 eqn (14) and Table 2, v = alpha * x^beta
for droplet mass, x [g], written out here (rather than computed) as an independent check */
TEST(SimmelHydroProb, TerminalVelocityValues) {
  const auto terminalv = SimmelTerminalVelocity{};
  const double values[][2] = {
      // {radius [micro-m], v [m/s]}
      {1.0, 1.188565309e-04},    {10.0, 1.188565309e-02},   {50.0, 2.971413271e-01},
      {67.0, 5.335469670e-01},   {68.0, 5.435858786e-01},   {100.0, 7.993909979e-01},
      {500.0, 3.996954990e+00},  {755.0, 6.035402034e+00},  {756.0, 6.044495131e+00},
      {1000.0, 6.951829856e+00}, {1738.0, 9.164821703e+00}, {1739.0, 9.170000000e+00},
      {2000.0, 9.170000000e+00},
  };
  for (const auto& [radius, v] : values) {
    EXPECT_LT(reldiff(terminal_velocity_si(terminalv, radius), v), 1e-8)
        << "radius = " << radius << " micro-m";
  }
}

/* values of Long's collision efficiency from Simmel et al. 2002 eqn (13), E = 1 for R >= 50
micro-m, otherwise E = max(4.5e4 * R^2 * (1 - 3e-4/r), 1e-3) for R and r in [cm], written out
here (rather than computed) as an independent check. (R = 50 micro-m is avoided because the
radius of a droplet made with R = 50 micro-m may be rounded to just below the threshold) */
TEST(SimmelHydroProb, CollisionEfficiencyValues) {
  const double values[][3] = {
      // {R [micro-m], r [micro-m], E}
      {10.0, 5.0, 1.8e-02},   {20.0, 10.0, 1.26e-01}, {30.0, 3.0, 1.0e-03},
      {30.0, 15.0, 3.24e-01}, {40.0, 2.0, 1.0e-03},   {49.0, 20.0, 9.183825e-01},
      {51.0, 5.0, 1.0},       {100.0, 50.0, 1.0},     {1000.0, 2.0, 1.0},
  };
  for (const auto& [R, r, eff] : values) {
    EXPECT_LT(reldiff(simmel_collision_efficiency(R, r), eff), 1e-8)
        << "R = " << R << " micro-m, r = " << r << " micro-m";
  }
}

/* kernel is zero for droplets of equal size (since |v1 - v2| = 0) */
TEST(SimmelHydroProb, ZeroForEqualRadii) {
  EXPECT_EQ(kernel_si(SimmelHydroProb(), 10.0, 10.0), 0.0);
  EXPECT_EQ(kernel_si(SimmelHydroProb(), 1000.0, 1000.0), 0.0);
}

TEST(SimmelHydroProb, SymmetricInDroplets) {
  const auto prob = SimmelHydroProb();
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 30.0, 7.0), kernel_cgs(prob, 7.0, 30.0));
  EXPECT_DOUBLE_EQ(kernel_cgs(prob, 300.0, 70.0), kernel_cgs(prob, 70.0, 300.0));
}

TEST(SimmelHydroProb, ScalesWithCoalescenceEfficiencyTimestepAndVolume) {
  const auto drop1 = make_drop(80.0);
  const auto drop2 = make_drop(20.0);
  const auto prob = SimmelHydroProb()(drop1, drop2, 1.0, 1.0);
  EXPECT_GT(prob, 0.0);
  EXPECT_DOUBLE_EQ(SimmelHydroProb(1.0)(drop1, drop2, 1.0, 1.0), prob);
  EXPECT_DOUBLE_EQ(SimmelHydroProb(0.5)(drop1, drop2, 1.0, 1.0), 0.5 * prob);
  EXPECT_DOUBLE_EQ(SimmelHydroProb()(drop1, drop2, 2.0, 4.0), 0.5 * prob);
}

/* writes the terminal velocity of Simmel et al. 2002 and, for comparison, of Rogers et al. 1993
(an approximation to Gunn and Kinzer 1949) for 1 micro-m <= radius <= 3 mm to
"simmel2002_terminalvelocity.csv" for tests/test_simmel2002.py to plot */
TEST(SimmelHydroProb, WriteTerminalVelocityData) {
  const auto simmel = SimmelTerminalVelocity{};
  const auto rogers = RogersGKTerminalVelocity{};
  const auto filename = std::string{"simmel2002_terminalvelocity.csv"};
  auto file = std::ofstream(filename);
  ASSERT_TRUE(file.is_open()) << "could not open " << filename;

  file << std::setprecision(12);
  file << "radius_microns,v_simmel_m_per_s,v_rogersgk_m_per_s\n";
  constexpr auto npoints = int{401};
  for (auto i = int{0}; i < npoints; ++i) {
    const auto radius = std::pow(3000.0, static_cast<double>(i) / (npoints - 1));
    file << radius << "," << terminal_velocity_si(simmel, radius) << ","
         << terminal_velocity_si(rogers, radius) << "\n";
  }
  EXPECT_TRUE(file.good());
}

/* writes kernel and collision efficiency for collector radii, r = 20, 25, 50, 100 and 200 micro-m
and collected radii, 4 micro-m <= rs <= r, (as in Fig. 9 of Berry 1967) to "simmel2002_kernel.csv"
for tests/test_simmel2002.py to plot. Terminal velocities are also written so that the kernel can
be checked independently */
TEST(SimmelHydroProb, WriteKernelData) {
  const auto terminalv = SimmelTerminalVelocity{};
  const auto prob = SimmelHydroProb();
  const auto filename = std::string{"simmel2002_kernel.csv"};
  auto file = std::ofstream(filename);
  ASSERT_TRUE(file.is_open()) << "could not open " << filename;

  file << std::setprecision(12);
  file << "r_microns,rs_microns,v_r_m_per_s,v_rs_m_per_s,K_cm3_per_s\n";
  constexpr auto npoints = int{201};
  for (const auto r : {20.0, 25.0, 50.0, 100.0, 200.0}) {
    for (auto i = int{0}; i < npoints; ++i) {
      const auto rs = 4.0 * std::pow(r / 4.0, static_cast<double>(i) / (npoints - 1));
      file << r << "," << rs << "," << terminal_velocity_si(terminalv, r) << ","
           << terminal_velocity_si(terminalv, rs) << "," << kernel_cgs(prob, r, rs) << "\n";
    }
  }
  EXPECT_TRUE(file.good());
}

/* writes collision probability of pairs of droplets to "simmel2002_collprob.csv" for
tests/test_simmel2002.py to plot as a colourmap */
TEST(SimmelHydroProb, WriteCollisionProbabilityData) {
  EXPECT_TRUE(collision_test_helpers::write_collision_probability_csv(SimmelHydroProb(),
                                                                      "simmel2002_collprob.csv"));
}
