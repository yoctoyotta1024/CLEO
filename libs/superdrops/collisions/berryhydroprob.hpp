/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: berryhydroprob.hpp
 * Project: collisions
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Probability of collision-coalescence event between two (real) droplets using the hydrodynamic
 * (i.e. gravitational) kernel with Berry 1967's parameterisation of the collision efficiency,
 * as in PySDM's "Hydrodynamic" collision kernel. Probability calculations are contained in
 * structures that satisfy the requirements of the PairProbability concept (see collisions.hpp)
 */

#ifndef LIBS_SUPERDROPS_COLLISIONS_BERRYHYDROPROB_HPP_
#define LIBS_SUPERDROPS_COLLISIONS_BERRYHYDROPROB_HPP_

#include <Kokkos_Core.hpp>

#include "../../cleoconstants.hpp"
#include "./hydrodynamicprob.hpp"
#include "superdrops/superdrop.hpp"
#include "superdrops/terminalvelocity.hpp"

namespace dlc = dimless_constants;

/* Probability of collision-coalescence of a pair of droplets according to the hydrodynamic
 * (i.e. gravitational) kernel with Berry 1967's parameterisation of the collision efficiency,
 * in form prob_jk = K(drop1, drop2) * delta_t/delta_vol, (see Shima 2009 eqn 3),
 * where K(drop1, drop2) = eff * pi * (R + r)^2 * |v1 - v2|;
 * eff = coaleff * collision_efficiency, R >= r are the radii of the larger and smaller
 * droplets, and v1 and v2 their terminal velocities according to the TerminalVelocity formula.
 * collision_efficiency = y^2 * (R/(R+r))^2, where y^2 is the 'collection efficiency' relative
 * to the collector's cross-section, pi * R^2. The linear collision efficiency y is
 * Berry 1967's parameterisation:
 * y = max(0, A + B*p + D/p^F + E/(1-p)^G),
 * where p = r/R, D = D1/R^D2, E = E1/R^E2, F = (F1/R)^Mf + F2, G = (G1/R)^Mg + G2 + G3*R,
 * with R in micro-m. y = 0 for p = 0 or p = 1. coaleff is a
 * constant coalescence efficiency (=1 by default).
 */
template <VelocityFormula TerminalVelocity>
struct BerryHydroProb {
 private:
  HydrodynamicProb<TerminalVelocity> hydroprob; /**< hydrodynamic kernel probability */
  double coaleff;                               /**< constant coalescence efficiency */

  /* returns Berry 1967's 'linear collision efficiency', y, for collector (larger) radius, R,
  and collected (smaller) radius, r, (both in micro-m). Formula given in Berry 1967 Appendix A
  */
  KOKKOS_FUNCTION
  double linear_efficiency(const double R, const double r) const {
    constexpr double A = 1.0;
    constexpr double B = 1.0;
    constexpr double D1 = -27.0;
    constexpr double D2 = 1.65;
    constexpr double E1 = -58.0;
    constexpr double E2 = 1.9;
    constexpr double F1 = 15.0;
    constexpr double F2 = 1.13;
    constexpr double G1 = 16.7;
    constexpr double G2 = 1.0;
    constexpr double G3 = 0.004;
    constexpr double Mf = 4.0;
    constexpr double Mg = 8.0;

    const auto p = double{r / R};
    const auto G = double{Kokkos::pow(G1 / R, Mg) + G2 + G3 * R};
    const auto F = double{Kokkos::pow(F1 / R, Mf) + F2};
    const auto pF = double{Kokkos::pow(p, F)};
    const auto Gp = double{Kokkos::pow(1.0 - p, G)};
    if (pF == 0.0 || Gp == 0.0) {
      return 0.0;  // D/p^F or E/(1-p)^G -> -infinity since D1, E1 < 0
    }

    const auto D = double{D1 / Kokkos::pow(R, D2)};
    const auto E = double{E1 / Kokkos::pow(R, E2)};
    return Kokkos::fmax(0.0, A + B * p + D / pF + E / Gp);
  }

 public:
  explicit BerryHydroProb(TerminalVelocity tv) : BerryHydroProb(tv, 1.0) {}

  BerryHydroProb(TerminalVelocity tv, const double coaleff) : hydroprob(tv), coaleff(coaleff) {}

  /* returns Berry 1967's collision efficiency, E_c = y^2 * (R/(R+r))^2, where
  y^2 is the 'collection efficiency', which is the collision efficiency
  relative to the collector's cross-section, pi * R^2, for a pair of droplets

  Equations derived from Berry 1967 equation (9a,b). We have the 'collection kernel',
  K(drop1, drop2) := eff * pi * (R + r)^2 * |v1 - v2|
                   = pi * R^2 y^2 |v1 - v2|;
  therefore eff = R^2 * y^2 / (R+r)^2; i.e. eff = y^2 * (R/(R+r))^2
  */
  KOKKOS_FUNCTION
  double collision_efficiency(const Superdrop& drop1, const Superdrop& drop2) const {
    constexpr double R0_microns = dlc::R0 * 1e6;  // conversion of radii to [micro-m]

    const auto R = double{Kokkos::fmax(drop1.get_radius(), drop2.get_radius())};
    const auto r = double{Kokkos::fmin(drop1.get_radius(), drop2.get_radius())};
    const auto Rfrac = double{R / (R + r)};

    const auto y = linear_efficiency(R * R0_microns, r * R0_microns);
    const auto eff_wrt_R = y * y;

    return eff_wrt_R * Rfrac * Rfrac;
  }

  /* returns probability that a pair of droplets collide and coalesce according to the
  hydrodynamic kernel with Berry 1967's collision efficiency. HydrodynamicProb kernel,
  K(drop1, drop2) := eff * pi * (R + r)^2 * |v1 - v2|, and from Berry 1967 equation (9a,b)
  we have the equivalent 'collection kernel', and its efficiency in terms
  of a 'linear collision efficiency'.
  */
  KOKKOS_FUNCTION
  double operator()(const Superdrop& drop1, const Superdrop& drop2, const double DELT,
                    const double VOLUME) const {
    const auto eff = double{coaleff * collision_efficiency(drop1, drop2)};
    return hydroprob(drop1, drop2, eff, DELT, VOLUME);
  }
};

#endif  // LIBS_SUPERDROPS_COLLISIONS_BERRYHYDROPROB_HPP_
