/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: consteffhydroprob.hpp
 * Project: collisions
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Probability of collision event between two (real) droplets using the hydrodynamic
 * (i.e. gravitational) kernel with a constant efficiency. Probability calculations
 * are contained in structures that satisfy the requirements
 * of the PairProbability concept (see collisions.hpp)
 */

#ifndef LIBS_SUPERDROPS_COLLISIONS_CONSTEFFHYDROPROB_HPP_
#define LIBS_SUPERDROPS_COLLISIONS_CONSTEFFHYDROPROB_HPP_

#include <Kokkos_Core.hpp>

#include "./hydrodynamicprob.hpp"
#include "superdrops/superdrop.hpp"
#include "superdrops/terminalvelocity.hpp"

/* Probability of collision of a pair of droplets according to the hydrodynamic
 * (i.e. gravitational) kernel with a constant efficiency, eff, i.e.
 * prob_jk = K(drop1, drop2) * delta_t/delta_vol, (see Shima 2009 eqn 3),
 * where K(drop1, drop2) = eff * pi * (r1 + r2)^2 * |v1 - v2| and v1 and v2 are the terminal
 * velocities of the droplets according to the TerminalVelocity formula. eff is the constant
 * (i.e. same for all droplets) collision-coalescence efficiency, eff = colleff * coaleff. More
 * simply eff can be viewed as the collision efficiency whereby coalescence efficiency
 * is assumed to be 1.0 or already incorporated into the collision efficiency
 */
template <VelocityFormula TerminalVelocity>
struct ConstEffHydroProb {
 private:
  HydrodynamicProb<TerminalVelocity> hydroprob; /**< hydrodynamic kernel probability */
  double eff;                                   /**< constant collision efficiency for all drops */

 public:
  ConstEffHydroProb(TerminalVelocity tv, const double eff) : hydroprob(tv), eff(eff) {}

  /* returns probability that a pair of droplets collide (and e.g. coalesce) according to the
   * hydrodynamic, i.e. gravitational, kernel with constant collision efficiency (same for all
   * droplets)
   */
  KOKKOS_FUNCTION
  double operator()(const Superdrop& drop1, const Superdrop& drop2, const double DELT,
                    const double VOLUME) const {
    return hydroprob(drop1, drop2, eff, DELT, VOLUME);
  }
};

#endif  // LIBS_SUPERDROPS_COLLISIONS_CONSTEFFHYDROPROB_HPP_
