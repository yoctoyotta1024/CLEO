/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: optional_collision_prob.hpp
 * Project: cleo_python_bindings
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Different options for the probability of collision-coalescence combined into one struct
 * which satisfies the PairProbability concept (see collisions.hpp), so that the collision
 * kernel of the python bindings can be chosen at run time (i.e. from the config file).
 */

#ifndef LIBS_CLEO_PYTHON_BINDINGS_OPTIONAL_COLLISION_PROB_HPP_
#define LIBS_CLEO_PYTHON_BINDINGS_OPTIONAL_COLLISION_PROB_HPP_

#include <Kokkos_Core.hpp>
#include <stdexcept>
#include <string>

#include "superdrops/collisions/berryhydroprob.hpp"
#include "superdrops/collisions/consteffhydroprob.hpp"
#include "superdrops/collisions/long1974prob.hpp"
#include "superdrops/collisions/simmelhydroprob.hpp"
#include "superdrops/superdrop.hpp"
#include "superdrops/terminalvelocity.hpp"

/**
 * @brief Different options for the probability of collision-coalescence combined into one
 * struct.
 *
 * The kernel used is chosen at run time from:
 * - "simmel2002": SimmelHydroProb, i.e. Long's hydrodynamic kernel according to Simmel et al. 2002
 * - "long1974": Long1974Prob, i.e. Long 1974's polynomial kernel
 * - "consteffhydro": ConstEffHydroProb, i.e. the hydrodynamic kernel with a constant collision
 *   efficiency and Rogers et al. 1993 / Gunn–Kinzer terminal velocities
 * - "berry1967": BerryHydroProb, i.e. the hydrodynamic kernel with Berry 1967's collection
 *   efficiency (as in PySDM's "Hydrodynamic" kernel) and Rogers et al. 1993 / Gunn–Kinzer
 *   terminal velocities
 *
 */
class OptionalCollisionProb {
 private:
  int kernel;                                                /**< which kernel to use */
  SimmelHydroProb simmel2002;                                /**< kernel = 0; "simmel2002" */
  Long1974Prob long1974;                                     /**< kernel = 1; "long1974" */
  ConstEffHydroProb<RogersGKTerminalVelocity> consteffhydro; /**< kernel = 2; "consteffhydro" */
  BerryHydroProb<RogersGKTerminalVelocity> berry1967;        /**< kernel = 3; "berry1967" */

  /**
   * @brief Returns integer for the kernel option corresponding to a name, e.g. from a config file.
   *
   * @param name The name of the kernel, either "simmel2002", "long1974",
   * "consteffhydro" or "berry1967".
   * @return integer for the kernel option.
   */
  int get_optional_collision_prob_kernel_from_name(const std::string& name) {
    if (name == "simmel2002") {
      return 0;
    } else if (name == "long1974") {
      return 1;
    } else if (name == "consteffhydro") {
      return 2;
    } else if (name == "berry1967") {
      return 3;
    }
    throw std::invalid_argument(
        "collision kernel '" + name +
        "' not recognised, please choose from: simmel2002, long1974, consteffhydro, berry1967");
  }

 public:
  /* default OptionalCollisionProb is SimmelHydroProb */
  OptionalCollisionProb() : OptionalCollisionProb("simmel2002", 0.0) {}

  /**
   * @param kernel_name The name of the kernel to use (see
   * get_optional_collision_prob_kernel_from_name).
   * @param colleff The constant collision efficiency (only used by "consteffhydro" kernel).
   */
  OptionalCollisionProb(const std::string& kernel_name, const double colleff)
      : kernel(get_optional_collision_prob_kernel_from_name(kernel_name)),
        simmel2002(),
        long1974(),
        consteffhydro(RogersGKTerminalVelocity{}, colleff),
        berry1967(RogersGKTerminalVelocity{}) {}

  /**
   * @brief Returns the probability of collision-coalescence of a pair of droplets according
   * to the chosen kernel.
   */
  KOKKOS_INLINE_FUNCTION
  double operator()(const Superdrop& drop1, const Superdrop& drop2, const double DELT,
                    const double VOLUME) const {
    switch (kernel) {
      case 1:
        return long1974(drop1, drop2, DELT, VOLUME);
      case 2:
        return consteffhydro(drop1, drop2, DELT, VOLUME);
      case 3:
        return berry1967(drop1, drop2, DELT, VOLUME);
      case 0:
      default:
        return simmel2002(drop1, drop2, DELT, VOLUME);
    }
  }
};

#endif  // LIBS_CLEO_PYTHON_BINDINGS_OPTIONAL_COLLISION_PROB_HPP_
