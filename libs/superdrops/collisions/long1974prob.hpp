/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: long1974prob.hpp
 * Project: collisions
 * Created Date: Monday 7th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Probability of collision-coalescence event between two (real) droplets using Long 1974's
 * piecewise polynomial approximation to the gravitational kernel (Long 1974, eqn 11), as
 * implemented in PySDM's "Long1974" collision kernel. Probability calculations are contained
 * in structures that satisfy the requirements of the PairProbability concept (see
 * collisions.hpp)
 */

#ifndef LIBS_SUPERDROPS_COLLISIONS_LONG1974PROB_HPP_
#define LIBS_SUPERDROPS_COLLISIONS_LONG1974PROB_HPP_

#include <Kokkos_Core.hpp>

#include "../../cleoconstants.hpp"
#include "superdrops/superdrop.hpp"

namespace dlc = dimless_constants;

/* Probability of collision-coalescence of a pair of droplets according to Long 1974's
polynomial kernel (eqn 11 of Long 1974), identical in form to PySDM's Long1974 kernel:
  K(R, r) = sq_coeff * (V^2 + v^2)    if R <= rlim,
  K(R, r) = lin_coeff * (V + v)       otherwise,
where R >= r are the droplet radii, V and v their volumes, and the default (dimensional)
coefficients are sq_coeff = 9.44e15 m^-3 s^-1, lin_coeff = 5.78e3 s^-1 and rlim = 50 micron.
Unlike HydrodynamicProb, this kernel contains no terminal velocities nor separate collision
efficiency; these are already folded into Long's polynomial fit. The kernel is multiplied by
a constant coalescence efficiency, coaleff (=1 by default). */
struct Long1974Prob {
 private:
  double coaleff; /**< constant coalescence efficiency */

 public:
  Long1974Prob() : coaleff(1.0) {}

  explicit Long1974Prob(const double coaleff) : coaleff(coaleff) {}

  /* returns probability that a pair of droplets collide and coalesce according to
  Long 1974's polynomial kernel. Probability is given by
  prob_jk = coaleff * K(drop1, drop2) * delta_t/delta_vol, (see Shima 2009 eqn 3).
  Note the kernel is symmetric in the two volumes, so only the radius threshold
  needs the larger of the two droplets. */
  KOKKOS_FUNCTION
  double operator()(const Superdrop& drop1, const Superdrop& drop2, const double DELT,
                    const double VOLUME) const {
    /* default coefficients as in Long 1974 eqn 11, radius-de-dimensionalised */
    constexpr double rlim = 5e-5 / dlc::R0;  // dimensionless radius threshold between 2 regimes
    constexpr double sq_const = 9.44e15 * dlc::R0 * dlc::R0 * dlc::R0 * dlc::R0 * dlc::R0 *
                                dlc::R0;  // R0-dimensionless sq_coeff * R0^6 [m^3 s^-1]
    constexpr double lin_const =
        5.78e3 * dlc::R0 * dlc::R0 * dlc::R0;  // R0-dimensionless lin_coeff * R0^3 [m^3 s^-1]

    /* dimensionless radius/volumes of droplets */
    const auto rbig = double{Kokkos::fmax(drop1.get_radius(), drop2.get_radius())};
    const auto vol1 = double{drop1.vol()};
    const auto vol2 = double{drop2.vol()};

    /* dimensional(!) time interval / volume [s m^-3] */
    const auto DELT_DELVOL = double{DELT / VOLUME};

    /* calculate Long 1974 Kernel [m^3 s^-1] */
    auto long_kernel = double{0.0};
    if (rbig <= rlim) {
      long_kernel = sq_const * (vol1 * vol1 + vol2 * vol2);  // small drops: ~ V^2 + v^2
    } else {
      long_kernel = lin_const * (vol1 + vol2);  // large drops: ~ V + v
    }

    /* calculate probability prob_jk analogous Shima 2009 eqn 3 */
    const auto prob_jk = coaleff * long_kernel * DELT_DELVOL;

    return prob_jk;
  }
};

#endif  // LIBS_SUPERDROPS_COLLISIONS_LONG1974PROB_HPP_
