/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: main_long1974colls.cpp
 * Project: src
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * runs the CLEO super-droplet model (SDM) for 0-D box model with Long 1974's
 * piecewise polynomial approximation to the hydrodynamic kernel (Long 1974, eqn 11)
 * After make/compiling, execute for example via:
 * ./src/long1974colls ../src/config/config.yaml
 */

#include "./main_impl.hpp"
#include "superdrops/collisions/coalescence.hpp"
#include "superdrops/collisions/long1974prob.hpp"

struct Long1974CreateMicrophysics {
  inline MicrophysicalProcess auto operator()(const Config& config, const Timesteps& tsteps) const {
    const PairProbability auto prob = Long1974Prob(config.get_coalescence().constcoaleff.coaleff);
    const MicrophysicalProcess auto colls = CollCoal(tsteps.get_collstep(), &step2realtime, prob);
    return colls;
  }
};

int main(int argc, char* argv[]) {
  return generic_microphysics_main(argc, argv, Long1974CreateMicrophysics{});
}
