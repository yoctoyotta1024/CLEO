/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: main_berrycolls.cpp
 * Project: src
 * Created Date: Wednesday 9th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * runs the CLEO super-droplet model (SDM) for 0-D box model with the hydrodynamic
 * kernel using Berry 1967's parameterisation of the collision efficiency
 * After make/compiling, execute for example via:
 * ./src/berrycolls ../src/config/config.yaml
 */

#include "./main_impl.hpp"
#include "superdrops/collisions/berryhydroprob.hpp"
#include "superdrops/collisions/coalescence.hpp"
#include "superdrops/terminalvelocity.hpp"

struct BerryHydroCreateMicrophysics {
  inline MicrophysicalProcess auto operator()(const Config& config, const Timesteps& tsteps) const {
    const PairProbability auto prob =
        BerryHydroProb(RogersGKTerminalVelocity{});  // assumes coaleff = 1.0
    const MicrophysicalProcess auto colls = CollCoal(tsteps.get_collstep(), &step2realtime, prob);
    return colls;
  }
};

int main(int argc, char* argv[]) {
  return generic_microphysics_main(argc, argv, BerryHydroCreateMicrophysics{});
}
