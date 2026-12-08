/*
 * Copyright (c) 2024 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: main_simmelcolls.cpp
 * Project: src
 * Created Date: Thursday 12th October 2023
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * runs the CLEO super-droplet model (SDM) for 0-D box model with
 * Long's hydrodynamic kernel according to Simmel et al. 2002
 * After make/compiling, execute for example via:
 * ./src/simmelcolls ../src/config/config.yaml
 */

#include "./main_impl.hpp"
#include "superdrops/collisions/coalescence.hpp"
#include "superdrops/collisions/simmelhydroprob.hpp"

struct SimmelHydroCreateMicrophysics {
  inline MicrophysicalProcess auto operator()(const Config& config, const Timesteps& tsteps) const {
    const PairProbability auto prob = SimmelHydroProb();  // assumes coaleff = 1.0
    const MicrophysicalProcess auto colls = CollCoal(tsteps.get_collstep(), &step2realtime, prob);
    return colls;
  }
};

int main(int argc, char* argv[]) {
  return generic_microphysics_main(argc, argv, SimmelHydroCreateMicrophysics{});
}
