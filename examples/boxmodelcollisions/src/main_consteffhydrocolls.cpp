/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: main_consteffhydrocolls.cpp
 * Project: src
 * Created Date: Tuesday 8th December 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * runs the CLEO super-droplet model (SDM) for 0-D box model using
 * Hydrodynamic kernel with a constant (same for all droplets) collision efficiency
 * After make/compiling, execute for example via:
 * ./src/consteffhydrocolls ../src/config/config.yaml
 */

#include "./main_impl.hpp"
#include "superdrops/collisions/coalescence.hpp"
#include "superdrops/collisions/consteffhydroprob.hpp"
#include "superdrops/terminalvelocity.hpp"

struct ConstEffHydroCreateMicrophysics {
  inline MicrophysicalProcess auto operator()(const Config& config, const Timesteps& tsteps) const {
    const double colleff = 0.5;  // (could instead be read in from config)
    const PairProbability auto prob = ConstEffHydroProb(RogersGKTerminalVelocity{}, colleff);
    const MicrophysicalProcess auto colls = CollCoal(tsteps.get_collstep(), &step2realtime, prob);
    return colls;
  }
};

int main(int argc, char* argv[]) {
  return generic_microphysics_main(argc, argv, ConstEffHydroCreateMicrophysics{});
}
