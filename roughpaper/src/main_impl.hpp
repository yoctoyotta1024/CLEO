/*
 * Copyright (c) 2024 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: main_impl.hpp
 * Project: src
 * Created Date: Monday 29th January 2024
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Header file for main.cpp to run the CLEO super-droplet model (SDM).
 */

#ifndef ROUGHPAPER_SRC_MAIN_IMPL_HPP_
#define ROUGHPAPER_SRC_MAIN_IMPL_HPP_

#include <Kokkos_Core.hpp>
#include <cmath>
#include <concepts>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "configuration/communicator.hpp"
#include "configuration/config.hpp"
#include "coupled_dynamics/coupldyn_fromfile/fromfile_cartesian_dynamics.hpp"
#include "coupled_dynamics/coupldyn_fromfile/fromfilecomms.hpp"
#include "gridboxes/boundary_conditions.hpp"
#include "gridboxes/gridboxmaps.hpp"
#include "grids/cartesiandomain/cartesianmaps.hpp"
#include "grids/cartesiandomain/createcartesianmaps.hpp"
#include "grids/cartesiandomain/movement/add_supers_to_domain.hpp"
#include "grids/cartesiandomain/movement/cartesian_motion.hpp"
#include "grids/cartesiandomain/movement/cartesian_movement.hpp"
#include "initialise/init_all_supers_from_binary.hpp"
#include "initialise/init_supers_from_binary.hpp"
#include "initialise/initgbxsnull.hpp"
#include "initialise/initialconditions.hpp"
#include "initialise/timesteps.hpp"
// #include "observers/collect_data_for_null_dataset.hpp"
#include "observers/collect_data_for_simple_dataset.hpp"
#include "observers/gbxindex_observer.hpp"
#include "observers/mass_mixing_ratio_observers.hpp"
#include "observers/massmoments_observer.hpp"
#include "observers/nsupers_observer.hpp"
#include "observers/observers.hpp"
#include "observers/sdmmonitor/monitor_condensation_observer.hpp"
#include "observers/sdmmonitor/monitor_massmoments_change_observer.hpp"
#include "observers/sdmmonitor/monitor_precipitation_observer.hpp"
#include "observers/state_observer.hpp"
#include "observers/streamout_observer.hpp"
#include "observers/superdrops_observer.hpp"
#include "observers/time_observer.hpp"
#include "observers/totnsupers_observer.hpp"
#include "runcleo/coupleddynamics.hpp"
#include "runcleo/couplingcomms.hpp"
#include "runcleo/runcleo.hpp"
#include "runcleo/sdmmethods.hpp"
#include "superdrops/collisions/berryhydroprob.hpp"
#include "superdrops/collisions/breakup.hpp"
#include "superdrops/collisions/breakup_nfrags.hpp"
#include "superdrops/collisions/coalbure.hpp"
#include "superdrops/collisions/coalbure_flag.hpp"
#include "superdrops/collisions/coalescence.hpp"
#include "superdrops/collisions/consteffhydroprob.hpp"
#include "superdrops/collisions/constprob.hpp"
#include "superdrops/collisions/golovinprob.hpp"
#include "superdrops/collisions/long1974prob.hpp"
#include "superdrops/collisions/lowlistprob.hpp"
#include "superdrops/collisions/simmelhydroprob.hpp"
#include "superdrops/condensation.hpp"
#include "superdrops/microphysicalprocess.hpp"
#include "superdrops/motion.hpp"
#include "superdrops/terminalvelocity.hpp"
#include "zarr/fsstore.hpp"
#include "zarr/null_dataset.hpp"
#include "zarr/nullstore.hpp"
#include "zarr/simple_dataset.hpp"

inline CoupledDynamics auto create_coupldyn(const Config& config, const CartesianMaps& gbxmaps,
                                            const unsigned int couplstep,
                                            const unsigned int t_end) {
  const auto h_ndims = gbxmaps.get_global_ndims_hostcopy();
  const std::array<size_t, 3> ndims({h_ndims(0), h_ndims(1), h_ndims(2)});

  const auto nsteps = (unsigned int)(std::ceil(t_end / couplstep) + 1);

  return FromFileDynamics(config.get_fromfiledynamics(), couplstep, ndims, nsteps);
}

template <GridboxMaps GbxMaps>
inline InitialConditions auto create_initconds(const Config& config, const GbxMaps& gbxmaps) {
  // const auto initsupers = InitAllSupersFromBinary(config.get_initsupersfrombinary());
  const auto initsupers = InitSupersFromBinary(config.get_initsupersfrombinary(), gbxmaps);
  const auto initgbxs = InitGbxsNull(gbxmaps.get_local_ngridboxes_hostcopy());

  return InitConds(initsupers, initgbxs);
}

inline GridboxMaps auto create_gbxmaps(const Config& config) {
  const auto gbxmaps = create_cartesian_maps(config.get_ngbxs(), config.get_nspacedims(),
                                             config.get_grid_filename());
  return gbxmaps;
}

inline Motion<CartesianMaps> auto create_motion(const unsigned int motionstep) {
  // const auto terminalv = NullTerminalVelocity{};
  // const auto terminalv = RogersYauTerminalVelocity{};
  // const auto terminalv = SimmelTerminalVelocity{};
  const auto terminalv = RogersGKTerminalVelocity{};

  return CartesianMotion(motionstep, &step2dimlesstime, terminalv);

  // return NullMotion{};
}

inline BoundaryConditions<CartesianMaps> auto create_boundary_conditions(const Config& config) {
  // return AddSupersToDomain(config.get_addsuperstodomain());
  return NullBoundaryConditions{};
}

template <GridboxMaps GbxMaps>
inline auto create_movement(const Config& config, const Timesteps& tsteps, const GbxMaps& gbxmaps) {
  const Motion<CartesianMaps> auto motion = create_motion(tsteps.get_motionstep());
  const BoundaryConditions<CartesianMaps> auto boundary_conditions =
      create_boundary_conditions(config);
  const auto movement = cartesian_movement(gbxmaps, motion, boundary_conditions);
  return movement;
}

inline MicrophysicalProcess auto config_condensation(const Config& config,
                                                     const Timesteps& tsteps) {
  const auto c = config.get_condensation();

  return Condensation(tsteps.get_condstep(), &step2dimlesstime, c.do_alter_thermo, c.maxniters,
                      c.rtol, c.atol, c.MINSUBTSTEP, &realtime2dimless);
}

/* examples of possible configurations for collision-coalescence */
inline MicrophysicalProcess auto config_collisions(const Config& config, const Timesteps& tsteps) {
  // const PairProbability auto coalprob = GolovinProb();
  // const PairProbability auto coalprob = LowListCoalProb(RogersGKTerminalVelocity{});
  // const PairProbability auto coalprob = SimmelHydroProb();  // assumes coaleff = 1.0
  // const PairProbability auto coalprob =
  //     SimmelHydroProb(config.get_coalescence().constcoaleff.coaleff);
  // const PairProbability auto coalprob =
  //     ConstEffHydroProb(RogersGKTerminalVelocity{},
  //     config.get_collisions().constcolleff.colleff);
  // const PairProbability auto coalprob =
  // Long1974Prob(config.get_coalescence().constcoaleff.coaleff);
  const PairProbability auto coalprob =
      BerryHydroProb(RogersGKTerminalVelocity{}, config.get_coalescence().constcoaleff.coaleff);

  const MicrophysicalProcess auto coal = CollCoal(tsteps.get_collstep(), &step2realtime, coalprob);

  // const auto seed = config.get_collisions().seed;
  // const MicrophysicalProcess auto coal =
  //     CollCoal(tsteps.get_collstep(), &step2realtime, coalprob, seed);

  return coal;
}

// /* examples of possible configurations for coalescence, rebound and breakup */
// inline MicrophysicalProcess auto config_collisions(const Config& config, const Timesteps& tsteps)
// {
//   const PairProbability auto collprob = SimmelHydroProb();

//   const NFragments auto nfrags = ConstNFrags(config.get_breakup().constnfrags.nfrags);
//   // const NFragments auto nfrags = CollisionKineticEnergyNFrags(RogersGKTerminalVelocity{});

//   const CoalBuReFlag auto coalbure_flag = TSCoalBuReFlag(RogersGKTerminalVelocity{});
//   // const CoalBuReFlag auto coalbure_flag = SUCoalBuReFlag(RogersGKTerminalVelocity{});
//   // const CoalBuReFlag auto coalbure_flag = StraubCoalBuReFlag(RogersGKTerminalVelocity{});
//   // const CoalBuReFlag auto coalbure_flag =
//   //     ConstCoalBuReFlag{config.get_coalescence().constcoaleff.coaleff};

//   const MicrophysicalProcess auto colls =
//       CoalBuRe(tsteps.get_collstep(), &step2realtime, collprob, nfrags, coalbure_flag);
//   return colls;
// }

// /* examples of possible configurations for coalescence and breakup seperately */
// inline MicrophysicalProcess auto config_collisions(const Config& config, const Timesteps& tsteps)
// {
//   const PairProbability auto buprob = LowListBuProb(RogersGKTerminalVelocity{});
//   const NFragments auto nfrags = ConstNFrags(config.get_breakup().constnfrags.nfrags);
//   const MicrophysicalProcess auto bu =
//       CollBu(tsteps.get_collstep(), &step2realtime, buprob, nfrags);

//   const PairProbability auto coalprob = LowListCoalProb(RogersGKTerminalVelocity{});
//   const MicrophysicalProcess auto coal = CollCoal(tsteps.get_collstep(), &step2realtime,
//   coalprob);

//   return coal >> bu;
// }

inline MicrophysicalProcess auto create_microphysics(const Config& config,
                                                     const Timesteps& tsteps) {
  const MicrophysicalProcess auto cond = config_condensation(config, tsteps);
  // return cond;

  const MicrophysicalProcess auto colls = config_collisions(config, tsteps);
  return colls >> cond;

  // const MicrophysicalProcess auto null = NullMicrophysicalProcess{};
  // return null;
}

template <typename Dataset, typename Store>
inline Observer auto create_superdrops_observer(const unsigned int interval, Dataset& dataset,
                                                Store& store, const size_t maxchunk) {
  CollectDataForDataset<Dataset> auto sdid = CollectSdId(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto sdgbxindex = CollectSdgbxindex(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto xi = CollectXi(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto radius = CollectRadius(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto msol = CollectMsol(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto coord3 = CollectCoord3(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto coord1 = CollectCoord1(dataset, maxchunk);
  CollectDataForDataset<Dataset> auto coord2 = CollectCoord2(dataset, maxchunk);

  const auto collect_sddata =
      coord1 >> coord2 >> coord3 >> msol >> radius >> xi >> sdgbxindex >> sdid;
  return SuperdropsObserver(interval, dataset, store, maxchunk, collect_sddata);
}

template <typename Dataset>
inline Observer auto create_gridboxes_observer(const unsigned int interval, Dataset& dataset,
                                               const size_t maxchunk, const size_t ngbxs) {
  const CollectDataForDataset<Dataset> auto thermo = CollectThermo(dataset, maxchunk, ngbxs);
  const CollectDataForDataset<Dataset> auto windvel = CollectWindVel(dataset, maxchunk, ngbxs);
  const CollectDataForDataset<Dataset> auto nsupers = CollectNsupers(dataset, maxchunk, ngbxs);
  const CollectDataForDataset<Dataset> auto massmix =
      CollectMassMixingRatios(dataset, maxchunk, ngbxs);

  const CollectDataForDataset<Dataset> auto collect_gbxdata =
      nsupers >> windvel >> thermo >> massmix;
  return WriteToDatasetObserver(interval, dataset, collect_gbxdata);
}

template <typename Dataset, typename Store>
inline Observer auto create_sdmmonitor_observer(const unsigned int interval, Dataset& dataset,
                                                Store& store, const size_t maxchunk,
                                                const size_t ngbxs) {
  const Observer auto obs_cond =
      MonitorCondensationObserver(interval, dataset, store, maxchunk, ngbxs);
  const Observer auto obs_massmoms =
      MonitorMassMomentsChangeObserver(interval, dataset, store, maxchunk, ngbxs);
  const Observer auto obs_rainmassmoms =
      MonitorRainMassMomentsObserver(interval, dataset, store, maxchunk, ngbxs);
  const Observer auto obs_precip =
      MonitorPrecipitationObserver(interval, dataset, store, maxchunk, ngbxs);

  return obs_cond >> obs_massmoms >> obs_rainmassmoms >> obs_precip;
}

template <typename Dataset, typename Store>
inline Observer auto create_observer(const Config& config, const Timesteps& tsteps,
                                     Dataset& dataset, Store& store) {
  const auto obsstep = tsteps.get_obsstep();
  const auto maxchunk = config.get_maxchunk();
  const auto ngbxs = config.get_ngbxs();
  const auto t_end = tsteps.get_t_end();

  const Observer auto obs0 = StreamOutObserver(obsstep, &step2realtime);

  const Observer auto obs1 =
      TimeObserver(obsstep, dataset, store, maxchunk, &step2dimlesstime, t_end);

  const Observer auto obs2 = GbxindexObserver(dataset, store, maxchunk, ngbxs);

  const Observer auto obs3 = TotNsupersObserver(obsstep, dataset, store, maxchunk);

  const Observer auto obs4 = MassMomentsObserver(obsstep, dataset, store, maxchunk, ngbxs);

  const Observer auto obs5 = MassMomentsRaindropsObserver(obsstep, dataset, store, maxchunk, ngbxs);

  const Observer auto obsgbx = create_gridboxes_observer(obsstep, dataset, maxchunk, ngbxs);

  const Observer auto obssd = create_superdrops_observer(obsstep, dataset, store, maxchunk);

  const Observer auto obsm = create_sdmmonitor_observer(obsstep, dataset, store, maxchunk, ngbxs);

  return obsm >> obssd >> obsgbx >> obs5 >> obs4 >> obs3 >> obs2 >> obs1 >> obs0;
}

template <typename Dataset, typename Store>
inline auto create_sdm(const Config& config, const Timesteps& tsteps, Dataset& dataset,
                       Store& store) {
  const auto couplstep = (unsigned int)tsteps.get_couplstep();
  const GridboxMaps auto gbxmaps = create_gbxmaps(config);
  const MicrophysicalProcess auto microphys = create_microphysics(config, tsteps);
  const MoveSupersInDomain movesupers = create_movement(config, tsteps, gbxmaps);
  const Observer auto obs = create_observer(config, tsteps, dataset, store);

  return SDMMethods(couplstep, gbxmaps, microphys, movesupers, obs);
}

#endif  // ROUGHPAPER_SRC_MAIN_IMPL_HPP_
