
/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: mass_mixing_ratio_observers.hpp
 * Project: observers
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Observer to output the mass mixing ratio of the total liquid water in each
 * gridbox as calculated directly from the droplets, as well as the mass mixing
 * ratio in categories of 'aerosol' (solute only), 'cloud', and 'rain' (water only)
 * droplets using the radius thresholds CLOUDDROP_RADIUS and RAINDROP_RADIUS.
 */

#ifndef LIBS_OBSERVERS_MASS_MIXING_RATIO_OBSERVERS_HPP_
#define LIBS_OBSERVERS_MASS_MIXING_RATIO_OBSERVERS_HPP_

#include <Kokkos_Core.hpp>
#include <concepts>

#include "../cleoconstants.hpp"
#include "../kokkosaliases.hpp"
#include "gridboxes/gridbox.hpp"
#include "observers/cleo_variables_metadata.hpp"
#include "observers/collect_data_for_dataset.hpp"
#include "observers/generic_collect_data.hpp"
#include "observers/thermo_observer.hpp"
#include "observers/write_to_dataset_observer.hpp"
#include "superdrops/thermodynamic_equations.hpp"

namespace dlc = dimless_constants;

/**
 * @brief Functor to calculate the mass mixing ratio of the superdroplets with
 * rmin <= radius < rmax in each gridbox, within a Kokkos::parallel_for loop over gridboxes with a
 * range policy.
 *
 * If is_solute is false, the mass summed is the liquid water mass only, i.e. the superdroplet
 * mass excluding its solute (same as qcond is calculated); if true, it is the superdroplet's
 * solute mass only (i.e. excluding water). The radius used to categorise a superdroplet is its
 * total radius (i.e. including the solute volume; as in RaindropsMassMomentsFunc). The solute/water
 * mass is converted to a mixing ratio per unit mass of dry air using the ``mass_to_mixing_ratio``
 * function (same as for qcond; see movesupersindomain.hpp).
 *
 * Signature of operator such that type can be used by GenericCollectData struct for FunctorFunc.
 *
 * _Note:_ Conversion of the mixing ratio from double (8 bytes) to single precision float
 * (4 bytes).
 */
struct MassMixingRatioFunc {
  double rmin;    /**< (dimensionless) minimum radius, R >= Rmin (inclusive) */
  double rmax;    /**< (dimensionless) maximum radius, R < Rmax (exclusive) */
  bool is_solute; /**< if true, sum the solute mass, else sum the water mass */

  /**
   * @param ii The index of the gridbox.
   * @param d_gbxs The view of gridboxes on device.
   * @param d_supers The view of superdroplets on device.
   * @param d_data The mirror view buffer for the mixing ratio in each gridbox.
   */
  KOKKOS_INLINE_FUNCTION
  void operator()(const size_t ii, viewd_constgbx d_gbxs, const subviewd_constsupers d_supers,
                  Buffer<float>::mirrorviewd_buffer d_data) const {
    const auto& state = d_gbxs(ii).state;
    const auto supers = d_gbxs(ii).supersingbx.readonly(d_supers);

    auto totmass = double{0.0};
    for (size_t kk(0); kk < supers.extent(0); ++kk) {
      const auto& drop = supers(kk);
      const auto radius = drop.get_radius();
      if (radius >= rmin && radius < rmax) {
        const auto m = is_solute ? drop.get_msol() : drop.condensate_mass();
        totmass += m * static_cast<double>(drop.get_xi());
      }
    }

    const auto q =
        mass_to_mixing_ratio(state.get_volume(), totmass, state.press, state.temp, state.qvap);
    d_data(ii) = static_cast<float>(q);
  }
};

/**
 * @brief Constructs a type satisfying the CollectDataForDataset concept for collecting qaero
 * (solute mass only; radius < CLOUDDROP_RADIUS), qcloud (water mass only; CLOUDDROP_RADIUS <=
 * radius < RAINDROP_RADIUS), qrain (water mass only; radius >= RAINDROP_RADIUS), and qliq
 * (total water mass only in all droplets) from each gridbox and writing them to a dataset.
 *
 * @tparam Dataset The type of dataset.
 * @param dataset The dataset to write the mixing ratios to.
 * @param maxchunk The maximum chunk size (number of elements).
 * @param ngbxs The number of gridboxes.
 * @return CollectDataForDataset<Dataset> An instance of CollectDataForDataset for collecting
 * qliq, qaero, qcloud and qrain from each gridbox.
 */
template <typename Dataset>
inline CollectDataForDataset<Dataset> auto CollectMassMixingRatios(const Dataset& dataset,
                                                                   const size_t maxchunk,
                                                                   const size_t ngbxs) {
  const CollectDataForDataset<Dataset> auto qliq =
      CollectThermoVariable<Dataset, MassMixingRatioFunc>(
          dataset, MassMixingRatioFunc{0.0, LIMITVALUES::ulim, false}, cleo_metadata::qliq,
          maxchunk, ngbxs);

  const CollectDataForDataset<Dataset> auto qrain =
      CollectThermoVariable<Dataset, MassMixingRatioFunc>(
          dataset, MassMixingRatioFunc{dlc::raindrop_radius, LIMITVALUES::ulim, false},
          cleo_metadata::qrain, maxchunk, ngbxs);

  const CollectDataForDataset<Dataset> auto qcloud =
      CollectThermoVariable<Dataset, MassMixingRatioFunc>(
          dataset, MassMixingRatioFunc{dlc::clouddrop_radius, dlc::raindrop_radius, false},
          cleo_metadata::qcloud, maxchunk, ngbxs);

  const CollectDataForDataset<Dataset> auto qaero =
      CollectThermoVariable<Dataset, MassMixingRatioFunc>(
          dataset, MassMixingRatioFunc{0.0, dlc::clouddrop_radius, true}, cleo_metadata::qaero,
          maxchunk, ngbxs);

  const CollectDataForDataset<Dataset> auto a = CombinedCollectDataForDataset(qrain, qcloud);
  const CollectDataForDataset<Dataset> auto b = CombinedCollectDataForDataset(a, qaero);
  return CombinedCollectDataForDataset(b, qliq);
}

/**
 * @brief Constructs an observer which writes qliq, qaero, qcloud and qrain from each gridbox at the
 * start of each observation timestep to arrays with a constant observation timestep "interval".
 *
 * @tparam Dataset Type of dataset.
 * @param interval Observation timestep.
 * @param dataset Dataset to write the mixing ratios to.
 * @param maxchunk Maximum number of elements in a chunk (1-D vector size).
 * @param ngbxs The number of gridboxes.
 * @return Observer An observer instance for writing qliq, qaero, qcloud and qrain.
 */
template <typename Dataset>
inline Observer auto MassMixingRatiosObserver(const unsigned int interval, const Dataset& dataset,
                                              const size_t maxchunk, const size_t ngbxs) {
  const CollectDataForDataset<Dataset> auto massmix =
      CollectMassMixingRatios(dataset, maxchunk, ngbxs);
  return WriteToDatasetObserver(interval, dataset, massmix);
}

#endif  // LIBS_OBSERVERS_MASS_MIXING_RATIO_OBSERVERS_HPP_
