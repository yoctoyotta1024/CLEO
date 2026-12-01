/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: collect_data_for_null_dataset.hpp
 * Project: observers
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Operator to combine types which satisfy the CollectDataForDataset concept when the dataset
 * is a NullDataset (see collect_data_for_simple_dataset.hpp).
 */

#ifndef LIBS_OBSERVERS_COLLECT_DATA_FOR_NULL_DATASET_HPP_
#define LIBS_OBSERVERS_COLLECT_DATA_FOR_NULL_DATASET_HPP_

#include <Kokkos_Core.hpp>

#include "../kokkosaliases.hpp"
#include "observers/collect_data_for_dataset.hpp"
#include "zarr/fsstore.hpp"
#include "zarr/null_dataset.hpp"
#include "zarr/nullstore.hpp"

/**
 * @brief Overloaded operator >> to combine two CollectDataForDataset instances into a new one.
 *
 * @param a First CollectDataForDataset with Dataset=NullDataset<FSStore>.
 * @param b Second CollectDataForDataset with Dataset=NullDataset<FSStore>.
 * @return CombinedCollectDataForDataset<Obs1, Obs2> Combined CollectDataForDataset.
 */
template <CollectDataForDataset<NullDataset<FSStore>> CollectData1,
          CollectDataForDataset<NullDataset<FSStore>> CollectData2>
auto operator>>(const CollectData1 a, const CollectData2 b) {
  return CombinedCollectDataForDataset<CollectData1, CollectData2>(a, b);
}

/**
 * @brief Overloaded operator >> to combine two CollectDataForDataset instances into a new one.
 *
 * @param a First CollectDataForDataset with Dataset=NullDataset<NullStore>.
 * @param b Second CollectDataForDataset with Dataset=NullDataset<NullStore>.
 * @return CombinedCollectDataForDataset<Obs1, Obs2> Combined CollectDataForDataset.
 */
template <CollectDataForDataset<NullDataset<NullStore>> CollectData1,
          CollectDataForDataset<NullDataset<NullStore>> CollectData2>
auto operator>>(const CollectData1 a, const CollectData2 b) {
  return CombinedCollectDataForDataset<CollectData1, CollectData2>(a, b);
}

#endif  // LIBS_OBSERVERS_COLLECT_DATA_FOR_NULL_DATASET_HPP_
