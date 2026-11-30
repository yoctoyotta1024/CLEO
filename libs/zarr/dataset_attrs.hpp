
/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: dataset_attrs.hpp
 * Project: zarr
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Functions for the global attributes of any generic CLEO dataset
 * (i.e. the contents of its .zattrs file) which record when the dataset was created,
 * the configuration used to create it and the values of the constants in cleoconstants.hpp.
 */

#ifndef LIBS_ZARR_DATASET_ATTRS_HPP_
#define LIBS_ZARR_DATASET_ATTRS_HPP_

#include <filesystem>
#include <string>

#include "../cleoconstants.hpp"

/**
 * @brief Returns the global attributes of a dataset as a JSON string (for a .zattrs file),
 * including the YAML configuration parameters.
 *
 * Attributes are the dataset's creator and title, the time it was created (UTC, ISO 8601), and
 * the value of every constant in cleoconstants.hpp with key "<namespace>.<name>", e.g.
 * "dimmed_constants.G", as well as the absolute path of the configuration file ("config_filename")
 * and every entry in that YAML configuration file. Nested entries in the YAML are flattened into
 * keys "config.<key>.<subkey>...", e.g. "config.timesteps.CONDTSTEP", so that every
 * attribute value is a scalar or a list of scalars
 * (which keeps the dataset writable to NetCDF4 by Xarray).
 *
 * @param config_filename The name of the YAML configuration file.
 * @return JSON string of the dataset's attributes.
 */
std::string dataset_attributes_json(const std::filesystem::path config_filename);

#endif  // LIBS_ZARR_DATASET_ATTRS_HPP_
