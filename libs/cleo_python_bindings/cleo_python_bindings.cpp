/*
 * Copyright (c) 2025 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: cleo_python_bindings.cpp
 * Project: cleo_python_bindings
 * Created Date: Thursday 5th June 2025
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Functionality for creating CLEO's python bindngs module
 */

#include "./cleo_python_bindings.hpp"

#include <mpi.h>

int test_cleo_python_bindings(const int i, const int j) {
  std::cout << "Hello World\n";
  return i + j;
}

void cleo_initialize(const Config& config) {
  /* Initialize Communicator here */
  /* NOTE: MPI must be initialised and later finalised by the caller, e.g. in python with
    ```from mpi4py import MPI``` (so that init_communicator struct does not finalise MPI
    when it goes out of scope at the end of this function) */
  int mpi_initialized;
  MPI_Initialized(&mpi_initialized);
  if (!mpi_initialized) {
    throw std::runtime_error(
        "ERROR: MPI must be initialised before cleo_initialize(), "
        "e.g. with 'from mpi4py import MPI' in python");
  }
  init_communicator init_comm(0, NULL, config);

  /* Prevent python bindings from running with more than one MPI process */
  const auto comm_size = init_communicator::get_comm_size();
  if (comm_size > 1) {
    throw std::invalid_argument(
        "ERROR: The current example is not prepared to be run with more than one MPI process");
  }

  /* Initialize Kokkos if not already initialised here */
  if (!Kokkos::is_initialized()) {
    Kokkos::initialize(config.get_kokkos_initialization_settings());
    Kokkos::print_configuration(std::cout);
    const auto err = std::atexit(cleo_finalize);
    if (err) {
      std::cerr << "Failed atexit(cleo_finalize) in cleo_initialize()\n";
      return;
    }
  }
}
