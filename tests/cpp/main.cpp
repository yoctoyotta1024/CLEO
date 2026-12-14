/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: main.cpp
 * Project: cpp
 * Created Date: Tuesday 1st December 2026
 * Author: Harshada Balasubramanian
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * main program for CLEO's C++ unit tests: initialises Kokkos once, runs all GoogleTest tests
 * and prints how many were successful.
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <iostream>

int main(int argc, char** argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);

  // where the tests run, e.g. Cuda, OpenMP or Serial
  std::cout << "CLEO unit tests: start on " << Kokkos::DefaultExecutionSpace::name() << "\n";
  const auto result = RUN_ALL_TESTS();

  const auto& unit_test = *::testing::UnitTest::GetInstance();
  std::cout << "CLEO unit tests: " << unit_test.successful_test_count() << " of "
            << unit_test.test_to_run_count() << " tests successful\n";

  Kokkos::finalize();
  return result;
}
