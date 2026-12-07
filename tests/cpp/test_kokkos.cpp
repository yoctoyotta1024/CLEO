/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_kokkos.cpp
 * Project: cpp
 * Created Date: Tuesday 1st December 2026
 * Author: Harshada Balasubramanian
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * dummy test to check that Kokkos is initialised in the unit tests.
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>

TEST(Kokkos, IsInitialized) { EXPECT_TRUE(Kokkos::is_initialized()); }
